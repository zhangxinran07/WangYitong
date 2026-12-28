"""从归档 LSA 重新导出并核验。无需加载自定义 DLL，不做 ASTR 或动态仿真。
只适用于本批 PSS/E 36 小系统，EIGP 的两页输出必须与 A 阶数相符。
"""
from pathlib import Path
import argparse
import csv
import os
import re
import shutil
import subprocess
import tempfile
import numpy as np
from scipy.linalg import eig

ROOT = Path(__file__).resolve().parent
TAGS = ('25', '37.5', '50', '62.5', '75', '85')


def table(path, rows):
    if not rows:
        raise ValueError(f'空表 {path}')
    with path.open('w', newline='', encoding='utf-8-sig') as fp:
        w = csv.DictWriter(fp, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def parse_eig(path):
    # EIGP 的向量分量也以数字开头，只读取头部两类特征值表。
    text = re.split(r'(?m)^\s*EIGENVALUE\s+\d+:', path.read_text(errors='replace'))[0]
    rows = {}
    for line in text.splitlines():
        fields = line.split()
        if len(fields) not in (3, 5) or not fields[0].isdigit():
            continue
        idx = int(fields[0])
        if idx in rows:
            raise ValueError(f'重复根编号 {idx}')
        rows[idx] = complex(float(fields[1]), float(fields[2]) if len(fields) == 5 else 0)
    if not rows or sorted(rows) != list(range(1, len(rows)+1)) or not np.isfinite(list(rows.values())).all():
        raise ValueError(f'{path} 特征值不连续或非有限')
    return rows


def parse_matrix(path):
    text = path.read_text(errors='replace').split('B MATRIX COLUMNS')[0]
    sections = re.split(r'A MATRIX COLUMNS STARTING AT\s+(\d+)', text)
    labels = {}
    for line in sections[0].splitlines():
        fields = line.split()
        if fields and fields[0].isdigit():
            labels[int(fields[0])] = ' '.join(fields[1:])
    n = len(labels)
    if not n or sorted(labels) != list(range(1, n+1)):
        raise ValueError(f'无效状态清单 {path}')
    A = np.full((n, n), np.nan)
    for col, section in zip(sections[1::2], sections[2::2]):
        off = int(col)-1
        for line in section.splitlines():
            fields = line.split()
            if fields and fields[0].isdigit():
                row = int(fields[0])-1
                A[row, off:off+len(fields)-1] = list(map(float, fields[1:]))
    if not np.isfinite(A).all():
        raise ValueError(f'A 矩阵缺项 {path}')
    return A, labels


def diesel_mode(A, labels):
    # 对打印精度的 A 求左右特征向量。对简单根，abs(conj(left)*right) 逐模态归一化。
    w, left, right = eig(A, left=True)
    def state(bus, offset):
        [idx] = [i-1 for i, label in labels.items()
                 if label.split()[0] == str(bus) and label.endswith(f'GENSAL K+{offset}')]
        return idx
    angles = [state(bus, 4) for bus in (2, 8)]
    rotors = angles + [state(bus, 3) for bus in (2, 8)]
    candidates = []
    for i, root in enumerate(w):
        if root.imag <= 0:
            continue
        v = right[:, i]
        phase = abs(np.angle(v[angles[0]] * v[angles[1]].conjugate(), deg=True))
        pf = np.abs(np.conj(left[:, i]) * v)
        if phase > 120 and pf.sum() > 0:
            score = pf[rotors].sum()/pf.sum()
            candidates.append((score, i, phase, pf/pf.max()))
    if not candidates or max(candidates)[0] < .3:
        raise ValueError('未找到双机反相且转子参与充分的候选模态')
    _, i, phase, pf = max(candidates)
    return w[i], phase, pf, w


def run_case(exe, f, dest):
    tag = f.stem
    # 每次使用新目录，避免旧文件或仅含表头的文件被当作成功。
    dest.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as tmp:
        shutil.copyfile(f, Path(tmp)/'case.lsa')
        commands = ['BCAS','case.lsa','1','EIGN','DIAG','1','MLIS','2','mat.txt','',
                    'EIGP','1','2','eig.txt','','1','STOP','']
        proc = subprocess.run([str(exe)], input='\n'.join(commands).encode('ascii'),
                              cwd=tmp, capture_output=True, timeout=30)
        log = (proc.stdout + b'\n' + proc.stderr).decode('utf-8', errors='replace').replace('\r','')
        (dest/'console.log').write_text(log, encoding='utf-8')
        if proc.returncode or 'INVALID ACTIVITY' in log or 'forrtl:' in log.lower():
            raise RuntimeError(f'LSYSAN 执行异常，见 {dest}/console.log')
        for name in ['eig.txt', 'mat.txt']:
            shutil.copyfile(Path(tmp)/name, dest/name)
    roots = parse_eig(dest/'eig.txt')
    A, labels = parse_matrix(dest/'mat.txt')
    if len(roots) != len(A):
        raise ValueError(f'{tag}: {len(roots)} 个根，矩阵为 {len(A)} 阶')
    positive = [f'{k}={s.real:g}' for k, s in roots.items() if s.real > 1e-5 and s.imag == 0]
    mode, angle, pf, w = diesel_mode(A, labels)
    k = min(roots, key=lambda i: abs(roots[i]-mode))
    if abs(roots[k]-mode) > 0.05*abs(mode):
        raise ValueError(f'{tag}: EIGP 与 MLIS 目标根不一致')
    s = roots[k]
    table(dest/'rotor_pf_from_rounded_A.csv',
          [dict(row=i+1, state=labels[i+1], relative_factor=round(pf[i], 7))
           for i in np.argsort(-pf)])
    return dict(tag=tag, n=len(A), mode=k, frequency_Hz=round(s.imag/(2*np.pi), 5),
                damping_pct=round(-100*s.real/abs(s), 4), phase_deg_A=round(angle, 2),
                sigma=s.real, tau_s=round(-1/s.real, 4) if s.real < 0 else '',
                positive_real=' | '.join(positive), max_real=round(max(r.real for r in roots.values()), 9),
                A_real_gt_0p01=' | '.join(f'{r.real:.5f}' for r in w if r.real > .01 and abs(r.imag)<1e-7),
                mismatch=log.count('MISMATCH'), questionable=log.count('QUESTIONABLE'))


def find_exe():
    for p in [os.environ.get('PSSE_LSYSAN'), shutil.which('LSYSAN36.exe')]:
        if p and Path(p).is_file():
            return Path(p)
    for drive in ['D:', 'C:']:
        for p in sorted(Path(drive+'/Program Files/PTI/PSSE36').glob('*/PSSBIN/LSYSAN36.exe'), reverse=True):
            return p
    raise FileNotFoundError('请用 --exe 指定 LSYSAN36.exe')


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--src', type=Path, default=ROOT/'psse36/1')
    ap.add_argument('--dst', type=Path, default=ROOT/'results/lsysan')
    ap.add_argument('--exe', type=Path)
    args = ap.parse_args()
    exe = (args.exe or find_exe()).resolve()
    if not exe.is_file():
        raise FileNotFoundError(exe)
    args.dst.mkdir(parents=True, exist_ok=True)
    (args.dst/'version.txt').write_text(str(exe), encoding='utf-8')
    summary = []
    errors = []
    for tag in TAGS:
        try:
            row = run_case(exe, args.src/(tag+'.lsa'), args.dst/tag)
            print(row)
            summary.append(row)
        except (ValueError, RuntimeError, OSError, subprocess.TimeoutExpired) as e:
            errors.append(f'{tag}: {e}')
    (args.dst/'errors.txt').write_text('\n'.join(errors), encoding='utf-8')
    if errors:
        (args.dst/'summary.csv').unlink(missing_ok=True)
        raise SystemExit('\n'.join(errors))
    table(args.dst/'summary.csv', summary)


if __name__ == '__main__':
    main()
