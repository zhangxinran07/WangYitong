"""读取已导出通道。按相同测点和时间窗比较线性化与故障响应，不预置目标频率。"""
import csv
import gzip
import hashlib
import json
import os
import re
from pathlib import Path

os.environ['MKL_NUM_THREADS'] = '1'
os.environ['OPENBLAS_NUM_THREADS'] = '1'
import numpy as np
from run_lsysan import TAGS, ROOT, table, parse_eig

OUT = ROOT/'results'


def load(path):
    with gzip.open(ROOT/'channels'/(path.stem+'.json.gz')) as fp:
        obj = json.load(fp)
    if obj.pop('sha256') != hashlib.sha256(path.read_bytes()).hexdigest():
        raise ValueError(f'{path} 已变更，请重新提取')
    t = np.array(obj['time'])
    if np.any(np.diff(t) < 0) or t[-1] < 4.8:
        raise ValueError(f'时轴异常 {path}')
    keep = np.r_[np.diff(t)>0, True]  # 故障投切同一时刻保留最后一帧
    return {k: np.asarray(v)[keep] for k, v in obj.items()}


def pencil(t, y, start, stop=4.8, dt=.01, rank=8):
    if t[0] > start or t[-1] < stop or np.max(np.diff(t)) > dt:
        raise ValueError('输入时窗覆盖不足或缺采样点')
    yy = np.interp(np.arange(start, stop, dt), t, y)
    h = np.lib.stride_tricks.sliding_window_view(yy, 121)
    u, s, vh = np.linalg.svd(h[:, :-1], full_matrices=False)
    if s[0] == 0:
        return None
    r = min(rank, np.count_nonzero(s > 1e-10*s[0]))
    z = np.linalg.eigvals((u[:, :r].T @ h[:, 1:] @ vh[:r].T)/s[:r])
    with np.errstate(divide='ignore'):
        poles = np.log(z[abs(z)>1e-12].astype(complex))/dt
    # 仅分析衰减段。保留常量和趋势项参与拟合，不把它们列为振荡。
    poles = poles[poles.real < 3]
    X = np.exp(np.outer(np.arange(len(yy))*dt, poles))
    coeff = np.linalg.lstsq(X, yy, rcond=None)[0]
    candidates = []
    for j, p in enumerate(poles):
        hz = p.imag/(2*np.pi)
        if 1 <= hz <= 4 and p.real < 0:
            strength = np.linalg.norm(2*(coeff[j]*X[:, j]).real)
            candidates.append((strength, hz, -100*p.real/abs(p)))
    if not candidates:
        return None
    _, hz, damping = max(candidates)
    return round(hz, 4), round(damping, 3)


def diesel_settings(path):
    text = path.read_text(errors='replace')
    config = {}
    for bus in (2, 8):
        for model in ('GENSAL', 'SEXS', 'DEGOV'):
            [values] = re.findall(rf"(?m)^\s*{bus}\s*,?\s*'{model}'\s*,?\s*'?1'?\s*,?([^/]+)/", text)
            config[bus,model] = list(map(float, values.replace(',', ' ').split()))
    return config


def plot(d, summary):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    plt.rcParams.update({'font.family':'Microsoft YaHei', 'axes.unicode_minus':False,
                         'axes.spines.top':False, 'axes.spines.right':False,
                         'axes.edgecolor':'#b9c9d2', 'axes.labelcolor':'#314654',
                         'xtick.color':'#415563','ytick.color':'#415563'})
    fig, ax = plt.subplots(3, 1, figsize=(10.6,7.5),sharex=True)
    fig.subplots_adjust(left=.105, right=.96, top=.84, bottom=.11, hspace=.48)
    fig.text(.064,.93,'50% 风电工况   |   两台柴油机的相对摆动在故障后迅速衰减',
             color='#13344e', fontsize=17, weight='bold')
    fig.text(.064,.879,'BUS14 三相短路清除后  ·  原始时域通道  ·  转速偏差按 60 Hz 折算',
             color='#4d6472', fontsize=11)
    t=d['time']
    sel=(t>=1.12)&(t<4.8)
    for a in ax:
        a.grid(axis='y',alpha=.22)
        a.set_xlim(1.12,4.8)
        a.set_xticks(np.arange(1.2,4.81,.4))
    for bus,col in [(2,'#116d80'),(8,'#d27930')]:
        ax[0].plot(t[sel],60*d[f'SPD{bus}'][sel],lw=1.9,c=col,label=f'BUS{bus}')
    ax[0].legend(ncol=2,frameon=False,loc='upper right')
    ax[0].set_title('各机转速偏差',loc='left',fontsize=11)
    ax[0].set_ylabel('Hz')
    for a,key,label,unit,mult,col in [(ax[1],'SPD','转速差','Hz',60,'#116d80'),
                                      (ax[2],'VOLT','端电压幅值差','p.u.',1,'#5766a0')]:
        y=(d[key+'2']-d[key+'8'])*mult
        a.plot(t[sel],y[sel],lw=1.7,c=col)
        a.set_title(f'{label}   BUS2 − BUS8',loc='left',fontsize=11)
        a.set_ylabel(unit)
        a.text(.98,.84,f"辨识频率   {float(summary[key+'_Hz']):.3f} Hz",transform=a.transAxes,
               ha='right',color=col,fontsize=10,bbox=dict(facecolor='white',edgecolor='none',alpha=.9))
    ax[-1].set_xlabel('仿真时间（s）')
    fig.text(.105,.019,'辨识时窗为 1.30–4.80 s。端电压差保留原始偏置与慢变化，曲线未作带通滤波。',fontsize=9,color='#4d6472')
    fig.savefig(OUT/'case50.png',dpi=155)
    plt.close(fig)


def main():
    with (OUT/'lsysan/summary.csv').open(encoding='utf-8-sig') as fp:
        linear = {row['tag']:row for row in csv.DictReader(fp)}
    summary, estimates, steps, settings = [], [], [], []
    src = ROOT/'psse36'
    for tag in TAGS:
        linear_row = linear[tag]
        k = int(linear_row['mode'])
        old = parse_eig(src/'1'/f'{tag}eig.txt')[k]
        if abs(old.imag/2/np.pi-float(linear_row['frequency_Hz'])) > .005:
            raise ValueError(f'{tag} 原特征值与重新导出结果不符')
        config = diesel_settings(src/'1'/f'1-{tag}.dyr')
        for bus in (2,8):
            gen, exc = config[bus,'GENSAL'], config[bus,'SEXS']
            settings.append(dict(tag=tag, bus=bus, H=gen[3], D=gen[4], Xq=gen[6],
                                 Tdpp=gen[1], Tqpp=gen[2], K=exc[2], TE=exc[3]))
        d = load(src/'1'/f'1-{tag}.out')
        row = dict(tag=tag,linear_Hz=linear_row['frequency_Hz'],linear_pct=linear_row['damping_pct'])
        for key in ('SPD','ANGL','VOLT'):
            for start in (1.2, 1.3, 1.5):
                fit = pencil(d['time'], d[key+'2']-d[key+'8'], start)
                if fit is None:
                    raise ValueError(f'{tag} {key} {start} 缺少候选')
                estimates.append(dict(tag=tag,channel=key,start_s=start,end_s=4.8,Hz=fit[0],damping_pct=fit[1]))
                if start == 1.3:
                    row[key+'_Hz'],row[key+'_pct'] = fit
        summary.append(row)
        if tag == '50':
            plot(d,row)
    for folder in ['4','5']:
        for path in sorted((src/folder).glob('*.out')):
            d=load(path)
            t=d['time']
            pre=(t>.7)&(t<.95)
            tail=(t>4.8)
            def delta(v):
                return np.mean(v[tail])-np.mean(v[pre])
            power=sum(d[f'POWR{i}'] for i in (1,2,8,15,16,17))
            steps.append(dict(file=path.name, delta_gen_pu=round(delta(power),6),
                              delta_SPD2_Hz=round(delta(d['SPD2'])*60,5),
                              delta_FREQ2_Hz=round(delta(d['FREQ2'])*60,5),
                              delta_V3_pu=round(delta(d['VOLT3']),6),delta_V5_pu=round(delta(d['VOLT5']),6)))
    table(OUT/'modes.csv',summary)
    table(OUT/'windows.csv',estimates)
    table(OUT/'steps.csv',steps)
    table(OUT/'diesels.csv',settings)


if __name__ == '__main__':
    main()
