"""在 PSS/E 的 Python 环境单独运行，避免 Intel OpenMP 和科学计算库冲突。"""
from pathlib import Path
import argparse
import gzip, os
import json
import re
import hashlib

ROOT = Path(__file__).resolve().parent


def extract(src, dst):
    import psse36  # 配置 PSS/E 的运行库
    import dyntools
    dst.mkdir(exist_ok=True, parents=True)
    channels = {'SPD': (2, 8), 'ANGL': (2, 8), 'VOLT': (2, 3, 5, 8, 14),
                'FREQ': (2, 3, 5, 8, 14), 'POWR': (1, 2, 8, 15, 16, 17)}
    dst = dst.resolve()
    os.chdir(src)
    files = sorted(Path(".").glob('*/*.out'))
    if not files:
        raise FileNotFoundError(src)
    for f in files:
        _, labels, data = dyntools.CHNF(str(f), outvrsn=1).get_data()
        result = {'time': list(data['time']), 'sha256': hashlib.sha256(f.read_bytes()).hexdigest()}
        for kind, buses in channels.items():
            for bus in buses:
                keys = [k for k, label in labels.items()
                        if re.match(rf'^\s*{kind}\s+{bus}\s*\[', label)]
                if len(keys) != 1:
                    raise ValueError(f'{f} {kind} {bus} 通道缺失或不唯一')
                result[f'{kind}{bus}'] = list(data[keys[0]])
        with gzip.open(dst / (f.stem + '.json.gz'), 'wt', compresslevel=2) as fp:
            json.dump(result, fp, allow_nan=False)
    print(f'已提取 {len(files)} 份时域输出')


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--src', type=Path, default=ROOT / 'psse36')
    parser.add_argument('--dst', type=Path, default=ROOT / 'channels')
    args = parser.parse_args()
    extract(args.src, args.dst)

