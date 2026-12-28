"""Convert PSS/E OUT to an independent gzip JSON cache without importing a second OpenMP library."""
import gzip
import json
import re
import os
import sys
from pathlib import Path
import psse3602
import dyntools

root=Path(__file__).resolve().parent
os.chdir(root)
for folder in sys.argv[1:] or ['baseline','sensitivity','controls','checks','validation','mechanism','droop']:
    dest=Path('rerun50')/folder
    for cfg in json.loads((dest/'jobs.json').read_text()):
        if cfg['event']=='astr':
            continue
        path=dest/(cfg['tag']+'.out')
        _,labels,vals=dyntools.CHNF(str(path),outvrsn=1).get_data()
        d={'time':list(vals['time'])}
        for k,label in labels.items():
            if label.strip() in ('VCMD','EDROOP','IMAG1','VREF1','QFILT','VFILT','VIINT'):
                d[label.strip()]=list(vals[k])
            m=re.match(r'^(SPD|VOLT|ANGL|POWR|EFD|PMEC|FREQ|VARS)\s+(\d+)\s*\[',label)
            if m and (m[2] in ('2','8') or m[1]+m[2] in ['VOLT14','VARS1','VARS4','POWR1','POWR15','POWR16','POWR17']):
                d[m[1]+m[2]]=list(vals[k])
        with gzip.open(path.with_suffix('.json.gz'),'wt',compresslevel=1) as fp:
            json.dump(d,fp,allow_nan=False)
        print(path,len(d['time']),flush=True)

