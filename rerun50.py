"""Run the 50% study from an unconverted SAV. Original files are read only."""
from pathlib import Path
import shutil
import subprocess
import sys
import json
import re
import tempfile
import hashlib

ROOT=Path(__file__).resolve().parent
SRC=ROOT/'psse36'
OUT=ROOT/'rerun50'
BASE=SRC/'1/1-50.dyr'
INPUTS=[(SRC/'1/1-50b.sav','case.sav'),(SRC/'dsusr.dll','wind36.dll')]
# Zero-based offsets in the PSS/E 36.2.1 Model Library.
FIELDS={'H':('GENSAL',3),'D':('GENSAL',4),'Tdo':('GENSAL',1),'Tqo':('GENSAL',2),
        'Xq':('GENSAL',6),'Ka':('SEXS',2),'Kgov':('DEGOV',3),'Td':('DEGOV',7)}


def variant(changes):
    text=BASE.read_text(encoding='ascii')
    for key,val in changes.items():
        if key in ('qflag','kvi','kiv','kpq','vflag','mq'):
            model,offset={'mq':('REGFMA1',2+11),'qflag':('REECA1',3),'kvi':('REECA1',6+20),
                          'kpq':('REGFMA1',2+14),'kiv':('REGFMA1',2+17),'vflag':('REGFMA1',0)}[key]
            pattern=rf"('{model}'[ ,]+1[ ,\n]+)([^/]+)/"
            def control(m):
                vals=m.group(2).replace(',',' ').split()
                assert len(vals)==(51 if model=='REECA1' else 20)
                vals[offset]=str(val)
                return m.group(1)+'\n      '+' '.join(vals)+' /'
            text,count=re.subn(pattern,control,text)
            if count!=1:
                raise ValueError(key)
            continue
        model,j=FIELDS[key] if key in FIELDS else (key,None)
        pat=rf"(?m)^([ \t]*[28],'{model}',1,)([^/]+)/"
        def edit(m):
            if j is None:
                if val!='off' or model not in ('DEGOV','SEXS'):
                    raise ValueError(key)
                return ''
            parts=m.group(2).strip().split(',')
            parts[j]=str(val)
            return m.group(1)+'\n      '+','.join(parts)+' /'
        text,n=re.subn(pat,edit,text)
        if n!=2:
            raise ValueError((key,n))
    return text


def job(tag,event='pulse',dt=.001,changes=None,**kwargs):
    return dict(tag=tag,event=event,dt=dt,changes=changes or {},**kwargs)


def run(jobs,folder,case_file=None):
    dest=OUT/folder
    dest.mkdir(exist_ok=True,parents=True)
    # Never import another run's results after a failed run.
    (dest/'RUN_STATUS.txt').write_text('incomplete')
    with tempfile.TemporaryDirectory(prefix='wyt50_') as tmp:
        d=Path(tmp)
        inputs=INPUTS if case_file is None else [(case_file,'case.sav'),*INPUTS[1:]]
        for f,name in inputs:
            shutil.copyfile(f,d/name)
        for j in jobs:
            if j.get('raw_network'):
                shutil.copyfile(ROOT/j['raw_network'],d/(j['tag']+'.raw'))
            body=j['custom_dyr'] if 'custom_dyr' in j else variant(j['changes'])
            (d/(j['tag']+'.dyr')).write_text(body,encoding='ascii')
        (d/'jobs.json').write_text(json.dumps(jobs,indent=2))
        (d/'source.json').write_text(json.dumps({f.name:hashlib.sha256(f.read_bytes()).hexdigest()
                                                 for f in [BASE]+[s for s,n in inputs]},indent=2))
        with (dest/'psse.log').open('wb') as fp:
            proc=subprocess.run([sys.executable,'-X','utf8',str(ROOT/'psse50_worker.py')],
                                cwd=d,stdout=fp,stderr=subprocess.STDOUT,timeout=600)
        for file in d.iterdir():
            if file.suffix in ('.json','.lsa','.out','.dyr') or file.name.endswith('_solved.raw') or (file.suffix=='.sav' and file.name!='case.sav'):
                shutil.copyfile(file,dest/file.name)
        proc.check_returncode()
        log=(dest/'psse.log').read_text(errors='replace')
        if any('END_JOB '+j['tag']+'\n' not in log.replace('\r','') for j in jobs):
            raise RuntimeError('Incomplete job')
        (dest/'RUN_STATUS.txt').write_text('simulation finished; see review CSV for validity')
        print(folder,'completed',len(jobs),'jobs',flush=True)

def baseline():
    run([job('fault','fault'),job('quiet','quiet',end=10),job('p2'),job('p8',bus=8),
         job('p2half',amp=.0025),job('strict','astr')],'baseline')


def sensitivities():
    cases={'D0':{'D':0},'D2':{'D':2},'H3':{'H':3},'Ka50':{'Ka':50},'Ka200':{'Ka':200},
           'Kgov10':{'Kgov':10},'nogov':{'DEGOV':'off'},'Tqo025':{'Tqo':.025},
           'Tqo10':{'Tqo':.1},'Tdo025':{'Tdo':.025},'Xq1':{'Xq':1.0},'Td012':{'Td':.012}}
    jobs=[job(k,changes=v) for k,v in cases.items()]
    jobs.extend([job('td24dt2',dt=.002),job('td12dt2',dt=.002,changes={'Td':.012}),
                 job('fault2','fault',dt=.002),job('quiet2','quiet',dt=.002,end=10),
                 job('legacy','astr',tol=1.)])
    run(jobs,'sensitivity')

def controls():
    # 2 ms allows 12 samples for the configured 24 ms DEGOV delay.
    cases={'ref':{},'Dzero':{'D':0},'Dhigh':{'D':2},'inertia':{'H':3},
           'ex50':{'Ka':50},'ex200':{'Ka':200},'gov10':{'Kgov':10},
           'fixgov':{'DEGOV':'off'},'fixexc':{'SEXS':'off'},
           'bare':{'SEXS':'off','DEGOV':'off','D':0},
           'q025':{'Tqo':.025},'q100':{'Tqo':.1},'d025':{'Tdo':.025},
           'xq100':{'Xq':1.0},'q010':{'Tqo':.010},'d010':{'Tdo':.010},
           'both010':{'Tqo':.010,'Tdo':.010},
           'bare010':{'SEXS':'off','DEGOV':'off','D':0,'Tqo':.010,'Tdo':.010}}
    jobs=[job(k,'shunt',dt=.002,changes=v) for k,v in cases.items()]
    jobs.extend([job('half','shunt',dt=.002,mw=.125),job('bus8','shunt',dt=.002,bus=8),
                 job('one','shunt'),job('two12','shunt',dt=.002,changes={'Td':.012}),
                 job('one12','shunt',changes={'Td':.012}),
                 job('longfault','fault',dt=.002,end=25),job('loose','astr',dt=.002,tol=1.)])
    run(jobs,'controls')

def checks():
    cases={'repeat':{},'fixedQ':{'qflag':0},'lowKvi':{'kvi':4},'gfmV':{'vflag':0},
           'gfmKpq':{'kpq':.1},'gfmKiv':{'kiv':1.},'constantPm':{'DEGOV':'off'},
           'constantEfd':{'SEXS':'off'},'governor12':{'Td':.012}}
    jobs=[job('ms1','fault',dt=.001,end=22)]
    jobs+=[job(k,'fault',dt=.002,changes=v,end=22) for k,v in cases.items()]
    jobs+=[job('aqref','shunt',dt=.002,changes={'qflag':0}),job('agfm','shunt',dt=.002,changes={'vflag':0}),
           job('lite','shunt',dt=.0005,changes={'SEXS':'off','DEGOV':'off','D':0,'Tqo':.01,'Tdo':.01}),
           job('qfast','shunt',dt=.0005,changes={'SEXS':'off','DEGOV':'off','D':0,'Tqo':.01}),
           job('dfast','shunt',dt=.0005,changes={'SEXS':'off','DEGOV':'off','D':0,'Tdo':.01}),
           job('slow','shunt',dt=.0005,changes={'SEXS':'off','DEGOV':'off','D':0})]
    run(jobs,'checks')

def validate():
    # First job uses package defaults for the network solver; the rest use 100 iterations.
    jobs=[job('default','fault',iters=0,end=5),
          job('v0_60','fault',dt=.002,end=60,changes={'vflag':0}),
          job('v0_1ms','fault',dt=.001,end=22,changes={'vflag':0}),
          job('short50','fault',dt=.002,end=22,duration=.05),
          job('short10','fault',dt=.002,end=22,duration=.01),
          job('steady','quiet',dt=.002,end=30),
          job('pulse30','shunt',dt=.002,end=30),
          job('v0pulse30','shunt',dt=.002,end=30,changes={'vflag':0}),
          job('lite2','shunt',dt=.00025,changes={'SEXS':'off','DEGOV':'off','D':0,'Tqo':.01,'Tdo':.01}),
          job('slow2','shunt',dt=.00025,changes={'SEXS':'off','DEGOV':'off','D':0}),
          job('looseV0','astr',dt=.002,tol=1.,changes={'vflag':0})]
    run(jobs,'validation')

def mechanism():
    jobs=[job('trace','fault',dt=.002,end=22,trace=True),
          job('x15','fault',dt=.002,end=30,trace=True,xs=.15),
          job('x10','fault',dt=.002,end=30,trace=True,xs=.10),
          job('diag0','fault',dt=.002,end=30,trace=True,changes={'vflag':0}),
          job('traceP','shunt',dt=.002,end=50,trace=True)]
    for tag,dt in [('a',.0005), ('b',.00025)]:
        for suffix,change in [('base',{}),('fast',{'Tdo':.01,'Tqo':.01})]:
            jobs.append(job(tag+suffix,'shunt',dt=dt,mw=1.,
                        changes={'SEXS':'off','DEGOV':'off','D':0,**change}))
    run(jobs,'mechanism')

def droop():
    jobs=[job('mq'+suffix,'fault',dt=.002,end=60,trace=True,changes={'mq':val})
          for suffix,val in [('01',.01),('02',.02),('00',0.)]]
    jobs+=[job('mq01small','shunt',dt=.002,end=60,trace=True,changes={'mq':.01}),
           job('mq01ms1','fault',dt=.001,end=22,trace=True,changes={'mq':.01}),
           job('mq01lsa','astr',dt=.002,tol=1.,changes={'mq':.01})]
    run(jobs,'droop')

def study():
    # Minimal reproducible set. The archived 1 ms step is retained for the fault cross-check only.
    jobs=[job('ms1','fault',dt=.001,end=22),
          job('steady','quiet',dt=.002,end=30),
          job('trace','fault',dt=.002,end=22,trace=True),
          job('traceP','shunt',dt=.002,end=50,trace=True),
          job('mq01','fault',dt=.002,end=60,trace=True,changes={'mq':.01}),
          job('mq01small','shunt',dt=.002,end=60,trace=True,changes={'mq':.01}),
          job('Dzero','shunt',dt=.002,changes={'D':0}),
          job('fixgov','shunt',dt=.002,changes={'DEGOV':'off'}),
          job('fixexc','shunt',dt=.002,changes={'SEXS':'off'}),
          job('bare','shunt',dt=.002,changes={'SEXS':'off','DEGOV':'off','D':0}),
          job('q025','shunt',dt=.002,changes={'Tqo':.025}),
          job('q100','shunt',dt=.002,changes={'Tqo':.1}),
          job('d025','shunt',dt=.002,changes={'Tdo':.025}),
          job('strict','astr',dt=.002)]
    run(jobs,'study')


if __name__=='__main__':
    # Historical functions above remain available for exact reproduction.
    if '--legacy-60' not in sys.argv:
        from run_grid import main
        main()
        sys.exit(0)
    sys.argv.remove('--legacy-60')
    import argparse
    parser=argparse.ArgumentParser(description='50% case. Default: paired runs and strict ASTR.')
    parser.add_argument('--all',action='store_true',help='Include exploratory and nonconvergent tests and separately flagged ASTR at tolerance 1.')
    args=parser.parse_args()
    groups=[baseline,sensitivities,controls,checks,validate,mechanism,droop] if args.all else [study]
    for group in groups:
        group()
    names=['baseline','sensitivity','controls','checks','validation','mechanism','droop'] if args.all else ['study']
    for script in ('read50.py','review50.py'):
        subprocess.run([sys.executable,'-X','utf8',str(ROOT/script),*names],cwd=ROOT,check=True)

