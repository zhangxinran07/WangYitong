"""50% wind dispatch. The normal simulation entry point is 50 Hz. Use --compare to add 60 Hz."""
from pathlib import Path
import argparse,sys,subprocess,json,shutil
import diesel_benchmark as ref
import rerun50 as r
from six_experiment import turn

DEFAULT_HZ=50
DEST=r.ROOT/'model50Hz'
RATIO=50/60
# S4L1D-E41 winding 311, 400 V star, 50 Hz, unsaturated, 360 kVA.
H50=.7359*RATIO**2*400/360
G50=[1.7,.019*.21/.16,0.,.0079*2.46/.40,H50,0.,3.35,2.46,.21,2.46,.16,.40,.07,.32,1.30,0.]
R50=.009/(.4**2/.36)
# Delay in seconds retained. An engine-speed based variant is tested separately.
V50=ref.gov.copy()

def make_raw(key,network=True,machine=True,trafo=True,interfaces=True):
    src=(r.ROOT/'audit50/50.raw').read_text(encoding='ascii').splitlines()
    hdr=src[1].split('/')
    a=hdr[0].split(',')
    assert float(a[5])==60 and float(a[1])==100
    a[5]=' 50.00 '
    src[1]=','.join(a)+'/ PSS(R)E-36.2'
    src[2]=' 50 Hz | 50 percent wind dispatch | '+key
    src[3]=' 17 buses | 18 MVA diesel equivalents | 100 MVA system'
    section=None
    nl=nt=ng=0
    for i,l in enumerate(src):
        if 'BEGIN ' in l:
            section=l.split('BEGIN ')[1].split(' DATA')[0]
            continue
        if not l.strip() or l.startswith('@') or 'END OF ' in l:continue
        v=l.split(',')
        if section=='GENERATOR':
            ng+=1
            bus=int(v[0])
            if bus in (2,8):
                v[10]=str(R50 if machine else ref.zr)
                v[11]=str(G50[10] if machine else ref.zx)
                v[17]='14.4'
            elif network and interfaces and bus in (1,4):
                v[11]=f'{float(v[11])*RATIO:.10g}'
            # WTBTB60 uses compensated Norton admittance. Keep the numerical ZSORCE.
        elif section=='BRANCH':
            nl+=1
            if network:
                for col in (4,5,20,22):v[col]=f'{float(v[col])*RATIO:.10g}'
        elif section=='TRANSFORMER':
            if nt%4==0: assert int(v[2])==0 and int(v[5])==1
            if nt%4==1 and network and trafo:
                v[1]=f'{float(v[1])*RATIO:.10g}'
            nt+=1
        else:continue
        src[i]=','.join(v)
    assert (nl,nt,ng)==(19,16,7)
    path=DEST/(key+'.raw')
    path.parent.mkdir(exist_ok=True)
    path.write_text('\n'.join(src)+'\n',encoding='ascii')
    return path.relative_to(r.ROOT).as_posix()

def case(tag,event='shunt',variant='full',seconds=5.,mq=.05,dt=.002,save=False,**kw):
    hz=60 if variant=='reference' else DEFAULT_HZ
    machine=variant not in ('reference','base','network')
    network=variant not in ('reference','base')
    g=G50.copy() if machine else ref.gen.copy()
    gov=V50.copy()
    if variant=='sameH':g[4]=ref.gen[4]
    if variant=='sameJ':g[4]=.7359*RATIO**2
    if variant=='delay':gov[7]=.020
    cfg=ref.pair(tag,event,'GEVC',dt=dt,end=seconds,mq=mq if mq!=.05 else None,
                 G=g,V=gov,trace=True,save_case=save,variant=variant,expected_hz=hz,**kw)
    if hz==50:
        cfg['raw_network']=make_raw(variant,network,machine,variant!='fixedXT',variant!='fixedIF')
        for k in ('diesel_zr','diesel_zx','pt'):cfg.pop(k)
    return cfg

def runset(name,jobs,sav=None):
    with turn():
        r.run(jobs,name,case_file=sav)
        subprocess.run([sys.executable,'-X','utf8',str(r.ROOT/'read50.py'),name],check=True)
def suite(compare=False):
    groups=[('grid50','full',.05),('share50','full',.01)]
    if compare:groups.extend([('grid60','reference',.05),('share60','reference',.01)])
    jobs=[case(key+suffix,event,variant,seconds=60,mq=mq,save=suffix=='P' and mq==.05)
          for key,variant,mq in groups
          for suffix,event in [('P','shunt'),('F','fault'),('Q','quiet')]]
    jobs += [case(v,variant=v) for v in ('base','network','sameH','sameJ','fixedXT','fixedIF','delay')]
    jobs += [case('half',mw=.125),case('other',bus=8),case('fine',dt=1/600),
             case('fine2',dt=1/700),case('fineF','fault',dt=1/600,seconds=20),case('checkInit','astr')]
    return jobs

def replay(src):
    cases=[]
    for suffix,event in [('P','shunt'),('F','fault')]:
        cfg=case('reload'+suffix,event)
        cfg['custom_dyr']=(src/'grid50P.dyr').read_text(encoding='ascii')
        cfg.pop('raw_network')
        cases.append(cfg)
    r.run(cases,src.name+'_reload',case_file=src/'grid50P.sav')
    subprocess.run([sys.executable,'-X','utf8',str(r.ROOT/'read50.py'),src.name+'_reload'],check=True)

def main():
    p=argparse.ArgumentParser(description='50 Hz / 50% wind. Preserve legacy 60 Hz inputs.')
    p.add_argument('--compare',action='store_true',help='Also repeat the paired 60 Hz reference cases')
    args=p.parse_args()
    folder='grid_compare' if args.compare else 'grid_default'
    jobs=suite(args.compare)
    with turn():
        r.run(jobs,folder)
        subprocess.run([sys.executable,'-X','utf8',str(r.ROOT/'read50.py'),folder],check=True)
        replay(r.OUT/folder)
    subprocess.run([sys.executable,'-X','utf8',str(r.ROOT/'grid_review.py'),folder],check=True)

if __name__=='__main__':main()

