"""50% hybrid literature benchmark. Run with Python 3.12 and PSS/E 36.2.1."""
import sys,re,subprocess,json
from pathlib import Path
import rerun50 as r
s=400/455  # 480 V, 60 Hz. Rebase on the 400 kVA engine set.
zr=.009/(.480**2/.4)
zx=.15*s
# Unsaturated GENTPJ1, salient-pole option per manual p.46.
gen=[1.7,.019*.20/.15,0.,.0079*2.57/.42,.7359,0.,
     3.56*s,2.57*s,.20*s,2.57*s,zx,.42*s,.08*s,.33,1.32,0.]
gov=[.058,.021,.49,27.2,.056,.0058,.017,.0167,.8,0.]
# Rauniyar et al., reduced DC4B with filtered PID and weak exciter saturation.
exc=[1,1,.010,20.,100.,1.,.01,8.,0.,1.,.02,1.,.02,0.,1.,0.,8.,.001,6.,.0001]
def pair(tag,event,parts='GEV',dt=.002,end=5.,mq=None,**kw):
    changes={} if mq is None else {'mq':mq}
    body=r.variant(changes)
    prof={}
    for part,old,new,vals in [('G','GENSAL','GENTPJ1',gen),('E','SEXS','DC4B',exc),('V','DEGOV','DEGOV',gov)]:
        if part not in parts:continue
        vv=kw.pop(part,vals)
        fmt=','.join(f'{x:.10g}' for x in vv)
        body,n=re.subn(rf"(?m)^([ \t]*[28],)'{old}',1,[^/]+/",rf"\g<1>'{new}',1,\n      {fmt} /",body)
        assert n==2
        prof[part]=vv
    if 'C' in parts:
        xe=kw.pop('xe',-.05)
        prof['C']=[xe]
        body+=''.join(f"\n    {b},'COMP',1,{xe} /\n" for b in (2,8))
    if 'G' in parts:kw.update(ngen=16,diesel_zr=zr,diesel_zx=prof['G'][10],pt=14.4)
    if 'E' in parts:kw.update(nexc=18)
    return r.job(tag,event,dt,changes,end=end,custom_dyr=body,profile=prof,**kw)

def batch(name,jobs):
    r.run(jobs,name)
    subprocess.run([sys.executable,'-X','utf8',str(r.ROOT/'read50.py'),name],check=True)
def main():
    cases=[]
    for key,parts,mq in [('old','',None),('bench','GEVC',None),('coord','GEVC',.01),('old01','',.01)]:
        for suffix,event in [('P','shunt'),('F','fault'),('Q','quiet')]:
            if key=='old01' and event=='quiet': continue
            # Limit the old case after the already observed first pole slip.
            end={'P':40,'F':22,'Q':60}[suffix] if key=='old' else 60
            cases.append(pair(key+suffix,event,parts,mq=mq,end=end,save_case=suffix=='F',trace=True))
    for key,parts in [('gen','G'),('genGov','GV'),('noComp','GEV'),('origGov','GEC'),('onlyGov','V')]:
        cases.append(pair(key,'shunt',parts))
    cases.extend([pair('noCompF','fault',end=9),
                  pair('half','shunt','GEVC',mw=.125),pair('other','shunt','GEVC',bus=8),
                  pair('fine','shunt','GEVC',dt=1/600),pair('fineF','fault','GEVC',dt=1/600,end=25),
                  pair('slowH','shunt','GEVC',G=gen[:4]+[1.5]+gen[5:]),
                  r.job('oldH','shunt',.002,changes={'H':.7359})])
    batch('literature',cases)

def saved_check():
    # Use the saved, unconverted case and its matching dynamic file directly.
    dest=r.OUT/'literature'
    back=[]
    for tag in ('benchF','coordF'):
        j=pair(tag,'fault','GEVC',end=5,trace=True)
        j['custom_dyr']=(dest/(tag+'.dyr')).read_text(encoding='ascii')
        for k in ['diesel_zr','diesel_zx','pt']:j.pop(k)
        back.append(j)
    assert (dest/'benchF.sav').read_bytes()==(dest/'coordF.sav').read_bytes() or json.loads((dest/'benchF.json').read_text())==json.loads((dest/'coordF.json').read_text())
    r.run(back,'reload50',case_file=dest/'benchF.sav')
    subprocess.run([sys.executable,'-X','utf8',str(r.ROOT/'read50.py'),'reload50'],check=True)

def extra():
    jobs=[]
    for i,h in enumerate([.60,.7359,.90,1.1,1.3,1.5]):
        for x,parts in [('v','GEVC'),('o','GEC')]:
            jobs.append(pair(x+str(i),'shunt',parts,G=gen[:4]+[h]+gen[5:]))
    for i,f in enumerate([.8,1.2]):
        jobs.append(pair('q'+str(i),'shunt','GEVC',G=gen[:3]+[gen[3]*f]+gen[4:]))
    batch('litExtra',jobs)

if __name__=='__main__':
    if '--legacy-60' not in sys.argv:
        from run_grid import main as grid_main
        grid_main()
        sys.exit(0)
    main()
    saved_check()
    extra()

