"""PSS/E 36.2.1 process. Use rerun50.py to prepare the isolated job directory."""
import json
import sys
from pathlib import Path
import psse3602
import psspy as p


def call(fn,*args,**kwargs):
    r=fn(*args,**kwargs)
    code=r[0] if isinstance(r,tuple) else r
    if code != 0:
        raise RuntimeError(f'{fn.__name__} {args} ierr={code}')
    if isinstance(r,tuple):
        return r[1]


def setup(cfg):
    tag=cfg['tag']
    if cfg.get('raw_network'):
        call(p.read,0,tag+'.raw')
    else:
        call(p.case,'case.sav')
    if 'diesel_zx' in cfg:
        for bus in (2,8):
            opts={'realar9':cfg['diesel_zx']}
            if 'diesel_zr' in cfg:
                opts.update(realar8=cfg['diesel_zr'],realar5=cfg['pt'])
            call(p.machine_chng_5,bus,'1',**opts)
    if 'xs' in cfg:
        call(p.machine_chng_5,1,'1',realar9=cfg['xs'])
    for _ in range(2):
        call(p.fnsl,[0]*8)
    call(p.solved)
    if cfg.get('save_case'):
        call(p.save,tag+'.sav')
    fields=['PGEN','QGEN','MBASE','PMAX','PMIN','QMAX','QMIN']
    meta={'bus':call(p.amachint,-1,4,['NUMBER'])[0], 'frequency':call(p.base_frequency),
          'zsorce':[str(z) for z in call(p.amachcplx,-1,4,['ZSORCE'])[0]]}
    meta.update(zip(fields,call(p.amachreal,-1,4,fields)))
    if 'expected_hz' in cfg:
        if abs(meta['frequency']-cfg['expected_hz'])>1e-5:
            raise ValueError(('wrong system frequency',meta['frequency'],cfg['expected_hz']))
        meta['voltage']=call(p.abusreal,-1,2,['PU'])[0]
        if cfg.get('save_case'):
            call(p.rawd_2,0,1,[1,1,1,0,0,0,0],0,tag+'_solved.raw')
    call(p.cong,0)
    for k in [1,2,3]:
        call(p.conl,0,1,k,[0,0],[100.,0.,0.,100.])
    call(p.ordr,0)
    call(p.fact)
    call(p.tysl,0)
    call(p.dyre_new,[1,1,1,1],tag+'.dyr','','','')
    if cfg.get('iters',100):
        call(p.dynamics_solution_param_2,intgar1=cfg.get('iters',100),realar3=cfg['dt'])
    else:
        call(p.dynamics_solution_param_2,realar3=cfg['dt'])
    call(p.delete_all_plot_channels)
    for k in [1,2,3,7,12,13,5,6]:
        call(p.chsb,0,1,[-1,-1,-1,1,k,0])
    if cfg.get('trace'):
        v=call(p.windmind,1,'1','WGEN','VAR')
        st=call(p.windmind,1,'1','WGEN','STATE')
        for offset,label in [(0,'VCMD'),(1,'EDROOP'),(6,'IMAG1'),(7,'VREF1')]:
            call(p.var_channel,[-1,v+offset],label)
        for offset,label in [(4,'QFILT'),(5,'VFILT'),(8,'VIINT')]:
            call(p.state_channel,[-1,st+offset],label)
    call(p.strt_2,[0,0],tag+'.out')
    meta['dt']=call(p.dsrval,'DELT',0)
    meta['machine']={}
    for bus in (2,8):
        for model,n in [('GEN',cfg.get('ngen',12)),('EXC',cfg.get('nexc',6)),('GOV',10)]:
            err,idx=p.mdlind(bus,'1',model,'CON')
            if not err:
                meta['machine'][str(bus)+model]=[call(p.dsrval,'CON',idx+j) for j in range(n)]
        if 'C' in cfg.get('profile',{}):
            idx=call(p.mdlind,bus,'1','COMP','CON')
            meta['machine'][str(bus)+'COMP']=[call(p.dsrval,'CON',idx)]
        if cfg.get('nexc')==18:
            idx=call(p.mdlind,bus,'1','EXC','ICON')
            meta['machine'][str(bus)+'EXC_FLAGS']=[call(p.dsival,'ICON',idx+j) for j in range(2)]
    Path(tag+'.json').write_text(json.dumps(meta,indent=2))
    return meta


def simulate(cfg):
    tag=cfg['tag']
    print('BEGIN_JOB',tag,flush=True)
    setup(cfg)
    def advance(t):
        call(p.run,0,t,100000,1,0)
    event=cfg['event']
    if event=='astr':
        # The standard tolerance is tried without overriding any model state.
        val=p.astr(0,cfg.get('tol',.01),cfg.get('perturb',.01),0,[],[],1,[1],[28],
                   2,[4,4],[.01,.01],[2,8],['1','1'],['VREF_B2','VREF_B8'],tag+'.lsa')
        print('ASTR_RESULT',tag,val,flush=True)
        if val and not (val==5 and cfg.get('tol',.01)==.01):
            raise RuntimeError(f'ASTR {val}')
    else:
        advance(1.)
        if event=='fault':
            call(p.dist_bus_fault,14,1,0.,[0.,cfg.get('fault_b',-2e5)])
            advance(1.+cfg.get('duration',.1))
            call(p.dist_clear_fault,1)
        elif event=='shunt':
            # Positive conductance in MW at 1 p.u., removed after 100 ms.
            call(p.dist_bus_fault,cfg.get('bus',2),1,0.,[cfg.get('mw',.25),0.])
            advance(1.1)
            call(p.dist_clear_fault,1)
        elif event=='pulse':
            bus=cfg.get('bus',2)
            a=cfg.get('amp',.005)
            call(p.increment_vref,bus,'1',a)
            advance(1.1)
            call(p.increment_vref,bus,'1',-a)
        elif event!='quiet':
            raise ValueError(event)
        advance(cfg.get('end',5.))
    print('END_JOB',tag,flush=True)


if __name__=='__main__':
    call(p.psseinit,200)
    call(p.addmodellibrary,'wind36.dll')
    for job in json.loads(Path('jobs.json').read_text()):
        simulate(job)
    p.pssehalt_2()


