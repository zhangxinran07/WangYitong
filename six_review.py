"""Report time-domain and LSYSAN diagnostics without using a PSS/E licence."""
from compare_diesel import data,OUT,modes,np,table,dest
from run_lsysan import parse_matrix,parse_eig
from scipy.linalg import eig
import json

def modal(folder,tag):
    def file(name):return folder/(name if tag=='diag' else tag+name)
    A,L=parse_matrix(file('mat.txt'))
    roots=parse_eig(file('eig.txt'))
    w,l,r=eig(A,left=True)
    def find(bus,end):
        [i]=[k-1 for k,v in L.items() if v.startswith(str(bus)+' ') and v.endswith('GENTPJ1 K+'+str(end))]
        return i
    angles=[find(b,5) for b in (2,8)]
    selected=angles+[find(b,4) for b in (2,8)]
    ranked=[]
    for i,z in enumerate(w):
        if z.imag<=0: continue
        phase=abs(np.angle(r[angles[0],i]/r[angles[1],i],deg=True))
        pf=abs(l[:,i].conj()*r[:,i])
        if phase>120:ranked.append((pf[selected].sum()/pf.sum(),i,phase))
    score,i,phase=max(ranked)
    z=min(roots.values(),key=lambda x:abs(x-w[i]))
    assert abs(w[i]-z)<.1
    return dict(root_Hz=round(z.imag/(2*np.pi),4),root_pct=round(-100*z.real/abs(z),3),
              phase_deg=round(phase,2),rotor_share=round(score,4),
              positive_real=' '.join(str(x.real) for x in roots.values() if x.real>.01 and x.imag==0))
def analyze():
    table1=[]; table2=[]
    for name in ['sixHz','sixStatic']:
        f=OUT/name
        log=(f/'psse.log').read_text(errors='replace').replace('\r','')
        for j in json.loads((f/'jobs.json').read_text()):
            tag=j['tag']
            part=log.split('BEGIN_JOB '+tag+'\n')[1].split('END_JOB '+tag+'\n')[0]
            if j['event']=='astr':
                if 'ASTR_RESULT '+tag+' 0' in part:
                    table2.append(dict(case=name,tag=tag,tol=j.get('tol',.01),perturb=j.get('perturb',.01),**modal(f,tag)))
                continue
            assert 'network not converged' not in part.lower()
            d=data(f/(tag+'.json.gz'))
            meta=json.loads((f/(tag+'.json')).read_text())
            assert all(abs(meta['PGEN'][meta['bus'].index(i)]-12)<1.e-5 for i in [2,8])
            assert d['time'][-1]>4.99
            assert np.ptp((d['SPD2']-d['SPD8'])[d['time']<.95])<1.e-5
            main,err=modes(d,1.2,4.8,.01,8)
            alt,_=modes(d,1.13,3.35,.005,12)
            t=d['time']
            table1.append(dict(case=name,tag=tag,Hz=main[0][1],pct=main[0][2],sigma=main[0][3],
                      check_Hz=alt[0][1],check_pct=alt[0][2],residual=err,
                      TD_ms=round(meta['machine']['2GOV'][7]*1000,4) if '2GOV' in meta['machine'] else '',
                      PMEC2_ptp=round(np.ptp(d['PMEC2'][t>1]),8),
                      Q2=round(meta['QGEN'][meta['bus'].index(2)],4),
                      Q8=round(meta['QGEN'][meta['bus'].index(8)],4)))
    table(dest/'six_hz.csv',table1)
    table(dest/'linear_check.csv',table2)
if __name__=='__main__':analyze()

