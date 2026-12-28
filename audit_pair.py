"""Check Xd' and Xd'' together, matching ZSORCE each time."""
import rerun50 as r
import subprocess,sys,json
changes=[(.25,.2),(.23,.18),(.27,.22),(.23,.2),(.27,.2),(.25,.18),(.25,.22),(.24,.21),(.26,.19)]
if __name__=='__main__':
    r.FIELDS.update(Xdp=('GENSAL',7),Xdpp=('GENSAL',8))
    r.run([r.job('pair'+str(i),'shunt',dt=.002,changes={'Xdp':x,'Xdpp':y},diesel_zx=y)
           for i,(x,y) in enumerate(changes)],'xd_pair')
    subprocess.run([sys.executable,'-X','utf8',str(r.ROOT/'read50.py'),'xd_pair'],check=True)
    from review50 import analyze,table
    folder=r.OUT/'xd_pair'
    log=(folder/'psse.log').read_text(errors='replace').replace('\r','')
    out=[]
    for j in json.loads((folder/'jobs.json').read_text()):
        m=json.loads((folder/(j['tag']+'.json')).read_text())
        x,y=j['changes'].values()
        for b in (2,8):
            assert abs(m['machine'][str(b)+'GEN'][7]-x)<1e-6
            assert abs(m['machine'][str(b)+'GEN'][8]-y)<1e-6
            assert abs(complex(m['zsorce'][m['bus'].index(b)]).imag-y)<1e-6
        row=analyze(folder,j,log)
        assert not row['unconverged']
        out.append({'Xdp':x,'Xdpp':y,'gap':round(x-y,3),**row})
        print(x,y,round(x-y,3),row['Hz'],row['zeta_pct'])
    table(folder/'results.csv',out)

