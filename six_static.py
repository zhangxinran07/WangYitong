"""Static-injection diagnostic case. No change to the original inputs."""
from six_experiment import turn
from six_ls import find_exe
import diesel_benchmark as b
import rerun50 as r
from pathlib import Path
import re,shutil,sys,tempfile,subprocess
f=r.OUT/'sixStatic'
def static():
    f.mkdir(exist_ok=True)
    t=(r.ROOT/'audit50/50.raw').read_text(encoding='ascii')
    t,n=re.subn(r"(?m)^(\s*1[567],'BUS1[567] +',\s*[\d.]+,)2,",r'\g<1>1,',t)
    assert n==3
    t,n=re.subn(r"(?m)^[ ]*1[567],'1 ',\s*8\.000,.*\n",'',t)
    assert n==3
    example=next(l for l in t.splitlines() if re.match(r"^\s*3,'1 ',\s*1,\s*1,",l))
    rows=[]
    for bus in (15,16,17):
        row=example.split(',')
        row[0]=str(bus);row[5]='-8';row[6]='0'
        if bus==17:row[3]=row[4]='2'
        rows.append(','.join(row))
    t=t.replace('0 / END OF LOAD DATA','\n'.join(rows)+'\n0 / END OF LOAD DATA')
    (f/'base.raw').write_text(t,encoding='ascii')
    jobs=[]
    for key,td in [('std',.0167),('fast',.002),('slow',.024),('fixed',0)]:
        for action,pert in [('shunt',0),('astr',.01),('astr',.001),('astr',.0001)]:
            j=b.pair(key+str(round(pert*10000)),action,'GEVC',V=b.gov[:7]+[td]+b.gov[8:],
                    raw_network='rerun50/sixStatic/base.raw',perturb=pert)
            j['custom_dyr'],n=re.subn(r"(?m)^[ ]*1[567]\s+'USRMDL'[^/]+/","",j['custom_dyr'])
            assert n==3
            if key=='fixed':
                j['custom_dyr']=re.sub(r"(?m)^[ \t]*[28],'DEGOV',1,[^/]+/","",j['custom_dyr'])
                j['profile'].pop('V')
            jobs.append(j)
    return jobs
if __name__=='__main__':
    with turn():
        b.batch('sixStatic',static())
        for path in f.glob('*.lsa'):
            with tempfile.TemporaryDirectory() as tmp:
                shutil.copyfile(path,Path(tmp)/'case.lsa')
                req=['BCAS','case.lsa','1','EIGN','DIAG','1','MLIS','2','mat.txt','','EIGP','1','2','eig.txt','','1','STOP','']
                proc=subprocess.run([str(find_exe())],input='\n'.join(req).encode(),cwd=tmp,capture_output=True,check=True,timeout=60)
                (f/(path.stem+'.log')).write_bytes(proc.stdout+proc.stderr)
                for filename in ['mat.txt','eig.txt']:
                    shutil.copyfile(Path(tmp)/filename,f/(path.stem+filename))

