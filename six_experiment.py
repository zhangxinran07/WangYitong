"""Isolated checks on the 6 Hz component; all extra X values on each group's 18 MVA base."""
from pathlib import Path
import os, re,sys,time,ctypes,subprocess
from contextlib import contextmanager
import diesel_benchmark as b
import rerun50 as r
@contextmanager
def turn():
    if sys.platform!='win32':
        yield
        return
    k=ctypes.windll.kernel32
    k.CreateMutexW.restype=ctypes.c_void_p
    h=ctypes.c_void_p(k.CreateMutexW(None,False,'Local\\BUAA_PSSE_TURN_20261228'))
    if not h: raise OSError('mutex')
    try:
        if k.WaitForSingleObject(h,ctypes.c_uint32(0xffffffff)) not in (0,128):
            raise OSError('wait')
        try: yield
        finally:k.ReleaseMutex(h)
    finally:
        k.CloseHandle(h)
        time.sleep(5)

def network(x):
    lines=(r.ROOT/'audit50/50.raw').read_text(encoding='ascii').splitlines()
    group=''
    out=[]
    for l in lines:
        if 'BEGIN ' in l:
            group=l.split('BEGIN ')[1].split(' DATA')[0]
        if l.startswith('@') or ' / END OF ' in l or not group:
            out.append(l)
            continue
        v=l.split(',')
        if group=='BUS' and int(v[0]) in (2,8):
            out.append(l)
            v[0]=str(int(v[0])+100);v[1]="'NET"+v[0]+"'";v[3]='1'
        elif group in ('BRANCH','LOAD','TRANSFORMER'):
            if group=='BRANCH' and not 'sample' in locals():sample=v[:]
            if group!='TRANSFORMER' or ("'1 " in l and len(v)>10):
                for i in range(1 if group=='LOAD' else 2):
                    if int(v[i]) in (2,8):v[i]=str(int(v[i])+100)
        out.append(','.join(v))
    idx=next(i for i,l in enumerate(out) if 'END OF BRANCH DATA' in l)
    for bus in [2,8]:
        out.insert(idx,','.join([str(bus),str(bus+100),"'1 '",'0',f'{x*100/18:.10f}','0']+sample[6:]))
    path=Path('rerun50/sixHz')/('X%02d.raw'%round(x*100))
    (r.ROOT/path).parent.mkdir(exist_ok=True)
    (r.ROOT/path).write_text('\n'.join(out)+'\n',encoding='ascii')
    return path.as_posix()

def cases():
    jobs=[]
    for i in [0,3,6,9,12]:
        opts={'raw_network':network(i/100),'bus':102} if i else {}
        for key,parts in [('n','GEVC'),('o','')]:
            jobs.append(b.pair(key+str(i),'shunt',parts,**opts))
    for k,parts in [('closed','GEVC'),('fixed','GEC'),('open','G')]:
        j=b.pair(k,'shunt',parts)
        if k!='closed':
            j['custom_dyr']=re.sub(r"(?m)^[ \t]*[28],'DEGOV',1,[^/]+/","",j['custom_dyr'])
        if k=='open':
            j['custom_dyr']=re.sub(r"(?m)^[ \t]*[28],'SEXS',1,[^/]+/","",j['custom_dyr'])
        jobs.append(j)
    for i in (1,2,4,8,12,16.7,20,24):
        jobs.append(b.pair('delay'+str(round(i*10)),'shunt','GEVC',V=b.gov[:7]+[i/1000]+b.gov[8:]))
    jobs += [b.pair('strict','astr','GEVC'),b.pair('diag','astr','GEVC',tol=1.0)]
    return jobs
if __name__=='__main__':
    with turn():
        r.run(cases(),'sixHz')
        subprocess.run([sys.executable,'-X','utf8',str(r.ROOT/'read50.py'),'sixHz'],check=True)

