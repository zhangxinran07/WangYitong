from pathlib import Path
import tempfile,os,shutil,json
import psse3602,psspy as p
out=Path(__file__).resolve().parent
root=out.parent/'psse36'
out.mkdir(exist_ok=True)
def ok(r):
 if isinstance(r,tuple):
  if r[0]:raise ValueError(r[0])
  return r[1]
 if r:raise ValueError(r)
def machines():
 return list(zip(ok(p.amachint(-1,4,['NUMBER']))[0],*ok(p.amachreal(-1,4,['PGEN','QGEN','MBASE','PMAX','PMIN','QMAX','QMIN']))))
ok(p.psseinit(200))
allrows={}
with tempfile.TemporaryDirectory() as tmp:
 os.chdir(tmp)
 for tag in ['25','37.5','50','62.5','75','85']+['base'+str(i) for i in range(1,6)]+['4step','5step']:
  f='1/1-'+tag if tag[0:4]!='base' else 'base/'+tag[-1]
  if tag.endswith('step'):f=tag[0]+'/'+tag[0]
  shutil.copyfile(root/(f+'b.sav'),'tmp.sav')
  ok(p.case('tmp.sav'))
  if not tag.endswith('step'):
   ok(p.rawd_2(0,1,[1,1,1,0,0,0,0],0,tag+'.raw'))
   shutil.copyfile(Path(tmp)/(tag+'.raw'),out/(tag+'.raw'))
  rec={'initial':p.solved(),'base':ok(p.base_frequency()),'saved':machines()}
  ok(p.fnsl([0]*8));ok(p.fnsl([0]*8))
  rec.update(final=p.solved(),corrected=machines(),v=ok(p.abusreal(-1,2,['PU']))[0])
  allrows[tag]=rec
 (out/'flow.json').write_text(json.dumps(allrows,indent=1))
 os.chdir(out)

