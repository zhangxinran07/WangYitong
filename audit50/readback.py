"""Read back all parameter blocks in the single 50% DYR. No dynamic data edits."""
import tempfile,os,shutil,json,sys
from pathlib import Path
dst=Path(__file__).resolve().parent
sys.path.insert(0,str(dst.parent))
from psse50_worker import call,p,setup
import rerun50 as r
if len(sys.argv)==1:
 import subprocess
 with tempfile.TemporaryDirectory(prefix='audit50_') as tmp:
  subprocess.run([sys.executable,'-X','utf8',str(Path(__file__).resolve()),'worker'],cwd=tmp,check=True)
else:
 for f,name in r.INPUTS: shutil.copyfile(f,name)
 shutil.copyfile(r.BASE,'verify.dyr')
 call(p.psseinit,200)
 call(p.addmodellibrary,'wind36.dll')
 setup(r.job('verify',dt=.002))
 state={k:[call(p.dsrval,k,i) for i in range(1,260)] if k=='CON' else [call(p.dsival,k,i) for i in range(1,28)] for k in ['CON','ICON']}
 (dst/'loaded.json').write_text(json.dumps(state,indent=1))
 p.pssehalt_2()
 os.chdir(dst)
