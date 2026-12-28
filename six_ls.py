from six_experiment import turn
from run_lsysan import find_exe,parse_matrix,parse_eig
from rerun50 import OUT
from pathlib import Path
import tempfile,subprocess,shutil
f=OUT/'sixHz'
if __name__=='__main__':
    with turn(),tempfile.TemporaryDirectory() as tmp:
        shutil.copyfile(f/'diag.lsa',Path(tmp)/'case.lsa')
        req=['BCAS','case.lsa','1','EIGN','DIAG','1','MLIS','2','mat.txt','','EIGP','1','2','eig.txt','','1','STOP','']
        proc=subprocess.run([str(find_exe())],input='\n'.join(req).encode(),cwd=tmp,capture_output=True,check=True,timeout=60)
        (f/'modal.log').write_bytes(proc.stdout+proc.stderr)
        for filename in ['mat.txt','eig.txt']:
            shutil.copyfile(Path(tmp)/filename,f/filename)
        print(len(parse_eig(f/'eig.txt')),len(parse_matrix(f/'mat.txt')[0]))

