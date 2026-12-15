"""Rebuild the MRQ-F3-2 numeric outputs using the verified cell array."""
import os,sys,hashlib,subprocess
from pathlib import Path
root=Path(__file__).resolve().parent
os.chdir(root)
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Checks require Python without -O')
    for line in Path('LOCK.sha256').read_text().splitlines():
        h,f=line.split()
        if hashlib.sha256(Path(f).read_bytes()).hexdigest()!=h:raise ValueError('Lock check failed for '+f)
    if not Path('data/baseline.npz').exists():raise FileNotFoundError('Prepare baseline.npz as described in README.md.')
    target=Path('results')
    if target.exists() and any(target.iterdir()):
        i=1
        while Path('previous_'+str(i)).exists():i+=1
        target.rename('previous_'+str(i))
    target.mkdir(exist_ok=True)
    for k in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[k]='1'
    for step in ['generate','challenges','resplits','replay','check','tie_audit','summarize']:
        print('Running',step,flush=True)
        subprocess.run([sys.executable,'-B','code/'+step+'.py'],check=True)
    if '--figures' in sys.argv:subprocess.run([sys.executable,'-B','code/figures.py'],check=True)
