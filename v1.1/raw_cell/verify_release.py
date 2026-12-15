from pathlib import Path
import hashlib,sys
root=Path(__file__).resolve().parent
errors=[];count=0
for manifest in ['LOCK.sha256','OUTPUTS.sha256','SUPPORT.sha256']:
    for row in (root/manifest).read_text().splitlines():
        sha,rel=row.split(maxsplit=1)
        p=root/rel
        count+=1
        if not p.exists() or hashlib.sha256(p.read_bytes()).hexdigest()!=sha:errors.append(rel)
print('Files checked:',count,'mismatches:',errors)
sys.exit(int(bool(errors)))
