from pathlib import Path
import hashlib, sys
root=Path(__file__).resolve().parent
bad=[]; n=0
for line in (root/'SHA256SUMS').read_text().splitlines():
 h,f=line.split('  ',1); p=root/f; n+=1
 if not p.is_file() or hashlib.sha256(p.read_bytes()).hexdigest()!=h:bad.append(f)
print(f'{n} archived files checked; mismatches: {bad}')
raise SystemExit(bool(bad))
