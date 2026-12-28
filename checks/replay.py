"""Run only local arithmetic checks. Requires PARI/GP with elldata, Python >=3.10."""
import hashlib, os, shutil, subprocess, sys
from pathlib import Path
R = Path(__file__).resolve().parent
gp = os.environ.get('GP') or shutil.which('gp')
if not gp: raise RuntimeError('Install PARI/GP or specify GP')
def norm(t):
    return '\n'.join(l.rstrip() for l in t.replace('\r','').strip().split('\n') if l.strip())
def readout(path):
    b = path.read_bytes()
    return norm(b.decode('utf-16' if b[:2]==b'\xff\xfe' else 'utf-8-sig'))
jobs=['weights.py','pt-check.py','exceptional.gp','companion.gp',
      'kato/check.py','hostile/adversary.py','hostile/lattices.gp',
      'local/signs.gp','local/order288.gp','local/dual288.gp','cyclic.py']
for name in jobs:
    end={'pt-check.py':'ord_U 16','hostile/adversary.py':'nonsaturated real image'}.get(name,'PASS')
    file=R/name
    cmd=[gp,'-q','-f','-s','256M'] if file.suffix=='.gp' else [sys.executable,'-I','-B']
    p=subprocess.run(cmd+[file.name],cwd=file.parent,stdin=subprocess.DEVNULL,
                     stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=480)
    out=norm(p.stdout.decode('utf-8-sig'))
    if p.returncode or p.stderr.strip() or '***' in out or not out.endswith(end):
        raise RuntimeError((name,p.returncode,p.stderr[:800],out[-420:]))
    expect=readout(file.with_suffix('.out'))
    if out!=expect:
        from difflib import unified_diff
        raise RuntimeError(name+'\n'+'\n'.join(unified_diff(expect.splitlines(),out.splitlines()))[:950])
    print('PASS',name,len(out.splitlines()),'lines',hashlib.sha256(out.encode()).hexdigest()[:16],flush=True)
print('All local checks passed. These tests check finite data only.')
