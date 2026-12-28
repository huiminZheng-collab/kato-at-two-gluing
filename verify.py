"""Check the exact release tree and the RFC 3161 and Ed25519 evidence offline."""
import argparse,datetime,hashlib,locale,os,re,shutil,ssl,subprocess
from pathlib import Path
locale.setlocale(locale.LC_TIME, "C")
ap=argparse.ArgumentParser()
ap.add_argument('--openssl',default=shutil.which('openssl') or 'openssl')
ap.add_argument('--manifest-hash',help='independently recorded SHA-256 of the manifest')
args=ap.parse_args()
R=Path(__file__).resolve().parent
def digest(data):
    return hashlib.sha256(data).hexdigest()
def require(ok,why):
    if not ok:
        raise RuntimeError(why)
def command(*argv):
    q=subprocess.run([args.openssl,*argv],cwd=R,check=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    return q.stdout.decode('utf8',errors='replace')
def members(folder):
    for child in folder.iterdir():
        if folder==R and child.name=='.git':
            continue
        require(not child.is_symlink(),'symlink')
        if child.is_dir():
            require(any(child.iterdir()),'extra empty directory')
            yield from members(child)
        else:
            require(child.is_file(),'irregular file')
            yield child.relative_to(R).as_posix()
manifest=(R/'MANIFEST.sha256').read_bytes()
if args.manifest_hash:
    require(digest(manifest)==args.manifest_hash.lower(),'external manifest digest')
expected_replay='''weights.py pt-check.py exceptional.gp companion.gp kato/check.py hostile/adversary.py hostile/lattices.gp local/signs.gp local/order288.gp local/dual288.gp cyclic.py'''.split()
protected={'README.md','.gitattributes','verify.py','paper/kato-at-two.pdf',
           'evidence/release-key.pem','evidence/digicert-g4.pem','checks/replay.py'}
for j in expected_replay:
    protected.update({'checks/'+j,'checks/'+str(Path(j).with_suffix('.out').as_posix())})
envelope={'MANIFEST.sha256','evidence/manifest.sig','evidence/request.tsq','evidence/response.tsr'}
require(set(members(R))==protected|envelope,'unexpected or missing files')
reconstructed=''.join(digest((R/n).read_bytes())+'  '+n+'\n' for n in sorted(protected)).encode('ascii')
require(reconstructed==manifest,'content hashes or canonical order')
pem=(R/'evidence/digicert-g4.pem').read_text(encoding='ascii')
require(digest(ssl.PEM_cert_to_DER_cert(pem))=='552f7bdcf1a7af9e6ce672017f4f12abf77240c78e761ac203d1d9d20ac89988','wrong trust anchor')
command('pkeyutl','-verify','-rawin','-pubin','-inkey','evidence/release-key.pem',
        '-sigfile','evidence/manifest.sig','-in','MANIFEST.sha256')
print('Detached Ed25519 signature verified')
q=command('ts','-query','-in','evidence/request.tsq','-text')
r=command('ts','-reply','-in','evidence/response.tsr','-text')
def field(t,k):
    return re.search('^'+re.escape(k)+r':\s*(.+)$',t,re.M).group(1).strip()
require(field(q,'Nonce').startswith('0x') and field(q,'Nonce')==field(r,'Nonce'),'nonce')
require(field(r,'Status').startswith('Granted'),'status')
require(field(q,'Hash Algorithm')==field(r,'Hash Algorithm')=='sha256','algorithm')
for n in ['request.tsq','response.tsr']:
    require(hashlib.sha256(manifest).digest() in (R/'evidence'/n).read_bytes(),'missing imprint')
dt=datetime.datetime.strptime(field(r,'Time stamp'),'%b %d %H:%M:%S %Y GMT').replace(tzinfo=datetime.timezone.utc)
for flag,src in [('-queryfile','evidence/request.tsq'),('-data','MANIFEST.sha256')]:
    out=command('ts','-verify','-attime',str(int(dt.timestamp())),flag,src,
                '-in','evidence/response.tsr','-CAfile','evidence/digicert-g4.pem')
    require('Verification: OK' in out,'RFC 3161 verification')
    print(flag,out.strip())
print('UTC',dt.isoformat())
for k in ('Policy OID','Serial number','Nonce'):
    print(k,field(r,k))
print('Manifest items',len(protected))
for name in sorted(envelope|{'paper/kato-at-two.pdf','evidence/release-key.pem'}):
    b=(R/name).read_bytes()
    print(digest(b),len(b),name)
