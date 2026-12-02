#!/usr/bin/env python3
"""Negative tests in disposable copies; never modifies the published bytes."""
import hashlib,json,os,shutil,subprocess,sys,tempfile
from pathlib import Path
R=Path(__file__).resolve().parents[1]
if sys.flags.optimize: raise SystemExit('Run without -O')
def run(path,program,args=()):
    return subprocess.run([sys.executable,str(path/program),*args],capture_output=True,text=True,timeout=60,env={**os.environ,'PYTHONOPTIMIZE':'0','PYTHONDONTWRITEBYTECODE':'1'})
def rehash(root,rel):
    p=root/rel; m=root/'RELEASE_MANIFEST.json'; d=json.loads(m.read_text())
    for e in d['files']:
        if e['path']==rel: e.update(bytes=p.stat().st_size,sha256=hashlib.sha256(p.read_bytes()).hexdigest())
    m.write_text(json.dumps(d,indent=2)+'\n'); (root/'SHA256SUMS.txt').write_text(''.join(f"{e['sha256']}  {e['path']}\n" for e in d['files']))
def report(root,key):
    rel='REPRODUCIBILITY/data/verification_report.json'; p=root/rel; d=json.loads(p.read_text())
    if key=='empty': d['classical']['smooth_counterexamples']=[]
    elif key=='violation': d['regression']['harmonic_violations']=1
    elif key=='nan': d['classical']['smooth_counterexamples'][0]['defect']=float('nan')
    elif key=='missing': d['crosscheck_rows'].pop()
    elif key=='coefficient': d['classical']['higher_cumulant']['predicted']=0.03
    p.write_text(json.dumps(d)+'\n'); rehash(root,rel)
def change_csv(root):
    rel='REPRODUCIBILITY/data/table_1.csv'; p=root/rel;p.write_text(p.read_text().replace('2.04245','2.04246')); rehash(root,rel)
def corrupt(root):
    p=root/'REPRODUCIBILITY/code/classical_checks.py';p.write_text(p.read_text()+'\n# corruption\n')
def duplicate(root):
    p=root/'SHA256SUMS.txt';p.write_text(p.read_text()+p.read_text().splitlines()[0]+'\n')
def symlink(root):
    p=root/'README.md'; backup=root/'REPRODUCIBILITY/generated/README.md';backup.parent.mkdir(exist_ok=True);p.rename(backup);p.symlink_to(backup)
I='tools/verify_release.py';P='tools/reproduce.py'; pre=('--precomputed',)
assert run(R,I).returncode==0 and run(R,P,pre).returncode==0
cases=[('changed code',corrupt,I,()),('missing data',lambda r:(r/'REPRODUCIBILITY/data/table_1.csv').unlink(),I,()),('unexpected file',lambda r:(r/'unlisted.txt').write_text('unexpected'),I,()),('duplicate digest',duplicate,I,()),('symlink',symlink,I,()),('empty counterexample set',lambda r:report(r,'empty'),P,pre),('nonzero violation count',lambda r:report(r,'violation'),P,pre),('NaN defect',lambda r:report(r,'nan'),P,pre),('missing oscillator case',lambda r:report(r,'missing'),P,pre),('wrong cumulant coefficient',lambda r:report(r,'coefficient'),P,pre),('inconsistent table with refreshed hashes',change_csv,P,pre)]
for label,mutate,program,args in cases:
    with tempfile.TemporaryDirectory(prefix='p029-negative-') as tmp:
        target=Path(tmp)/'release';shutil.copytree(R,target,ignore=shutil.ignore_patterns('.git','.venv','generated','__pycache__'))
        mutate(target)
        if program==P: assert run(target,I).returncode==0, label+' did not reach scientific verifier'
        result=run(target,program,args); assert result.returncode!=0, label+' accepted'
        print('REJECTED:',label)
assert run(R,P,('--output',str(R/'REPRODUCIBILITY/data'))).returncode!=0
print('REJECTED: protected output path')
assert subprocess.run([sys.executable,'-O',str(R/P),'--precomputed'],capture_output=True).returncode!=0
print('REJECTED: disabled assertions')
assert run(R,I).returncode==0
print('P029 STRESS PASS — 13 negative tests')
