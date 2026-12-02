#!/usr/bin/env python3
"""Fail on missing, altered or unexpected release files."""
import hashlib,json,sys,re
from pathlib import PurePosixPath
from pathlib import Path
R=Path(__file__).resolve().parents[1]
def fail(message):raise SystemExit('P029 INTEGRITY FAIL: '+message)
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
m=json.loads((R/'RELEASE_MANIFEST.json').read_text());items=m['files']; expected={v['path']:v for v in items}
if m['version']!='1.0.0' or len(expected)!=len(items):fail('manifest version or duplicate entries')
for rel,e in expected.items():
    p=PurePosixPath(rel)
    if p.is_absolute() or '..' in p.parts or p.as_posix()!=rel or not re.fullmatch(r'[A-Za-z0-9_./-]+',rel):fail('unsafe manifest path: '+rel)
    if not re.fullmatch(r'[0-9a-f]{64}',e['sha256']):fail('invalid digest: '+rel)
    if not isinstance(e['bytes'],int) or e['bytes']<0:fail('invalid length: '+rel)
    if any((R/part).is_symlink() for part in [p,*p.parents] if part!=PurePosixPath('.')):fail('symlink: '+rel)
ignore={'.git','.venv','__pycache__','.pytest_cache'}
actual={p.relative_to(R).as_posix() for p in R.rglob('*') if p.is_file() and not (set(p.relative_to(R).parts)&ignore) and not p.relative_to(R).as_posix().startswith('REPRODUCIBILITY/generated/') and p.suffix!='.pyc'}
if actual!=set(expected)|{'RELEASE_MANIFEST.json','SHA256SUMS.txt'}:fail('file inventory differs: '+str(actual.symmetric_difference(set(expected)|{'RELEASE_MANIFEST.json','SHA256SUMS.txt'})))
for rel,e in expected.items():
 p=R/rel
 if p.stat().st_size!=e['bytes'] or digest(p)!=e['sha256']:fail(rel)
lines=(R/'SHA256SUMS.txt').read_text().splitlines()
checks=dict((line.split('  ',1)[1],line.split('  ',1)[0]) for line in lines)
if len(lines)!=len(checks):fail('duplicate checksum entries')
if checks!={rel:e['sha256'] for rel,e in expected.items()}:fail('checksum inventory')
source=json.loads((R/'REPRODUCIBILITY/reference/manuscript_source.json').read_text())
for name in ['independent_checks.py','r9_oscillator_examples.py']:
    if digest(R/'REPRODUCIBILITY/code'/name)!=source['members_sha256']['supplementary/'+name]:fail('original manuscript script identity: '+name)
print(f'P029 RELEASE INTEGRITY PASS — {len(expected)} files')
