"""Offline replay against the included transcripts. Input files are never regenerated."""
from pathlib import Path
from argparse import ArgumentParser
import subprocess, sys, os, re, shutil, hashlib

if not __debug__ or os.environ.get('PYTHONOPTIMIZE'):
    raise SystemExit("Use Python without optimization")
parser=ArgumentParser()
parser.add_argument('--gp-python', type=Path, help='Optional Python driver accepting a GP file as its sole argument')
options=parser.parse_args()
base=Path(__file__).resolve().parent
checks=base/'checks'
logs=base/'expected'
programs=sorted(checks.glob('*.py'))+sorted(checks.glob('*.gp'))
assert len(programs)==23
assert sorted(p.stem for p in programs)==sorted(p.stem for p in logs.glob('*.log'))
if options.gp_python:
    gp=[sys.executable,'-B',str(options.gp_python.resolve(strict=True))]
elif shutil.which('gp'):
    gp=['gp','-f','-q']
else:
    raise SystemExit("PARI/GP is required for the full run. Install gp or specify --gp-python.")
env=dict(os.environ,PYTHONUTF8='1',PYTHONHASHSEED='0',PYTHONDONTWRITEBYTECODE='1')
for path in programs:
    is_gp=path.suffix=='.gp'
    cmd=(gp if is_gp else [sys.executable,'-B','-W','ignore::SyntaxWarning'])+[path.name]
    if path.name=='integer-decision.py':
        cmd.append('--test')
    run=subprocess.run(cmd,cwd=checks,env=env,capture_output=True)
    err=run.stderr.decode(errors='replace')
    if is_gp:
        err='\n'.join(line for line in err.splitlines() if not re.fullmatch(
            r'\s*\*{3}\s+Warning: new maximum stack size = \d+ \([\d.]+ Mbytes\)\.\s*',line))
    if run.returncode or err.strip():
        raise SystemExit(f'{path.name} failed ({run.returncode})\n{err}\n'+run.stdout.decode(errors='replace')[-1600:])
    got=run.stdout.replace(b'\r\n',b'\n')
    if is_gp and path.name!='hexad.gp' and b'NORMAL FINISH' not in got.upper():
        raise SystemExit('Missing PARI final marker')
    wanted=(logs/(path.stem+'.log')).read_bytes().replace(b'\r\n',b'\n')
    if not got or got!=wanted:
        raise SystemExit(f'{path.name} differs from its transcript')
    print('PASS',path.name,hashlib.sha256(got).hexdigest(),flush=True)
print('All',len(programs),'checks passed. The general arguments are in the paper.')
