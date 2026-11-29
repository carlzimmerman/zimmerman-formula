"""Run an individual bounded experiment; contracts are committed with the results."""
from pathlib import Path
import json
import subprocess
import sys
root=Path(__file__).resolve().parents[4]
r=Path(__file__).resolve().parent.relative_to(root)
name,runner,python=sys.argv[1:]
c=r/f'{name}_contract.json';data=json.loads((root/c).read_text());dst=r/name
args=[sys.executable,runner,'--root',str(root),'--output',str(dst),'--contract',str(c),'--result',str(dst/'result.json'),'--timeout','600','--max-threads','1']
for f in data['execution_artifacts']:args+=['--input',f]
b=data['mathematics']['bounds']
subprocess.run(args+['--',python,'-B',str(r/'evolve.py'),b['foot'],str(b['amplitude']),str(b['width']),str(b['N']),str(dst/'result.json')],cwd=root,check=True)
