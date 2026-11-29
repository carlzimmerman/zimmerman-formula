"""Run one independent numerical ledger in a fresh, bounded Mathbox audit directory."""
import json
from pathlib import Path
import subprocess
import sys

root=Path(__file__).resolve().parents[4]
folder=Path(__file__).resolve().parent.relative_to(root)
foot,N,runner,python=sys.argv[1:5]
contract=folder/f'contract_{foot}_{N}.json';out=folder/f'run_{foot}_{N}'
args=[sys.executable,runner,'--root',str(root),'--contract',str(contract),'--output',str(out),'--timeout','900','--max-threads','1']
for x in json.loads((root/contract).read_text())['execution_artifacts']:args+=['--input',x]
subprocess.run(args+['--result',str(out/'result.json'),'--',python,'-B',str(folder/'measure.py'),foot,N,str(out/'result.json')],cwd=root,check=True)
