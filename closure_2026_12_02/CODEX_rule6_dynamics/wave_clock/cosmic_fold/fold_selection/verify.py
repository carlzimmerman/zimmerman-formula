"""Replay the isolated Lean file and require all three algebra mutations to be rejected."""
import hashlib
from pathlib import Path
import subprocess
import tempfile

HERE=Path(__file__).resolve().parent
ROOT=next(p for p in HERE.parents if (p/'fable_independent_2026/lean_2026').is_dir())
PROJECT=ROOT/'fable_independent_2026/lean_2026'
source=HERE/'FoldMoments.lean';s=source.read_text()


def run(path):
    return subprocess.run(['lake','env','lean',str(path)],cwd=PROJECT,text=True,capture_output=True)


def main():
    out=run(source); assert out.returncode==0 and out.stdout.count('depends on axioms:')==10
    assert 'sorryAx' not in out.stdout and 'sorry' not in s
    text=['lake env lean FoldMoments.lean', 'Project: fable_independent_2026/lean_2026',
          'Lean: '+subprocess.check_output(['lake','env','lean','--version'],cwd=PROJECT,text=True).strip(),
          'SHA256: '+hashlib.sha256(source.read_bytes()).hexdigest(), 'Exit: 0',out.stdout.strip()]
    # Each extra declaration is false. Reusing the trusted source keeps the mutation local.
    mutations={'wrong_energy_weight':'example : (1+4+1 : ℝ) = 2+3 := by norm_num',
               'wrong_cubic_sign':'example : five (1/10) (fun y => y^3) - three (1/10) (fun y => y^3) = 6*(1/10 : ℝ)^3 := by norm_num [three,five]',
               'collapsed_support':'example : ({0,(0:ℝ),-(0:ℝ)} : Finset ℝ).card = 3 := by norm_num'}
    with tempfile.TemporaryDirectory(prefix='fold-mutations-') as tmp:
        for label,stmt in mutations.items():
            p=Path(tmp)/'Mutated.lean';p.write_text(s.replace('end FoldMoments',stmt+'\nend FoldMoments'))
            r=run(p); assert r.returncode==1 and r.stdout.count('error:')==1 and 'unsolved goals' in r.stdout
            detail=r.stdout[r.stdout.index('error:'):].strip();text.extend(['',label+' — rejected, exit 1',stmt,detail])
    (HERE/'lean.txt').write_text('\n'.join(text)+'\n');print('10 declarations verified, no sorryAx, 3 isolated mutations rejected')


if __name__=='__main__':main()
