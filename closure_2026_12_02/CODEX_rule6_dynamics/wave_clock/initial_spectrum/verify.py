"""Replay the table-level audits and all published launch CSVs from the archived transfer arrays."""
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
from time import monotonic

import numpy as np
import scipy

from transfer import HERE,spectra


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    root=spectra.ROOT
    names=['transfers','refined_transfers','early_transfers','exact_transfers']
    tables=[HERE/(n+'.npz') for n in names]
    inputs=[*tables,*[p.with_suffix('.power.json') for p in tables],HERE/'verify.py',HERE/'condition.py',
            HERE/'audit.py',HERE/'transfer.py',spectra.GROW,spectra.BBN,spectra.HERE/'class.patch']
    before={p:digest(p) for p in inputs}
    tic=monotonic(); start=datetime.now(timezone.utc).isoformat()
    with tempfile.TemporaryDirectory(prefix='seed-verify-') as scratch:
        scratch=Path(scratch)
        subprocess.run([sys.executable,'-B',str(HERE/'condition.py'),str(tables[0]),str(scratch/'results.json'),
                        '--profiles',str(scratch/'profiles')],check=True)
        subprocess.run([sys.executable,'-B',str(HERE/'audit.py'),*[str(p) for p in tables[:3]],
                        '--exact',str(tables[-1]),'--out',str(scratch/'checks.json')],check=True)
        expected=[Path('results.json'),Path('checks.json'),*[p.relative_to(HERE) for p in sorted((HERE/'profiles').glob('*.csv'))]]
        assert len(expected)==22 and set(p.name for p in (scratch/'profiles').glob('*.csv'))==set(
            p.name for p in (HERE/'profiles').glob('*.csv'))
        for relative in expected: assert (scratch/relative).read_bytes()==(HERE/relative).read_bytes(),relative
    assert all(digest(p)==v for p,v in before.items())
    outputs=[HERE/p for p in expected]
    rel=lambda p:str(p.relative_to(root))
    obj=dict(schema_version=2,claim_id='conditional-adiabatic-galaxy-seed-transfer-replay',
             repository=dict(commit='adc8920d79 (supplied starting revision)',dirty=True),command=[sys.executable,'-B',rel(Path(__file__))],
             environment=dict(software=[dict(name=n,version=v) for n,v in [('Python',platform.python_version()),
                  ('NumPy',np.__version__),('SciPy',scipy.__version__)]],hardware=platform.machine()),
             mathematics=dict(assertion_tested='Reproduce all stored conditional profiles, moments, and power/robustness audit from four input archives',
                   coefficient_domain='Floating-point deterministic quadrature, transfer interpolation, Gaussian covariance',
                   conventions='Comoving Mpc and kpc; fixed early-Universe parameter calibrations; unit curvature normalization',
                   inputs=[rel(p) for p in inputs],bounds={'profiles':20,'exact_time_mode_epoch_pairs':2886},
                   non_claims=['Table replay does not recompile the Boltzmann solver','No constraint on an ensemble of realized galaxies']),
             randomness=dict(used=False,seed=None,generator='none'),run=dict(started_at=start,runtime_seconds=monotonic()-tic,
             exit_status=0,status='completed',resource_limits=dict(memory_bytes=None,cpu_seconds=None,max_cores=None,max_threads=None)),
             outputs=[dict(path=rel(p),sha256=digest(p),kind='result') for p in outputs],
             checks=['Exact profile inventory and byte comparisons','Fixed input hashes',
                     'Independent CLASS Fourier power and density normalization at the three aligned epochs',
                     'Orthogonality of the environmental residual and conditional baryon constraint'],
             result='Deterministic table replay matched 20 launch files and two primary JSON outputs byte for byte.',
             residual_risks=['Assumed early adiabatic closure','Finite integration range and smooth conditional monopoles'],
             input_artifacts=[dict(path=rel(p),sha256=h,sha256_after=digest(p)) for p,h in before.items()],
             declared_results=[rel(p) for p in outputs])
    (HERE/'manifest.json').write_text(json.dumps(obj,indent=2)+'\n')


if __name__=='__main__': main()
