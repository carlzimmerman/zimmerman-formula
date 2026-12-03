"""Re-run all cold material simulations, compare with exact controls, and fingerprint inputs."""
import hashlib
import json
import math
import platform
import subprocess
import sys
import tempfile
import time as timer
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
import scipy
from scipy.integrate import solve_ivp
import run

HERE,ROOT=run.HERE,run.ROOT


def controls():
    # One-to-seven stream geometry from two independent signed preimage counts.
    q=np.arange(6,dtype=float); x=np.array([0.,2.,-4.,6.,-8.,10.])
    edge=run.edge(x)
    assert edge==(4.,2) and run.crossings(x,3.99)==7 and run.crossings(x,4.01)==5
    rr=3.13
    boundaries=np.linspace(0.,5.,1000001); samples=(boundaries[1:]+boundaries[:-1])/2
    ref=np.sum(np.diff(boundaries**3)[np.abs(np.interp(samples,q,x))<rr])
    mass=run.enclosed(q,x,rr,1.)
    assert abs(mass-ref)<.001
    # Before center crossing a homogeneous, initially perturbed interior follows
    # the exact top-hat ODE in physical coordinates independently of the FLRW split.
    cos,t_of_a,_,_=run.cosmology('canonical')
    rho=4*math.pi*cos.nbar0/3;mu=rho*(1+cos.rhob0/cos.nbar0)
    ai=1/11;ti=float(t_of_a(ai));tf=float(t_of_a(1.));H=cos.H_of_a(ai)/run.L.TU
    qi=1000.; y0=ai*(1-.03/3)
    sol=solve_ivp(lambda t,y:[y[1],-run.G*mu/y[0]**2+cos.OL*(cos.H0/run.L.TU)**2*y[0]],
                  (ti,tf),[y0,H*y0*(1-.03/3)],rtol=2e-12,atol=2e-14,method='DOP853')
    assert sol.success and np.all(sol.y[0]>0)
    with tempfile.TemporaryDirectory(prefix='cosmic-check-') as tmp:
        td=Path(tmp); binary=td/'solver'
        subprocess.run(['clang++','-std=c++17','-O3',str(HERE/'evolve.cpp'),'-o',str(binary)],check=True)
        q=np.linspace(0,3000.,2001); x=q*(1-.03/3); p=-ai*H*ai*x*.03/3
        with (td/'input').open('w') as out:
            print(len(q),.001,1.,.01,run.G,rho,cos.rhob0/cos.nbar0,0.,ti,cos.H0/run.L.TU,cos.Om,1,file=out)
            np.savetxt(out,np.c_[q,x,p,x,p])
        (td/'times').write_text(str(tf)+'\n')
        subprocess.run([binary,td/'input',td/'times',td/'state'],check=True)
        arr=np.fromfile(td/'state',dtype=float).reshape(3,-1)
        num=np.interp(qi,q,arr[0]); exact=qi*sol.y[0,-1]
        assert abs(num/exact-1)<1e-5
    return dict(signed_test_radius=4.,signed_test_mass_quadrature_error=abs(mass-ref),
                top_hat_radius_kpc=num,top_hat_independent_kpc=exact,
                top_hat_relative_error=abs(num/exact-1))


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    check=controls()
    groups=[(run.CASES,'results.json'),(json.loads((HERE/'class_cases.json').read_text()),'class_results.json'),
            (json.loads((HERE/'class_checks.json').read_text()),'class_checks_result.json')]
    deps={Path(run.__file__),Path(__file__),HERE/'evolve.cpp',HERE/'contract.md',run.KD,
          run.COL/'col1_lib.py',run.CSD/'csd1_shells.py',run.CSD/'csd1_tune.json',
          HERE/'class_cases.json',HERE/'class_checks.json'}
    for cases,_ in groups:
        for c in cases:
            deps.add(run.XJ/f"xj1_shells_{c['foot']}_M10.45.json")
            if c.get('table'): deps.add(ROOT/c['table'])
    before={p:digest(p) for p in deps}; outputs=[]
    start=datetime.now(timezone.utc).isoformat(); tic=timer.monotonic()
    njobs=int(sys.argv[1]) if len(sys.argv)>1 else 4
    for cases,filename in groups:
        path=HERE/filename
        run.run(cases,path,njobs)
        outputs.append(path)
    dur=timer.monotonic()-tic
    assert all(digest(p)==v for p,v in before.items())
    for path in outputs:
        for obj in json.loads(path.read_text())['cases'].values():
            for epoch in obj['history']:
                if epoch['third']:assert 'cold_over_compact_at_three_passage_envelope' in epoch['third']
    rel=lambda p:str(p.relative_to(ROOT))
    manifest=dict(schema_version=2,claim_id='cosmic-fold-material-2026-12-02',
        repository=dict(commit='adc8920d79 (parent-provided starting point; Git inspection excluded)',dirty=True),
        command=[sys.executable,'-B',rel(Path(__file__)),str(njobs)],
        environment=dict(software=[dict(name=k,version=v) for k,v in [('Python',platform.python_version()),
                          ('NumPy',np.__version__),('SciPy',scipy.__version__),
                          ('clang++',subprocess.check_output(['clang++','--version'],text=True).splitlines()[0])]],
                         hardware=platform.machine()),
        mathematics=dict(assertion_tested='Cold charge and force at actual third baryon fold, archive apertures, and sampled cosmological epochs',
                         coefficient_domain='Floating-point radial Vlasov-Poisson with softened self-gravity',
                         conventions='Euclidean physical kpc, Gyr, solar masses; signed phase-sheet radii and fitted mean cosmic charge',
                         inputs=sorted(rel(p) for p in deps),bounds=dict(cases=sum(len(g[0]) for g in groups)),
                         non_claims=['Not the post-caustic wave/frame action','No cosmological ensemble or universal galaxy exclusion']),
        randomness=dict(used=False,generator='none',seed=None),
        run=dict(started_at=start,runtime_seconds=dur,exit_status=0,status='completed',
                 resource_limits=dict(memory_bytes=None,cpu_seconds=None,max_cores=None,max_threads=njobs)),
        outputs=[dict(path=rel(p),sha256=digest(p),kind='result') for p in outputs],
        checks=['Exact FLRW zero-peculiar solution','Signed preimage counts at each reported rank edge',
                'Analytic physical top hat integrated independently','Mass quadrature on synthetic mixed signed sheet',
                'Identical co-seeded material trajectories','Unchanged input SHA-256 values'],
        result='Executed conditional finite material comparisons. Consult the report for convergence and sample scope.',
        residual_risks=['Unresolved radial force at a central caustic','Linear launch and collinear cold-flow model',
                        'Massive Cartesian field and nonlinear frame evolution uncomputed'],
        input_artifacts=[dict(path=rel(p),sha256=before[p],sha256_after=digest(p)) for p in sorted(deps)],
        declared_results=[rel(p) for p in outputs],independent_controls=check)
    (HERE/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n')


if __name__=='__main__':main()
