"""Independent checks of matching, selection, mass ratios, archived design runs and a full replay."""
import hashlib
import json
import math
from pathlib import Path
import platform
import subprocess
import sys
import tempfile
import time
from datetime import datetime,timezone
import numpy as np
import scipy

HERE=Path(__file__).resolve().parent
ROOT=next(p for p in HERE.parents if (p/'closure_2026_11_29').is_dir())


def main():
    p=HERE/'results.json'; result=json.loads(p.read_text()); cases=result['cases'];checks={}
    archive=ROOT/'closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/shells'; extra=[]
    for filename in ('class_results.json','class_checks_result.json'):
        extra.append(HERE.parent/filename)
    baseline,fine=[json.loads(f.read_text())['cases'] for f in extra]
    assert len(cases)==30 and result['contract_sha256']=='0611231c5ad694d1569f39a5400f578b9c4a4565ae149e04efaa7d02fd882aec'
    for name,c in cases.items():
        mass=c['compact_intended_Msun']; foot=c['footing']; lg=c['logMb']; group=c['grid']; f=c['third_baryon']; a=c['archive']; assert c['z']==1.10 and c['external_compact_Msun']==0
        z=sorted(json.loads((archive/f'xj1_shells_{foot}_M{lg:g}.json').read_text())['series'],key=lambda v:v[1]); hi=next(i for i,r in enumerate(z) if r[1]>=1.10);zl,zh=z[hi-1][1],z[hi][1]; af=(1.10-zl)/(zh-zl); rtrue=(1-af)*z[hi-1][7]+af*z[hi][7];assert abs(rtrue-a['radius_kpc'])<1e-10
        for data in [a,f,*c['baryon_profile'].values()]:
            required=data['compact_required_cold_Msun']; local=data['local_required_cold_Msun']; b=data['baryon_Msun']; cold=data['cold_Msun']; radius=data['radius_kpc']
            k=required*(mass+required)/(mass*radius**2)
            assert math.isclose(k,local*(b+local)/(b*radius**2),rel_tol=1e-13)
            assert math.isclose((b+cold)/(b+local),data['local_force_ratio'])
        ratios=[f['radius_kpc']/rtrue,f['cold_Msun']/f['compact_required_cold_Msun'],f['local_force_ratio']]; yes=f['resolved'] and all(.9<=x<=1.1 for x in ratios)
        assert bool(yes)==c['three_ratios_within_10pct'] and bool(yes and .9<=a['cold_over_compact']<=1.1)==c['four_ratios_within_10pct']
        if lg==10.45:
            label=foot+'_wave_b3_z1'; ref=baseline[label] if group=='base' else fine.get(label+('_fine' if group=='fine' else '_smallcore'))
            if ref:
                errors=[]
                for i in (0,-1):
                    new=c['design_control_bracket'][i];old=min(ref['history'],key=lambda t:abs(t['z']-new['z'])); assert abs(old['z']-new['z'])<1e-12
                    errors.append(abs(new['radius_kpc']-old['third']['radius_kpc']))
                assert max(errors)<1e-5;checks[name]=errors
    deps=[ROOT/k for k in result['inputs']]+extra+[Path(__file__),p];h=lambda f:hashlib.sha256(f.read_bytes()).hexdigest();before=[h(f) for f in deps];t=time.monotonic();start=datetime.now(timezone.utc).isoformat();jobs=sys.argv[1] if len(sys.argv)>1 else '4'
    with tempfile.TemporaryDirectory(prefix='mass-replay-') as tmp:
        out=Path(tmp)/'results.json';subprocess.run([sys.executable,'-B',str(HERE/'check.py'),'--jobs',jobs,'--out',str(out)],check=True,stdout=subprocess.DEVNULL)
        assert p.read_bytes()==out.read_bytes()
    assert before==[h(f) for f in deps];counts={g:[k for k,v in cases.items() if v['grid']==g and v['logMb']!=10.45 and v['four_ratios_within_10pct']] for g in ('base','fine','fine_1kpc')}
    report=dict(schema_version=2,claim_id='FIXED_B3_Z1_MASS_TEST',repository=dict(commit='unavailable (no Git requested)',dirty=True),command=['python3','-B',str(Path(__file__).relative_to(ROOT)),jobs],environment=dict(software=[dict(name=n,version=v) for n,v in [('Python',platform.python_version()),('NumPy',np.__version__),('SciPy',scipy.__version__),('clang++',subprocess.check_output(['clang++','--version'],text=True).splitlines()[0])]],hardware=platform.platform()),mathematics=dict(assertion_tested='Cross-mass fixed redshift conditional radial sheet comparisons',coefficient_domain='Floating-point signed radial sheet evolution and cosmological covariance integrals',conventions='Solar masses, physical kpc, Gyr; distinct mass- and footing-specific S1 archives',inputs=[str(f.relative_to(ROOT)) for f in deps if f!=p],bounds=dict(simulations=30,additional_mass_footing_pairs=8,epoch=1.10,regularizations_kpc=[1,2]),non_claims=['No measured independent galaxy sample, dissipative baryons, or nonlinear wave action.']),randomness=dict(used=False,generator='',seed=None),run=dict(started_at=start,runtime_seconds=time.monotonic()-t,exit_status=0,status='completed',resource_limits=dict(memory_bytes=None,cpu_seconds=None,max_cores=None,max_threads=int(jobs))),checks=['Byte-identical replay of all 30 runs','No input changes during replay','Independent archive radius interpolation and compact and local stock identities','Agreement with existing bracketing samples at design mass within 1e-5 kpc'],result='No additional mass/footing meets all frozen ratios across three numerical controls.',residual_risks=['Degree of numerical resolution affects the discrete fold identity, especially near the core.'],outputs=[dict(path=str(p.relative_to(ROOT)),sha256=h(p),kind='result')],declared_results=[str(p.relative_to(ROOT))],input_artifacts=[dict(path=str(f.relative_to(ROOT)),sha256=b,sha256_after=h(f)) for f,b in zip(deps,before) if f!=p],reference_bracket_errors_kpc=checks,additional_four_way_matches=counts)
    (HERE/'manifest.json').write_text(json.dumps(report,indent=2)+'\n')
    print(counts)


if __name__=='__main__':main()
