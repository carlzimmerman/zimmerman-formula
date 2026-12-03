"""Material inventories on the time-selected early-formation near-coincidence and a cloned sheet."""
import concurrent.futures
from hashlib import sha256
import json
import subprocess
import tempfile
from pathlib import Path
import numpy as np
import run


def analyse(c,solver,where):
    result=run.calculate(c,solver,where)
    hist=result['history']
    if c['name']=='clone_baryon':
        ratio=result['mean_cold_Msun_kpc3']/result['mean_baryon_Msun_kpc3']
        err=max(abs(v[k]['cold_Msun']/v[k]['diffuse_baryon_Msun']/ratio-1)
                for v in hist for k in ('archived_today','archived_epoch','third') if v[k])
        assert err<1e-13 and result['identical_sheets']
        return dict(z0=result['z0'],max_fractional_segregation_error=err,ratio=ratio)
    cos,_,scale,_=run.cosmology(c['foot'])
    sub=where/c['name'];q=np.loadtxt(sub/'init',skiprows=1,usecols=0)
    times=np.loadtxt(sub/'times')
    tracks=np.memmap(sub/'states',dtype=float,mode='r',shape=(len(times),3,len(q)))
    rho=4*np.pi*cos.nbar0/3; ratio=cos.rhob0/cos.nbar0; a0=run.L.a0_of(c['foot'])
    def law(b,r): return np.hypot(b*.5,r*np.sqrt(a0*b/run.L.G))-.5*b
    out=[]
    for j,v in enumerate(hist):
        t=times[j];f=v['third']; epoch=v['archived_epoch']
        if not f or not epoch or t<5.25 or t>5.59: continue
        r=f['radius_kpc']; rratio=r/epoch['radius_kpc'];d=f['ratio_compact'];g=f['ratio_local_force']
        qrt=[]
        for k in (.25,.5,.75,1.):
            rlocal=k*r; aa=scale(t)
            mass=run.enclosed(q,tracks[j,0]*aa,rlocal,rho)
            bmass=run.enclosed(q,tracks[j,1]*aa,rlocal,rho*ratio)
            qrt.append(dict(radius_over_third=k,physical_kpc=rlocal,cold_Msun=mass,baryon_Msun=bmass,
                            compact_stock_ratio=mass/law(run.MB,rlocal),
                            measured_baryon_force_ratio=(mass+bmass)/(bmass+law(bmass,rlocal))))
        out.append(dict(t_Gyr=t,z=v['z'],R3_kpc=r,archived_kpc=epoch['radius_kpc'],radius_ratio=rratio,
                        stock_ratio=d,force_ratio=g,three_passage_envelope_kpc=f['three_passage_envelope_kpc'],
                        relative_max_error=max(abs(rratio-1),abs(d-1),abs(g-1)),radial=qrt))
    def hits(tol):
        use=[i for i,v in enumerate(out) if v['relative_max_error']<=tol]
        groups=np.split(use,np.flatnonzero(np.diff(use)!=1)+1) if use else []
        return [[out[g[0]]['t_Gyr'],out[g[-1]]['t_Gyr'],len(g)] for g in groups]
    return dict(best=min(out,key=lambda v:v['relative_max_error']),ten_percent_runs=hits(.1),
                fifteen_percent_runs=hits(.15),all_zoom=out)


def main():
    base=json.loads((run.HERE/'class_cases.json').read_text())
    extra=json.loads((run.HERE/'class_checks.json').read_text())
    jobs=[next(c for c in base+extra if c['name']==n) for n in
          ('canonical_wave_b3_z1','canonical_wave_b3_z1_fine','canonical_wave_b3_z1_smallcore','alt_wave_b3_z1')]
    jobs=[dict(c,birth_zoom=[5.25,5.585,.0025]) for c in jobs]
    jobs.append(dict(jobs[-1],name='alt_wave_b3_z1_fine',grid=[6400,.5,2.,.0005]))
    origin=next(c for c in base if c['name']=='canonical_wave_b1_z0')
    paths=[run.ROOT/c['table'] for c in jobs+[origin]]
    sources=sorted(set(paths+[Path(__file__),Path(run.__file__),run.HERE/'evolve.cpp',run.KD,
                          run.HERE/'class_cases.json',run.HERE/'class_checks.json']+
                  [run.XJ/f'xj1_shells_{f}_M10.45.json' for f in ['canonical','alt']]))
    hashes={str(p.relative_to(run.ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources}
    with tempfile.TemporaryDirectory(prefix='cosmic-transient-') as t:
        td=Path(t);solver=td/'solver'
        subprocess.run(['clang++','-std=c++17','-O3',str(run.HERE/'evolve.cpp'),'-o',str(solver)],check=True)
        tab=np.genfromtxt(run.ROOT/origin['table'],delimiter=',',names=True)
        copied=np.column_stack([tab['q_kpc'],tab['delta_b'],tab['delta_b'],tab['vb_kms'],tab['vb_kms']])
        table=td/'clone.csv'
        np.savetxt(table,copied,delimiter=',',header=','.join(tab.dtype.names),comments='',fmt='%.16g')
        jobs.append(dict(origin,table=str(table),name='clone_baryon'))
        with concurrent.futures.ThreadPoolExecutor(max_workers=3) as pool:
            futures={pool.submit(analyse,c,solver,td):c['name'] for c in jobs}
            out={futures[f]:f.result() for f in concurrent.futures.as_completed(futures)}
    assert hashes=={str(p.relative_to(run.ROOT)):sha256(p.read_bytes()).hexdigest() for p in sources}
    (run.HERE/'transient.json').write_text(json.dumps(dict(input_sha256=hashes,cases=dict(sorted(out.items()))),indent=1)+'\n')


if __name__=='__main__': main()
