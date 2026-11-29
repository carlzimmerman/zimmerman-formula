"""Independently replay P64's galaxy-level simple-law scale and bracket its masses.

Run python3 -B reviews/claude_closure_review_2026_11_29/sparc_ladder_check.py
from the repository root. The adjacent JSON is the only written output.
"""
import hashlib
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[1]
MASTER = ROOT/'real_research/data/SPARC_Lelli2016c.mrt'
ROTMOD = ROOT/'real_research/data/sparc_data'
P64 = ROOT/'sonnet55_push/puzzle_32pi/p64_raw_sparc_minimal/p64_raw_sparc_minimal_results.json'
# P64's rounded kpc in metres, to reproduce the archive exactly.
KPC_M = 3.0857e19
MPC_M = 3.0856775814913673e22
W_KMS_MPC = 54.51911866868172  # Independent 15-point BC03 chronometer-only fit.
C_MS = 299792458.


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def catalog():
    # Match by native names. The local table uses space-separated columns.
    paths = {p.name.removesuffix('_rotmod.dat'):p for p in sorted(ROTMOD.glob('*_rotmod.dat'))}
    meta = {}
    for line in MASTER.read_text().splitlines():
        cells = line.split()
        if cells and cells[0] in paths:
            meta[cells[0]] = dict(fD=int(cells[4]), inclination=float(cells[5]),
                                  Q=int(cells[17]), distance_Mpc=float(cells[2]))
    assert len(meta)==len(paths)==175
    eligible = {}
    for name,path in paths.items():
        row = meta[name]
        if row['Q']>2 or row['fD'] not in (2,3,5):
            continue
        r,v,_,vg,vd,vb = np.loadtxt(path,comments='#',usecols=range(6),unpack=True)
        gas = vg*abs(vg)
        stars = vd**2 + 1.4*vb**2
        baryons = gas + .5*stars
        fixed = (gas>=.7*baryons) & (baryons>0) & (r>0) & (v>0)
        if fixed.sum()>=3:
            eligible[name]=(dict(row, file_sha256=digest(path)),r[fixed],v[fixed],gas[fixed],stars[fixed])
    return eligible


def estimate(sample,upsilon,gas_scale):
    values, details = [],{}
    for name,(meta,r,v,gas,stars) in sample.items():
        observed=v**2*1.e6/(r*KPC_M)
        baryonic=(gas_scale*gas+upsilon*stars)*1.e6/(r*KPC_M)
        assert np.all(baryonic>0)
        inverted=observed*(observed/baryonic-1.)
        keep=inverted>0
        logs=np.log10(inverted[keep])
        assert len(logs)>=1
        replayed=(baryonic[keep]+np.sqrt(baryonic[keep]**2+4*baryonic[keep]*inverted[keep]))/2
        np.testing.assert_allclose(replayed,observed[keep],rtol=2e-15)
        location=float(np.median(logs))
        values.append(location)
        details[name]=dict(**meta, rings=int(len(r)), valid_positive=int(keep.sum()), median_log10_a0=location)
    v=np.array(values)
    picks=np.random.default_rng(64).integers(0,len(v),size=(2000,len(v)))
    boot=np.median(v[picks],axis=1)
    location=float(np.median(v))
    sd=float(np.std(boot))
    scale=C_MS*(W_KMS_MPC*1000/MPC_M)*np.sqrt(3/(8*np.pi))
    return dict(U_disk=upsilon,U_bulge=1.4*upsilon,gas_scale=gas_scale,
                n_galaxies=len(v),n_rings=int(sum(x['rings'] for x in details.values())),
                n_nonpositive_inversions=int(sum(x['rings']-x['valid_positive'] for x in details.values())),
                median_log10_a0=location,a0_ms2=10**location, bootstrap_sd_dex=sd,
                bootstrap_log10_percentile_16_84=np.quantile(boot,[.16,.84]).tolist(),
                kappa_given_W=10**location/scale,
                kappa_given_W_from_log10_plus_minus_bootstrap_sd=(10**(location+np.array([-sd,sd]))/scale).tolist(),
                per_galaxy=details)


def run():
    sample=catalog()
    archived=json.loads(P64.read_text())['B']
    assert list(sample)==archived['S0']
    grid=[estimate(sample,u,gas) for u in (.4,.5,.7,.8) for gas in (.85,1.,1.15)]
    primary=next(r for r in grid if r['U_disk']==.5 and r['gas_scale']==1.)
    published=archived['estimators']['E2 median over galaxies']
    assert abs(primary['median_log10_a0']-published['log_a0'])<3e-14
    assert abs(primary['bootstrap_sd_dex']-published['sig'])<3e-14
    for name,row in primary['per_galaxy'].items():
        assert row['fD']==2
        assert abs(row['median_log10_a0']-archived['per_galaxy'][name]['log_a0'])<3e-14
        assert row['valid_positive']==archived['per_galaxy'][name]['n']
    return dict(estimator='P64 E2. Simple-law inversion at each gas-dominated ring, median log10 a0 per galaxy, equally weighted median over galaxies, at native distances and inclinations. All ten actual distances are TRGB (flag 2).',
                selection='SPARC catalog Q<=2, distance codes 2/3/5, at least three rings with positive total fiducial baryonic acceleration and gas fraction >=0.7 in Vbar squared, fixed using U_disk=.5, U_bulge=.7 and gas scale 1. Historical inversion retains g_obs>g_bar.',
                scope='E2 bootstrap SD measures resampling ten whole galaxies at fixed catalog inputs; mass-to-light and gas scales are separate sensitivity cases. This kappa column conditions on the best W of the 15-chronometer flat dust+vacuum fit and propagates no W uncertainty. It is a calibration, not a derivation. No fit for external fields, pressure support, disk geometry departures or common distance zero point.',
                catalog_sha256=digest(MASTER), P64_result_sha256=digest(P64), script_sha256=digest(Path(__file__)),
                numpy_version=np.__version__, W_km_s_Mpc=W_KMS_MPC, primary=primary, variants=grid)


if __name__=='__main__':
    j=run()
    (HERE/'sparc_ladder_check.json').write_text(json.dumps(j,indent=2,allow_nan=False)+'\n')
    for v in j['variants']:
        print(v['U_disk'],v['gas_scale'],v['a0_ms2'],v['bootstrap_sd_dex'],v['kappa_given_W'],v['n_nonpositive_inversions'])
