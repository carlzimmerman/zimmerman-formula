"""Run from any directory with python3 -B check.py. Optional --cache FILE avoids rebuilding the native tables."""
import argparse
import contextlib
import csv
import hashlib
import json
import math
import sys
from collections import Counter
from pathlib import Path
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import ndtr
from scipy.stats import fisher_exact
import numpy as np
from native import E17, HERE, ONE, RGE, ROOT, SR, XJ, engine, euc17, layout

DATA = ROOT/'_external_data/euclid_dr1_eclipse'
truth = json.loads((RGE/'runs/adopted/euc17/euc17_A2_results.json').read_text())['reread']['primary']['R2 W_B']


def stat(mask, idx):
    v = mask[idx].mean(axis=1)
    return [int(mask.sum()), *np.percentile(v, [2.5,97.5]).tolist()]


def flip(ratios, indices, stop):
    """The gate is monotone. At equality a lens no longer exceeds its mass threshold."""
    left,right = 0,len(ratios)-1
    choices = np.sort(ratios)
    while left < right:
        mid = (left+right)//2
        if stop(stat(ratios > choices[mid], indices)):
            right = mid
        else:
            left = mid+1
    v = choices[left]
    before = stat(ratios >= v,indices)
    after = stat(ratios > v,indices)
    assert stop(after) and not stop(before)
    return dict(threshold=float(v),before=before,after=after)


def clustered(mask, groups):
    keys, inverse = np.unique(groups, return_inverse=True)
    lost = np.bincount(inverse, weights=mask)
    size = np.bincount(inverse)
    draw = np.random.default_rng(20261202).integers(len(keys),size=(10000,len(keys)))
    f = lost[draw].sum(axis=1)/size[draw].sum(axis=1)
    return dict(groups=len(keys), range=np.percentile(f,[2.5,97.5]).tolist())


def main(cache):
    E = engine(cache)
    files = [DATA/name for name in E.SHA] + [E17/'euc17.py', E17/'euc17_masks.csv',
            RGE/'rge1_layout.py', RGE/'runs/adopted/euc17/euc17_A2_results.json',
            Path(layout.MEMB_CSV), Path(E.__file__), ONE, SR, XJ/'xj1_lens3.py']
    hashes = {str(p.relative_to(ROOT)):hashlib.sha256(p.read_bytes()).hexdigest() for p in files}
    for k,v in E.SHA.items():
        assert v == hashes[str((DATA/k).relative_to(ROOT))]
    with contextlib.redirect_stdout(sys.stderr):
        rows,_ = E.load(str(DATA))
    grade,_ = E.select(rows,('B',))
    sample = [r for r in grade if r['tE'] >= 1.7]
    masks = euc17.load_masks()
    lf = euc17.logf([r['id'] for r in sample],E.arr(sample,'te'),E.arr(sample,'n'),'primary',masks)
    sample = [r for r,k in zip(sample,lf) if np.isfinite(k)]
    lf = lf[np.isfinite(lf)]
    N = len(sample)
    assert N == truth['N_kept'] == 124
    ids = [r['id'] for r in sample]
    with (DATA/'ECLIPSE_object_catalogue.csv').open() as inp:
        sky = {r['Unique_Identifier']:r for r in csv.DictReader(inp)}
    sky = [sky[i] for i in ids]
    tiles = np.array([r['tile'] for r in sky])
    campaign = np.array([r['Search_campaign'] for r in sky])
    blocks = np.array([4*int(float(r['RA_obj'])//30) + min(3,int((math.sin(math.radians(float(r['DEC_obj'])))+1)*2)) for r in sky])
    eng,z,RE,_,_,_ = E.build(sample)
    target = np.pi*RE**2*E.EUCLID.sigcr(z,E.ZS_INF)
    # chi(infinity) in E's exact flat matter+Lambda cosmology, via a=x^2.
    horizon = E.C/E.EUCLID.H0*2*quad(lambda x: 1/math.sqrt(E.EUCLID.Om+E.EUCLID.OL*x**6),0,1,epsabs=1e-13)[0]
    target_inf = RE**2*E.C**2/(4*E.G*E.EUCLID.DA(z))/(1-E.EUCLID.DC(z)/horizon)
    theta = E.arr(sample,'tE')
    theta_low = E.arr(sample,'tE_lo')
    assert np.all((theta_low>0) & (theta_low<=theta))
    eng_low,_,re_low,_,_,_ = E.build(sample,tE=theta_low)
    target_low = np.pi*re_low**2*E.EUCLID.sigcr(z,E.ZS_INF)
    # ECLIPSE C eq. (3) includes fitted shear in the effective circle.
    # Its separate SIE radius provides a sensitivity only, not a de-sheared observable.
    theta_sie = E.arr(sample,'tSIE')
    assert np.all(theta_sie>0)
    eng_sie,_,re_sie,_,_,_ = E.build(sample,tE=theta_sie)
    target_sie = np.pi*re_sie**2*E.EUCLID.sigcr(z,E.ZS_INF)
    with (DATA/'eclipse_dr1_catalogue_key_v20261103.csv').open() as inp:
        votes = {r['unique_identifier']: float(r['lens_model_success_fraction']) for r in csv.DictReader(inp) if r['unique_identifier'] in ids}
    unanimous = np.array([votes[i] == 1 for i in ids])
    uq_idx = np.random.default_rng(20261202).integers(unanimous.sum(),size=(10000,unanimous.sum()))
    lo,hi = E.arr(sample,'lm_lo'),E.arr(sample,'lm_up')
    assert np.all((lo>0) & (hi>0))
    margin = 10**(.25-lf)
    grade_a,_ = E.select(rows,('A',))
    grade_a = [r for r in grade_a if r['tE'] >= 1.7]
    la = euc17.logf([r['id'] for r in grade_a],E.arr(grade_a,'te'),E.arr(grade_a,'n'),'primary',masks)
    grade_a = [r for r,k in zip(grade_a,la) if np.isfinite(k)]
    ea,za,ra,_,_,_ = E.build(grade_a)
    target_a = np.pi*ra**2*E.EUCLID.sigcr(za,E.ZS_INF)
    margin_a = 10**(.25-la[np.isfinite(la)])
    rng = np.random.default_rng(E.SEED)
    mt = np.random.default_rng(20261202)
    # One two-piece Gaussian quantile approximation per distinct object in each replicate.
    gauss = mt.normal(size=(10000,N))
    draw = np.where(gauss>=0,hi,lo)*gauss
    picks = mt.integers(N,size=gauss.shape)
    out = dict(n=N, count_wide_before_mask=truth['N_all'], n_tiles=len(set(tiles)),
               n_blocks=len(set(blocks)), n_z_spec=int(sum(r['zspec']>0 for r in sample)),
               median_stellar_upper_dex=float(np.median(hi)),median_stellar_lower_dex=float(np.median(lo)),
               theta_low_below_selection=int((theta_low<1.7).sum()),
               finite_z_target_over_inf=np.percentile(target/target_inf,[0,50,100]).tolist(),
               sky_campaigns=dict(Counter(campaign)), foot={}, inputs=hashes)
    for name,a0 in E.FOOT.items():
        idx = rng.integers(N,size=(2000,N))
        b = eng.solve_b(target,a0,'S')+lf
        m_band = eng.M2D(margin,a0,'S')
        r = target/m_band
        assert np.array_equal(r>1,b>.25)
        base = stat(r>1,idx)
        frozen = truth['stats']['S_'+name]
        assert np.allclose([base[0]/N,*base[1:]],[frozen[k] for k in ('f25','f25_lo','f25_hi')],atol=1e-12,rtol=0)
        idx_stop = lambda v: v[1] < .25
        idx_clear = lambda v: v[2] <= .10
        m_hi = eng.M2D(margin*10**hi,a0,'S')
        geometry = target_low/eng_low.M2D(margin,a0,'S')
        alt = target_inf/m_band
        largest = int(np.argmax(alt))
        largest_unanimous = int(np.argmax(np.where(unanimous,alt,0)))
        row = sample[largest_unanimous]
        zg = np.linspace(row['zlo'],row['zhi'],401)
        luminosity_shift = 2*np.log10(E.EUCLID.DL(zg)/E.EUCLID.DL(row['z']))
        eg,_,rg,_,_,_ = E.build([row]*len(zg),z=zg,tE=np.full_like(zg,row['tE_lo']),
                                 lm=row['lm']+row['lm_up']+luminosity_shift)
        floor = rg**2*E.C**2/(4*E.G*E.EUCLID.DA(zg))/(1-E.EUCLID.DC(zg)/horizon)
        ratios_g = floor/eg.M2D(np.full_like(zg,margin[largest_unanimous]),a0,'S')
        fail = r > 1
        matrix = [[int(np.sum(fail & mask)), int(np.sum(~fail & mask))] for mask in (unanimous,~unanimous)]
        critical = b-.25
        sampled = draw<critical
        assert np.max(np.abs(sampled.mean(0)-ndtr(critical/np.where(critical>=0,hi,lo))))<.026
        sampled_boot = np.take_along_axis(sampled,picks,axis=1).mean(axis=1)
        val = dict(base=base,fast=sum(i in layout.CFG['fast_ids'][name] for i in ids),
            deflection_to_loosen=flip(r,idx,idx_stop),deflection_to_clear=flip(r,idx,idx_clear),
            stellar_dex_to_loosen=flip(b-.25,idx,idx_stop),stellar_dex_to_clear=flip(b-.25,idx,idx_clear),
            exact_infinity=stat(alt>1,idx), exact_infinity_to_loosen=flip(alt,idx,idx_stop),
            every_mass_84=stat(target>m_hi,idx),every_theta_16=stat(geometry>1,idx),
            alternate_SIE_radius=stat(target_sie>eng_sie.M2D(margin,a0,'S'),idx),
            unanimous_success=dict(n=int(unanimous.sum()), stats=stat(fail[unanimous],uq_idx),
                other_failing=matrix[1][0], difference_fisher_p=float(fisher_exact(matrix)[1]),
                largest_ratio_at_inf=float(alt[largest_unanimous]), largest_id=ids[largest_unanimous],
                optimistic_grid_min=float(ratios_g.min()), optimistic_grid_argmin=float(zg[np.argmin(ratios_g)])),
            sampled_stars_mean=float(sampled.mean()),sampled_stars_boot=np.percentile(sampled_boot,[2.5,97.5]).tolist(),
            tile=clustered(r>1,tiles),sky_blocks=clustered(r>1,blocks),
            by_campaign={c:[int(np.sum((r>1)&(campaign==c))),int(np.sum(campaign==c))] for c in np.unique(campaign)},
            grade_A_wide_control=[int((target_a>ea.M2D(margin_a,a0,'S')).sum()),len(grade_a)],
            largest_ratio_at_inf=dict(value=float(alt[largest]),id=ids[largest],theta=float(theta[largest]),
                zl=float(z[largest]),log_stellar_mask=sample[largest]['lm'],upper_mass_dex=float(hi[largest])),
            med_kappa_short=float(np.median((1-1/r)[r>1])),
            min_z=float(z.min()), max_z=float(z.max()))
        out['foot'][name] = val
        amp = val['deflection_to_loosen']['threshold']
        val['SIS_shear_equivalent_area'] = brentq(lambda g: math.sqrt(1+g*g/2)/(1-g*g)-amp,0,.99)
    return out


if __name__ == '__main__':
    p = argparse.ArgumentParser()
    p.add_argument('--cache',help='optional disposable projection table cache')
    args = p.parse_args()
    print(json.dumps(main(args.cache),indent=2,sort_keys=True))
