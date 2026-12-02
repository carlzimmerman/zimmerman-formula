#!/usr/bin/env python3
"""DR4AN1 harness -- POST HOC, INFORMATION ONLY.  See FROZEN_CRITERIA.md in this folder.

Is the anisotropy split of the frozen wide-binary pipeline tied to the Galactic-centre
(external-field) direction, or does the sample give splits of that size for other reference
directions too?  Diagnostic of the measurement only; no statement about any theory.

Runs the pipeline's own main() with anisotropy_split wrapped (records the generator state and
inputs, then calls the original unchanged), checks K0 against the committed fit lines, then
re-classes the pairs for other directions / shuffled position angles and calls the pipeline's own
run_fit for each half.  Fit errors are statistical only.

usage: python3 -B an1_harness.py --release dr4|dr3 [--ndraw 200]
"""
import argparse, contextlib, copy, csv, importlib.util, io, json, os, sys, time
import numpy as np

REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..'))
LANE = os.path.dirname(os.path.abspath(__file__))
SCRATCH = os.path.join(REPO, 'real_research/data/widebinaries/dr4_extract_bulk/an1')
PIPE = os.path.join(REPO, 'prep_2026/gaia_dr4_prep/wide_binary_pipeline.py')
REL = {
    'dr4': dict(csv='dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/wide_binaries_dr4.csv',
                ref='dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/pipeline_dr4_fitlines.out'),
    'dr3': dict(csv='real_research/data/widebinaries/dr3_extract/wide_binaries_dr3.csv',
                ref='dr4_push_2026_11_05/DP3_release_day/dry_run_dr3/pipeline_dr3_extract_builder_fitlines.out'),
}
SEED_N1, SEED_N3, SEED_T2 = 20261202, 20261203, 20261204
T1_AXIS = (90.0, 0.0)
NCP_LB = (122.93192, 27.12825)
FOOTINGS = ('canonical', 'alt footing')


def load_pipeline():
    spec = importlib.util.spec_from_file_location('wbp_frozen', PIPE)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def unit_lb(l_deg, b_deg):
    l, b = np.radians(l_deg), np.radians(b_deg)
    return np.stack([np.cos(b)*np.cos(l), np.cos(b)*np.sin(l), np.sin(b)], axis=-1)


def bearing(l_deg, b_deg, t, pole):
    """Bearing (rad) of direction t at each star (l, b), measured from the local north defined by
    `pole` towards local east (= pole x n).  All vectors in Galactic Cartesian coordinates."""
    n = unit_lb(l_deg, b_deg)
    eE = np.cross(pole, n); eE /= np.linalg.norm(eE, axis=1)[:, None]
    eN = np.cross(n, eE)
    return np.arctan2(eE @ t, eN @ t)


def classes_par(pa_deg, pa_ref):
    """The pipeline's fold and threshold (anisotropy_split), verbatim."""
    pa = np.radians(pa_deg)
    dphi = np.abs(np.arctan2(np.sin(pa - pa_ref), np.cos(pa - pa_ref)))
    dphi = np.minimum(dphi, np.pi - dphi)
    return dphi < np.pi/4


def pipeline_true_par(extra):
    """Exact pipeline formula for the Galactic-centre bearing (for K0)."""
    l, b = np.radians(extra['l_gal']), np.radians(extra['b_gal'])
    pa_gc = np.arctan2(np.sin(-l), np.cos(b)*np.tan(0.0) - np.sin(b)*np.cos(-l))
    return classes_par(extra['pa_deg'], pa_gc)


class Harness:
    def __init__(self, wp, ctx):
        self.wp, self.ctx = wp, ctx

    def split(self, par, gN=None, vt=None):
        wp, c = self.wp, self.ctx
        gN = c['gN'] if gN is None else gN
        vt = c['vt'] if vt is None else vt
        rng = np.random.default_rng()
        rng.bit_generator.state = copy.deepcopy(c['rng_state'])
        out, sink = {}, io.StringIO()
        for nm, sel in (("proj-PARALLEL", par), ("proj-PERPENDICULAR", ~par)):
            if sel.sum() < 200:
                continue
            with contextlib.redirect_stdout(sink):
                g, sg, *_ = wp.run_fit(np.log10(gN[sel]/c['a0']), vt[sel], c['mod'], rng,
                                       f"{c['label']} {nm}")
            out[nm] = (float(g), float(sg))
        r = dict(n_par=int(par.sum()), n_perp=int((~par).sum()))
        if len(out) == 2:
            (gp, sp_), (gq, sq) = out["proj-PARALLEL"], out["proj-PERPENDICULAR"]
            r.update(g_par=gp, s_par=sp_, g_perp=gq, s_perp=sq, split=gq-gp, err=float(np.hypot(sp_, sq)))
        else:
            r.update(split=float('nan'), err=float('nan'))
        return r


def stats(true, draws):
    d = np.array([x for x in draws if np.isfinite(x)])
    N = len(d)
    return dict(N=N, rank_from_top=int((d > true).sum()) + 1,
                p_hi=float((d >= true).sum()/N), p_lo=float((d <= true).sum()/N),
                p_abs=float((np.abs(d) >= abs(true)).sum()/N),
                q025=float(np.percentile(d, 2.5)), q50=float(np.percentile(d, 50)),
                q975=float(np.percentile(d, 97.5)), mean=float(d.mean()), sd=float(d.std(ddof=1)))


def word(s1, s3):
    if s1['p_hi'] < 0.01 and s3['p_hi'] < 0.01:
        return 'SPLIT FOLLOWS THE FIELD DIRECTION'
    inside = lambda s: s['p_hi'] > 0.025 and s['p_lo'] > 0.025
    if inside(s1) or inside(s3):
        return 'SPLIT NOT SPECIFIC TO THE FIELD DIRECTION'
    return 'INTERMEDIATE'


def q(x, p):
    return [float(np.percentile(x, p_)) for p_ in p]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--release', choices=('dr4', 'dr3'), required=True)
    ap.add_argument('--ndraw', type=int, default=200)
    a = ap.parse_args()
    t0 = time.time()
    rel = REL[a.release]
    csv_path = os.path.join(REPO, rel['csv'])
    os.makedirs(SCRATCH, exist_ok=True)
    lines = []
    def P(s=''):
        print(s); lines.append(s); sys.stdout.flush()

    wp = load_pipeline()
    P(f"DR4AN1 harness -- POST HOC, INFORMATION ONLY -- release {a.release.upper()}"
      + (" (an EARLIER release, comparison only, not a result)" if a.release == 'dr3' else ""))
    P(f"catalogue {rel['csv']}; pipeline {os.path.relpath(PIPE, REPO)}; ndraw {a.ndraw}")
    P("fit errors are statistical only; the registered systematic error for the main fit does not exist yet")

    # ---- run the pipeline's own main() with anisotropy_split wrapped ----
    ctxs = []
    orig = wp.anisotropy_split
    def wrapped(gN, vt, extra, mod, rng, a0, label):
        ctxs.append(dict(gN=gN.copy(), vt=vt.copy(), extra={k: v.copy() for k, v in extra.items()},
                         mod=mod, rng_state=copy.deepcopy(rng.bit_generator.state), a0=a0, label=label))
        return orig(gN, vt, extra, mod, rng, a0, label)
    wp.anisotropy_split = wrapped
    cap = io.StringIO()
    argv0 = sys.argv
    sys.argv = ['wide_binary_pipeline.py', '--catalog', rel['csv']]
    cwd0 = os.getcwd(); os.chdir(REPO)
    try:
        with contextlib.redirect_stdout(cap):
            try:
                wp.main()
            except SystemExit as e:
                exit_code = e.code
    finally:
        sys.argv = argv0; os.chdir(cwd0)
    wp.anisotropy_split = orig
    with open(os.path.join(SCRATCH, f'pipeline_main_{a.release}.log'), 'w') as f:
        f.write(cap.getvalue())
    P(f"pipeline main() exit code {exit_code}; main() wall {time.time()-t0:.1f} s")

    # ---- K0 ----
    got = cap.getvalue().splitlines()
    ref = [ln.rstrip('\n') for ln in open(os.path.join(REPO, rel['ref']))]
    ref_k = [ln for ln in ref if ln.startswith('  catalog [a0') or ln.startswith('  [aniso] catalog')]
    gotset = set(got)
    k0_lines = all(ln in gotset for ln in ref_k)
    P(f"\n[K0] committed catalogue/projected/aniso lines found verbatim in the harness run: "
      f"{sum(ln in gotset for ln in ref_k)}/{len(ref_k)} -> {'PASS' if k0_lines else 'FAIL'}")
    for ln in ref_k:
        P(f"   {'ok ' if ln in gotset else 'MISS'} {ln.strip()}")
    assert len(ctxs) == 2 and ctxs[0]['label'].endswith('canonical]') and ctxs[1]['label'].endswith('footing]')
    H = {fn: Harness(wp, c) for fn, c in zip(FOOTINGS, ctxs)}
    extra = ctxs[0]['extra']
    l, b, pa = extra['l_gal'], extra['b_gal'], extra['pa_deg']
    zpole = np.array([0., 0., 1.])
    gc = unit_lb(0., 0.)
    par_true = pipeline_true_par(extra)
    par_gen = classes_par(pa, bearing(l, b, gc, zpole))
    same_cls = bool(np.array_equal(par_true, par_gen))
    P(f"[K0] generic bearing at (0,0) gives the pipeline's class for every pair: {same_cls} "
      f"(differing pairs {int((par_true != par_gen).sum())})")
    true = {}
    k0_num = True
    for fn in FOOTINGS:
        r = H[fn].split(par_true)
        true[fn] = r
        pl = f"  {ctxs[FOOTINGS.index(fn)]['label']} proj-PARALLEL gamma_inf = {r['g_par']:.4f} +- {r['s_par']:.4f}"
        ql = f"  {ctxs[FOOTINGS.index(fn)]['label']} proj-PERPENDICULAR gamma_inf = {r['g_perp']:.4f} +- {r['s_perp']:.4f}"
        al = (f"  [aniso] {ctxs[FOOTINGS.index(fn)]['label']}: gamma_perp - gamma_par = {r['split']:+.4f} +- "
              f"{r['err']:.4f} ({r['split']/r['err']:+.2f} sigma)")
        ok = (any(x.startswith(pl) for x in ref_k) and any(x.startswith(ql) for x in ref_k)
              and any(x.startswith(al) for x in ref_k))
        k0_num &= ok
        P(f"[K0] re-classing harness, {fn}: par {r['g_par']:.4f} +- {r['s_par']:.4f} (n={r['n_par']}), "
          f"perp {r['g_perp']:.4f} +- {r['s_perp']:.4f} (n={r['n_perp']}), split {r['split']:+.4f} +- "
          f"{r['err']:.4f} -> {'matches committed lines' if ok else 'MISMATCH'}")
    K0 = k0_lines and same_cls and k0_num and exit_code == 0
    P(f"[K0] overall: {'PASS' if K0 else 'FAIL'}")
    res = dict(release=a.release, ndraw=a.ndraw, K0=dict(pass_=K0, lines=k0_lines, classes=same_cls,
               numbers=k0_num, exit_code=exit_code), true=true)
    if not K0:
        P("K0 FAILED: no further numbers reported.")
        json.dump(res, open(os.path.join(LANE, f'an1_{a.release}.json'), 'w'), indent=1)
        open(os.path.join(LANE, f'an1_{a.release}.out'), 'w').write('\n'.join(lines) + '\n')
        return 1

    # ---- N1 random directions ----
    rng1 = np.random.default_rng(SEED_N1)
    T = rng1.standard_normal((200, 3)); T /= np.linalg.norm(T, axis=1)[:, None]
    T = T[:a.ndraw]
    tl = np.degrees(np.arctan2(T[:, 1], T[:, 0])) % 360; tb = np.degrees(np.arcsin(T[:, 2]))
    n1 = {fn: [] for fn in FOOTINGS}
    pars_n1 = [classes_par(pa, bearing(l, b, t, zpole)) for t in T]
    for fn in FOOTINGS:
        for par in pars_n1:
            n1[fn].append(H[fn].split(par))
    P(f"\n[N1] {a.ndraw} directions uniform on the sphere (seed {SEED_N1}); same directions both footings")
    res['N1'] = dict(dirs_l=tl.tolist(), dirs_b=tb.tolist(), draws=n1, stats={})
    for fn in FOOTINGS:
        s = stats(true[fn]['split'], [r['split'] for r in n1[fn]])
        sa = stats(abs(true[fn]['split']), [abs(r['split']) for r in n1[fn]])
        res['N1']['stats'][fn] = dict(split=s, abs_split=sa,
                                     err_median=float(np.median([r['err'] for r in n1[fn]])))
        P(f"  {fn:11s} true split {true[fn]['split']:+.4f} +- {true[fn]['err']:.4f}; rank from top {s['rank_from_top']}/{s['N']}; "
          f"p_hi {s['p_hi']:.3f} p_lo {s['p_lo']:.3f} p_abs {s['p_abs']:.3f}; draws 2.5/50/97.5% "
          f"{s['q025']:+.4f}/{s['q50']:+.4f}/{s['q975']:+.4f}; mean {s['mean']:+.4f} sd {s['sd']:.4f}; "
          f"median quoted err of draws {res['N1']['stats'][fn]['err_median']:.4f}")
        P(f"  {fn:11s} |split|: rank from top {sa['rank_from_top']}/{sa['N']}; p(|draw| >= |true|) {sa['p_hi']:.3f}")
    # angular distance of draws from the GC axis (axis, so fold antipodes)
    ang = np.degrees(np.arccos(np.clip(np.abs(T @ gc), 0, 1)))
    res['N1']['axis_angle_from_gc_deg'] = ang.tolist()
    for fn in FOOTINGS:
        sp = np.array([r['split'] for r in n1[fn]])
        near = ang < 30
        P(f"  {fn:11s} draws within 30 deg of the GC axis: {int(near.sum())}, their mean split "
          f"{(sp[near].mean() if near.any() else float('nan')):+.4f}; draws > 60 deg away: {int((ang>60).sum())}, "
          f"mean split {sp[ang>60].mean():+.4f}")

    # ---- N2 rotation scan ----
    P("\n[N2] true direction rotated about the Galactic pole (b0 = 0), and the pole itself")
    scan = [(float(l0), 0.0) for l0 in range(0, 360, 30)] + [(0.0, 90.0)]
    res['N2'] = {fn: [] for fn in FOOTINGS}
    pars_n2 = [classes_par(pa, bearing(l, b, unit_lb(l0, b0), zpole)) for l0, b0 in scan]
    P(f"  {'l0':>5s} {'b0':>4s}  " + "  ".join(f"{fn:>26s}" for fn in FOOTINGS) + "   n_par")
    for (l0, b0), par in zip(scan, pars_n2):
        row = []
        for fn in FOOTINGS:
            r = H[fn].split(par); r.update(l0=l0, b0=b0); res['N2'][fn].append(r)
            row.append(f"{r['split']:+.4f} +- {r['err']:.4f} ({r['split']/r['err']:+.2f})")
        P(f"  {l0:5.0f} {b0:4.0f}  " + "  ".join(f"{x:>26s}" for x in row) + f"   {int(par.sum())}")

    # ---- N3 orientation shuffle ----
    rng3 = np.random.default_rng(SEED_N3)
    perms = [rng3.permutation(len(pa)) for _ in range(200)][:a.ndraw]
    gcb = bearing(l, b, gc, zpole)
    res['N3'] = dict(draws={fn: [] for fn in FOOTINGS}, stats={})
    for p_ in perms:
        par = classes_par(pa[p_], gcb)
        for fn in FOOTINGS:
            res['N3']['draws'][fn].append(H[fn].split(par))
    P(f"\n[N3] {a.ndraw} permutations of pa_deg among pairs (seed {SEED_N3}); true direction")
    for fn in FOOTINGS:
        d3 = res['N3']['draws'][fn]
        s = stats(true[fn]['split'], [r['split'] for r in d3])
        sa = stats(abs(true[fn]['split']), [abs(r['split']) for r in d3])
        res['N3']['stats'][fn] = dict(split=s, abs_split=sa, err_median=float(np.median([r['err'] for r in d3])))
        P(f"  {fn:11s} true split {true[fn]['split']:+.4f}; rank from top {s['rank_from_top']}/{s['N']}; "
          f"p_hi {s['p_hi']:.3f} p_lo {s['p_lo']:.3f} p_abs {s['p_abs']:.3f}; draws 2.5/50/97.5% "
          f"{s['q025']:+.4f}/{s['q50']:+.4f}/{s['q975']:+.4f}; mean {s['mean']:+.4f} sd {s['sd']:.4f}; "
          f"median quoted err {res['N3']['stats'][fn]['err_median']:.4f}")
        P(f"  {fn:11s} |split|: rank from top {sa['rank_from_top']}/{sa['N']}; p(|draw| >= |true|) {sa['p_hi']:.3f}")

    # ---- words ----
    P("\n[WORD] (post hoc, information only; one per footing, never pooled; statistical errors only)")
    res['words'] = {}
    for fn in FOOTINGS:
        w = word(res['N1']['stats'][fn]['split'], res['N3']['stats'][fn]['split'])
        res['words'][fn] = w
        P(f"  {a.release.upper()} {fn:11s}: {w}")

    # ---- N4 geometry ----
    rows = list(csv.DictReader(open(csv_path)))
    col = lambda k: np.array([float(r[k]) for r in rows])
    sep, dpc, M = col('sep_kAU'), col('d_pc'), col('M1_msun') + col('M2_msun')
    vp = col('v_perp_kms')
    assert np.allclose(col('pa_deg'), pa) and len(rows) == len(pa)
    P("\n[N4] sample geometry at the true direction: median [16%, 84%]")
    res['N4'] = {}
    qs = (50, 16, 84)
    for nm, sel in (('PARALLEL', par_true), ('PERPENDICULAR', ~par_true)):
        dd = dict(n=int(sel.sum()))
        for k, v in (('sep_kAU', sep), ('d_pc', dpc), ('b_gal', b), ('abs_b', np.abs(b)), ('M_tot', M),
                     ('v_perp_kms', vp), ('l_gal_wrapped', ((l + 180) % 360) - 180)):
            dd[k] = q(v[sel], qs)
        for fn, a0 in (('canonical', wp.A0_CAN), ('alt footing', wp.A0_ALT)):
            ly = np.log10(ctxs[0]['gN'][sel]/a0)
            dd[f'log10y_{fn}'] = q(ly, qs)
            dd[f'n_deep_{fn}'] = int((ly < 0.5).sum())
        res['N4'][nm] = dd
        P(f"  {nm:13s} n={dd['n']}: " + "; ".join(
            f"{k} {v[0]:.3g} [{v[1]:.3g}, {v[2]:.3g}]" for k, v in dd.items() if isinstance(v, list)))
        P(f"  {'':13s} deep (log10 y < 0.5) canonical {dd['n_deep_canonical']}, alt {dd['n_deep_alt footing']}")
    # two-sample KS-like max CDF difference for the key columns
    P("  max |CDF difference| between classes (two-sample KS D):")
    res['N4']['ks_D'] = {}
    for k, v in (('sep_kAU', sep), ('d_pc', dpc), ('abs_b', np.abs(b)), ('M_tot', M), ('l_gal', l)):
        x1, x2 = np.sort(v[par_true]), np.sort(v[~par_true])
        grid = np.concatenate([x1, x2])
        D = float(np.max(np.abs(np.searchsorted(x1, grid, 'right')/len(x1) - np.searchsorted(x2, grid, 'right')/len(x2))))
        n_eff = len(x1)*len(x2)/(len(x1)+len(x2))
        res['N4']['ks_D'][k] = dict(D=D, D_x_sqrt_neff=float(D*np.sqrt(n_eff)))
        P(f"    {k:8s} D = {D:.4f} (D sqrt(n_eff) = {D*np.sqrt(n_eff):.2f}; 1.36 is the 5 % critical value)")

    # ---- N5 frame-consistent variant ----
    ncp = unit_lb(*NCP_LB)
    par_eq = classes_par(pa, bearing(l, b, gc, ncp))
    nchg = int((par_eq != par_true).sum())
    # rotation angle between Galactic and celestial north at each star
    rot = np.degrees(bearing(l, b, ncp, zpole))
    res['N5'] = dict(n_class_changed=nchg, frac_class_changed=nchg/len(pa),
                     north_offset_deg_q=q(np.abs(((rot + 180) % 360) - 180), (16, 50, 84)))
    P(f"\n[N5] frame-consistent bearing (equatorial north, as pa_deg): pairs whose class changes "
      f"{nchg}/{len(pa)} ({nchg/len(pa):.3f}); |angle between Galactic and celestial north| at the stars, "
      f"16/50/84 %: " + "/".join(f"{x:.1f}" for x in res['N5']['north_offset_deg_q']) + " deg")
    res['N5']['true'] = {}; res['N5']['N1'] = {}
    pars_n1e = [classes_par(pa, bearing(l, b, t, ncp)) for t in T]
    for fn in FOOTINGS:
        r = H[fn].split(par_eq); res['N5']['true'][fn] = r
        dr = [H[fn].split(p_) for p_ in pars_n1e]
        s = stats(r['split'], [x['split'] for x in dr])
        res['N5']['N1'][fn] = dict(draws=dr, stats=s)
        P(f"  {fn:11s} split {r['split']:+.4f} +- {r['err']:.4f} ({r['split']/r['err']:+.2f} sigma; par n={r['n_par']}); "
          f"rank from top among the same {s['N']} N1 directions (same frame) {s['rank_from_top']}, p_hi {s['p_hi']:.3f}, "
          f"p_lo {s['p_lo']:.3f}; draws 2.5/50/97.5% {s['q025']:+.4f}/{s['q50']:+.4f}/{s['q975']:+.4f}")

    # ---- twins (DR4 only) ----
    if a.release == 'dr4':
        P("\n[TWINS] on copies of the DR4 catalogue (scratch); generator state = the DR4 footing's recorded state")
        hdr = list(rows[0].keys())
        def write_copy(name, mod_fn):
            path = os.path.join(SCRATCH, name)
            with open(path, 'w', newline='') as f:
                w_ = csv.DictWriter(f, fieldnames=hdr); w_.writeheader()
                for i, r in enumerate(rows):
                    r2 = dict(r); mod_fn(i, r2); w_.writerow(r2)
            return path
        tstar = unit_lb(*T1_AXIS)
        perp_star = ~classes_par(pa, bearing(l, b, tstar, zpole))
        deep_can = ctxs[0]['gN'] < 10**0.5 * wp.A0_CAN
        res['T1'] = {}
        t1_pass = True
        for form, plant in (('T1a_literal', perp_star), ('T1b_deep', perp_star & deep_can)):
            path = write_copy(f'{form}_dr4.csv',
                              lambda i, r2: r2.__setitem__('v_perp_kms', repr(float(r2['v_perp_kms'])*1.05)) if plant[i] else None)
            gN2, vt2, ex2 = wp.ingest_csv(path)
            assert np.array_equal(gN2, ctxs[0]['gN'])
            res['T1'][form] = dict(n_planted=int(plant.sum()), scan={})
            P(f"  {form}: v_perp x 1.05 on {int(plant.sum())} pairs (perpendicular to (l,b) = {T1_AXIS}"
              + (", and gN < 10^0.5 a0_canonical" if form.endswith('deep') else "") + ")")
            for fn in FOOTINGS:
                delta = []
                for (l0, b0), par, r0 in zip(scan, pars_n2, res['N2'][fn]):
                    r1 = H[fn].split(par, gN=gN2, vt=vt2)
                    delta.append(r1['split'] - r0['split'])
                    res['T1'][form]['scan'].setdefault(fn, []).append(dict(l0=l0, b0=b0, split_planted=r1['split'],
                                                                          err=r1['err'], split_unplanted=r0['split']))
                delta = np.array(delta)
                i_star = [i for i, s_ in enumerate(scan) if s_ == T1_AXIS][0]
                best = int(np.nanargmax(delta))
                ok = (best == i_star) and delta[i_star] >= 0.02
                if form.endswith('deep'):
                    t1_pass &= ok
                res['T1'][form][fn] = dict(delta=delta.tolist(), argmax_scan=scan[best], delta_at_axis=float(delta[i_star]),
                                           pass_=bool(ok) if form.endswith('deep') else None)
                P(f"    {fn:11s} change of split (planted - unplanted) over the scan: " +
                  " ".join(f"{s_[0]:.0f}/{s_[1]:.0f}:{d_:+.4f}" for s_, d_ in zip(scan, delta)))
                P(f"    {fn:11s} largest change at {scan[best]}; change at the planted axis {delta[i_star]:+.4f}"
                  + (f" -> {'PASS' if ok else 'FAIL'}" if form.endswith('deep') else " (literal form: reported, no weight)"))
        res['T1']['pass_'] = bool(t1_pass)
        rngt = np.random.default_rng(SEED_T2)
        pa_rand = rngt.uniform(0, 360, len(rows))
        path = write_copy('T2_random_pa_dr4.csv', lambda i, r2: r2.__setitem__('pa_deg', repr(float(pa_rand[i]))))
        gN2, vt2, ex2 = wp.ingest_csv(path)
        parT2 = pipeline_true_par(ex2)
        res['T2'] = {}
        t2_pass = True
        for fn in FOOTINGS:
            r = H[fn].split(parT2, gN=gN2, vt=vt2)
            ok = abs(r['split']) <= 2*r['err']
            t2_pass &= ok
            res['T2'][fn] = dict(r, pass_=bool(ok))
            P(f"  T2 random pa_deg (seed {SEED_T2}), {fn:11s}: split {r['split']:+.4f} +- {r['err']:.4f} "
              f"({r['split']/r['err']:+.2f} sigma) -> {'PASS' if ok else 'FAIL'}")
        res['T2']['pass_'] = bool(t2_pass)
        P(f"  twins: T1b {'PASS' if t1_pass else 'FAIL'}, T2 {'PASS' if t2_pass else 'FAIL'} -> harness "
          f"{'VALIDATED' if (t1_pass and t2_pass) else 'NOT VALIDATED'}")

    res['wall_s'] = time.time() - t0
    P(f"\nwall time {res['wall_s']:.0f} s")
    json.dump(res, open(os.path.join(LANE, f'an1_{a.release}.json'), 'w'), indent=1,
              default=lambda o: o.tolist() if hasattr(o, 'tolist') else str(o))
    open(os.path.join(LANE, f'an1_{a.release}.out'), 'w').write('\n'.join(lines) + '\n')
    return 0


if __name__ == '__main__':
    sys.exit(main())
