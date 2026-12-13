#!/usr/bin/env python3
"""QW6_GATE_SCOPE · Test 2 (G11a): the joint spatial allocation as a max-flow / min-cut.

G1 aggregate control (reproduces Astra's certified supply numbers), G2 local arithmetic,
G3 the exact two-host bound (Overlap.lean) and its Lean build, G4 the catalog + flow,
G5 the verdict, plus the K controls.

The catalog is a deterministic function of committed quantities (the record holds no spatial
catalogue): four W1 bins at the committed Tinker08 number density, each host's shell
[1, 3.5] x_ta in the record's own Delta_ta = 11.81 geometry; 216 hosts in a periodic cube of
side 6 a, a = n_tot^(-1/3). 65 catalogs: one simple-cubic lattice (the record's own
homogeneous model, the most favourable arrangement) and 64 fixed-seed Poisson catalogs
(unclustered, i.e. a LOWER bound on real clustering at these separations).

usage: python3 -B scripts/qw6gs_g11a.py
Information only; adopts nothing; changes no gate word. Footings never pooled.
"""
from __future__ import annotations

import contextlib
import io
import json
import math
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import qw6gs_common as C

OUT = []
RES = {'lane': 'QW6_GATE_SCOPE', 'test': 'G11a', 'checks': {}, 'numbers': {}}

CFG = C.REPO / 'campaign_fresh_gravity' / 'CFG556_halo_model_matter_power' / 'cfg556_halo_model.py'
SUPPLY = C.ASTRA / 'compensated_results.json'
COMP = C.ASTRA / 'compensated.json'

SEEDS = 64
N_HOST = 216
SUB = 4          # 4^3 sub-points per cell for the access fraction
SCALE = 10000    # integer flow units per Mpc^3
W_ROW = np.array([1.0, 1.0, 1.0, 0.8])
X_NODE = {'canonical': 59.486123673272104, 'alt': 59.50285020948403}


def P(s=''):
    print(s, flush=True)
    OUT.append(str(s))


def chk(name, ok, **kw):
    RES['checks'][name] = dict(ok=bool(ok), **kw)
    P(f'  CHECK {name}: {"PASS" if ok else "FAIL"} ' +
      ' '.join(f'{k}={v}' for k, v in kw.items()))


# ------------------------------------------------------------------ CFG556 mass function
def cfg():
    src = CFG.read_text()
    H = {'__file__': str(CFG), '__name__': 'cfg556_lib'}
    with contextlib.redirect_stdout(io.StringIO()):
        exec(compile(src[:src.index('def U_std():')], str(CFG), 'exec'), H)
    return H


def growth(z, H):
    from scipy.integrate import quad
    Om = H['Om']

    def E(a):
        return math.sqrt(Om / a ** 3 + 1 - Om)

    def I(a):
        return quad(lambda x: 1 / (x * E(x)) ** 3, 0, a, epsabs=0, epsrel=1e-11)[0]

    a = 1 / (1 + z)
    return E(a) * I(a) / (E(1.0) * I(1.0))


def mass_function(z, H):
    s = H['SIG'] * growth(z, H)
    fT = 0.186 * ((s / 2.57) ** -1.47 + 1) * np.exp(-1.19 / s ** 2)
    return fT * H['RHO_M'] / H['MM'] * (-H['dlns']) * H['DLM']


# ------------------------------------------------------------------ G1 / G2
def g1_g2():
    P('== G1 · aggregate control (the record\'s own supply arithmetic)')
    popf = C.LANE / '_scratch' / 'pop.npz'
    if not popf.exists():
        popf.parent.mkdir(exist_ok=True)
        r = subprocess.run([sys.executable, '-B', str(C.ASTRA / 'population.py'), str(popf)],
                           cwd=popf.parent, capture_output=True, text=True)
        chk('G1_population_ran', r.returncode == 0, rc=r.returncode)
    pop = np.load(popf)
    comp = C.jload(COMP)
    cuts = np.array(comp['log10_Mb_edges'])
    w = np.array(comp['tenths_of_XMb']) / 10.0
    ref = C.jload(SUPPLY)['supply']
    got = {}
    for f in C.FOOTS:
        for z in ('0.0', '0.3'):
            lg, weight = pop[f + 'lg'], pop[f + z]
            F = float(weight[lg >= min(pop['cut'], cuts[0])].sum())
            masses = np.array([weight[(lg >= a) & (lg < b)].sum() for a, b in zip(cuts, cuts[1:])])
            S = float(masses.sum())
            E = float(masses @ w.sum(axis=1))
            D = float(pop['DTA'])
            got[f'{f}|{z}'] = dict(
                F=F, S=S, extra=E, available=1 - F, aggregate_depletion=E / (1 - F),
                max_local_depletion=float(w.sum(axis=1).max() * (D - F) / ((1 - F) * (3.5 ** 3 - 1))),
                volume=float((F + (3.5 ** 3 - 1) * S) / D))
    devs = {k: max(abs(v[kk] - ref[k][kk]) for kk in
                   ('F', 'S', 'extra', 'available', 'aggregate_depletion',
                    'max_local_depletion', 'volume')) for k, v in got.items()}
    chk('G1_exact', max(devs.values()) == 0.0, max_dev=max(devs.values()),
        F=round(got['canonical|0.3']['F'], 6), S=round(got['canonical|0.3']['S'], 6),
        demand=round(got['canonical|0.3']['extra'], 6), available=round(got['canonical|0.3']['available'], 6))
    chk('G1_astra_rounded',
        round(got['canonical|0.3']['F'], 5) == 0.59972 and round(got['canonical|0.3']['S'], 5) == 0.24838
        and round(got['canonical|0.3']['extra'], 5) == 0.23848 and round(got['canonical|0.3']['available'], 5) == 0.40028,
        claim='F 0.59972, S 0.24838, demand 0.23848, available 0.40028 at z = 0.3')
    RES['numbers']['supply'] = got
    P(f'   z = 0.3: F {got["canonical|0.3"]["F"]:.10f}, S {got["canonical|0.3"]["S"]:.10f},'
      f' demand {got["canonical|0.3"]["extra"]:.10f}, available {got["canonical|0.3"]["available"]:.10f}')
    P(f'   z = 0  : F {got["canonical|0.0"]["F"]:.10f}, S {got["canonical|0.0"]["S"]:.10f},'
      f' demand {got["canonical|0.0"]["extra"]:.10f}, available {got["canonical|0.0"]["available"]:.10f}')
    P(f'   max local depletion {got["canonical|0.3"]["max_local_depletion"]:.10f} (z=0.3),'
      f' {got["canonical|0.0"]["max_local_depletion"]:.10f} (z=0); summed volume'
      f' {got["canonical|0.3"]["volume"]:.10f} / {got["canonical|0.0"]["volume"]:.10f}')

    P('')
    P('== G2 · local arithmetic (the record\'s debit, per epoch)')
    loc = {}
    for z in ('0.3', '0.0'):
        F = got[f'canonical|{z}']['F']
        d1 = C.debit(F, 1.0)
        d08 = C.debit(F, 0.8)
        loc[z] = dict(d1=d1, d08=d08, sum08=2 * d08, sum1=2 * d1)
        P(f'   z = {z}: debit(m=1) {d1:.10f} ({100 * d1:.2f}%); debit(m=0.8) {d08:.10f}'
          f' ({100 * d08:.2f}%); 2 x lightest {2 * d08:.10f}; 2 x heaviest {2 * d1:.10f}')
    RES['numbers']['local'] = loc
    chk('G2_lightest', abs(100 * loc['0.3']['d08'] - 53.50) < 0.01 and abs(100 * loc['0.0']['d08'] - 69.13) < 0.01,
        z03=round(100 * loc['0.3']['d08'], 3), z0=round(100 * loc['0.0']['d08'], 3),
        claim='53.50% at z = 0.3, 69.13% at z = 0')
    chk('G2_two_withdrawals', all(v['sum08'] > 1 and v['sum1'] > 1 for v in loc.values()),
        sum08_03=round(loc['0.3']['sum08'], 4), sum08_0=round(loc['0.0']['sum08'], 4))
    chk('G2_max_local', abs(loc['0.3']['d1'] - got['canonical|0.3']['max_local_depletion']) < 1e-15
        and abs(loc['0.0']['d1'] - got['canonical|0.0']['max_local_depletion']) < 1e-15,
        d1_03=round(loc['0.3']['d1'], 10), d1_0=round(loc['0.0']['d1'], 10))
    return got, comp


# ------------------------------------------------------------------ G3
def g3(got):
    P('')
    P('== G3 · the exact two-host bound (Overlap.lean equal_capacity)')
    bound = {}
    for z in ('0.3', '0.0'):
        F = got[f'canonical|{z}']['F']
        d, cmax = C.two_host_bound(F, 1.0)
        bound[z] = dict(d=d, cmax=cmax)
        P(f'   z = {z}: c_max = 2 - 2 d = 2 - 2 x {d:.10f} = {cmax:.12f}  (rounded {cmax:.4f})')
    RES['numbers']['bound'] = bound
    chk('G3_unrounded', abs(bound['0.3']['cmax'] - 0.6624033712161149) < 1e-10
        and abs(bound['0.0']['cmax'] - 0.2717586183194576) < 1e-10,
        cmax_03=round(bound['0.3']['cmax'], 10), cmax_0=round(bound['0.0']['cmax'], 10),
        rounded_03=round(bound['0.3']['cmax'], 4), rounded_0=round(bound['0.0']['cmax'], 4))
    for z in ('0.3', '0.0'):
        d, c_star = bound[z]['d'], bound[z]['cmax']
        lo, hi = 0.0, 2.0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            c = 1 - 0.75 * mid + mid ** 3 / 16.0
            if c > c_star:
                lo = mid
            else:
                hi = mid
        x = 0.5 * (lo + hi)          # centre separation in units of R (equal shells, R = 1)
        union = C.shell_union(0.0, 1.0, 0.0, 1.0, x)
        ok = abs(union / C.shell_volume(0.0, 1.0) - (2 - c_star)) < 1e-12
        chk(f'G3_geometry|{z}', ok and abs((2 * d * C.shell_volume(0, 1)) / union - 1.0) < 1e-10,
            s_over_R=round(x, 6), union_over_V=round(union / C.shell_volume(0, 1), 12))
    r = subprocess.run([sys.executable, '-B', str(Path(__file__).resolve().parent / 'qw6gs_lean.py'),
                        '/tmp/qw6gs_lean_build'], capture_output=True, text=True)
    lean_ok = r.returncode == 0 and 'QW6GS LEAN BUILD OK' in r.stdout
    chk('G3_lean', lean_ok, rc=r.returncode,
        axioms=[ln.split(':')[1].strip() for ln in r.stdout.splitlines() if 'depends on axioms' in ln][:6])
    return bound


# ------------------------------------------------------------------ G4 catalog
def bin_table(z, H, comp, X, share=C.SHARE):
    W = mass_function(z, H)
    h5 = H['h']
    rho = H['RHO_M'] * h5 ** 2                     # M_sun / Mpc^3
    Mb = (H['MTA'] / h5) / ((1 + 1 / share) * X)   # M_sun
    lg = np.log10(Mb)
    edges = comp['log10_Mb_edges']
    out = []
    for a, b in zip(edges, edges[1:]):
        sel = (lg >= a) & (lg < b)
        n = float(W[sel].sum()) * h5 ** 3          # Mpc^-3
        mass = float((W[sel] * Mb[sel]).sum() / W[sel].sum())
        Mta = (1 + 1 / share) * X * mass
        Vta = Mta / (C.DTA * rho)
        Rta = (3 * Vta / (4 * math.pi)) ** (1 / 3)
        out.append(dict(lg_lo=a, lg_hi=b, n=n, Mb=mass, Mta=Mta, Vta=Vta, Rta=Rta,
                        Rin=Rta, Rout=3.5 * Rta, Vshell=41.875 * Vta))
    return out, rho


def assign_bins(counts, order):
    frac = np.array(counts, float)
    cum = np.cumsum(frac) / frac.sum()
    u = np.mod(order.astype(float) * (math.sqrt(5) - 1) / 2, 1.0)
    ids = np.searchsorted(cum, u, side='right')
    return np.minimum(ids, len(counts) - 1)


def make_catalog(z, X, comp, H, kind, seed):
    bins, rho = bin_table(z, H, comp, X)
    n_tot = sum(b['n'] for b in bins)
    a = n_tot ** (-1 / 3)
    L = 6 * a
    if kind == 'lattice':
        g = (np.arange(6) + 0.5) * a
        pos = np.stack(np.meshgrid(g, g, g, indexing='ij'), -1).reshape(-1, 3)
        order = np.arange(len(pos))
    else:
        rng = np.random.default_rng(seed)
        pos = rng.uniform(0.0, L, size=(N_HOST, 3))
        order = np.argsort(rng.standard_normal(N_HOST), kind='stable')
    ids = assign_bins([b['n'] for b in bins], order)
    Rin = np.array([bins[i]['Rin'] for i in ids])
    Rout = np.array([bins[i]['Rout'] for i in ids])
    V = np.array([bins[i]['Vshell'] for i in ids])
    return dict(bins=bins, n_tot=n_tot, a=a, L=L, pos=pos, ids=ids, Rin=Rin, Rout=Rout, V=V)


def demands(cat, F):
    return np.array([W_ROW[i] * C.debit(F, 1.0) * cat['bins'][i]['Vshell'] for i in cat['ids']])


def dist_matrix(cat):
    d = cat['pos'][:, None, :] - cat['pos'][None, :, :]
    d -= cat['L'] * np.round(d / cat['L'])
    return np.sqrt((d * d).sum(axis=2))


def exact_pairs(cat, F):
    dm = dist_matrix(cat)
    dem = demands(cat, F)
    N = len(dem)
    Rout, Rin = cat['Rout'], cat['Rin']
    reach = dm < (Rout[:, None] + Rout[None, :])
    fails, worst = [], None
    for i in range(N):
        for j in np.where(reach[i])[0]:
            if j <= i:
                continue
            s = float(dm[i, j])
            U = C.shell_union(Rin[i], Rout[i], Rin[j], Rout[j], s)
            need = float(dem[i] + dem[j])
            margin = U - need
            rec = dict(i=int(i), j=int(j), s=s, margin=margin, union=U, need=need,
                       c=float(C.overlap_fraction(Rin[i], Rout[i], Rin[j], Rout[j], s)),
                       bin_i=int(cat['ids'][i]), bin_j=int(cat['ids'][j]),
                       Ri=float(Rout[i]), Rj=float(Rout[j]))
            if worst is None or margin < worst['margin']:
                worst = rec
            if margin < -1e-9 * U:
                fails.append(rec)
    fails.sort(key=lambda r: r['margin'])
    return dict(n_pairs_fail=len(fails), worst=worst, fails=fails[:6])


def flow_solve(cat, F, sub=SUB, cells_per_a=6, drop_cap=False, zero=False):
    pos, L = cat['pos'], cat['L']
    a = cat['a']
    h = a / cells_per_a
    m = int(round(L / h))
    g = (np.arange(m) + 0.5) * h
    centres = np.stack(np.meshgrid(g, g, g, indexing='ij'), -1).reshape(-1, 3)
    ncell = len(centres)
    o = ((np.arange(sub) + 0.5) / sub - 0.5) * h
    suboff = np.stack(np.meshgrid(o, o, o, indexing='ij'), -1).reshape(-1, 3)
    dem = demands(cat, F) if not zero else np.zeros(len(cat['pos']))
    tot = float(dem.sum())
    N = len(pos)
    S, T = 0, 1 + N + ncell
    nodes = T + 1
    edges = []
    cover = np.zeros((N, ncell), dtype=np.int32)
    for i in range(N):
        d = centres - pos[i]
        d -= L * np.round(d / L)
        dist = np.sqrt((d * d).sum(axis=1))
        cand = np.where((dist <= cat['Rout'][i] + 0.9 * h) &
                        (dist >= max(0.0, cat['Rin'][i] - 0.9 * h)))[0]
        if not len(cand):
            continue
        pts = centres[cand][:, None, :] + suboff[None, :, :]
        dd = pts - pos[i]
        dd -= L * np.round(dd / L)
        r = np.sqrt((dd * dd).sum(axis=2))
        frac = ((r >= cat['Rin'][i]) & (r <= cat['Rout'][i])).sum(axis=1) / len(suboff)
        keep = frac > 0
        for c, fr in zip(cand[keep], frac[keep]):
            cover[i, c] = int(round(fr * len(suboff)))
            edges.append((1 + i, 1 + N + int(c), max(1, int(round(fr * h ** 3 * SCALE)))))
    cap = int(round(h ** 3 * SCALE))
    for c in range(ncell):
        edges.append((1 + N + c, T, cap if not drop_cap else 10 ** 9))
    host_cap = 0
    for i in range(N):
        ci = max(1, int(round(dem[i] * SCALE))) if tot > 0 else 0
        if ci:
            edges.append((S, 1 + i, ci))
            host_cap += ci
    val, flow, graph = C.build_flow(nodes, edges, S, T)
    # flow on the cell -> sink edge only: the row sum is net of the reverse edges and is 0
    out_cell = np.asarray(flow[1 + N:1 + N + ncell, T].todense()).ravel().astype(np.int64)
    over = out_cell - cap
    saturated = val >= host_cap
    # unsatisfied hosts: source edge not saturated
    src_flow = np.asarray(flow[S, 1:1 + N].todense()).ravel() if hasattr(flow[S, 1:1 + N], 'todense') else np.asarray(flow[S, 1:1 + N]).ravel()
    unsat = [i for i in range(N) if int(round(src_flow[i])) < max(1, int(round(dem[i] * SCALE))) - 1]
    unsat_dem = float(sum(max(0.0, dem[i] - src_flow[i] / SCALE) for i in unsat))
    return dict(flow=val, demand=host_cap, tot_dem=tot, saturated=bool(saturated),
                n_over=int((over > 1).sum()), max_over=float(over.max()), cover=cover,
                h=h, ncell=ncell, cap=cap, dem=dem, unsat=len(unsat), unsat_dem=unsat_dem,
                multiplicity=float(cover.sum(axis=0).max() / 64.0))


def g4(got, comp, H):
    P('')
    P('== G4 · the committed halo/void catalog and the joint spatial allocation')
    P('   hosts: four W1 bins, Tinker08 number density; shells [1, 3.5] x_ta in the record\'s')
    P('   Delta_ta = 11.81 geometry; 216 hosts in a periodic cube of side 6 a, a = n_tot^(-1/3).')
    res = {}
    for z in ('0.3', '0.0'):
        bins, rho = bin_table(float(z), H, comp, X_NODE['canonical'])
        P(f'   z = {z}: ' + ' | '.join(
            f'bin{i + 1} n {b["n"]:.6e}, <log Mb> {math.log10(b["Mb"]):.3f},'
            f' R_ta {b["Rta"]:.4f}, R_out {b["Rout"]:.4f} Mpc' for i, b in enumerate(bins)))
        n_tot = sum(b['n'] for b in bins)
        P(f'      n_tot {n_tot:.6e} Mpc^-3, a {n_tot ** (-1 / 3):.4f} Mpc, sum n V_shell'
          f' {sum(b["n"] * b["Vshell"] for b in bins):.6f}')
        RES['numbers'][f'bins|{z}'] = [{k: float(v) for k, v in b.items()} for b in bins]
    for z in ('0.3', '0.0'):
        F = got[f'canonical|{z}']['F']
        for f in C.FOOTS:
            cat = make_catalog(float(z), X_NODE[f], comp, H, 'lattice', 0)
            lat = flow_solve(cat, F)
            pl = exact_pairs(cat, F)
            chk(f'G4_lattice|{z}|{f}', lat['saturated'] and lat['n_over'] == 0 and pl['n_pairs_fail'] == 0,
                flow=lat['flow'], demand=lat['demand'], cells_over=lat['n_over'],
                pair_fails=pl['n_pairs_fail'],
                worst_margin=round(pl['worst']['margin'], 3) if pl['worst'] else None)
            res[f'lattice|{z}|{f}'] = dict(flow=lat['flow'], demand=lat['demand'], saturated=lat['saturated'],
                                           cells_over=lat['n_over'], max_over=lat['max_over'],
                                           multiplicity=lat['multiplicity'],
                                           pair_fails=pl['n_pairs_fail'], worst=pl['worst'])
            nbad, margins, pairs = 0, [], []
            worst_seed, worst_rec = None, None
            for seed in range(SEEDS):
                cp = make_catalog(float(z), X_NODE[f], comp, H, 'poisson', seed)
                pr = exact_pairs(cp, F)
                margins.append(pr['worst']['margin'])
                pairs.append(pr['n_pairs_fail'])
                if pr['n_pairs_fail']:
                    nbad += 1
                    if worst_rec is None or pr['fails'][0]['margin'] < worst_rec['fails'][0]['margin']:
                        worst_seed, worst_rec = seed, pr
            s0 = exact_pairs(make_catalog(float(z), X_NODE[f], comp, H, 'poisson', 0), F)
            f0 = flow_solve(make_catalog(float(z), X_NODE[f], comp, H, 'poisson', 0), F)
            agree = (s0['n_pairs_fail'] > 0) == (not f0['saturated'])
            chk(f'G4_flow_vs_pairs|{z}|{f}', agree,
                pair_fails_seed0=s0['n_pairs_fail'], flow_saturated=f0['saturated'],
                flow=f0['flow'], demand=f0['demand'], cells_over=f0['n_over'])
            res[f'poisson|{z}|{f}'] = dict(seeds=SEEDS, deficient_seeds=nbad,
                                           pair_fail_median=float(np.median(pairs)),
                                           pair_fail_max=max(pairs),
                                           worst_margin=float(np.min(margins)),
                                           worst_seed=worst_seed, worst=worst_rec,
                                           seed0=dict(pairs=s0['n_pairs_fail'], flow=f0['flow'],
                                                      demand=f0['demand'], saturated=f0['saturated'],
                                                      cells_over=f0['n_over'], unsat=f0['unsat'],
                                                      unsat_dem=f0['unsat_dem']))
            P(f'   [{z}|{f}] lattice: flow {lat["flow"]}/{lat["demand"]} units, cells over'
              f' {lat["n_over"]}, pair fails {pl["n_pairs_fail"]}, worst pair margin'
              f' {pl["worst"]["margin"]:+.2f} Mpc^3 at overlap fraction {pl["worst"]["c"]:.4f}'
              f' (ceiling {RES["numbers"]["bound"][z]["cmax"]:.4f}), max cell multiplicity {lat["multiplicity"]:.2f}')
            P(f'   [{z}|{f}] Poisson: {nbad}/{SEEDS} catalogs with a deficient exact pair cut'
              f' (median pair fails {int(np.median(pairs))}); seed 0 flow {f0["flow"]}/{f0["demand"]}'
              f' saturates={f0["saturated"]}, {f0["unsat"]} hosts unsatisfied,'
              f' unsatisfied demand {f0["unsat_dem"]:.2f} Mpc^3; worst pair margin {np.min(margins):+.2f} Mpc^3')
    RES['numbers']['catalog'] = res
    return res


def k_controls(got, comp, H, res):
    P('')
    P('== K controls')
    F = got['canonical|0.3']['F']
    d, cmax = C.two_host_bound(F, 1.0)
    # K2: the equal-shell pair criterion reproduces c <= 2 - 2d on both sides of the bound
    V = C.shell_volume(0.0, 1.0)
    ok2 = True
    for eps in (-1e-6, +1e-6):
        c = cmax + eps
        lo, hi = 0.0, 2.0
        for _ in range(200):
            mid = 0.5 * (lo + hi)
            if 1 - 0.75 * mid + mid ** 3 / 16.0 > c:
                lo = mid
            else:
                hi = mid
        s = 0.5 * (lo + hi)
        U = C.shell_union(0.0, 1.0, 0.0, 1.0, s)
        infeasible = 2 * d * V > U
        ok2 = ok2 and (infeasible == (eps > 0))
    chk('K2_pair_bound_sides', ok2, cmax=round(cmax, 10))
    # K3: union volume vs deterministic Monte Carlo
    rng = np.random.default_rng(7)
    ok3 = True
    rel = []
    for R1, R2, s in ((1.0, 0.6, 1.2), (1.0, 1.0, 1.1), (2.0, 1.0, 0.7)):
        n = 400000
        mx = max(R1, s + R2)
        lo = np.array([min(-R1, s - R2), -mx, -mx])
        hi = np.array([mx, mx, mx])
        vol_box = float(np.prod(hi - lo))
        p = rng.uniform(lo, hi, (n, 3))
        ina = (p * p).sum(1) <= R1 * R1
        inb = ((p - np.array([s, 0, 0])) ** 2).sum(1) <= R2 * R2
        est = vol_box * float((ina | inb).mean())
        exact = C.shell_union(0.0, R1, 0.0, R2, s)
        rel.append(abs(est / exact - 1))
        ok3 = ok3 and rel[-1] < 5e-3
    chk('K3_union_volume', ok3, rel=[round(r, 5) for r in rel])
    # K4: zero demand -> flow 0
    cat = make_catalog(0.3, X_NODE['canonical'], comp, H, 'lattice', 0)
    z0 = flow_solve(cat, F, zero=True)
    chk('K4_zero_demand', z0['flow'] == 0 and z0['n_over'] == 0, flow=z0['flow'])
    # K5: a planted deficient pair is caught
    planted = dict(cat)
    planted['pos'] = cat['pos'].copy()
    same = [j for j in range(len(cat['ids'])) if cat['ids'][j] == cat['ids'][0] and j != 0]
    planted['pos'][same[0]] = planted['pos'][0]
    p5 = exact_pairs(planted, F)
    f5 = flow_solve(planted, F)
    chk('K5_planted', p5['n_pairs_fail'] > 0 and not f5['saturated'],
        pair_fails=p5['n_pairs_fail'], flow=f5['flow'], demand=f5['demand'])
    # K6: conservation on the lattice at z = 0.3
    chk('K6_conservation', res['lattice|0.3|canonical']['flow'] == res['lattice|0.3|canonical']['demand'],
        flow=res['lattice|0.3|canonical']['flow'], demand=res['lattice|0.3|canonical']['demand'])
    # K8 (added after the freeze, DEPARTURES D6): grid refinement h = a/6, a/9, a/12
    lat9 = flow_solve(cat, F, cells_per_a=9)
    p9 = exact_pairs(cat, F)
    chk('K8_refine', (lat9['saturated'] == res['lattice|0.3|canonical']['saturated'])
        and (lat9['n_over'] == 0) and (lat9['demand'] == res['lattice|0.3|canonical']['demand']),
        flow9=lat9['flow'], demand9=lat9['demand'], cells9=lat9['ncell'],
        pairs9=p9['n_pairs_fail'])
    # the deficient catalog under refinement: the deficit must not shrink away
    cat0 = make_catalog(0.3, X_NODE['canonical'], comp, H, 'poisson', 0)
    defs = []
    for cpa in (6, 9, 12):
        rr = flow_solve(cat0, F, cells_per_a=cpa)
        defs.append(round((rr['demand'] - rr['flow']) / SCALE, 2))
    chk('K8_deficient_refines', defs[1] >= defs[0] * 0.95 and defs[2] >= defs[1] * 0.95,
        deficit_Mpc3_by_h=defs)


def main():
    t0 = time.time()
    P('QW6_GATE_SCOPE · Test 2 (G11a): the joint spatial allocation, max-flow/min-cut')
    P('Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.')
    P('Footings canonical and alt are computed and reported separately; never pooled.')
    P('')
    H = cfg()
    chk('K_cfg_w', float(np.max(np.abs(mass_function(0.0, H) / H['W_M'] - 1))) < 1e-12,
        max_rel=float(np.max(np.abs(mass_function(0.0, H) / H['W_M'] - 1))))
    got, comp = g1_g2()
    g3(got)
    res = g4(got, comp, H)
    k_controls(got, comp, H, res)
    P('')

    agg_ok = all(RES['checks'][k]['ok'] for k in ('G1_exact', 'G1_astra_rounded'))
    loc_ok = all(RES['checks'][k]['ok'] for k in ('G2_lightest', 'G2_two_withdrawals', 'G2_max_local'))
    bnd_ok = all(RES['checks'][k]['ok'] for k in RES['checks'] if k.startswith('G3'))
    lat = {k: v for k, v in res.items() if k.startswith('lattice')}
    poi = {k: v for k, v in res.items() if k.startswith('poisson')}
    lat_ok = all(v['saturated'] and v['cells_over'] == 0 and v['pair_fails'] == 0 for v in lat.values())
    poi_bad = {k: v['deficient_seeds'] for k, v in poi.items()}
    if not (agg_ok and loc_ok and bnd_ok):
        verdict = 'CONTRADICTED'
    elif lat_ok and all(v == 0 for v in poi_bad.values()):
        verdict = 'PASS'
    else:
        verdict = 'NO-GO'
    RES['verdict'] = verdict
    RES['numbers']['verdict_basis'] = dict(aggregate=agg_ok, local=loc_ok, bound=bnd_ok,
                                           lattice_ok=lat_ok, poisson_deficient=poi_bad)
    P(f'TEST 2 (G11a): {verdict}')
    P(f'   aggregate {agg_ok}, local arithmetic {loc_ok}, exact bound {bnd_ok};'
      f' homogeneous lattice saturates {lat_ok}; deficient Poisson seeds {poi_bad}')
    if verdict == 'NO-GO':
        for k, v in poi.items():
            if not v['worst']:
                continue
            w = v['worst']['fails'][0]
            P(f'   deficient cut [{k}]: hosts {w["i"]} and {w["j"]} (bins {w["bin_i"] + 1}, {w["bin_j"] + 1})'
              f' at s {w["s"]:.4f} Mpc; shell radii {w["Ri"]:.3f} / {w["Rj"]:.3f};'
              f' overlap fraction {w["c"]:.4f}; demand {w["need"]:.3f} vs union inventory'
              f' {w["union"]:.3f} Mpc^3, deficit {-w["margin"]:.3f}')
    RES['wall_s'] = round(time.time() - t0, 1)
    return RES


if __name__ == '__main__':
    res = main()
    (C.LANE / 'QW6GS_G11A.out').write_text('\n'.join(OUT) + '\n' + C.TERM + '\n')
    jf = C.LANE / 'QW6_GATE_SCOPE_results.json'
    old = C.jload(jf) if jf.exists() else {}
    old['g11a'] = res
    old['termination'] = C.TERM
    jf.write_text(json.dumps(old, indent=1, allow_nan=False) + '\n')
    print(C.TERM)
