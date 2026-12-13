#!/usr/bin/env python3
"""QW7_TWOFLUID_BOGOLIUBOV / R2 / scripts / r2_clause_b.py — R2 clause (b): QW6_GATE_SCOPE's
fixed-radius max-flow catalog rerun with each host's demand reduced by the quasiparticle mass its
own model (S) supplies in situ (DEPARTURES RD3-RD7).

The catalog, the exact pair cuts and the flow are QW6_GATE_SCOPE's committed functions, imported
read-only (scripts/qw6gs_g11a.py); only the in-memory `demands` is wrapped. population.py is
rerun into R2/_scratch/. usage (from R2/): nice -n 10 python3 -B scripts/r2_clause_b.py
writes R2/R2_CLAUSE_B.out and R2/_scratch/r2b_clause.json
Information only; adopts nothing; changes no gate word. Footings never pooled.
"""
import json
import math
import os
import runpy
import subprocess
import sys
import time
from pathlib import Path

for _k in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'VECLIB_MAXIMUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[_k] = '2'
import numpy as np

HERE = Path(__file__).resolve().parent
R2 = HERE.parent
REPO = HERE.parents[4]
QW6 = REPO / 'qwen_4_push' / 'AGENTS_2026_12_12' / 'QW6_GATE_SCOPE' / 'scripts'
sys.path.insert(0, str(QW6))
sys.dont_write_bytecode = True
import qw6gs_common as C      # noqa: E402
import qw6gs_g11a as Q        # noqa: E402

TERM = C.TERM
T0 = time.time()
LOG = []


def P(s=''):
    LOG.append(str(s))
    print(s, flush=True)


VC_STAR = 250.0
VC_GRID = [250.0 + 10.0 * i for i in range(14)]
SEEDS = Q.SEEDS
KPC = 3.0856775814913673e19
G_KPC = 4.30091e-6
RGKD = REPO / 'closure_2026_11_29' / 'RGK1_kids_stack_rows_adopted_rule'
RGK = runpy.run_path(str(RGKD / 'rgk1_layout_eval.py'))
NODES = dict(np.load(RGKD / 'rgk1_layout.npz'))
FOOT_IX = {'canonical': 0, 'alt': 1}
COMP = C.jload(Q.COMP)
WTAB = np.array(COMP['tenths_of_XMb'], float) / 10.0
SE = np.array(COMP['shell_edges'], float)
RES = dict(lane='QW7_TWOFLUID_BOGOLIUBOV', regime='R2', clause='b', v_c_star=VC_STAR, v_c_grid=VC_GRID,
           controls={}, hosts={}, graded={}, sensitivity={}, info={})

P('=' * 100)
P('QW7_TWOFLUID_BOGOLIUBOV R2 (G11a) clause (b): QW6_GATE_SCOPE max-flow catalog, demand reduced by')
P('the in-situ quasiparticle supply of each host\'s own model (S)')
P('=' * 100)

# ------------------------------------------------------------------ population F (RD5)
popf = R2 / '_scratch' / 'pop.npz'
if not popf.exists():
    r = subprocess.run([sys.executable, '-B', str(C.ASTRA / 'population.py'), str(popf)],
                       cwd=str(popf.parent), capture_output=True, text=True)
    P(f'population.py rerun into R2/_scratch: exit {r.returncode}')
    if r.returncode:
        raise SystemExit(r.stdout[-2000:] + r.stderr[-2000:])
pop = np.load(popf)
cuts = np.array(COMP['log10_Mb_edges'])
FPOP = {}
for f in C.FOOTS:
    for z in ('0.0', '0.3'):
        lg, w = pop[f + 'lg'], pop[f + z]
        FPOP[f'{f}|{z}'] = float(w[lg >= min(pop['cut'], cuts[0])].sum())
P('population F: ' + ', '.join(f'{k} {v:.10f}' for k, v in FPOP.items()) + '  (LENSING.md supply F = 0.56178, printed only)')
RES['info']['F_population'] = FPOP
H = Q.cfg()


def node_at(f, lg, z):
    i = int(np.argmin(abs(NODES['LMG'] - lg)))
    j = int(np.argmin(abs(NODES['ZG'] - z)))
    return RGK['node_params'](NODES, FOOT_IX[f], 0, i, j), float(NODES['LMG'][i]), float(NODES['ZG'][j])


def host_supply(f, z, X):
    """Per catalog bin: v_vir, M_d,tot, and per-shell in-situ numbers (RD3, RD4)."""
    bins, _ = Q.bin_table(z, H, COMP, X)
    out = []
    for i, b in enumerate(bins):
        lg = math.log10(b['Mb'])
        p, lgn, zn = node_at(f, lg, z)
        xta = p['xta']
        rM_kpc = p['rM'] / KPC
        Md = float(RGK['M3'](p, np.array([3.5 * xta]))[0])
        Rout = 3.5 * xta * rM_kpc
        v = math.sqrt(G_KPC * b['Mb'] * (1.0 + Md) / Rout)
        a, bb = SE[:-1] * xta, SE[1:] * xta
        dM3 = RGK['M3'](p, bb) - RGK['M3'](p, a)
        dqp = Md * (SE[1:] - SE[:-1]) / 3.5
        out.append(dict(bin=i + 1, lgMb=lg, node_lg=lgn, node_z=zn, X=float(p['X']), xta=xta,
                        rM_kpc=rM_kpc, R_out_kpc=Rout, Md=Md, v_vir=v, w=WTAB[i].tolist(),
                        dM3=dM3.tolist(), dqp=dqp.tolist()))
    return out


def ratios(hs, vc, reading):
    r = []
    for h in hs:
        fn = min(1.0, (h['v_vir'] / vc) ** 3)
        dem = np.array(h['w']) * h['X']
        tot = float(dem.sum())
        if reading == 'primary':
            s = fn * (np.array(h['dqp']) - np.array(h['dM3']))
            rem = float(np.maximum(0.0, dem - s).sum())
        elif reading == 'gross':
            s = fn * np.array(h['dqp'])
            rem = float(np.maximum(0.0, dem - s).sum())
        elif reading == 'donor':
            rem = max(0.0, tot - fn * h['Md'] * 2.5 / 3.5)
        elif reading == 'none':
            rem = tot
        else:
            raise KeyError(reading)
        r.append(rem / tot if tot > 0 else 1.0)
    return np.array(r)


ORIG_DEMANDS = Q.demands


def run_catalog(z, f, F, X, ratio, flow=False):
    Q.demands = lambda cat, FF: ORIG_DEMANDS(cat, FF) * ratio[cat['ids']]
    try:
        nbad, margins, pairs = 0, [], []
        for seed in range(SEEDS):
            cp = Q.make_catalog(z, X, COMP, H, 'poisson', seed)
            pr = Q.exact_pairs(cp, F)
            margins.append(pr['worst']['margin'])
            pairs.append(pr['n_pairs_fail'])
            nbad += 1 if pr['n_pairs_fail'] else 0
        res = dict(deficient=nbad, seeds=SEEDS, worst_margin=float(min(margins)),
                   pair_fail_median=float(np.median(pairs)), pair_fail_max=int(max(pairs)))
        if flow:
            fs = Q.flow_solve(Q.make_catalog(z, X, COMP, H, 'poisson', 0), F)
            res['seed0_flow'] = dict(flow=fs['flow'], demand=fs['demand'], saturated=fs['saturated'],
                                     unsat=fs['unsat'], cells_over=fs['n_over'])
        return res
    finally:
        Q.demands = ORIG_DEMANDS


# ------------------------------------------------------------------ control: committed comparators
P('')
P('[control] unreduced demand reproduces QW6_GATE_SCOPE (F = canonical population F, as committed)')
ctrl_ok = True
for z, exp_bad, exp_c in ((0.3, 56, 0.6624033712), (0.0, 64, 0.2717586183)):
    zk = f'{z:.1f}'
    Fc = FPOP[f'canonical|{zk}']
    d, cmax = C.two_host_bound(Fc, 1.0)
    for f in C.FOOTS:
        r = run_catalog(z, f, Fc, Q.X_NODE[f], np.ones(4))
        ok = r['deficient'] == exp_bad and abs(cmax - exp_c) < 1e-10
        ctrl_ok &= ok
        RES['controls'][f'{zk}|{f}'] = dict(**r, c_max=cmax, ok=bool(ok))
        P(f'  z {zk} {f:<9s}: deficient {r["deficient"]}/{SEEDS} (committed {exp_bad}/64), c_max {cmax:.10f} '
          f'(committed {exp_c}), worst margin {r["worst_margin"]:+.2f} Mpc^3 -> {"PASS" if ok else "FAIL"}')
RES['controls']['pass'] = bool(ctrl_ok)
P(f'  CONTROL (b): {"PASS" if ctrl_ok else "FAIL"}')

# ------------------------------------------------------------------ hosts
P('')
P('[hosts] catalog bins: device node (RGK1 grid, variant c), R_out = 3.5 x_ta, v_vir, f_norm at 250')
HS = {}
for z in (0.3, 0.0):
    for f in C.FOOTS:
        hs = host_supply(f, z, Q.X_NODE[f])
        HS[(z, f)] = hs
        for h in hs:
            fn = min(1.0, (h['v_vir'] / VC_STAR) ** 3)
            h['f_norm_250'] = fn
            P(f'  z {z:.1f} {f:<9s} bin {h["bin"]}: log10 M_b {h["lgMb"]:.4f} (node {h["node_lg"]:.2f}, z {h["node_z"]:.2f}),'
              f' R_out {h["R_out_kpc"] / 1e3:.4f} Mpc, M_d,tot/M_b {h["Md"]:.4f}, v_vir {h["v_vir"]:.3f} km/s,'
              f' f_norm {fn:.6f}')
            s = fn * (np.array(h['dqp']) - np.array(h['dM3']))
            P('       per shell [0.12..0.80] x_ta: demand w_k X ' + ' '.join(f'{x:.3f}' for x in np.array(h['w']) * h['X'])
              + ' | net in-situ s_k ' + ' '.join(f'{x:+.4f}' for x in s) + ' (M_b)')
        RES['hosts'][f'{z:.1f}|{f}'] = hs

# ------------------------------------------------------------------ graded (primary, v_c* = 250)
P('')
P('[R2 (b)] graded: primary reading RD3, v_c* = 250 km/s, F = each footing\'s own population F;')
P('         pass = zero deficient cuts in 64/64 at z = 0.3 and at z = 0, both footings')
word = {}
for f in C.FOOTS:
    ok_f = True
    for z in (0.3, 0.0):
        zk = f'{z:.1f}'
        F = FPOP[f'{f}|{zk}']
        rat = ratios(HS[(z, f)], VC_STAR, 'primary')
        r = run_catalog(z, f, F, Q.X_NODE[f], rat, flow=True)
        d, cmax = C.two_host_bound(F, 1.0)
        cm = [2.0 - 2.0 * d * Q.W_ROW[i] * rat[i] for i in range(4)]
        ok = r['deficient'] == 0
        ok_f &= ok
        RES['graded'][f'{zk}|{f}'] = dict(**r, F=F, ratio=rat.tolist(), c_max_equal_pair=cm, passed=bool(ok))
        P(f'  z {zk} {f:<9s}: demand ratio per bin {", ".join(f"{x:.6f}" for x in rat)}; deficient '
          f'{r["deficient"]}/{SEEDS}; worst margin {r["worst_margin"]:+.2f} Mpc^3; seed-0 flow '
          f'{r["seed0_flow"]["flow"]}/{r["seed0_flow"]["demand"]} saturated={r["seed0_flow"]["saturated"]}; '
          f'equal-pair c_max per bin {", ".join(f"{x:.4f}" for x in cm)} -> {"PASS" if ok else "FAIL"}')
    word[f] = 'PASS' if ok_f else 'FAIL'
    P(f'  R2 (b) {f}: {word[f]}')
RES['word'] = word

# ------------------------------------------------------------------ readings (b-ii), (b-iii) at 250
P('')
P('[information] alternative readings at v_c = 250 (NOT graded, DEPARTURES RD3)')
for reading in ('gross', 'donor'):
    for f in C.FOOTS:
        for z in (0.3, 0.0):
            zk = f'{z:.1f}'
            F = FPOP[f'{f}|{zk}']
            rat = ratios(HS[(z, f)], VC_STAR, reading)
            r = run_catalog(z, f, F, Q.X_NODE[f], rat)
            RES['info'][f'{reading}|{zk}|{f}'] = dict(**r, ratio=rat.tolist())
            P(f'  {reading:<6s} z {zk} {f:<9s}: ratio {", ".join(f"{x:.6f}" for x in rat)}; deficient '
              f'{r["deficient"]}/{SEEDS}; worst margin {r["worst_margin"]:+.2f}')

# ------------------------------------------------------------------ sensitivity
P('')
P('[sensitivity, printed not gated] primary reading, v_c = 250..380 step 10')
for vc in VC_GRID:
    parts = []
    for f in C.FOOTS:
        for z in (0.3, 0.0):
            zk = f'{z:.1f}'
            if vc == VC_STAR:
                r = RES['graded'][f'{zk}|{f}']
            else:
                F = FPOP[f'{f}|{zk}']
                r = run_catalog(z, f, F, Q.X_NODE[f], ratios(HS[(z, f)], vc, 'primary'))
            RES['sensitivity'][f'{vc:.0f}|{zk}|{f}'] = dict(deficient=r['deficient'], worst_margin=r['worst_margin'])
            parts.append(f'{zk}|{f} {r["deficient"]}/64')
    P(f'  v_c {vc:.0f}: ' + ', '.join(parts))

RES['seconds'] = round(time.time() - T0, 1)
P('')
P(f'R2 (b) word: canonical {word["canonical"]}, alt {word["alt"]}; control {"PASS" if ctrl_ok else "FAIL"}')
P(TERM)
(R2 / '_scratch' / 'r2b_clause.json').write_text(json.dumps(RES, indent=1, default=float) + '\n')
(R2 / 'R2_CLAUSE_B.out').write_text('\n'.join(LOG) + '\n')
# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
