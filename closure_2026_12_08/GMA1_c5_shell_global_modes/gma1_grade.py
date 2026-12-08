"""GMA1 grader: controls and words from parts/*.json, gma1_k0.json and gma1_d1_derive.json (criteria sections 4-6).

Words per footing: GHOST / UNSTABLE / NO GROWING OR GHOST MODE / NOT EVALUABLE. `--mutate` grades the MUT variant
in place of C5 (the word must change, or RESULT says the lane cannot see the sign).
Writes gma1_grade.out / gma1.json (or gma1_grade_MUTATE.out / gma1_MUTATE.json). Adopts nothing.
kappa = 1/2 and 5.41 FITTED.
"""
import os, sys, json, glob, math

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = '--mutate' in sys.argv
VAR = 'MUT' if MUT else 'C5'
out = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s); out.append(s)

parts = {}
for fn in glob.glob(os.path.join(HERE, 'parts', '*.json')):
    o = json.load(open(fn)); parts[(o['variant'], o['foot'], o['eps'], o['l'], o['Nw'])] = o
k0 = json.load(open(os.path.join(HERE, 'gma1_k0.json')))
d1 = json.load(open(os.path.join(HERE, 'gma1_d1_derive.json')))
YR = 3.15576e7
FOOTS = ('canonical', 'alt'); EPS = (0.1, 0.3, 1.0, 3.0); LS = (0, 1, 2, 3)
res = dict(variant=VAR, controls={}, cells={}, words={})

def rel(a, b):
    return abs(a / b - 1) if b != 0 else (0.0 if a == 0 else float('inf'))

# controls
k0_ok = k0['K0a_pass'] and k0['K0b_pass']
d1_ok = d1['mix_mu0_is_k2w'] and d1['operator_identity_relerr'] < 1e-10 and d1['ddM_formula_ok'] and d1['W_closed_ok']
P(f"K0 (background charge, closed form 1e-6 and net shell charge 1e-3): {'PASS' if k0_ok else 'FAIL'}; "
  f"d1 derivations (kinetic = H with mixing, operator identity, dd M, W closed form): {'PASS' if d1_ok else 'FAIL'}")
k1_ok = True; k1_rows = []
for f in FOOTS:
    for e in (0.1, 3.0):
        for l in LS:
            for N in (100, 200):
                o = parts.get(('K1', f, e, l, N))
                if o is None:
                    if N == 200 and l != 0:
                        continue
                    k1_ok = False; continue
                om_ref = math.sqrt(o['rho_rs'] / o['w0_rs'])
                G = o['growth']['1e-08']['Gamma_max']
                ok = o['R_T'] > 0 and o['n_neg_HL'] == 0 and G <= 1e-6 * om_ref
                k1_ok = k1_ok and ok
                k1_rows.append((f, e, l, N, o['R_T'], o['n_neg_HL'], G / om_ref))
P(f"K1 (S = 1 everywhere): {'PASS' if k1_ok else 'FAIL'}; R_T in [{min(r[4] for r in k1_rows):.4f}, "
  f"{max(r[4] for r in k1_rows):.4f}], negative counts {max(r[5] for r in k1_rows)}, max Gamma / omega_ref "
  f"{max(r[6] for r in k1_rows):.1e} ({len(k1_rows)} cells)")
k2_ok = True; k2_rt = []
for f in FOOTS:
    for e in (0.1, 3.0):
        for l in LS:
            for N in (100, 200):
                o = parts.get(('K2', f, e, l, N))
                if o is None:
                    if N == 200 and l != 0:
                        continue
                    k2_ok = False; continue
                k2_ok = k2_ok and o['R_T'] < 0 and o['n_neg_HL'] >= 1
                k2_rt.append(o['R_T'])
P(f"K2 (planted -2 w0 |grad dchi|^2 band): {'PASS' if k2_ok else 'FAIL'}; R_T in [{min(k2_rt):.4f}, {max(k2_rt):.4f}]")
res['controls'].update(K0=k0_ok, d1=d1_ok, K1=k1_ok, K2=k2_ok)

# cells
P("")
P(f"variant {VAR}. Columns: R_T (N_w 100 / 200, rel change), negative eigenvalues of (H, L) (100 / 200), b_min (200),")
P("decoupling-limit band count b in (-1,0) (200), V's negative count (200), Gamma_max (200, delta 1e-8) with its")
P("regulator spread (1e-6..1e-10) and K3 change, growth time.")
k3_ok = True
for f in FOOTS:
    for e in EPS:
        for l in LS:
            a = parts.get((VAR, f, e, l, 100)); b = parts.get((VAR, f, e, l, 200))
            if a is None or b is None:
                P(f"[{f} eps {e} l {l}] MISSING"); k3_ok = False; continue
            Gb = b['growth']['1e-08']['Gamma_max']; Ga = a['growth']['1e-08']['Gamma_max']
            regs = [b['growth'][d]['Gamma_max'] for d in b['growth']]
            reg_spread = (max(regs) - min(regs)) / max(regs) if max(regs) > 0 else 0.0
            rt_k3 = rel(b['R_T'], a['R_T']); g_k3 = rel(Gb, Ga) if Ga > 0 else (0.0 if Gb == 0 else float('inf'))
            cell_k3 = rt_k3 < 0.01 and g_k3 < 0.01
            k3_ok = k3_ok and rt_k3 < 0.01
            tau = 1 / Gb / YR if Gb > 0 else float('inf')
            c = dict(R_T100=a['R_T'], R_T200=b['R_T'], R_T_k3=rt_k3, nneg100=a['n_neg_HL'], nneg200=b['n_neg_HL'],
                     bmin100=a['b_min'], bmin200=b['b_min'], band200=b['n_band_dec'], Vneg200=b['V_n_neg'],
                     Gamma100=Ga, Gamma200=Gb, Gamma_k3=g_k3, reg_spread=reg_spread, tau_yr=tau,
                     R_T_u075=b['R_T_u075'], growth_ok=(g_k3 < 0.01 and reg_spread < 0.01))
            res['cells'][f"{f}|{e}|{l}"] = c
            P(f"[{f:9s} eps {e:3.1f} l {l}] R_T {a['R_T']:+.4e} / {b['R_T']:+.4e} ({rt_k3:.1e}) | neg {a['n_neg_HL']} / "
              f"{b['n_neg_HL']} | b_min {b['b_min']:+.2e} | band {b['n_band_dec']} | Vneg {b['V_n_neg']} | "
              f"Gamma {Gb:.3e} /s (reg {reg_spread:.1e}, K3 {g_k3:.1e}) tau {tau:.3e} yr")
res['controls']['K3_R_T'] = k3_ok
k3_gam = all(v['Gamma_k3'] < 0.01 for v in res['cells'].values())
n_gam = sum(v['Gamma_k3'] < 0.01 for v in res['cells'].values())
res['controls']['K3_Gamma'] = k3_gam
res['controls']['K3_frozen'] = k3_ok and k3_gam
P(f"K3 as frozen (R_T AND Gamma_max change < 1 % on halving, every cell): {'PASS' if k3_ok and k3_gam else 'FAIL'}"
  f" -- R_T part {'PASS' if k3_ok else 'FAIL'}; Gamma_max part {'PASS' if k3_gam else 'FAIL'} ({n_gam}/{len(res['cells'])} cells)")

# words
age = 1e10
for f in FOOTS:
    cells = {k: v for k, v in res['cells'].items() if k.startswith(f + '|')}
    ctrl = k0_ok and d1_ok and k1_ok and k2_ok and len(cells) == len(EPS) * len(LS)
    ghost_cells = [k for k, v in cells.items() if v['R_T200'] < 0 and v['R_T_k3'] < 0.01]
    grow = [v for v in cells.values() if v['Gamma200'] > 0]
    grow_ok = [v for v in grow if v['growth_ok']]
    taus = [v['tau_yr'] for v in grow_ok]
    per_eps = {}
    for e in EPS:
        ce = [cells[f"{f}|{e}|{l}"] for l in LS if f"{f}|{e}|{l}" in cells]
        if any(v['R_T200'] < 0 and v['R_T_k3'] < 0.01 for v in ce):
            per_eps[str(e)] = 'GHOST'
        elif any(v['Gamma200'] > 0 and v['growth_ok'] and v['tau_yr'] < age for v in ce):
            per_eps[str(e)] = 'UNSTABLE'
        elif ce and all(v['R_T200'] > 0 and v['nneg200'] == 0 for v in ce):
            per_eps[str(e)] = 'NO GROWING OR GHOST MODE'
        else:
            per_eps[str(e)] = 'NOT EVALUABLE'
    if not ctrl:
        word = 'NOT EVALUABLE'
    elif ghost_cells:
        word = 'GHOST'
    elif taus and min(taus) < age:
        word = 'UNSTABLE'
    elif all(v['R_T200'] > 0 and v['nneg200'] == 0 for v in cells.values()) and (not grow or (grow_ok and min(taus) >= age)):
        word = 'NO GROWING OR GHOST MODE'
    else:
        word = 'NOT EVALUABLE'
    tau_min = min(taus) if taus else None
    unb = any(v['nneg200'] > 0 or v['Vneg200'] > 0 for v in cells.values())
    scal = [v['bmin200'] / v['bmin100'] for v in cells.values() if v['bmin100'] < 0]
    frozen = word if res['controls']['K3_frozen'] else 'NOT EVALUABLE'
    res['words'][f] = dict(word_frozen=frozen, reading_R_T=word, per_eps=per_eps, ghost_cells=len(ghost_cells), tau_min_yr=tau_min,
                           growth_cells_converged=len(grow_ok), growth_cells=len(grow),
                           energy='UNBOUNDED' if unb else 'BOUNDED BELOW',
                           bmin_ratio_200_100=[min(scal), max(scal)] if scal else None)
    P(f"WORD [{f}] as frozen: {frozen}; beside it (D2), the K3-converged R_T reading: {word}  (ghost cells {len(ghost_cells)}/{len(cells)}; per eps {per_eps}; fastest converged growth "
      f"time {tau_min if tau_min is None else f'{tau_min:.3e}'} yr from {len(grow_ok)}/{len(grow)} converged growth cells; "
      f"energy {res['words'][f]['energy']}, b_min(200)/b_min(100) in "
      f"{'n/a' if not scal else f'[{min(scal):.2f}, {max(scal):.2f}]'})")
o4 = parts.get((VAR, 'canonical', 0.1, 0, 400))
if o4:
    o2 = parts[(VAR, 'canonical', 0.1, 0, 200)]
    P(f"N_w 400 cell (canonical, eps 0.1, l 0): R_T {o4['R_T']:+.4e} (vs 200: {rel(o4['R_T'], o2['R_T']):.1e}), "
      f"Gamma {o4['growth']['1e-08']['Gamma_max']:.3e} (vs 200: {rel(o4['growth']['1e-08']['Gamma_max'], o2['growth']['1e-08']['Gamma_max']):.1e}), "
      f"b_min {o4['b_min']:+.2e}, neg {o4['n_neg_HL']}")
    res['N400'] = dict(R_T=o4['R_T'], Gamma=o4['growth']['1e-08']['Gamma_max'], b_min=o4['b_min'], nneg=o4['n_neg_HL'])
sfx = '_MUTATE' if MUT else ''
json.dump(res, open(os.path.join(HERE, f'gma1{sfx}.json'), 'w'), indent=1, default=str)
open(os.path.join(HERE, f'gma1_grade{sfx}.out'), 'w').write("\n".join(out) + "\n")
