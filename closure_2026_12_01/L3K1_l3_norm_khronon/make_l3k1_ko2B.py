#!/usr/bin/env python3
"""L3K1 (CRITERIA.md section Q5): builds l3k1_ko2B.py as a COPY of RGK1's rgk1_ko2B.py with only the changes the criteria
allow: the layout-A profile is replaced by the own-field phantom of a static mu (L3K1's mu, or simple-mu = the law for KA-K5),
untruncated, one scale-free table per footing, with the projected tail beyond the edge added analytically for m3 linear in x;
output names; the plant switch L3K1_PLANT in {L3K1, LAW}. Every replacement is asserted to match exactly once.
  python3 -I -B make_l3k1_ko2B.py  -> l3k1_ko2B.py
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 stays ADOPTED. Adopts nothing."""
import os
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
src = open(os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule", "rgk1_ko2B.py")).read()
def rep(a, b):
    global src
    assert src.count(a) == 1, (src.count(a), a[:80])
    src = src.replace(a, b)
rep('#!/usr/bin/env python3\n"""RGK1 row 12', '#!/usr/bin/env python3\n"""L3K1 Q5 (CRITERIA.md): a COPY of RGK1\'s rgk1_ko2B.py built by make_l3k1_ko2B.py; run with --layout MU and\n'
    'L3K1_PLANT=L3K1 (the lane\'s mu) or LAW (simple-mu, known answer KA-K5). The plant on every lens and pool neighbour is the\n'
    'untruncated own-field phantom of the static mu; KO2\'s design, data, pool, window, shuffles and jackknife are unchanged.\n'
    'RGK1\'s docstring follows.\nRGK1 row 12')
rep('sys.path.insert(0, HERE); import rgk1_layout_eval as E',
    'RGK1 = os.path.join(REPO, "closure_2026_11_29", "RGK1_kids_stack_rows_adopted_rule"); sys.path.insert(0, RGK1); import rgk1_layout_eval as E\n'
    'sys.path.insert(0, HERE); import l3k1_mu as L3MU\nPLANT = os.environ.get("L3K1_PLANT", "L3K1"); assert PLANT in ("L3K1", "LAW")')
rep('assert LAYOUT in ("PD1", "A_c", "A_m", "A_p")', 'assert LAYOUT == "MU"')
i0 = src.index('if AMODE:\n    LYF = ')
i1 = src.index('# ------------------------------------------------------------------ neighbour form-B sums')
NEW = r'''if AMODE:
    # ===== L3K1: the static mu's own-field phantom on every lens and neighbour (replaces RGK1's layout A block)
    def m3_rM(x):
        """phantom mass / M_b at radius x (units r_M = sqrt(G M_b / a0)): nu(y) - 1 at y = 1/x^2."""
        x = np.asarray(x, float)
        return E.Mph(x) if PLANT == "LAW" else L3MU.nu_minus_1(1.0 / np.maximum(x, 1e-300) ** 2)
    RES_L = dict(plant=PLANT)
    P(f"\nL3K1 plant {PLANT}: untruncated own-field phantom of the static mu on every lens and pool neighbour")
    del TBL
    XG96, W96 = np.polynomial.legendre.leggauss(96)
    def own_A(fi, law=False):
        f = FOOT[fi]; a0 = A0[f]; out = np.zeros((NL, NB)); rM = np.sqrt(G * Mg / a0)
        for c0 in range(0, NL, 4000):
            sl = slice(c0, min(c0 + 4000, NL))
            for b in range(NB):
                lo = np.sqrt(G * Mg[sl] / EDGES[b + 1]); hi = np.minimum(np.sqrt(G * Mg[sl] / EDGES[b]), 3.0 * Mpc); ok = hi > lo
                t = lo[:, None] ** 2 + (hi ** 2 - lo ** 2)[:, None] * (XG96[None, :] + 1) / 2; x = np.sqrt(t) / rM[sl][:, None]
                m3 = E.Mph(x) if law else m3_rM(x)
                out[sl, b] = np.where(ok, (G * Mg[sl][:, None] * (1 + m3) / t * W96[None, :]).sum(1) / 2, 0.0)
        return out
    kk2a = max(float(np.max(np.abs(own_A(fi, law=True) - LAWC[f]) / np.maximum(LAWC[f], 1e-300) * (LAWC[f] > 0))) for fi, f in enumerate(FOOT))
    check("KA-K2a own-cell quadrature with the law equals the law's own cells to 1e-6", kk2a < 1e-6, f"max relative deviation {kk2a:.1e}")
    OWNB = {f: own_A(fi) for fi, f in enumerate(FOOT)}
    P(f"  own cells done  [{time.time() - T0:.0f} s, peak {mem():.0f} MB]")
    XE_L = 400.0                                                   # edge in units l (> 10 Mpc for every lens: l >= e.g. 0.03 Mpc)
    def prof_fns_tail(m3l, xe):
        """prof_fns with the projected tail beyond xe added for m3 linear in x (m3 ~ s x + c): int_xe^inf m3/x^3 = s/xe + c/(2 xe^2)."""
        xg = np.geomspace(1e-7, xe, 12000); mg = m3l(xg); f_ = mg / xg ** 2; lx = np.log(xg)
        s_ = (mg[-1] - mg[-2]) / (xg[-1] - xg[-2]); c_ = mg[-1] - s_ * xg[-1]
        tail = s_ / xe + c_ / (2 * xe * xe)
        I = np.concatenate([np.cumsum(((f_[1:] + f_[:-1]) / 2 * np.diff(lx))[::-1])[::-1], [0.0]]) + tail
        sg = -f_ + 2 * I
        def sBf(x):
            x = np.asarray(x, float); return np.where(x < xe, np.interp(np.log(np.maximum(x, 1e-300)), lx, sg), 0.0)
        def FBt(x):
            x = np.asarray(x, float); return math.pi * (1 + m3l(x)) + math.pi * x * x * sBf(x)
        mc = float(FBt(np.array([X13]))[0])
        def FBx(x): return FBt(np.maximum(x, X13)) - mc
        return dict(sB=sBf, FBt=FBt, FB=FBx, mc=mc, xe=xe, slope=s_, offset=c_)
    def fns_mu(a0):
        q = math.sqrt(a0 / e0); return prof_fns_tail(lambda x, q=q: m3_rM(np.asarray(x, float) * q), XE_L)
    ellmin = float(np.sqrt(G * MbN.min() * Msun / e0) / Mpc)
    P(f"  edge xe = {XE_L:g} l; smallest pool l = {ellmin:.4f} Mpc -> edge >= {XE_L * ellmin:.1f} Mpc")
    RES_L["edge_Mpc_min"] = XE_L * ellmin
    TBLA, MCNODE, FNS = {}, {}, {}
    for fi, f in enumerate(FOOT):
        Fn = fns_mu(A0[f]); FNS[f] = Fn; TBLA[f] = [build_table_gen(Fn).astype(np.float32)]; MCNODE[f] = np.array([Fn["mc"]])
        P(f"  {f}: one scale-free table; centre point mc {Fn['mc']:.5f}; tail slope {Fn['slope']:.4e} offset {Fn['offset']:.4e}  [{time.time() - T0:.0f} s]")
    TBL = TBLA
    def nb_corners(f, j): return [(np.zeros(len(j), dtype=np.int64), np.ones(len(j)))]
    MCN = {f: np.full(len(MbN), MCNODE[f][0]) for f in FOOT}
    # KA-N: table kernels against direct quadrature with the same profile (300 configurations per footing), RGK1's line
    kn = {}
    for fi, f in enumerate(FOOT):
        rr = np.random.default_rng(152 + fi); v3 = []
        for n in range(300):
            lm = rr.uniform(8.0, 12.3); li = rr.integers(NL); b = int(rr.integers(NB)); ellj = math.sqrt(G * 10 ** lm * Msun / e0) / Mpc; rhi, rlo = RE[li, b], RE[li, b + 1]
            if rhi <= rlo * 1.0001: rhi, rlo = RE[li, 4], RE[li, 5]
            d = math.exp(rr.uniform(math.log(0.005), math.log(DMAX[li]))); rl, rh, dl = rlo / ellj, rhi / ellj, d / ellj
            kt = float(cell_kernel(TBL[f][0], np.array([rl]), np.array([rh]), np.array([dl]))[0]) + float(point_cell(MCNODE[f][0], np.array([rl]), np.array([rh]), np.array([dl]))[0])
            v3.append((kt, ref_prof_gen(FNS[f], rl, rh, dl)))
        v3 = np.array(v3); mx = np.max(np.abs(v3[:, 1]))
        kn[f] = (int((np.abs(v3[:, 0] - v3[:, 1]) > 0.01 * np.abs(v3[:, 1]) + 0.003 * mx).sum()), float(np.max(np.abs(v3[:, 0] - v3[:, 1])) / mx))
    check("KA-N mu-plant kernels against direct quadrature (300 configurations per footing; RGK1's line)", all(v[0] == 0 for v in kn.values()),
          "; ".join(f"{f}: {v[0]} outside, max {v[1]:.1e} of max" for f, v in kn.items()))
    RES_L["KA_N"] = kn
    P(f"  [{time.time() - T0:.0f} s, peak {mem():.0f} MB]")
    if os.environ.get("KO2B_STAGE") == "akernels":
        sys.exit(0)

'''
src = src[:i0] + NEW + src[i1:]
rep('RES["lane_copy"] = "RGK1 copy of KO2\'s ko2_formB.py (criteria 9d568f2392)"', 'RES["lane_copy"] = "L3K1 copy of RGK1\'s rgk1_ko2B.py (L3K1 CRITERIA.md)"; RES["plant"] = PLANT')
rep('f"rgk1_ko2B_{LAYOUT}{TAG}.json"), "w"), indent=1)\nopen(', 'f"l3k1_ko2B_{PLANT}{TAG}.json"), "w"), indent=1)\nopen(')
rep('open(os.path.join(HERE, f"rgk1_ko2B_{LAYOUT}{TAG}.out"), "w")', 'open(os.path.join(HERE, f"l3k1_ko2B_{PLANT}{TAG}.out"), "w")')
assert "rgk1_layout{TAG}" not in src
open(os.path.join(HERE, "l3k1_ko2B.py"), "w").write(src)
print("wrote l3k1_ko2B.py", len(src))
