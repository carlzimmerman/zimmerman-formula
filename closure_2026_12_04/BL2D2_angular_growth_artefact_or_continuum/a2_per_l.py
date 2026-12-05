#!/usr/bin/env python3
"""BL2D2 route A2 (FROZEN_CRITERIA.md section 2): own 1-D spherical background with BL3's scheme (bl3.py:73-78)
plus the continuum linear perturbation equations of A1 for axisymmetric P_l modes, discretised radially on the same
Lagrangian mesh and advanced with the same RK4 step. For l = 0 the radial row is the exact tangent of BL3's scheme.
  python3 -I -B a2_per_l.py job ROW N [twin]   -> appends one line to a2_parts.jsonl
  python3 -I -B a2_per_l.py grade              -> a2_grade.json / a2_grade.out
Checkpoint in work/ every 60 s and on SIGTERM (exit 3; rerun resumes). kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import json, os, sys, time, signal
sys.dont_write_bytecode = True
os.environ.setdefault("OMP_NUM_THREADS", "1")
import numpy as np
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
WORK = os.path.join(HERE, "work"); os.makedirs(WORK, exist_ok=True)
FORM = json.load(open(os.path.join(ROOT, "action_search_2026_11_05", "AC21_smooth_3d", "iter_6_fast_decay", "form.json")))
q, tl = sp.Symbol("q"), sp.Symbol("t")
FP, FPP = [], []; acc_ = sp.Integer(0)
for lo, hi, e in [(sp.Rational(a), sp.Rational(b), sp.sympify(c, locals={"q": q})) for a, b, c in FORM["pieces"]]:
    anti = sp.integrate(e, (q, lo, q)) + acc_
    cf = [float(c) for c in sp.Poly(sp.expand(anti.subs(q, tl + lo)), tl).all_coeffs()]
    cf2 = [float(c) for c in sp.Poly(sp.expand(e.subs(q, tl + lo)), tl).all_coeffs()]
    FP.append((float(lo), float(hi), cf)); FPP.append((float(lo), float(hi), cf2)); acc_ = sp.expand(anti.subs(q, hi))
assert acc_ == 1


def piecewise(qv, table, above):
    qv = np.asarray(qv, float); out = np.where(qv >= 1.0, above(qv), 0.0)
    for lo, hi, cf in table:
        m = (qv > lo) & (qv <= hi) if lo > 0 else (qv > 0) & (qv <= hi)
        out = np.where(m, np.polyval(cf, np.clip(qv, lo, hi) - lo), out)
    return out


fprime = lambda qv: piecewise(qv, FP, lambda x: x)                  # identical to bl3.py
fsecond = lambda qv: piecewise(qv, FPP, lambda x: np.ones_like(x))   # f'' (form.json pieces), 1 above q = 1
ROWS = {"form_b0.8": ("form", 0.8), "form_b0.4": ("form", 0.4), "m6": ("m6", 0.0)}
BL3NAME = {"form_b0.8": "form_v3s_b0.8", "form_b0.4": "form_v3s_b0.4", "m6": "count_m6"}
LS = np.array([2, 4, 8, 12, 16, 32, 64, 128, 256, 512, 1024], float)


def hfuns(row):
    kind, b = ROWS[row]
    if kind == "form": return (lambda P: b * fprime(P / b)), (lambda P: fsecond(P / b))
    return (lambda P: P ** 5), (lambda P: 5 * P ** 4)


Pi0f = lambda r: np.tanh(2.5 * (r - 1)) + 0.1 * np.sin(2 * (r - 1))
v0f = lambda r: 0.1 * np.cos(1.3 * (r - 1)) + 0.05


def bl3_events():
    E = {}
    for ln in open(os.path.join(ROOT, "closure_2026_11_06", "BL3_blend_3d", "parts.jsonl")):
        o = json.loads(ln); E[(o["name"], o["N"])] = (o["Th"], o["T0"])
    return E


def run_job(row, N, twin=False, win=None):
    tag = f"{row}_{N}{'_TA' if twin else ''}" + (f"_w{win[0]}_{win[1]}" if win else "")
    hp, hpp = hfuns(row)
    an = np.linspace(0.25, 3.25, N + 1); am = 0.5 * (an[1:] + an[:-1]); da = an[1] - an[0]
    area0 = (an[1:] ** 3 - an[:-1] ** 3) / 3
    m = Pi0f(am) * area0; on = m > 0
    near_n = np.abs(an - 1.0) < 0.5; near_c = np.abs(am - 1.0) < 0.5
    L = LS * (LS + 1); sL = np.sqrt(L)[:, None]; Lc = L[:, None]
    sgn = -1.0 if twin else 1.0
    Th_bl3, T0_bl3 = bl3_events()[(BL3NAME[row], N)]
    dt = 0.1 * da; nmeas = int(round(0.01 / dt)); dt_m = 0.01 / nmeas
    t_b = T0_bl3 - 2 * dt if win is None else win[1]

    def bg(X):
        area = (X[1:] ** 3 - X[:-1] ** 3) / 3
        Pc = np.where(on, m / np.where(area > 0, area, np.inf), 0.0)
        Pp = np.maximum(Pc, 0.0)
        h = np.where(on, hp(Pp), 0.0); c2 = np.where(on, Pp * hpp(Pp), 0.0)
        a_ = np.zeros_like(X); hr = np.zeros_like(X)
        hr[1:-1] = (h[1:] - h[:-1]) / (0.5 * (X[2:] - X[:-2])); a_[1:-1] = -hr[1:-1]
        return a_, area, c2, hr

    def pert(X, area, c2, hr, U, Vt):
        """U, Vt: (nl, N+1). Returns (U'', Vt'') from A1's equations, discretised on BL3's stencil."""
        X2U = X[None, :] ** 2 * U
        D = (X2U[:, 1:] - X2U[:, :-1]) / area[None, :] - Lc * 0.5 * (Vt[:, 1:] + Vt[:, :-1]) / (0.5 * (X[1:] + X[:-1]))[None, :]
        dh = -c2[None, :] * D                                          # delta h_L per cell (0 on soft cells)
        Ua = np.zeros_like(U); Va = np.zeros_like(Vt)
        dX = 0.5 * (X[2:] - X[:-2])
        Ua[:, 1:-1] = -(dh[:, 1:] - dh[:, :-1]) / dX[None, :] + hr[None, 1:-1] * (U[:, 2:] - U[:, :-2]) / (2 * dX)[None, :]
        dhn = 0.5 * (dh[:, 1:] + dh[:, :-1])
        Va[:, 1:-1] = (-sgn * dhn + hr[None, 1:-1] * (U[:, 1:-1] - Vt[:, 1:-1])) / X[None, 1:-1]
        return Ua, Va

    ck = os.path.join(WORK, f"a2_{tag}.npz")
    X = an.copy(); Vb = v0f(an); tcur, step, Th, T0 = 0.0, 0, None, None
    U = W = dU = dW = None; t_a = None; Qlog = []; gradlog = []; t_next_g = 0.0
    if os.path.exists(ck):
        z = np.load(ck, allow_pickle=True); X, Vb = z["X"], z["Vb"]; meta = json.loads(str(z["meta"]))
        tcur, step, Th, T0, t_a, Qlog, gradlog, t_next_g = (meta[k] for k in ("t", "step", "Th", "T0", "t_a", "Qlog", "grad", "tng"))
        if t_a is not None: U, W, dU, dW = z["U"], z["W"], z["dU"], z["dW"]
    stop = {"f": False}; signal.signal(signal.SIGTERM, lambda s, f: stop.__setitem__("f", True))
    t0w = time.time(); tck = t0w

    def save():
        extra = dict(U=U, W=W, dU=dU, dW=dW) if t_a is not None else {}
        np.savez(ck, X=X, Vb=Vb, meta=json.dumps(dict(t=tcur, step=step, Th=Th, T0=T0, t_a=t_a, Qlog=Qlog, grad=gradlog, tng=t_next_g)), **extra)

    def Q(U, W):
        return np.sqrt(np.sum((U[:, near_n] ** 2 + Lc * W[:, near_n] ** 2), axis=1))

    while True:
        hs = dt_m if step < nmeas else dt
        if t_a is None:
            def f(X, Vb):
                return Vb, bg(X)[0]
            k1x, k1v = f(X, Vb); k2x, k2v = f(X + 0.5 * hs * k1x, Vb + 0.5 * hs * k1v)
            k3x, k3v = f(X + 0.5 * hs * k2x, Vb + 0.5 * hs * k2v); k4x, k4v = f(X + hs * k3x, Vb + hs * k3v)
            X = X + hs / 6 * (k1x + 2 * k2x + 2 * k3x + k4x); Vb = Vb + hs / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
        else:
            def f(S):
                X_, Vb_, U_, W_, dU_, dW_ = S
                a_, area, c2, hr = bg(X_)
                Ua, Va = pert(X_, area, c2, hr, U_, W_)
                return (Vb_, a_, dU_, dW_, Ua, Va)
            S = (X, Vb, U, W, dU, dW)
            k1 = f(S); k2 = f(tuple(s + 0.5 * hs * k for s, k in zip(S, k1)))
            k3 = f(tuple(s + 0.5 * hs * k for s, k in zip(S, k2))); k4 = f(tuple(s + hs * k for s, k in zip(S, k3)))
            X, Vb, U, W, dU, dW = (s + hs / 6 * (a1 + 2 * a2 + 2 * a3 + a4) for s, a1, a2, a3, a4 in zip(S, k1, k2, k3, k4))
            nq = Q(U, W); U, W, dU, dW = U / nq[:, None], W / nq[:, None], dU / nq[:, None], dW / nq[:, None]
            Qlog.append([tcur + hs] + [float(x) for x in np.log(nq)])
        tcur += hs; step += 1
        if tcur >= t_next_g - 1e-12:
            gradlog.append([tcur, float(np.max(np.abs(np.diff(Vb)[near_c[:]] / da)))]); t_next_g += 0.001
        J = ((X[1:] ** 3 - X[:-1] ** 3) / 3) / area0
        if Th is None and np.any(J[near_c] <= 0.5): Th = tcur
        start = (t_a is None) and ((win is None and Th is not None) or (win is not None and tcur >= win[0] - 1e-12))
        if start:
            rng = np.random.default_rng(12345); w = np.exp(-((an - 1.05) / 0.08) ** 2)
            n1 = rng.standard_normal(N + 1) * w; n2 = rng.standard_normal(N + 1) * w
            U = np.tile(n1, (len(LS), 1)); W = n2[None, :] / sL * np.ones((len(LS), 1))
            U[:, [0, -1]] = 0; W[:, [0, -1]] = 0
            dU = np.zeros_like(U); dW = np.zeros_like(W); t_a = tcur
            nq = Q(U, W); U, W = U / nq[:, None], W / nq[:, None]; Qlog.append([tcur] + [0.0] * len(LS))
        if T0 is None and np.any(J[near_c] <= 0.0): T0 = tcur
        if (T0 is not None) or (t_a is not None and tcur >= t_b - 1e-12): break
        now = time.time()
        if stop["f"] or now - t0w > 780: save(); print(f"{tag}: checkpoint t={tcur:.5f}", flush=True); sys.exit(3)
        if now - tck > 60: save(); tck = now
    # if T0 came first (should not: t_b < T0_bl3), still record; run background on to T0 for KA-A
    t_end_pert = tcur
    peak = None
    if U is not None:
        amp = np.sqrt(U ** 2 + Lc * W ** 2); peak = [float(an[int(np.argmax(amp[k]))]) for k in range(len(LS))]
    while T0 is None and tcur < 2.0:
        hs = dt
        def f(X, Vb):
            return Vb, bg(X)[0]
        k1x, k1v = f(X, Vb); k2x, k2v = f(X + 0.5 * hs * k1x, Vb + 0.5 * hs * k1v)
        k3x, k3v = f(X + 0.5 * hs * k2x, Vb + 0.5 * hs * k2v); k4x, k4v = f(X + hs * k3x, Vb + hs * k3v)
        X = X + hs / 6 * (k1x + 2 * k2x + 2 * k3x + k4x); Vb = Vb + hs / 6 * (k1v + 2 * k2v + 2 * k3v + k4v)
        tcur += hs; step += 1
        if tcur >= t_next_g - 1e-12:
            gradlog.append([tcur, float(np.max(np.abs(np.diff(Vb)[near_c[:]] / da)))]); t_next_g += 0.001
        J = ((X[1:] ** 3 - X[:-1] ** 3) / 3) / area0
        if np.any(J[near_c] <= 0.0): T0 = tcur
    Ql = np.array(Qlog); tt = Ql[:, 0]; lq = np.cumsum(Ql[:, 1:], axis=0)   # cumulative log growth (renormalised each step)
    G = (lq[-1]) / (tt[-1] - tt[0])
    sub = []
    for k in range(len(LS)):
        best = -np.inf; j0 = 0
        for j in range(len(tt)):
            while tt[j] - tt[j0] > 0.005: j0 += 1
            if tt[j] - tt[j0] >= (0.0049 if win is None else 0.005 - 1.5 * dt): best = max(best, (lq[j, k] - lq[j0, k]) / (tt[j] - tt[j0]))
        sub.append(float(best))
    rec = dict(row=row, N=N, twin=twin, Th=Th, T0=T0, Th_bl3=Th_bl3, T0_bl3=T0_bl3, t_a=t_a, t_b=t_end_pert,
               l=[int(x) for x in LS], Gamma=[float(x) for x in G], Gamma_sub005=sub, peak_a=peak,
               lngrowth=[float(x) for x in lq[-1]], gradlog=gradlog, wall_s=round(time.time() - t0w, 1))
    rec["win"] = win
    with open(os.path.join(HERE, "a2_parts.jsonl" if win is None else "a2_info_parts.jsonl"), "a") as fh: fh.write(json.dumps(rec) + "\n")
    if os.path.exists(ck): os.remove(ck)
    print(f"{tag}: Th {Th} ({Th_bl3}) T0 {T0} ({T0_bl3}) Gamma {[round(x, 1) for x in G]} wall {rec['wall_s']}", flush=True)


def grade():
    P = {}
    for ln in open(os.path.join(HERE, "a2_parts.jsonl")):
        o = json.loads(ln); P[(o["row"], o["N"], o["twin"])] = o
    out, txt = {"ka_A": {}, "rows": {}}, []
    ka_ok = True
    for (row, N, tw), o in sorted(P.items()):
        if tw or N > 3200: continue
        good = abs(o["Th"] - o["Th_bl3"]) <= 1e-9 and abs(o["T0"] - o["T0_bl3"]) <= 1e-9
        out["ka_A"][f"{row}_{N}"] = dict(Th=o["Th"], Th_bl3=o["Th_bl3"], T0=o["T0"], T0_bl3=o["T0_bl3"], ok=good); ka_ok &= good
    out["ka_A_ok"] = bool(ka_ok); txt.append(f"KA-A (own 1-D background = BL3, T_half and T0 to 1e-9, N <= 3200): {ka_ok}")
    l = np.array(P[next(iter(P))]["l"]); top = np.isin(l, [128, 256, 512, 1024])

    def reading(o):
        Gh = np.maximum(np.array(o["Gamma"]), 10.0); g = Gh[top]
        qq = float(np.polyfit(np.log(l[top]), np.log(g), 1)[0]); ratio = float(g[-1] / g[0])
        if ratio <= 1.5 and qq <= 0.15: w = "BOUNDED"
        elif ratio >= 2 and np.all(np.diff(g) >= 0): w = "UNBOUNDED"
        else: w = "A NOT DECIDED"
        return w, qq, ratio
    reads = {}
    for (row, N, tw), o in sorted(P.items()):
        w, qq, ratio = reading(o)
        out["rows"][f"{row}_{N}{'_TA' if tw else ''}"] = dict(Gamma=o["Gamma"], Gamma_sub005=o["Gamma_sub005"], q=qq,
                                                              ratio_1024_128=ratio, reading=w, peak_a=o["peak_a"],
                                                              window=[o["t_a"], o["t_b"]])
        reads[(row, N, tw)] = (w, qq)
        txt.append(f"{row:10s} N {N:5d}{' TA' if tw else '   '} window [{o['t_a']:.4f}, {o['t_b']:.4f}]  {w:14s} q {qq:+.3f} "
                   f"G(1024)/G(128) {ratio:.3f}")
        txt.append("     Gamma(l) " + " ".join(f"{int(a)}:{g:.1f}" for a, g in zip(l, o["Gamma"])))
        txt.append("     max 0.005-window slope " + " ".join(f"{int(a)}:{g:.1f}" for a, g in zip(l, o["Gamma_sub005"])))
        txt.append("     peak label " + " ".join(f"{int(a)}:{p:.4f}" for a, p in zip(l, o["peak_a"])))
    rowsA = {}
    for row in ROWS:
        r6, r12 = reads.get((row, 6400, False)), reads.get((row, 12800, False))
        if r6 is None or r12 is None: rowsA[row] = "MISSING"; continue
        rowsA[row] = r6[0] if r6[0] == r12[0] else "A NOT DECIDED (N 6400 vs 12800 differ)"
    ta = reads.get(("form_b0.8", 6400, True))
    ta_ok = ta is not None and ta[0] == "UNBOUNDED" and ta[1] >= 0.75
    out["rows_A2"] = rowsA; out["TA_bites"] = bool(ta_ok)
    if not ta_ok: A2 = "BLIND (TA did not bite)"
    elif all(v == "BOUNDED" for v in rowsA.values()): A2 = "BOUNDED"
    elif any(v == "UNBOUNDED" for v in rowsA.values()): A2 = "UNBOUNDED"
    else: A2 = "A NOT DECIDED"
    out["A2"] = A2
    # shock (steepening) time: max |dv/da| at 12800 > 1.25 x at 6400
    for row in ROWS:
        a, b = P.get((row, 6400, False)), P.get((row, 12800, False))
        if a and b:
            ga = {round(t, 3): g for t, g in a["gradlog"]}; gb = {round(t, 3): g for t, g in b["gradlog"]}
            ts = sorted(set(ga) & set(gb)); tsh = next((t for t in ts if gb[t] > 1.25 * ga[t]), None)
            out.setdefault("steepening_time", {})[row] = tsh
            txt.append(f"steepening time {row}: {tsh}  (window at 12800: [{b['t_a']:.4f}, {b['t_b']:.4f}])")
    txt.insert(0, f"A2 per row (6400 and 12800 agree): {rowsA};  TA twin (form_b0.8, 6400) bites: {ta_ok};  A2 reading: {A2}")
    json.dump(out, open(os.path.join(HERE, "a2_grade.json"), "w"), indent=1)
    open(os.path.join(HERE, "a2_grade.out"), "w").write("\n".join(txt) + "\n"); print("\n".join(txt))


def info():
    """DEPARTURES D1 (information only): I1 l-dependent excess in the frozen window; I2 smooth-window readings."""
    txt = ["INFORMATION ONLY (DEPARTURES D1); the lane word is the frozen one.", "I1: dGamma(l) = Gamma(l) - Gamma(2), frozen window"]
    for ln in open(os.path.join(HERE, "a2_parts.jsonl")):
        o = json.loads(ln); G = np.array(o["Gamma"])
        txt.append(f"  {o['row']:10s} N {o['N']:5d}{' TA' if o['twin'] else '   '} " + " ".join(f"{a}:{g - G[0]:+.1f}" for a, g in zip(o["l"], G)))
    txt.append("I2: smooth-window runs (A2 frozen BOUNDED / UNBOUNDED lines applied, Gamma floor 10)")
    l = None
    for ln in open(os.path.join(HERE, "a2_info_parts.jsonl")):
        o = json.loads(ln); l = np.array(o["l"]); top = np.isin(l, [128, 256, 512, 1024])
        Gh = np.maximum(np.array(o["Gamma"]), 10.0); g = Gh[top]
        qq = float(np.polyfit(np.log(l[top]), np.log(g), 1)[0]); ratio = float(g[-1] / g[0])
        w = "BOUNDED" if (ratio <= 1.5 and qq <= 0.15) else ("UNBOUNDED" if (ratio >= 2 and np.all(np.diff(g) >= 0)) else "NOT DECIDED")
        txt.append(f"  {o['row']:10s} N {o['N']:5d}{' TA' if o['twin'] else '   '} window {o['win']}  {w:11s} q {qq:+.3f} G(1024)/G(128) {ratio:.3f}")
        txt.append("     Gamma(l) " + " ".join(f"{a}:{x:.1f}" for a, x in zip(o["l"], o["Gamma"])))
        txt.append("     max 0.005-window slope " + " ".join(f"{a}:{x:.1f}" for a, x in zip(o["l"], o["Gamma_sub005"])))
    open(os.path.join(HERE, "a2_info.out"), "w").write("\n".join(txt) + "\n"); print("\n".join(txt))


if __name__ == "__main__":
    if sys.argv[1] == "job":
        win = [float(sys.argv[5]), float(sys.argv[6])] if len(sys.argv) > 6 else None
        run_job(sys.argv[2], int(sys.argv[3]), len(sys.argv) > 4 and sys.argv[4] == "twin", win)
    elif sys.argv[1] == "info": info()
    else: grade()
