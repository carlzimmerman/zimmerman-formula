#!/usr/bin/env python3
"""BL2D3 C3: Massau characteristic lattice for d_t Pi + v Pi_r + Pi v_r + (d-1) Pi v / r = 0, d_t v + v v_r + h_r = 0
(FROZEN_CRITERIA.md section 2). Riemann variables w_pm = v pm phi(Pi), dr/dt = v pm c, dw_pm/dt = -/+ (d-1) c v / r.
Breaking = first crossing of two same-family characteristics. Own code; nothing from BL2D2 or BL3.

  python3 -I -B moc.py ka                       # known answers KA-a, KA-b, KA-c, twin TC -> moc_ka.json / .out
  python3 -I -B moc.py row ROW DTAU XMIN TEND   # one graded run -> one JSON line appended to moc_rows.jsonl
kappa = 1/2 and 5.41 FITTED. Adopts nothing."""
import sys, os, json, time
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import eos


def feet_uniform_tau(cfun, x0, x1, dtau, ngrid=400001, logspace=False):
    """feet on [x0, x1] uniform in tau = int dx / c."""
    xs = np.geomspace(x0, x1, ngrid) if logspace else np.linspace(x0, x1, ngrid)
    ic = 1.0 / cfun(xs)
    tau = np.concatenate([[0.0], np.cumsum(0.5 * (ic[1:] + ic[:-1]) * np.diff(xs))])
    n = int(np.floor(tau[-1] / dtau))
    return np.interp(np.arange(n + 1) * dtau, tau, xs)


def lattice(E, d, r0, v0, P0, M0inv=None, Pi0lab=None, t_end=1.0, near=None, exact=None, max_layers=10 ** 7,
            ncorr=2, verbose=False, record_all=False):
    """Massau lattice. Layer n holds P(j, j + n). Returns dict with breaking info and diagnostics.
    M0inv: function charge -> label (for J); Pi0lab: Pi_0(label); near: (lo, hi) label window for J and breaking;
    exact: function (r, t) -> (Pi, v) for KA-c."""
    gm = d - 1
    r, t = r0.copy(), np.zeros_like(r0)
    ph = E.phi(P0); wp, wm = v0 + ph, v0 - ph
    P = P0.copy(); v = v0.copy(); c = E.c(P)
    # charge from the left foot: M = int Pi r^(d-1) dr
    f0 = P0 * r0 ** gm
    M = np.concatenate([[0.0], np.cumsum(0.5 * (f0[1:] + f0[:-1]) * np.diff(r0))]) + (M0inv[1] if M0inv else 0.0)
    bad = np.zeros(len(r0), bool)
    dp_old = np.full(len(r0), np.nan); dm_old = np.full(len(r0), np.nan)
    tb, info = np.inf, None
    allx, Jhalf_lab = [], None
    Mdisc, Jmin, Jhalf_t, exact_err, maxspeed, tmax_good = 0.0, np.inf, None, 0.0, 0.0, 0.0
    n = 0
    while len(r) > 1 and n < max_layers:
        n += 1
        # parents
        r1, t1, wp1, v1, c1, P1, M1 = r[:-1], t[:-1], wp[:-1], v[:-1], c[:-1], P[:-1], M[:-1]
        r2, t2, wm2, v2, c2, P2, M2 = r[1:], t[1:], wm[1:], v[1:], c[1:], P[1:], M[1:]
        lp1, lm2 = v1 + c1, v2 - c2
        S1 = -gm * c1 * v1 / r1 if gm else np.zeros_like(r1)
        S2 = gm * c2 * v2 / r2 if gm else np.zeros_like(r2)
        q1 = c1 * P1 * r1 ** gm; q2 = c2 * P2 * r2 ** gm
        lp, lm, Sp, Sm, qp, qm = lp1, lm2, S1, S2, q1, q2
        for it in range(ncorr + 1):
            with np.errstate(divide="ignore", invalid="ignore"):
                tn = (r2 - r1 + lp * t1 - lm * t2) / (lp - lm)
            rn = r1 + lp * (tn - t1)
            wpn = wp1 + Sp * (tn - t1); wmn = wm2 + Sm * (tn - t2)
            vn = 0.5 * (wpn + wmn); phn = 0.5 * (wpn - wmn)
            Pn = E.phiinv(phn); cn = E.c(Pn)
            if it < ncorr:
                lp = 0.5 * (lp1 + vn + cn); lm = 0.5 * (lm2 + vn - cn)
                if gm:
                    Sp = 0.5 * (S1 - gm * cn * vn / rn); Sm = 0.5 * (S2 + gm * cn * vn / rn)
                qn = cn * Pn * rn ** gm
                qp = 0.5 * (q1 + qn); qm = 0.5 * (q2 + qn)
        Mn = M1 + qp * (tn - t1); Malt = M2 - qm * (tn - t2)
        dplus = tn - t2      # along the C- line: P(j, k) after P(j+1, k)   (C+ pair j, j+1)
        dminus = tn - t1     # along the C+ line: P(j, k) after P(j, k-1)   (C- pair k-1, k)
        badn = bad[:-1] | bad[1:] | ~np.isfinite(tn) | (phn < 0) | ~np.isfinite(Pn)
        good_par = ~(bad[:-1] | bad[1:])
        # crossings (parents good)
        cp = good_par & (dplus <= 0); cm = good_par & (dminus <= 0)
        dpo = dp_old[:-1]; dmo = dm_old[1:]
        for fam, mask, dnew, dold, tref in (("C+", cp, dplus, dpo, t1), ("C-", cm, dminus, dmo, t2)):
            if np.any(mask):
                idx = np.where(mask)[0]
                # crossing time: linear in the order-reversal measure between the previous and this lattice point
                tc = np.where(np.isfinite(dold[idx]) & (dold[idx] > 0),
                              tref[idx] + (tn[idx] - tref[idx]) * dold[idx] / (dold[idx] - dnew[idx]), tref[idx])
                if record_all and M0inv:
                    for kk, ii in enumerate(idx):
                        allx.append((float(tc[kk]), float(M0inv[0](Mn[ii])), fam, float(cn[ii])))
                k = int(np.argmin(tc))
                if tc[k] < tb:
                    i = idx[k]
                    tb = float(tc[k])
                    lab = float(M0inv[0](Mn[i])) if M0inv else float("nan")
                    info = dict(family=fam, t=tb, r=float(rn[i]), label=lab, c=float(cn[i]), Pi=float(Pn[i]),
                                v=float(vn[i]), layer=n, j=int(i),
                                gnl=float(1 + E.dlnc_dlnP(np.array([Pn[i]]))[0]))
        badn = badn | cp | cm | (tn > t_end)
        r, t, wp, wm, v, P, c, M, bad = rn, tn, wpn, wmn, vn, Pn, cn, Mn, badn
        dp_old, dm_old = dplus, dminus
        g = ~bad
        if np.any(g):
            tmax_good = max(tmax_good, float(t[g].max()))
            Mdisc = max(Mdisc, float(np.max(np.abs(Mn[g] - Malt[g]) / np.maximum(np.abs(Mn[g]), 1e-12))))
            maxspeed = max(maxspeed, float(np.max(np.abs(v[g]) + c[g])))
            if M0inv is not None and Pi0lab is not None:
                lab = M0inv[0](M[g]); J = Pi0lab(lab) / P[g]
                sel = (lab > near[0]) & (lab < near[1])
                if np.any(sel):
                    Jmin = min(Jmin, float(J[sel].min()))
                    if Jhalf_t is None and np.any(J[sel] <= 0.5):
                        Jhalf_t = float(t[g][sel][J[sel] <= 0.5].min())
                        Jhalf_lab = float(lab[sel][J[sel] <= 0.5][np.argmin(t[g][sel][J[sel] <= 0.5])])
            if exact is not None:
                Pe, ve = exact(r[g], t[g])
                exact_err = max(exact_err, float(np.max(np.abs(P[g] - Pe) / Pe)), float(np.max(np.abs(v[g] - ve) / np.abs(ve))))
        # stop: nothing good left below min(t_end, tb)
        lim = t_end if record_all else min(t_end, tb)
        if not np.any(g & (t < lim)):
            break
        if verbose and n % 500 == 0:
            print(f"   layer {n}: points {len(r)}, good {int(g.sum())}, t range {t[g].min():.5f}-{t[g].max():.5f}",
                  flush=True)
    return dict(tb=None if not np.isfinite(tb) else tb, info=info, layers=n, tmax_good=tmax_good, Mdisc=Mdisc,
                Jmin_before_tb=None if not np.isfinite(Jmin) else Jmin, Jhalf_t=Jhalf_t, exact_err=exact_err,
                maxspeed=maxspeed, crossings=allx if record_all else None, Jhalf_label=Jhalf_lab)


# ------------------------------------------------------------------ known answers
def planar_run(E, wpf, wmf, x0, x1, dtau, t_end):
    xs = np.linspace(x0, x1, 200001)
    cfun = lambda x: E.c(E.phiinv(0.5 * (wpf(x) - wmf(x))))
    r0 = feet_uniform_tau(cfun, x0, x1, dtau)
    v0 = 0.5 * (wpf(r0) + wmf(r0)); P0 = E.phiinv(0.5 * (wpf(r0) - wmf(r0)))
    return lattice(E, 1, r0, v0, P0, t_end=t_end)


def ka():
    out = {}; lines = []
    pr = lambda s: (print(s, flush=True), lines.append(s))
    ladder = (2e-3, 1e-3, 5e-4, 2.5e-4)
    # KA-a Burgers
    E = eos.EOS("burgers")
    known = 1 / (0.6 * np.pi)
    res = []
    for dt in ladder:
        o = planar_run(E, lambda x: 2 + 0.3 * np.sin(2 * np.pi * x), lambda x: -2 + 0.2 * np.sin(2 * np.pi * x + 1),
                       0, 10, dt, 1.0)
        res.append(o["tb"]); pr(f"KA-a Burgers dtau {dt:g}: t_b {o['tb']:.6f} ({o['info']['family']}, x {o['info']['r']:.4f}) known {known:.6f} err {o['tb'] - known:+.2e}")
    ok = abs(res[-1] - known) <= 1e-4 and abs(res[-2] - known) <= 1e-4  # D1
    out["KA_a"] = dict(tb=res, known=known, ok=bool(ok)); pr(f"KA-a {'PASS' if ok else 'FAIL'}")
    # KA-b gamma = 2 simple wave, Lax
    E = eos.EOS("gamma2")
    known = 1 / (0.375 * np.pi)
    res = []
    for dt in ladder:
        o = planar_run(E, lambda x: 3.0 + 0 * x, lambda x: -1 + 0.25 * np.sin(2 * np.pi * x), 0, 10, dt, 1.5)
        res.append(o["tb"]); pr(f"KA-b gamma2 simple wave dtau {dt:g}: t_b {o['tb']:.6f} ({o['info']['family']}) known {known:.6f} err {o['tb'] - known:+.2e}")
    ok = abs(res[-1] - known) <= 1e-4 and abs(res[-2] - known) <= 1e-4  # D1
    out["KA_b"] = dict(tb=res, known=known, ok=bool(ok)); pr(f"KA-b {'PASS' if ok else 'FAIL'}")
    # KA-c homologous expansion, d = 3
    okc = True; out["KA_c"] = {}
    for kind, b, Pc in (("m6", 0.0, 0.9), ("form", 0.8, 0.7)):
        E = eos.EOS(kind, b); H0 = 0.5
        exact = lambda r, t, Pc=Pc: (Pc * (1 + H0 * t) ** -3 + 0 * r, H0 * r / (1 + H0 * t))
        errs = []; cross = []
        for dt in (ladder if kind == "m6" else ladder[:3]):  # D1: blend on three rungs
            r0 = feet_uniform_tau(lambda x: E.c(Pc + 0 * x), 1.0, 3.0, dt)
            o = lattice(E, 3, r0, H0 * r0, Pc + 0 * r0, t_end=1.5, exact=exact)
            errs.append(o["exact_err"]); cross.append(o["tb"])
            pr(f"KA-c {kind} b={b} dtau {dt:g}: crossing {o['tb']}, reached t {o['tmax_good']:.3f}, max rel err {o['exact_err']:.2e}")
        Pend = Pc * (1 + H0 * o["tmax_good"]) ** -3
        fall = all(e2 <= e1 / 3 for e1, e2 in zip(errs[:-1], errs[1:]) if e1 > 1e-5)
        ok = all(cc is None for cc in cross) and errs[-1] <= 1e-4 and fall  # D1
        okc &= ok
        out["KA_c"][kind] = dict(errs=errs, reached=o["tmax_good"], Q_end=(Pend / b if b else None), ok=bool(ok))
        pr(f"KA-c {kind}: {'PASS' if ok else 'FAIL'} (Pi/b at the last reached time {Pend / b if b else float('nan'):.3f})")
    out["KA_c_ok"] = bool(okc)
    # twin TC
    E = eos.EOS("burgers"); Th = 0.0677
    okt = True; out["TC"] = {}
    for name, T in (("late", 2 * Th), ("early", 0.5 * Th)):
        A = 1 / (2 * np.pi * T)
        wpf = lambda x, A=A: 10 + A * np.sin(2 * np.pi * x); wmf = lambda x: -10 + 0.2 * np.sin(2 * np.pi * x + 1)
        o = planar_run(E, wpf, wmf, 0, 10, 2.5e-4, Th)
        read = "no breaking before T_half" if o["tb"] is None else f"breaking at {o['tb']:.6f}"
        pr(f"TC {name} (planted t_b {T:.6f}), run to T_half {Th}: {read}")
        if name == "late":
            ok1 = o["tb"] is None
            o2 = planar_run(E, wpf, wmf, 0, 10, 2.5e-4, 0.2)
            ok2 = o2["tb"] is not None and abs(o2["tb"] - T) <= 1e-3
            pr(f"TC late run on to 0.2: t_b {o2['tb']} (planted {T:.6f}) -> {'ok' if ok2 else 'FAIL'}")
            out["TC"][name] = dict(read_to_Th=o["tb"], read_to_02=o2["tb"], planted=T, ok=bool(ok1 and ok2))
        else:
            ok1 = o["tb"] is not None and abs(o["tb"] - T) <= 1e-3
            out["TC"][name] = dict(read_to_Th=o["tb"], planted=T, ok=bool(ok1))
        okt &= out["TC"][name]["ok"]
    out["TC_ok"] = bool(okt); pr(f"TC {'BITES (distinguishes)' if okt else 'FAIL'}")
    json.dump(out, open(os.path.join(HERE, "moc_ka.json"), "w"), indent=1)


# ------------------------------------------------------------------ graded rows
ROWS = {"form_b0.8": ("form", 0.8), "form_b0.4": ("form", 0.4), "m6": ("m6", 0.0),
        "form_b0.2": ("form", 0.2)}  # b0.2: information only (BL3 row form_v3s_b0.2)
Pi0f = lambda a: np.tanh(2.5 * (a - 1)) + 0.1 * np.sin(2 * (a - 1))
v0f = lambda a: 0.1 * np.cos(1.3 * (a - 1)) + 0.05


def row(name, dtau, xmin, tend, record_all=False):
    kind, b = ROWS[name]; E = eos.EOS(kind, b)
    # label <-> charge table (d = 3, from the switch a = 1)
    al = np.concatenate([np.linspace(1.0, 1.0 + 1e-3, 20001)[:-1], np.linspace(1.0 + 1e-3, 3.25, 2000001)])
    f = Pi0f(al) * al ** 2
    Mt = np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(al))])
    M0inv = (lambda M: np.interp(M, Mt, al), float(np.interp(1.0 + xmin, al, Mt)))
    r0 = 1.0 + feet_uniform_tau(lambda x: E.c(Pi0f(1.0 + x)), xmin, 2.25, dtau, ngrid=800001, logspace=True)
    t0 = time.time()
    o = lattice(E, 3, r0, v0f(r0), Pi0f(r0), M0inv=M0inv, Pi0lab=Pi0f, t_end=tend, near=(0.5, 1.5), verbose=True,
                record_all=record_all)
    if record_all:  # INFORMATION: every crossing to t_end, summarised by label bins of 0.01
        X = sorted(o.pop("crossings"))
        bins = {}
        for tc, lab, fam, cc in X:
            kb = round(lab, 2)
            if kb not in bins or tc < bins[kb][0]: bins[kb] = (tc, fam, cc)
        o["first_crossing_per_label_bin"] = sorted([[k, v[0], v[1], v[2]] for k, v in bins.items()])
        o["n_crossing_cells"] = len(X)
        with open(os.path.join(HERE, "moc_allx.jsonl"), "a") as fh:
            fh.write(json.dumps(dict(o, row=name, dtau=dtau, xmin=xmin, tend=tend)) + "\n")
        print(json.dumps(o)[:3000], flush=True)
        return
    o.update(row=name, dtau=dtau, xmin=xmin, tend=tend, nfeet=len(r0), wall=round(time.time() - t0, 1))
    with open(os.path.join(HERE, "moc_rows.jsonl"), "a") as fh:
        fh.write(json.dumps(o) + "\n")
    print(json.dumps(o), flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "ka":
        ka()
    elif sys.argv[1] == "row":
        row(sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]))
    elif sys.argv[1] == "rowall":  # information only
        row(sys.argv[2], float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), record_all=True)
