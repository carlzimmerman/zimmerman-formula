# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA3 P5 (core double-counting on SPARC), P6 (lensing vs dynamics), D2 (GW timing; the counted-once f = 0 end as a
mass; a pasted estimate), 13.4 (alpha = 0.46 check). CRITERIA.md section 13, DEPARTURES.md D2.
    nice -n 17 python3 pa3_p56.py   -> pa3_p56.json / pa3_p56.out
kappa = 1/2 and 5.41 FITTED; footings never pooled; POST HOC. Units kpc, Msun, km/s unless marked. 1 thread."""
import os, sys, json, math
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import pa2_lib as L
Q = L.Q; Q8 = Q.Q8; GK, R = L.GK, L.R; FEET = L.FEET; BANNER = L.BANNER
R541 = 5.41
FGRID = [0.0, 0.01, 0.02, 0.05] + [round(0.1 * k, 1) for k in range(1, 11)]
LINE = 0.0660
C_SI = 299792458.0; G_SI = 6.67430e-11; MSUN = 1.98847e30; KPC = 3.0856775814913673e19


def fit_mean(q, lgp):
    """Q8.fit_one plus the weighted mean residual at the chosen Upsilon."""
    OK, W = q["OK"], q["W"]
    r = np.where(OK, np.log10(q["GO"])[:, None] - lgp, 0.0); Wm = np.where(OK, W[:, None], 0.0)
    wr2 = (Wm * r * r).sum(-2); ws = np.broadcast_to(Wm.sum(-2), wr2.shape); wr = (Wm * r).sum(-2)
    i = np.argmin(wr2 / np.maximum(ws, 1e-300), axis=-1)
    take = lambda a: np.take_along_axis(np.asarray(a), np.asarray(i)[..., None], -1)[..., 0]
    return take(wr2), take(ws), i, take(wr)


def sparc_set(f):
    a0k = Q.A0K[f]; K = L.KMIN[f]; out = []
    for q, pt in zip(Q.GALS, Q.PARTS[f]):
        mt = q["meta"]; Mb = Q.sparc_Mb(q); rd = mt["Rdisk"] if mt["Rdisk"] > 0 else Q.rd_of(Mb); rt = Q.r_ta(Mb)
        fn = Q.expdisc(Mb, 3.2 * rd)
        sR = Q.solve_tf(fn, R * Mb, K, rt, n=500); s5 = Q.solve_tf(fn, R541 * Mb, K, rt, n=500)
        x = q["R"]
        g562 = np.array([GK * Q.Mat(sR, xx, rt) / xx ** 2 for xx in x]) * Q.ACC
        g541 = np.array([GK * Q.Mat(s5, xx, rt) / xx ** 2 for xx in x]) * Q.ACC
        gtr = np.array([GK * R541 * fn(min(xx, rt)) / xx ** 2 for xx in x]) * Q.ACC
        lU = np.log(Q8.UPS); lN = np.log(Q8.NODES)
        Tf = np.array([np.interp(lU, lN, pt["T"][:, j]) for j in range(pt["T"].shape[1])])
        ropt = 3.2 * rd
        out.append(dict(q=q, Tf=Tf, g={"TF541": g541, "TF562": g562, "trace541": gtr}, Mb=Mb, ropt=ropt,
                        fopt={"TF541": Q.Mat(s5, ropt, rt) / fn(ropt), "TF562": Q.Mat(sR, ropt, rt) / fn(ropt), "trace541": R541}))
    return out


def grade_f(S, f, prof, fac, power=2):
    a0 = Q8.FOOT[f]; rows = []
    for it in S:
        q = it["q"]; GB = q["GB"]; gm = it["g"][prof] * (q["R"] ** (2 - power) if power != 2 else 1.0)
        lgl = np.log10(np.maximum(Q8.nu(GB / a0) * GB + fac * gm[:, None], 1e-300))
        rows.append(fit_mean(q, lgl + it["Tf"]))
    wr2 = sum(r[0] for r in rows); ws = sum(r[1] for r in rows); wr = sum(r[3] for r in rows)
    U = float(np.median(Q8.UPS[np.asarray([r[2] for r in rows])]))
    rms = float(math.sqrt(wr2 / ws)); st = dict(rms=rms, U_median=U)
    return dict(rms=rms, mean=float(wr / ws), U=U, q8line=bool(Q8.line(st)), gate=bool(rms <= LINE and 0.50 <= U <= 0.80))


if __name__ == "__main__":
    OUT = []
    def P_(s=""): print(s, flush=True); OUT.append(str(s))
    P_(BANNER); P_("PA3 P5 / P6 / D2 / 13.4. kappa = 1/2 and 5.41 FITTED; footings never pooled; POST HOC.")
    RES = dict(banner=BANNER, lane="PA3", part="P5 P6 D2 13.4", per_foot={}); allok = True
    pa2j = json.load(open(os.path.join(HERE, "..", "PA2_local_phase_rule", "pa2.json")))
    for f in FEET:
        E = RES["per_foot"][f] = {}; a0k = Q.A0K[f]; K = L.KMIN[f]
        P_(f"\n===== [{f}] a0 {Q8.FOOT[f]:.5g} m/s^2, K_min {K:.4g}")
        S = sparc_set(f)
        # ---- P5
        tab = {}
        for prof in ("TF541", "TF562", "trace541"):
            tab[prof] = [dict(f=fac, **grade_f(S, f, prof, fac)) for fac in FGRID]
        ref = pa2j["per_foot"][f]["KA1"]["G1"]
        k1 = tab["TF562"][-1]; kaP5a = bool(abs(k1["rms"] - ref["rms"]) <= 1e-4 and abs(k1["U"] - ref["U"]) < 0.005)
        kaP5b = bool(tab["TF541"][0]["rms"] == tab["TF562"][0]["rms"] == tab["trace541"][0]["rms"])
        tw = grade_f(S, f, "TF541", 1.0, power=1); mtP5 = bool(abs(tw["rms"] - tab["TF541"][-1]["rms"]) > 0.005)
        P_(f"KA-P5a TF562 f = 1 G1 {k1['rms']:.4f}@{k1['U']:.2f} vs PA2 {ref['rms']:.4f}@{ref['U']:.2f} -> {'PASS' if kaP5a else 'FAIL'}; KA-P5b f = 0 identical across profiles -> {'PASS' if kaP5b else 'FAIL'}; "
           f"MT-P5 (G M / r) rms {tw['rms']:.4f} vs {tab['TF541'][-1]['rms']:.4f} -> {'BITES' if mtP5 else 'DOES NOT BITE'}")
        allok &= kaP5a and kaP5b and mtP5
        for prof in tab:
            P_(f"P5 {prof}: f | rms | mean | U | gate(rms<=0.0660 & U in [0.5,0.8]) | Q8 line")
            for r in tab[prof]:
                P_(f"   {r['f']:.2f} | {r['rms']:.4f} | {r['mean']:+.4f} | {r['U']:.2f} | {'P' if r['gate'] else 'F'} | {'P' if r['q8line'] else 'F'}")
        fmax = {}
        for prof in tab:
            ok = [r["f"] for r in tab[prof] if r["gate"]]
            # largest f such that every f' <= f on the grid keeps the gate
            fm = None
            for r in tab[prof]:
                if r["gate"]: fm = r["f"]
                else: break
            fmax[prof] = fm
            fr = float(np.median([it["fopt"][prof] for it in S])) * (fm or 0.0)
            P_(f"P5 {prof}: largest f keeping the gate (contiguous from 0) {fm}; median M_med/M_b inside r_opt = 3.2 R_d at that f {fr:.3f}")
        w = fmax["TF541"]
        p5w = "SURVIVES" if w == 1.0 else (f"NEEDS A LIGHT CORE (largest f {w})" if (w is not None and w > 0.05) else "FAILS")
        E["P5"] = dict(table=tab, fmax=fmax, word=p5w, KA_P5a=kaP5a, KA_P5b=kaP5b, MT_P5=mtP5,
                       ropt_frac_at_f1={p: float(np.median([it["fopt"][p] for it in S])) for p in tab})
        P_(f"P5 word (TF541): {p5w}")
        # ---- D2: Milky-Way-like galaxy, mass inside 30 kpc
        Mmw = 6e10; fn = Q.expdisc(Mmw, 3.2 * Q.rd_of(Mmw)); rt = Q.r_ta(Mmw); s5 = Q.solve_tf(fn, R541 * Mmw, K, rt)
        M30 = Q.Mat(s5, 30.0, rt); fm = w or 0.0
        gN30 = GK * fn(30.0) / 900.0; gl30 = Q.glaw(gN30, a0k)
        E["MW"] = dict(rd=Q.rd_of(Mmw), Mb30=fn(30.0), MTF30_f1=M30, allowed_f=fm, allowed_M30_over_Mb=fm * M30 / Mmw, allowed_M30_over_Mb30=fm * M30 / fn(30.0),
                       dex_at_f1=math.log10(1 + GK * M30 / 900.0 / gl30), dex_at_fmax=math.log10(1 + fm * GK * M30 / 900.0 / gl30))
        # tolerated extra mass inside 30 kpc so that the 30 kpc acceleration rises by at most the line (0.066 dex), reported
        dM_line = (10 ** LINE - 1) * gl30 * 900.0 / GK
        # pasted estimate: uniform 4e11 inside 60 kpc
        Mc30 = 4e11 * (30 / 60) ** 3; rise = GK * Mc30 / 900.0 / gl30
        E["MW"]["pasted"] = dict(Mcore30=Mc30, rise_frac=rise, rise_dex=math.log10(1 + rise), dM_for_0p066dex_over_Mb=dM_line / Mmw)
        P_(f"D2 Milky-Way-like (M_b 6e10, R_d {Q.rd_of(Mmw):.2f} kpc): M_b(<30) {fn(30.0):.3g}; TF541 core mass inside 30 kpc at f = 1 {M30:.3g} ({M30/Mmw:.3f} M_b), "
           f"raising g(30) by {E['MW']['dex_at_f1']:.3f} dex; at P5's largest f {fm}: {fm*M30/Mmw:.3f} M_b ({fm*M30/fn(30.0):.3f} M_b(<30)), {E['MW']['dex_at_fmax']:.3f} dex")
        P_(f"D2 pasted estimate: uniform 4e11 Msun inside 60 kpc -> {Mc30:.3g} inside 30 kpc -> +{100*rise:.1f} % ({math.log10(1+rise):.3f} dex) on the law at 30 kpc "
           f"(pasted: about 22 %, 0.088 dex); mass inside 30 kpc that adds 0.066 dex at 30 kpc: {dM_line/Mmw:.3f} M_b (pasted: about 0.3)")
        # ---- P6 (b): lens / dyn ratios
        p6b = {}
        for Mb in (1e9, 1e10, 1e11):
            fn = Q.expdisc(Mb, 3.2 * Q.rd_of(Mb)); rt = Q.r_ta(Mb); s5 = Q.solve_tf(fn, R541 * Mb, K, rt); rows = []
            for x in (10.0, 30.0, 100.0):
                gN = GK * fn(min(x, rt)) / x ** 2; gm = GK * Q.Mat(s5, x, rt) / x ** 2; gl = Q.glaw(gN, a0k)
                rows.append(dict(r=x, f1=(gN + gm) / (gl + gm), fmax=(gN + fm * gm) / (gl + fm * gm), f0=gN / gl))
            p6b[f"{Mb:.0e}"] = rows
            P_(f"P6b M_b {Mb:.0e}: M_lens/M_dyn at 10 / 30 / 100 kpc: f = 1 " + " / ".join(f"{r['f1']:.3f}" for r in rows)
               + f"; f = {fm} " + " / ".join(f"{r['fmax']:.3f}" for r in rows) + "; f = 0 " + " / ".join(f"{r['f0']:.3f}" for r in rows))
        # ---- P6 (c): KiDS lens points
        def kids(fac, Rm, law_in_lens):
            d = []
            cache = {}
            for p in Q.LE:
                Mb = p["Mb"] / Q.MS; r = math.sqrt(Q.G_SI * p["Mb"] / p["gbar"]) / Q.KPC_M; key = round(math.log10(Mb), 6)
                if key not in cache:
                    fn = Q.expdisc(Mb, 3.2 * Q.rd_of(Mb)); rt = Q.r_ta(Mb); cache[key] = (fn, rt, Q.solve_tf(fn, Rm * Mb, K, rt))
                fn, rt, s = cache[key]
                gX = Q.G_SI * Q.Mat(s, r, rt) * Q.MS / (r * Q.KPC_M) ** 2
                gb = Q.glaw_SI(p["gbar"], a0k * Q.ACC) if law_in_lens else p["gbar"]
                d.append(math.log10(p["gobs"] / (gb + fac * gX)))
            return float(np.mean(d)) - Q.BASE[f][0], float(np.mean(d))
        c2_law_562 = kids(1.0, R, True)
        Pt = L.build(f); dc = float(np.mean([p["d_c"] for p in Pt if p["cls"] == "LE"]))
        kaP6 = bool(abs(c2_law_562[1] - dc) <= 1e-9)
        c2_1 = kids(1.0, R541, False)[0]; c2_0 = kids(0.0, R541, False)[0]; c2_m = kids(fm, R541, False)[0]
        mtP6 = bool(abs(c2_1 - c2_0) > 0.01)
        c2_dyn541 = kids(1.0, R541, True)[0]
        P_(f"KA-P6 lens prediction with the law in, R 5.562: mean d {c2_law_562[1]:+.6f} vs PA2 condensed d_c mean {dc:+.6f} -> {'PASS' if kaP6 else 'FAIL'}; "
           f"MT-P6 (drop the core at f = 1) C2 moves {c2_0 - c2_1:+.3f} -> {'BITES' if mtP6 else 'DOES NOT BITE'}")
        P_(f"P6c KiDS lens C2 (|C2| <= 0.05): light sees g_bar + f g_core: f = 1 {c2_1:+.3f}; f = {fm} {c2_m:+.3f}; f = 0 {c2_0:+.3f}; if light also saw the law (R 5.41, f = 1) {c2_dyn541:+.3f}")
        allok &= kaP6 and mtP6
        short = max(c2_1, c2_m)
        E["P6"] = dict(ratios=p6b, C2=dict(f1=c2_1, fmax=c2_m, f0=c2_0, law_in_lens=c2_dyn541), KA_P6=kaP6, MT_P6=mtP6,
                       word=("LENSING MATCHES DYNAMICS" if abs(c2_1) <= 0.05 or abs(c2_m) <= 0.05 else
                             f"LENSING FALLS SHORT BY {min(c2_1, c2_m):+.2f} dex in log g (KiDS lens radii, f = 1 and f = {fm})"))
        P_(f"P6 word: {E['P6']['word']}")
    # ---- D2: GW timing
    Phi = (200e3 / C_SI) ** 2; Lm = 100 * KPC; dt = 2 * Phi * Lm / C_SI
    RES["GW"] = dict(Phi=Phi, L_m=Lm, delay_s=dt, ratio_to_1p7s=dt / 1.7, delay_days=dt / 86400, word=("DISFORMAL ROUTE SURVIVES" if dt <= 1.7 else f"DISFORMAL ROUTE FAILS THE GRAVITATIONAL-WAVE TIMING (by a factor {dt/1.7:.2g})"))
    P_(f"\nP6d GW timing: Phi = (200 km/s / c)^2 = {Phi:.3g}; 2 Phi L / c at L = 100 kpc = {dt:.3g} s = {dt/86400:.1f} days; / 1.7 s = {dt/1.7:.3g} -> {RES['GW']['word']}")
    # ---- 13.4 alpha check
    H0 = 67.4e3 / 3.0856775814913673e22; OL = 0.685
    rho_c = 3 * H0 ** 2 / (8 * math.pi * G_SI); rhoL = OL * rho_c; Lam = 8 * math.pi * G_SI * rhoL / C_SI ** 2
    lhs = C_SI ** 2 * math.sqrt(Lam); rhs = C_SI * math.sqrt(G_SI * rhoL)
    k_red = lhs / rhs                       # reduced Planck mass: Lambda_s^4 = rho_L c^2 = M_Pl,red^2 Lambda (natural units)
    k_full = k_red / math.sqrt(8 * math.pi)  # non-reduced M_Pl: a0 = alpha^3 c^2 sqrt(Lambda / 8 pi)
    a_red = (0.5 / k_red) ** (1 / 3); a_full = (0.5 / k_full) ** (1 / 3)
    RES["alpha_check"] = dict(kappa_over_alpha3_reduced=k_red, sqrt8pi=math.sqrt(8 * math.pi), alpha_reduced=a_red, kappa_over_alpha3_nonreduced=k_full, alpha_nonreduced=a_full,
                              word=("ARITHMETIC HOLDS (reduced Planck mass)" if abs(k_red - 5.01) < 0.01 and abs(a_red - 0.46) < 0.01 else "ARITHMETIC WRONG"))
    P_(f"13.4 alpha: c^2 sqrt(Lambda) / (c sqrt(G rho_L)) = {k_red:.4f} (sqrt(8 pi) = {math.sqrt(8*math.pi):.4f}); kappa = 1/2 -> alpha = {a_red:.4f} (reduced M_Pl); "
           f"with the non-reduced M_Pl kappa = {k_full:.3f} alpha^3 -> alpha = {a_full:.3f} -> {RES['alpha_check']['word']}")
    RES["known_answers_and_twins_all_ok"] = bool(allok); P_(f"\nknown answers and twins all ok: {allok}")
    json.dump(RES, open(os.path.join(HERE, "pa3_p56.json"), "w"), indent=1, default=lambda o: o.item() if hasattr(o, "item") else str(o))
    open(os.path.join(HERE, "pa3_p56.out"), "w").write("\n".join(OUT) + "\n")
