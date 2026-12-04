#!/usr/bin/env python3
"""DR4FA1 power, calibration, twins and error check: MOCK SKIES ONLY (criteria e08b30c962, sections 3-6).

Forms no data Delta (the pools are loaded with with_data_vt=False).  Plants: TP6_f (record size), A*_f (TP6 shape scaled
so V's paired F_s = +0.0836), B* (1 + beta max(0, m - 13), scaled the same way).  Sky roles: twins 0-9, power 10-29,
calibration 54-63.  Output fa1_power.json / .out, committed before fa1_run.py forms any data Delta.
POST HOC, information only.  Matching on g_N does not depend on the footing; a0 enters only the plants.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
  caffeinate -i nice -n 17 python3 -I -B fa1_power.py
"""
import sys
sys.dont_write_bytecode = True
import json, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fa1_common as C  # noqa: E402
sys.path.pop(0)

lines = []


def P_(s=""):
    print(s, flush=True); lines.append(s)


def main():
    t0 = time.time()
    OUT = {"criteria_commit": "e08b30c962"}
    P_("DR4FA1 power / calibration / twins (mock skies only). " + C.HDR)
    P_("  matching on g_N does not depend on the footing; a0 enters only the planted templates (TP6_f, A*_f).")
    pools = {t: C.load_pool(t, with_data_vt=False) for t in C.TAGS}
    for t in C.TAGS:
        P_(f"  {t}: wide pool {pools[t].n} pairs")
    specs = {t: C.build_specs(pools[t]) for t in C.TAGS}
    eg, ea = C.uv_edges(pools["U"], pools["V"])
    uvs = {t: C.uv_spec(pools[t], eg, ea, "2d") for t in C.TAGS}
    OUT["uv_edges"] = dict(log_gN=eg[1:-1].tolist(), Mabs=ea[1:-1].tolist())
    P_("  UV grid: log10 g_N inner edges " + " ".join(f"{x:.3f}" for x in eg[1:-1]) + "; M_abs inner edges "
       + " ".join(f"{x:.2f}" for x in ea[1:-1]))

    base = {}

    def sky_row(t, r, i, fac=None, tag="base"):
        sp = specs[t][r]; Pl = pools[t]
        vt = Pl.sky_v[i] if fac is None else Pl.sky_v[i] * fac
        return sp.sky(i, vt, bkey=(tag,))

    def base_row(t, r, i):
        k = (t, r, i)
        if k not in base:
            base[k] = sky_row(t, r, i)
        return base[k]

    def paired(t, r, facfn, tag, skies=C.CAL_SKIES):
        d = [sky_row(t, r, i, facfn(t, i), tag)["val"] - base_row(t, r, i)["val"] for i in skies]
        return float(np.mean(d)), float(np.std(d, ddof=1) / np.sqrt(len(d)))

    # ------------------------------------------------------------ calibration of A*_f and B* on V's calibration skies
    P_("")
    P_("1. Calibration (V calibration skies 54-63; paired F_s = planted - unplanted, same sky; target +0.0836)")
    amp = {}
    for f in C.FOOTS:
        a = 0.5; hist = []
        for step in range(3):
            F, _ = paired("V", "F_s", lambda t, i, a=a, f=f: C.law_factor(pools[t], i, a, f), f"cal_A_{f}_{step}")
            hist.append((a, F))
            a_new = a * C.ROW_TARGET / F if F > 0 else 3.0
            a = min(a_new, 3.0)
        F, _ = paired("V", "F_s", lambda t, i, a=a, f=f: C.law_factor(pools[t], i, a, f), f"cal_A_{f}_fin")
        hist.append((a, F))
        amp[f] = a
        P_(f"  A*_{f}: ginf - 1 steps " + "; ".join(f"{x:.4f} -> F_s {y:+.4f}" for x, y in hist) + f"  => ginf - 1 = {a:.4f}"
           + (" (CAP 3.0 BINDS)" if a >= 3.0 else ""))
    b = 0.03; hist = []
    for step in range(3):
        F, _ = paired("V", "F_s", lambda t, i, b=b: C.faint_factor(pools[t], b), f"cal_B_{step}")
        hist.append((b, F)); b = b * C.ROW_TARGET / F
    F, _ = paired("V", "F_s", lambda t, i, b=b: C.faint_factor(pools[t], b), "cal_B_fin")
    hist.append((b, F))
    beta = b
    P_("  B*: beta steps " + "; ".join(f"{x:.5f} -> F_s {y:+.4f}" for x, y in hist) + f"  => beta = {beta:.5f} per mag above G 13")
    OUT["calibration"] = dict(A_amp=amp, beta=beta, TP6_ginf=C.TP6_GINF)

    plants = {f"TP6_{f}": (lambda t, i, f=f: C.tp6_factor(pools[t], i, f)) for f in C.FOOTS}
    plants.update({f"A*_{f}": (lambda t, i, f=f: C.law_factor(pools[t], i, amp[f], f)) for f in C.FOOTS})
    plants["B*"] = lambda t, i: C.faint_factor(pools[t], beta)

    # ------------------------------------------------------------ expectations (paired means on calibration skies)
    P_("")
    P_("2. Expectations e_P(row) = mean over calibration skies 54-63 of (planted - unplanted), +- SEM")
    E = {}
    for t in C.TAGS:
        E[t] = {}
        for pn, fn in plants.items():
            E[t][pn] = {}
            for r in C.ROWS:
                m, se = paired(t, r, fn, f"exp_{pn}")
                E[t][pn][r] = dict(val=m, sem=se)
        P_(f"  {t}:" + " " * 6 + " ".join(f"{r:>15s}" for r in C.ROWS))
        for pn in plants:
            P_(f"    {pn:9s} " + " ".join(f"{E[t][pn][r]['val']:+.4f}({E[t][pn][r]['sem']:.4f})" for r in C.ROWS))
        nb = {r: np.mean([base_row(t, r, i)["val"] for i in C.CAL_SKIES]) for r in C.ROWS}
        P_(f"    Newton mean on calibration skies (unplanted, vs other 63): " + " ".join(f"{r} {nb[r]:+.4f}" for r in C.ROWS))
        for f in C.FOOTS:
            P_(f"    share of the row a record-size law makes in {t} (TP6_{f} F_s / 0.0836): {E[t]['TP6_' + f]['F_s']['val'] / C.ROW_TARGET:+.3f}")
    OUT["expectations"] = E

    # UV expectations
    def uvsky(i, facU=None, facV=None, tag="uvbase"):
        PU, PV = pools["U"], pools["V"]
        vU = PU.sky_v[i] if facU is None else PU.sky_v[i] * facU
        vV = PV.sky_v[i] if facV is None else PV.sky_v[i] * facV
        return C.uv_diff(uvs["U"], uvs["V"], vU, uvs["U"].cell_sky[i], vV, uvs["V"].cell_sky[i], i, i, bkey=(tag, i))
    uvb = {i: uvsky(i) for i in C.CAL_SKIES}
    EUV = {}
    for pn, fn in plants.items():
        d = [uvsky(i, fn("U", i), fn("V", i), f"uv_{pn}")["val"] - uvb[i]["val"] for i in C.CAL_SKIES]
        EUV[pn] = dict(val=float(np.mean(d)), sem=float(np.std(d, ddof=1) / np.sqrt(len(d))))
    P_("  D_UV expectations (V - U at matched g_N x M_abs): " + "; ".join(f"{pn} {v['val']:+.4f} ({v['sem']:.4f})" for pn, v in EUV.items())
       + f"; Newton mean {np.mean([uvb[i]['val'] for i in C.CAL_SKIES]):+.4f}")
    OUT["expectations_UV"] = EUV

    # ------------------------------------------------------------ E1 error check on Newton skies 0-29
    P_("")
    P_("3. E1: z of C1 and G_m over Newton skies 0-29 as data (SD should be about 1)")
    e1 = {}; newton = {}
    for t in C.TAGS:
        newton[t] = {r: [base_row(t, r, i) for i in C.TWIN_SKIES + C.POWER_SKIES] for r in ("F_s", "C1", "G_m")}
        sdC = float(np.std([x["z"] for x in newton[t]["C1"]], ddof=1)); sdG = float(np.std([x["z"] for x in newton[t]["G_m"]], ddof=1))
        mx = max(sdC, sdG)
        e1[t] = dict(sd_zC1=sdC, sd_zGm=sdG, factor=mx if mx > C.E1_LIMIT else 1.0)
        P_(f"  {t}: SD z(C1) {sdC:.3f}, SD z(G_m) {sdG:.3f}; mean z(C1) {np.mean([x['z'] for x in newton[t]['C1']]):+.2f}, "
           f"mean z(G_m) {np.mean([x['z'] for x in newton[t]['G_m']]):+.2f} -> sigma factor {e1[t]['factor']:.3f}")
    OUT["E1"] = e1

    def kA(t, f): return E[t]["A*_" + f]["C1"]["val"]
    def kB(t): return E[t]["B*"]["C1"]["val"]
    def gB(t): return E[t]["B*"]["G_m"]["val"]
    def aG(t, f): return E[t]["TP6_" + f]["G_m"]["val"]

    # ------------------------------------------------------------ power (skies 10-29)
    P_("")
    P_("4. Power (power skies 10-29; zF = (C1 - k_A,f)/s, zB = (k_B - C1)/s, zG = (G_m - g_B)/s; s x E1 factor)")
    pw = {}; preads = {}
    for t in C.TAGS:
        fe = e1[t]["factor"]; pw[t] = {}; preads[t] = {}
        for pn, fn in plants.items():
            preads[t][pn] = [dict(C1=sky_row(t, "C1", i, fn(t, i), f"pw_{pn}"), G_m=sky_row(t, "G_m", i, fn(t, i), f"pw_{pn}"))
                             for i in C.POWER_SKIES]
        for f in C.FOOTS:
            PA = np.mean([(kB(t) - x["C1"]["val"]) / (x["C1"]["sig"] * fe) >= 2 for x in preads[t]["A*_" + f]])
            PB = np.mean([(x["C1"]["val"] - kA(t, f)) / (x["C1"]["sig"] * fe) >= 2 for x in preads[t]["B*"]])
            GT = np.mean([(x["G_m"]["val"] - gB(t)) / (x["G_m"]["sig"] * fe) >= 2 for x in preads[t]["TP6_" + f]])
            GB = np.mean([(aG(t, f) - x["G_m"]["val"]) / (x["G_m"]["sig"] * fe) >= 2 for x in preads[t]["B*"]])
            GTa = np.mean([(x["G_m"]["val"] - gB(t)) / (x["G_m"]["sig"] * fe) >= 2 for x in preads[t]["A*_" + f]])
            aGs = E[t]["A*_" + f]["G_m"]["val"]
            GBa = np.mean([(aGs - x["G_m"]["val"]) / (x["G_m"]["sig"] * fe) >= 2 for x in preads[t]["B*"]])
            TPc = np.mean([(kB(t) - x["C1"]["val"]) / (x["C1"]["sig"] * fe) >= 2 for x in preads[t]["TP6_" + f]])
            pw[t][f] = dict(C1=float(min(PA, PB)), C1_A=float(PA), C1_B=float(PB), G_m=float(min(GT, GB)), G_m_TP6=float(GT),
                            G_m_B=float(GB), G_m_Astar=float(min(GTa, GBa)), C1_TP6_side=float(TPc),
                            mean_sig_C1=float(np.mean([x["C1"]["sig"] for x in preads[t]["B*"]])),
                            mean_sig_Gm=float(np.mean([x["G_m"]["sig"] for x in preads[t]["B*"]])))
            P_(f"  {t} {f:9s}: power C1 {pw[t][f]['C1']:.2f} (A*-side {PA:.2f}, B*-side {PB:.2f}; TP6 skies below k_B by 2 s: {TPc:.2f}) | "
               f"power G_m {pw[t][f]['G_m']:.2f} (TP6-side {GT:.2f}, B*-side {GB:.2f}; with A* {pw[t][f]['G_m_Astar']:.2f}) | "
               f"k_A {kA(t, f):+.4f}, k_B {kB(t):+.4f}, g_B {gB(t):+.4f}, a_G {aG(t, f):+.4f}")
    OUT["power"] = pw

    # UV power
    uvp = {}
    uvreads = {pn: [uvsky(i, plants[pn]("U", i), plants[pn]("V", i), f"uvp_{pn}") for i in C.POWER_SKIES] for pn in ("B*", "TP6_canonical", "TP6_alt")}
    for f in C.FOOTS:
        bUV = EUV["B*"]["val"]
        PB = np.mean([abs(x["val"]) / x["sig"] >= 2 for x in uvreads["B*"]])
        PT = np.mean([abs(x["val"] - bUV) / x["sig"] >= 2 for x in uvreads["TP6_" + f]])
        uvp[f] = dict(power=float(min(PB, PT)), B_side=float(PB), TP6_side=float(PT), mean_sig=float(np.mean([x["sig"] for x in uvreads["B*"]])))
        P_(f"  D_UV {f:9s}: power {uvp[f]['power']:.2f} (B*-side {PB:.2f}, TP6-side {PT:.2f}); b_UV {bUV:+.4f}, mean sigma {uvp[f]['mean_sig']:.4f}")
    OUT["power_UV"] = uvp

    # ------------------------------------------------------------ twins (skies 0-9)
    P_("")
    P_("5. Twins (skies 0-9)")
    TW = {}
    for t in C.TAGS:
        fe = e1[t]["factor"]; TW[t] = {}
        reads = {pn: [dict(C1=sky_row(t, "C1", i, plants[pn](t, i), f"tw_{pn}"), G_m=sky_row(t, "G_m", i, plants[pn](t, i), f"tw_{pn}"),
                           F_s=sky_row(t, "F_s", i, plants[pn](t, i), f"tw_{pn}")) for i in C.TWIN_SKIES]
                 for pn in ("A*_canonical", "A*_alt", "B*")}
        reads["N"] = [dict(C1=base_row(t, "C1", i), G_m=base_row(t, "G_m", i), F_s=base_row(t, "F_s", i)) for i in C.TWIN_SKIES]
        red_n = [x["val"] - y["val"] for x, y in zip(newton[t]["F_s"], newton[t]["C1"])]
        s_red = float(np.std(red_n, ddof=1))
        for f in C.FOOTS:
            pc, pg = pw[t][f]["C1"], pw[t][f]["G_m"]

            def w_of(x):
                return C.word(x["C1"]["val"], x["C1"]["sig"], x["G_m"]["val"], x["G_m"]["sig"], kA(t, f), kB(t), gB(t), pc, pg, fe)
            wa = [w_of(x) for x in reads["A*_" + f]]
            wb = [w_of(x) for x in reads["B*"]]
            wn = [w_of(x) for x in reads["N"]]
            TA = sum(w[0].startswith("ACCELERATION CARRIES IT") for w in wa)
            TB = sum(w[0].startswith("FAINTNESS CARRIES IT") for w in wb)
            TN = sum(not (w[0].startswith("ACCELERATION") or w[0].startswith("FAINTNESS") or w[0].startswith("BOTH")) for w in wn)
            # T-S mass scramble
            ts = []
            for j, i in enumerate(C.TWIN_SKIES):
                Pl = pools[t]
                rng = C.rng_of("scramble", C.TAGS.index(t), i)
                fb = C.fine_sep_of(Pl.s); Ms = Pl.M.copy()
                for k in range(28):
                    ib = np.flatnonzero(fb == k)
                    Ms[ib] = Pl.M[ib[rng.permutation(len(ib))]]
                sps = C.build_specs(Pl, M_override=Ms, rows=["C1"])["C1"]
                fac = plants["A*_" + f](t, i)
                c1s = sps.sky(i, Pl.sky_v[i] * fac, bkey=("ts", f))
                x = reads["A*_" + f][j]
                rt = (x["F_s"]["val"] - x["C1"]["val"]) / s_red
                rs_ = (x["F_s"]["val"] - c1s["val"]) / s_red
                ts.append(dict(red_true_z=float(rt), red_scr_z=float(rs_), C1_scr=c1s["val"], C1=x["C1"]["val"], F_s=x["F_s"]["val"]))
            TSa = sum(x["red_true_z"] >= 2 for x in ts); TSb = sum(abs(x["red_scr_z"]) < 2 for x in ts)
            ok = dict(T_A=TA >= 8, T_B=TB >= 8, T_N=TN >= 9, T_S=(TSa >= 8 and TSb >= 8))
            TW[t][f] = dict(T_A=TA, T_B=TB, T_N=TN, T_S_true=TSa, T_S_scr=TSb, sigma_red=s_red, ok=ok,
                            words_A=[w[0] for w in wa], words_B=[w[0] for w in wb], words_N=[w[0] for w in wn],
                            zA=[[round(v, 2) for v in w[1:]] for w in wa], zB=[[round(v, 2) for v in w[1:]] for w in wb],
                            zN=[[round(v, 2) for v in w[1:]] for w in wn], T_S=ts)
            P_(f"  {t} {f:9s}: T-A {TA}/10, T-B {TB}/10, T-N {TN}/10, T-S Red true >= 2s {TSa}/10, scrambled |z| < 2 {TSb}/10 "
               f"(sigma_Red {s_red:.4f}) -> " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in ok.items()))
            P_(f"      A*: C1 mean {np.mean([x['C1']['val'] for x in reads['A*_' + f]]):+.4f}, F_s mean {np.mean([x['F_s']['val'] for x in reads['A*_' + f]]):+.4f}, "
               f"G_m mean {np.mean([x['G_m']['val'] for x in reads['A*_' + f]]):+.4f}; scrambled C1 mean {np.mean([x['C1_scr'] for x in ts]):+.4f}")
            P_(f"      words A*: {sorted(set(w[0] for w in wa))}; B*: {sorted(set(w[0] for w in wb))}; N: {sorted(set(w[0] for w in wn))}")
        P_(f"      B*: C1 mean {np.mean([x['C1']['val'] for x in reads['B*']]):+.4f}, F_s mean {np.mean([x['F_s']['val'] for x in reads['B*']]):+.4f}, "
           f"G_m mean {np.mean([x['G_m']['val'] for x in reads['B*']]):+.4f}")
    # T-UV-N
    un = [uvsky(i, tag="uvn") for i in C.TWIN_SKIES]
    tuvn = sum(abs(x["val"]) / x["sig"] < 2 for x in un)
    TW["UV_N"] = dict(count=int(tuvn), ok=bool(tuvn >= 9), z=[x["z"] for x in un])
    P_(f"  T-UV-N: |z| < 2 in {tuvn}/10 -> {'PASS' if tuvn >= 9 else 'FAIL'} (z " + " ".join(f"{x['z']:+.2f}" for x in un) + ")")
    OUT["twins"] = TW

    # ------------------------------------------------------------ COMP information plant (record's added-velocity skies, 0-9)
    P_("")
    P_("6. Information: the record's COMP skies (fixed added velocity) as data against the Newton skies (skies 0-9; mean, SD)")
    comp = {}
    for t in C.TAGS:
        Pl = pools[t]; comp[t] = {}
        for r in ("F_s", "C1", "C1v", "G_m", "V_m", "S_m"):
            sp = specs[t][r]
            v = [sp.matched(Pl.comp_v[i], sp.cell_fn(Pl.comp_s[i]), i, (r, "comp", i))["val"] for i in C.TWIN_SKIES]
            nb = [base_row(t, r, i)["val"] for i in C.TWIN_SKIES]
            comp[t][r] = dict(mean=float(np.mean(v)), sd=float(np.std(v, ddof=1)), newton_mean=float(np.mean(nb)))
        P_(f"  {t}: " + "; ".join(f"{r} {comp[t][r]['mean']:+.4f} (SD {comp[t][r]['sd']:.4f}; Newton {comp[t][r]['newton_mean']:+.4f})" for r in comp[t]))
    OUT["comp_information"] = comp

    OUT["wall_s"] = time.time() - t0
    json.dump(OUT, open(os.path.join(C.HERE, "fa1_power.json"), "w"), indent=1, default=C.jdump)
    P_(f"wall {OUT['wall_s']:.0f} s. No data vtilde entered any statistic (the pool cache holds it; this script never passes it to a cell). " + C.HDR)
    open(os.path.join(C.HERE, "fa1_power.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
