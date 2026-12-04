#!/usr/bin/env python3
"""DR4FA2 data run (criteria FROZEN_CRITERIA.md, d9e9e793fa).  One run, after fa2_twins.py's outputs are committed.
Q1 reproduction; Q2 pipeline equalisations E1-E7; Q3 parallax zero point Z1-Z7, ZS and the grid; Q4 matched apparent
magnitude; Q5 distance slices; the words.  POST HOC, information only.  D_UV does not depend on the footing.
  caffeinate -i nice -n 17 python3 -I -B fa2_run.py
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sys
sys.dont_write_bytecode = True
import json, math, os, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import fa2_lib as L  # noqa: E402
from fa2_twins import crossing  # noqa: E402
sys.path.pop(0)

lines = []


def P(s=""):
    print(s, flush=True); lines.append(s)


def fmt(r):
    return f"{r['val']:+.4f} +- {r['sig']:.4f} (z {r['z']:+.2f}, {r['ncell']} cells)"


def main():
    t0 = time.time()
    P("DR4FA2 data run (POST HOC, information only). " + L.HDR)
    TWN = json.load(open(os.path.join(L.HERE, "fa2_twins.json")))
    gates = TWN["gates"]
    P(f"  twin gates (fa2_twins.json): {gates}")
    S = L.setup(P)
    R0, cells, smp, wide = S["R0"], S["cells"], S["smp"], S["wide"]
    vt0 = {t: R0[t]["o"]["vt"] for t in L.TAGS}
    VT0 = {t: R0[t]["VT"] for t in L.TAGS}
    RES = dict(criteria="d9e9e793fa", gates=gates)

    def D(cc, vt, VT, tag, ncell=30, boot=True, sky_cells=(None, None)):
        return L.dUV(cc["U"], vt["U"], VT["U"], cc["V"], vt["V"], VT["V"], ncell, None, None, boot, tag, sky_cells)

    # ================= Q1
    P("\nQ1: D_UV at matched g_N (6) x M_abs (5) of the fainter star, wide pools 2-30 kAU, cells per pair from the data")
    r1 = D(cells, vt0, VT0, "P0")
    D1, s1 = r1["val"], r1["sig"]
    q1w = "REPRODUCED" if (abs(D1 - L.D_FA1) <= L.S_FA1 and D1 / s1 >= 2) else "NOT REPRODUCED"
    P(f"  D1 = {fmt(r1)}   DR4FA1 +0.0734 +- 0.0130   difference {D1 - L.D_FA1:+.4f}   -> Q1: {q1w}")
    info = {}
    # DR4FA1's convention: mock pairs in cells by their own sky s (g_N), M_abs from the data
    skc = {}
    for t in L.TAGS:
        lg_sky = np.log10(L.G * R0[t]["q"]["M"][None, :] * L.MSUN / (R0[t]["SK"] * L.KAU) ** 2)
        skc[t] = np.where(wide[t][None, :], L.bin_of(lg_sky, S["eg"]) * 5 + L.bin_of(R0[t]["q"]["Mabs"], S["ea"])[None, :], -1)
    info["fa1_cell_convention"] = D(cells, vt0, VT0, "P0fa1", sky_cells=(skc["U"], skc["V"]))
    cg = {t: np.where(wide[t], L.bin_of(R0[t]["q"]["lg"], S["eg"]), -1) for t in L.TAGS}
    info["g_only"] = D(cg, vt0, VT0, "P0g", 6)
    ca = {t: np.where(wide[t], L.bin_of(R0[t]["q"]["Mabs"], S["ea"]), -1) for t in L.TAGS}
    info["Mabs_only"] = D(ca, vt0, VT0, "P0a", 5)
    c1 = {t: np.where(wide[t], 0, -1) for t in L.TAGS}
    info["unmatched"] = D(c1, vt0, VT0, "P0u", 1)
    eg10 = L.q_edges(np.concatenate([R0[t]["q"]["lg"][wide[t]] for t in L.TAGS]), 10)
    ea8 = L.q_edges(np.concatenate([R0[t]["q"]["Mabs"][wide[t]] for t in L.TAGS]), 8)
    cf = {t: L.cells2(R0[t]["q"]["lg"], eg10, R0[t]["q"]["Mabs"], ea8, wide[t]) for t in L.TAGS}
    info["fine_10x8"] = D(cf, vt0, VT0, "P0f", 80)
    for k, v in info.items():
        P(f"  information {k}: {fmt(v)}")
    P("  per cell (g bin, M_abs bin): n_U, n_V, Delta_U, Delta_V")
    for c in range(30):
        A, B = r1["A"], r1["B"]
        P(f"    ({c // 5},{c % 5}) {A['N'][c]:5d} {B['N'][c]:5d}  {A['D'][c]:+.3f}+-{A['S'][c]:.3f}  {B['D'][c]:+.3f}+-{B['S'][c]:.3f}")
    RES["Q1"] = dict(D1=D1, s1=s1, z=D1 / s1, ncell=r1["ncell"], word=q1w, info={k: dict(val=v["val"], sig=v["sig"], ncell=v["ncell"]) for k, v in info.items()},
                     cellsU=dict(D=r1["A"]["D"], S=r1["A"]["S"], N=r1["A"]["N"]), cellsV=dict(D=r1["B"]["D"], S=r1["B"]["S"], N=r1["B"]["N"]))

    # ================= helpers for configurations
    def run_cfg(cfg, tag, mask=None):
        """regenerate both samples' skies at cfg; cells from the configuration's data values (shift-0 edges)."""
        out = {}
        vt, VT, cc, un = {}, {}, {}, {}
        for t in L.TAGS:
            o, SK, VTc, u, s = L.reference(smp[t], t, cfg)
            q = L.quantities(s, o)
            m_ = wide[t] if mask is None else (wide[t] & mask[t])
            cc[t] = L.cells2(q["lg"], S["eg"], q["Mabs"], S["ea"], m_)
            vt[t], VT[t], un[t] = o["vt"], VTc, u
            out[t] = dict(med_d=float(np.median(o["dist"][wide[t]])), unresolved=u)
        r = D(cc, vt, VT, tag)
        r["meta"] = out
        return r

    def subset(mask, tag):
        cc = {t: np.where(mask[t], cells[t], -1) for t in L.TAGS}
        r = D(cc, vt0, VT0, tag)
        kept = {t: int((wide[t] & mask[t]).sum()) for t in L.TAGS}
        sd, vals = L.rand_sd(S, vt0, VT0, kept)
        r["kept"], r["sd_rand"], r["rand_mean"] = kept, sd, float(np.mean(vals))
        return r

    # ================= Q2
    P("\nQ2: pipeline differences equalised")
    Q2 = {}
    Q2["E1a"] = subset({t: smp[t]["R"] < 1e-3 for t in L.TAGS}, "E1a")
    Q2["E1b"] = subset({t: smp[t]["R"] < 1e-4 for t in L.TAGS}, "E1b")
    Q2["E2a"] = run_cfg({"persp": "off"}, "E2a")
    Q2["E2b"] = run_cfg({"persp": "model"}, "E2b")
    Q2["E3"] = run_cfg({"nocorr": True}, "E3")
    Q2["E4"] = run_cfg({"ferr": 1.20}, "E4")
    zmask = {}
    for t in L.TAGS:
        st = smp[t]["star"]
        zmask[t] = np.abs(st["parallax1"] - st["parallax2"]) / np.hypot(st["parallax_error1"], st["parallax_error2"]) < 1.5
    Q2["E5"] = run_cfg({"z15": True}, "E5", mask=zmask)
    Q2["E5"]["kept"] = {t: int((wide[t] & zmask[t]).sum()) for t in L.TAGS}
    Q2["E5"]["sd_rand"], vals = L.rand_sd(S, vt0, VT0, Q2["E5"]["kept"])
    Q2["E5"]["rand_mean"] = float(np.mean(vals))
    Q2["E6"] = run_cfg({"dered": True}, "E6")
    agU = [np.median(L.dereddened(smp[t])["AG"]["2"][wide[t]]) for t in L.TAGS]
    Q2["E6"]["median_AG_star2"] = agU
    Q2["E7"] = subset({t: smp[t]["ruwe_max"] <= L.RUWE_CLEAN for t in L.TAGS}, "E7")
    lab2 = dict(E1a="R_chance < 1e-3 both", E1b="R_chance < 1e-4 both", E2a="velocity perspective off in both mocks (info)",
                E2b="model v_r for every pair in both mocks", E3="parallax-pm correlations zero in both mocks (info)",
                E4="all errors x 1.20 in both mocks", E5="common |dplx|/sigma < 1.5 in data and mock conditioning",
                E6="both de-reddened (A_G model)", E7="ruwe_max <= 1.0127 both (info)")
    for k, r in Q2.items():
        extra = ""
        if "kept" in r:
            extra = (f"; kept U {r['kept']['U']:,d} ({r['kept']['U'] / wide['U'].sum() * 100:.0f} %), V {r['kept']['V']:,d} "
                     f"({r['kept']['V'] / wide['V'].sum() * 100:.0f} %); random-subset mean {r['rand_mean']:+.4f}, SD_rand {r['sd_rand']:.4f}")
        if "meta" in r:
            extra += f"; unresolved U {r['meta']['U']['unresolved']}, V {r['meta']['V']['unresolved']}"
        if k == "E6":
            extra += f"; median A_G of star 2 U {agU[0]:.3f}, V {agU[1]:.3f}"
        P(f"  {k} {lab2[k]}: D_UV {fmt(r)} (change {r['val'] - D1:+.4f}){extra}")
    RES["Q2"] = {k: dict(val=r["val"], sig=r["sig"], ncell=r["ncell"], label=lab2[k], kept=r.get("kept"), sd_rand=r.get("sd_rand"),
                         rand_mean=r.get("rand_mean")) for k, r in Q2.items()}

    # ================= Q3
    P("\nQ3: parallax zero point (variant A: membership fixed; both samples and their mocks)")
    q1 = json.load(open(os.path.join(L.ROOT, "closure_2026_12_03/DR4PZ1_parallax_zero_point_propagation/pz1_q1.json")))
    c1_, s1_ = q1["M1"]["c1"], q1["M1"]["s1"]
    ZC = dict(Z1=dict(a=1 / s1_, b=-c1_ / s1_), Z2=dict(b=0.0286), Z3=dict(b=0.0415), Z4=dict(perstar="G"), Z5=dict(perstar="C"),
              Z6=dict(b=-0.0045), Z7=dict(b=0.0764), ZS=dict(b=0.205))
    labz = dict(Z1="DR4PZ1 S1: a = 1/s1, b = -c1/s1", Z2="uniform +0.0286", Z3="uniform +0.0415", Z4="per star by G bin",
                Z5="per star by bp_rp bin", Z6="allowed-range low -0.0045", Z7="allowed-range high +0.0764", ZS="stress +0.205 (info)")
    Q3 = {}
    for k, cfg in ZC.items():
        Q3[k] = run_cfg(cfg, k)
        P(f"  {k} {labz[k]}: D_UV {fmt(Q3[k])} (change {Q3[k]['val'] - D1:+.4f}); median d of the wide pool U "
          f"{Q3[k]['meta']['U']['med_d']:.1f}, V {Q3[k]['meta']['V']['med_d']:.1f} pc")
    GR = {}
    for b in L.GRID:
        GR[b] = run_cfg({"b": b}, f"G{b}")
    bs = np.array(L.GRID); Dg = np.array([GR[b]["val"] for b in L.GRID]); sg = np.array([GR[b]["sig"] for b in L.GRID])
    cr = crossing(bs, Dg, sg)
    P("  grid: " + "; ".join(f"{b:+.2f}: {GR[b]['val']:+.4f} +- {GR[b]['sig']:.4f}" for b in L.GRID))
    P("  zero of D_UV(b): " + (f"{cr['delta0']:+.3f} +- {cr['sigma']:.3f} mas" if cr["delta0"] is not None else "not on the grid (0 to +0.40 mas)"))
    RES["Q3"] = dict(configs={k: dict(val=r["val"], sig=r["sig"], ncell=r["ncell"], label=labz[k], meta=r["meta"]) for k, r in Q3.items()},
                     grid={str(b): dict(val=GR[b]["val"], sig=GR[b]["sig"]) for b in L.GRID}, crossing=cr)

    # ================= Q4
    P("\nQ4: matched g_N and APPARENT magnitude of the fainter star (overlap range of m)")
    a4, p4 = L.q4_pair(S, vt0["U"], VT0["U"], vt0["V"], VT0["V"], None, None, True, "Q4")
    kU, kV = int(S["keep"]["U"].sum()), int(S["keep"]["V"].sum())
    P(f"  overlap m in [{S['m_range'][0]:.3f}, {S['m_range'][1]:.3f}]: kept U {kU:,d} ({kU / wide['U'].sum() * 100:.1f} %), "
      f"V {kV:,d} ({kV / wide['V'].sum() * 100:.1f} %)")
    P(f"  D_abs,sub (matched g_N and M_abs, same kept pairs): {fmt(a4)}")
    P(f"  D_app (matched g_N and apparent m): {fmt(p4)}   fall {a4['val'] - p4['val']:+.4f}")
    P("  both magnitudes matched at once: not possible (distance moduli disjoint: U < 6.99, V >= 6.99); see Q5's slices beside 250 pc")
    P("  per cell (g bin, m bin): n_U, n_V, Delta_U, Delta_V")
    for c in range(30):
        A, B = p4["A"], p4["B"]
        P(f"    ({c // 5},{c % 5}) {A['N'][c]:5d} {B['N'][c]:5d}  {A['D'][c]:+.3f}+-{A['S'][c]:.3f}  {B['D'][c]:+.3f}+-{B['S'][c]:.3f}")
    RES["Q4"] = dict(m_range=S["m_range"], kept=dict(U=kU, V=kV), frac=dict(U=kU / wide["U"].sum(), V=kV / wide["V"].sum()),
                     Dabs=dict(val=a4["val"], sig=a4["sig"], ncell=a4["ncell"]), Dapp=dict(val=p4["val"], sig=p4["sig"], ncell=p4["ncell"]))

    # ================= Q5
    P("\nQ5: distance slices at matched g_N and M_abs (primary cells; each slice against its own sample's skies)")
    st = L.q5_stats(S, vt0, VT0, None, "slc", "Q5")
    q5 = L.q5_eval(st)
    lev = []
    for j, (a, b) in enumerate(L.SLICES):
        t, msk = S["slc"][j]
        # level of the slice: weighted mean of its cell Deltas (information; cell mixes differ)
        ok = np.isfinite(st[j]["D"]) & (st[j]["N"] >= L.MINN)
        w = 1 / st[j]["S"][ok] ** 2
        lev.append((float(np.sum(w * st[j]["D"][ok]) / w.sum()), float(1 / math.sqrt(w.sum())), int((wide[t] & msk).sum())))
        P(f"  slice {a}-{b} pc ({t}): {lev[-1][2]:,d} wide pairs; level (own cell mix, information) {lev[-1][0]:+.4f} +- {lev[-1][1]:.4f}")
    for k in ("d01", "d12", "d23", "d03"):
        v = q5[k]
        P(f"  {k}: {v[0]:+.4f} +- {v[1]:.4f} (z {v[0] / v[1]:+.2f}, {v[2]} cells)")
    P(f"  step contrast C = d12 - 0.4 (d01 + d23): {q5['C'][0]:+.4f} +- {q5['C'][1]:.4f} (z {q5['C'][0] / q5['C'][1]:+.2f})")
    q5w = q5["word"] if gates["Q5"] else f"NO WORD (twin T-Q5 failed); the rule alone gives {q5['word']}"
    P(f"  -> Q5: {q5w}")
    st9 = L.q5_stats(S, vt0, VT0, None, "slc9", "Q5n")
    P("  nine slices (information): adjacent matched differences")
    adj = []
    for j in range(len(L.SLICES9) - 1):
        r = L.combine(st9[j], st9[j + 1])
        adj.append((r["val"], r["sig"], r["ncell"]))
        P(f"    {L.SLICES9[j]} -> {L.SLICES9[j + 1]}: {r['val']:+.4f} +- {r['sig']:.4f} ({r['ncell']} cells)")
    lev9 = []
    for j, (a, b) in enumerate(L.SLICES9):
        ok = np.isfinite(st9[j]["D"]) & (st9[j]["N"] >= L.MINN)
        if ok.any():
            w = 1 / st9[j]["S"][ok] ** 2
            lev9.append((float(np.sum(w * st9[j]["D"][ok]) / w.sum()), float(1 / math.sqrt(w.sum()))))
        else:
            lev9.append((np.nan, np.nan))
        P(f"    level {a}-{b} pc (own cell mix): {lev9[-1][0]:+.4f} +- {lev9[-1][1]:.4f}")
    RES["Q5"] = dict(eval=q5, word=q5w, levels=lev, adj9=adj, levels9=lev9)

    # ================= words
    checks = {}
    for k in ("E1a", "E1b", "E5"):
        checks[k] = dict(kind="E", label=lab2[k], DX=Q2[k]["val"], sX=Q2[k]["sig"], base=D1, sd_rand=Q2[k]["sd_rand"], gate=True)
    for k in ("E2b", "E4", "E6"):
        checks[k] = dict(kind="E", label=lab2[k], DX=Q2[k]["val"], sX=Q2[k]["sig"], base=D1, gate=True)
    for k in ("Z1", "Z2", "Z3", "Z4", "Z5", "Z6", "Z7"):
        checks[k] = dict(kind="Z", label=labz[k], DX=Q3[k]["val"], sX=Q3[k]["sig"], base=D1, gate=bool(gates["PZ"]))
    checks["Q4"] = dict(kind="APP", label="matched apparent m", DX=p4["val"], sX=p4["sig"], base=a4["val"], gate=bool(gates["APP"]))
    w, reads = L.overall_word(D1, s1, checks, dict(TN=gates["TN"], TTP6=gates["TTP6"], APP=gates["APP"], PZ=gates["PZ"]))
    P("\nCheck readings:")
    for k, r in reads.items():
        P(f"  {k} ({checks[k]['label']}): D_X {checks[k]['DX']:+.4f} +- {checks[k]['sX']:.4f} against baseline {checks[k]['base']:+.4f}: "
          f"{r[0]} (fall {r[1]:+.4f}" + (f", {r[1] / checks[k]['base'] * 100:.0f} %" if np.isfinite(r[1]) else "") + ")")
    P(f"\nWORDS (the same on both footings; D_UV carries no a0):\n  Q1: {q1w}\n  overall: {w}\n  Q5: {q5w}")
    P(f"wall {time.time() - t0:.0f} s. No registered label changes. " + L.HDR)
    RES["words"] = dict(Q1=q1w, overall=w, Q5=q5w, reads={k: [r[0], r[1]] for k, r in reads.items()})
    json.dump(RES, open(os.path.join(L.HERE, "fa2_results.json"), "w"), indent=1, default=L.jdump)
    open(os.path.join(L.HERE, "fa2_results.out"), "w").write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
