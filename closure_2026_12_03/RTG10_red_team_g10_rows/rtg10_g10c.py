#!/usr/bin/env python3
"""RTG10 row G10c: low-surface-brightness discs (AGC 114905, the 105 HUDs; Malin 1 stays FAILS by rule).
Criteria: FROZEN_CRITERIA.md (this folder). kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.

  OMP_NUM_THREADS=1 nice -n 17 python3 -B closure_2026_12_03/RTG10_red_team_g10_rows/rtg10_g10c.py

Decisions fixed BEFORE the first run:
- AGC 114905. Carrier: the inclination. Stated: i0 = 31 deg +- 2 deg (Mancera Pina+2024, arXiv:2404.06537), as recorded
  in rebuild_2026_10_22/UD1_agc114905_udg_rotation/AMENDMENTS.md:11. Statistics, each carried across i0 +- 1 sigma
  (29-33 deg, step 0.1): (a) UD1's own chi2 on the five rings (UD1 source executed up to its grade block; frozen
  variant: V and E x sin i0 / sin i, baryons fixed), FAIL line p < 0.01; (b) CDT1 / UDP1's outer-ring residual
  Delta = log10(g_obs / g_formB) at R 9.9 kpc, line 0 (form B equals the law there, CDT1 table). NOT DECIDED (RED TEAM)
  if either crosses its line inside 29-33 deg; FAILS otherwise.
- HUDs (105). Carrier: the inclination (statistical; no per-galaxy inclination in Leisman+2017). Stated: the record's
  per-row inclination sigma for this class, 0.27 dex in g (UDP1 FROZEN_CRITERIA.md:67 "+ 0.27 inclination for R2";
  udp1.py:34 S_INC_HUD = 0.27). Carried coherently at +-1 sigma on every HUD (g_obs only; form B's prediction does not
  use the observed speed). Statistic: CDT1's class median of form B (R0) with HIW1's central correction; line 0 with
  UDP1's S4 class rule (CLASS LOW while the 95 % bootstrap interval of the median lies below 0; 4000 draws, seed
  20261203). NOT DECIDED (RED TEAM) if the median or its 95 % interval reaches 0 inside +-1 sigma; FAILS otherwise.
- Malin 1: FAILS by the frozen rule (no mechanism in the action); not evaluated here.
- Twin: zero shift reproduces CDT1 (-0.73 / -0.65 canonical) and UD1 chi2 (843.6 / 995.8); 10x (i0 +- 20 deg;
  HUD +-2.7 dex) must cross for any row within 10 sigma.
- SI check: AGC 114905 outer-ring Delta by hand in SI; HUD UDP1-chain median (i 60, point mass at 3 r_h) from
  Leisman+2017's table with an own parser, compared with HIW1 KB1's -0.6982.
"""
import os, sys, json, math, io, contextlib
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE))
sys.dont_write_bytecode = True
OUT = []
def P(s=""):
    print(s, flush=True); OUT.append(str(s))
FOOTS = dict(canonical=9.3603e-11, alt=1.1312e-10)
RES = dict(lane="RTG10", row="G10c", rows={})

# ---------------------------------------------------------------- AGC 114905 via UD1's own code
UD1 = os.path.join(REPO, "rebuild_2026_10_22", "UD1_agc114905_udg_rotation", "ud1.py")
src = open(UD1).read(); cut = src.index("# ---- grade, per footing")
NS = {"__file__": UD1, "__name__": "ud1_exec"}
sys.argv = [UD1, "law"]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], UD1, "exec"), NS)
V, E, vb2, Rk, I0, SIG_I = NS["V"], NS["E"], NS["vb2"], NS["Rk"], NS["I0"], NS["SIG_I"]
law_v, chi2p, nu = NS["law_v"], NS["chi2p"], NS["nu"]
UDJ = json.load(open(os.path.join(REPO, "rebuild_2026_10_22", "UD1_agc114905_udg_rotation", "ud1.json")))
KPC = 3.0857e19


def ud1_chi2(a0, i):
    s = math.sin(math.radians(I0)) / math.sin(math.radians(i))
    return chi2p(V * s, E * s, law_v(vb2, Rk, a0))


def outer_delta(a0, i):
    """UDP1 / CDT1 row: Vobs 26.9 km/s, V_bar 21.4 km/s at R 9.9 kpc; form B = law there (CDT1 R0 = LAW)."""
    s = math.sin(math.radians(I0)) / math.sin(math.radians(i))
    R = 9.9 * KPC; go = (26.9e3 * s) ** 2 / R; gN = 21.4e3 ** 2 / R
    gB = gN * (0.5 + math.sqrt(0.25 + a0 / gN))
    return math.log10(go / gB)


P("RTG10 G10c. kappa = 1/2 and 5.41 FITTED; footings never pooled.")
P("\n== AGC 114905: inclination i0 = 31 +- 2 deg (Mancera Pina+2024; UD1 AMENDMENTS.md:11)")
for f, a0 in FOOTS.items():
    rng = np.round(np.arange(I0 - SIG_I, I0 + SIG_I + 1e-9, 0.1), 1)
    ch = [(i,) + ud1_chi2(a0, i) for i in rng]
    de = [(i, outer_delta(a0, i)) for i in rng]
    c0, p0 = ud1_chi2(a0, I0)
    cross_chi = any(p >= 0.01 for _, _, p in ch); cross_d = any(d >= 0 for _, d in de)
    tw10 = np.round(np.arange(I0 - 10 * SIG_I, I0 + 10 * SIG_I + 1e-9, 0.1), 1)
    tw_chi = any(ud1_chi2(a0, i)[1] >= 0.01 for i in tw10); tw_d = any(outer_delta(a0, i) >= 0 for i in tw10)
    # how many sigma_i to reach each line (reported)
    need_chi = next((round((I0 - i) / SIG_I, 2) for i in np.arange(I0, 4.9, -0.1) if ud1_chi2(a0, i)[1] >= 0.01), None)
    need_d = next((round((I0 - i) / SIG_I, 2) for i in np.arange(I0, 4.9, -0.1) if outer_delta(a0, i) >= 0), None)
    si = math.log10(((26.9e3) ** 2 / (9.9 * 3.0857e19)) / ((21.4e3) ** 2 / (9.9 * 3.0857e19) * (0.5 + math.sqrt(0.25 + a0 * 9.9 * 3.0857e19 / 21.4e3 ** 2))))
    word = "NOT DECIDED (RED TEAM)" if (cross_chi or cross_d) else "FAILS"
    o = dict(chi2_i0=c0, p_i0=p0, ud1_json_chi2=UDJ[f]["chi2"], twin_zero_ok=abs(c0 - UDJ[f]["chi2"]) <= 1e-9,
             chi2_minus1=ch[0][1], chi2_plus1=ch[-1][1], delta_minus1=de[0][1], delta_0=outer_delta(a0, I0), delta_plus1=de[-1][1],
             crosses_chi2=cross_chi, crosses_delta=cross_d, sigma_needed_chi2=need_chi, sigma_needed_delta=need_d,
             twin10=dict(crosses_chi2=tw_chi, crosses_delta=tw_d, within_10=(need_chi is not None and need_chi <= 10),
                         ok=(tw_chi and tw_d) if (need_chi is not None and need_chi <= 10) else True),
             si_delta=si, si_agrees=abs(si - outer_delta(a0, I0)) <= 1e-9, word=word)
    RES["rows"][f"AGC 114905 [{f}]"] = o
    P(f"[{f}] UD1 chi2/5 at i = 29 / 31 / 33: {ch[0][1]:.1f} / {c0:.1f} / {ch[-1][1]:.1f} (p at 33: {ch[-1][2]:.1e}); "
      f"ud1.json {UDJ[f]['chi2']:.1f} -> twin zero {'REPRODUCED' if o['twin_zero_ok'] else 'NOT REPRODUCED'}")
    P(f"[{f}] outer Delta (dex in g) at 29 / 31 / 33: {de[0][1]:+.3f} / {o['delta_0']:+.3f} / {de[-1][1]:+.3f}; line 0")
    P(f"[{f}] crosses inside +-1 sigma_i: chi2 {cross_chi}, Delta {cross_d}; sigma_i needed: chi2 p>=0.01 at {need_chi}, Delta 0 at {need_d}")
    P(f"[{f}] twin 10x (11-51 deg): chi2 crosses {tw_chi}, Delta crosses {tw_d} -> {'OK' if o['twin10']['ok'] else 'TWIN FAILS'}")
    P(f"[{f}] SI by hand: Delta {si:+.4f} -> {'AGREES' if o['si_agrees'] else 'DIFFERS'}; WORD: {word}")

# ---------------------------------------------------------------- HUDs via CDT1's own code (executed up to U320; nothing written)
CDT = os.path.join(REPO, "closure_2026_11_19", "CDT1_charge_delivery_diffuse_systems", "cdt1.py")
src = open(CDT).read(); cut = src.index("# ---------------------------------------------------------------- U320")
NS2 = {"__file__": CDT, "__name__": "cdt1_exec"}
sys.argv = [CDT]
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(src[:cut], CDT, "exec"), NS2)
CR = NS2["RES"]; S_INC = 0.27
assert abs(NS2["NS"]["S_INC_HUD"] - S_INC) < 1e-12
rng = np.random.default_rng(20261203)
P("\n== HUDs (105): statistical inclination, stated per-row sigma 0.27 dex in g (UDP1 FROZEN_CRITERIA.md:67; udp1.py:34)")
for f in FOOTS:
    vals = np.array([v["R0"] for v in CR[f].values() if v["kind"] == "hud"])
    n = len(vals)
    idx = rng.integers(0, n, (4000, n))
    def stat(sh):
        x = vals + sh; bm = np.median(x[idx], axis=1)
        return float(np.median(x)), float(np.percentile(bm, 2.5)), float(np.percentile(bm, 97.5))
    rows = {k: stat(k * S_INC) for k in (-1.0, 0.0, 1.0)}
    scan = {round(k, 2): stat(k * S_INC) for k in np.arange(-1, 1.0001, 0.25)}
    cross = any(hi >= 0 for (_, _, hi) in scan.values())
    tw = {k: stat(k * S_INC) for k in (-10.0, 10.0)}
    need = -rows[0.0][0] / S_INC
    tw_ok = (tw[10.0][0] >= 0) if need <= 10 else True
    ref = {"canonical": -0.647, "alt": -0.686}[f]
    i_plus = math.degrees(math.asin(0.866 / 10 ** (S_INC / 2)))
    word = "NOT DECIDED (RED TEAM)" if cross else "FAILS"
    o = dict(n=n, median_minus1=rows[-1.0], median_0=rows[0.0], median_plus1=rows[1.0], crosses=cross, sigma_needed_median=need,
             twin_zero_ok=abs(rows[0.0][0] - ref) <= 5e-4, twin10=dict(plus10=tw[10.0], ok=tw_ok), i_equiv_plus1_from60=i_plus, word=word)
    RES["rows"][f"HUD105 [{f}]"] = o
    P(f"[{f}] n {n}; class median [95 %] at -1 / 0 / +1 sigma: " + " / ".join(f"{m:+.3f} [{a:+.3f}, {b:+.3f}]" for m, a, b in (rows[-1.0], rows[0.0], rows[1.0])))
    P(f"[{f}] CDT1 printed {ref:+.3f} -> twin zero {'REPRODUCED' if o['twin_zero_ok'] else 'NOT REPRODUCED'}; +1 sigma = sin i x {10**(-S_INC/2):.3f} "
      f"(i 60 -> {i_plus:.1f} deg; -1 sigma needs sin i > 1 from 60 deg, unphysical, carried formally)")
    P(f"[{f}] crosses 0 (median or interval) inside +-1 sigma: {cross}; sigma needed for the median: {need:.2f}")
    P(f"[{f}] twin 10x: median {tw[10.0][0]:+.3f} -> {'OK' if tw_ok else 'TWIN FAILS'}; WORD: {word}")

# SI second route for the HUD chain: UDP1's i 60, V = W50 / (2 sin 60), point mass at 3 r_h, plain law, own parser
Gsi, Msun, kpc = 6.674e-11, 1.989e30, 3.0857e19
skip = set(NS2["NS"]["I_FR"].keys()); hdr = None; ds = {f: [] for f in FOOTS}
for l in open(os.path.join(REPO, "real_research", "data", "alfalfa_huds_leisman2017.tsv")):
    if l.startswith("#") or not l.strip(): continue
    p = [x.strip() for x in l.rstrip("\n").split("\t")]
    if hdr is None: hdr = {h: i for i, h in enumerate(p)}; continue
    if not p[0].isdigit() or ("AGC " + p[hdr["AGC"]]) in skip: continue
    W, lhi, rh, Mg, Ag = (float(p[hdr[k]]) for k in ("W50", "logMHI", "rh", "gMAG", "Ag"))
    Ms = 0.77 * 10 ** (-0.4 * (Mg - Ag - 0.35 - 4.65)); Mb = (Ms + 1.33 * 10 ** lhi) * Msun
    R = 3 * rh * kpc; v = W / (2 * math.sin(math.radians(60))) * 1e3
    go = v * v / R; gN = Gsi * Mb / R ** 2
    for f, a0 in FOOTS.items():
        ds[f].append(math.log10(go / (gN * (0.5 + math.sqrt(0.25 + a0 / gN)))))
si = {f: float(np.median(ds[f])) for f in FOOTS}
RES["hud_si_udp1_chain"] = dict(n=len(ds["canonical"]), canonical=si["canonical"], alt=si["alt"], hiw1_KB1_canonical=-0.6982,
                                agrees=abs(si["canonical"] + 0.6982) <= 0.005)
P(f"\nSI second route (HUD UDP1 chain, own parser, n {len(ds['canonical'])}): median {si['canonical']:+.4f} canonical / {si['alt']:+.4f} alt "
  f"vs HIW1 KB1 -0.6982 / UDP1 alt -0.735 -> {'AGREES' if RES['hud_si_udp1_chain']['agrees'] else 'DIFFERS'}")
P("Malin 1: FAILS by the frozen rule (no mechanism in the action); not evaluated.")
P("\nkappa = 1/2 and 5.41 FITTED. Adopts nothing.")
json.dump(RES, open(os.path.join(HERE, "rtg10_g10c.json"), "w"), indent=1, default=float)
open(os.path.join(HERE, "rtg10_g10c.out"), "w").write("\n".join(OUT) + "\n")
