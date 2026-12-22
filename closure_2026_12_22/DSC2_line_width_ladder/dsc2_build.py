#!/usr/bin/env python3
"""DSC2 table: discs of ALFALFA (Haynes et al. 2018, Durbala et al. 2020) with hydrogen line widths, star masses, tilts from starlight (two of them), and the two calibrations: width to speed, star mass to SPARC's scale.
python3 -B dsc2_build.py   No forecast of any model is computed here. Information only. Adopts nothing; no gate word moves. kappa = 1/2 FITTED; not theory closed."""
import sys, os, csv, json, math; sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(HERE)); sys.path.insert(0, os.path.join(HERE, "..", "APF1_apertif_fresh_outer_speeds"))
import apf1 as P, apf1_light as LI, numpy as np
OUT = os.path.join(REPO, "_external_data", "dsc2", "discs.json"); D = P.DATA; f = P.num; S = P.Out()
tilt = lambda ba, q0=0.2: np.degrees(np.arccos(np.sqrt(np.clip((np.asarray(ba) ** 2 - q0 ** 2) / (1 - q0 ** 2), 0, 1))))
def main():
    t1 = {q["AGC"]: q for q in P.tsv(os.path.join(D, "alfalfa_sdss_durbala2020_t1.tsv"))}; t2 = {q["AGC"]: q for q in P.tsv(os.path.join(D, "alfalfa_sdss_durbala2020_t2.tsv"))}; a = {q["AGC"].lstrip("0"): q for q in P.tsv(os.path.join(D, "alfalfa_a100_haynes2018.tsv"))}; S(f"rows: {len(t1)} / {len(t2)} / {len(a)}")
    G = [LI.light(x) for x in csv.DictReader(open(LI.SGA)) if -2 < LI.f(x["dec"]) < 50]; ra, de, d26, z = (np.array([g[k] for g in G]) for k in ("ra", "dec", "d26", "z")); cell = {}
    for i, (r, d) in enumerate(zip(ra, de)): cell.setdefault((int(r * 4), int(d * 4)), []).append(i)
    J = json.load(open(os.path.join(HERE, "..", "APF1_apertif_fresh_outer_speeds", "apf1_light.json")))
    def find(r, d, cz):
        c = [i for x in (-1, 0, 1) for y in (-1, 0, 1) for i in cell.get((int(r * 4) + x, int(d * 4) + y), [])]; b = [(math.hypot((ra[i] - r) * math.cos(math.radians(d)), de[i] - d) * 3600, i) for i in c]; b = [(s, i) for s, i in b if s < max(10, 0.15 * d26[i] * 60) and not (z[i] > 0 and abs(z[i] * 299792.458 - cz) > 500)]; return min(b)[1] if b else None
    T = []
    for k, q in t1.items():
        h, m = a.get(k), t2.get(k)
        if h is None or m is None: continue
        v = dict(n=k, ra=f(q["RAJ2000"]), dec=f(q["DEJ2000"]), cz=f(h["Vhel"]), D=f(h["Dist"]), eD=f(h["e_Dist"]), W=f(h["W50"]), eW=f(h["e_W50"]), W20=f(h["W20"]), snr=f(h["SNR"]), flux=f(h["HIflux"]), rms=f(h["rms"]), code=f(h["HI"]), mhi=f(h["logMHI"]), ba=f(q["b/a"]), eba=f(q["e_b/a"]), msM=f(m["logMsM"]), msT=f(m["logMsT"]), ems=f(m["e_logMsM"]), gi=f(m["g-i"]), flag=f(q["Flag"]))
        i = find(v["ra"], v["dec"], v["cz"]); v.update(sba=G[i]["ba"], a50=G[i]["a50"], msS=(math.log10(0.5 * G[i]["fr"] * v["D"] ** 2) + J["fr"]["c0"] + J["fr"]["c1"] * (G[i]["gr"] - 0.6)) if G[i]["fr"] > 0 and -0.3 < G[i]["gr"] < 1.6 else float("nan")) if i is not None else v.update(sba=float("nan"), a50=float("nan"), msS=float("nan")); T.append(v)
    T = {k: np.array([t[k] for t in T]) for k in T[0]}; S(f"joined {len(T['n'])}; with the atlas {int(np.isfinite(T['sba']).sum())}, with its star mass {int(np.isfinite(T['msS']).sum())}"); json.dump({k: v.tolist() for k, v in T.items()}, open(OUT, "w")); return T
if __name__ == "__main__":
    T = main(); i1, i2 = tilt(T["ba"]), tilt(T["sba"]); q = T["snr"] * np.sqrt(T["W"] / 200); ok = (T["code"] == 1) & (q >= 12) & (T["D"] > 15) & np.isfinite(T["msM"]) & (T["mhi"] > 7); S(f"good line, distance beyond 15 Mpc, star mass: {int(ok.sum())}")
    for lo, hi in ((45, 80), (50, 80)): k = ok & (i1 >= lo) & (i1 <= hi); k2 = k & (abs(i1 - i2) < 8) & np.isfinite(T["msS"]); S(f"  tilt {lo} to {hi}: {int(k.sum())}; both tilts within 8 deg and atlas star mass: {int(k2.sum())}; by star mass (SDSS, McGaugh) " + ", ".join(f"{a}-{a + 0.5} {int((k2 & (T['msM'] >= a) & (T['msM'] < a + 0.5)).sum())}" for a in np.arange(7, 12, 0.5)))
    k = ok & np.isfinite(T["msS"]) & (i1 > 45); d = (T["msS"] - T["msM"])[k]; x = T["msM"][k]; S("atlas star mass (SPARC's scale) minus SDSS mass (McGaugh): " + ", ".join(f"{a}: {np.median(d[(x >= a) & (x < a + 0.5)]):+.3f} (spread {1.4826 * np.median(abs(d[(x >= a) & (x < a + 0.5)] - np.median(d[(x >= a) & (x < a + 0.5)]))):.3f})" for a in np.arange(7.5, 11.5, 0.5))); open(os.path.join(HERE, "dsc2_build.out"), "w").write("\n".join(S.L) + "\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.\n")
