"""LAW2 section 2: LCDM like for like on the measured rows (LCU1's predict / grade, 8 combinations), beside the law,
plus AGC 114905's V_c band.  Usage: python3 -B law2_rival.py [MUTATE]  -> law2_rival[_MUTATE].json.  Adopts nothing."""
import sys, json, math
import numpy as np
import law2_core as C
LC = C.LC; MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
O = C.build()
HS = {o["name"]: o["s"] for o in LC["HOBJ"]}; SS = {k: v["s"] for k, v in LC["SOBJ"].items()}
def lobj(o):
    s = HS.get(o["name"], SS.get(o["name"], 0.20))
    lMHI = math.log10(max(o["Mgas"] / 1.33, 1e3))
    return dict(name=o["name"], R=np.array([o["R_kpc"]]), gbar=np.array([o["gbar"]]), gobs=np.array([o["gobs"]]),
                lMs=math.log10(max(o["Ms"], 1e3)), lMHI=lMHI, lMb=math.log10(o["Mb"]), rh=max(o["rh"], 0.05), s=s)
GR = {g: [lobj(o) for o in O if o["group"] == g] for g in ("HUD", "FRIDA", "AGC114905", "SPARC")}
out = dict(combos={}, law={})
# K0: LCU1's own HUD table, R1 + NFW, must reproduce -0.661
k0 = LC["run_lcdm"](LC["HOBJ"], "R1", "NFW", {}, 11)[0]["median"]
out["K0_LCU1_R1_NFW_HUD"] = k0; print(f"K0 LCU1 R1+NFW HUD median {k0:+.3f} (record -0.661)")
for rel, prof in [(r, p) for r in ("R1", "R2", "R3", "R4") for p in ("NFW", "DC14")]:   # LCU1 COMBOS (line 236)
    row = {}
    for g, objs in GR.items():
        if g == "AGC114905": continue
        r, dr, ref = LC["run_lcdm"](objs, rel, prof, {}, 11, halo_off=MUT)
        row[g] = dict(median=r["median"], word=r["word"], p_low=r["p_low"], n=r["n"])
    # AGC 114905: V_c(9.9 kpc) draws
    rng = np.random.default_rng(11); o = GR["AGC114905"][0]
    lg = LC["predict"](o, rel, prof, {}, rng, halo_off=MUT)[0]
    V = np.sqrt(10 ** lg * o["R"][0] * C.KPC) / 1e3
    pc = {k: float(np.percentile(V, k)) for k in (2.5, 16, 50, 84, 97.5)}
    row["AGC114905"] = dict(Vc_pct=pc, allows_23p7=bool(pc[2.5] <= 23.7 <= pc[97.5]), allows_17p6=bool(pc[2.5] <= 17.6),
                            allows_12p4=bool(pc[2.5] <= 12.4), Vbar=float(math.sqrt(o["gbar"][0] * o["R"][0] * C.KPC) / 1e3))
    out["combos"][f"{rel}+{prof}"] = row
    print(f"{rel}+{prof}: HUD {row['HUD']['median']:+.3f} {row['HUD']['word']}; FRIDA {row['FRIDA']['median']:+.3f} {row['FRIDA']['word']}; "
          f"SPARC {row['SPARC']['median']:+.3f} {row['SPARC']['word']}; AGC 114905 V_c 2.5/50/97.5 % {pc[2.5]:.1f}/{pc[50]:.1f}/{pc[97.5]:.1f} km/s "
          f"(V_bar {row['AGC114905']['Vbar']:.1f}) allows 23.7: {row['AGC114905']['allows_23p7']}")
for foot in ("canonical", "alt"):
    out["law"][foot] = {g: float(np.median([o["D"][foot] for o in O if o["group"] == g])) for g in ("HUD", "FRIDA", "AGC114905", "SPARC")}
    print(f"law (form B) {foot}: " + ", ".join(f"{g} {v:+.3f}" for g, v in out["law"][foot].items()))
out["newton"] = {g: float(np.median([math.log10(o["gobs"] / o["gbar"]) for o in O if o["group"] == g])) for g in ("HUD", "FRIDA", "AGC114905", "SPARC")}
out["below_newton_frac"] = {g: float(np.mean([o["gobs"] < o["gbar"] for o in O if o["group"] == g])) for g in ("HUD", "FRIDA", "SPARC")}
print("Newton (baryons only):", out["newton"], "below Newton:", out["below_newton_frac"])
json.dump(out, open("law2_rival_MUTATE.json" if MUT else "law2_rival.json", "w"), indent=1, default=float)
