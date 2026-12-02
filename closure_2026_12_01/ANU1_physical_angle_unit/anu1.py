"""ANU1: is the unit of solid angle physical? (criteria CRITERIA.md, frozen ff2adaa165)

Each law has coefficient c(u) = c0 u^p in angle unit u (radians per unit); it selects u* = c0^(-1/p).
MUTATE=1 runs twins TW1-TW3 and exits 1 when all bite (chain6 convention).
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import json, math, os, sys
import numpy as np
from scipy import integrate

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get("MUTATE") == "1"
PI = math.pi
MEAS = {"canonical": (0.417, 0.095), "alt": (0.345, 0.078)}   # CFG493
F = {"1/2": 0.5, "1": 1.0, "2 pi": 2 * PI, "1/(2 pi)": 1 / (2 * PI)}


def laws(sky=4 * PI, spin=None, local=True):
    """id -> dict(label, c0, p, tag, free_label, source, lam_sr). spin None = free label."""
    s = 1.0 if spin is None else spin
    L = {}
    if local:
        L["L1"] = dict(lab="arc length s = r theta", c0=1.0, p=1, tag="LOCAL", free=False, src=False, lam=None)
        L["L2"] = dict(lab="analyticity sin x ~ x, e^{i x}", c0=1.0, p=1, tag="LOCAL", free=False, src=False, lam=None)
        L["L3"] = dict(lab="cap area dA = r^2 dOmega", c0=1.0, p=2, tag="LOCAL", free=False, src=False, lam=None)
        L["L4"] = dict(lab="rotation generators exp(-i theta J/hbar)", c0=1.0, p=1, tag="LOCAL", free=False,
                       src=False, lam=None)
        L["L5"] = dict(lab=f"Berry phase gamma = s Omega (s {'free' if spin is None else spin})", c0=s, p=1,
                       tag="LOCAL", free=spin is None, src=False, lam=None)
    L["L6"] = dict(lab="periodicity: one full turn", c0=2 * PI, p=-1, tag="GLOBAL", free=False, src=False, lam=None)
    L["L7"] = dict(lab="Gauss-Bonnet: int K dA = 2 pi chi", c0=2 * PI, p=-1, tag="GLOBAL", free=False, src=False,
                   lam=None)
    L["L8"] = dict(lab="Chern / monopole count over the sphere", c0=sky, p=-2, tag="GLOBAL", free=False, src=False,
                   lam=None)
    L["L9"] = dict(lab="Gauss flux Phi = Omega_sky G M", c0=sky, p=-2, tag="GLOBAL", free=False, src=True, lam=sky)
    L["L10"] = dict(lab="Poisson trace div g = -Omega_sky G rho", c0=sky, p=-2, tag="GLOBAL", free=False, src=True,
                    lam=sky)
    L["L11"] = dict(lab="Newton two-body F = G M m / r^2", c0=1.0, p=0, tag="none", free=False, src=True, lam=1.0)
    L["L12"] = dict(lab="per-direction tidal (Omega_sky/3) G rho", c0=sky / 3, p=-2, tag="GLOBAL", free=False,
                    src=True, lam=sky / 3)
    for r in L.values():
        r["S1"] = r["p"] != 0 and not r["free"]
        r["ustar"] = r["c0"] ** (-1.0 / r["p"]) if r["p"] != 0 else None
        r["rad"] = r["S1"] and abs(r["ustar"] - 1) < 1e-12
        r["S2"] = r["src"] and r["lam"] is not None and abs(r["lam"] - 1) < 1e-12
    return L


def word(L):
    if any(r["rad"] and r["S2"] for r in L.values()):
        return "PHYSICAL STERADIAN FOUND"
    if any(r["rad"] for r in L.values()):
        return "RADIAN LOCAL, SOURCE GLOBAL"
    if not any(r["S1"] for r in L.values()):
        return "NO PRIVILEGED UNIT"
    return "(no frozen word applies)"


def inwin(x, foot):
    mu, s = MEAS[foot]
    return mu - 2 * s <= x <= mu + 2 * s


def main():
    out = []
    P = out.append
    L = laws()
    w = word(L)
    P("ANU1 laws: coefficient c0 u^p in angle unit u (rad per unit); selected unit u* = c0^(-1/p)")
    for k, r in L.items():
        us = "none (p = 0)" if r["ustar"] is None else ("free label" if r["free"] else f"{r['ustar']:.6f} rad")
        lam = "" if r["lam"] is None else f"  lambda_sr = {r['lam']:.6f}"
        P(f"  {k:4} {r['lab']:44} {r['tag']:6} p = {r['p']:2d}  u* = {us:16}  S1 {'pass' if r['S1'] else 'fail'}"
          f"{lam}  S2 {'pass' if r['S2'] else ('fail' if r['src'] else '-')}")
    P("\nRadian-selecting rows (S1, u* = 1): " + ", ".join(k for k, r in L.items() if r["rad"]))
    P("Source rows that pass S1 and their unit: " + "; ".join(f"{k} u* = {r['ustar']:.4f} rad, lambda_sr = "
                                                            f"{r['lam']:.4f}" for k, r in L.items() if r["src"] and r["S1"]))
    P("lambda = 1 rows: " + ", ".join(f"{k} (S1 {'pass' if r['S1'] else 'fail'})" for k, r in L.items() if r["S2"]))
    kap = []
    P("\nkappa = f sqrt(lambda_sr) for the source rows:")
    for k in ("L9", "L12", "L11"):
        for fl, f in F.items():
            x = f * math.sqrt(L[k]["lam"])
            kap.append([k, fl, x, inwin(x, "canonical"), inwin(x, "alt")])
            P(f"  {k:4} f = {fl:9} kappa = {x:8.4f}  can2s {'in' if kap[-1][3] else '-'}  alt2s "
              f"{'in' if kap[-1][4] else '-'}")
    q2 = dict(kappa_half_rad_deg=0.5 * 180 / PI, kappa_half_rad_turns=0.5 / (2 * PI))
    P(f"\nQ2 (angle as base dimension, G read per sr): kappa would carry an angle; 1/2 rad = {q2['kappa_half_rad_deg']:.3f}"
      f" deg = {q2['kappa_half_rad_turns']:.5f} turn (= 1/(4 pi)). G read angle-free: kappa a pure number.")
    P(f"\nWORD: {w}")

    ka = {}
    ka["KA1"] = abs(integrate.quad(lambda t: 1.0, 0, 1)[0] - 1) < 1e-12 and L["L1"]["rad"]
    gb = integrate.dblquad(lambda th, ph: 1.0 * math.sin(th), 0, 2 * PI, 0, PI)[0]   # K = 1, dA = sin th
    ka["KA2"] = abs(gb - 4 * PI) < 1e-8 and abs(gb / (2 * PI) - 2) < 1e-9
    ka["KA3"] = abs(0.5 * (2 * PI) - PI) < 1e-15
    flux = integrate.dblquad(lambda th, ph: (1 / 2.0 ** 2) * 2.0 ** 2 * math.sin(th), 0, 2 * PI, 0, PI)[0]
    ka["KA4"] = abs(flux - 4 * PI) < 1e-8
    ka["KA5"] = abs(L["L8"]["ustar"] - 2 * math.sqrt(PI)) < 1e-12 and abs(L["L8"]["ustar"] - 3.545) < 1e-3
    P("\nKnown answers: " + ", ".join(f"{k} {'PASS' if v else 'FAIL'}" for k, v in ka.items()))
    res = dict(word=w, known_answers=ka, q2=q2, kappa=kap,
               laws={k: {kk: vv for kk, vv in r.items()} for k, r in L.items()})
    if not all(ka.values()):
        res["word"] = "NOT EVALUABLE"
        P("NOT EVALUABLE")

    code = 0
    if MUT:
        P("\n=== MUTATE twins ===")
        w1 = word(laws(sky=1.0))
        tw1 = w1 == "PHYSICAL STERADIAN FOUND"
        P(f"TW1 (sky of 1 sr): {w1} -> {'BITES' if tw1 else 'NO BITE'}")
        w2 = word(laws(local=False))
        tw2 = w2 != w
        P(f"TW2 (drop LOCAL rows L1-L5): {w2} -> {'BITES' if tw2 else 'NO BITE'}")
        r5 = laws(spin=1.0)["L5"]
        tw3 = r5["rad"]
        P(f"TW3 (spin fixed s = 1): L5 u* = {r5['ustar']}, radian {'selected' if tw3 else 'not selected'} -> "
          f"{'BITES' if tw3 else 'NO BITE'}")
        res.update(TW1=tw1, TW2=tw2, TW3=tw3)
        if tw1 and tw2 and tw3:
            code = 1
            P("All twins bite: exit 1 (chain6 convention).")
        else:
            P("A twin did not bite: lane VOID.")
    txt = "\n".join(out)
    print(txt)
    sfx = "_MUTATE" if MUT else ""
    open(os.path.join(HERE, f"anu1{sfx}.out"), "w").write(txt + "\n")
    json.dump(res, open(os.path.join(HERE, f"anu1{sfx}.json"), "w"), indent=1, default=str)
    sys.exit(code)


if __name__ == "__main__":
    main()
