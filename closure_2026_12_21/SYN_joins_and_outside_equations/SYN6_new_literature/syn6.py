#!/usr/bin/env python3
"""SYN6: short checks on papers read (all paper values PROVISIONAL).  python3 -B syn6.py ; SYN6_MUTATE=1 must exit 1 and writes its own file.
Reads FLP1's loader (SPARC, X-COP) and the Lovisari table, read only. Adopts nothing; kappa = 1/2, 5.41, L* FITTED; footings never pooled."""
import os, sys, io, math, contextlib
sys.dont_write_bytecode = True
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", "..", "..")); FL = os.path.join(REPO, "closure_2026_12_21", "FLP1_flip_shape_galaxies_clusters")
MUT = os.environ.get("SYN6_MUTATE") == "1"; LOG = []; BAD = []
def P(s=""): print(s, flush=True); LOG.append(s)
def check(n, ok): P(f"  check {n}: {'PASS' if ok else 'FAIL'}"); BAD.extend([] if ok else [n])
F = {"__file__": os.path.join(FL, "flp1.py"), "__name__": "flp1_lib"}; src = open(F["__file__"]).read()
with contextlib.redirect_stdout(io.StringIO()): exec(compile(src[:src.index('RES = dict(lane="FLP1"')], "flp1.py", "exec"), F)
G, MS, KPC = F["G"], F["MS"], F["KPC"]; A0 = F["A0"]; GYR = 3.15576e16; T0 = 13.8 * GYR
law = lambda gN, a0: gN if MUT else 0.5 * (gN + np.sqrt(gN * gN + 4 * a0 * gN))     # MUTATE: Newton
q = lambda x: "%.2f [%.2f, %.2f]" % tuple(np.percentile(x, [50, 16, 84]))
L = [l.rstrip("\n").split("\t") for l in open(os.path.join(REPO, "real_research", "data", "lovisari2015_groups.tsv")) if not l.startswith("#")]
LOV = [dict(zip(L[0], r)) for r in L[1:]]; kvm = lambda M: 1.7e12 * (M / 1e14) ** .6
SP, XC = F["sparc"](), F["xcop"](); R500 = {n: F["S"]["PROF"][n]["R500"] for n in XC}
P(f"SYN6. SPARC {len(SP)}, groups {len(LOV)}, X-COP {len(XC)}. Information; kappa = 1/2, 5.41, L* FITTED; footings never pooled." + (" MUTATE" if MUT else ""))

P("\n== 1. Cold heated or cooled by baryons (1712.01316, 1912.07626) ==")
g = np.geomspace(1e-14, 1e-7, 50)
for a0 in A0.values(): check(f"the paper's eq. 2.8 is the record's law, a0 {a0:.4e}", bool(np.allclose(law(g, a0) ** 2, g * (a0 + law(g, a0)), rtol=1e-10)))
def sysrows():
    o = {"SPARC, last point": [], "SPARC, V 200 or more": [], "groups R2500": [], "groups R500": [], "X-COP 0.45 R500": [], "X-COP R500": []}
    for d in SP.values():
        X, V = d["D"][-1] - 1, math.sqrt(d["D"][-1] * d["gb"][-1] * d["r"][-1] * KPC)
        if X > 0: o["SPARC, last point"].append((X, V)); (o["SPARC, V 200 or more"].append((X, V)) if V >= 2e5 else None)
    for t in LOV:
        M5 = float(t["M500_1e13"]) * 1e13
        for k, M, R, b in (("groups R2500", float(t["M2500_1e13"]) * 1e13, float(t["R2500_kpc"]), float(t["Mgas2500_1e12"]) * 1e12 + .75 * kvm(M5)), ("groups R500", M5, float(t["R500_kpc"]), float(t["Mgas500_1e12"]) * 1e12 + kvm(M5))): o[k].append((M / b - 1, math.sqrt(G * M * MS / (R * KPC))))
    for n, d in XC.items():
        for k, f in (("X-COP 0.45 R500", .45), ("X-COP R500", 1.)):
            r = min(f * R500[n], d["r"][-1]); D = np.interp(r, d["r"], d["D"]); o[k].append((D - 1, math.sqrt(D * np.interp(r, d["r"], d["gb"]) * r * KPC)))
    return {k: np.array(v) for k, v in o.items()}
SY = sysrows()
P("  settling time tau = (3/2C) (cold/baryons) s/a0 (paper eq. 4.4), s = V/sqrt 2, enclosed cold/baryons; in units of 13.8 Gyr. Settled, on the law: below 1.")
for f, a0 in A0.items():
    for C in (1 / 16, 1 / 10, 1 / 4):
        T = {k: 1.5 / C * v[:, 0] * v[:, 1] / math.sqrt(2) / a0 / T0 for k, v in SY.items()}
        P(f"  [{f}] C {C:.4f}: " + "; ".join(f"{k} {q(t)}, settled {int((t < 1).sum())}/{len(t)}" for k, t in T.items()))
        vc = (2 * C / 3) * a0 * T0 / 5.41 * math.sqrt(2) / 1e3; P(f"      circular speed where tau = 13.8 Gyr at cold/baryons 5.41: {vc:.0f} km/s")
    T1 = {k: 1.5 * v[:, 0] * v[:, 1] / math.sqrt(2) / a0 / T0 for k, v in SY.items()}; lo, hi = np.percentile(T1["SPARC, last point"], 90), np.percentile(T1["groups R2500"], 10)
    P(f"  [{f}] C that settles 90 % of SPARC and leaves 90 % of groups at R2500 unsettled: {lo:.3f} to {hi:.3f}" + (" (EMPTY)" if lo > hi else ""))
    for C in (1 / 16, 1 / 10):
        V, s = 2e5, 2e5 / math.sqrt(2); P(f"  [{f}] price, C {C:.4f}: energy C a0 s per kg of baryons; a 200 km/s disc has its orbital energy matched in {V * V / 2 / (C * a0 * s) / GYR:.2f} Gyr; the same as a drag, V/(C a0 V/s) = {s / (C * a0) / GYR:.2f} Gyr; as a share of the Sun's light per kg {C * a0 * s / 1.93e-4:.3f}")

    for C in (1 / 16, 1 / 10):
        s = 220e3 / math.sqrt(2); rho = 5.35e-22; sm = C * a0 / (s * s * rho); P(f"  [{f}] contact version, C {C:.4f}, near the Sun (0.3 GeV/cm3): cross-section per cold mass {sm * 10:.1f} cm2/g (paper: about 5); cold energy lost in one crossing over its own energy, 2 (sigma/m) column: Sun {2 * sm * 1410 * 1.39e9:.0e}, Earth {2 * sm * 5510 * 1.27e7:.0e}: far above 1, so stars are opaque and only their surface counts, not their mass. If they were transparent, drag shrinks the Earth's orbit by {2 * C * a0 / s * 3.156e7:.0e} of its size per year")
P("\n== 2. Baryons fall differently from the cold part (warps 2610.24618; Fornax 2509.01713), on a law that reads baryons only with ordinary cold ==")
for f, a0 in A0.items():
    r = 147 * KPC; o = []
    for Mb in (6e10, 9e10):
        for Mc in (5e11, 1.2e12): gb = G * Mb * MS / r ** 2; o.append((law(gb, a0) - gb) / (gb * (1 + Mc / Mb)))
    P(f"  [{f}] Fornax, 147 kpc: extra pull on stars over ordinary pull {min(o):.2f} to {max(o):.2f} (paper: 0.2 mild, 0.6 strips the stars; force on the cold, not on stars)")
    for gNb in (1e-14, 1e-13):
        e = (law(gNb, a0) - gNb) / (6.41 * gNb); P(f"  [{f}] field galaxy, neighbours' baryonic pull {gNb:.0e}: unequal part over ordinary pull {e:.1f}; warp line 1.3e-2 (0.4 Mpc), 3.8e-3 (2 Mpc): over by {e / 1.3e-2:.0f} and {e / 3.8e-3:.0f} if the law reaches that far")

P("\n== 3. a0 raised by the baryons outside (2608.04894 eq. 4, 5) ==")
def shell(r, R, dM): k = R > r * 1.0001; return float(np.sum(G * dM[k] * MS / (2 * r * R[k] * KPC ** 2) * np.log((R[k] + r) / (R[k] - r))))
def mach(gN, a_s, a0): return gN if MUT else math.sqrt((a0 + gN) * (a_s + gN))
R_ = np.array([100., 100.02]); check("thin far shell gives G M / R^2", abs(shell(1.0, np.array([100.]), np.array([1e10])) / (G * 1e10 * MS / (100 * KPC) ** 2) - 1) < 1e-3)
for f, a0 in A0.items():
    D = {"X-COP 0.45 R500": [], "X-COP R500": [], "groups R2500": []}; B = {k: [] for k in D}
    for n, d in XC.items():
        rr = np.geomspace(d["r"][0], 2 * R500[n], 4000); Mb = d["gb"] * (d["r"] * KPC) ** 2 / G / MS; sl = math.log(Mb[-1] / np.interp(.6 * d["r"][-1], d["r"], Mb)) / math.log(1 / .6)
        m = np.where(rr <= d["r"][-1], np.exp(np.interp(np.log(rr), np.log(d["r"]), np.log(Mb))), Mb[-1] * (rr / d["r"][-1]) ** sl); mid, dM = np.sqrt(rr[1:] * rr[:-1]), np.diff(m)
        for k, x in (("X-COP 0.45 R500", .45), ("X-COP R500", 1.)):
            r = min(x * R500[n], d["r"][-1]); gN = np.interp(r, d["r"], d["gb"]); go = gN * np.interp(r, d["r"], d["D"]); D[k].append(math.log10(go / mach(gN, shell(r, mid, dM), a0))); B[k].append(math.log10(go / law(gN, a0)))
    for t in LOV:
        M5 = float(t["M500_1e13"]) * 1e13; b2, b5 = float(t["Mgas2500_1e12"]) * 1e12 + .75 * kvm(M5), float(t["Mgas500_1e12"]) * 1e12 + kvm(M5); r2, r5 = float(t["R2500_kpc"]), float(t["R500_kpc"]); rr = np.geomspace(r2, 2 * r5, 3000); m = b2 * (rr / r2) ** (math.log(b5 / b2) / math.log(r5 / r2))
        gN = G * b2 * MS / (r2 * KPC) ** 2; go = G * float(t["M2500_1e13"]) * 1e13 * MS / (r2 * KPC) ** 2; D["groups R2500"].append(math.log10(go / mach(gN, shell(r2, np.sqrt(rr[1:] * rr[:-1]), np.diff(m)), a0))); B["groups R2500"].append(math.log10(go / law(gN, a0)))
    P(f"  [{f}] shortfall, dex, median, law alone -> with the outer baryons: " + "; ".join(f"{k} {np.median(B[k]):+.2f} -> {np.median(D[k]):+.2f}" for k in D))
    if f == "canonical": check("FLP1's group shortfall +0.322 returned", abs(np.median(B["groups R2500"]) - .322) < .01)
    gs = G * 1.327e20 / G / (9.58 * 1.496e11) ** 2; P(f"  [{f}] at Saturn the extra pull is {mach(gs, 0, a0) - gs:.1e} m/s^2, nearly constant; the record's line for an unscreened tail (SHO5, T18) is far below a0")

P("\n== 4. Heavier stars (2602.06082: 3 to 5 times canonical in clusters, at least 88 % of MOND mass) ==")
for f, a0 in A0.items():
    o = []
    for s in (1, 2, 3, 4, 5):
        e = [math.log10(G * float(t["M2500_1e13"]) * 1e13 * MS / (float(t["R2500_kpc"]) * KPC) ** 2 / law(G * (float(t["Mgas2500_1e12"]) * 1e12 + .75 * s * kvm(float(t["M500_1e13"]) * 1e13)) * MS / (float(t["R2500_kpc"]) * KPC) ** 2, a0)) for t in LOV]; o.append(f"x{s} {np.median(e):+.2f}")
    P(f"  [{f}] groups at R2500, law alone, stars times s, median dex: " + ", ".join(o))
P(f"\nchecks failed: {len(BAD)}" + (" (MUTATE: failed means DETECTED)" if MUT else "")); open(os.path.join(HERE, "syn6_MUTATE.out" if MUT else "syn6.out"), "w").write("\n".join(LOG) + "\n"); sys.exit(1 if BAD else 0)
