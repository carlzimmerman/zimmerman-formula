#!/usr/bin/env python3
"""NWT7: does one wall density for the cold component pass G10a, G11a and G13a when the law reads baryons only, and what could make the wall?
    python3 -B nwt7_g10a.py; nwt7_g11a.py grid / scan ...; nwt7_g13a.py run ...; nwt7_g13a.py      (inputs, see their docstrings)
    nice -n 10 python3 -B nwt7.py            -> nwt7.out / nwt7.json      (exit 0 iff the controls pass)
    MUTATE=1 nice -n 10 python3 -B nwt7.py   -> nwt7_MUTATE.out / .json   (cold mass x 0: every arm must become the law alone, no window; exit 1)
    MUTATE=line ... nwt7.py                  -> nwt7_MUTATE_line.*        (G13a's line 2 replaced by 3.3: the graded word must change; exit 1)
HSX3's hsx3.py is exec'd read-only for the linear grower. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, io, json, math, contextlib
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
_m = os.environ.pop("MUTATE", ""); MUT = _m == "1"; ZL = 3.3 if _m == "line" else 2.0; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); TAG = {"1": "_MUTATE", "line": "_MUTATE_line"}.get(_m, "")
import numpy as np
import nwt7_g10a as T10
N, FEET, A0, G, MSUN, MPC, X, RC = T10.N, T10.FEET, T10.A0, T10.G, T10.MSUN, T10.MPC, T10.X, T10.RC
OUT, FAILS, RES = [], [], dict(lane="NWT7", mutate=_m)
def P(s=""): print(s, flush=True); OUT.append(str(s))
def check(n, ok, msg):
    P(f"{'PASS' if ok else 'FAIL'} {n}: {msg}")
    if not ok: FAILS.append(n)
L = lambda n: json.load(open(os.path.join(HERE, n)))
J10, J11, J13 = L("nwt7_g10a.json"), L("nwt7_g11a.json"), L("nwt7_g13a.json"); S11 = L("nwt7_g11a_scan.json")["arms"]; A11 = {**S11, **J11["arms"]}
FB = {"canonical": 199.11, "alt": 195.83}; LINE = 73.68; LR = 68.71; RHOW = (3, 10, 30, 100, 300, 665, 2000); ARMS = [f"{l}{w}" for l in ("core", "ball") for w in RHOW]
al = lambda nm, law: law if MUT else nm                                  # MUTATE: every capped arm is read as the law alone
r10 = lambda nm, f: J10[al(nm, "LAW")][f]; r11 = lambda nm, f: A11[al(nm, "LAW")][f]; r13 = lambda nm, f: J13[al(nm, "law")]["Z"][f]
ok13 = lambda Z: all(abs(z) <= ZL for z in Z.values()); zs = lambda Z: ", ".join(f"{z:+.2f}" for z in Z.values())
P(f"NWT7{ {'1': ' MUTATE (cold mass x 0)', 'line': ' MUTATE (G13a line 3.3)'}.get(_m, '')}. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")

P("\n== 0. Controls")
check("harness_controls", J10["controls_ok"] and J11["controls_ok"] and J13["controls_ok"], "uncapped DB and law alone return DCS1's stored numbers on G10a, G11a (KRR and raw) and G13a")
dz = {f: abs(J13["core2000"]["Z"][f]["h0672"] - J13["db"]["Z"][f]["h0672"]) for f in FEET}
check("core2000_tends_to_DB", all(abs(J11["arms"]["core2000"][f]["krr"] - J11["arms"]["DB"][f]["krr"]) < 0.1 and dz[f] < 0.1 for f in FEET), "core2000 minus DB: G11a " + " / ".join(f"{J11['arms']['core2000'][f]['krr'] - J11['arms']['DB'][f]['krr']:+.3f}" for f in FEET) + "; |dZ| of G13a " + " / ".join(f"{dz[f]:.3f}" for f in FEET))

P("\n== 1. Step 1 (frozen grid). G10a <= 0.0660; G11a: form B's own value and the line 73.68; G13a |Z| <= 2 in both h cells at f* 0.034")
WORD, BEST, WIN = {}, {}, {}
for f in FEET:
    full, part = [], []
    for nm in ["DB", "LAW"] + ARMS:
        a = nm.lower() if nm in ("DB", "LAW") else nm; g10, g11, Z = (J10[nm][f], A11[nm][f], J13[a]["Z"][f]) if nm in ("DB", "LAW") else (r10(nm, f), r11(nm, f), r13(nm, f))
        p10, pB, pL, p13 = g10 <= 0.0660, g11["krr"] < FB[f], g11["krr"] <= LINE, ok13(Z)
        P(f"[{f}] {nm:9s} G10a {g10:.4f} {'pass' if p10 else 'FAIL'}; G11a {g11['krr']:6.1f} {'line' if pL else 'beats B' if pB else 'FAIL'} (raw {g11['raw']:.1f} {'pass' if g11['raw'] <= LR else 'fail'}); G13a {zs(Z)} {'pass' if p13 else 'FAIL'}")
        if nm in ARMS and p10 and p13 and pL: full.append(nm)
        if nm in ARMS and p10 and p13 and pB: part.append(nm)
    WORD[f] = "SPEC FOUND" if full else "PARTLY" if part else "NO SPEC"; WIN[f] = part
    m = min(ARMS, key=lambda n: r11(n, f)["krr"]); BEST[f] = (m, r11(m, f)["krr"]); P(f"   [{f}] arms passing G10a and G13a and better than form B on G11a: {part}; also under 73.68: {full}; least G11a on the grid {BEST[f][1]:.1f} at {m} -> {WORD[f]}")
RES["step1"] = dict(words=WORD, window=WIN, least_g11a=BEST)

P("\n== 2. Beside the word: finer scan (FITTED) and attempts to break it")
fine = sorted((nm for nm in S11 if nm.startswith("core") and "," not in nm), key=lambda n: float(n[4:]))
for f in FEET:
    for nm in fine: P(f"[{f}] {nm:9s} G11a {r11(nm, f)['krr']:6.1f} (raw {r11(nm, f)['raw']:.1f})" + (f"; G13a {zs(r13(nm, f))} {'pass' if ok13(r13(nm, f)) else 'fail'}" if nm in J13 else ""))
    for nm in [n for n in S11 if ",c" in n]: P(f"[{f}] {nm:12s} (concentration) G11a {r11(nm, f)['krr']:6.1f} (raw {r11(nm, f)['raw']:.1f})")
    for nm in [n for n in J13 if "@" in n or n.startswith("x")]: P(f"[{f}] {nm:14s} G13a {zs(r13(nm, f))} {'pass' if ok13(r13(nm, f)) else 'fail'}   ({'f* 0.0615' if '@' in nm else 'share 5.41 M_b instead of the gas-scaled halo'})")
FW = {f: [nm for nm in fine if nm in J13 and r10(nm, f) <= 0.066 and r11(nm, f)["krr"] < FB[f] and ok13(r13(nm, f))] for f in FEET}; RES["fitted_window"] = FW
t = J13["core60"]["top_tercile_median"]["canonical"]
for f in FEET: P(f"   [{f}] FITTED window (scan, not in the word): {FW[f] or 'none'}")
P(f"   G13a's top tercile: uncapped share inside R200 {t['share']:.1f} M_b (gas-scaled, not 5.41); a wall at 60 is reached at {t['rstar']:.2f} Mpc by the whole share, R200 {t['R200']:.2f} Mpc")
for f in FEET:
    for nm in ("core60",):
        k = J13[al(nm, "law")]["keys"][f]["h0672"]; P(f"[{f}] {nm}: other G13a keys beyond 2 sigma: " + (", ".join(f"{q} {z:+.1f}" for q, z in k.items() if abs(z) > 2 and q != "G-OUT-M3") or "none"))

P("\n== 3. Inside clusters: the ceiling. Inside R500 the mean density is at least 500 rho_crit, so a wall w adds at most w/500 of the dynamical mass (Lean: ceiling)")
LAWX = {"canonical": 0.467499, "alt": 0.434523}                            # GB1 L0, X-COP mean log10(M_dyn / M_law)
for f in FEET:
    fl = 10 ** -LAWX[f]; res = {w: -math.log10(fl + (0 if MUT else w / 500)) for w in (30, 60, 100)}; need = 500 * (10 ** -0.05 - fl)
    RES.setdefault("xcop", {})[f] = dict(residual_floor=res, wall_needed=need)
    P(f"[{f}] X-COP mean residual, law alone {LAWX[f]:+.3f} (GB1); at best with a wall at " + ", ".join(f"{w}: {v:+.3f}" for w, v in res.items()) + f" (line 0.05). The line needs a wall of at least {need:.0f} rho_crit")
rs = 3.0857e19 * 300; w = 60; col = 2 * t["rstar"] * MPC * math.pi * rs ** 2 * w * RC / MSUN
P(f"   Bullet, 300 kpc cylinder through a ball at 60 rho_crit: at most {col:.1e} Msun, against 3.5e14 and 2.3e14 measured and 1.11e14 and 0.73e14 from the law alone (DB1, UX6): FAILS as the law alone does")
P("   Groups: law alone 0 of 20 (GB1), at R500 the same ceiling holds: median residual +0.359 / +0.320 (f* 0) goes at best to " + " / ".join(f"{-math.log10(10 ** -v + 0.12):+.3f}" for v in (0.358644, 0.320274)) + " with a wall at 60")

if not _m:
    P("\n== 4. Step 2, INFORMATION ONLY unless step 1 is SPEC FOUND or PARTLY (frozen rule). Causes of CANDIDATES.md at the walls of the FITTED scan")
    T = open(T10.H3).read(); N["solve_ivp"] = __import__("scipy.integrate", fromlist=["solve_ivp"]).solve_ivp
    i = T.index("H0s = H0h * 1e5 / MPC"); exec(compile(T[i:T.index("for f in FEET:\n    zS, cr = ")], T10.H3, "exec"), N); grow = N["grow"]; nb = 0.2645; D_ = {}
    def rat(k, cs, z):
        if (k, z) not in D_: D_[k, z] = grow(k, lambda y: 0.0, zf=z)
        return grow(k, cs, zf=z) / D_[k, z]
    HEAT = {"canonical": 122e3, "alt": 128e3}                              # NWT4 RESULT.md: least energy released per unit mass, (km/s)^2
    STEP2 = {f: dict(C1={}, C2={}, C3={}) for f in FEET}
    for f in FEET:
        P(f"-- [{f}] walls of the fitted scan that pass G10a, G13a and beat form B on G11a: {FW[f]}")
        for w in sorted({float(n[4:]) for n in FW[f]} or {60.0}):
            zw = (w / nb) ** (1 / 3) - 1; hs = lambda z: math.sqrt(2 / 3) * HEAT[f] * (1 + z) / (1 + zw) if z <= zw else 0.0
            T3 = rat(10.0, hs, 3.0); g2 = max(abs(rat(k, hs, 2.0) - 1) for k in (0.1, 0.2)); STEP2[f]["C1"][w] = dict(z=zw, T10=T3, G14=g2)
            P(f"[{f}] C1, one constant wall at {w:.0f}: the smooth cosmos is denser than the wall before z {zw:.2f}, so a hard cap cannot hold then. A liquid that appears at the crossing and keeps its heat: k 10 at z 3 {T3:+.2f} (line 0.95), growth at z 2 off {100 * g2:.2f} %")
        for nm in [n for n in S11 if n.startswith("phase") and n in J13]:
            q = J13[nm]["top_tercile_median"][f]; wg = float(nm[5:]); ok = r10(nm, f) <= 0.066 and r11(nm, f)["krr"] < FB[f] and ok13(r13(nm, f))
            sg = float(T10.sig3(10 ** 10.75, A0[f])) ** (1 / 3); s0 = sg * (nb / wg) ** (1 / 3); hb = 1.054571817e-34; m = (2 * wg * RC * (2 * math.pi * hb) ** 3 / (2 * (2 * math.pi * sg * sg) ** 1.5)) ** 0.25 * 2.99792458e8 ** 2 / 1.602176634e-19
            P(f"[{f}] C2 {nm}: wall {wg} rho_crit at log M_b 10.75 (V {sg * 2 ** 0.5 / 1e3:.0f} km/s), median {q['w']:.0f} in the top clusters (V {q['V']:.0f} km/s): G10a {r10(nm, f):.4f}, G11a {r11(nm, f)['krr']:.1f} (law alone {A11['LAW'][f]['krr']:.1f}), G13a {zs(r13(nm, f))} {'pass' if ok13(r13(nm, f)) else 'fail'} -> {'meets the PARTLY rows' if ok else 'does not'}; Tremaine-Gunn equivalent {m:.1f} eV; smooth component today {s0 / 1e3:.0f} km/s")
            STEP2[f]["C2"][nm] = dict(ok=ok, m_eV=m, s0=s0 / 1e3, w_cl=q["w"])
        cand = [n for n in STEP2[f]["C2"] if STEP2[f]["C2"][n]["ok"]] or list(STEP2[f]["C2"]); s0 = min(STEP2[f]["C2"][n]["s0"] for n in cand) * 1e3
        for zk in (1000.0, 3.0, 2.2, 1.9, 1.0, 0.5):
            cs = lambda z: s0 * (1 + z) if z <= zk else 0.0; T3, T22 = rat(10.0, cs, 3.0), rat(10.0, cs, 2.2); g2 = max(abs(rat(k, cs, 2.0) - 1) for k in (0.1, 0.2)); g0 = {k: rat(k, cs, 0.3) for k in (0.05, 0.1, 0.2)}
            STEP2[f]["C3"][zk] = dict(T3=T3, T22=T22, g2=g2, g03=g0)
            P(f"[{f}] C2 (from the start) and C3a (late), {s0 / 1e3:.0f} (1 + z) km/s from z {zk:g}: k 10 at z 3 {T3:+.3f}, at z 2.2 {T22:+.3f}; growth at z 2 off {100 * g2:.1f} %; growth at z 0.3 over dust's: " + ", ".join(f"k {k}: {v:.3f}" for k, v in g0.items()))
    RES["step2_information"] = STEP2
P("\n== 5. Words")
for f in FEET: P(f"   step 1, {f}: {WORD[f]}")
REFW = {"canonical": "NO SPEC", "alt": "NO SPEC"}                         # nwt7.out, unmutated
if MUT:
    check("MUTATE_is_law_alone", all(r11(n, f)["krr"] == A11["LAW"][f]["krr"] for n in ARMS for f in FEET), "every arm reads the law alone")
    check("MUTATE_window_survives", all(FW[f] for f in FEET), "with no cold mass no wall passes G13a, the fitted window is empty (this must FAIL)")
if _m == "line": check("MUTATE_line_word_unchanged", WORD == REFW, f"with a looser G13a line the graded word becomes {WORD} (this must FAIL)")
if not _m: check("word_as_reported", WORD == REFW, f"{WORD}")
P(f"\n{len(FAILS)} FAIL {FAILS}")
json.dump(RES, open(os.path.join(HERE, f"nwt7{TAG}.json"), "w"), indent=1, default=float); open(os.path.join(HERE, f"nwt7{TAG}.out"), "w").write("\n".join(OUT) + "\n"); sys.exit(1 if FAILS else 0)
