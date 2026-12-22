#!/usr/bin/env python3
"""Reviewer, G12 (Milky Way): own curve for the candidate, fed to the adopted rule (MGR1's g12_rule.py, both scorers unedited).
In-plane speed: V^2 = V_law^2 + G M_cold(<r)/r. V_law is read three ways: "sealed" = form B's sealed round curve RM-v (what NWT33 uses), "PD" = the sealed flattened QUMOND field of the same baryons
(kernel nu_mono), "own" = the candidate's law on the sealed baryons' in-plane pull, computed here. The candidate is stated in the QUMOND form with the law reading the disc itself, so PD / own are its own curve; RM-v is form B's round cold layout.
Cold: M200 from the count at the sealed baryon mass (five baryon variants), z 0. Votes: `published()` plus Brooks cuts 1 to 3.
  nice -n 10 python3 -B rv_g12.py CURVE ...  | edge      -> rv_g12_CURVE.out"""
import contextlib, io, json, math, os, sys, time
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True; os.environ.pop("DIAG_RMAX", None)
import numpy as np
import rv_cand as Q
sys.path.insert(0, os.path.join(Q.REPO, "closure_2026_12_21", "MGR1_milky_way_gate_rescore")); T0 = time.time()
with contextlib.redirect_stdout(io.StringIO()): import g12_rule as R
S, LF, MW = R.S, R.C.LF, R.MW; Gk = 4.30091e-6; orig_c, orig_b = S.curve_at_s, S.band; rq = dict(LF.SCAL)
prof = [LF.baryon_profile(S.d, v) for v in MW.VAR]; MB = [float(p(60.0)) for p in prof]; OUT = []


def P(s): print(s, flush=True); OUT.append(s)


SWP = os.path.join(Q.REPO, "closure_2026_12_21", "SWP1_every_paper_since_gaia_dr4"); PUB = R.published(); BR = [json.load(open(os.path.join(SWP, f"swp1_brooks_cut{i}.json"))) for i in (1, 2, 3)]
FN = S.d["predictions"]["footing_independent"]["NFW"]; VB2 = []                          # the sealed baryons' in-plane V^2: the NFW model's Vc^2 minus its halo
for v in MW.VAR: h = FN[v]["NFW_fit"]; VB2.append(np.array([*FN[v]["P2"]["Vc"], *FN[v]["P5"]["Vc"]]) ** 2 - Gk * LF.nfw_M(h["M200"], h["c"], S.Rc) / S.Rc)
def vlaw(k, r, foot, base):
    if base == "planted": return np.interp(r, [8.122, 20.0, 50.0], [233.0, 216.4, 168.4])            # a made-up theory that agrees with every published DR4 speed at once
    if base in ("sealed", "PD"): return np.interp(r, S.Rc, orig_c("RMv" if base == "sealed" else "PD", foot)[k])
    r = np.asarray(r, float); g = np.interp(r, S.Rc, VB2[k]) * 1e6 / (r * Q.KPC); return np.sqrt((0.5 * g + np.sqrt(0.25 * g * g + Q.A0[foot] * g)) * r * Q.KPC) / 1e3
def vtot(k, r, foot, cold, base): r = np.asarray(r, float); return np.sqrt(vlaw(k, r, foot, base) ** 2 + Gk * cold(r, MB[k]) / r)


def grade(foot, cold, base="sealed", lists=None):
    def cs(m, f): return orig_c(m, f) if m != "RMv" else np.array([vtot(k, S.Rc, f, cold, base) for k in range(5)])
    def bd(m, f, q):
        if m != "RMv" or q not in rq: return orig_b(m, f, q)
        lo, hi, a = orig_b(m, f, q); k5 = np.array([np.sqrt((a[k] if base == "sealed" else vlaw(k, rq[q], f, base)) ** 2 + Gk * cold(rq[q], MB[k]) / rq[q]) for k in range(5)], float); return float(k5.min()), float(k5.max()), k5
    o = {}
    try:
        S.curve_at_s, S.band = cs, bd
        for nm, L in (lists or {"four lists + Brooks cut 1": PUB + BR[:1], "all three cuts": PUB + BR}).items():
            for fn in (R.gate, R.votes): fn.seen.clear()
            o[nm] = R.word(L, foot)
        o["b20"], o["b50"] = bd("RMv", foot, "P2_V20")[:2], bd("RMv", foot, "P5_V50")[:2]
    finally: del S.curve_at_s, S.band; [fn.seen.clear() for fn in (R.gate, R.votes)]
    return o


if __name__ == "__main__":
    for name in sys.argv[1:]:
        if name == "planted":
            P("Can ANY theory read PASS on G12 today? A made-up curve through every published DR4 speed (233.0 at R0, 216.4 at 20 kpc, 168.4 km/s at 50 kpc), no other property:")
            none = lambda r, Mb: 0.0 * np.asarray(r, float); r_ = np.linspace(8.5, 27.0, 14); w = R.plant(vlaw(2, r_, "canonical", "planted"), r_, 0.02, 0.01, "PLANTED whole curve, independent bins")
            for f in ("canonical", "alt"):
                g = grade(f, none, "planted", {"all published votes": PUB + BR, "the same plus a made-up published whole curve with independent bins, 2 % each, 1 % common": PUB + BR + [w]})
                for k, v in g.items():
                    if k[0] != "b": P(f"  [{f}] {k}: {v[0]}; against: " + ("; ".join(f"{r} {i}" for r, x in v[1].items() for i, y, z in x if y == "against") or "nobody") + "; whole curves: " + "; ".join(f"{i}: {y or 'no vote'} ({z})" for r, x in v[1].items() for i, y, z in x if r == R.WC))
        elif name == "brooks":
            import copy
            P("Stage 3: how far must the published 50 kpc speed move before C1 / A1 stop failing G12? All three cuts set to one value, their errors kept (published: 169.5, 167.7, 168.0)")
            for c in ("C1", "A1", "law_alt"):
                foot, q = Q.CURVES[c]; cold = (lambda r, Mb: Q.M_cold(r, Mb, 0.0, foot, q)) if q else (lambda r, Mb: 0.0 * np.asarray(r, float)); o = []
                for v in (172, 175, 177, 178, 179, 181, 183, 185):
                    B2 = copy.deepcopy(BR); [b["scalars"]["P5_V50"].update(value=float(v)) for b in B2]; o.append(f"{v}: {grade(foot, cold, 'sealed', {'x': PUB + B2})['x'][0]}")
                P(f"  {c:8s} [{foot}] " + "; ".join(o))
        elif name == "sun":
            P("Total pull at the Sun, V^2/R0 in 1e-10 m/s^2 (five baryon variants), by law reading; G2 was run by SHO31 at 1.778, 1.90 and 2.32:")
            for c in ("law_can", "C1", "C2", "law_alt", "A1"):
                foot, q = Q.CURVES[c]; cold = (lambda r, Mb: Q.M_cold(r, Mb, 0.0, foot, q)) if q else (lambda r, Mb: 0.0)
                for base in ("sealed", "PD", "own"): P(f"  {c:8s} {base:6s} " + " ".join(f"{float(vtot(k, 8.122, foot, cold, base)) ** 2 * 1e6 / (8.122 * Q.KPC) / 1e-10:.3f}" for k in range(5)))
        elif name == "edge":
            P("How much cold mass inside 50 kpc can canonical hold before G12 reads FAILS? One lump shape: mass M50 inside 50 kpc growing as r (flat added speed squared), and as r^2; law = sealed RM-v")
            for f in ("canonical", "alt"):
                lo50 = min(float(np.interp(50.0, S.Rc, c)) for c in orig_c("RMv", f)); hi50 = max(float(np.interp(50.0, S.Rc, c)) for c in orig_c("RMv", f)); P(f"  [{f}] sealed band at 50 kpc {lo50:.2f} to {hi50:.2f} km/s")
                for b in BR: v = b["scalars"]["P5_V50"]; n = v["value"] + 3 * v["sigma_stat"]; P(f"     {b['id']}: {v['value']} +- {v['sigma_stat']}; band's low end must be under {n:.2f} km/s -> cold mass inside 50 kpc under {(n * n - lo50 * lo50) * 50 / Gk / 1e10:+.2f}e10 Msun")
            for base, pw in (("sealed", 1.0), ("sealed", 2.0), ("PD", 1.0), ("PD", 0.3)):
                for m50 in (0.0, 0.3e10, 0.6e10, 0.9e10, 1.0e10, 1.05e10, 1.2e10, 2e10):
                    g = grade("canonical", lambda r, Mb: m50 * (np.asarray(r) / 50.0) ** pw, base); P(f"  law {base}: M50 {m50 / 1e10:5.2f}e10, M ~ r^{pw:g}: " + "; ".join(f"{k}: {v[0]} (against: {', '.join(i for i, x, y in v[1]['P5_V50'] if x == 'against') or 'none'} at 50; {', '.join(i for i, x, y in v[1]['P2_V20'] if x == 'against') or 'none'} at 20)" for k, v in g.items() if k[0] != "b"))
        else:
            foot, q = Q.CURVES[name]; cold = lambda r, Mb: Q.M_cold(r, Mb, 0.0, foot, q); mid = 2
            P(f"{name} [{foot}] Milky Way baryons lg {math.log10(MB[0]):.3f} to {math.log10(MB[4]):.3f}, middle {math.log10(MB[2]):.3f}: M200 {float(Q.M200_of(MB[2])):.3e}, v_esc {float(Q.vesc(Q.M200_of(MB[2]), 0.0)):.0f} km/s" + ("" if q is None else f", s {float(Q.share_puff(Q.vesc(Q.M200_of(MB[2]), 0.0), foot, q)[0]):.3f}, p {float(Q.share_puff(Q.vesc(Q.M200_of(MB[2]), 0.0), foot, q)[1]):.3f}"))
            P("  in-plane r V_b^2 / G of the sealed baryons at 10, 20, 27, 50 kpc (1e10): " + " ".join(f"{float(np.interp(r, S.Rc, VB2[2])) * r / Gk / 1e10:.2f}" for r in (10, 20, 27, 50)) + f"; mass used for the count {MB[2] / 1e10:.2f}")
            for r in (8.122, 20.0, 50.0): P(f"  r {r:6.2f} kpc: cold mass " + " ".join(f"{float(cold(r, m)) / 1e10:.2f}" for m in MB) + " e10; V law sealed " + " ".join(f"{float(vlaw(k, r, foot, 'sealed')):.1f}" for k in range(5)) + "; V law PD " + " ".join(f"{float(vlaw(k, r, foot, 'PD')):.1f}" for k in range(5)) + "; V law own " + " ".join(f"{float(vlaw(k, r, foot, 'own')):.1f}" for k in range(5)) + "; V total (sealed law) " + " ".join(f"{float(vtot(k, r, foot, cold, 'sealed')):.1f}" for k in range(5)))
            for base in ("sealed", "PD", "own"):
                g = grade(foot, cold, base); P(f"  law read as {base}: V20 band {g['b20'][0]:.1f} to {g['b20'][1]:.1f}, V50 band {g['b50'][0]:.1f} to {g['b50'][1]:.1f} km/s")
                for k, v in g.items():
                    if k[0] == "b": continue
                    P(f"    {k}: {v[0]}; against: " + ("; ".join(f"{r} {i}" for r, x in v[1].items() for i, y, z in x if y == "against") or "nobody"))
                    if k.startswith("all") and base == "sealed": [P(f"      {r:<17s} {i:<20s} {y or 'no vote':<12s} {z}") for r, x in v[1].items() for i, y, z in x]
        P(f"  [{time.time() - T0:.0f} s]")
        open(os.path.join(Q.HERE, f"rv_g12_{name}.out"), "w").write("\n".join(OUT) + "\n"); OUT.clear()
