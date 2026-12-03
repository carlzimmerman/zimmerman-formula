#!/usr/bin/env python3
"""DR4FR1 coherence fits, words, boundary scan, twins and second path (FROZEN_CRITERIA.md sections 3-6, 9, 10; criteria
committed alone first as 20c996ee28).  POST HOC, information only; changes no registered word.
  FR1_WORK=<work dir> caffeinate -i nice -n 17 python3 -I -B fr1_fit.py
kappa = 1/2 and 5.41 FITTED; footings never pooled; Rule 6 stays ADOPTED; adopts nothing.
No line here says data confirm, support or rule out a theory."""
import sys
sys.dont_write_bytecode = True
import json, os, socket, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def _no_net(*a, **k):
    raise RuntimeError("network access forbidden (DR4FR1)")


socket.socket.connect = socket.socket.connect_ex = socket.create_connection = socket.getaddrinfo = _no_net
import numpy as np  # noqa: E402
from scipy.optimize import least_squares  # noqa: E402
import fr1_common as C  # noqa: E402

L = []
WORD_X = ("X11", "X13", "X16")
WORD_S = ("SS0", "SS1", "SS2", "SS3")
SHOW = WORD_X + WORD_S + ("STRADDLE", "SAME", "I0I1", "I0I2", "I0I3", "I1I2", "I1I3", "I2I3")
OM_TW = 0.05 * np.array([1.0, -1.0, 1.0]) / np.sqrt(3)


def P(s=""):
    print(s, flush=True); L.append(s)


def concat(Ds):
    return {k: np.concatenate([D[k] for D in Ds]) for k in Ds[0] if isinstance(Ds[0][k], np.ndarray)}


def word(R):
    """R[class][kind] fit dicts (combined, 0.3-30 kAU)."""
    xs = max(max(R[c]["const"]["sigma"], R[c]["rot"]["sigma"]) for c in WORD_X)
    ss = max(max(R[c]["const"]["sigma"], R[c]["rot"]["sigma"]) for c in WORD_S)
    power = max(R["X13"]["rot"]["err"])
    if xs >= 5 and ss < 2:
        return "FRAME TERM PRESENT", xs, ss, power
    if xs < 2 and power <= 0.010:
        return "FRAME TERM NOT PRESENT", xs, ss, power
    return "UNDECIDED", xs, ss, power


def fit_all(D, M, names, nflip=C.NFLIP, y=None, kinds=("const", "rot")):
    R = {}
    for cn in names:
        m = M[cn]
        if m.sum() < 10:
            continue
        R[cn] = {k: C.fit_class(D, m, k, nflip=nflip, y=y) for k in kinds}
    return R


def line(cn, R, dref=(150, 375)):
    r, c = R["rot"], R["const"]
    b, e = r["beta"], r["err"]
    return (f"  {cn:9s} {r['n']:6d} | const ({c['beta'][0]:+.4f}, {c['beta'][1]:+.4f}) +- ({c['err'][0]:.4f}, {c['err'][1]:.4f}) "
            f"{c['sigma']:4.1f}s | omega ({b[0]:+.4f}, {b[1]:+.4f}, {b[2]:+.4f}) +- ({e[0]:.4f}, {e[1]:.4f}, {e[2]:.4f}) "
            f"|w| {r['size']:.4f} = {C.kms(r['size'], dref[0]):.3f} / {C.kms(r['size'], dref[1]):.3f} km/s; {r['sigma']:4.1f}s "
            f"(flip mean {r['flip_mean']:.2f}, p_flip {r['p_flip']:.3f})")


def second_path(D, m, nboot=200, seed=20261243):
    ra, de = np.radians(D["ra"][m]), np.radians(D["dec"][m])
    r = np.stack([np.cos(de) * np.cos(ra), np.cos(de) * np.sin(ra), np.sin(de)], -1)
    z = np.array([0.0, 0.0, 1.0])
    ea = np.cross(z, r); ea /= np.linalg.norm(ea, axis=1, keepdims=True)
    ed = np.cross(r, ea)
    t = D["da"][m][:, None] * ea + D["dd"][m][:, None] * ed
    sw = np.sqrt(D["w"][m])[:, None]

    def run(idx):
        rr, tt, ww = r[idx], t[idx], sw[idx]
        f = lambda om: (ww * (tt + np.cross(om[None, :], rr))).ravel()
        return least_squares(f, np.zeros(3), method="lm").x

    om = run(np.arange(len(r)))
    rng = np.random.default_rng(seed)
    bs = np.array([run(rng.integers(0, len(r), len(r))) for _ in range(nboot)])
    return om, bs.std(0, ddof=1)


def main():
    t0 = time.time()
    RES = {"criteria_commit": "20c996ee28"}
    P("DR4FR1 magnitude frame term: coherence fits (POST HOC, information only; changes no registered word). " + C.HDR)
    Ds, Ms = {}, {}
    for s in ("U", "V"):
        c, st = C.load_sample(s)
        D = C.signed(c, st)
        Ds[s] = D
        P(f"[{s}] {len(D['da']):,d} pairs; K1 max relative |v(recomputed) / v_perp - 1| = {D['k1']:.2e} -> {'PASS' if D['k1'] < 1e-6 else 'FAIL'}; "
          f"pairs with an RV {int(D['has_rv'].sum()):,d}; perspective term rms {np.sqrt(np.mean(D['pers_a']**2 + D['pers_d']**2)):.4f} mas/yr")
        assert D["k1"] < 1e-6, "K1 FAIL"
        RES[f"K1_{s}"] = D["k1"]
    Ds["UV"] = concat([Ds["U"], Ds["V"]])
    for s in ("U", "V", "UV"):
        Ms[s] = C.classes(Ds[s]["gB"], Ds[s]["gF"])
    # ---- main fits
    for rng_name, lo, hi in (("0.3-30", 0.3, 30.0), ("0.3-100 (info)", 0.3, 100.0)):
        RES[rng_name] = {}
        for s in ("U", "V", "UV"):
            D = Ds[s]
            sep = (D["sk"] >= lo) & (D["sk"] < hi)
            M = {k: v & sep for k, v in Ms[s].items()}
            names = SHOW if rng_name == "0.3-30" else WORD_X + WORD_S + ("STRADDLE", "SAME")
            R = fit_all(D, M, names, nflip=C.NFLIP if rng_name == "0.3-30" else 50)
            RES[rng_name][s] = R
            P(f"\n[fits {rng_name} kAU, sample {s}] class n | constant (mas/yr) | rotation omega (x, y, z) mas/yr, |omega|, km/s at 150 / 375 pc, sigma")
            for cn in names:
                if cn in R:
                    P(line(cn, R[cn]))
    R = RES["0.3-30"]["UV"]
    w, xs, ss, pw = word(R)
    RES["word"] = dict(word=w, max_sigma_boundary=xs, max_sigma_same_side=ss, X13_rot_err_max=pw)
    P(f"\n[word] combined U + V, 0.3-30 kAU: max boundary-class sigma {xs:.2f}; max same-side sigma {ss:.2f}; "
      f"X13 omega 1-sigma per component max {pw:.4f} mas/yr (power: 0.03 mas/yr = {0.03 / pw:.1f} sigma) -> {w}")
    for s in ("U", "V"):
        ws = word(RES["0.3-30"][s])
        P(f"  information, sample {s} alone: {ws[0]} (boundary {ws[1]:.2f}, same-side {ws[2]:.2f}, power {ws[3]:.4f})")
        RES[f"word_{s}"] = ws[0]
    # ---- rotation + glide (info)
    P("\n[info] rotation + glide (6 parameters), combined, 0.3-30 kAU")
    D = Ds["UV"]; sep = D["sk"] < 30
    RES["rotglide"] = {}
    for cn in WORD_X + WORD_S + ("STRADDLE", "SAME"):
        r = C.fit_class(D, Ms["UV"][cn] & sep, "rotglide", nflip=50)
        RES["rotglide"][cn] = r
        b, e = r["beta"], r["err"]
        P(f"  {cn:9s} rot ({b[0]:+.4f}, {b[1]:+.4f}, {b[2]:+.4f}) glide ({b[3]:+.4f}, {b[4]:+.4f}, {b[5]:+.4f}) +- ~{np.mean(e):.4f}; "
          f"6-dof {r['sigma']:.1f}s")
    # ---- boundary scan (info)
    P("\n[info] boundary scan (class G_B < B <= G_F), rotation fit, combined, 0.3-30 kAU")
    RES["scan"] = {}
    for B in C.SCAN:
        m = (D["gB"] < B) & (D["gF"] >= B) & sep
        r = C.fit_class(D, m, "rot", nflip=50)
        RES["scan"][f"{B:.2f}"] = r
        b, e = r["beta"], r["err"]
        P(f"  B {B:5.2f}: n {r['n']:6d} omega ({b[0]:+.4f}, {b[1]:+.4f}, {b[2]:+.4f}) +- ({e[0]:.4f}, {e[1]:.4f}, {e[2]:.4f}) "
          f"|w| {r['size']:.4f}  {r['sigma']:.1f}s")
    # ---- second path
    P("\n[second path] least_squares on 3D cross products, 200-sample pair bootstrap (combined, 0.3-30 kAU)")
    sp_ok = True
    RES["second_path"] = {}
    for cn in WORD_X + WORD_S + ("STRADDLE", "SAME"):
        m = Ms["UV"][cn] & sep
        om, bs = second_path(D, m)
        f = R[cn]["rot"]
        d_pt = np.max(np.abs(om - np.array(f["beta"])) / np.array(f["err"]))
        d_sg = np.max(np.abs(bs / np.array(f["err"]) - 1))
        ok = bool(d_pt <= 0.1 and d_sg <= 0.25)
        sp_ok &= ok
        RES["second_path"][cn] = dict(omega=om.tolist(), boot_sigma=bs.tolist(), max_dpoint_over_sigma=float(d_pt), max_dsigma_rel=float(d_sg), PASS=ok)
        P(f"  {cn:9s} omega ({om[0]:+.4f}, {om[1]:+.4f}, {om[2]:+.4f}) boot sigma ({bs[0]:.4f}, {bs[1]:.4f}, {bs[2]:.4f}); "
          f"|point diff|/sigma {d_pt:.3f}, |sigma ratio - 1| {d_sg:.3f} -> {'PASS' if ok else 'FAIL'}")
    RES["second_path_PASS"] = sp_ok
    P(f"  second path overall: {'PASS' if sp_ok else 'FAIL'}")
    # ---- twins
    P("\n[twins] 20 realisations each; mock = real perspective-corrected differences with random per-pair sign flips + planted part")
    M = {k: v & sep for k, v in Ms["UV"].items()}
    names = WORD_X + WORD_S
    TW = {}
    x13 = M["X13"]
    for ti, tw in enumerate(("TW-ROT", "TW-0", "TW-ISO", "TW-MUT")):
        recs = []
        for k in range(20):
            rng = np.random.default_rng(20261242000 + 100 * ti + k)
            s = rng.choice([-1.0, 1.0], len(D["da"]))
            ya, yd = s * D["da"], s * D["dd"]
            if tw in ("TW-ROT", "TW-MUT"):
                fa, fd = C.field(D["ra"], D["dec"], OM_TW)
                on = (D["gB"] < 13) & (D["gF"] >= 13)
                if tw == "TW-MUT":
                    on = on | M["SS2"]
                ya, yd = ya + on * fa, yd + on * fd
            if tw == "TW-ISO":
                half = rng.random(len(ya)) < 0.5
                ya = ya + half * rng.standard_normal(len(ya)) * 0.10 / D["kd"]
                yd = yd + half * rng.standard_normal(len(ya)) * 0.10 / D["kd"]
            Rt = fit_all(D, M, names, y=(ya, yd))
            wt = word(Rt)
            recs.append(dict(word=wt[0], x13_sigma=Rt["X13"]["rot"]["sigma"], x13_beta=Rt["X13"]["rot"]["beta"],
                             x13_err=Rt["X13"]["rot"]["err"], x13_size=Rt["X13"]["rot"]["size"], ss2=Rt["SS2"]["rot"]["sigma"],
                             maxss=wt[2], maxx=wt[1]))
        nP = sum(r["word"] == "FRAME TERM PRESENT" for r in recs)
        n2 = sum(r["x13_sigma"] < 2 for r in recs)
        if tw == "TW-ROT":
            B = np.array([r["x13_beta"] for r in recs]); se = B.std(0, ddof=1) / np.sqrt(len(B))
            med = float(np.median([r["x13_size"] for r in recs]))
            bite = bool(np.all(np.abs(B.mean(0) - OM_TW) <= 2 * se) and 0.035 <= med <= 0.065)
            det = f"mean omega ({B.mean(0)[0]:+.4f}, {B.mean(0)[1]:+.4f}, {B.mean(0)[2]:+.4f}) vs planted ({OM_TW[0]:+.4f}, {OM_TW[1]:+.4f}, {OM_TW[2]:+.4f}), se {se.max():.4f}; median |w| {med:.4f}; X13 median sigma {np.median([r['x13_sigma'] for r in recs]):.1f}; PRESENT {nP}/20"
        elif tw in ("TW-0", "TW-ISO"):
            bite = bool(nP == 0 and n2 >= 17)
            det = f"PRESENT {nP}/20; X13 rotation under 2 sigma {n2}/20; median X13 |w| {np.median([r['x13_size'] for r in recs]):.4f}"
        else:
            bite = bool(sum(r["word"] != "FRAME TERM PRESENT" for r in recs) >= 17)
            det = f"word not PRESENT {20 - nP}/20; SS2 median sigma {np.median([r['ss2'] for r in recs]):.1f}; X13 median sigma {np.median([r['x13_sigma'] for r in recs]):.1f}"
        TW[tw] = dict(bite=bite, detail=det, recs=recs)
        P(f"  {tw:7s}: {det} -> {'BITES' if bite else 'DOES NOT BITE'}")
    RES["twins"] = TW
    allb = all(t["bite"] for t in TW.values())
    RES["word_printed"] = RES["word"]["word"] if allb else f"NO WORD (twin failed); the rule alone gives {RES['word']['word']}"
    P(f"\n[frame word, printed] {RES['word_printed']}")
    # ---- the fitted X13 term (for the impact stage)
    RES["omega_X13_UV"] = R["X13"]["rot"]["beta"]
    RES["wall_s"] = time.time() - t0
    P(f"\ndone in {time.time() - t0:.0f} s. " + C.HDR)
    json.dump(RES, open(os.path.join(C.HERE, "fr1_fit.json"), "w"), indent=1, default=float)
    open(os.path.join(C.HERE, "fr1_fit.out"), "w").write("\n".join(L) + "\n")


if __name__ == "__main__":
    main()
