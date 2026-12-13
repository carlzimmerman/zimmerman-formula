#!/usr/bin/env python3
"""QW7_TWOFLUID_BOGOLIUBOV R4: SPARC under the frozen two-fluid mass model (S).

Convention: QW7_RAR_EVIDENCE arm B (QX8) verbatim: one U_d per galaxy on {0.30..1.20 step
0.01}, U_b = 1.4 U_d, mask GB > 0, GO > 0, Vobs > 0, W = 1/(eV/Vobs)^2, pooled weighted rms.
Model (criteria M4-M6): R_out = outermost measured point; v_vir = Vobs(R_out);
f = min(1, (v_vir/v_c)^p), p = 3 (Landau), p = 2 for twin T3;
g_ph(r) = g_law(g_bar) - g_bar  (M_ph(<r) = g_ph r^2 / G);  M_d,tot = M_ph(<R_out);
g_qp(r) = G M_d,tot (r/R_out) / r^2 = g_ph(R_out) R_out / r  (r <= R_out);
g_model = g_bar + (1 - f) g_ph + f g_qp.  f = 0 is the record's law exactly (control C4).
Run: python3 -B R4/scripts/r4_sparc.py  ->  R4/r4_sparc.out + R4/R4_results.json. No network.
"""
import json, math, os, sys
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
R4 = os.path.dirname(HERE)
REPO = os.path.abspath(os.path.join(R4, "..", "..", "..", ".."))
DATA = os.path.join(REPO, "real_research", "data", "sparc_data")
KMS2 = 1e6 / 3.0856775814913673e19
A0 = {"canonical": 9.360324825027975e-11, "alt": 1.1312035414413022e-10}
UPS = np.round(np.arange(0.30, 1.2001, 0.01), 2)
GRID = np.linspace(0.40e-10, 2.50e-10, 121)
LINE = 0.0660


def law(gb, a0):
    return 0.5 * gb + np.sqrt(0.25 * gb * gb + a0 * np.maximum(gb, 0.0))


def load():
    gals = []
    for f in sorted(x for x in os.listdir(DATA) if x.endswith("_rotmod.dat")):
        d = np.loadtxt(os.path.join(DATA, f), comments="#")
        r, V, eV, Vg, Vd, Vb = (d[:, i] for i in range(6))
        if len(r) < 3:
            continue
        r = r[r > 0]
        go = KMS2 * V ** 2 / r
        gas = KMS2 * np.sign(Vg) * Vg ** 2 / r
        disk = KMS2 * Vd ** 2 / r
        bul = KMS2 * Vb ** 2 / r
        w = (np.clip(V, 1, None) / np.clip(eV, 1, None)) ** 2
        j = int(np.argmax(r))
        gals.append(dict(name=f[:-11], r=r, go=go, gas=gas, disk=disk, bul=bul, w=w,
                         vvir=float(V[j]), jout=j))
    return gals


def fnorm(vvir, vc, p=3.0):
    if vc is None:
        return 0.0
    if vc == 0:
        return 1.0
    return min(1.0, (vvir / vc) ** p)


def stats(gals, a0, vc, p=3.0, force_f=None):
    num = den = 0.0
    for g in gals:
        f = force_f if force_f is not None else fnorm(g["vvir"], vc, p)
        r, j = g["r"], g["jout"]
        gb = g["gas"][None, :] + UPS[:, None] * (g["disk"][None, :] + 1.4 * g["bul"][None, :])
        gph = law(gb, a0) - gb
        gqp = gph[:, j:j + 1] * r[j] / r[None, :]
        gm = gb + (1 - f) * gph + f * gqp
        ok = (gb > 0) & (g["go"] > 0)[None, :] & (gm > 0)
        R = np.where(ok, np.log10(np.where(ok, g["go"][None, :], 1)) - np.log10(np.where(ok, gm, 1)), 0.0)
        W = np.where(ok, g["w"][None, :], 0.0)
        r2 = (W * R * R).sum(1) / np.maximum(W.sum(1), 1e-300)
        k = int(np.argmin(r2))
        num += W[k].sum() * r2[k]
        den += W[k].sum()
    return math.sqrt(num / den)


def main():
    gals = load()
    vv = np.array([g["vvir"] for g in gals])
    out = {"galaxies": len(gals), "line": LINE, "vvir_kms": {"min": float(vv.min()), "median": float(np.median(vv)),
           "max": float(vv.max()), "n_ge_250": int((vv >= 250).sum())}}
    L = [f"R4 SPARC two-fluid, {len(gals)} galaxies; v_vir = Vobs(R_out): min {vv.min():.1f} median {np.median(vv):.1f} max {vv.max():.1f} km/s; {int((vv>=250).sum())} at >= 250"]
    for foot, a0 in A0.items():
        res = {}
        res["C4_f0"] = stats(gals, a0, None)
        res["T1_f1"] = stats(gals, a0, 0)
        res["vc250"] = stats(gals, a0, 250.0)
        fv = np.array([fnorm(v, 250.0) for v in vv])
        res["f_norm_vc250"] = {"min": float(fv.min()), "median": float(np.median(fv)), "max": float(fv.max()),
                               "mean": float(fv.mean())}
        res["T3_p1_vc250"] = stats(gals, a0, 250.0, p=2.0)
        sens = {int(vc): stats(gals, a0, float(vc)) for vc in range(250, 381, 10)}
        res["sensitivity"] = sens
        res["pass_vc250"] = bool(res["vc250"] <= LINE)
        out[foot] = res
        L.append(f"[{foot}] C4 f=0: {res['C4_f0']:.7f}   T1 f=1: {res['T1_f1']:.6f}   v_c=250: {res['vc250']:.6f} "
                 f"-> {'PASS' if res['pass_vc250'] else 'FAIL'} (line {LINE})   T3 (exponent 1) v_c=250: {res['T3_p1_vc250']:.6f}")
        L.append(f"[{foot}] f_norm at v_c=250: min {fv.min():.4f} median {np.median(fv):.4f} mean {fv.mean():.4f} max {fv.max():.4f}")
        L.append(f"[{foot}] sensitivity: " + "  ".join(f"{k}:{v:.5f}" for k, v in sens.items()))
    # a0* grid minimum at v_c = 250 (reported, not gated)
    ss = [stats(gals, a, 250.0) for a in GRID]
    i = int(np.argmin(ss))
    out["a0star_vc250"] = {"a0": float(GRID[i]), "S": float(ss[i])}
    L.append(f"a0* at v_c=250 (grid): {GRID[i]:.4e}  S = {ss[i]:.6f}")
    L.append("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    print("\n".join(L))
    open(os.path.join(R4, "r4_sparc.out"), "w").write("\n".join(L) + "\n")
    json.dump(out, open(os.path.join(R4, "R4_results.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
