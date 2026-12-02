#!/usr/bin/env python3
"""KDR4 (folder KAP1_kappa_from_dr4_mw_curve; criteria origin 3c68fc73b0): a post hoc measurement of kappa from the Gaia
DR4 Milky Way curve. Form B's RM-v curve as CFG553 builds it (CFG532 machinery, nu_mono, no EFE) with
a0 = A0[footing] * kappa / 0.5; MWB1's chi2 covariance; the B1 census envelope. A measurement after the data, not a
prediction. kappa = 1/2 FITTED; footings never pooled; not theory closed; self-built curve only.

  python3 -B kdr4_scan.py --checks                       K1, K2 (no DR4 number read)
  python3 -B kdr4_scan.py --scan FILE.json [--tag T]     the scan on an MWB1 measurement file
KAP1_MUTATE=1: a0 ~ kappa^2 (K2 must fail); KAP1_MUTATE=2: normalisation term dropped (envelope must change).
"""
import sys, os, io, json, math, contextlib
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = os.environ.get("KAP1_MUTATE", "0")
CFG = os.path.join(ROOT, "campaign_fresh_gravity")

SRC532 = os.path.join(CFG, "CFG532_mw_gaia_rotation_curves", "cfg532_mw_curves.py")       # as cfg553_predict.py reads it
src = open(SRC532).read()
head = src.split("\n# ------------------------------------------------------------------ controls\n")[0]
# CFG532's head also parses a published curve compilation (an external file, absent on this machine since 11-2026); it
# only feeds the comparator curve C3, never the baryons or the RM-v model. In this read-only copy of the text that one
# line gets placeholder arrays; K1 (reproduction of CFG553's sealed RM-v V_c to 1e-6) shows the model is unaffected.
_LINE = "CR, CV, CE = parse_compilation(REVIEW_TEX)"
assert head.count(_LINE) == 1
head = head.replace(_LINE, "CR, CV, CE = np.array([10.0, 20.0]), np.array([220.0, 200.0]), np.array([5.0, 5.0])  # KDR4 placeholder")
N5 = {"__file__": os.path.abspath(SRC532)}
os.environ.pop("CFG532_MUTATE", None)
with contextlib.redirect_stdout(io.StringIO()):
    exec(compile(head, "cfg532_head", "exec"), N5)
G, A0, GR, nu_mono, Mtab, RS, b1mix = N5["G"], N5["A0"], N5["GR"], N5["nu_mono"], N5["Mtab"], N5["RS"], N5["b1mix"]
ZC0 = GR.zc[0]
MSTAR, MSTAR_ERR = 5.43e10, 0.57e10                       # CFG553's census
DS = MSTAR_ERR / MSTAR
S_LIST = [1 - DS, 1 - DS / 2, 1.0, 1 + DS / 2, 1 + DS]
S_LAB = ["s-", "s-/2", "s1", "s+/2", "s+"]
FOOTS = ("canonical", "alt")
FLOOR, NORM = 0.02, 0.03
KGRID = np.round(np.arange(0.300, 0.800 + 1e-9, 0.0025), 4)
MIX = {lab: b1mix(s)[0] for s, lab in zip(S_LIST, S_LAB)}


def a0_of(kappa, foot):
    return A0[foot] * ((kappa / 0.5) ** 2 if MUT == "1" else kappa / 0.5)


def vc_rmv(mix, a0, R):
    """CFG553 Pred(kind RMv).vc, with a0 given."""
    R = np.asarray(R, float)
    g = np.abs(mix.gNplane)
    Mc = RS * (RS * nu_mono(g / a0) * g) / G - mix.Menc
    z = np.full_like(R, ZC0)
    dR = sum(c * b.m.gRz(R, z)[0] for b, c in mix.parts)
    r = np.sqrt(R ** 2 + z ** 2)
    gR = dR + G * Mtab(Mc, r) / r ** 2 * R / r
    return np.sqrt(np.maximum(R * gR, 0))


def chi2(V, stat, M, norm=NORM):
    u = (0.0 if MUT == "2" else norm) * V
    C = np.diag(stat ** 2 + (FLOOR * M) ** 2) + np.outer(u, u)
    r = V - M
    return float(r @ np.linalg.solve(C, r))


def interval(k, c, d):
    m = c <= c.min() + d
    lo, hi = k[m].min(), k[m].max()
    return [float(lo), float(hi), bool(lo <= KGRID[0]), bool(hi >= KGRID[-1])]


def scan_curve(R, V, stat):
    out = {}
    for foot in FOOTS:
        rows = {}
        for lab, mix in MIX.items():
            c = np.array([chi2(V, stat, vc_rmv(mix, a0_of(k, foot), R)) for k in KGRID])
            i = int(np.argmin(c))
            rows[lab] = dict(kappa_best=float(KGRID[i]), chi2_min=float(c[i]), chi2_at_half=float(c[np.argmin(abs(KGRID - 0.5))]),
                             ci68=interval(KGRID, c, 1.0), ci95=interval(KGRID, c, 4.0))
        lo = min(r["ci68"][0] for r in rows.values()); hi = max(r["ci68"][1] for r in rows.values())
        out[foot] = dict(variants=rows, envelope68=[lo, hi],
                         half_inside=bool(lo <= 0.5 <= hi), record_0551_inside=bool(lo <= 0.551 <= hi))
    return out


def load_meas(path):
    A = json.load(open(path)); c = A["curve"]
    R = np.array(c["R"]) * 8.122 / float(A.get("R0_kpc", 8.178))       # as mwb1_score.score_curve
    V = np.array(c["V"]); st = np.array(c["sigma_stat"])
    keep = (R >= 5.0) & (R <= 27.0)                                    # CFG553's P2 grid, as MWB1 drops outside it
    return R[keep], V[keep], st[keep], int((~keep).sum())


def checks():
    ok = []
    P = json.load(open(os.path.join(CFG, "CFG553_sealed_gaia_dr4_predictions", "cfg553_predictions.json")))
    R2 = np.arange(5.0, 27.0 + 1e-9, 1.0)
    for foot in FOOTS:
        sealed = np.array(P["predictions"][foot]["RMv"]["B1_s1"]["P2"]["Vc"])
        mine = vc_rmv(MIX["s1"], a0_of(0.5, foot), R2)
        dev = float(np.max(np.abs(mine / sealed - 1)))
        ok.append(dev < 1e-6); print(("PASS" if ok[-1] else "FAIL") + f" K1 [{foot}] kappa 1/2 B1_s1 RM-v vs CFG553 sealed P2 V_c: max rel dev {dev:.2e} (< 1e-6)")
    # K2: planted truth kappa = 0.60 on B1_s1 with SB1-like errors (the DR3 measurement file's sigma_stat, no noise)
    A = json.load(open(os.path.join(ROOT, "closure_2026_12_01/SMF1_sb1_mwb1_measurement_file/rehearsal_dr3/sb1_dr3_mwb1.json")))
    R = np.array(A["curve"]["R"]) * 8.122 / float(A.get("R0_kpc", 8.178)); st = np.array(A["curve"]["sigma_stat"])
    keep = (R >= 5.0) & (R <= 27.0); R, st = R[keep], st[keep]
    for foot in FOOTS:
        Vt = vc_rmv(MIX["s1"], A0[foot] * 0.60 / 0.5, R)                # truth built with the linear law, independent of MUT
        c = np.array([chi2(Vt, st, vc_rmv(MIX["s1"], a0_of(k, foot), R)) for k in KGRID])
        kb = float(KGRID[np.argmin(c)])
        ok.append(abs(kb - 0.60) <= 0.005); print(("PASS" if ok[-1] else "FAIL") + f" K2 [{foot}] planted kappa 0.60 recovered {kb:.4f} (within 0.005)")
    print(f"{sum(ok)}/{len(ok)} checks pass" + (f" (KAP1_MUTATE={MUT})" if MUT != "0" else ""))
    return 0 if all(ok) else 1


def main():
    a = sys.argv[1:]
    if "--checks" in a:
        return checks()
    path = a[a.index("--scan") + 1]; tag = a[a.index("--tag") + 1] if "--tag" in a else os.path.basename(path)
    R, V, st, dropped = load_meas(path)
    print(f"KDR4 scan: {tag}; N {len(R)} bins (dropped outside the P2 grid {dropped}); kappa grid {KGRID[0]}-{KGRID[-1]} step 0.0025"
          + (f"; KAP1_MUTATE={MUT}" if MUT != "0" else ""))
    print("A measurement after the data, not a prediction. kappa = 1/2 FITTED; footings never pooled; self-built curve only.")
    res = scan_curve(R, V, st)
    for foot in FOOTS:
        r = res[foot]
        for lab, v in r["variants"].items():
            print(f"  [{foot}] B1_{lab:<5} kappa_best {v['kappa_best']:.4f}  chi2_min {v['chi2_min']:.2f} (at 1/2: {v['chi2_at_half']:.2f})  "
                  f"68% [{v['ci68'][0]:.4f}, {v['ci68'][1]:.4f}]{' open' if v['ci68'][2] or v['ci68'][3] else ''}  95% [{v['ci95'][0]:.4f}, {v['ci95'][1]:.4f}]")
        print(f"  [{foot}] B1 envelope (68%): [{r['envelope68'][0]:.4f}, {r['envelope68'][1]:.4f}]; kappa = 1/2 "
              f"{'inside' if r['half_inside'] else 'OUTSIDE'}; record 0.551 {'inside' if r['record_0551_inside'] else 'OUTSIDE'}")
    out = os.path.join(HERE, f"kdr4_{tag}" + (f"_MUTATE{MUT}" if MUT != "0" else "") + ".json")
    json.dump(dict(tag=tag, file=os.path.relpath(path, ROOT), mutate=MUT, result=res), open(out, "w"), indent=1)
    return 0


if __name__ == "__main__":
    sys.exit(main())
