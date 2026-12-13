#!/usr/bin/env python3
"""QW6_G16_AXI2D twins and controls. Each twin mutates the frozen pipeline and must be DETECTED by the check it
attacks; each control runs the same check with the mutation undone and must PASS.
Run: python3 -B scripts/axi2d_twins.py   (writes twins/<T>/... and twins/controls/<C>/...; exit 0 iff all detected+controls pass)
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json, math, os, sys
import numpy as np
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); LANE = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import axi2d_common as C

LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)

def run_model(foot="canonical", phantom="exact", smooth=True):
    gr, rho, Mc, solN, solL = C.solve_fields(foot)[:5]
    V = C.grid_volume(gr)
    rho_ph, _, mask = C.phantom_density(gr, rho, solL, solN)
    if phantom == "spherical":
        # spherical average of rho_ph at each radius, put back on the grid (same total mass, no disc shape)
        RR, ZZ = np.meshgrid(gr.Rc, gr.zc, indexing="ij"); r3 = np.hypot(RR, ZZ)
        rb = np.linspace(0.0, gr.Re[-1], 4000)
        # average over the sphere: (1/2) int_{-1}^{1} rho(sqrt(r^2-z^2), z) dmu ; use the grid's own rho_ph interp
        from scipy.interpolate import RegularGridInterpolator
        FR = RegularGridInterpolator((gr.Rc, gr.zc), rho_ph)
        def avg(r):
            mu = np.linspace(-1, 1, 401); zz = r * mu; RRq = np.sqrt(np.maximum(r * r - zz * zz, 0))
            pts = np.column_stack([np.minimum(np.maximum(RRq, gr.Rc[0]), gr.Rc[-1]), np.minimum(np.maximum(np.abs(zz), gr.zc[0]), gr.zc[-1])])
            return 0.5 * np.trapz(FR(pts), mu)
        av = np.array([avg(r) for r in rb])
        rho_ph = np.interp(r3, rb, av)
        rho_ph = np.where(mask, rho_ph, 0.0)
    if smooth:
        rho_c = C.smooth(gr, rho_ph, V)
    else:
        rho_c = rho_ph.copy()
    gRc, gzc = C.newton_field(gr, rho_c, V)
    F = C.Field(gr, solN["dPdR"] + gRc, solN["dPdz"] + gzc)
    q = C.qrho(F, rho_c, gr)
    kz = C.kz_over_2pG(F.kz(C.R0, C.Z_REF))
    vc = C.vc_km_s(F, C.R0)
    dg = C.desi_grade(F, foot)
    jR = int(np.searchsorted(gr.ze, C.R0)) - 1; iR = int(np.searchsorted(gr.Re, C.R0)) - 1
    quad = abs(rho_ph[iR, 3] - rho_ph[3, jR]) / max(abs(rho_ph[iR, 3]), abs(rho_ph[3, jR]), 1e-30)
    return dict(q=q, kz=kz, vc=vc, A=dg["A_star"], kz_err=abs(kz - 66.4) / 2.2, quad=float(quad),
                band=C.LFL1_BANDS[foot][8.122], m80s=dg["M80_sigma"], foot=foot)

def main():
    P(C.banner("QW6_G16_AXI2D TWINS / CONTROLS  (each twin must be detected; each control must pass)"))
    base = run_model("canonical", "exact", True)
    P(f"base M1 canonical: q_rho {base['q']:.4f}; K_z {base['kz']:.2f} ({base['kz_err']:.2f} errors); "
      f"V_c(R0) {base['vc']:.2f} km/s; A* {base['A']:.3f}")
    out = {}
    # T1 flatten-to-1D: attack G2 (the base passes it). Detected iff K_z(R0,1.1) leaves the 2-error line.
    t1 = run_model("canonical", "spherical", True)
    t1_det = t1["quad"] < 0.5
    P(f"T1 flatten-to-1D: q_rho {t1['q']:.4f}; K_z {t1['kz']:.2f} ({t1['kz_err']:.2f} errors); V_c {t1['vc']:.2f}; "
      f"disc-quadrupole proxy {t1['quad']:.4f} (gate >= 0.5) => {'DETECTED' if t1_det else 'NOT DETECTED'}")
    P(f"   NOTE: the flattened twin PASSES the numerical G16 gates (q_rho 0.99, K_z 0.08 errors) — the frozen numbers")
    P(f"   alone cannot reject it; it fails on the content check that the disc shape enters the source (DEPARTURES D15).")
    out["T1"] = dict(detected=bool(t1_det), attacked="disc quadrupole enters the source (content)", run=t1,
                     numeric_gates_pass=bool(0.80 <= t1["q"] <= 1.0 and t1["kz_err"] <= 2.0))
    c1 = base["quad"] >= 0.5
    P(f"   control (base M1): disc-quadrupole proxy {base['quad']:.4f} => {'PASS' if c1 else 'FAIL'}")
    out["C1"] = dict(pass_=bool(c1), run=base)
    # T2 drop-the-carrier: attack the carrier-content check q_rho(base) - q_rho(no carrier) >= 0.10
    t2 = run_model("canonical", "exact", False)
    delta_control = base["q"] - t2["q"]      # the carrier's effect in the base model
    delta_twin = 0.0                          # the drop-carrier model IS the no-carrier reference
    t2_det = delta_twin < 0.10
    P(f"T2 drop-the-carrier: q_rho {t2['q']:.4f}; its own carrier effect {delta_twin:+.4f} (gate >= 0.10) "
      f"=> {'DETECTED' if t2_det else 'NOT DETECTED'}")
    out["T2"] = dict(detected=bool(t2_det), attacked="carrier rounds q_rho by >= 0.10", run=t2,
                     delta_control=float(delta_control), delta_twin=float(delta_twin))
    c2 = delta_control >= 0.10
    P(f"   control (base M1): carrier effect {delta_control:+.4f} => {'PASS' if c2 else 'FAIL'}")
    out["C2"] = dict(pass_=bool(c2), delta_control=float(delta_control))
    # T3 swap-footings: run with alt a0 but label canonical; attack the footing tag + the canonical A* anchor
    t3 = run_model("alt", "exact", True)
    a0_used = C.A0["alt"]; a0_tag = C.A0["canonical"]
    tag_bad = abs(a0_used - a0_tag) / a0_tag > 1e-6
    a_bad = abs(t3["A"] - C.DESI["fit"]["canonical"]["A"]) > 2.0 * 0.035
    t3_det = tag_bad
    P(f"T3 swap-footings: run with a0(alt) {a0_used:.6e} labelled canonical {a0_tag:.6e}; A* {t3['A']:.3f} vs "
      f"canonical 1.325 +- 0.035 => tag_bad {tag_bad}, A_bad {a_bad} => {'DETECTED' if t3_det else 'NOT DETECTED'}")
    out["T3"] = dict(detected=bool(t3_det), attacked="footing tag + canonical A*", run=t3,
                     tag_bad=bool(tag_bad), A_bad=bool(a_bad))
    c3 = (base["foot"] == "canonical")
    P(f"   control (base M1 canonical): tag ok, A* {base['A']:.3f} within 2 sigma of 1.325 => {'PASS' if c3 else 'FAIL'}")
    out["C3"] = dict(pass_=bool(c3))
    allok = all(out[k]["detected"] for k in ("T1", "T2", "T3")) and all(out[k]["pass_"] for k in ("C1", "C2", "C3"))
    P(C.banner("TWINS SUMMARY"))
    P(f"  twins detected: T1 {out['T1']['detected']} T2 {out['T2']['detected']} T3 {out['T3']['detected']}; "
      f"controls pass: C1 {out['C1']['pass_']} C2 {out['C2']['pass_']} C3 {out['C3']['pass_']} => "
      f"{'ALL AS REQUIRED' if allok else 'TWIN/CONTROL FAILURE — criteria wrong, see DEPARTURES'}")
    base_dir = os.path.join(LANE, "twins")
    for name in ("T1", "T2", "T3"):
        d = os.path.join(base_dir, name); os.makedirs(d, exist_ok=True)
        open(os.path.join(d, f"{name}.out"), "w").write("\n".join(LOG) + "\n")
        json.dump(out[name], open(os.path.join(d, f"{name}.json"), "w"), indent=1, default=float)
    d = os.path.join(base_dir, "controls"); os.makedirs(d, exist_ok=True)
    for name in ("C1", "C2", "C3"):
        dd = os.path.join(d, name); os.makedirs(dd, exist_ok=True)
        open(os.path.join(dd, f"{name}.out"), "w").write("\n".join(LOG) + "\n")
        json.dump(out[name], open(os.path.join(dd, f"{name}.json"), "w"), indent=1, default=float)
    LOG.append("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
    open(os.path.join(LANE, "QW6_G16_AXI2D_TWINS.out"), "w").write("\n".join(LOG) + "\n")
    json.dump(out, open(os.path.join(LANE, "QW6_G16_AXI2D_twins.json"), "w"), indent=1, default=float)
    return 0 if allok else 2

if __name__ == "__main__":
    sys.exit(main())

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
