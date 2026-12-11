"""V4K1 item 4: the proposal's numbers re-derived in SI from its own definitions (separate script, no shared code).

Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word. kappa = 1/2, 5.41 and L* FITTED.
Background: KD1 footing (omega_b, omega_d, h); radiation T_CMB 2.7255 K, N_eff 3.046. rho_* = 10 rhobar_c0,
q_max = 1e-5, eps = 2e-3 (the proposal's). Word per number: REPRODUCED (within 3 %) / DIFFERS.
"""
import json, math
from pathlib import Path
HERE = Path(__file__).resolve().parent; REPO = HERE.parents[1]
G = 6.67430e-11; c = 2.99792458e8; Mpc = 3.0856775814913673e22
KD1 = json.load(open(REPO / "closure_2026_11_06/KD1_unpinned_kq_dust/kd1.json"))["footings"]
A0 = {"canonical": 9.3603e-11, "alt": 1.1312e-10}
L = []
def say(s): print(s); L.append(s)
def word(got, claim): return "REPRODUCED" if abs(got / claim - 1) <= 0.03 else f"DIFFERS ({got / claim - 1:+.1%})"
say("# V4K1 v4k1_si.py. Carl's decision (2026-12-10). Information only; adopts nothing; changes no gate word.")
qm, eps, rs_over = 1e-5, 2e-3, 10.0
for f in ("canonical", "alt"):
    s = KD1[f]["setting"]; h = s["h"]; H0 = 100 * h * 1e3 / Mpc
    rcrit = 3 * H0 ** 2 / (8 * math.pi * G); Om = (s["omega_b"] + s["omega_d"]) / h ** 2; Or = 2.469e-5 * (1 + 0.2271 * 3.046) / h ** 2
    OL = 1 - Om - Or; rL = OL * rcrit; rc0 = s["omega_d"] * 3 * (1e5 / Mpc) ** 2 / (8 * math.pi * G)
    say(f"\n[{f}] h {h:.5f}, Omega_L {OL:.5f}, rho_L {rL:.4e} kg/m^3, rhobar_c0 {rc0:.4e} kg/m^3")
    a0g = math.sqrt(2 / (3 * math.pi)) * c * math.sqrt(G * rL); a0h = c * H0 * math.sqrt(OL) / (2 * math.pi)
    say(f"a0 = sqrt(2/(3 pi)) c sqrt(G rho_L) = {a0g:.4e} (= c H_L/2pi {a0h:.4e}); claim 8.65e-11 -> {word(a0g, 8.65e-11)}; "
        f"shift vs this footing's a0 {A0[f]:.4e}: {a0g / A0[f] - 1:+.2%} (claim -7.87 %, which is the canonical footing's)")
    say(f"kappa_GHY = sqrt(2/(3 pi)) = {math.sqrt(2 / (3 * math.pi)):.6f} (claim 0.460659) -> {word(math.sqrt(2 / (3 * math.pi)), 0.460659)}")
    rs = rs_over * rc0
    def w_of(z): return rc0 * (1 + z) ** 3 / rs
    def cs(z):
        w = w_of(z); return c * math.sqrt(qm * w / (1 + w * w) ** 1.5)
    def weos(z):
        w = w_of(z); return qm * (1 - 1 / math.sqrt(1 + w * w)) / w
    say(f"BBN: w_eos = P/(rho c^2) at z 1e9 = {weos(1e9):.3e} (claim ~1e-31) -> {word(weos(1e9), 1e-31)}; at z 4e9 (T ~ 1 MeV) {weos(4e9):.2e}")
    say(f"CMB: c_s(z 1100) = {cs(1100) / 1e3:.3e} km/s (claim 7.3e-6) -> {word(cs(1100) / 1e3, 7.3e-6)}; z 1090: {cs(1090) / 1e3:.3e}")
    for z in (4.0, 3.0, 2.0, 0.0):
        mu_p = math.sqrt(4 * math.pi * G * rc0 * (1 + z) ** 3) / cs(z)           # physical, 1/m
        mu_c = mu_p / (1 + z) * Mpc / h                                          # comoving h/Mpc
        kJ = mu_c / math.sqrt(eps)
        extra = f" (claim k_J 41.7 h/Mpc -> {word(kJ, 41.7)})" if z == 4.0 else ""
        say(f"z {z:g}: c_s {cs(z) / 1e3:8.2f} km/s; mu_eff = {mu_c:.3f} h/Mpc comoving (growth halves at k = mu_eff), "
            f"k_J = mu_eff/sqrt(eps) = {kJ:.2f} h/Mpc{extra}")
    say(f"c_s at the z 2 mean = {cs(2) / 1e3:.1f} km/s vs the record's forest cap 13 km/s (plain-fluid translation) -> x{(cs(2) / 13e3) ** 2:.0f} in c_s^2")
    xe = 0.1 / math.sqrt(1 + 0.01)
    say(f"SPARC headroom q_max (1 - s(w_e)), w_e = 0.1: {qm * (1 - xe):.3e} (claim 9.0e-6) -> {word(qm * (1 - xe), 9.0e-6)} "
        f"= ({c * math.sqrt(qm * (1 - xe)) / 1e3:.0f} km/s)^2 of held depth to the wall")
    # rho_P at the record's SPARC wells (DBI1 depths)
    D = {w["well"]: w["D_kms2"] for w in json.load(open(REPO / "closure_2026_12_10/DBI1_saturating_cold_wall/dbi1.json"))["footings"][f]["wells"]}
    for k in ("OSP1 flat curve v 120 km/s", "OSP1 flat curve v 190 km/s", "OSP1 flat curve v 300 km/s"):
        x = xe + D[k] * 1e6 / (c ** 2 * qm); w = x / math.sqrt(1 - x * x) if x < 1 else float("inf")
        say(f"  {k}: depth {D[k]:,.0f} (km/s)^2 -> x {x:.4f}, rho_P = {w * rs_over:.2f} rhobar_c0 (claim quotes 2.16 rhobar_c0)")
    say(f"  the claim's 2.16 rhobar_c0 sits at x = s(0.216) = {0.216 / math.sqrt(1 + 0.216 ** 2):.4f}, a held depth of "
        f"({c * math.sqrt(qm * (0.216 / math.sqrt(1 + 0.216 ** 2) - xe)) / 1e3:.0f} km/s)^2 -> DIFFERS from the v 190 / 300 wells (shallower)")
(HERE / "v4k1_si.out").write_text("\n".join(L) + "\n")
