#!/usr/bin/env python3
"""QW10_G16_VC twins: each mutation must FAIL its frozen check on content; each control runs the same check with the
mutation undone and PASSES.  Exit 1 if any twin is NOT detected (a twin that passes means the criteria are wrong).

T1 floor-as-record      label the band's floor (s = 0.895028) as the record's own baryon normalisation
T2 swapped footings     label the alt-footing R3 V_c(R0) as canonical
T3 spherical-as-effective  read s from the record's SPHERICAL enclosed mass against the sealed EFFECTIVE sequence
T4 kernel-blind         label R3's LQ V_c(R0) as the sealed nu_mono RM-v curve

kappa = 1/2, 5.41 and L* FITTED.  qwen_4_push wave 2026-12-12; footings never pooled; adopts nothing; changes no gate word.
"""
import json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
LANE = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import qw10_common as C  # noqa: E402

LOG = []


def P(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


d = C.load_sealed()
s_list = C.s_axis(d)
w = C.Q.Working(2.0)
Mb_tot = float(w.Mb)
Mb_sph = float(w.Mb_of_s(C.R0))
M_eff = C.m_eff(w, C.R0)
gas_cells = C.Q.PF.rho_gas(w.gr.Rc[:, None], w.gr.zc[None, :])
M_gas = 4 * math.pi * float(np.sum(gas_cells * w.V))
M_stars = Mb_tot - M_gas
Mb1 = d["baryon_variants"]["B1_s1"]["Mb_grid"]
x = np.array([C.recovered_at(d, v, C.R0) for v in C.VAR])
slope = (x[-1] - x[0]) / (s_list[-1] - s_list[0])
s_M1 = (Mb_tot - C.GAS_NOM) / (Mb1 - C.GAS_NOM)
s_M2 = float(np.interp(M_eff, x, s_list))
s_M3p = M_stars / C.CENSUS_STARS
s_M3preg = float(s_list[0] + (Mb_sph - x[0]) / slope)
s_rec = s_M1

vR3 = {}
vplane_mono = {}
for foot in C.FOOTS:
    rho_c, F, aux = C.sph_round_field(w, foot, "LQ")
    vR3[foot] = C.vc_of(F)
    vplane_mono[foot] = C.plane_round_vc(w, foot, "MONO")[0]

band = {foot: C.band_at_s(d, foot, s_rec)[0] for foot in C.FOOTS}
out = dict(s_M1=s_M1, s_M2=s_M2, s_M3p=s_M3p, s_M3_prereg=s_M3preg, s_rec=s_rec,
           V_R3=vR3, V_plane_mono=vplane_mono, band_at_s_rec=band, twins={})

P("=" * 112)
P("QW10_G16_VC TWINS  (s_M1 %.8f | s_M2 %.8f | s_M3' %.8f | s_M3(prereg, trap) %.6f | s_rec %.8f)"
  % (s_M1, s_M2, s_M3p, s_M3preg, s_rec))
P("=" * 112)

results = {}
fails = []


def twin(name, mut, check_name, base_pass, twin_pass, detail):
    det = bool(base_pass) and not bool(twin_pass)
    P("%s  %s: mutation '%s'" % (name, "DETECTED" if det else "NOT DETECTED", mut))
    P("    check %s | control(base) -> %s ; twin -> %s ; %s"
      % (check_name, "PASS" if base_pass else "FAIL", "PASS" if twin_pass else "FAIL", detail))
    results[name] = dict(mutation=mut, check=check_name, control_pass=bool(base_pass),
                         twin_pass=bool(twin_pass), detected=bool(det), detail=detail)
    if not det:
        fails.append(name)


# T1: floor-as-record
lab = float(s_list[0])
base = abs(s_rec - s_M1) <= 0.02
tw = abs(lab - s_M1) <= 0.02
twin("T1", "read the band at its floor s = %.8f and label it the record's own normalisation" % lab,
     "|s - s_M1| <= 0.02", base, tw, "base |%.8f - %.8f| = %.6f ; twin |%.8f - %.8f| = %.6f"
     % (s_rec, s_M1, abs(s_rec - s_M1), lab, s_M1, abs(lab - s_M1)))

# T2: swapped footings
a0_used = C.A0_SI["alt"]
a0_tagged = C.A0_SI["canonical"]
a0_used_c, a0_tagged_c = C.A0_SI["canonical"], C.A0_SI["canonical"]
base = abs(a0_used_c / a0_tagged_c - 1.0) <= 1e-12
tw = abs(a0_used / a0_tagged - 1.0) <= 1e-12
twin("T2", "label the alt-footing R3 V_c(R0) = %.6f as canonical (a0 tag canonical)" % vR3["alt"],
     "|a0_used/a0_tagged - 1| <= 1e-12", base, tw,
     "base canonical/canonical ratio 1 ; twin alt %.12e vs tagged canonical %.12e, ratio dev %.4e"
     % (C.A0_SI["alt"], C.A0_SI["canonical"], abs(a0_used / a0_tagged - 1.0)))

# T3: spherical-enclosed-as-effective
base = (s_list[0] - 0.02) <= s_M2 <= (s_list[-1] + 0.02)
tw = (s_list[0] - 0.02) <= s_M3preg <= (s_list[-1] + 0.02)
twin("T3", "read s from the record's SPHERICAL enclosed mass %.6e against the sealed EFFECTIVE sequence" % Mb_sph,
     "s inside the band's own range [%.3f, %.3f]" % (s_list[0] - 0.02, s_list[-1] + 0.02), base, tw,
     "base s_M2 %.8f ; twin s %.6f (the plane/spherical ratio %.4f is geometry, not normalisation)"
     % (s_M2, s_M3preg, M_eff / Mb_sph))

# T4: kernel-blind
rel_base = abs(vplane_mono["canonical"] - band["canonical"]) / band["canonical"]
rel_tw = abs(vR3["canonical"] - band["canonical"]) / band["canonical"]
base = rel_base <= 0.01
tw = rel_tw <= 0.01
twin("T4", "label R3's LQ V_c(R0) = %.4f as the sealed nu_mono RM-v curve" % vR3["canonical"],
     "|V_label - band(s_rec)| <= 1 % of band", base, tw,
     "base plane-field nu_mono %.4f vs band %.4f rel %.2e ; twin %.4f vs band rel %.2e"
     % (vplane_mono["canonical"], band["canonical"], rel_base, vR3["canonical"], rel_tw))

# control files (the same checks with the mutation undone) — recorded for the twins/controls folder
out["twins"] = results
out["all_detected"] = (len(fails) == 0)
with open(os.path.join(LANE, "QW10_G16_VC_twins.json"), "w") as f:
    json.dump(out, f, indent=1, default=float)
open(os.path.join(LANE, "QW10_G16_VC_TWINS.out"), "w").write("\n".join(LOG) + "\n")
P("\nTWINS: %d/4 DETECTED%s" % (4 - len(fails), "" if not fails else "  (NOT DETECTED: %s)" % ",".join(fails)))
P("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(0 if not fails else 1)
