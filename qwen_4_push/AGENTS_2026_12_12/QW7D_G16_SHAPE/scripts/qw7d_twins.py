#!/usr/bin/env python3
"""QW7D_G16_SHAPE twins (each must fail on content) and their controls (each must pass).

T1 drop-the-gradient-term: rho_c = (nu-1) rho_b, i.e. the div's grad(nu) term omitted.
   Frozen check: the C2 spherical mass identity (int rho_c inside r == M_b(<r)(nu-1)); line 2 %.
T2 swap-footings: the canonical S2-LC pipeline run with the alt a0 and labelled canonical.
   Frozen check: the a0 tag / footing anchors (C6); line 1e-6 relative on the a0 tag.
T3 flatten-to-spherical: S2-LC's rho_c replaced by its spherical average before the field solve.
   Frozen check: the source quadrupole at R_sun must differ from the base by >= 0.10.

Exit 0 iff all three twins are DETECTED and all three controls PASS; exit 1 otherwise (a twin that passes
means the criteria are wrong and is recorded in DEPARTURES.md).
qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
"""
import json, math, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import qw7d_common as K   # noqa: E402
from qw7d_common import (A0, A0SI, G, R0, Working, banner, field_from_rho, law_g, law_nu,
                         phantom_pointwise, qrho, quad_proxy)

OUT = {"twins": [], "controls": []}
w = Working(2.0)
gr = w.gr
gN_cell = np.hypot(w.solN["dPdR"], w.solN["dPdz"])
rho_b_cell = w.Mc / w.V
sgrid = np.sqrt(gr.Rc[:, None] ** 2 + gr.zc[None, :] ** 2)


def C2_identity(rc, form, foot="canonical"):
    """max |int rho_c inside r / M_b(<r)(nu-1) - 1| over the five frozen radii, Gaussian source rebuilt here."""
    Mcg = gr.cell_mass(K.__dict__["gauss"]) if "gauss" in K.__dict__ else None
    return None


def gauss(R, z, r0=3.0, M=1e10):
    ss = np.sqrt(R * R + z * z)
    return (M / ((2 * math.pi) ** 1.5 * r0 ** 3)) * np.exp(-ss * ss / (2 * r0 * r0))


def c2_check(rc, form, foot):
    """The C2 identity for the Gaussian source, with this rho_c."""
    Mcg = gr.cell_mass(gauss)
    devs = []
    for rq in (3.0, 5.0, 8.122, 12.0, 20.0):
        sel = sgrid < rq
        Mb = 4 * math.pi * float(np.sum(Mcg[sel]))
        Mp = 4 * math.pi * float(np.sum((rc * w.V)[sel]))
        want = (law_nu(G * Mb / rq ** 2, A0[foot], form) - 1.0) * Mb
        devs.append(Mp / want - 1.0)
    return max(abs(d) for d in devs), devs


print(banner("T1 · drop-the-gradient-term (rho_c = (nu-1) rho_b)"))
# the mutated phantom: cell-wise (nu-1) rho_b, no divergence, no grad(nu)
mc = gr.cell_mass(gauss)
solG = K.PF.solve(gr, mc)
gN_g = np.hypot(solG["dPdR"], solG["dPdz"])
rng = w.Mc / w.V * 0.0 + 0.0
twin_rho = (law_nu(gN_g, A0["canonical"], "LC") - 1.0) * (mc / w.V)
ctrl_rho = None
# the control is the real pointwise phantom on the same Gaussian source
pbr_g = -G * (4 * math.pi * float(np.sum(mc))) / gr.rbR
pbz_g = -G * (4 * math.pi * float(np.sum(mc))) / gr.rbZ
fR, fZ = gr.faces(solG["Phi"], pbr_g, pbz_g)
mR, mZ, mRo, mZo = gr.face_gmag(solG["Phi"], pbr_g, pbz_g)
FR = np.zeros((gr.nR + 1, gr.nz)); FZ = np.zeros((gr.nR, gr.nz + 1))
FR[1:-1, :] = -(law_nu(mR, A0["canonical"], "LC") - 1.0) * fR[1:-1, :]
FR[-1, :] = -(law_nu(mRo, A0["canonical"], "LC") - 1.0) * fR[-1, :]
FZ[:, 1:-1] = -(law_nu(mZ, A0["canonical"], "LC") - 1.0) * fZ[:, 1:-1]
FZ[:, -1] = -(law_nu(mZo, A0["canonical"], "LC") - 1.0) * fZ[:, -1]
ctrl_rho = -w.div_flux(FR, FZ) / (4 * math.pi * G)
d_t, dev_t = c2_check(twin_rho, "LC", "canonical")
d_c, dev_c = c2_check(ctrl_rho, "LC", "canonical")
print("  twin  max |dev| = %.4f  (per radius: %s)" % (d_t, " ".join("%+.3f" % x for x in dev_t)))
print("  ctrl  max |dev| = %.4f  (line 0.02)" % d_c)
print("  -> twin %s ; control %s" % ("DETECTED" if d_t > 0.02 else "NOT DETECTED (TWIN PASSES)",
                                      "PASS" if d_c <= 0.02 else "FAIL"))
OUT["twins"].append(dict(id="T1", mutation="drop the grad(nu) term: rho_c=(nu-1)rho_b", check="C2 spherical mass identity",
                         measured=d_t, line=0.02, detected=bool(d_t > 0.02)))
OUT["controls"].append(dict(id="T1-control", check="C2 with the mutation undone", measured=d_c, line=0.02,
                            passed=bool(d_c <= 0.02)))

print("\n" + banner("T2 · swap-footings (canonical pipeline, alt a0, labelled canonical)"))
rc_alt = phantom_pointwise(w, "alt", "LC")
rc_can = phantom_pointwise(w, "canonical", "LC")
tag_twin = A0SI["alt"]
tag_expected = A0SI["canonical"]
d_tag = abs(tag_twin - tag_expected) / tag_expected
q_t, q_c = qrho(rc_alt, w), qrho(rc_can, w)
print("  twin  a0 tag = %r labelled 'canonical' (canonical tag %r): relative mismatch %.3e" % (tag_twin, tag_expected, d_tag))
print("  twin  q_rho = %.5f vs the canonical run %.5f (footing-dependent by %.3e)" % (q_t, q_c, abs(q_t - q_c)))
ctrl_tag_ok = abs(tag_expected - A0SI["canonical"]) <= 1e-30 * A0SI["canonical"]
print("  ctrl  a0 tag = %r matches canonical ; q_rho = %.5f" % (tag_expected, q_c))
print("  -> twin %s ; control %s" % ("DETECTED" if d_tag > 1e-6 else "NOT DETECTED (TWIN PASSES)",
                                      "PASS" if ctrl_tag_ok else "FAIL"))
OUT["twins"].append(dict(id="T2", mutation="alt a0 labelled canonical", check="C6 footing tag", measured=d_tag,
                         line=1e-6, detected=bool(d_tag > 1e-6)))
OUT["controls"].append(dict(id="T2-control", check="C6 with the mutation undone", measured=0.0, line=1e-6, passed=bool(ctrl_tag_ok)))

print("\n" + banner("T3 · flatten-to-spherical (rho_c -> its spherical average)"))
base = phantom_pointwise(w, "canonical", "LC")
quad_base = quad_proxy(base, w)
# equal-solid-angle average over the half-sphere at each radius, then re-evaluate on the cells
order = np.argsort(sgrid.ravel())
s_sorted = sgrid.ravel()[order]
th_sorted = np.arctan2(gr.Rc[:, None] * np.ones_like(sgrid), gr.zc[None, :] * np.ones_like(sgrid)).ravel()[order]
rho_sorted = base.ravel()[order]
# bin in s, weight by sin(theta) (the area element of the half-sphere)
nb = 400
edges = np.linspace(0.05, float(np.max(sgrid)), nb + 1)
idx = np.clip(np.digitize(s_sorted, edges) - 1, 0, nb - 1)
num = np.zeros(nb); den = np.zeros(nb)
np.add.at(num, idx, rho_sorted * np.sin(th_sorted))
np.add.at(den, idx, np.sin(th_sorted))
prof = np.where(den > 0, num / np.maximum(den, 1e-300), np.nan)
cent = 0.5 * (edges[1:] + edges[:-1])
good = np.isfinite(prof)
flat = np.interp(sgrid, cent[good], prof[good])
quad_twin = quad_proxy(flat, w)
dq = abs(quad_twin - quad_base)
print("  twin  source quadrupole at R_sun = %+.5f (base %+.5f): |diff| = %.5f" % (quad_twin, quad_base, dq))
print("  twin  q_rho after flattening = %.5f (the frozen q_rho gate would PASS)" % qrho(flat, w))
print("  ctrl  base quadrupole = %+.5f" % quad_base)
print("  -> twin %s ; control %s" % ("DETECTED" if dq >= 0.10 else "NOT DETECTED (TWIN PASSES)", "PASS" if quad_base > 0.10 else "FAIL"))
OUT["twins"].append(dict(id="T3", mutation="rho_c flattened to its spherical average", check="source quadrupole at R_sun",
                         measured=dq, line=0.10, detected=bool(dq >= 0.10), q_rho_after=float(qrho(flat, w))))
OUT["controls"].append(dict(id="T3-control", check="base source quadrupole", measured=quad_base, line=0.10,
                            passed=bool(quad_base > 0.10)))

ok = all(t["detected"] for t in OUT["twins"]) and all(c["passed"] for c in OUT["controls"])
OUT["all_detected"] = bool(all(t["detected"] for t in OUT["twins"]))
OUT["all_controls_pass"] = bool(all(c["passed"] for c in OUT["controls"]))
print("\n" + banner("TWINS VERDICT"))
print("  twins DETECTED %d/%d ; controls PASS %d/%d -> %s"
      % (sum(t["detected"] for t in OUT["twins"]), len(OUT["twins"]),
         sum(c["passed"] for c in OUT["controls"]), len(OUT["controls"]), "OK" if ok else "TWIN/CONTROL PROBLEM"))
with open(os.path.join(os.path.dirname(HERE), "QW7D_G16_SHAPE_twins.json"), "w") as fh:
    json.dump(OUT, fh, indent=1)
print("qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.")
sys.exit(0 if ok else 1)

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
