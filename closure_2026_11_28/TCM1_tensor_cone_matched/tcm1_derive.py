#!/usr/bin/env python3
"""TCM1 algebra (FROZEN_CRITERIA.md section 2, items S1-S6; MUTATE MT2 / MT3 algebra in MUTATE mode).
  nice -n 19 python3 -I -B tcm1_derive.py OUT.json [MUTATE]
Cold dark energy is a gravitating field component, never a particle. kappa = 1/2 FITTED; not theory closed. Adopts nothing."""
import sys, json, time
import sympy as sp
T0 = time.time(); OUT = sys.argv[1]; MODE = sys.argv[2] if len(sys.argv) > 2 else "main"
R = dict(lane="TCM1", mode=MODE, items={}); LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
def rec(name, expr, note):
    e = sp.simplify(expr); R["items"][name] = dict(residual=str(e), zero=bool(e == 0), note=note)
    P(f"{name}: residual {e}  [{'0' if e == 0 else 'NONZERO'}]  {note}")
    return e

N, h11, A, B, al, k, w, ell = sp.symbols("N h11 A B alpha k omega ell", positive=True)
t, x = sp.symbols("t x", real=True)

# ---- S1 photon cone of g~ = A^2 g + B n n, g = -N^2 dt^2 + h11 dx^2 (zero shift), n_m = (-N, 0)
g = sp.Matrix([[-N**2, 0], [0, h11]]); n_lo = sp.Matrix([-N, 0])
gt = A**2 * g + B * n_lo * n_lo.T
v = sp.symbols("v", positive=True)          # proper speed in the g / n frame: dx sqrt(h11) = v N dt
null = (sp.Matrix([1, v * N / sp.sqrt(h11)]).T * gt * sp.Matrix([1, v * N / sp.sqrt(h11)]))[0]
cg2 = sp.solve(sp.Eq(null, 0), v)[0] ** 2
rec("S1_photon_cone", cg2 - (1 - B / A**2), "c_gamma^2 = 1 - B/A^2 for any N, h11")

# ---- S2 tensor dispersion: L_T ~ (1+alpha) hdot^2 / N^2 - h'^2 / h11 (plane wave)
disp = (1 + al) * w**2 / N**2 - k**2 / h11
wsol = sp.solve(sp.Eq(disp, 0), w)[0]
cT2 = sp.simplify((wsol / k) ** 2 * h11 / N**2)       # proper speed^2 in the n frame
rec("S2_tensor_speed", cT2 - 1 / (1 + al), "c_T^2 = 1/(1+alpha)")

# ---- S3 the M-c match: alpha = B/(A^2 - B)
alpha_match = B / (A**2 - B)
rec("S3_match_identity", cT2.subs(al, alpha_match) - cg2, "c_T^2 - c_gamma^2 = 0 for symbolic A, B (identity)")
# GW effective metric: lapse^2 N^2 c_T^2, spatial h11 ; g~: lapse^2 N^2 (A^2 - B), spatial A^2 h11 -> same ratio
ratio_gw = N**2 * cT2.subs(al, alpha_match) / h11; ratio_gt = N**2 * (A**2 - B) / (A**2 * h11)
rec("S3b_gw_metric_conformal_to_gtilde", ratio_gw - ratio_gt, "GW cone = photon cone (lapse^2/spatial ratio equal)")

# ---- S4 M-a1: EH on g~ -> tensor cone = g~ light cone (speed 1 in g~ frame), i.e. c_gamma in the g frame
cT2_a1_in_g = (N**2 * (A**2 - B)) / (A**2 * h11) * h11 / N**2   # g~ lapse^2 / g~ spatial, re-expressed per g units
rec("S4a_Ma1_identity", cT2_a1_in_g - cg2, "EH[g~]: tensor cone = photon cone (identity)")
# Newtonian-order 1-D statics: matter frame potential Phit (EH on g~), khronon on g with Phi_g = Phit - ln A + B/2.
Gc = sp.symbols("G", positive=True)
Phit, Pf, rhob, Af, Bf = [sp.Function(nm)(x) for nm in ("Phit", "Pp", "rhob", "Af", "Bf")]
Phig = Phit - sp.log(Af) + Bf / 2
Lag = -Phit.diff(x)**2 / (8 * sp.pi * Gc) - rhob * Phit + Pf * Phig.diff(x)     # P.A term carries the charge
EL = sp.euler_equations(Lag, [Phit], x)[0].lhs
src = sp.simplify(EL)
P("S4b Phit equation:", src)
rec("S4b_source_free_of_A", sp.diff(src, Af) if src.has(Af) else sp.Integer(0), "d(Phit eq)/dA = 0")
rec("S4c_source_free_of_B", sp.diff(src, Bf) if src.has(Bf) else sp.Integer(0), "d(Phit eq)/dB = 0: lensing = rho_b + charge only")
# and the P equation sees Phi_g (shifted by the field part): -d/dP of Lag gives Phi_g'
R["items"]["S4d_P_sees"] = dict(expr=str(sp.diff(Lag, Pf)), note="P is slaved to Phi_g' = Phit' - (ln A)' + B'/2 (khronon frame)")
P("S4d P sees:", sp.diff(Lag, Pf))

# ---- S5 slip of the TeVeS pair: ln A = -Phif, B = -4 Phif (c = 1), first order in eps
eps, Ph, Ps, Phf = sp.symbols("epsilon Phi Psi Phif", real=True)
Aval = sp.exp(-eps * Phf) if MODE != "MUTATE" else sp.Integer(1)       # MT3: A = 1
Bval = -4 * eps * Phf
g00 = (A**2 * (-(1 + 2 * eps * Ph)) + B * (1 + 2 * eps * Ph)).subs({A: Aval, B: Bval})
g11 = (A**2 * (1 - 2 * eps * Ps)).subs({A: Aval})
Phit_ = sp.series(-(g00 + 1) / 2, eps, 0, 2).removeO() / eps
Psit_ = sp.series(-(g11 - 1) / 2, eps, 0, 2).removeO() / eps
Phit_, Psit_ = sp.expand(Phit_), sp.expand(Psit_)
P(f"S5 Phi~ = {Phit_} ; Psi~ = {Psit_}")
if MODE != "MUTATE":
    rec("S5a_dynamics", Phit_ - (Ph + Phf), "Phi~ = Phi_E + Phi_f")
    rec("S5b_slip", (Phit_ - Psit_).subs(Ps, Ph), "Phi~ - Psi~ = 0 (Phi_E = Psi_E)")
    rec("S5c_lensing", ((Phit_ + Psit_) / 2).subs(Ps, Ph) - (Ph + Phf), "lensing potential = Phi_E + Phi_f")
else:
    e = rec("MT3_slip_A1", (Phit_ - Psit_).subs(Ps, Ph), "A = 1: slip must be NONZERO (dynamics 2 Phi_f, lensing Phi_f)")
    R["MT3_bites"] = bool(e != 0)

# ---- S6 keyless double count is cone-independent; static khronon has zero shear
F, L = sp.symbols("F L", real=True)
sol = sp.solve([sp.Eq(F + 0, L), sp.Eq(F + L, L)], [F, L], dict=True)
R["items"]["S6a_keyless"] = dict(solution=str(sol), zero=bool(sol == [{F: 0, L: 0}]), note="F + N = L at N = 0 and N = L forces L = 0 (DEC1 T3); alpha absent")
P("S6a keyless solution:", sol)
hx = sp.Function("hs")(x)       # static spatial metric: no t dependence
Kxx = -sp.diff(hx, t) / (2 * N)
rec("S6b_static_shear", Kxx, "K_ij = 0 for a static khronon: the alpha sigma^2 term does not enter the static Poisson source")

# ---- MT2 (algebra): alpha = B (A ignored)
if MODE == "MUTATE":
    e = rec("MT2_alpha_eq_B", cT2.subs(al, B) - cg2, "must be NONZERO")
    R["MT2_bites"] = bool(e != 0)
    P("MT2 at A = 1:", sp.simplify((cT2.subs(al, B) - cg2).subs(A, 1)))

allz = all(v.get("zero", True) for kk, v in R["items"].items() if not kk.startswith("MT"))
R["all_lemma_residuals_zero"] = bool(allz) if MODE != "MUTATE" else None
R["seconds"] = round(time.time() - T0, 2); R["log"] = LOG
P(f"all lemma residuals zero: {allz}  [{R['seconds']} s]")
json.dump(R, open(OUT, "w"), indent=1)
