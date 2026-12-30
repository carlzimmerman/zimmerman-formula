import json, math
import sympy as sp

M, a, R, r = sp.symbols("M a R r", positive=True)
# Correct thin-shell projected density (standard geometry):
sig_ok = M / (2 * sp.pi * a * sp.sqrt(a**2 - R**2))
encl_claim = M * (1 - sp.sqrt(a**2 - R**2) / a)
# derivative of enclosed wrt R must equal Sigma*2*pi*R for 0<R<a
d = sp.simplify(sp.diff(encl_claim, R) - sig_ok * 2 * sp.pi * R)
# boundary values
v0 = sp.simplify(encl_claim.subs(R, 0))
va = sp.simplify(encl_claim.subs(R, a))
# printed FALSIFIERS formula
sig_bad = M / (2 * sp.pi * sp.sqrt(a**2 - R**2))
# total projected mass of the printed formula over the disk
tot_bad = sp.simplify(sp.integrate(sig_bad * 2 * sp.pi * r, (r, 0, a)))
# total of correct formula
tot_ok = sp.simplify(sp.integrate(sig_ok * 2 * sp.pi * r, (r, 0, a)))
out = {
  "correct_sigma": str(sig_ok),
  "correct_enclosed": str(encl_claim),
  "derivative_check_zero": str(d),
  "enclosed_at_0": str(v0),
  "enclosed_at_a": str(va),
  "correct_central": str(sp.simplify(sig_ok.subs(R, 0))),
  "printed_sigma": str(sig_bad),
  "printed_central": str(sp.simplify(sig_bad.subs(R, 0))),
  "printed_total_projected_mass": str(tot_bad),
  "correct_total_projected_mass": str(tot_ok),
  "dims": {"correct": "M/L^2", "printed": "M/L; missing a in denominator"},
  "verify_N8": "sigma_center=M/(2*pi*a^2) and sigma_two_layers=2*M/(4*pi*a^2) are the SAME expression; N8 compares a number with itself and never evaluates the printed Sigma(R)"
}
# numeric sanity at a=2, M=1, R=1
av, Rv, Mv = 2.0, 1.0, 1.0
N = 200000
s = 0.0
for i in range(N):
    rv = (i + 0.5) * Rv / N
    s += (Mv / (2 * math.pi * av * math.sqrt(av*av - rv*rv))) * 2 * math.pi * rv * (Rv / N)
out["numeric_enclosed_correct_a2_R1"] = s
out["analytic_enclosed_a2_R1"] = Mv * (1 - math.sqrt(av*av - Rv*Rv) / av)
out["printed_total_a2"] = Mv * av
print(json.dumps(out, indent=2))
open("doc_checks.json", "w").write(json.dumps(out, indent=2) + "\n")
