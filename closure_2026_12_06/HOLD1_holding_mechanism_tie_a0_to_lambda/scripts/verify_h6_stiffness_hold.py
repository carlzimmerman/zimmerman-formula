"""HOLD1 H6 (own): dust-stiffness holding of the cold component (the G0 Jeans branch) (FROZEN_CRITERIA.md section 3, H6).

Clock dust as a k-essence of the clock rate Q (c = 1): L = P(Q) = (mu^2/(2K)) (Q - 1)^2; n = P', rho = Q P' - P, p = P.
Known answers: c_s^2 = (Q - 1)/Q (DOF1 / FBC1 C2); Jeans wavenumber K rho / c_s^2 -> mu^2 at Q -> 1 (JCL1 [N39]).
Then: does a0 or the density enter? What mu_K would "holding at the law's scale" need (mu_K = n a0/c^2)?
--mutate plants P = (mu^2/(2K)) (Q - 1)^3: the c_s^2 and Jeans-wavenumber known answers must fail.

kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing.
"""
import sympy as sp
from hold1_common import Checker, C, MPC, A0

ck = Checker("verify_h6_stiffness_hold")
Q, mu, K, a0 = sp.symbols("Q mu K a0", positive=True)
P = (mu ** 2 / (2 * K)) * (Q - 1) ** (3 if ck.mutate else 2)
n = sp.diff(P, Q)
rho = sp.simplify(Q * n - P)
p = P
cs2 = sp.simplify(sp.diff(p, Q) / sp.diff(rho, Q))
ck.check("KA c_s^2 = (Q - 1)/Q (DOF1; FBC1 C2)", sp.simplify(cs2 - (Q - 1) / Q) == 0, f"c_s^2 = {cs2}")
kJ2 = sp.simplify(K * rho / cs2)
ck.say(f"  Jeans k_J^2 = K rho / c_s^2 = {sp.factor(kJ2)}")
ck.check("KA k_J -> mu_K as Q -> 1 (JCL1 [N39]: the Jeans wavenumber is mu_K at any density)",
         sp.limit(kJ2, Q, 1) == mu ** 2)
dens = sp.simplify(sp.diff(kJ2, Q).subs(Q, 1) / mu ** 2)
ck.check("density-free at leading order: d(k_J^2/mu^2)/dQ at Q = 1 is O(1), with Q - 1 ~ K rho_dust/mu^2 << 1",
         dens.is_number and abs(float(dens)) < 10, f"{dens}")
ck.check("BLIND: a0 does not enter the holding (Jeans) condition", a0 not in kJ2.free_symbols)

# holding at the law's scale would need mu_K = n a0 / c^2
mu_P9 = 1e9 / MPC  # per metre
mu_early = 198 / MPC  # FBC1 C4/C5: the early-dust line lies between 198 and 199 per Mpc
for fo in ("canonical", "alt"):
    for nn in (0.5, 1, 2):
        m = nn * A0[fo] / C ** 2
        ck.say(f"  {fo}: n = {nn}: mu_K = {m * MPC:.3e} per Mpc = {m / mu_P9:.2e} x P9 = {m / mu_early:.2e} x the early-dust line")
    ck.check(f"FAILS ({fo}): mu_K = n a0/c^2 (n <= 2) lies below the early-dust line (FBC1 C4/C5, mu >= 198 per Mpc)",
             2 * A0[fo] / C ** 2 < mu_early)
ck.say("  Tying mu_K to a0 trades kappa for I4 = mu_K^2 / Lambda = n^2 kappa^2 / (8 pi) (KDL1 C4); at P9 I4 = 9.6e24.")
ck.finish()
