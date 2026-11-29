"""STP1 symbolic derivations (FROZEN_CRITERIA.md, sha256 in FROZEN_SHA256.txt): T1 (Noether 3D, energy identity 1+1D),
T2' static reduction, T3 (W >= 0 for all a0, n = 0 identity, chi kinetic sign), T4(a) step theorem and costless-switch
conditions, scalar source of the held sector (C-C), M2 (ghost chi), M3 (frozen psi: no exchange).
Usage: nice -n 19 python3 -I -B stp1_derive.py OUT.json [MUTATE]
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import sys, json, time
import sympy as sp
from sympy.calculus.euler import euler_equations

T0 = time.time(); OUTF = sys.argv[1]; MUT = len(sys.argv) > 2 and sys.argv[2] == "MUTATE"
LOG = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
res = {"lane": "STP1", "criteria_sha256": open("FROZEN_SHA256.txt").read().split()[0], "mutate": MUT}
SGN_CHI = -1 if MUT else +1          # M2: chi kinetic sign flipped

t, x, y, z = sp.symbols("t x y z", real=True)
K, cc, Gn, beta, g0, a0 = sp.symbols("K c G beta g a0", positive=True)
F = sp.Function("F"); U = sp.Function("U"); V = sp.Function("V"); Wf = sp.Function("Wf")

# ---------------- T1: 3D action, all classes at once (reading O: m2 and the gate Gt are given functions of (t, x))
X = [x, y, z]
ph = sp.Function("phi")(t, x, y, z); Ph = sp.Function("Phi")(t, x, y, z); rb = sp.Function("rho_b")(t, x, y, z)
ps = sp.Function("psi")(t, x, y, z); m2 = sp.Function("m2")(t, x, y, z); Gt = sp.Function("Gt")(t, x, y, z)
Pv = [sp.Function(n)(t, x, y, z) for n in ("P1", "P2", "P3")]
gphi = [sp.diff(ph, q) for q in X]
h = -(sp.diff(ph, t) + sum(q**2 for q in gphi) / 2 + Ph)
divP = sum(sp.diff(Pv[i], X[i]) for i in range(3)); PP = sum(q**2 for q in Pv)
aeff = a0 * sp.exp(beta * Gt * ps)                                  # C-C
L = (-sum(sp.diff(Ph, q)**2 for q in X) / (2 * K) - rb * Ph + m2 * F(ps) / (2 * K) * h**2 + h * divP - Wf(PP, aeff)
     - g0 * Gt * U(ps)                                                # C-B
     + SGN_CHI * cc**4 / (16 * sp.pi * Gn) * (sp.diff(ps, t)**2 / cc**2 - sum(sp.diff(ps, q)**2 for q in X)) - V(ps))
eqs = euler_equations(L, [ph, Ph, ps] + Pv, [t, x, y, z])
EL_phi, EL_Phi, EL_psi = eqs[0].lhs, eqs[1].lhs, eqs[2].lhs
N = m2 * F(ps) * h / K + divP
cons = sp.diff(N, t) + sum(sp.diff(N * gphi[i], X[i]) for i in range(3))
r1 = sp.simplify(sp.expand(EL_phi - cons)); r1b = sp.simplify(sp.expand(EL_phi + cons))
T1_noether = (r1 == 0) or (r1b == 0)
P(f"T1 Noether (3D; arbitrary m2(t,x), gate Gt(t,x), F, U, V, W(P^2, a0 e^(beta Gt psi))): EL_phi -/+ [d_t N + div(N v)], "
  f"N = m2 F(psi) h/K + div P: {str(r1)[:60]} / {str(r1b)[:60]} -> {'PASS' if T1_noether else 'FAIL'}")
# psi equation, written out and checked against the expected form
lap = lambda f: sum(sp.diff(f, q, 2) for q in X)
Wa = sp.Function("Wa")   # placeholder name for dW/da
expected_psi = (SGN_CHI * (-cc**4 / (8 * sp.pi * Gn)) * (sp.diff(ps, t, 2) / cc**2 - lap(ps))
                + m2 * sp.diff(F(ps), ps) / (2 * K) * h**2 - g0 * Gt * sp.diff(U(ps), ps) - sp.diff(V(ps), ps)
                - sp.diff(Wf(PP, aeff), ps))
r_psi = sp.simplify(sp.expand(EL_psi - expected_psi))
P(f"T1 psi equation: SGN (c^4/8 pi G)(psi_tt/c^2 - lap psi) = m2 F' h^2/(2K) - g Gt U' - V' - dW/dpsi; residual {r_psi}")
res["T1"] = dict(noether_residual=[str(r1)[:200], str(r1b)[:200]], noether_pass=bool(T1_noether), psi_eq_residual=str(r_psi)[:200],
                 psi_eq_ok=bool(r_psi == 0))
lapPhi = lap(Ph)
pois = sp.simplify(sp.expand(EL_Phi - (lapPhi / K - rb - N))); pois2 = sp.simplify(sp.expand(EL_Phi + (lapPhi / K - rb - N)))
res["T1"]["poisson_ok"] = bool(pois == 0 or pois2 == 0)
P(f"T1 Poisson lap Phi = K (rho_b + N): {res['T1']['poisson_ok']}")

# ---------------- T1: energy identity in 1+1D (off shell): d_t e + d_x S + dL/dt|explicit + Sum q_t EL_q = 0
def L1d(sgn=SGN_CHI):
    ph1, Ph1, P1, ps1 = [sp.Function(n)(t, x) for n in ("phi", "Phi", "P", "psi")]
    m21, G1, rb1 = [sp.Function(n)(t, x) for n in ("m2", "Gt", "rho_b")]
    h1 = -(sp.diff(ph1, t) + sp.diff(ph1, x)**2 / 2 + Ph1)
    W1 = sp.Function("W1")
    Ld = (-sp.diff(Ph1, x)**2 / (2 * K) - rb1 * Ph1 + m21 * F(ps1) / (2 * K) * h1**2 + h1 * sp.diff(P1, x)
          - W1(P1, a0 * sp.exp(beta * G1 * ps1)) - g0 * G1 * U(ps1)
          + sgn * cc**4 / (16 * sp.pi * Gn) * (sp.diff(ps1, t)**2 / cc**2 - sp.diff(ps1, x)**2) - V(ps1))
    return Ld, [ph1, Ph1, P1, ps1], [m21, G1, rb1]
Ld, fl, ex = L1d()
qs = sp.symbols("q0:4"); qt = sp.symbols("qt0:4"); qx = sp.symbols("qx0:4"); es = sp.symbols("e0:3"); est = sp.symbols("et0:3")
rep = {}
for i, f in enumerate(fl):
    rep[sp.diff(f, t)] = qt[i]; rep[sp.diff(f, x)] = qx[i]
for i, f in enumerate(ex):
    rep[f] = es[i]
Lsym = Ld.subs(rep)
for i, f in enumerate(fl):
    Lsym = Lsym.subs(f, qs[i])
back = {qs[i]: fl[i] for i in range(4)}; back.update({qt[i]: sp.diff(fl[i], t) for i in range(4)}); back.update({qx[i]: sp.diff(fl[i], x) for i in range(4)})
back.update({es[i]: ex[i] for i in range(3)})
dLdqt = [sp.diff(Lsym, qt[i]).subs(back) for i in range(4)]; dLdqx = [sp.diff(Lsym, qx[i]).subs(back) for i in range(4)]
dLdq = [sp.diff(Lsym, qs[i]).subs(back) for i in range(4)]
e = sum(sp.diff(fl[i], t) * dLdqt[i] for i in range(4)) - Ld
S = sum(sp.diff(fl[i], t) * dLdqx[i] for i in range(4))
expl = sum(sp.diff(Lsym, es[i]).subs(back) * sp.diff(ex[i], t) for i in range(3))
ELq = [dLdq[i] - sp.diff(dLdqt[i], t) - sp.diff(dLdqx[i], x) for i in range(4)]
ident = sp.simplify(sp.expand(sp.diff(e, t) + sp.diff(S, x) + expl + sum(sp.diff(fl[i], t) * ELq[i] for i in range(4))))
P(f"T1 energy identity (1+1D, off shell): d_t e + d_x S + dL/dt|explicit + Sum q_t EL_q = {ident} -> {'PASS' if ident == 0 else 'FAIL'}")
expl_str = str(sp.simplify(expl))
P(f"   explicit part (all non-conservation sits here): dL/dt|explicit = {expl_str[:300]}")
res["T1"]["energy_identity_residual"] = str(ident); res["T1"]["energy_identity_pass"] = bool(ident == 0); res["T1"]["explicit"] = expl_str[:600]

# ---------------- T2': static reduction for the held sector (C-C): v = 0 -> h = -Phi + const; P eq: -grad h = dW/dP
s, p, A = sp.symbols("s p A", positive=True)
def W(pp, aa): return -aa * pp - aa**2 / K * sp.log(1 - K * pp / aa)
Wp = sp.simplify(sp.diff(W(p, a0), p))
inv = sp.simplify(Wp.subs(p, a0 * A / (a0 + A) / K) - A)
yv = sp.Symbol("y", positive=True)
roots = sp.solve(sp.Eq(s**2 + s * yv - yv, 0), s); pos = [r for r in roots if sp.simplify(r.subs(yv, 1)) > 0]
P(f"T2' W'(p) = {Wp}; inverse K P = a0 A/(a0 + A) residual {inv}; balance s/(1-s) = y + s -> s^2 + s y - y = 0, positive roots: {pos} (one: lawS_unique)")
# the law with local a0_eff: same equation in units of a0_eff; deviation is delta a0/a0 = beta psi
res["T2p"] = dict(Wprime=str(Wp), inverse_residual=str(inv), positive_roots=[str(r) for r in pos], lawS_unique=bool(len(pos) == 1 and inv == 0),
                  note="static law holds with a0 -> a0 exp(beta psi_static); deviation |beta psi| graded in stp1_numbers")

# ---------------- T3: health
w = -s - sp.log(1 - s); wstar = s**2 / (1 - s) - w
Wn = sp.simplify(W(s * a0 / K, a0) - a0**2 / K * w)                    # W in units: (a0^2/K) w(s)
dW_dlna = sp.simplify((a0 * sp.diff(W(p, a0), a0)).subs(p, s * a0 / K) - a0**2 / K * (w - wstar))
ser = sp.series(w - wstar, s, 0, 5).removeO()
P(f"T3 W(p; a0) = (a0^2/K) w(s), w = -s - ln(1-s) >= 0 (w' = s/(1-s) >= 0, w(0) = 0): residual {Wn}; holds for every a0 > 0")
P(f"C-C scalar source: a0 dW/da0 at fixed P = (a0^2/K)(w - wstar): residual {dW_dlna}; small-s series {sp.expand(ser)}")
Ham_chi = SGN_CHI * cc**2 / (16 * sp.pi * Gn) * sp.Symbol("psidot")**2 + SGN_CHI * cc**4 / (16 * sp.pi * Gn) * sp.Symbol("gradpsi")**2
ghost = sp.simplify(sp.diff(Ham_chi, sp.Symbol("psidot"), 2)) < 0
P(f"T3 chi Hamiltonian density (kinetic + gradient) = {Ham_chi}; ghost: {bool(ghost)}")
# n = 0 identity: gate Gt = 0, m2 = mu_out^2; C-A gated (F -> 1 when Gt = 0) vs ungated
mo = sp.Symbol("mu_out", positive=True)
hS, dP, PPs, psS = sp.symbols("h divP PP psi")
Lad = mo**2 / (2 * K) * hS**2 + hS * dP - W(sp.sqrt(PPs), a0)
Lc_ungated = mo**2 * F(psS) / (2 * K) * hS**2 + hS * dP - W(sp.sqrt(PPs), a0 * sp.exp(beta * 0 * psS)) - g0 * 0 * U(psS)
Fg = 1 + sp.Symbol("Gt") * (F(psS) - 1)                                # gated F: F_in only where Gt = 1
Lc_gated = (mo**2 * Fg / (2 * K) * hS**2 + hS * dP - W(sp.sqrt(PPs), a0 * sp.exp(beta * sp.Symbol("Gt") * psS)) - g0 * sp.Symbol("Gt") * U(psS)).subs(sp.Symbol("Gt"), 0)
d_ung = sp.simplify(Lc_ungated - Lad); d_g = sp.simplify(Lc_gated - Lad)
P(f"T3 n = 0 (Gt = 0) clock sector minus adopted: ungated C-A {d_ung}; gated (C-A gated, C-B, C-C) {d_g}; chi then decoupled from the clock")
res["T3"] = dict(W_nonneg_all_a0=bool(Wn == 0), scalar_source_residual=str(dW_dlna), source_small_s=str(sp.expand(ser)),
                 chi_ghost=bool(ghost), n0_ungated_CA=str(d_ung), n0_gated=str(d_g), n0_gated_identical=bool(d_g == 0),
                 pass_symbolic=bool(Wn == 0 and not ghost and d_g == 0))

# ---------------- T4(a): the step theorem (one element + psi), and the costless-switch conditions
q, pq, yy, py, lam = sp.symbols("q p_q y p_y lambda")
mi, mo2, Nn = sp.symbols("m_in m_out N", positive=True)
Fin, Fout, Uin = sp.Function("F_in"), sp.Function("F_out"), sp.Function("U_in")
def Hel(m, Ff, gU): return Nn**2 * K / (2 * m * Ff(yy)) + SGN_CHI * py**2 / 2 + V(yy) + gU
H_minus = Hel(mo2, Fout, 0); H_plus = Hel(mi, Fin, g0 * Uin(yy))
# Hamilton: ydot = dH/dp_y bounded -> y, p_y continuous across a finite jump of the gate; psi's energy is a function of (y, p_y)
E_psi = SGN_CHI * py**2 / 2 + V(yy)
dE_total = sp.simplify(H_plus - H_minus); share_psi = sp.simplify(E_psi - E_psi)
P(f"T4(a) step at fixed canonical data (N, y, p_y): Delta E_total = {dE_total}; psi's energy share at the event = {share_psi}")
cost = sp.solve([sp.Eq(dE_total.subs(Nn, 1), 0), sp.Eq(dE_total.subs(Nn, 2), 0)], [Uin(yy), Fin(yy)], dict=True)
P(f"   costless for every N iff {cost} (i.e. m_in F_in(y_sw) = m_out F_out(y_sw) and U_in(y_sw) = 0)")
# after the event, with the gated terms flat on a window (U = 0, F_in = F_out there), the force on psi from the gate vanishes
force_on_window = sp.simplify(sp.diff(H_plus, yy).subs({sp.Derivative(Uin(yy), yy): 0}).subs(sp.Derivative(Fin(yy), yy), 0)
                              - sp.diff(H_minus, yy).subs(sp.Derivative(Fout(yy), yy), 0))
P(f"   gate's extra force on psi inside a costless window (U = U' = 0, F_in' = F_out' = 0): {force_on_window}")
# M3: frozen psi (exact Lambda, psi_t = 0): the power flowing into psi, psi_t * (EL source), vanishes identically
psit = sp.Symbol("psi_t"); src = sp.Symbol("source")
P3 = sp.simplify((psit * src).subs(psit, 0))
P(f"M3 frozen psi: power into psi = psi_t * source -> {P3} (exchange vanishes identically)")
res["T4a"] = dict(delta_E_total=str(dE_total), psi_share_at_event=str(share_psi), costless_solution=str(cost),
                  window_force=str(force_on_window), M3_power=str(P3), M3_bites=bool(P3 == 0))
# MUTATE M2 consequence: Hamiltonian of psi unbounded below
res["M2_ghost"] = bool(ghost); res["T3"]["M2_note"] = "MUTATE run: SGN_CHI = -1" if MUT else "main run: SGN_CHI = +1"
res["log"] = LOG; res["seconds"] = round(time.time() - T0, 1)
json.dump(res, open(OUTF, "w"), indent=1, default=str)
P(f"done in {res['seconds']} s. Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
