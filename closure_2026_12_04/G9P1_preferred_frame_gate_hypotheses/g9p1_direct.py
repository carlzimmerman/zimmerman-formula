#!/usr/bin/env python3
"""G9P1 part C: direct derivation of the preferred-frame PPN alpha1, alpha2 of form B at beta = 0.

Criteria: FROZEN_CRITERIA.md (880b74911f). Linearised about Minkowski, c = 1, signature (-+++), K = 4 pi G.
A point mass moving at constant v (along z) through the khronon's rest frame at infinity; fields stationary in the
source frame; Fourier space. Models: GR (KA0), khronometric R - lam theta^2 + alp a.a (KA1, T2), form B
P.a - K P^2/2 - s (D.P)^2/2 + (mu^2/2K)(Q-1)^2 (KA2 static, T1 moving), twins TW1 (planted shift coupling), TW2.
Run: caffeinate -i nice -n 17 python3 -I -B g9p1_direct.py   (G9P1_MUTATE=1 runs the twins only as the main read)
kappa = 1/2 and 5.41 FITTED; footings never pooled; adopts nothing.
"""
import os, sys, json, time
import sympy as sp

HERE = os.path.dirname(os.path.abspath(__file__))
MUT = os.environ.get("G9P1_MUTATE") == "1"
TAG = "_MUTATE" if MUT else ""
OUT, RES = [], {"lane": "G9P1", "criteria": "880b74911f", "mutate": MUT, "checks": {}}


def say(s=""):
    print(s, flush=True); OUT.append(str(s))


def check(name, ok, detail):
    RES["checks"][name] = dict(ok=bool(ok), detail=str(detail))
    say(f"{name} {'PASS' if ok else 'FAIL'}  {detail}")


t, x, y, z = sp.symbols("t x y z", real=True)
X = (t, x, y, z)
eps = sp.Symbol("epsilon")
G, M = sp.symbols("G M", positive=True)
K = 4 * sp.pi * G
kx, kz, v = sp.symbols("k_x k_z v", real=True)
alp, lam, s, mu, Lst = sp.symbols("alpha lambda s mu L_star", positive=True)
eta = sp.diag(-1, 1, 1, 1)

# ---------------------------------------------------------------- fields
hf = {}
for a in range(4):
    for b in range(a, 4):
        hf[(a, b)] = sp.Function(f"h{a}{b}")(*X)
H = sp.Matrix(4, 4, lambda a, b: hf[(min(a, b), max(a, b))])
chi = sp.Function("chi")(*X)
Pf = [sp.Function(f"P{i}")(*X) for i in (1, 2, 3)]
rho = sp.Function("rho")(*X)
FIELDS = [hf[k] for k in sorted(hf)] + [chi] + Pf


def trunc(e, n=2):
    e = sp.expand(e)
    return sum(e.coeff(eps, j) * eps ** j for j in range(n + 1))


# ---------------------------------------------------------------- metric to O(eps^2)
g = eta + eps * H
ginv = eta - eps * eta * H * eta + eps ** 2 * eta * H * eta * H * eta
ginv = ginv.applyfunc(lambda e: trunc(e))
trh = sum(eta[a, a] * H[a, a] for a in range(4))
HH = sum(eta[a, a] * eta[b, b] * H[a, b] * H[b, a] for a in range(4) for b in range(4))
sqrtg = 1 + eps * trh / 2 + eps ** 2 * (trh ** 2 / 8 - HH / 4)

t0 = time.time()
Gam = [[[trunc(sum(ginv[a, d] * (sp.diff(g[d, b], X[c]) + sp.diff(g[d, c], X[b]) - sp.diff(g[b, c], X[d]))
                   for d in range(4)) / 2) for c in range(4)] for b in range(4)] for a in range(4)]


def ric(m, n):
    e = 0
    for a in range(4):
        e += sp.diff(Gam[a][m][n], X[a]) - sp.diff(Gam[a][m][a], X[n])
        for b in range(4):
            e += Gam[a][a][b] * Gam[b][m][n] - Gam[a][n][b] * Gam[b][m][a]
    return trunc(e)


Ric = sp.Matrix(4, 4, lambda m, n: ric(m, n) if m <= n else 0)
Ric = sp.Matrix(4, 4, lambda m, n: Ric[min(m, n), max(m, n)])
Rs = trunc(sum(ginv[m, n] * Ric[m, n] for m in range(4) for n in range(4)))
L_EH2 = sp.expand(trunc(sqrtg * Rs)).coeff(eps, 2)
say(f"EH quadratic Lagrangian computed from sqrt(-g) R ({time.time() - t0:.0f} s, {len(L_EH2.args)} terms)")

# ---------------------------------------------------------------- khronon to O(eps)
phi = t + eps * chi
dphi = [sp.diff(phi, c) for c in X]
Q2 = trunc(-sum(ginv[m, n] * dphi[m] * dphi[n] for m in range(4) for n in range(4)), 1)
Q = trunc(sp.series(sp.sqrt(Q2), eps, 0, 2).removeO(), 1)
u_lo = [trunc(sp.series(-dphi[m] / sp.sqrt(Q2), eps, 0, 2).removeO(), 1) for m in range(4)]
u_up = [trunc(sum(ginv[m, n] * u_lo[n] for n in range(4)), 1) for m in range(4)]
Gam1 = [[[trunc(Gam[a][b][c], 1) for c in range(4)] for b in range(4)] for a in range(4)]
Du = [[trunc(sp.diff(u_lo[m], X[n]) - sum(Gam1[l][n][m] * u_lo[l] for l in range(4)), 1)
       for m in range(4)] for n in range(4)]                       # Du[n][m] = nabla_n u_m
acc = [sp.expand(trunc(sum(u_up[n] * Du[n][m] for n in range(4)), 1)).coeff(eps, 1) for m in range(4)]
theta = sp.expand(trunc(sum(ginv[n, m] * Du[n][m] for n in range(4) for m in range(4)), 1)).coeff(eps, 1)
Qm1 = sp.expand(Q - 1).coeff(eps, 1)
say(f"khronon: a_i = {[sp.simplify(acc[i]) for i in range(4)]}")
say(f"khronon: theta = {sp.simplify(theta)} ;  Q - 1 = {sp.simplify(Qm1)}")
RES["khronon_linear"] = dict(a=[str(sp.simplify(e)) for e in acc], theta=str(sp.simplify(theta)), Qm1=str(Qm1))
aa = sum(eta[m, m] * acc[m] ** 2 for m in range(4))
divP = sum(sp.diff(Pf[i], X[i + 1]) for i in range(3))
Pa = sum(Pf[i] * acc[i + 1] for i in range(3))
P2 = sum(p ** 2 for p in Pf)


def L_matter(vel):
    U4 = [1, 0, 0, vel]
    return sum(H[m, n] * rho * U4[m] * U4[n] for m in range(4) for n in range(4)) / 2


def model_L(name, vel):
    L = L_EH2 / (4 * K) + L_matter(vel)
    if name == "GR":
        pass
    elif name == "KHR":
        L += (-lam * theta ** 2 + alp * aa) / (4 * K)
    elif name == "KHR0":
        L += alp * aa / (4 * K)
    elif name == "FORMB":
        L += Pa - K * P2 / 2 - s * divP ** 2 / 2 + 2 * mu ** 2 * Qm1 ** 2 / (4 * K)
    elif name == "FORMB_TW1":   # planted shift coupling P_i d_t h_0i
        L += Pa - K * P2 / 2 - s * divP ** 2 / 2 + 2 * mu ** 2 * Qm1 ** 2 / (4 * K) \
            + sum(Pf[i] * sp.diff(hf[(0, i + 1)], t) for i in range(3))
    elif name == "FORMB_BETA":  # C1 term beta theta^2 at linear order (lambda_BPS = beta)
        L += Pa - K * P2 / 2 - s * divP ** 2 / 2 - lam * theta ** 2 / (4 * K)
    return sp.expand(L)


E = sp.exp(sp.I * (kx * x + kz * z - kz * v * t))
amp = {f: sp.Symbol("A_" + str(f.func)) for f in FIELDS}
k2 = kx ** 2 + kz ** 2


def fourier_eqs(L, vel_sub):
    eqs = []
    for f in FIELDS:
        if not L.has(f):
            eqs.append(None)            # field absent from this model: its amplitude is set to 0 below
            continue
        el = sp.euler_equations(L, [f], X)[0].lhs
        eqs.append(el)
    subs = {f: amp[f] * E for f in FIELDS}
    subs[rho] = M * E
    out = []
    for f, el in zip(FIELDS, eqs):
        if el is None:
            out.append(amp[f]); continue
        e = el.subs(subs).doit()
        e = sp.expand(e.subs({t: 0, x: 0, y: 0, z: 0}))      # linear in E: dividing by E = evaluating at 0
        out.append(sp.expand(e.subs(v, vel_sub)) if vel_sub is not None else sp.expand(e))
    return out


def gauge_eqs():
    A = amp
    hij = lambda i, j: A[hf[(min(i, j), max(i, j))]]
    kv = [0, kx, 0, kz]
    tr = hij(1, 1) + hij(2, 2) + hij(3, 3)
    gs = [sum(kv[j] * hij(i, j) for j in (1, 2, 3)) - kv[i] * tr / 3 for i in (1, 2, 3)]
    gs.append(sum(kv[i] * A[hf[(0, i)]] for i in (1, 2, 3)))
    return gs


def solve_model(name, static=False):
    t1 = time.time()
    L = model_L(name, 0 if static else v)
    eqs = fourier_eqs(L, 0 if static else None)
    unknowns = [amp[f] for f in FIELDS]
    sys_ = [e for e in eqs + gauge_eqs() if e != 0]
    if static:   # chi drops out (only chi-dot and grad chi enter at v = 0, both with zero frequency): fix it
        sys_.append(amp[chi])
    sol = sp.solve(sys_, unknowns, dict=True)
    say(f"[{name}{' static' if static else ''}] solved in {time.time() - t1:.0f} s; solutions: {len(sol)}")
    return sol, eqs


def ppn_read(sol, name):
    S = sol[0]
    h00 = sp.simplify(S[amp[hf[(0, 0)]]])
    h0x = sp.simplify(S[amp[hf[(0, 1)]]])
    h0z = sp.simplify(S[amp[hf[(0, 3)]]])
    hxx = sp.simplify(S[amp[hf[(1, 1)]]])
    h00_0 = sp.simplify(h00.subs(v, 0))
    GN = sp.simplify(h00_0 * k2 / (8 * sp.pi * M))            # h00 = 2U, U~ = 4 pi G_N M/k^2
    gam = sp.simplify(hxx.subs(v, 0) / h00_0)                 # h_ij = 2 gamma U
    c2 = sp.simplify(sp.diff(h00, v, 2).subs(v, 0) / 2)       # O(v^2) part of h00
    # c2 = (c1 k^2 + c2k kz^2)/k^4 expected; extract kz^2/k^4 part by evaluating at two directions
    c2n = sp.simplify(c2 * k2 ** 2)
    C2k = sp.simplify((c2n.subs(kx, 0) - c2n.subs({kx: kz, kz: 0}, simultaneous=True)) / kz ** 2)
    # PPN gauge: xi0 = i c v kz/k^4 shifts h00 by -2 c v^2 kz^2/k^4 and h0j by c v k_j kz/k^4
    cxi = C2k / 2
    h0x_p = sp.simplify(sp.diff(h0x, v).subs(v, 0) + cxi * kx * kz / k2 ** 2)
    h0z_p = sp.simplify(sp.diff(h0z, v).subs(v, 0) + cxi * kz * kz / k2 ** 2)
    N = 4 * sp.pi * GN * M
    b = sp.simplify(h0x_p * k2 ** 2 / (kx * kz * N))
    a = sp.simplify((h0z_p - b * N * kz ** 2 / k2 ** 2) * k2 / N)
    a1 = sp.simplify(-2 * a - 4 - 4 * gam)
    a2 = sp.simplify(b - 1)
    res = dict(G_N=GN, gamma=gam, a=a, b=b, alpha1=a1, alpha2=a2,
               h00_v2_dir=sp.simplify(c2n), residual_h00_shape=None)
    # shape check: after the gauge step, the O(v^2) h00 must be isotropic c/k^2 (PPN Phi_1 form)
    c2p = sp.simplify(c2n - 2 * cxi * kz ** 2)
    res["h00_v2_after_gauge_times_k4"] = sp.simplify(c2p)
    for kk in ("G_N", "gamma", "a", "b", "alpha1", "alpha2"):
        say(f"  [{name}] {kk} = {res[kk]}")
    return res


report = {}
if not MUT:
    # KA0 GR
    sol, _ = solve_model("GR")
    r0 = ppn_read(sol, "GR")
    check("KA0", sp.simplify(r0["G_N"] - G) == 0 and r0["gamma"] == 1 and sp.simplify(r0["a"] + 4) == 0
          and sp.simplify(r0["b"] - 1) == 0, f"G_N={r0['G_N']} gamma={r0['gamma']} a={r0['a']} b={r0['b']}")
    report["KA0"] = {k: str(vv) for k, vv in r0.items()}
    # KA1 khronometric
    sol, _ = solve_model("KHR")
    r1 = ppn_read(sol, "KHR")
    a2_lit = alp * (alp * (1 + 2 * lam) - lam) / (lam * (2 - alp))
    d1 = sp.simplify(r1["alpha1"] + 4 * alp)
    d2 = sp.simplify(r1["alpha2"] - a2_lit)
    dG = sp.simplify(r1["G_N"] - G / (1 - alp / 2))
    check("KA1", d1 == 0 and d2 == 0 and dG == 0 and sp.simplify(r1["gamma"] - 1) == 0,
          f"alpha1+4alpha={d1}; alpha2-lit={d2}; G_N-G/(1-alpha/2)={dG}; gamma={r1['gamma']}")
    report["KA1"] = {k: str(vv) for k, vv in r1.items()}
    # TW2: planted sign flip in the literature alpha2 numerator must not match
    a2_tw = alp * (alp * (1 + 2 * lam) + lam) / (lam * (2 - alp))
    check("TW2_bites", sp.simplify(r1["alpha2"] - a2_tw) != 0, f"alpha2 - planted = {sp.simplify(r1['alpha2'] - a2_tw)}")
    # KA2 form B static, raw stiffness, mu = 0
    solS, _ = solve_model("FORMB", static=True)
    SS = solS[0]
    h00s = sp.simplify(SS[amp[hf[(0, 0)]]].subs({s: K * Lst ** 2 / 2, mu: 0}))
    hxxs = sp.simplify(SS[amp[hf[(1, 1)]]].subs({s: K * Lst ** 2 / 2, mu: 0}))
    target = 2 * (4 * sp.pi * G * M / k2 + 8 * sp.pi * G * M / (Lst ** 2 * k2 ** 2))
    dS = sp.simplify(h00s - target)
    dPsi = sp.simplify(hxxs - h00s)
    # FT of r is -8 pi/k^4: Phi = -GM/r + (GM/L*^2) r -> Phi~ = -4piGM/k^2 - 8piGM/(L*^2 k^4); h00 = -2 Phi
    check("KA2", dS == 0 and dPsi == 0, f"h00 - record hedgehog = {dS}; h_xx - h00 (Phi - Psi) = {dPsi}")
    report["KA2"] = dict(h00=str(h00s), hxx=str(hxxs))
    # T1 form B moving
    sol, eqsB = solve_model("FORMB")
    rB = ppn_read(sol, "FORMB")
    SB = sol[0]
    Pamps = [sp.simplify(SB[amp[p]]) for p in Pf]
    say(f"  [FORMB] P amplitudes: {Pamps}; chi amplitude: {sp.simplify(SB[amp[chi]])}")
    T1_ok = (sp.simplify(rB["alpha1"]) == 0 and sp.simplify(rB["alpha2"]) == 0 and sp.simplify(rB["gamma"] - 1) == 0
             and sp.simplify(rB["G_N"] - G) == 0 and all(p == 0 for p in Pamps))
    check("T1_solved_exact", T1_ok, f"alpha1={rB['alpha1']} alpha2={rB['alpha2']} gamma={rB['gamma']} G_N={rB['G_N']} P={Pamps}")
    report["T1"] = {k: str(vv) for k, vv in rB.items()}
    report["T1"]["P"] = [str(p) for p in Pamps]
    report["T1"]["chi"] = str(sp.simplify(SB[amp[chi]]))
    # full metric equals GR's at every k and v (not only the PPN read)
    solG, _ = solve_model("GR")
    md = [sp.simplify(SB[amp[hf[kk]]] - solG[0][amp[hf[kk]]]) for kk in sorted(hf)]
    check("T1_metric_equals_GR", all(d == 0 for d in md), f"differences {md}")
    # T2 khronometric at lambda = 0 exactly
    sol, _ = solve_model("KHR0")
    r2 = ppn_read(sol, "KHR0")
    report["T2"] = {k: str(vv) for k, vv in r2.items()}

# TW1 planted shift coupling (runs in both modes; in MUTATE it is the main read)
sol, _ = solve_model("FORMB_TW1")
if len(sol) == 0:
    check("TW1_bites", True, "planted P_i d_t h_0i: the linear system has no solution (the read alpha1 = alpha2 = 0 is not returned)")
    report["TW1"] = "no solution"
else:
    rT = ppn_read(sol, "FORMB_TW1")
    check("TW1_bites", not (sp.simplify(rT["alpha1"]) == 0 and sp.simplify(rT["alpha2"]) == 0),
          f"alpha1={rT['alpha1']} alpha2={rT['alpha2']}")
    report["TW1"] = {k: str(vv) for k, vv in rT.items()}
# TW1b: the C1 term beta theta^2 switched on (beta = lambda > 0): alpha1 must move off 0 and equal X15's -4 eta(k)
sol, _ = solve_model("FORMB_BETA")
rb = ppn_read(sol, "FORMB_BETA")
eta_k = 2 * K / (K + s * k2)          # X15: eta = 2/(1 + L*^2 k^2/2) with s = K L*^2/2
check("TW1b_bites", sp.simplify(rb["alpha1"]) != 0, f"alpha1 = {rb['alpha1']}")
check("T3_alpha1_equals_X15", sp.simplify(rb["alpha1"] + 4 * eta_k) == 0,
      f"alpha1 + 4 eta(k) = {sp.simplify(rb['alpha1'] + 4 * eta_k)} (information row)")
report["TW1b_T3"] = {k: str(vv) for k, vv in rb.items()}

RES["report"] = report
n_ok = sum(1 for c in RES["checks"].values() if c["ok"])
say(f"{n_ok}/{len(RES['checks'])} checks pass")
with open(os.path.join(HERE, f"g9p1_direct{TAG}.json"), "w") as fh:
    json.dump(RES, fh, indent=1, default=str)
with open(os.path.join(HERE, f"g9p1_direct{TAG}.out"), "w") as fh:
    fh.write("\n".join(OUT) + "\n")
sys.exit(0 if n_ok == len(RES["checks"]) else 1)
