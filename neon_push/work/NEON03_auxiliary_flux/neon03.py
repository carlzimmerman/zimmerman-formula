#!/usr/bin/env python3
"""NEON03: is OUT1's zero clock-frame energy flux (lemma L2) a property of Eq. A's terms or of a class?
Usage: nice -n 19 python3 -I -B neon03.py OUT.json [--mutate MT2|MT3] > OUT.out
Criteria: CRITERIA.md (sha256 in CRITERIA_SHA256.txt), amendment A1 (pre-data) in AMENDMENTS.md.
Written by Claude (Opus 5.5) on an idea proposed by Gemini's model "Neon"; not Neon's own work.
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 and 5.41 FITTED.

S_k = -n^m h^n_k T_mn, T_mn = -(2/sqrt(-g)) dS/dg^{mn}; the metric is varied at fixed contravariant P^m, P^t = 0.
Part A: OUT1's L2 from PAPER70's printed T^P, T^W, T^Q (local frame); MT2 flips lambda's gamma n.dF' sign.
Part B: full 3+1, exact rational jets at a point: is each term's density blind to the shift N^i?
Part C: spherical reduction (t, r), direct Euler-Lagrange variation on jets: S_r, eps, sigma_rr per term.
Part D: law-face flux of the K-coupled terms in OUT1's twelve cells, both footings, and the coefficient needed.
"""
import os, sys, json, time, random
import sympy as sp
import mpmath as mp

MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
EXITCHK = "--exitcheck" in sys.argv        # amendment A2, POST HOC: Part C on a falling-region configuration (P = 0, A = 0)
OUTJ = sys.argv[1]
HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))
LOG = []
def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)
T0 = time.time()
SHA = open(os.path.join(HERE, "CRITERIA_SHA256.txt")).read().split()[0]
say(f"NEON03; criteria {SHA[:12]}; mutate {MUT}")
OUT = dict(lane="NEON03", criteria_sha256=SHA, mutate=MUT)

# generic coefficients shared by Parts B and C (seeded, fixed)
_cr = random.Random(20261129)
def _rc(): return sp.Rational(_cr.randint(1, 9), _cr.randint(2, 7)) * (1 if _cr.random() < 0.5 else -1)
CO = {k: _rc() for k in ("i1a i1b i1c i1d i1e i1f i1g i1h i2a i2b i2c i2d w2 w3 w4 f2 f3 f6".split())}
KC = sp.Rational(3, 2); GAM = sp.Rational(3, 7); MU = sp.Rational(2, 5)   # K, gamma_L, mu_K (numbers; any values)

def term_lagrangians(b, part):
    """L (scalar, per sqrt(-g)) for every term, from a dict of blocks."""
    Q, A2, P2, PA, Pi = b["Q"], b["A2"], b["P2"], b["PA"], b["Pi"]
    u = KC * sp.sqrt(P2)
    W = CO["w2"] * u**2 + CO["w3"] * u**3 + CO["w4"] * u**4
    F = CO["f2"] * Pi**2 + CO["f3"] * Pi**3 + CO["f6"] * Pi**6
    L = {
        "E1 P.A": PA,
        "E2 -W(K|P|)": -W,
        "E3 -gamma F(Pi)": -GAM * F,
        "E4 dust mu^2(Q-1)^2/2K": MU**2 * (Q - 1)**2 / (2 * KC),
        "I1 f(Q,A^2,P^2,P.A)": (CO["i1a"] * Q * A2 + CO["i1b"] * Q**2 * P2 + CO["i1c"] * A2 * P2 + CO["i1d"] * PA
                                + CO["i1e"] * Q * PA**2 + CO["i1f"] * P2**2 + CO["i1g"] * Q * A2**2 + CO["i1h"] * PA * P2),
        "I2 f(Q,P^2,Pi)": Pi**2 + CO["i2a"] * Q * Pi**3 + CO["i2b"] * P2 * Pi + CO["i2c"] * Pi**4 + CO["i2d"] * Q**2 * Pi * P2,
        "I3 (D_m P_n)(D^m P^n)": b["DP2"],
        "I4 (D_m P_n)(D^n P^m)": b["DPT"],
        "I5 (D_m P^m)^2": b["trDP"]**2,
        "K1 K_mn P^m P^n": b["KPP"],
        "K2 K Pi": b["K"] * Pi,
        "K3 K P^2": b["K"] * P2,
        "K4 K_mn D^m P^n": b["KDP"],
        "K5 K_mn P^m A^n": b["KPA"],
        "K6 K P.A": b["K"] * PA,
        "K7 K^2 P^2": b["K"]**2 * P2,
        "K8 K_mn K^mn P^2": b["KK"] * P2,
        "C1 K^2": b["K"]**2,
        "C2 Q^2 K": Q**2 * b["K"],
        "PC V_m V^m (not auxiliary)": b["V2"],
    }
    if part == "B":
        L["I6 R3 P^2"] = b["R3"] * P2
        L["I7 P^m P^n D_m A_n"] = b["PPDA"]
    return L
GROUP = lambda name: name.split()[0][0] if not name.startswith("PC") else "PC"

# =====================================================================================================================
# Part A
# =====================================================================================================================
def part_A():
    say("\n=== Part A: OUT1's L2 from PAPER70's printed stress tensors (local frame) ===")
    eta = sp.diag(-1, 1, 1, 1); nU = sp.Matrix([1, 0, 0, 0]); nD = eta * nU; h = eta + nD * nD.T
    gam, Fp, F, Kc, Wp, Wv, mu, Qs, lam, divP, Pis = sp.symbols("gamma Fp F K Wp W mu Q lambda divP Pi", real=True)
    p = sp.symbols("P1:4", real=True); l = sp.symbols("l0:4", real=True); d = sp.symbols("d0:4", real=True)
    PU = sp.Matrix([0, *p]); PD = eta * PU; Pabs = sp.sqrt(sum(x**2 for x in p))
    dl = sp.Matrix(l); dF = sp.Matrix(d)
    A = -dl                                                 # A_m = -d_m l = d_m ln N (the writing of PAPER70's lambda)
    PdotA = (PU.T * A)[0]
    calD = dF - Fp * dl                                     # PAPER70: calD_m = d_m Pi_+ - Pi_+ d_m l, Pi_+ read as F'
    sym2 = lambda a, b: a * b.T + b * a.T
    def TP(lmb):                                            # PAPER70 T^P, transcribed from the .tex
        return (eta * PdotA + sym2(PD, dl) + divP * nD * nD.T - lmb * sym2(nD, PD)
                + gam * (-eta * F + Pis * Fp * h + h * (PU.T * calD)[0] - sym2(PD, calD)))
    TW = -eta * Wv + Kc * Wp * PD * PD.T / Pabs
    TQ = eta * mu**2 * (Qs - 1)**2 / (2 * Kc) + (mu**2 / Kc) * Qs * (Qs - 1) * nD * nD.T
    Sk = lambda T: [sp.simplify(-(nU.T * T * h)[0, k]) for k in range(1, 4)]
    lam70 = (1 + gam * Fp) * (-l[0]) + gam * d[0]           # PAPER70 E2: (1 + gamma Pi_+) n.d ln N + gamma n.d Pi_+
    E = A * (1 + gam * Fp) + gam * dF - Kc * Wp * PD / Pabs + lam * nD   # P equation (fixed P_m), lambda free
    nE = sp.simplify((nU.T * E)[0])
    rel = [sp.simplify(s - nE * PD[k + 1]) for k, s in enumerate(Sk(TP(lam)))]
    lam_use = lam70 if MUT != "MT2" else (1 + gam * Fp) * (-l[0]) - gam * d[0]
    if MUT == "MT2":
        say("MUTATE MT2: lambda with the sign of gamma n.dF' flipped:", lam_use)
    SP, SW, SQ = Sk(TP(lam_use)), Sk(TW), Sk(TQ)
    tot = [sp.simplify(SP[k] + SW[k] + SQ[k]) for k in range(3)]
    say("S_k of T^P:", SP, "| T^W:", SW, "| T^Q:", SQ)
    say("S_k total:", tot)
    say("n.E (P equation's n-component, lambda free):", nE)
    say("convention relation S_k(PAPER70, any lambda) - (n.E) P_k:", rel)
    zero = all(x == 0 for x in tot); relok = all(x == 0 for x in rel)
    word = ("KA1 PASS" if (zero and relok) else "KA1 FAIL") if MUT != "MT2" else \
           ("MT2 BITES (S_k nonzero: %s)" % tot if not zero else "MT2 DOES NOT BITE")
    say("Part A word:", word)
    return dict(S_P=[str(x) for x in SP], S_W=[str(x) for x in SW], S_Q=[str(x) for x in SQ], total=[str(x) for x in tot],
                nE=str(nE), relation_residual=[str(x) for x in rel], zero=zero, relation_ok=relok, word=word)

# =====================================================================================================================
# Part B: full 3+1, exact rational jets
# =====================================================================================================================
def part_B():
    say("\n=== Part B: full 3+1 at a point, exact rational jets; is each density blind to the shift? ===")
    X = sp.symbols("X0:4", real=True); Z = {x: 0 for x in X}
    R4 = range(4)
    def draw_base(seed):
        rng = random.Random(seed)
        rq = lambda n, dn: sp.Rational(rng.randint(-n, n), dn)
        def quad(c0, n, dn):
            e = c0
            for a in R4: e += rq(n, dn) * X[a]
            for a in R4:
                for b in range(a, 4): e += rq(n, dn) * X[a] * X[b]
            return sp.expand(e)
        N = quad(sp.Rational(7, 6) + rq(1, 10), 2, 10)
        h = [[None] * 3 for _ in range(3)]
        for i in range(3):
            for j in range(i, 3):
                h[i][j] = h[j][i] = quad((1 if i == j else 0) + rq(2, 10), 2, 10)
        Pu = [quad(rq(4, 3), 3, 5) for _ in range(3)]
        shifts = [[quad(rq(3, 4), 3, 5) for _ in range(3)] for _ in range(2)]
        return N, h, Pu, shifts

    def geom(N, h, Pu, Nu):
        Nl = [sp.expand(sum(h[i][j] * Nu[j] for j in range(3))) for i in range(3)]
        g = sp.zeros(4, 4)
        g[0, 0] = sp.expand(-N**2 + sum(Nu[i] * Nl[i] for i in range(3)))
        for i in range(3):
            g[0, i + 1] = g[i + 1, 0] = Nl[i]
            for j in range(3): g[i + 1, j + 1] = h[i][j]
        g0 = g.subs(Z)
        g1 = [g.diff(X[e]) for e in R4]
        g2 = [[g1[e].diff(X[f]).subs(Z) for f in R4] for e in R4]
        g1 = [m.subs(Z) for m in g1]
        gi0 = g0.inv()
        gi1 = [-gi0 * g1[e] * gi0 for e in R4]
        gi2 = [[gi0 * (g1[e] * gi0 * g1[f] + g1[f] * gi0 * g1[e] - g2[e][f]) * gi0 for f in R4] for e in R4]
        Gam = [[[sum(gi0[a, dd] * (g1[b][dd, c] + g1[c][dd, b] - g1[dd][b, c]) for dd in R4) / 2 for c in R4] for b in R4] for a in R4]
        dGam = [[[[sum(gi1[e][a, dd] * (g1[b][dd, c] + g1[c][dd, b] - g1[dd][b, c])
                       + gi0[a, dd] * (g2[e][b][dd, c] + g2[e][c][dd, b] - g2[e][dd][b, c]) for dd in R4) / 2
                   for c in R4] for b in R4] for a in R4] for e in R4]
        Q0 = sp.sqrt(-gi0[0, 0])
        dQ = [-gi1[e][0, 0] / (2 * Q0) for e in R4]
        ddQ = [[-gi2[e][f][0, 0] / (2 * Q0) - dQ[e] * dQ[f] / Q0 for f in R4] for e in R4]
        nl = [-1 / Q0, 0, 0, 0]
        dnl = [[dQ[e] / Q0**2, 0, 0, 0] for e in R4]
        ddnl = [[[ddQ[e][f] / Q0**2 - 2 * dQ[e] * dQ[f] / Q0**3, 0, 0, 0] for f in R4] for e in R4]
        nu = [sum(gi0[a, b] * nl[b] for b in R4) for a in R4]
        dnu = [[sum(gi1[e][a, b] * nl[b] + gi0[a, b] * dnl[e][b] for b in R4) for a in R4] for e in R4]
        covn = [[dnl[b][c] - sum(Gam[a][b][c] * nl[a] for a in R4) for c in R4] for b in R4]
        dcovn = [[[ddnl[e][b][c] - sum(dGam[e][a][b][c] * nl[a] + Gam[a][b][c] * dnl[e][a] for a in R4)
                   for c in R4] for b in R4] for e in R4]
        A = [sum(nu[b] * covn[b][c] for b in R4) for c in R4]
        dA = [[sum(dnu[e][b] * covn[b][c] + nu[b] * dcovn[e][b][c] for b in R4) for c in R4] for e in R4]
        covA = [[dA[e][c] - sum(Gam[a][e][c] * A[a] for a in R4) for c in R4] for e in R4]
        hm = [[(1 if a == b else 0) + nu[a] * nl[b] for b in R4] for a in R4]       # h^a_b
        hU = [[gi0[a, b] + nu[a] * nu[b] for b in R4] for a in R4]
        Kt = [[sum(hm[dd][b] * covn[dd][c] for dd in R4) for c in R4] for b in R4]
        PUx = [0] + Pu
        PLx = [sp.expand(sum(g[a, b] * PUx[b] for b in R4)) for a in R4]
        PU0 = [0] + [x.subs(Z) for x in Pu]
        PL0 = [x.subs(Z) for x in PLx]
        dPL = [[PLx[c].diff(X[b]).subs(Z) for c in R4] for b in R4]
        covP = [[dPL[b][c] - sum(Gam[a][b][c] * PL0[a] for a in R4) for c in R4] for b in R4]
        DP = [[sum(hm[dd][b] * hm[f][c] * covP[dd][f] for dd in R4 for f in R4) for c in R4] for b in R4]
        DA = [[sum(hm[dd][b] * hm[f][c] * covA[dd][f] for dd in R4 for f in R4) for c in R4] for b in R4]
        raise2 = lambda T: [[sum(gi0[a, c] * gi0[b, dd] * T[c][dd] for c in R4 for dd in R4) for b in R4] for a in R4]
        DPU, KU = raise2(DP), raise2(Kt)
        AU = [sum(gi0[a, b] * A[b] for b in R4) for a in R4]
        blk = {}
        blk["Q"] = Q0
        blk["sqrtg2"] = -g0.det()
        blk["P2"] = sum(g0[a, b] * PU0[a] * PU0[b] for a in R4 for b in R4)
        blk["A2"] = sum(A[a] * AU[a] for a in R4)
        blk["PA"] = sum(PU0[a] * A[a] for a in R4)
        divP = sum(gi0[b, c] * covP[b][c] for b in R4 for c in R4)
        blk["Pi"] = divP - blk["PA"]
        blk["DP2"] = sum(DP[a][b] * DPU[a][b] for a in R4 for b in R4)
        blk["DPT"] = sum(DP[a][b] * DPU[b][a] for a in R4 for b in R4)
        blk["trDP"] = sum(gi0[a, b] * DP[a][b] for a in R4 for b in R4)
        blk["K"] = sum(gi0[a, b] * Kt[a][b] for a in R4 for b in R4)
        blk["KK"] = sum(Kt[a][b] * KU[a][b] for a in R4 for b in R4)
        blk["KPP"] = sum(Kt[a][b] * PU0[a] * PU0[b] for a in R4 for b in R4)
        blk["KDP"] = sum(Kt[a][b] * DPU[a][b] for a in R4 for b in R4)
        blk["KPA"] = sum(Kt[a][b] * PU0[a] * AU[b] for a in R4 for b in R4)
        blk["PPDA"] = sum(PU0[a] * PU0[b] * DA[a][b] for a in R4 for b in R4)
        covPup = [[sum(gi0[e, f] * covP[b][f] for f in R4) for e in R4] for b in R4]
        V = [sum(hm[c][e] * nu[b] * covPup[b][e] for e in R4 for b in R4) for c in R4]
        blk["V2"] = sum(g0[a, b] * V[a] * V[b] for a in R4 for b in R4)
        Rup = [[[[dGam[c][a][dd][b] - dGam[dd][a][c][b]
                  + sum(Gam[a][c][e] * Gam[e][dd][b] - Gam[a][dd][e] * Gam[e][c][b] for e in R4)
                  for dd in R4] for c in R4] for b in R4] for a in R4]
        Rlo = [[[[sum(g0[a, f] * Rup[f][b][c][dd] for f in R4) for dd in R4] for c in R4] for b in R4] for a in R4]
        perpR = sum(hU[a][c] * hU[b][dd] * Rlo[a][b][c][dd] for a in R4 for b in R4 for c in R4 for dd in R4)
        blk["R3"] = perpR - blk["K"]**2 + blk["KK"]                    # Gauss, sign corrected (A1)
        blk["R3_printed"] = perpR + blk["K"]**2 - blk["KK"]            # as printed in CRITERIA.md KA-B3
        # ---- direct 3D quantities from h, N, N^i alone (for KA-B1..3)
        S3 = range(3); XS = X[1:]
        h3 = sp.Matrix(3, 3, lambda i, j: h[i][j]); h30 = h3.subs(Z); hi30 = h30.inv()
        h31 = [h3.diff(XS[k]) for k in S3]; h32 = [[h31[k].diff(XS[m]).subs(Z) for m in S3] for k in S3]
        h31 = [mm.subs(Z) for mm in h31]; ht = h3.diff(X[0]).subs(Z)
        hi31 = [-hi30 * h31[k] * hi30 for k in S3]
        G3 = [[[sum(hi30[k, m] * (h31[i][m, j] + h31[j][m, i] - h31[m][i, j]) for m in S3) / 2 for j in S3] for i in S3] for k in S3]
        dG3 = [[[[sum(hi31[l][k, m] * (h31[i][m, j] + h31[j][m, i] - h31[m][i, j])
                      + hi30[k, m] * (h32[l][i][m, j] + h32[l][j][m, i] - h32[l][m][i, j]) for m in S3) / 2
                  for j in S3] for i in S3] for k in S3] for l in S3]
        Ric3 = [[sum(dG3[k][k][i][j] - dG3[j][k][i][k] for k in S3)
                 + sum(G3[k][k][m] * G3[m][i][j] - G3[k][j][m] * G3[m][i][k] for k in S3 for m in S3) for j in S3] for i in S3]
        R3d = sum(hi30[i, j] * Ric3[i][j] for i in S3 for j in S3)
        N0 = N.subs(Z); dN = [N.diff(XS[i]).subs(Z) for i in S3]
        Nlx = Nl; Nl0 = [x.subs(Z) for x in Nlx]; dNl = [[Nlx[j].diff(XS[i]).subs(Z) for j in S3] for i in S3]
        DN = [[dNl[i][j] - sum(G3[k][i][j] * Nl0[k] for k in S3) for j in S3] for i in S3]
        Kadm = [[(ht[i, j] - DN[i][j] - DN[j][i]) / (2 * N0) for j in S3] for i in S3]
        P3l = [sp.expand(sum(h[j][k] * Pu[k] for k in S3)) for j in S3]
        P3l0 = [x.subs(Z) for x in P3l]
        D3P = [[P3l[j].diff(XS[i]).subs(Z) - sum(G3[k][i][j] * P3l0[k] for k in S3) for j in S3] for i in S3]
        chk = dict(
            KB1=max(abs(sp.N(Kt[i + 1][j + 1] - Kadm[i][j], 60)) for i in S3 for j in S3),
            KB2=max([abs(sp.N(DP[i + 1][j + 1] - D3P[i][j], 60)) for i in S3 for j in S3] + [abs(sp.N(A[i + 1] - dN[i] / N0, 60)) for i in S3]),
            KB3=abs(sp.N(blk["R3"] - R3d, 60)), KB3_printed=abs(sp.N(blk["R3_printed"] - R3d, 60)),
            Ksym=max(abs(sp.N(Kt[a][b] - Kt[b][a], 60)) for a in R4 for b in R4))
        comps = dict(h=[h30[i, j] for i in S3 for j in S3], A=[A[i + 1] for i in S3],
                     DP=[DP[i + 1][j + 1] for i in S3 for j in S3], DA=[DA[i + 1][j + 1] for i in S3 for j in S3],
                     K_ij=[Kt[i + 1][j + 1] for i in S3 for j in S3])
        return blk, chk, comps

    rows = []; checks = []; blind = {}
    for seed in (101, 202, 303):
        N, h, Pu, shifts = draw_base(seed)
        res = [geom(N, h, Pu, sh) for sh in shifts]
        checks.append([res[0][1], res[1][1]])
        diff = lambda a, b: abs(sp.N(a - b, 60))
        scale = lambda a: abs(sp.N(a, 60)) + 1
        Ls = [term_lagrangians(r[0], "B") for r in res]
        for name in Ls[0]:
            dd = diff(Ls[0][name], Ls[1][name]) / scale(Ls[0][name])
            blind.setdefault(name, []).append(float(dd))
        for name in ("Q", "sqrtg2", "P2", "A2", "PA", "Pi", "DP2", "DPT", "trDP", "K", "KK", "KPP", "KDP", "KPA", "V2", "R3", "PPDA"):
            blind.setdefault("block " + name, []).append(float(diff(res[0][0][name], res[1][0][name]) / scale(res[0][0][name])))
        for cname in ("h", "A", "DP", "DA", "K_ij"):
            blind.setdefault("components " + cname, []).append(
                float(max(diff(x, y) / scale(x) for x, y in zip(res[0][2][cname], res[1][2][cname]))))
        say(f"  base draw {seed}: done ({time.time() - T0:.1f} s)")
    worst = {k: max(max(float(c[0][k]), float(c[1][k])) for c in checks) for k in checks[0][0]}
    lab = {}
    for name, v in blind.items():
        lab[name] = "SHIFT-BLIND" if max(v) <= 1e-50 else ("SHIFT-DEPENDENT" if min(v) >= 1e-6 else "AMBIGUOUS")
    say("KA-B1 (K_ij 4D = ADM form), max residual:", f"{worst['KB1']:.1e}")
    say("KA-B2 (D_i P_j 4D-projected = 3D; A_i = d_i ln N), max residual:", f"{worst['KB2']:.1e}")
    say("KA-B3 as printed in CRITERIA (+K^2 - K_ab K^ab), max residual:", f"{worst['KB3_printed']:.3e}")
    say("KA-B3 under A1 (-K^2 + K_ab K^ab), max residual:", f"{worst['KB3']:.1e}")
    say("K_mn symmetric, max |K_ab - K_ba|:", f"{worst['Ksym']:.1e}")
    for name in blind:
        say(f"  {name:32s} {lab[name]:16s} relative change under a new shift: " + ", ".join(f"{x:.1e}" for x in blind[name]))
    ok = dict(KB1=worst["KB1"] <= 1e-50, KB2=worst["KB2"] <= 1e-50, KB3=worst["KB3"] <= 1e-50,
              KB3_printed=worst["KB3_printed"] <= 1e-50, Ksym=worst["Ksym"] <= 1e-50)
    return dict(labels=lab, rel_change=blind, checks_worst=worst, checks_ok=ok)

# =====================================================================================================================
# Part C: spherical reduction, direct variation on jets
# =====================================================================================================================
def part_C(only=None):
    say("\n=== Part C: spherical reduction (t, r), direct Euler-Lagrange variation, S_r = E_beta / (sqrt(c) e) ===")
    t, r, th = sp.symbols("t r theta", real=True)
    names = ("N", "B", "c", "e", "p", "q")
    Fn = {nm: sp.Function(nm)(t, r) for nm in names}
    N_, B_, c_, e_, p_ = (Fn[k] for k in ("N", "B", "c", "e", "p"))
    q_ = Fn["q"] if MUT == "MT3" else sp.Integer(0)
    R4 = range(4)
    g = sp.zeros(4, 4)
    g[0, 0] = -N_**2 + c_ * B_**2; g[0, 1] = g[1, 0] = c_ * B_; g[1, 1] = c_; g[2, 2] = e_; g[3, 3] = e_ * sp.sin(th)**2
    gi = sp.zeros(4, 4)
    gi[0, 0] = -1 / N_**2; gi[0, 1] = gi[1, 0] = B_ / N_**2; gi[1, 1] = 1 / c_ - B_**2 / N_**2
    gi[2, 2] = 1 / e_; gi[3, 3] = 1 / (e_ * sp.sin(th)**2)
    assert sp.simplify(g * gi - sp.eye(4)) == sp.zeros(4, 4)
    def dd(x, a):
        return sp.diff(x, (t, r, th)[a]) if a < 3 else sp.Integer(0)
    dg = [[[dd(g[b, c], a) for c in R4] for b in R4] for a in R4]
    Gam = [[[sp.together(sum(gi[a, d] * (dg[b][d][c] + dg[c][d][b] - dg[d][b][c]) for d in R4) / 2) for c in R4] for b in R4] for a in R4]
    Q = 1 / N_                                               # Q = sqrt(-g^tt) = 1/N, N > 0
    nl = [-N_, 0, 0, 0]
    nu = [sum(gi[a, b] * nl[b] for b in R4) for a in R4]
    covn = [[dd(nl[c], b) - sum(Gam[a][b][c] * nl[a] for a in R4) for c in R4] for b in R4]
    A = [sum(nu[b] * covn[b][c] for b in R4) for c in R4]
    hm = [[(1 if a == b else 0) + nu[a] * nl[b] for b in R4] for a in R4]
    Kt = [[sum(hm[d][b] * covn[d][c] for d in R4) for c in R4] for b in R4]
    PU = [q_, p_, 0, 0]
    PL = [sum(g[a, b] * PU[b] for b in R4) for a in R4]
    covP = [[dd(PL[c], b) - sum(Gam[a][b][c] * PL[a] for a in R4) for c in R4] for b in R4]
    DP = [[sum(hm[d][b] * hm[f][c] * covP[d][f] for d in R4 for f in R4) for c in R4] for b in R4]
    raise2 = lambda T: [[sum(gi[a, c] * gi[b, d] * T[c][d] for c in R4 for d in R4) for b in R4] for a in R4]
    DPU, KU = raise2(DP), raise2(Kt)
    AU = [sum(gi[a, b] * A[b] for b in R4) for a in R4]
    blk = {"Q": Q}
    blk["P2"] = sum(g[a, b] * PU[a] * PU[b] for a in R4 for b in R4)
    blk["A2"] = sum(A[a] * AU[a] for a in R4)
    blk["PA"] = sum(PU[a] * A[a] for a in R4)
    divP = sum(gi[b, c] * covP[b][c] for b in R4 for c in R4)
    blk["Pi"] = divP - blk["PA"]
    blk["DP2"] = sum(DP[a][b] * DPU[a][b] for a in R4 for b in R4)
    blk["DPT"] = sum(DP[a][b] * DPU[b][a] for a in R4 for b in R4)
    blk["trDP"] = sum(gi[a, b] * DP[a][b] for a in R4 for b in R4)
    blk["K"] = sum(gi[a, b] * Kt[a][b] for a in R4 for b in R4)
    blk["KK"] = sum(Kt[a][b] * KU[a][b] for a in R4 for b in R4)
    blk["KPP"] = sum(Kt[a][b] * PU[a] * PU[b] for a in R4 for b in R4)
    blk["KDP"] = sum(Kt[a][b] * DPU[a][b] for a in R4 for b in R4)
    blk["KPA"] = sum(Kt[a][b] * PU[a] * AU[b] for a in R4 for b in R4)
    covPup = [[sum(gi[e, f] * covP[b][f] for f in R4) for e in R4] for b in R4]
    V = [sum(hm[cc][e] * nu[b] * covPup[b][e] for e in R4 for b in R4) for cc in R4]
    blk["V2"] = sum(g[a, b] * V[a] * V[b] for a in R4 for b in R4)
    half = {th: sp.pi / 2}
    # jets
    J = {}
    for nm in names:
        for i in range(3):
            for j in range(3 - i):
                J[(nm, i, j)] = sp.Symbol(f"{nm}_{i}{j}")
    def tojet(x):
        x = sp.sympify(x).subs(half)
        rep = {}
        for dv in x.atoms(sp.Derivative):
            f = dv.expr; nt = sum(cnt for v, cnt in dv.variable_count if v == t); nr = sum(cnt for v, cnt in dv.variable_count if v == r)
            rep[dv] = J[(f.func.__name__, nt, nr)]
        x = x.xreplace(rep)
        x = x.xreplace({Fn[nm]: J[(nm, 0, 0)] for nm in names})
        return x
    Lsym = term_lagrangians(blk, "C")
    if only: Lsym = {k: v for k, v in Lsym.items() if k.split()[0] in only}
    sqrtg = N_ * sp.sqrt(c_) * e_                           # sqrt(-g) / sin(theta)
    jetN, jetB, jetc, jete, jetp = (J[(k, 0, 0)] for k in ("N", "B", "c", "e", "p"))
    # predicted closed form S_r = D^b Pi_br (CRITERIA section 2): lower spatial Y_rr, Y_thth of Pi^ab = dL/dK_ab
    hrr, hth = c_, e_
    Yc = {
        "K1": (PL[1] * PL[1], 0), "K2": (blk["Pi"] * hrr, blk["Pi"] * hth), "K3": (blk["P2"] * hrr, blk["P2"] * hth),
        "K4": ((DP[1][1] + DP[1][1]) / 2, (DP[2][2] + DP[2][2]) / 2), "K5": (PL[1] * A[1], 0),
        "K6": (blk["PA"] * hrr, blk["PA"] * hth), "K7": (2 * blk["K"] * blk["P2"] * hrr, 2 * blk["K"] * blk["P2"] * hth),
        "K8": (2 * blk["P2"] * Kt[1][1], 2 * blk["P2"] * Kt[2][2]), "C1": (2 * blk["K"] * hrr, 2 * blk["K"] * hth),
        "C2": (Q**2 * hrr, Q**2 * hth)}
    share = {"E1": blk["Pi"], "E2": None, "E3": None, "E4": MU**2 * (Q**2 - 1) / (2 * KC)}
    u = KC * sp.sqrt(blk["P2"])
    share["E2"] = CO["w2"] * u**2 + CO["w3"] * u**3 + CO["w4"] * u**4
    share["E3"] = GAM * (CO["f2"] * blk["Pi"]**2 + CO["f3"] * blk["Pi"]**3 + CO["f6"] * blk["Pi"]**6)

    # test configurations
    t0, r0 = sp.Rational(1, 5), sp.Rational(3, 2)
    def config(seed, static):
        rng = random.Random(seed)
        rq = lambda n, dn: sp.Rational(rng.randint(-n, n), dn)
        def pol(c0, n, dn):
            e = c0 + rq(n, dn) * r + rq(n, dn) * r**2
            if not static: e += rq(n, dn) * t + rq(n, dn) * t * r + rq(n, dn) * t**2
            return e
        f = {"N": pol(1, 1, 10), "B": (sp.Integer(0) if static else pol(rq(3, 6), 2, 6)), "c": pol(1, 1, 10),
             "e": r**2 * pol(1, 1, 10), "p": pol(rq(4, 3), 3, 5), "q": pol(rq(4, 3), 3, 5)}
        if EXITCHK:                                          # A2: the falling clock, P = 0 and N = N(t) (A = 0)
            f["N"] = 1 + (0 if static else rq(1, 10) * t + rq(1, 10) * t**2)
            f["p"] = sp.Integer(0); f["q"] = sp.Integer(0)
        vals = {}
        for (nm, i, j), sym in J.items():
            ex = f[nm]
            if i: ex = sp.diff(ex, t, i)
            if j: ex = sp.diff(ex, r, j)
            vals[sym] = sp.Rational(sp.sympify(ex).subs({t: t0, r: r0}))
        return vals
    cfgs = [("non-static 1", config(11, False)), ("non-static 2", config(22, False)), ("non-static 3", config(33, False)),
            ("static", config(44, True))]
    mp.mp.dps = 50
    JR = {v: k for k, v in J.items()}
    jet_syms = list(J.values())
    def numv(vals):
        return [mp.mpf(int(vals[s].p)) / mp.mpf(int(vals[s].q)) for s in jet_syms]
    cnum = {cname: numv(vals) for cname, vals in cfgs}
    jidx = {s: i for i, s in enumerate(jet_syms)}
    class Plan:
        """collects jet expressions; numeric total derivatives as sum_J dX/dJ * J_next at the point"""
        def __init__(self): self.ex = []
        def add(self, x):
            self.ex.append(x); return ("v", len(self.ex) - 1)
        def dtot(self, x, direction):
            terms = []
            for sym in x.free_symbols:
                nm, i, j = JR[sym]
                nxt = J.get((nm, i + 1, j) if direction == "t" else (nm, i, j + 1))
                if nxt is None: raise RuntimeError("jet order exceeded")
                terms.append((len(self.ex), jidx[nxt])); self.ex.append(sp.diff(x, sym))
            return ("d", terms)
        def compile(self):
            self.f = sp.lambdify(jet_syms, self.ex, modules="mpmath")
        def value(self, node, vals, nv):
            if node[0] == "v": return vals[node[1]]
            return sum((vals[k] * nv[ji] for k, ji in node[1]), mp.mpf(0))
    sqrtg_j = tojet(sqrtg)
    res = {}
    for name, Lx in Lsym.items():
        tag = name.split()[0]
        Lj = tojet(Lx)
        Ld = sqrtg_j * Lj
        pl = Plan()
        nodes = {}
        for fld in ("N", "B", "c"):
            s0, st, sr = J[(fld, 0, 0)], J[(fld, 1, 0)], J[(fld, 0, 1)]
            nodes["E" + fld] = (pl.add(sp.diff(Ld, s0)), pl.dtot(sp.diff(Ld, st), "t"), pl.dtot(sp.diff(Ld, sr), "r"))
        nodes["sce"] = pl.add(sp.sqrt(jetc) * jete); nodes["L"] = pl.add(Lj)
        if tag in Yc and MUT != "MT3":
            Yrr, Yth = (tojet(y) for y in Yc[tag])
            nodes["inner_d"] = pl.dtot(sp.sqrt(jetc) * jete * Yrr / jetc, "r")
            nodes["Yrr"] = pl.add(Yrr); nodes["Yth"] = pl.add(Yth)
        if tag in share and MUT != "MT3":
            nodes["share"] = pl.add(tojet(share[tag]))
        pl.compile()
        out = []
        for cname, vals in cfgs:
            nv = cnum[cname]
            vv = pl.f(*nv)
            val = lambda key: pl.value(nodes[key], vv, nv)
            ELv = lambda fld: (pl.value(nodes["E" + fld][0], vv, nv) - pl.value(nodes["E" + fld][1], vv, nv)
                               - pl.value(nodes["E" + fld][2], vv, nv))
            sc_e = val("sce"); Lval = val("L")
            Sr = ELv("B") / sc_e
            eps = -ELv("N") / sc_e
            row = dict(config=cname, S_r=Sr, eps=eps, L=Lval)
            M = max(abs(Lval), abs(eps), mp.mpf(1)); row["M"] = M
            if cname == "static":
                row["sigma_rr"] = 2 * nv[jidx[jetc]]**2 * ELv("c") / (nv[jidx[jetN]] * sc_e)
            if "Yrr" in nodes:
                cj, ej = nv[jidx[jetc]], nv[jidx[jete]]
                pred = val("inner_d") / sc_e - (nv[jidx[J[("c", 0, 1)]]] * val("Yrr") / cj**2
                                                + 2 * nv[jidx[J[("e", 0, 1)]]] * val("Yth") / ej**2) / 2
                row["S_pred"] = pred; row["KA5_res"] = abs(Sr - pred) / M
            if "share" in nodes:
                row["KA4_res"] = abs(eps - val("share")) / M
            out.append(row)
        ns = [x for x in out if x["config"] != "static"]
        rel = [abs(x["S_r"]) / x["M"] for x in ns]
        lab = "ZERO" if max(rel) <= mp.mpf("1e-30") else ("FLUX" if max(rel) >= mp.mpf("1e-6") else "AMBIGUOUS")
        nflux = sum(1 for v in rel if v >= mp.mpf("1e-6"))
        st = [x for x in out if x["config"] == "static"][0]
        res[name] = dict(label=lab, n_flux_configs=nflux, rows=[{k: (mp.nstr(v, 8) if isinstance(v, mp.mpf) else v) for k, v in x.items()} for x in out],
                         S_rel=[float(v) for v in rel], static_S_rel=float(abs(st["S_r"]) / st["M"]),
                         static_eps_rel=float(abs(st["eps"]) / st["M"]), static_sigma_rel=float(abs(st["sigma_rr"]) / st["M"]),
                         KA5=(max(float(x["KA5_res"]) for x in out) if "KA5_res" in out[0] else None),
                         KA4=(max(float(x["KA4_res"]) for x in out) if "KA4_res" in out[0] else None))
        say(f"  {name:32s} {lab:9s} |S_r|/M non-static: " + ", ".join(f"{float(v):.1e}" for v in rel)
            + f" | static |S_r|/M {res[name]['static_S_rel']:.1e}, |eps|/M {res[name]['static_eps_rel']:.1e},"
            + f" |sigma_rr|/M {res[name]['static_sigma_rel']:.1e}"
            + (f" | KA5 {res[name]['KA5']:.1e}" if res[name]["KA5"] is not None else "")
            + (f" | KA4 {res[name]['KA4']:.1e}" if res[name]["KA4"] is not None else "")
            + f"  ({time.time() - T0:.0f} s)")
    return res

# =====================================================================================================================
# Part D: the record's cells
# =====================================================================================================================
def part_D():
    say("\n=== Part D: law-face flux of K1-K6 in OUT1's twelve cells (SI), both footings ===")
    mp.mp.dps = 40
    G = mp.mpf("6.6743e-11"); c = mp.mpf("299792458"); MSUN = mp.mpf("1.98892e30"); PCm = mp.mpf("3.0856775814913673e16")
    KPC = 1000 * PCm; GYR = mp.mpf("3.15576e16"); Bpl = mp.mpf("0.3")
    FOOT = {"canonical": mp.mpf("9.3603e-11"), "alt": mp.mpf("1.1312e-10")}
    LSTAR = {"canonical": mp.mpf("21.7") * PCm, "alt": mp.mpf("22.9") * PCm}
    rows = json.load(open(os.path.join(REPO, "closure_2026_11_28", "OUT1_outlet_in_the_action", "out1_numbers.json")))["rows"]
    out = []
    for row in rows:
        fo = row["footing"]; a0 = FOOT[fo]; M = mp.mpf(10)**mp.mpf(row["logMb"]) * MSUN
        rM = mp.sqrt(G * M / a0); Rk = mp.mpf(row["x_k"]) * rM
        Mb = lambda x: M * x**3 / (x * x + (Bpl * rM)**2)**mp.mpf(1.5)
        def gl(x):
            gN = G * Mb(x) / x**2; return (gN + mp.sqrt(gN * gN + 4 * gN * a0)) / 2
        Qph = lambda x: gl(x) * x * x / G - Mb(x)
        s = lambda x: G * Qph(x) / (a0 * x * x)
        rho = lambda x: mp.diff(Qph, x) / (4 * mp.pi * x * x)
        Pm = lambda x: a0 * s(x) / (4 * mp.pi * G)                       # kg/m^2
        w = lambda y: -y - mp.log(1 - y)
        Wf = lambda x: a0**2 * w(s(x)) / (4 * mp.pi * G)
        vk = mp.mpf(row["v_k_kms"]) * 1000; V = mp.mpf(row["V_kms"]) * 1000
        T = Wf(Rk); Pout = 4 * mp.pi * Rk**2 * T * vk / 2
        kaD = max(abs(T / mp.mpf(row["T_Pa"]) - 1), abs(Pout / mp.mpf(row["P_out_W"]) - 1), abs(Rk / (mp.mpf(row["R_k_kpc"]) * KPC) - 1))
        x = Rk
        sig = {
            "K1": c * a0**2 * mp.diff(lambda y: y * y * s(y)**2, x) / x**2 / (4 * mp.pi * G),
            "K2": c**3 * mp.diff(rho, x),
            "K3": c * a0**2 * mp.diff(lambda y: s(y)**2, x) / (4 * mp.pi * G),
            "K4": c**3 * (mp.diff(Pm, x, 2) + 2 * mp.diff(Pm, x) / x - 2 * Pm(x) / x**2),
            "K5": c * a0 * mp.diff(lambda y: y * y * s(y) * gl(y), x) / x**2 / (4 * mp.pi * G),
            "K6": c * a0 * mp.diff(lambda y: s(y) * gl(y), x) / (4 * mp.pi * G),
        }                                                                 # F_E per unit coefficient (W/m^2 per m)
        L = LSTAR[fo]
        EW = mp.quad(lambda y: 4 * mp.pi * y * y * Wf(y), [mp.mpf("0.05") * rM, Rk])
        cell = dict(footing=fo, k=row["k"], logMb=row["logMb"], R_k_kpc=float(Rk / KPC), v_k_kms=float(vk / 1000),
                    s_Rk=float(s(Rk)), T_Pa=float(T), P_out_W=float(Pout), KA_D=float(kaD),
                    t_rearr_Gyr=float(EW / Pout / GYR), terms={})
        for k_, fpl in sig.items():
            FE = abs(fpl) * L
            RE = 4 * mp.pi * Rk**2 * FE / Pout
            lneed = L / RE
            cell["terms"][k_] = dict(R_E_face_at_Lstar=float(RE), l_need_pc=float(lneed / PCm), l_need_over_Lstar=float(lneed / L),
                                     direction=("outward" if fpl > 0 else "inward") + " for l > 0",
                                     FE_over_TV_at_Lstar=float(FE / (T * V)))
        cell["K4_over_K2"] = float(sig["K4"] / sig["K2"])
        out.append(cell)
        say(f"{fo[:5]} k{row['k']} {row['logMb']:>5} | R_k {float(Rk/KPC):6.1f} kpc s {float(s(Rk)):.4f} KA-D {float(kaD):.1e} | "
            + " ".join(f"{k_} l_need {cell['terms'][k_]['l_need_pc']:.3g} pc" for k_ in sig)
            + f" | K4/K2 {cell['K4_over_K2']:.6f} | E_W/P_out {cell['t_rearr_Gyr']:.3f} Gyr")
    for fo in ("canonical", "alt"):
        cc = [x for x in out if x["footing"] == fo]
        for k_ in ("K1", "K2", "K3", "K4", "K5", "K6"):
            ln = [x["terms"][k_]["l_need_pc"] for x in cc]; re = [x["terms"][k_]["R_E_face_at_Lstar"] for x in cc]
            dirs = sorted(set(x["terms"][k_]["direction"] for x in cc))
            say(f"  {fo:9s} {k_}: R_E^face at L* {min(re):.3g} to {max(re):.3g}; l_need {min(ln):.3g} to {max(ln):.3g} pc "
                f"({min(ln)/float(LSTAR[fo]/PCm):.3g} to {max(ln)/float(LSTAR[fo]/PCm):.3g} L*); {', '.join(dirs)}")
        say(f"  {fo:9s} E_W(<R_k)/P_out: {min(x['t_rearr_Gyr'] for x in cc):.3f} to {max(x['t_rearr_Gyr'] for x in cc):.3f} Gyr")
    return out

# =====================================================================================================================
OUT["A"] = part_A()
if EXITCHK:
    say("\nA2 (POST HOC): falling-region configurations, P = 0 and A = 0 (N = N(t)), shift and time dependence on")
    C = part_C(only=("K1", "K2", "K3", "K4", "K5", "K6", "K7", "K8", "C1", "C2"))
    OUT["C_exit"] = C
    OUT["word"] = "EXIT CHECK: " + "; ".join(f"{k.split()[0]} {'EXIT ZERO' if v['label'] == 'ZERO' else ('EXIT NONZERO' if v['label'] == 'FLUX' else 'AMBIGUOUS')}"
                                             for k, v in C.items())
    say("\n" + OUT["word"])
elif MUT == "MT2":
    OUT["word"] = OUT["A"]["word"]
elif MUT == "MT3":
    C = part_C(only=("E1", "I1", "I3"))
    bites = any(v["label"] == "FLUX" for v in C.values())
    OUT["C"] = C; OUT["word"] = "MT3 BITES (constraint off: flux in %s)" % [k for k, v in C.items() if v["label"] == "FLUX"] if bites else "MT3 DOES NOT BITE"
    say("\nMT3 word:", OUT["word"])
else:
    B = part_B(); OUT["B"] = B
    C = part_C(); OUT["C"] = C
    D = part_D(); OUT["D"] = D
    # ---------------- grading (CRITERIA section 5)
    say("\n=== Grade ===")
    Gterms = [k for k in C if k[0] in "EIK"]
    Gterms_B = [k for k in B["labels"] if k[0] in "EIK" and not k.startswith("block")]
    ka = {}
    ka["KA1"] = OUT["A"]["word"] == "KA1 PASS"
    ka["KA2"] = all(C[k]["label"] == "ZERO" for k in C if k[:2] in ("E1", "E2", "E3", "E4"))
    ka["KA4"] = all(C[k]["KA4"] is not None and C[k]["KA4"] <= 1e-30 for k in C if k[:2] in ("E1", "E2", "E3", "E4"))
    ka["KA5"] = all(C[k]["KA5"] is not None and C[k]["KA5"] <= 1e-30 for k in C if k[0] in "KC" and not k.startswith("PC"))
    ka["KA-T"] = all(C[k]["static_eps_rel"] <= 1e-30 and C[k]["static_sigma_rel"] <= 1e-30 for k in C if k[0] in "KC" and not k.startswith("PC"))
    ka["KA-B1"] = B["checks_ok"]["KB1"]; ka["KA-B2"] = B["checks_ok"]["KB2"]
    ka["KA-B3 (as printed)"] = B["checks_ok"]["KB3_printed"]; ka["KA-B3 (A1)"] = B["checks_ok"]["KB3"]
    ka["KA-D"] = all(x["KA_D"] <= 1e-9 for x in D)
    ka["PC FLUX on >= 2 configs"] = [v for k, v in C.items() if k.startswith("PC")][0]["n_flux_configs"] >= 2
    ka["no AMBIGUOUS in G"] = all(C[k]["label"] != "AMBIGUOUS" for k in Gterms) and all(B["labels"][k] != "AMBIGUOUS" for k in Gterms_B)
    for k, v in ka.items(): say(f"  {k}: {'PASS' if v else 'FAIL'}")
    say("  MT2, MT3: separate runs (neon03_MT2.out, neon03_MT3.out); they must bite")
    def word(use_printed):
        need = [v for k, v in ka.items() if k != ("KA-B3 (A1)" if use_printed else "KA-B3 (as printed)")]
        if not all(need): return "NO VERDICT"
        zeroC = all(C[k]["label"] == "ZERO" for k in Gterms); blindB = all(B["labels"][k] == "SHIFT-BLIND" for k in Gterms_B)
        if zeroC and blindB: return "ZERO FLUX FOR THE GRAMMAR"
        found = [k for k in Gterms if C[k]["label"] == "FLUX" and B["labels"].get(k) == "SHIFT-DEPENDENT"]
        if found: return "FLUX FOUND: " + "; ".join(found)
        return "NO VERDICT"
    w_lit, w_a1 = word(True), word(False)
    say("\nLane word, CRITERIA read literally:", w_lit)
    say("Lane word under A1 (pre-data sign correction of KA-B3):", w_a1)
    # outlet reading (CRITERIA section 5, beside the word): EXIT from the closed form verified by KA5
    supp = {"K1": "P P", "K2": "Pi h (Pi = D.P)", "K3": "P^2 h", "K4": "D(P)", "K5": "P A", "K6": "(P.A) h",
            "K7": "K P^2 h", "K8": "P^2 K_ab", "C1": "K h", "C2": "Q^2 h (S = -2 Q^2 A)"}
    exitw = {k: ("EXIT ZERO" if k != "C1" else "EXIT NONZERO") for k in supp}
    Rp0 = ka["KA-T"]
    for k, sp_ in supp.items():
        say(f"  {k}: Pi^ab ~ {sp_:22s} {exitw[k]}; R_p^face {'0 (KA-T)' if Rp0 else 'not shown'}; "
            f"{'NOT AN OUTLET' if exitw[k] == 'EXIT ZERO' or not Rp0 else 'not graded (beside the word)'}")
    OUT["KA"] = ka; OUT["word_literal"] = w_lit; OUT["word_A1"] = w_a1; OUT["exit"] = exitw
say(f"\nCPU wall {time.time() - T0:.1f} s")
OUT["log"] = LOG
json.dump(OUT, open(OUTJ, "w"), indent=1, default=str)
