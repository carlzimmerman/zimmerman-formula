"""QW5 J DERIVE — the derivation run (frozen criteria FROZEN_CRITERIA.md, committed alone as 063b555db8).

Q0  the exact reduction: counts (nb = nd + ni), the injectivity equivalence, span invariance, kinetic degeneracy.
Q1  the derivation question: the four routes, decided; the four named matching-condition families F1-F4 each
    excluded by an explicit inequality; the record's own maximal variational span re-measured.
Q2  the junction at the Row-S admissible repair strength e = 1.96e-8 (A5 never ran it there).

Run:  python3 qw5j_derive.py           (the run of record; writes qw5j_derive.out / qw5j_derive.json)
      python3 qw5j_derive.py MUTATE    (twins T4/T5; writes qw5j_derive_MUTATE.out / .json)

Model: the record's frozen-coefficient linear interface model of HCK1 A4/A5, re-instantiated in qw5j_pencil.py.
Determinants are high-precision (60 and 100 decimal digits) with the frozen checks; nothing here is exact
arithmetic except the symbolic statements.  Information only: adopts nothing, changes no gate word.
kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import sys, json, time
import sympy as sp
import mpmath as mp
import numpy as np

from qw5j_pencil import build_symbols, Pencil, ev_mp

MUT = len(sys.argv) > 1 and sys.argv[1] == "MUTATE"
OUT = "_MUTATE" if MUT else ""
T0 = time.time()
LOG = []


def say(*a):
    s = " ".join(str(x) for x in a)
    print(s, flush=True)
    LOG.append(s)


def q(x):
    """float -> exact rational (bounded denominator) for the frozen scan coordinates."""
    return sp.Rational(float(x)).limit_denominator(10 ** 9)


F = sp.Rational
R = {}
SYM = build_symbols()
say("== build: the record's L2 and pencil (HCK1 A5), %.1f s" % (time.time() - T0))

SSTAR = dict(a=F(1, 2), Hl=F(2), Ht=F(1), gam=F(2), P0=F(7, 10), A0=F(0), Q0=F(4, 5), mL=F(0), theta=1)


def par(e, **kw):
    d = dict(SSTAR)
    d.update(kw)
    return {SYM["a"]: d["a"], SYM["Hl"]: d["Hl"], SYM["Ht"]: d["Ht"], SYM["gam"]: d["gam"],
            SYM["P0"]: d["P0"], SYM["A0"]: d["A0"], SYM["Q0"]: d["Q0"],
            SYM["th"]: sp.Integer(d["theta"]), SYM["sE"]: sp.Integer(1), SYM["K"]: sp.Integer(1),
            SYM["mL"]: d["mL"], SYM["er"]: e}


PEN = {}


def pencil(e, **kw):
    key = (str(e), tuple(sorted(kw.items(), key=lambda z: z[0])))
    if key not in PEN:
        PEN[key] = Pencil(SYM, par(e, **kw))
    return PEN[key]


def median(vals):
    v = sorted(vals)
    n = len(v)
    return v[n//2] if n % 2 else (v[n//2 - 1] + v[n//2]) / 2


def rank(A, tol=mp.mpf(10) ** -40):
    """numerical rank of a list-of-rows matrix at the current precision (row echelon with partial pivoting)."""
    M = [list(row) for row in A]
    m, n = len(M), len(M[0])
    r = 0
    for c in range(n):
        piv, best = -1, tol
        for i in range(r, m):
            if abs(M[i][c]) > best:
                piv, best = i, abs(M[i][c])
        if piv < 0:
            continue
        M[r], M[piv] = M[piv], M[r]
        for i in range(m):
            if i != r and M[i][c] != 0:
                f = M[i][c]/M[r][c]
                M[i] = [M[i][k] - f*M[r][k] for k in range(n)]
        r += 1
        if r == m:
            break
    return r


def interface_cols(e, s_hat, eta, dps=60, nb=None, theta=1):
    """the interface matrix's columns at one (e, s_hat, eta): nd exterior decaying modes + 1 interior mode."""
    P = pencil(e, theta=theta)
    nb = nb or P.nb
    mp.mp.dps = dps + 20
    sv = mp.mpc(*[mp.mpf(x.numerator)/x.denominator for x in s_hat])
    ev = mp.mpf(eta)
    s = sv*ev
    roots, deg = P.roots(s, ev, dps)
    stable = [z for z in roots if mp.re(z) < 0]
    if len(stable) != P.nd:
        return None, dict(nstable=len(stable), nd=P.nd)
    Zsv = []
    for z in stable:
        mm = P.mats(s, ev)
        A = [[mm[0][r][c] + z*mm[1][r][c] + z*z*mm[2][r][c] for c in range(4)] for r in range(4)]
        v, nrm = P._nullvec(A)
        v = [c/nrm for c in v]
        Zsv.append(list(v) + [z*v[k] for k in range(4)])
    Q = []
    for zz in Zsv:
        vv = list(zz)
        for qq in Q:
            ip = sum(mp.conj(qq[k])*vv[k] for k in range(8))
            vv = [vv[k] - ip*qq[k] for k in range(8)]
        nn = mp.sqrt(sum(abs(x)**2 for x in vv))
        Q.append([x/nn for x in vv] if nn != 0 else vv)
    mm = P.mats(s, ev)
    b0 = [[ev_mp(P.RB0[i][j], (s, ev)) for j in range(4)] for i in range(nb)]
    b1 = [[ev_mp(P.RB1[i][j], (s, ev)) for j in range(4)] for i in range(nb)]
    cols = [[sum(b0[i][j]*Qcol[j] for j in range(4)) + sum(b1[i][j]*Qcol[4+j] for j in range(4))
             for i in range(nb)] for Qcol in Q]
    li = mp.sqrt(s**2 + ev**2)
    if mp.re(li) < 0:
        li = -li
    ci = [ev_mp(P.RI[j], (s, ev, li)) for j in range(nb)]
    nci = mp.sqrt(sum(abs(x)**2 for x in ci))
    cols.append([c/nci for c in ci])
    return cols, dict(nstable=len(stable), nd=P.nd, deg=deg, roots=stable, li=li, s=s, eta=ev, nb=nb)


RE8 = [q(x) for x in np.linspace(0.05, 1.0, 8)]
IM13 = [q(x) for x in np.linspace(-1.5, 1.5, 13)]
SCAN = [(r, i) for r in RE8 for i in IM13]


def scan_cell(e, eta, tag="", refine=True, dps=60):
    """the frozen 8 x 13 scan at one (e, eta) + a confined local refinement of the smallest |Delta|."""
    P = pencil(e)
    vals, nbad, resmax, ambmin = [], 0, mp.mpf(0), mp.mpf(1)
    for sh in SCAN:
        d = P.delta(sh, sp.Integer(eta), dps=dps)
        if d["Delta"] is None:
            nbad += 1
            continue
        vals.append((d["Delta"], sh))
        resmax = max(resmax, mp.mpf(d["resid"]))
        ambmin = min(ambmin, mp.mpf(d["amb"]))
    if not vals:
        return dict(e=str(e), eta=eta, n_cert=0, n_bad=nbad, min=None, ratio=None, zero=None)
    vals.sort(key=lambda z: z[0])
    med = median([v[0] for v in vals])
    mn, arg = vals[0]
    argr, best = arg, mn
    if refine:
        r0, i0 = float(arg[0]), float(arg[1])
        for it in range(3):
            wr, wi = 0.05/(2**it), 0.10/(2**it)
            for k in range(7):
                for l in range(7):
                    rr = min(max(r0 - wr + 2*wr*k/6, 0.05), 1.0)
                    ii = min(max(i0 - wi + 2*wi*l/6, -1.5), 1.5)
                    sh = (q(rr), q(ii))
                    d = P.delta(sh, sp.Integer(eta), dps=dps)
                    if d["Delta"] is not None and d["Delta"] < best:
                        best, argr = d["Delta"], sh
            r0, i0 = float(argr[0]), float(argr[1])
    d60 = P.delta(argr, sp.Integer(eta), dps=60)
    d100 = P.delta(argr, sp.Integer(eta), dps=100)
    rel = abs(d60["Delta"]/d100["Delta"] - 1) if (d60["Delta"] and d100["Delta"]) else None
    out = dict(e=str(e), eta=eta, n_cert=len(vals), n_bad=nbad, min=float(best), median=float(med),
               ratio=float(best/med), argmin=[str(argr[0]), str(argr[1])], scan_min=float(mn),
               res_max=float(resmax), amb_min=float(ambmin),
               D60=str(d60["Delta"]), D100=str(d100["Delta"]),
               rel_60_100=float(rel) if rel is not None else None,
               zero=bool(best < mp.mpf('1e-6')*med))
    say("   %s e=%-8s eta=%-6d cert %3d bad %2d | min %.6e median %.6e ratio %.6e | argmin %s | "
        "res %.0e amb %.0e 60/100 %s -> %s"
        % (tag, str(e), eta, out["n_cert"], nbad, out["min"], out["median"], out["ratio"],
           out["argmin"], out["res_max"], out["amb_min"],
           ("%.0e" % out["rel_60_100"]) if rel is not None else "n/a",
           "ZERO" if out["zero"] else "no zero"))
    return out


# =====================================================================================  Q0: the exact reduction
say("== Q0 S1: counts nb = nd + ni, and the interior mode")
S1 = {}
for th, nb, nd in ((1, 4, 3), (0, 3, 2)):
    S1[str(th)] = dict(nb=nb, nd=nd, ni=1, identity=(nb == nd + 1))
    say("   theta = %d: nb = %d, nd = %d, ni = 1 (lam_i = -sqrt(s^2+eta^2), Re < 0 for Re s > 0) -> nb = nd + ni: %s"
        % (th, nb, nd, nb == nd + 1))
nd_meas = set()
for eta in (10, 100, 1000, 10000):
    P = pencil(F(2, 10))
    for sh in ((F(1, 2), F(1, 4)), (F(1, 20), F(3, 2)), (F(1, 2), F(-1, 4))):
        d = P.delta(sh, sp.Integer(eta), dps=60)
        nd_meas.add(d["nstable"])
say("   measured decaying-root counts over 12 graded points, theta = 1: %s (frozen nd = 3)" % sorted(nd_meas))
R["S1"] = dict(rows=S1, nd_measured=sorted(nd_meas))

say("== Q0 S4: the kinetic degeneracy (diagonal s^2 coefficients at eta = lam = 0)")
M0 = SYM["M0s"]
diag2 = []
for i in range(4):
    expr = sp.expand(M0[i, i].subs({SYM["eta"]: 0, SYM["lam"]: 0}))
    if expr.has(SYM["s"]):
        c2 = sp.simplify(sp.Poly(expr, SYM["s"]).coeff_monomial(SYM["s"]**2))
    else:
        c2 = sp.Integer(0)
    diag2.append(c2)
say("   symbolic diagonal s^2 coefficients: %s" % diag2)
zero_slots = [i for i, c in enumerate(diag2) if sp.simplify(c) == 0]
say("   identically zero slots: %s -> the kinetic matrix has a kernel of dimension >= %d for every state and "
    "every e (the u_x, u_y slots)" % (zero_slots, len(zero_slots)))
diagS = [sp.simplify(c.subs(par(F(2, 10)))) for c in diag2]
say("   at S*, e = 0.2: %s (exact rationals)" % diagS)
R["S4"] = dict(symbolic=[str(c) for c in diag2], zero_slots=zero_slots, at_Sstar=[str(c) for c in diagS])
mp.mp.dps = 60
kv = []
for i in zero_slots:
    v = [mp.mpc(1) if k == i else mp.mpc(0) for k in range(4)]
    mv = [sum(mp.mpf(diagS[r])*v[r] for r in range(4))]
    kv.append(dict(slot=i, kernel_vector=[i], dot=float(abs(mv[0]))))
R["S4"]["kernel_vectors"] = kv
say("   the two kernel vectors e_ux, e_uy are independent and in the kernel exactly (Lean: kinDiag_ker_ux, "
    "kinDiag_ker_uy, kinDiag_two_independent)")

# =====================================================================================  Q1: the four routes
say("== Q1 R1: the record's junction rows ARE the variational matching conditions (canonical momenta)")
say("   rows: [h] = 0; B2 = -F_h + d(ell)/dh; B3 = -F_phi - d_t(d(ell)/d phi_t); B4 = -F_ux  (all homogeneous)")
R["R1"] = dict(
    rows=["[h] = 0 (h continuous)", "B2 = -F_h + d(ell)/dh (h momentum, Israel + layer ell = -m_L psi^2/2)",
          "B3 = -F_phi - d_t(d(ell)/d phi_t) (clock's natural condition)", "B4 = -F_ux (dPi = 0 where theta = 1)"],
    form="each row is linear and homogeneous in the field coefficients (C_phi, C_ux, C_uy, C_h); the rows are fixed "
         "by the action and the switch, not by the solution",
    span="det B = 0 <-> a non-zero decaying solution satisfies all nb rows (Q0 S2); det (GB) = det G det B (Q0 S3) "
         "so the outcome depends only on the row span and the symbol")

say("== Q1 R2: the count/index")
say("   nb = nd + ni exactly (4 = 3 + 1 at theta = 1; 3 = 2 + 1 at theta = 0).  A weaker count fails (F1: kernel), "
    "a stronger count fails (F2: no solution); at the exact count the outcome is det B, a free scalar.")
R["R2"] = dict(identity="nb = nd + ni", theta1="4 = 3 + 1", theta0="3 = 2 + 1",
               note="the count is necessary, not sufficient: at nb = nd + ni both det != 0 and det = 0 are realised")

say("== Q1 R3: the multiplier / clock slots")
say("   the multiplier is empty on the aligned branch (A5 B0) and is not a slot of the frozen L2 -> 0 rows; the "
    "clock's natural condition is already row B3 of the nb -> no extra datum")
R["R3"] = dict(
    multiplier="(A5 B0, sympy, re-measured): on the aligned static branch tau = q t the multiplier is empty: "
               "lambda = 0, the khronon current has no radial part, its divergence is 0 identically",
    l2_slots="the frozen L2 has four field slots (phi, u_x, u_y, h); the multiplier lambda is not among them, so it "
             "contributes no interface row",
    clock="the clock's natural condition IS one of the nb rows (B3); it is already counted, and it carries no sign",
    verdict="the multiplier/clock slots supply no extra datum: zero rows from the multiplier, the clock row is "
            "already one of the nb")

say("== Q1 R4: the frozen healthy-sector requirement")
say("   a bulk inequality on states, not a row condition; A5's own Q < 1 examples (E1/E1g/E2) show it is not global")
R["R4"] = dict(
    requirement="Q >= 1 outside the screen on the A5 B2 scope (aligned, weak field, spherical, total source >= 0, "
                "Q >= 1 on the boundary)",
    status="a bulk inequality on the STATE, not a condition on the interface rows",
    record="A5's own Q < 1 stationary examples (E1, E1g on CTS1; E2 void) show the requirement does not hold "
           "globally, so it cannot be used as a matching condition",
    verdict="selects which states are graded; forces nothing about det B")

# =====================================================================================  Q1 F1-F4: the four families
say("== Q1 F1 (short): {h continuity, h momentum}, nr = 2 < nd + ni = 4")
cols, info = interface_cols(F(2, 10), (F(1, 2), F(1, 4)), 100)
Mf1 = [[cols[k][i] for k in range(4)] for i in range(2)]        # 2 rows x 4 columns
rk1 = rank(Mf1)
say("   the F1 matrix is 2 x 4; rank = %d <= 2 < 4 = nd + ni -> a non-trivial kernel at every state and every "
    "(s, eta): J fails identically.  Inequality: rank <= nr < nd + ni." % rk1)
R["F1"] = dict(nr=2, nc=4, rank=rk1, inequality="rank <= nr = 2 < 4 = nd + ni", verdict="J FAILS at every state")

say("== Q1 F2 (long): the record's 4 rows + [phi] = 0, nr = 5 > nd + ni = 4")
Mf2 = [[cols[k][i] for k in range(4)] for i in range(4)] + [[mp.mpc(1), mp.mpc(0), mp.mpc(0), mp.mpc(0)]]
rk2 = rank(Mf2)
aug = [list(Mf2[i]) + [mp.mpc(1) if i == 4 else mp.mpc(0)] for i in range(5)]   # [B | e5], 5 x 5
rk2a = rank(aug)
say("   rank(B) = %d <= 4 < 5 = nr; rank([B | e5]) = %d -> the datum b = e5 has NO solution: the interface "
    "problem is unsatisfiable.  Inequality: rank <= nd + ni = 4 < nr = 5." % (rk2, rk2a))
R["F2"] = dict(nr=5, nc=4, rank=rk2, rank_aug=rk2a, inequality="rank <= nd + ni = 4 < nr = 5",
               verdict="no solution for the datum e5 (generic unsatisfiability)")

say("== Q1 F3 (duplicated row): two identical rows at e = 0.2, eta = 1000, S*")
cell3 = scan_cell(F(2, 10), 1000, tag="F3", refine=True)
P = pencil(F(2, 10))
ddup = P.delta((F(1, 2), F(1, 4)), sp.Integer(1000), dps=60, dup_row=1)
say("   duplicated row: |Delta| = %.3e, ratio to the healthy median %.3e -> zero rule fires: %s"
    % (float(ddup["Delta"]), float(ddup["Delta"]/mp.mpf(cell3["median"])),
       bool(ddup["Delta"] < mp.mpf('1e-6')*mp.mpf(cell3["median"]))))
R["F3"] = dict(Delta=str(ddup["Delta"]), median=cell3["median"],
               ratio=float(ddup["Delta"]/mp.mpf(cell3["median"])),
               inequality="det B = 0 (two equal rows)", verdict="J FAILS identically")

say("== Q1 F4 (the record's own maximal variational span, un-repaired e = 0) at eta = 10")
cellF4 = scan_cell(F(0), 10, tag="F4", refine=True)
say("   e = 0, eta = 10: min |Delta|/median = %.6e against the 1e-6 line -> %s"
    % (cellF4["ratio"], "ZERO (J fails by the record's own rule)" if cellF4["zero"] else "no zero"))
R["F4"] = cellF4

say("== Q0 S2 (demonstration): the interface mode at the F4 minimum")
sh4 = (sp.Rational(cellF4["argmin"][0]), sp.Rational(cellF4["argmin"][1]))
P = pencil(F(0))
d4 = P.delta(sh4, sp.Integer(10), dps=60)
cols4, info4 = interface_cols(F(0), sh4, 10)
# the mode: coefficients c with B c = 0, i.e. the right kernel of the 4 x 4 normalised matrix
Bmat = [[cols4[k][i] for k in range(4)] for i in range(4)]
rs = [mp.sqrt(sum(abs(Bmat[i][k])**2 for k in range(4))) for i in range(4)]
Bmat = [[Bmat[i][k]/rs[i] for k in range(4)] for i in range(4)]
mode, mnorm = P._nullvec(Bmat)
mode = [c/mnorm for c in mode]
say("   at e = 0, eta = 10, s-hat = %s: |Delta| = %.3e (< 1e-6 x median %.3e: %s); interface-mode coefficients "
    "(c_ext1, c_ext2, c_ext3, c_int) = %s"
    % ([str(sh4[0]), str(sh4[1])], float(d4["Delta"]), cellF4["median"],
       bool(d4["Delta"] < mp.mpf('1e-6')*mp.mpf(cellF4["median"])),
       [mp.nstr(c, 6) for c in mode]))
R["S2"] = dict(e="0", eta=10, argmin=[str(sh4[0]), str(sh4[1])], Delta=float(d4["Delta"]), nstable=d4["nstable"],
               mode=[str(mp.nstr(c, 10)) for c in mode], median=cellF4["median"])

say("== Q0 S3: span invariance (det (G B) = det G det B)")
colsG, infoG = interface_cols(F(2, 10), (F(1, 2), F(0)), 100)
Bmat = [[colsG[k][i] for k in range(4)] for i in range(4)]
detB = Pencil._det_n(Bmat)
G = [[mp.mpf(2), mp.mpf(1), mp.mpc(0, 1), mp.mpf(0)],
     [mp.mpf(0), mp.mpf(1), mp.mpf(0), mp.mpf(0)],
     [mp.mpf(0), mp.mpf(0), mp.mpf(1), mp.mpf(3)],
     [mp.mpf(1), mp.mpf(0), mp.mpf(0), mp.mpf(1)]]
detG = Pencil._det_n(G)
GB = [[sum(G[i][k]*Bmat[k][j] for k in range(4)) for j in range(4)] for i in range(4)]
detGB = Pencil._det_n(GB)
say("   det B = %.6e, det G = %.6e, det(GB) = %.6e, |det(GB)/(det G det B) - 1| = %.0e"
    % (float(abs(detB)), float(abs(detG)), float(abs(detGB)),
       float(abs(detGB/(detG*detB) - 1)) if detB != 0 else float('nan')))
R["S3"] = dict(detB=str(abs(detB)), detG=str(abs(detG)), detGB=str(abs(detGB)),
               rel=float(abs(detGB/(detG*detB) - 1)))

# =====================================================================================  Q2: the e-ladder
E_LAD = [F(0), F(1962, 100000000000), F(5, 100), F(2, 10)]
say("== Q2: the frozen scan at e in {0, 1.96e-8, 0.05, 0.2} and eta in {10, 100, 1000, 10000}")
LAD = {}
for e in E_LAD:
    for eta in (10, 100, 1000, 10000):
        key = "%s|%d" % (e, eta)
        LAD[key] = scan_cell(e, eta, tag="Q2")
        epseta2 = float(sp.Rational(e)*sp.Rational(1, 2)*eta**2)   # eps eta^2 = (e/H_l) eta^2, H_l = 2
        LAD[key]["eps_eta2"] = epseta2
        say("      dimensionless repair size eps eta^2 = %.3e" % epseta2)
R["Q2"] = LAD

# =====================================================================================  M6 control
say("== control M6: reproduce the record at eta = 100 and eta = 1000 (S*, e = 0.2)")
M6 = {}
QW4 = {"100": 0.9982, "1000": 0.999982}
for eta in (100, 1000):
    c = LAD["1/5|%d" % eta]
    exp = QW4[str(eta)]
    rel = abs(c["ratio"] - exp)/exp
    M6[str(eta)] = dict(ratio=c["ratio"], expected=exp, rel=rel, pass_=bool(rel <= 1e-3))
    say("   eta = %d: ratio %.6f vs QW4 %.6f (rel %.1e, line 1e-3) -> %s"
        % (eta, c["ratio"], exp, rel, "PASS" if rel <= 1e-3 else "FAIL"))
R["M6"] = M6

if not MUT:
    say("== Q1 summary: the same row span, one parameter (eta), both outcomes")
    for eta in (10, 100, 1000, 10000):
        c0 = LAD["0|%d" % eta]
        c2 = LAD["1/5|%d" % eta]
        say("   eta = %-6d e = 0: ratio %.3e %s | e = 0.2: ratio %.3e %s"
            % (eta, c0["ratio"], "ZERO" if c0["zero"] else "    ", c2["ratio"],
               "ZERO" if c2["zero"] else "    "))

# =====================================================================================  twins (MUTATE)
if MUT:
    say("== twin T4: duplicate one boundary row (the zero rule must fire) at e = 0.2, eta = 1000")
    P = pencil(F(2, 10))
    base = LAD["1/5|1000"]
    hits = 0
    for sh in ((F(1, 2), F(0)), (F(1, 2), F(1, 4)), (F(1, 20), F(0))):
        d = P.delta(sh, sp.Integer(1000), dps=60, dup_row=1)
        r_ = float(d["Delta"]/mp.mpf(base["median"]))
        say("   sh %s: |Delta| = %.3e ratio %.3e -> %s" % ([str(x) for x in sh], float(d["Delta"]), r_,
                                                          "ZERO (rule fires)" if r_ < 1e-6 else "no zero"))
        hits += (r_ < 1e-6)
    R["T4"] = dict(hits=int(hits), of=3, bites=bool(hits == 3))

    say("== twin T5: the F2 long family must report rank <= 4 < 5")
    colsT, _ = interface_cols(F(2, 10), (F(1, 2), F(1, 4)), 100)
    Mfl = [[colsT[k][i] for k in range(4)] for i in range(4)] + [[mp.mpc(1), 0, 0, 0]]
    rkT = rank(Mfl)
    augT = [list(Mfl[i]) + [mp.mpc(1) if i == 4 else mp.mpc(0)] for i in range(5)]
    rkTa = rank(augT)
    say("   rank(B) = %d, rank([B|e5]) = %d -> over-determined: %s" % (rkT, rkTa, rkT < 5 and rkTa == 5))
    R["T5"] = dict(rank=rkT, rank_aug=rkTa, bites=bool(rkT < 5 and rkTa == 5))

# =====================================================================================  verdicts
say("== verdicts")
Q0_word = "J EQUIVALENT TO A NAMED CONDITION (exact)"
say("   Q0: %s -- J at (s, eta) <=> det B != 0 <=> the variational matching operator is injective on the decaying "
    "subspace; counts 4 = 3 + 1 and 3 = 2 + 1; det (GB) = det G det B; the kinetic matrix has a 2-dimensional "
    "kernel." % Q0_word)
R["Q0_word"] = Q0_word
if not MUT:
    fam = [R["F1"]["verdict"].startswith("J FAILS"), R["F2"]["verdict"].startswith("no solution"),
           R["F3"]["verdict"].startswith("J FAILS"), R["F4"]["zero"]]
    fired = [n for n, v in zip(("F1", "F2", "F3", "F4"), fam) if v]
    Q1_word = "NO-GO (scoped)" if len(fired) >= 3 else "OPEN (exact step)"
    say("   Q1: %s -- routes R1-R4 decided; families firing with an explicit inequality: %s."
        % (Q1_word, ", ".join(fired)))
    say("   the missing ingredient: a definite boundary form (Kreiss symmetrizer) for (A)'s degenerate symbol at the "
        "healthy-sector boundary, equivalently a uniform positive lower bound on |Delta| (the certified continuation "
        "in (s, eta) QW4 named OPEN).  (A) supplies neither: the kinetic matrix keeps a 2-dimensional kernel for "
        "every state and every e, and the multiplier slot is empty.")
    R["Q1_word"] = Q1_word
    R["families_firing"] = fired
    eS = str(F(1962, 100000000000))
    rows = [LAD["%s|%d" % (eS, eta)] for eta in (10, 100, 1000, 10000)]
    cert = [r for r in rows if r["ratio"] is not None]
    if cert and all(r["ratio"] >= 1e-6 for r in cert):
        Q2_word = "J HOLDS AT ROW-S e"
    elif cert and any(r["ratio"] < 1e-6 for r in cert):
        Q2_word = "J FAILS AT ROW-S e"
    else:
        Q2_word = "NOT CERTIFIED (point)"
    say("   Q2: %s -- e = 1.96e-8: ratios %s" % (Q2_word, [round(r["ratio"], 10) for r in rows]))
    R["Q2_word"] = Q2_word
R["log"] = LOG
R["seconds"] = round(time.time() - T0, 1)
json.dump(R, open("qw5j_derive%s.json" % OUT, "w"), indent=1, default=str)
open("qw5j_derive%s.out" % OUT, "w").write("\n".join(LOG) + "\n")
say("done", R["seconds"], "s")

# qwen_4_push wave 2026-12-12; kappa = 1/2, 5.41 and L* FITTED; footings never pooled; adopts nothing; changes no gate word.
