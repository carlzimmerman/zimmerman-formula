"""HCK1 A3: P18M items 1-4 (frozen criteria FROZEN_CRITERIA_A3.md). MUTATE: env HCK1A3_MUTATE=1 swaps the law
reader -2p(1-p)/((2-p)p') for the deep-MOND formula -p(1-p)/p' in item 1."""
import os, json, math
import sympy as sp
import mpmath as mp

MUT = os.environ.get("HCK1A3_MUTATE") == "1"
mp.mp.dps = 40
out = {"mutate": MUT}
def say(*a): print(*a, flush=True)

G, c, Msun, pc, AU = 6.674e-11, 2.998e8, 1.989e30, 3.0857e16, 1.496e11
Mpc = 1e6*pc
FOOT = {"canonical": dict(a0=9.3603e-11, Ls=21.7*pc, mu_const=8.890e6/Mpc, mu_cts=1.00/Mpc),
        "alt": dict(a0=1.1312e-10, Ls=22.9*pc, mu_const=8.889e6/Mpc, mu_cts=0.765/Mpc)}

# ============================================================ ITEM 1
say("== ITEM 1: switch tied to L*")
r, s, M = sp.symbols("r s M", positive=True)
y = s**2/r**2
x = y/2 + sp.sqrt(y**2/4 + y)
p = x/(1 + x)
dp = sp.diff(p, r)
reader = (-p*(1 - p)/dp) if MUT else (-2*p*(1 - p)/((2 - p)*dp))
ok_law = sp.simplify(reader - r) == 0
say("S1a law reader equals r exactly on the law (symbolic):", ok_law)
out["S1a_law_reader_exact"] = bool(ok_law)
# law relation check x^2 = x y + y
say("    law x^2 - x y - y =", sp.simplify(x**2 - x*y - y))

# S1b Schwarzschild Kretschmann reader (Riemann computed here)
t_, th, ph = sp.symbols("t theta phi")
f = 1 - 2*M/r
coords = [t_, r, th, ph]
g = sp.diag(-f, 1/f, r**2, r**2*sp.sin(th)**2)
gi = g.inv()
Gam = [[[sp.simplify(sum(gi[a, d]*(sp.diff(g[d, b], coords[cc]) + sp.diff(g[d, cc], coords[b])
         - sp.diff(g[b, cc], coords[d])) for d in range(4))/2) for cc in range(4)] for b in range(4)] for a in range(4)]
def Riem(a, b, cc, d):   # R^a_{b c d}
    e = sp.diff(Gam[a][b][d], coords[cc]) - sp.diff(Gam[a][b][cc], coords[d])
    e += sum(Gam[a][cc][k]*Gam[k][b][d] - Gam[a][d][k]*Gam[k][b][cc] for k in range(4))
    return sp.simplify(e)
R = {}
for a in range(4):
    for b in range(4):
        for cc in range(4):
            for d in range(cc+1, 4):
                v = Riem(a, b, cc, d)
                if v != 0:
                    R[(a, b, cc, d)] = v; R[(a, b, d, cc)] = -v
Rdown = {(a, b, cc, d): sum(g[a, e]*R.get((e, b, cc, d), 0) for e in range(4)) for (a, b, cc, d) in R}
Kr = 0
for (a, b, cc, d), v in Rdown.items():
    Kr += v*v*gi[a, a]*gi[b, b]*gi[cc, cc]*gi[d, d]
Kr = sp.simplify(Kr)
J = sp.simplify(gi[1, 1]*sp.diff(sp.log(Kr), r)**2)
rg = 6/sp.sqrt(J + 72*sp.sqrt(Kr/48))
ok_g = sp.simplify(rg - r) == 0
say("S1b Kretschmann =", Kr, "; |grad ln Kr|^2 =", sp.factor(J), "; reader r_g == r:", ok_g)
out["S1b"] = {"Kretschmann": str(Kr), "J": str(sp.factor(J)), "reader_exact": bool(ok_g)}

# S1c numeric uniqueness scan (independent: mpmath derivatives of the physical profiles)
def law_p(rr, Mk, a0):
    yN = G*Mk/(rr**2*a0)
    xx = yN/2 + mp.sqrt(yN**2/4 + yN)
    return xx/(1 + xx)
def psi_out(rr, Mk, a0):
    pp = law_p(rr, Mk, a0); d = mp.diff(lambda q: law_p(q, Mk, a0), rr)
    return (-pp*(1-pp)/d) if MUT else (-2*pp*(1-pp)/((2-pp)*d))
def psi_in(rr, Mk):
    m = G*Mk/c**2
    Kv = 48*m**2/rr**6
    Jv = (1 - 2*m/rr)*(mp.diff(lambda q: mp.log(48*m**2/q**6), rr))**2
    return 6/mp.sqrt(Jv + 72*mp.sqrt(Kv/48))
scan = []
worst = 0
for name, F in FOOT.items():
    Ls, a0 = mp.mpf(F["Ls"]), mp.mpf(F["a0"])
    for Mk in [0.1, 1, 10, 1e3, 1e5, 1e6]:
        Mkg = mp.mpf(Mk)*Msun
        rin = [Ls*q for q in (mp.mpf("1e-6"), mp.mpf("0.01"), mp.mpf("0.5"), mp.mpf("0.999999"))]
        rout = [Ls*q for q in (mp.mpf("1.000001"), mp.mpf(2), mp.mpf(100))]
        in_ok = all(psi_in(q, Mkg) < Ls for q in rin)
        out_ok = all(psi_out(q, Mkg, a0) > Ls for q in rout)
        dev_in = abs(psi_in(Ls, Mkg)/Ls - 1); dev_out = abs(psi_out(Ls, Mkg, a0)/Ls - 1)
        worst = max(worst, float(dev_in), float(dev_out))
        scan.append({"footing": name, "M_Msun": Mk, "inside_screened": bool(in_ok), "outside_unscreened": bool(out_ok),
                     "dev_in": float(dev_in), "dev_out": float(dev_out)})
        say(f"  {name} M = {Mk:g} Msun: inside Psi < L* {in_ok}, outside Psi > L* {out_ok}, |Psi_in(L*)/L* - 1| = "
            f"{float(dev_in):.2e}, |Psi_out(L*)/L* - 1| = {float(dev_out):.2e}")
tied = all(e["inside_screened"] and e["outside_unscreened"] for e in scan) and worst <= 1e-6
say("S1c tied to L* within 1e-6 for all masses, both footings:", tied, " worst deviation", f"{worst:.2e}")
out["S1c"] = {"scan": scan, "worst": worst, "tied": bool(tied)}
if MUT:
    say("MUTATE: reader -p(1-p)/p' ->", "FAILS tolerance (bites)" if not tied else "passes (no bite)")
    json.dump(out, open("hck1_a3_MUTATE.json", "w"), indent=1, default=str); raise SystemExit

# W_P no-go (numeric illustration): interior P = 0 -> every W_P scalar constant; so R = L* and R = 2 L* both consistent
say("S1d W_P: on P14's interior p = 0 identically, so a W_P scalar is one constant there; any R >= L* is consistent"
    " (Lean HCK1A3.L1_no_unique).")

# Embedded (beside): Sun 8.2 kpc from a 1e11 Msun point galaxy, reader at r = L* on the axis, law on |g_N total|
emb = []
for name, F in FOOT.items():
    Ls, a0 = mp.mpf(F["Ls"]), mp.mpf(F["a0"])
    Mg, Rg = mp.mpf("1e11")*Msun, mp.mpf(8200)*pc
    for side, sgn in [("toward GC", -1), ("away", +1)]:
        def ptot(q):   # Sun at 0, GC at -Rg on the axis; point at x = sgn*q; law on |g_N total|
            xq = sgn*q
            gvec = -G*Msun*xq/abs(xq)**3 - G*Mg*(xq + Rg)/abs(xq + Rg)**3
            yN = abs(gvec)/a0; xx = yN/2 + mp.sqrt(yN**2/4 + yN); return xx/(1 + xx)
        pp = ptot(Ls); d = mp.diff(ptot, Ls)
        psi = -2*pp*(1-pp)/((2-pp)*d)
        emb.append({"footing": name, "side": side, "Psi_over_Lstar": float(psi/Ls)})
        say(f"  embedded {name} {side}: Psi_P(L*)/L* = {float(psi/Ls):.3e}  (tied would be 1)")
out["S1e_embedded"] = emb

# ============================================================ ITEM 2: R1
say("== ITEM 2: R1 strong coupling")
say("reading (i): P14 replaces the P-sector inside by P = 0; P fluctuation modes inside: 0; clock pair pure gauge (A2):"
    " no interacting clock mode, Lambda_s = infinity")
pP, a0s, Ks = sp.symbols("p a0 K", positive=True)
KWp = a0s*pP/(a0s - pP)
say("    K W'(K|P|) at P = 0:", KWp.subs(pP, 0), "-> leaf equation forces |A| = 0; P = 0 is not an (A) state where A != 0")
A0, dl, dt_ = sp.symbols("A0 dl dt", positive=True)
u = sp.symbols("u", positive=True)
Jf = lambda Amag: (a0s**2/Ks)*(Amag/a0s - sp.log(1 + Amag/a0s))
eps = sp.symbols("eps")
Jexp = sp.expand(sp.series(Jf(sp.sqrt((A0 + eps*dl)**2 + (eps*dt_)**2)), eps, 0, 4).removeO())
c2l = sp.simplify(Jexp.coeff(eps, 2).coeff(dl, 2)); c2t = sp.simplify(Jexp.coeff(eps, 2).coeff(dt_, 2))
c3 = sp.expand(Jexp.coeff(eps, 3))
c3lll = sp.simplify(c3.coeff(dl, 3)); c3ltt = sp.simplify(c3.coeff(dl, 1).coeff(dt_, 2))
say("    c2 long =", sp.factor(c2l), "; c2 trans =", sp.factor(c2t))
say("    c3 lll =", sp.factor(c3lll), "; c3 ltt =", sp.factor(c3ltt))
say("    J'' > 0 and J'/A > 0: Hessian positive, no ghost in reading (ii)")
hbarc = 1.97327e-7   # eV m
Mpl = 1.22089e28     # eV
lam_rows = []
for name, F in FOOT.items():
    a0eV = F["a0"]/c**2*hbarc
    Kn = 4*math.pi/Mpl**2
    envs = {"Sun surface": G*Msun/6.957e8**2, "Mercury": G*Msun/(0.387*AU)**2, "Earth": G*Msun/AU**2,
            "Mars": G*Msun/(1.524*AU)**2, "Double Pulsar orbit": G*2.59*Msun/8.8e8**2,
            "NS surface": G*1.4*Msun/1e4**2}
    yL = G*Msun/(F["Ls"]**2*F["a0"]); envs["Sun at L*"] = F["a0"]*(yL/2 + math.sqrt(yL**2/4 + yL))
    for env, gS in envs.items():
        geV = gS/c**2*hbarc
        sub = {a0s: a0eV, Ks: Kn, A0: geV}
        C2l, C2t = float(c2l.subs(sub)), float(c2t.subs(sub))
        C3l, C3m = abs(float(c3lll.subs(sub))), abs(float(c3ltt.subs(sub)))
        Ll = math.sqrt(C2l**1.5/C3l); Lm = math.sqrt(math.sqrt(C2l)*C2t/C3m)
        Lam = min(Ll, Lm); ell = hbarc/Lam
        lam_rows.append({"footing": name, "env": env, "g": gS, "Lambda_eV": Lam, "length_m": ell})
        say(f"    (ii) {name} {env}: g = {gS:.3e}, Lambda_s = {Lam:.3e} eV, 1/Lambda_s = {ell:.3e} m")
worst_len = max(rw["length_m"] for rw in lam_rows)
say(f"reading (ii) longest 1/Lambda_s = {worst_len:.3e} m vs 1e4 m: {'SAFE' if worst_len < 1e4 else 'UNSAFE'};"
    f" vs 50 micrometres (beside): {'below' if worst_len < 5e-5 else 'above'}")
out["R1"] = {"reading_i": "no interacting clock mode", "reading_ii": lam_rows, "worst_length_m": worst_len}

# ============================================================ ITEM 3: H3
say("== ITEM 3: H3 symbols")
X, aa, sS, Q = sp.symbols("X a s Q", positive=True)
fX = aa*(sp.sqrt(X) - 1)**2
f1, f2 = sp.diff(fX, X), sp.diff(fX, X, 2)
noghost = sp.simplify(f1 + 2*X*f2); cs2 = sp.simplify(f1/(f1 + 2*X*f2))
say("K(Q): f' =", sp.simplify(f1.subs(X, Q**2)), "; f' + 2X f'' =", noghost, "; c_s^2 =", sp.simplify(cs2.subs(X, Q**2)))
say("with (1-s): c_s^2 =", sp.simplify(((1-sS)*f1)/((1-sS)*(f1 + 2*X*f2)) - cs2), "+ unchanged; no-ghost (1-s) a")
# J regularises: omega^2 (a_eff + c2t k^2) = a_eff (1 - 1/Q) k^2 -> bounded growth for Q < 1
k = sp.symbols("k", positive=True); c2s = sp.symbols("c2", positive=True)
w2 = aa*(1 - 1/Q)*k**2/(aa + c2s*k**2)
say("dispersion with the J term (principal part, flat): omega^2 =", w2, "; k -> oo limit:", sp.limit(w2, k, sp.oo))
say("junction: the Lopatinskii condition at Sigma is NOT checked; (A)'s nonlinear hyperbolic-elliptic estimate is not in"
    " the record -> H3 NOT DECIDED; no unbounded short-wavelength growth found (not ILL-POSED)")
out["H3"] = {"cs2": str(sp.simplify(cs2.subs(X, Q**2))), "noghost": str(noghost), "w2_limit": str(sp.limit(w2, k, sp.oo))}

# ============================================================ ITEM 4: H4
say("== ITEM 4: H4 boundary stress")
rows = []
Rgal = 8200*pc
for name, F in FOOT.items():
    Ls = F["Ls"]
    for br, mu in [("constant", F["mu_const"]), ("CTS1", F["mu_cts"])]:
        for conv in ["isolated", "embedded"]:
            for case, Ff, e2 in [("bound", 10.0, 1.0), ("central", 1.0, 2*(Ls/Rgal)**2)]:
                res = {"footing": name, "branch": br, "conv": conv, "case": case}
                for sys_, Msys, rr, gorb in [("Sun", Msun, 1.524*AU, None), ("Double Pulsar", 2.59*Msun, 8.8e8, G*2.59*Msun/8.8e8**2)]:
                    dQ = G*Msys/(c**2*Ls) if conv == "isolated" else 1.7e-6
                    LK = mu**2*c**4*dQ**2/(8*math.pi*G)
                    mL = Ff*4*math.pi*Ls**3*LK/c**2
                    tid = G*mL*e2*rr/Ls**3
                    if sys_ == "Sun":
                        q2 = G*mL*e2/Ls**3
                        res.update(LK=LK, mL_Msun=mL/Msun, mars=tid, mars_ratio=tid/1.4e-15, G1=q2, G1_ratio=q2/5.2e-27)
                    else:
                        res.update(psr_rel=tid/gorb, psr_ratio=(tid/gorb)/1.3e-4)
                res["pass"] = res["mars_ratio"] <= 1 and res["G1_ratio"] <= 1 and res["psr_ratio"] <= 1
                rows.append(res)
                say(f"  {name} {br} {conv} {case}: L_K = {res['LK']:.2e} J/m^3, m_L = {res['mL_Msun']:.2e} Msun, Mars "
                    f"{res['mars_ratio']:.2e} of bound, G1 {res['G1_ratio']:.2e}, pulsar tidal {res['psr_ratio']:.2e}; "
                    f"gamma - 1 = 0, alpha-hat = 0 -> {'PASS' if res['pass'] else 'FAIL'}")
words = {}
for br in ["constant", "CTS1"]:
    bpass = all(rw["pass"] for rw in rows if rw["branch"] == br and rw["case"] == "bound")
    cfail = any(not rw["pass"] for rw in rows if rw["branch"] == br and rw["case"] == "central")
    words[br] = "PASSES" if bpass else ("FAILS" if cfail else "NOT DECIDED")
    say(f"H4 {br} branch: {words[br]}")
out["H4"] = {"rows": rows, "words": words}
json.dump(out, open("hck1_a3.json", "w"), indent=1, default=str)
say("done")
