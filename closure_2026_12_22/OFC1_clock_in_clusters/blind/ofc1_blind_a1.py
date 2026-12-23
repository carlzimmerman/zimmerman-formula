"""OFC1 addendum A1, blind program. Uses the functions of this folder's first blind program, which is unchanged.
A(R) = max(D(R), E(R), 0), E = ln[M_c(Rref)/M_c(R)] below Rref. Q1 = min A over R; Q2 = min A where mu(R) is in the galaxies' window."""
import os, sys, json
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
MODE = "SABOTAGE" if "--sabotage" in sys.argv else "CHECKS" if "--checks" in sys.argv else ""
import ofc1_blind as B
from ofc1_blind import np, G, LG, RG, FOOT, NAMES, fields, draws, at, load, brentq, solve_ivp, lawg, AU, MERG, DATA
WIN = {"canonical": (2.28, 3.52), "alt": (2.58, 3.35)}
NS = 400; lines = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); lines.append(s)

def pick(D, E, mu, win):
    A = np.maximum(np.maximum(D, E), 0); j1 = A.argmin(-1)
    inn = (mu >= win[0]) & (mu <= win[1]); none = ~inn.any(-1)
    j2 = np.where(inn, A, np.inf).argmin(-1)
    j3 = np.maximum(np.maximum(win[0]-mu, mu-win[1]), 0).argmin(-1); j2 = np.where(none, j3, j2)
    return A, j1, j2, none
def ana(F, a0, rc, R2, Rref, win):
    """values for every draw: Q1, Q2, and details of draw 0"""
    lo = max(0.15, rc)
    D, R, mu = B.Dfun(F, a0, rc, R2, lo); k = (RG >= lo*0.9999) & (RG <= R2*1.0001); lc = np.log(F[2])
    E = np.where(R < Rref, at(lc, Rref)[:, None]-lc[:, k], 0.)
    A, j1, j2, none = pick(D, E, mu, win); i = np.arange(len(A)); d = lambda j: dict(R=R[j[0]], mu=mu[0, j[0]], D=D[0, j[0]], E=E[0, j[0]])
    return A[i, j1], A[i, j2], d(j1), d(j2), bool(none[0])

# standing halo, faster solver than the first program's, same equations
def stand(c, a0, mu, psi0):
    lb = np.logaddexp(c["gas"], c["star"]); b0 = np.exp(lb[0]); L0, dL = LG[0], LG[1]-LG[0]
    def fb(r):
        if r <= RG[0]: return b0*(r/RG[0])**2
        x = (np.log(r)-L0)/dL; i = min(int(x), len(LG)-2); return np.exp(lb[i]+(x-i)*(lb[i+1]-lb[i]))
    def rhs(r, y): return [-lawg(G*(y[1]+fb(r))/r**2, a0), mu*mu*max(y[0], 0.)*r*r/G]
    ev = lambda r, y: y[0]; ev.terminal = True; ev.direction = -1; r0 = 1e-4
    s = solve_ivp(rhs, (r0, 8), [psi0, mu**2*psi0*r0**3/3/G], events=ev, dense_output=True, rtol=1e-8, atol=[1e-2, 1e3], max_step=0.05)
    Re = s.t[-1]; Mc = s.sol(np.minimum(RG, Re))[1]
    return np.log(lawg(G*(Mc+np.exp(lb))/RG**2, a0)*RG**2/G), Re, Mc
def planted(c, a0, target, Rt, mu=3.2):
    f = lambda q: np.log(at(stand(c, a0, mu, np.exp(q))[2], Rt)/target)
    a, b = np.log(2e5), np.log(3e8); fa, fb_ = f(a), f(b)
    q = a if fa > 0 else b if fb_ < 0 else brentq(f, a, b, xtol=1e-3)
    lm, Re, _ = stand(c, a0, mu, np.exp(q)); return lm, Re, not fa <= 0 <= fb_
def cold0(c, a0): return fields(c["FORW"][None], c["gas"][None], c["star"][None], a0)[2]
def plants(C, a0):
    out = {}
    for n in NAMES:
        c = dict(C[n]); c["FORW"], c["Re"], c["miss"] = planted(c, a0, at(cold0(c, a0), c["R500"])[0], c["R500"]); out[n] = c
    return out
def F_all(C, a0, seed, nd=NS):
    return {n: fields(*draws(C[n], np.random.default_rng([seed, i]), "FORW", nd), a0) for i, n in enumerate(NAMES)}
def score(C, FN, FR, a0, win, rc=0.1, ref="R500", only=None, common=0.2):
    ns = [n for n in NAMES if not only or n in only]
    an = {n: ana(FN[n], a0, rc, C[n]["R200"], C[n][ref], win) for n in ns}
    ar = {n: ana(FR[n], a0, rc, C[n]["R200"], C[n][ref], win) for n in ns}; res = {}
    for q in (0, 1):
        fake = np.array([an[n][q][1:] for n in ns]); real = np.array([ar[n][q][0] for n in ns])
        off = fake.mean(); sc = fake.mean(0).std(); s = (real.mean()-off)/np.hypot(sc, common)
        own = np.maximum(fake.std(1), np.array([ar[n][q][1:].std() for n in ns])); ex = real-fake.mean(1)
        n2 = int((ex > 2*np.hypot(own, common)).sum()); n2o = int((ex > 2*own).sum())
        word = "SHUT" if s >= 5 and n2 >= np.ceil(.75*len(ns)) else "WINDOW" if s < 3 else "CANNOT TELL"
        res["Q%d" % (q+1)] = dict(word=word, mean=real.mean(), offset=off, scatter=sc, sig=s, n2=n2, n2own=n2o, N=len(ns),
            cl={n: dict(A=real[i], e=own[i], off=fake[i].mean(), above=bool(ex[i] > 2*np.hypot(own[i], common)), outside=ar[n][4] and q == 1, **ar[n][2+q]) for i, n in enumerate(ns)})
    return res
def tell(lab, r, base=None):
    s = "%-26s" % lab
    for q in ("Q1", "Q2"):
        x = r[q]; s += " | %s %.3f off %.3f sc %.3f (%.1f) %d/%d %s%s" % (q, x["mean"], x["offset"], x["scatter"], x["sig"], x["n2"], x["N"], x["word"], " <-CHANGES" if base and x["word"] != base[q]["word"] else "")
    P(s)
def change(C, f):
    o = {}
    for n in NAMES: o[n] = dict(C[n]); f(o[n])
    return o
def nfwfaces(C, a0, win):
    for n in ("A1795", "A2142"):
        c = dict(C[n]); M, R2 = B.nfw(1e15, 4); lm = B.plant(c, M, a0); r5 = (B.Mover(lm)/(4*np.pi/3*500*B.RHOC))**(1/3)
        q = ana(fields(lm[None], c["gas"][None], c["star"][None], a0), a0, .1, R2, r5, win)
        P("NFW 1e15 c 4, ordinary matter of %s, R500 %.2f: Q1 %.3f at R %.2f mu %.2f; Q2 %.3f at R %.2f mu %.2f (D %.2f E %.2f)%s" % (n, r5, q[0][0], q[2]["R"], q[2]["mu"], q[1][0], q[3]["R"], q[3]["mu"], q[3]["D"], q[3]["E"], " no R in the window" if q[4] else ""))
def checks(C):
    ok = True
    for f, a0 in FOOT.items():
        P("== checks", f); Z = plants(C, a0)
        for n, c in Z.items():
            F = fields(c["FORW"][None], c["gas"][None], c["star"][None], a0); D, R, mu = B.Dfun(F, a0, .1, 3.5, .15); lc = np.log(F[2][0])
            De = np.interp(c["Re"], R, D[0]); Ee = max(0, at(lc, c["R500"])-np.interp(np.log(c["Re"]), LG, lc)) if c["Re"] < c["R500"] else 0.
            Ae = max(De, Ee, 0); q = ana(F, a0, .1, c["R200"], c["R500"], WIN[f]); good = Ae < .03 and abs(De) < .03 and q[0][0] < .03 and q[1][0] < .03; ok &= bool(good)
            P("  %-8s edge %.2f: A there %.4f (D %+.4f); Q1 %.4f, Q2 %.4f at mu %.2f %s%s" % (n, c["Re"], Ae, De, q[0][0], q[1][0], q[3]["mu"], "ok" if good else "FAIL", " depth not reached" if c["miss"] else ""))
        nfwfaces(C, a0, WIN[f])
    P("ALL CHECKS PASS" if ok else "A CHECK FAILED"); return 0 if ok else 2

def clash(a0, win, seed=11):
    T = {}
    for l in open(os.path.join(DATA, "clash_rar_tian2020_fig2.tsv")):
        q = l.split("\t")
        if len(q) == 7 and q[0].strip().isdigit(): T.setdefault(q[1].strip(), []).append([float(z) for z in q[2:]])
    L10 = np.log(10); names = [n for n in sorted(T) if n not in MERG]; real, fake, own, det = [], [], [], {}
    def study(r, lgt, lgb):
        L = np.log(r); rl = r[-1]; f = lambda y: np.where(LG > L[-1], y[:, -1:]+L[-1]-LG, np.array([np.interp(LG, L, z) for z in y]))
        g, b = np.exp(f(lgt)), np.exp(f(lgb)); V = B.cum(g, g[:, :1]*RG[0]); J = B.cum(RG**2*V, g[:, :1]*RG[0]**4/4)
        src = RG**2/G*g*g/(a0+g); cold = np.maximum(src-RG**2*b/G, .01*src); lc = np.log(cold)
        k = (RG >= .1499) & (RG <= 2.0); R = RG[k]; Rm = np.minimum(R, rl); x = np.minimum(LG[k], L[-1])
        xi = (x-LG[0])/(LG[1]-LG[0]); i = np.minimum(xi.astype(int), len(LG)-2); t = xi-i
        lcm = lc[:, i]*(1-t)+lc[:, i+1]*t; Jm = J[:, i]*(1-t)+J[:, i+1]*t
        Im = Rm**3/3*V[:, k]-Jm; D = at(lc, .1)[:, None]-np.log(1e-3/3*V[:, k]-at(J, .1)[:, None])-lcm+np.log(Im)
        E = np.where(R < rl, at(lc, rl)[:, None]-lcm, 0.); mu = np.sqrt(G*np.exp(lcm)/Im)
        A, j1, j2, no = pick(D, E, mu, win); n = np.arange(len(A)); return A[n, j1], A[n, j2], R[j1[0]], R[j2[0]], mu[0, j2[0]], at(cold, rl)[0]
    for i, n in enumerate(names):
        t = np.array(sorted(T[n])); r = t[:, 0]/1e3; rng = np.random.default_rng([seed, i])
        z = lambda y, e: np.vstack([y, y+e*rng.standard_normal((NS, len(y)))])
        lgt, lgb = t[:, 2]*L10+np.log(AU), t[:, 1]*L10+np.log(AU); et, eb = t[:, 4]*L10, t[:, 3]*L10
        a = study(r, z(lgt, et), z(lgb, eb))
        c = dict(gas=np.interp(LG, np.log(r), lgb)+2*LG-np.log(G), star=np.full(len(LG), np.log(1e3)))
        c["gas"] = np.where(LG > np.log(r[-1]), lgb[-1]+2*np.log(r[-1])-np.log(G), c["gas"])
        lm, Re, miss = planted(c, a0, a[5], r[-1]); gp = np.interp(np.log(np.maximum(r, RG[0])), LG, lm-2*LG)+np.log(G)
        b = study(r, z(gp, et), z(lgb, eb))
        real.append([a[0][0], a[1][0]]); fake.append([b[0][1:], b[1][1:]]); own.append([max(a[q][1:].std(), b[q][1:].std()) for q in (0, 1)])
        det[n] = dict(Q1=a[0][0], Q2=a[1][0], R1=a[2], R2=a[3], mu2=a[4], miss=miss)
    real, fake = np.array(real), np.array(fake); o = {}
    for q in (0, 1):
        m = fake[:, q].mean(0); o["Q%d" % (q+1)] = dict(mean=real[:, q].mean(), offset=m.mean(), scatter=m.std(), sig=(real[:, q].mean()-m.mean())/np.hypot(m.std(), .2), N=len(names))
    o["cl"] = det; return o

def main():
    C = load(); J = {}
    if MODE == "CHECKS": return checks(C), J
    if MODE == "SABOTAGE":
        for f, a0 in FOOT.items():
            Z = plants(C, a0); r = score(Z, F_all(Z, a0, 21), F_all(Z, a0, 22), a0, WIN[f]); tell("SABOTAGE "+f, r)
        P("planted data, not a result"); return 1, J
    nulls = {}
    for f, a0 in FOOT.items():
        Z = plants(C, a0); FN = F_all(Z, a0, 21); nulls[f] = FN
        s = score(Z, FN, FN, a0, WIN[f]); P("null draws", f, ": Q1 offset %.3f scatter %.3f; Q2 offset %.3f scatter %.3f; depth not reached: %s" % (s["Q1"]["offset"], s["Q1"]["scatter"], s["Q2"]["offset"], s["Q2"]["scatter"], [n for n in Z if Z[n]["miss"]] or "none"))
    for f, a0 in FOOT.items():
        w = WIN[f]; FN = nulls[f]; FR = F_all(C, a0, 23); P("\n================", f, "================"); r = score(C, FN, FR, a0, w)
        tell("RESULT", r); P("above without the common 0.2: Q1 %d, Q2 %d" % (r["Q1"]["n2own"], r["Q2"]["n2own"]))
        for n in NAMES:
            x, y = r["Q1"]["cl"][n], r["Q2"]["cl"][n]
            P("  %-8s Q1 %.2f+-%.2f R %.2f mu %.2f | Q2 %.2f+-%.2f D %.2f E %.2f R %.2f mu %.2f%s%s" % (n, x["A"], x["e"], x["R"], x["mu"], y["A"], y["e"], y["D"], y["E"], y["R"], y["mu"], "" if y["above"] else " not above", " NO R IN WINDOW" if y["outside"] else ""))
        rows = {}
        def row(lab, q): rows[lab] = q; tell("row "+lab, q, r)
        S = lambda **k: score(C, FN, FR, a0, k.pop("win", w), **k)
        row("R200 in E", S(ref="R200"))
        for rc in (.05, .15, .2): row("core %d kpc" % round(rc*1e3), S(rc=rc))
        def alter(fn, seed=21):
            K = change(C, fn); Z = plants(K, a0); return score(K, F_all(Z, a0, seed), F_all(K, a0, 23), a0, w)
        row("stars twice", alter(lambda c: c.update(star=c["star"]+np.log(2))))
        row("core mass -20%", alter(lambda c: c.update(FORW=B.lower(c["FORW"], .1))))
        row("without A2319", S(only=[n for n in NAMES if n != "A2319"])); row("measured stars only", S(only=[n for n in NAMES if C[n]["meas"]]))
        row("NFW column", alter(lambda c: c.update(FORW=c["NFW"], eFORW=c["eNFW"]))); row("common 0.3", S(common=.3))
        row("window 20% wider", S(win=(w[0]*.8, w[1]*1.2)))
        cl = clash(a0, w); fr = {q: [k for k, x in rows.items() if x[q]["word"] != r[q]["word"]] for q in ("Q1", "Q2")}
        for q in ("Q1", "Q2"):
            x = cl[q]; P("CLASH %s: N %d mean %.3f offset %.3f scatter %.3f (%.1f errors)" % (q, x["N"], x["mean"], x["offset"], x["scatter"], x["sig"]))
            if x["sig"] < 3 and r[q]["word"] == "SHUT": fr[q].append("CLASH")
        P("   " + "  ".join("%s %.2f/%.2f" % (n, x["Q1"], x["Q2"]) for n, x in cl["cl"].items()), " depth not reached:", [n for n, x in cl["cl"].items() if x["miss"]] or "none")
        for q in ("Q1", "Q2"): P(q, r[q]["word"], "FRAGILE: "+", ".join(fr[q]) if fr[q] else "not fragile")
        P("-- extra rows, no vote"); main_rows = rows; rows = {}
        for u in (4.5, 5.5, 6.5): row("window up to %.1f" % u, S(win=(w[0], u)))
        t = np.clip((LG-np.log(.1))/np.log(3), 0, 1); row("core mass -40%", alter(lambda c: c.update(FORW=c["FORW"]+np.log(.6+.4*t))))
        row("outer mass -20% at R500", alter(lambda c: c.update(FORW=c["FORW"]+np.log(1-.2*np.clip((LG-np.log(.3))/(np.log(c["R500"]/.3)), 0, 1)))))
        J[f] = dict(result=r, rows=main_rows, extra=rows, CLASH=cl, fragile=fr)
    return 0, J
if __name__ == "__main__":
    rc, J = main(); out = os.path.join(HERE, "ofc1_blind_a1"+("_"+MODE if MODE else ""))
    P("\nOFC1 addendum A1, blind program, DESIGNED AFTER THE RESULT; information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
    open(out+".out", "w").write("\n".join(lines)+"\n")
    if J: J["end"] = "information only; adopts nothing; changes no gate word"; json.dump(J, open(out+".json", "w"), indent=1, default=float)
    sys.exit(rc)
