"""OPR8B step 1 and 2: halos, far amplitude and C (two-body force over the formula) for one theta, with checks (a) to (d). python3 -B fall_table.py <theta> -> scratch table_<theta>.npz, fall_table_<theta>.out
C0(Q, D): both galaxies carry the whole charge Q inside Re = min(largest halo with that charge, 0.35 D), at least 1.15 sqrt(Q) (flux below 1). Halos that reach past d/2 are cut in the replay (DEPARTURES.md, D1). kappa = 1/2, 5.41 and L* FITTED; adopts nothing."""
import sys, os; sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); from fall_core import *
SC = os.environ["OPR8B_SCRATCH"]; th = float(sys.argv[1]); OUT = []; bad = 0
def P(s): print(s, flush=True); OUT.append(s)
def ck(ok, s): global bad; bad += not ok; P(("PASS " if ok else "FAIL ") + s)
KM = 6.6743e-11 * 1.98892e30 / 3.0856776e19 ** 2; A0 = dict(canonical=9.3603e-11, alt=1.1312e-10); fam = Family(th, store=SC); lm = np.linspace(math.log(1e-8), math.log(6.), 70); H = np.array([fam.halo(math.exp(l)) for l in lm]); n1 = int(np.argmax(H[:, 1])) + 1
def lawprof(Q, Re): f = Q / Re ** 2; m = Q * f / (1 - f); return lambda r: (lambda u: r * r * u / (1 + u))(law(m / np.maximum(r, 1e-9) ** 2))
def rbig(Q): return float(np.exp(np.interp(math.log(Q), np.log(H[:n1, 1]), np.log(H[:n1, 0]))))
def pair(Q, D, al, Re=None, PT=None, prof=None):
    x = np.exp(np.linspace(math.log(math.sqrt(Q) * 1.02), math.log(24), 400)); u, S = fam.field(Q, x); g = lambda r: np.interp(np.log(np.maximum(r, 1e-9)), np.log(x), S); Re = max(min(rbig(Q), .35 * D), 1.15 * math.sqrt(Q)) if Re is None else Re; p = Pair(D, prof or lawprof(Q, Re), Re, th, al=al, guess=g, PT=PT); A = float(fam.amp(Q)) * Q; return p, A * A * (1 + D) * math.exp(-D) / D ** 2, Re
if __name__ == "__main__":
    for f, a0 in A0.items():
        for mu in (2, 3.5, 6.3, 10, 16): q = [fam.halo(KM * 10 ** l / a0 * (mu / 1e3) ** 2) for l in (9, 10, 11, 11.5, 12)]; P(f"theta {th:g} {f:9s} mu {mu:4g}: edge kpc (held charge over ordinary mass; amp) at 1e9, 1e10, 1e11, 3e11, 1e12: " + "  ".join(f"{R/mu*1e3:.1f} ({Q/(KM*10**l/a0*(mu/1e3)**2):.1f}; {float(fam.amp(Q)) if Q else 0:.2f})" for (R, Q), l in zip(q, (9, 10, 11, 11.5, 12))))
    v = []                                                                                     # (a) key off, small charge
    for D in (.3, 1., 4.): Q = 1e-6; Re = min(.004, D / 3); p = Pair(D, lawprof(Q, Re), Re, th, key=False, al=.16, guess=lambda r: Q * np.exp(-np.maximum(r, .003)) / np.maximum(r, .003)); v.append(p.f_mid() / (Q * Q * (1 + D) * math.exp(-D) / D ** 2))
    ck(max(abs(x - 1) for x in v) < .03, f"(a) key off, small charge: force over the Yukawa formula at mu d 0.3, 1, 4: {np.round(v, 4).tolist()}")
    w1, w2, w3 = 0, 0, 0
    for Q, D in ((.002, .3), (.02, 1.), (.02, 3.), (.15, 1.5)):                                 # (c), (d) and the flux through shells
        p, f0, Re = pair(Q, D, .16); q, _, _ = pair(Q, D, .08); fm, fh = p.f_mid() / f0, q.f_mid() / f0; a = Re * 1.02; sh = [q.f_shell(a + (D / 2 - a) * s, a + (D / 2 - a) * t) / f0 for s, t in ((.02, .35), (.35, .65), (.65, .98))]; E = []; e = .02; X, T, L = q.P, q.T, q.L
        for s in (-1, 1): z = X[:, 1]; w = np.clip((z / (D / 2) - Re / D * 2 - .02) / (.9 - Re / D * 2), 0, 1); w = w * w * (3 - 2 * w); Y = X.copy(); Y[:, 1] = z + s * e * D / 2 * w; E.append(2 * pair(Q, D * (1 + s * e), .08, Re=Re, PT=(Y, T, L))[0].Emin)
        fe = (E[1] - E[0]) / (2 * e * D) / f0; w1 = max(w1, max(sh) / min(sh) - 1); w2 = max(w2, abs(fe / fh - 1), abs(np.mean(sh) / fh - 1)); w3 = max(w3, abs(fm / fh - 1)); P(f"     Q {Q}, mu d {D}: C from the mid-plane {fm:.4f}, half mesh {fh:.4f}; from three shells {np.round(sh, 4).tolist()}; from the energy {fe:.4f}")
    ck(w1 < .01, f"(b) the flux of momentum is the same through every shell: {w1:.4f}"); ck(w2 < .05, f"(c) three ways to the force: {w2:.4f}"); ck(w3 < .03, f"(d) half the mesh: {w3:.4f}")
    DG = np.array([.05, .1, .2, .35, .6, 1., 1.7, 3., 5., 8., 12.]); NQ = 7; LQ = np.zeros((len(DG), NQ)); C = LQ.copy(); Clit = LQ.copy()
    for i, D in enumerate(DG):
        LQ[i] = np.linspace(math.log(min(1e-4, .02 * D * D)), math.log(min(.6, .7 * (D / 2) ** 2)), NQ)
        for j in range(NQ):
            Q = math.exp(LQ[i, j]); p, f0, Re = pair(Q, D, .16); C[i, j] = p.f_mid() / f0; Rb = rbig(Q)
            if Rb > D / 2: Qc = float(lawprof(Q, Rb)(np.array([D / 2]))[0]); q, _, _ = pair(Q, D, .16, Re=D / 2, prof=lawprof(Q, Rb)); Clit[i, j] = q.f_mid() / f0           # the plan's reading R2: the largest halo cut at d/2
            else: Clit[i, j] = C[i, j]
        P(f"     mu d {D:5g}: Q {np.exp(LQ[i, 0]):.1e} to {np.exp(LQ[i, -1]):.1e}: C " + " ".join(f"{x:.3f}" for x in C[i]) + "   cut as planned " + " ".join(f"{x:.3f}" for x in Clit[i]))
    x = [pair(Q, D, .12)[0].f_mid() / pair(Q, D, .12)[1] for Q, D in ((1e-4, 14.), (.02, 14.))]; P(f"     far apart, mu d 14: C {np.round(x, 3).tolist()} (goes to 1 slowly: the corrections fall as the cube root of the field)")
    np.savez(f"{SC}/table_{th:g}.npz", lm=lm, R=H[:, 0], Q=H[:, 1], lD=np.log(DG), LQ=LQ, C=C, Clit=Clit, lnQ=fam.lnQ, lnA=fam.lnA); P("ALL PASS" if not bad else f"{bad} FAIL"); open(f"{HERE}/fall_table_{th:g}.out", "w").write("\n".join(OUT) + "\n")
