"""Ring tables of every halo family on a grid of M_b and X. python3 b_tables.py ONE <foot> <mu> ... | TERM <foot> <mu> ... | ORD. -> _external_data/clf5_blind/tab_*.npz. No data read."""
from b_halo import *
LM = np.arange(9.4, 12.81, .1); XG = np.exp(np.linspace(np.log(3), np.log(150), 24)); XO = np.exp(np.linspace(np.log(.5), np.log(2000), 40))
def one(H, foot, mu):
    a0 = A0[foot]; T = np.zeros((len(LM), len(XG), 12)); RE = np.zeros((len(LM), len(XG))); mx = np.zeros(len(LM)); Mb = 10 ** LM
    if mu == 0:
        for i in range(len(LM)):
            r = np.exp(np.linspace(np.log(.05), np.log(3e4), 4000)); m = law_mass(r, Mb[i], a0); mx[i] = m[-1] - 1
            for j, X in enumerate(XG): e = np.interp(1 + X, m, r); k = r < e; rr = np.r_[r[k], e]; T[i, j] = rings(rr, np.r_[m[k], 1 + X], Mb[i], ED); RE[i, j] = e
        return T, RE, mx
    kb = mu ** 2 * G * Mb / a0; i0 = int(np.searchsorted(X_, max(1e-3 * np.sqrt(kb[0]), 1.1e-5))); C = np.geomspace(1e-4, 5, 240); L, XE, more = many(H, np.repeat(kb[:, None], len(C), 1), np.tile(C, (len(LM), 1)), None, i0, int(np.searchsorted(X_, 6.))); assert more == 0, "more than one edge"
    CC, EE = np.zeros((len(LM), len(XG))), np.zeros((len(LM), len(XG)))
    for i in range(len(LM)): g = np.isfinite(XE[i]) & (XE[i] > .3); x = XE[i][g]; assert np.all(np.diff(x) > 0) and x[0] < 3, (LM[i], x[:3]); mx[i] = x[-1]; q = np.log(np.minimum(XG, mx[i])); CC[i], EE[i] = np.exp(np.interp(q, np.log(x), np.log(C[g]))), np.interp(q, np.log(x), L[i][g])
    x, m = many(H, np.repeat(kb[:, None], len(XG), 1), CC, None, i0, int(np.searchsorted(X_, np.exp(EE.max()))) + 1, True); worst = 0
    for i in range(len(LM)):
        for j in range(len(XG)): X = min(XG[j], mx[i]); k = x < np.exp(EE[i, j]) * (1 - 1e-9); worst = max(worst, abs(np.interp(EE[i, j], np.log(x), m[:, i, j]) / (1 + X) - 1)); r = np.r_[x[k], np.exp(EE[i, j])] / mu * 1e3; T[i, j] = rings(r, np.r_[np.minimum(m[k, i, j], 1 + X), 1 + X], Mb[i], ED); RE[i, j] = r[-1]
    print(f"   largest mismatch of the mass at the edge {worst:.1e}"); return T, RE, mx
def term(foot, mu, th=.8):
    a0 = A0[foot]; z = np.load(os.path.join(W, f"term_{th}.npz")); lk = np.log(z["KB"]); T = np.zeros((len(LM), 1, 12)); RE = np.zeros((len(LM), 1)); Xm = np.zeros(len(LM))
    for i, l in enumerate(LM):
        Mb = 10 ** l; kb = np.log(mu ** 2 * G * Mb / a0); R = np.exp(np.interp(kb, lk, np.log(z["xR"]))) / mu * 1e3; r = np.exp(np.linspace(np.log(.05), np.log(R), 1500)); m = law_mass(r, Mb, a0); T[i, 0] = rings(r, m, Mb, ED); RE[i, 0] = R; Xm[i] = m[-1] - 1
    return T, RE, Xm
def ordinary():
    KV = float(np.load(os.path.join(W, "company.npz"))["KV"]); T = np.zeros((len(LM), len(XO), 12)); RE = np.zeros((len(LM), len(XO)))
    for i, l in enumerate(LM):
        for j, X in enumerate(XO):
            Mb = 10 ** l; M = X * Mb; Rv = KV * M ** (1 / 3.); r, m = nfw(M, Rv, 9 * (M / 1e12) ** -.1); T[i, j] = rings(r, m, M, ED) + rings(np.array([.01, .02]), np.ones(2), Mb, ED); RE[i, j] = Rv
    return T, RE, np.zeros(len(LM))
if __name__ == "__main__":
    kind = sys.argv[1]
    if kind == "ORD": T, R, X = ordinary(); np.savez(os.path.join(W, "tab_ORD.npz"), T=T, RE=R, Xmax=X, XG=XO, LM=LM); print("ORD done"); sys.exit()
    H = Halos() if kind == "ONE" else None
    for mu in map(float, sys.argv[3:]):
        T, R, X = one(H, sys.argv[2], mu) if kind == "ONE" else term(sys.argv[2], mu); np.savez(os.path.join(W, f"tab_{kind}_{sys.argv[2]}_{mu:g}.npz"), T=T, RE=R, Xmax=X, XG=XG if kind == "ONE" else np.ones(1), LM=LM)
        i = [int(np.argmin(abs(LM - v))) for v in (10.7, 11.2)]; print(kind, sys.argv[2], mu, "largest X with a solution (log M_b 10.7, 11.2):", X[i].round(1), " edge kpc at X about 40:", R[i, min(15, R.shape[1] - 1)].round(0), "X there", XG[15].round(1) if kind == "ONE" else "", " ring averages, log M_b 10.7:", T[i[0], min(15, T.shape[1] - 1)].round(2), flush=True)
