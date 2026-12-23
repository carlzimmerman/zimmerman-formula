"""CLF3's term: the largest halo inside which the pull is exactly the law's, as a function of kb = mu^2 G M_b/a0. -> _external_data/clf5_blind/term_<theta>.npz"""
from b_halo import *
def edge(T, U, SS, kb):
    """largest edge R such that u > u1(S) everywhere inside, with S and flux continuous at R and S to 0 far away"""
    u = u_of(kb / X_ ** 2); I = np.r_[0, np.cumsum(.5 * (u[1:] * X_[1:] + u[:-1] * X_[:-1]) * H_)]; best = None; first = None; j0 = np.searchsorted(X_, 3e-3 * np.sqrt(kb)); res = []
    for i in range(int(np.searchsorted(X_, .1 * np.sqrt(kb))), int(np.searchsorted(X_, 8.)), 3):
        g = np.isfinite(U[i]) & np.isfinite(SS[i]) & (SS[i] > 0)
        if g.sum() < 5: continue
        lu, ls = np.log(U[i][g]), np.log(SS[i][g]); o = np.argsort(ls); lu, ls = lu[o], ls[o]
        if np.any(np.diff(lu) <= 0): res.append(-9)
        if not lu[0] < np.log(u[i]) < lu[-1]: continue
        S = np.exp(np.interp(np.log(u[i]), lu, ls)) + I[i] - I[j0:i + 1]; ok = np.all(u[j0:i + 1] >= T.u1(S) * (1 - 1e-9)); res.append(ok)
        if ok: best = i
        elif first is None: first = i
    return best, first, u
if __name__ == "__main__":
    th = float(sys.argv[1]) if len(sys.argv) > 1 else .8; T = Term(th); U, SS = outer(T, 500); KB = np.exp(np.linspace(np.log(3e-6), np.log(1.), 56)); out = []
    for kb in KB:
        b, f, u = edge(T, U, SS, kb); assert b is not None, kb
        out.append((X_[b], u[b] * X_[b] ** 2 / kb - 1, X_[f] if f else np.nan))
    out = np.array(out); np.savez(os.path.join(W, f"term_{th}.npz"), KB=KB, xR=out[:, 0], X=out[:, 1])
    print("edge is where the condition first fails:", np.nanmax(np.abs(np.log(out[:, 2] / out[:, 0]))) < .02)
    for ft in A0:
        for mu in (6.3, 10., 16.): print(ft, mu, " ".join(f"{Mb:.0e}: X {np.interp(np.log(mu ** 2 * G * Mb / A0[ft]), np.log(KB), out[:, 1]):.2f} R {1e3 / mu * np.exp(np.interp(np.log(mu ** 2 * G * Mb / A0[ft]), np.log(KB), np.log(out[:, 0]))):.0f} kpc;" for Mb in (1e10, 5e10, 1e11, 3e11)))
