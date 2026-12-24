"""exact field at a design of 120 points (100 fitted, 20 held out) per footing and eps; Newton's parts on a disc-length grid."""
from field import *
from multiprocessing import Pool
from scipy.stats import qmc
LO = np.array([1.3, 20., .25e10, .45]); HI = np.array([4.2, 46., 2.6e10, 1.55])
RDS = np.arange(1.2, 4.41, .1)
def job(a):
    g = Grid()
    out = []; mc = g.mass(rho_model(*a[1]))
    for f in A0:
        for e in (EPS, 0.):
            v2, kz = g.read(g.solve(mc, A0[f], e)); assert g.ok; out.append(np.r_[v2, kz])
    return np.array(out)
RS = np.sqrt(RK ** 2 + ZK ** 2)
def newton(a):
    """v2 at the three radii, pulls at the 43 rows, v2 in the plane at the rows' spherical radii (for the ball of the round reading)"""
    g = Grid()
    if a[0] == "disc": rho = S.make_comp("E", 1., 0., a[1])
    elif a[0] == "bulge": rho = S.make_comp("E", 0., 1e10, 2.6)
    else: rho = P.rho_gas
    ph = g.solve(g.mass(rho)); v2, kz = g.read(ph); return np.r_[v2, kz, g.read(ph, RVq=RS)[0]]
if __name__ == "__main__":
    X = LO + (HI - LO) * qmc.Sobol(4, seed=1).random(128)[:120]
    with Pool(6) as p:
        N = np.array(p.map(newton, [("disc", r) for r in RDS] + [("bulge",), ("gas",)], chunksize=2))
        E = np.array(p.map(job, [("x", x) for x in X], chunksize=2))
    np.savez("table.npz", X=X, N=N, E=E, RDS=RDS)
    print("done", N.shape, E.shape)
