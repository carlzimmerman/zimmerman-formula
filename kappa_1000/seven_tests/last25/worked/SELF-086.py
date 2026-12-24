"""SELF-086: helpers on the net of random cells (Poisson-Voronoi neighbours, periodic box), death-birth rule, weak selection."""
import itertools
import numpy as np
from scipy.spatial import Delaunay
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import LinearOperator, cg
np.seterr(all="ignore")                           # false alarms of the matrix library; results are checked below


def net(N, seed):
    x = np.random.default_rng(seed).random((N, 3)); sh = np.array(list(itertools.product((0, -1, 1), repeat=3)))
    X = (x[None]+sh[:, None]).reshape(-1, 3); idx = np.tile(np.arange(N), 27)
    keep = np.all((X > -.45) & (X < 1.45), axis=1); X = X[keep]; idx = idx[keep]
    prim = np.all((X >= 0) & (X < 1), axis=1); ed = set()
    for s in Delaunay(X).simplices:
        for i, j in itertools.combinations(s, 2):
            if (prim[i] or prim[j]) and idx[i] != idx[j]:
                ed.add((min(idx[i], idx[j]), max(idx[i], idx[j])))
    e = np.array(sorted(ed)); A = csr_matrix((np.ones(len(e)), (e[:, 0], e[:, 1])), shape=(N, N))
    return A+A.T


def ring(N):                                      # check net: 6 neighbours each, fixed odd steps round a ring
    i = np.arange(N); r = np.tile(i, 6); co = np.concatenate([(i+s) % N for s in (1, -1, 7, -7, 23, -23)])
    return csr_matrix((np.ones(6*N), (r, co)), shape=(N, N))


def crit(A):
    """(b/c)* = t2/(t3-t1), t_n = mean meeting time of two walkers started n steps apart (Allen and others 2017)"""
    N = A.shape[0]; k = np.asarray(A.sum(1)).ravel(); P = csr_matrix(A.multiply(1/k[:, None]))
    w = np.sqrt(np.outer(k, k)); I = np.eye(N); off = 1-I

    def op(v):                                    # made symmetric with weight sqrt(k_i k_j)
        z = v.reshape(N, N); t = z/w*off
        return ((t-.5*(P@t+(P@t.T).T))*off*w+z*I).ravel()
    sol, info = cg(LinearOperator((N*N, N*N), matvec=op), (off*w).ravel(), maxiter=5000, atol=1e-8*N)
    assert info == 0
    t = sol.reshape(N, N)/w*off; pi = k/k.sum(); Pd = P.toarray(); P2 = Pd@Pd; P3 = P2@Pd
    T = [(pi[:, None]*M*t).sum() for M in (Pd, P2, P3)]
    assert np.all(np.isfinite(T))
    return T[1]/(T[2]-T[0]), k


z = 2+48*np.pi**2/35
print(f"1. Neighbours of a random cell in space: exact 2 + 48 pi^2/35 = {z:.4f}")
b, _ = crit(ring(101))
print(f"   check of the solver, 6 neighbours each, N=101: {b:.3f}; formula (N-2)/(N/k-2) = {99/(101/6-2):.3f}")
print("2. Border b/c on such nets"); inv = []
for N, seeds in ((150, 4), (300, 3), (600, 2)):
    r = [crit(net(N, 100*N+s)) for s in range(seeds)]; b = np.mean([q[0] for q in r])
    K = np.mean([q[1].mean() for q in r]); K2 = np.mean([(q[1]**2).mean()/q[1].mean() for q in r])
    inv.append((1/N, 1/b))
    print(f"   N={N:4d}  mean neighbours {K:.2f}  mean k^2/mean k {K2:.2f}  border b/c = {b:.2f}")
B = 1/np.polyfit(*zip(*inv), 1)[1]
print(f"   straight line in 1/N carried to a huge net: b/c = {B:.1f}")
print("3. kappa, benefit over cost = border")


def o(n, k):
    print(f"   {n:52s} kappa = {k:.3f} canonical / {k/1.21:.3f} alt")


o("benefit a0^2/G, cost rho c^2, neighbour number", np.sqrt(z)); o("the same, computed border", np.sqrt(B))
o("benefit a0^2/(4 pi G)", np.sqrt(4*np.pi*z)); o("copy-a-neighbour rule, border k + 2", np.sqrt(z+2))
o("upside down: cost over benefit, a0^2/G", 1/np.sqrt(z)); o("upside down, a0^2/(4 pi G)", np.sqrt(4*np.pi/z))
print(f"   at kappa = 1/2, a0^2/G is 0.25 of rho c^2; W would have to be {z/0.25*4*np.pi:.0f} a0^2/(4 pi G) to reach the border")
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
