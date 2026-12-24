"""GLOBAL-087: the six closed still worlds of equal regular cells. Units c = H_L = 1.
Still world: matter density 2 rho_DE, radius R = c/sqrt(Lambda) = 1/sqrt(3).
G rho_DE = 3/(8 pi). Mass of a cell (cold and ordinary) M = 2 rho_DE * 2 pi^2 R^3 / N.
A lone body's calm charge is used up where g = a0/X, X = cold/ordinary. So a0 = X g(touching sphere).
"""
import itertools
import numpy as np
from math import sqrt, pi, sin, cos, acos, degrees

np.seterr(all='ignore')     # the Mac's matrix product raises false alarms; sizes are asserted below
X = 5.41
TOK = sqrt(8*pi/3)          # kappa = TOK * a0/(c H_L), canonical
ALT = sqrt(0.685)           # alt: critical density in place of rho_DE
R = 1/sqrt(3)

def unit(a):
    a = np.array(a, float)
    return a/np.linalg.norm(a, axis=1)[:, None]

def centres():
    """Cell centres = corners of the dual figure, built from coordinates."""
    I = np.eye(4)
    e = np.eye(5) - 0.2                          # 5 points in the 4-space orthogonal to (1,1,1,1,1)
    basis = np.linalg.svd(np.ones((1, 5)))[2][1:]
    out = {5: unit(e @ basis.T)}
    v8 = np.vstack([I, -I]); out[8] = v8
    v16 = np.array(list(itertools.product([.5, -.5], repeat=4))); out[16] = v16
    v24 = np.vstack([v8, v16]); out[24] = v24
    p = (1 + sqrt(5))/2
    ev = [s for s in itertools.permutations(range(4))
          if sum(s[i] > s[j] for i in range(4) for j in range(i+1, 4)) % 2 == 0]
    pts = set()
    for sg in itertools.product([1, -1], repeat=3):
        b = [sg[0]*p/2, sg[1]*.5, sg[2]/(2*p), 0.]
        for s in ev:
            pts.add(tuple(round(b[s[i]], 12) for i in range(4)))
    v120 = np.vstack([v24, np.array(sorted(pts))]); out[120] = unit(v120)
    A = np.abs(out[120] @ out[120].T - cos(pi/5)) < 1e-6
    nb = [set(np.nonzero(a)[0]) for a in A]
    tet = [(i, j, k, l) for i in range(120) for j in nb[i] if j > i
           for k in nb[i] & nb[j] if k > j for l in nb[i] & nb[j] & nb[k] if l > k]
    out[600] = unit([out[120][list(t)].sum(0) for t in tet])
    return out

SCH = {5: (3, 3, 3), 8: (4, 3, 3), 16: (3, 3, 4), 24: (3, 4, 3), 120: (5, 3, 3), 600: (3, 3, 5)}
def chi_formula(p, q, r):
    return acos(sin(pi/p)*cos(pi/r)/sqrt(1 - cos(pi/p)**2 - cos(pi/q)**2))

share = lambda x: (2*x - sin(2*x))/(2*pi)        # share of the 3-sphere within angle x
def field(m, c, GM):
    F = np.zeros(4)
    for y in c:
        co = np.clip(y @ m, -1, 1); t = acos(co)
        if sin(t) < 1e-9: continue
        F += GM/R**2*(1 - share(t))/sin(t)**2*(y - co*m)/sin(t)
    return F
rows = []
print("A. pull at the touching sphere, in c H_L; two ways to the size of the cell")
print("  N   angle(coordinates) angle(formula)  g       a0/(cH)=X g   kappa   alt   kappa if X=1   X needed for 1/2")
C = centres()
for N, c in C.items():
    assert len(c) == N
    d = np.sort(np.arccos(np.clip(c @ c[0], -1, 1)))
    x = d[1]/2; xf = chi_formula(*SCH[N])
    GM = 2*3/(8*pi)*2*pi**2*R**3/N
    g = GM/(R*sin(x))**2
    g2 = sqrt(3)*pi/2/(N*sin(xf)**2)             # the same by hand
    assert abs(x - xf) < 1e-7 and abs(g/g2 - 1) < 1e-6
    k = TOK*X*g
    rows.append((N, x, GM, g, c))
    print(f"{N:4d}  {degrees(x):8.3f}  {degrees(xf):14.3f}  {g:10.4f} {X*g:10.3f} {k:11.2f} {k*ALT:7.2f} {TOK*g:9.2f} {0.5/(TOK*g):14.2f}")

print("\nB. other readings of the same 'pull at the cell wall' (kappa, X = 5.41)")
print("  N   less vacuum's   mean over the sphere,  at the touching point,   sphere of the    corner of")
print("      own H^2 r       others' matter off     all bodies summed        cell's volume    the cell    (all bodies summed)")
cnt = [[], []]
for N, x, GM, g, c in rows:
    r = R*sin(x)
    a = g - r
    b = g*(1 - N*share(x))
    # true field at the touching point: every body, each with the even background taken off
    d = np.arccos(np.clip(c @ c[0], -1, 1)); j = np.argsort(d)[1]
    m = c[0] + c[j]; m /= np.linalg.norm(m)
    F = field(m, c, GM)
    lo, hi = 0., pi
    for _ in range(80):
        mid = (lo + hi)/2
        lo, hi = (mid, hi) if share(mid) < 1/N else (lo, mid)
    ge = GM/(R*sin(lo))**2
    # corner of the cell: the point of the 3-sphere farthest from all centres = corner of the figure
    dual = {5: -C[5], 8: C[16], 16: C[8], 24: None, 120: C[600], 600: C[120]}[N]
    if dual is None:
        dual = unit([s for s in itertools.product([1, -1, 0], repeat=4) if sum(map(abs, s)) == 2])
    far = dual[np.argmax(dual @ c[0])]
    xc = np.arccos(np.clip((dual @ c[0]).max(), -1, 1))
    gc = GM/(R*sin(xc))**2
    f = TOK*X
    print(f"{N:4d}  {f*a:9.2f} {f*b:18.2f} {f*np.linalg.norm(F):22.1e} {f*ge:21.2f} {f*gc:15.2f} {f*np.linalg.norm(field(far, c, GM)):16.1e}")
    for q in (f*g, f*a, f*b, f*ge, f*gc): cnt[0].append(q); cnt[1].append(q*ALT)
for n, v in zip(("canonical", "alt"), cnt):
    print(f"   {n}: {sum(.29 <= q <= .83 for q in v)} of {len(v)} non-zero values inside 0.29 to 0.83; range {min(v):.2f} to {max(v):.2f}")
print(f"   600 cells, corner, by hand: cos = (3+sqrt5)/(4 sqrt2), kappa = {TOK*X*sqrt(3)*pi/2/600/(1 - ((3+sqrt(5))/(4*sqrt(2)))**2):.3f}")

print("\nC. is the pull weak enough for Newton? 2GM/(c^2 r) at the touching sphere")
print("   " + "  ".join(f"{N}: {2*GM/(R*sin(x)):.2f}" for N, x, GM, g, c in rows))
print("\nD. the still world is unstable: a slight squeeze grows by e in", f"{1/sqrt(3):.2f}/H_L")
print("\nAdopts nothing. kappa = 1/2 FITTED; not theory closed.")
