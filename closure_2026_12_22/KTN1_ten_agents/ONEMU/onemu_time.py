"""ONEMU time: the joined state in an expanding universe that changes, one mu_K. Weak field, slow motion, round; Lagrangian shells.
Each shell of clock charge: r'' = -G(M_b(<r) + m)/r^2 + H_L^2 r + X'(r), with X from (r^2 p)' = mu^2 r^2 X + G m', X' = a p/(a-p) (one elliptic solve per step).
Start (scale factor 1/2): galaxy at rest with its own charge and the empty flowing clock round it (onemu_join.py), then the smooth cold component in Hubble flow.
Test: does the galaxy keep its law while the universe grows fourfold, with no crossing of clock lines, for every kappa?
MUTATE=1 takes the clock's push away from every third shell: the galaxy must fall in, exit 1."""
import os, sys, numpy as np
from scipy.linalg import solve_banded
from onemu_join import join, flow, HL, Mpc, Ms, G as GSI, FOOT, c
MUT = os.environ.get("MUTATE") == "1"; G = GSI*Ms/Mpc/1e6                 # Mpc (km/s)^2 / Msun
H2 = (HL*Mpc/1e3)**2; Hl = np.sqrt(H2); rc0 = 3*67.4**2*.315/(8*np.pi*G)
def push(r, m, a, mu, p0):
    """unknown q = r^2 p at the shells, X in the cells between them; Newton. At the rim the charge is even."""
    n = len(r); dr = np.diff(r); q = p0*r*r; rm = (r[1:]+r[:-1])/2; w = mu*mu*rm*rm*dr; dm = G*np.diff(m); dc = (dr[1:]+dr[:-1])/2
    cap = .9999999*a*r*r
    for it in range(80):
        q = np.clip(q, -cap, cap); p = q/r**2; gp = a*p/(a-abs(p)); dg = a*a/(a-abs(p))**2/r**2; Xm = (np.diff(q)-dm)/w
        f = np.empty(n); f[1:-1] = Xm[1:]-Xm[:-1]-gp[1:-1]*dc; f[0] = q[0]-G*m[0]; f[-1] = q[-1]-q[-2]
        A = np.zeros((3, n)); A[1, 0] = 1; A[1, -1] = 1; A[2, -2] = -1
        A[0, 2:] = 1/w[1:]; A[2, :-2] = 1/w[:-1]; A[1, 1:-1] = -1/w[1:]-1/w[:-1]-dg[1:-1]*dc
        d = solve_banded((1, 1), A, -f); st = 1.
        while np.any(abs(q+st*d) >= cap) and st > 1e-6: st /= 2
        q = q+st*d
        if np.max(abs(st*d)/(r*r)) < 1e-9*a: break
    p = q/r**2; return a*p/(a-abs(p)), p
def run(foot, kap, mu, V, grow):
    a = kap*c*np.sqrt(GSI*FOOT[foot])*Mpc/1e6; M = V**4/(G*a); rM = V*V/a; bs = .3; w = V*Hl/a; J = join((mu*V*V/a)**2, 3*w*w, bs)
    if not J: return None
    C, sj, Xj, xj, so = J[0]; rj = sj*rM; _, fl = flow(sj, xj, (mu*rM)**2)
    ri = np.geomspace(max(rj/50, .3*rM), rj*.999, 90); h = so.sol(np.log(ri/rM))[0]/(ri/rM)**2; x = (h+np.sqrt(h*h+4*h))/2; p = a*x/(1+x)
    z = np.linspace(np.log(1e-4*bs), np.log(ri[-1]/rM), 6000); I = np.exp(3*z)*so.sol(z)[1]; Y = np.r_[0, np.cumsum(np.diff(z)*(I[1:]+I[:-1])/2)]
    m = (ri**2*p-mu**2*a*rM**4*np.interp(np.log(ri/rM), z, Y))/G            # charge inside each shell, from the law
    mb = lambda r: M*(r/np.sqrt(r*r+(bs*rM)**2))**3; Mt = mb(rj)+m[-1]
    A = .5; rcm = rc0/A**3; Hi = np.sqrt(H2+8*np.pi*G*rcm/3); R1 = max(3*rj, rj+4/mu, (3*Mt/(4*np.pi*rcm))**(1/3.))
    rg = np.geomspace(rj*1.02, R1, 50); ph = lambda r: -G*Mt/r-H2*r*r/2; X = fl.sol(np.minimum(rg/rM, sj+13/(mu*rM)))[1]*a*rM
    vg = np.sqrt(np.maximum(2*(X-Xj*a*rM-ph(rg)+ph(rj)), 0)); rd = R1*np.linspace(1, 4, 90)[1:]
    vd = Hi*rd*(1-(1-vg[-1]/(Hi*rd[0]))*np.exp(-(rd-rd[0])/(.3*R1)))
    r = np.r_[ri, rg, rd]; m = np.r_[m, np.full(50, m[-1]), m[-1]+4*np.pi/3*rcm*(rd**3-R1**3)]; v = np.r_[0*ri, vg, vd]
    g, p = push(r, m, a, mu, np.r_[p, np.full(139, 1e-4*a)]); on = np.where(np.arange(len(r)) % 3 == 0, 0, 1) if MUT else 1
    acc = lambda r, g: -G*(mb(r)+m)/r**2+H2*r+on*g
    n = 0; r0 = r.copy(); A0 = acc(r, g); out = dict(a=a, rj=rj, M=M, rM=rM, C=C, cross=None)
    k = slice(0, 90); start = np.max(abs(A0[k])/(V*V/r[k]))
    while A < .5*grow:
        rho = 8*np.pi*G*rc0/A**3/3; H = np.sqrt(H2+rho); dt = min(.004/H, .06*np.min(np.sqrt(r/(abs(g)+G*mb(r)/r**2)))); v = v+A0*dt/2; r = r+v*dt
        if np.any(np.diff(r) <= 0): out.update(cross=(A, r0[np.argmin(np.diff(r))]/rj)); return out
        g, p = push(r, m, a, mu, p); A0 = acc(r, g); v = v+A0*dt/2; A *= 1+H*dt+(H*dt)**2*(1-1.5*rho/H**2)/2; n += 1
    gN = G*mb(r[k])/r[k]**2; law = (gN+np.sqrt(gN*gN+4*a*gN))/2; tot = G*(mb(r[k])+m[k])/r[k]**2-H2*r[k]
    out.update(n=n, start=start, move=np.max(abs(r[k]/r0[k]-1)), vin=np.max(abs(v[k]))/V, law=np.interp([.1*rj, .3*rj, .6*rj], r[k], tot/law),
               hub=v[-60]/r[-60]/np.sqrt(H2+8*np.pi*G*rc0/A**3/3)); return out
if __name__ == "__main__":
    ok = True; print("scale factor 0.5 to 2; pull at 0.1, 0.3, 0.6 of the join radius over form B's law on the ordinary mass")
    for foot in FOOT:
        for kap in (.1, .5, 2.):
            for mu, V in ((.5, 60.), (5., 6.)):
                R = run(foot, kap, mu, V, 4.); t = f"{foot:9s} kappa {kap:4g} mu {mu:3g}/Mpc V {V:4g} km/s: "
                if R is None: print("FAIL "+t+"no join"); ok = False; continue
                t += f"M {R['M']:.1e} Msun, join {R['rj']:.3f} Mpc; "
                if R["cross"]: print("FAIL "+t+f"clock lines cross at scale factor {R['cross'][0]:.2f}, start radius {R['cross'][1]:.2f} r_j", flush=True); ok = False; continue
                good = R["move"] < .2; ok &= good
                print(("PASS " if good else "FAIL ")+t+f"steps {R['n']}, start imbalance {R['start']:.1e}, shells moved at most {R['move']:.3f}, speed inside {R['vin']:.3f} V, pull/law {np.round(R['law'], 3)}, outer flow/Hubble {R['hub']:.2f}", flush=True)
    print("ALL PASS" if ok else "SOME FAIL"); sys.exit(0 if ok else 1)
