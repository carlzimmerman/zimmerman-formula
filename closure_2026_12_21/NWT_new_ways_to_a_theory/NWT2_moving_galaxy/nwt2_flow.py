#!/usr/bin/env python3
"""NWT2 core: charge elements of the clock around a galaxy, axisymmetric multipoles l <= 4, in the galaxy's frame.
Weak-field clock equation (V3_FULL_PICTURE lines 53-56): Dv/Dt = -grad phi + grad chi. mode law: chi from the law's constraint in
QUMOND form with the curl removed (mu_K = 0). mode dust: grad chi = 0 (mu_K = 1e9 per Mpc, scales above 206 AU).
Units kpc, km/s, Msun; time unit kpc/(km/s) = 0.97779 Gyr. kappa = 1/2, 5.41 FITTED."""
import ctypes, hashlib, math, os, subprocess, tempfile
import numpy as np
G = 4.30091e-6; GYR = 1 / 0.977792; A0 = {"canonical": 9.3603e-11 * 3.0856776e13, "alt": 1.1312e-10 * 3.0856776e13}   # (km/s)^2/kpc
X = 5.41; RHOB = 0.0224 * 2.77536627e2; QBG = X * RHOB                       # Msun/kpc^3
RD = {9.5: 2.0, 10.75: 3.0, 11.3: 5.0}; R3 = {9.5: 35.9, 10.75: 93.9, 11.3: 143.4}
RCORE = 3.0; RADII = (10.0, 30.0, 100.0)
LMAX = 4
MUG, WG = np.polynomial.legendre.leggauss(16)
def leg(mu):
    P = np.zeros((LMAX + 1,) + np.shape(mu)); D = np.zeros_like(P); P[0] = 1; P[1] = mu; D[1] = 1      # D = dP/dmu
    for l in range(1, LMAX): P[l+1] = ((2*l+1)*mu*P[l] - l*P[l-1]) / (l+1); D[l+1] = D[l-1] + (2*l+1)*P[l]
    return P, D
PG, DG = leg(MUG); SG = np.sqrt(1 - MUG**2)
def gN(r, Mb, a): return G * Mb / (r + a)**2
def law_g(gn, a0): return 0.5 * gn + np.sqrt(0.25 * gn**2 + a0 * gn)
def Mph(r, Mb, a, a0): gn = gN(r, Mb, a); return (law_g(gn, a0) - gn) * r * r / G

def _lib():
    """compile the C kernel into the system temp folder (never into the lane folder)"""
    src = os.path.join(os.path.dirname(os.path.abspath(__file__)), "nwt2_kern.c"); tag = hashlib.sha256(open(src, "rb").read()).hexdigest()[:12]
    so = os.path.join(tempfile.gettempdir(), f"nwt2_kern_{tag}.so")
    if not os.path.exists(so):
        tmp = f"{so}.{os.getpid()}"; subprocess.check_call(["cc", "-O3", "-ffast-math", "-shared", "-fPIC", "-o", tmp, src, "-lm"]); os.replace(tmp, so)
    return ctypes.CDLL(so)
_L = _lib(); _L.moments.restype = ctypes.c_double; _d = ctypes.c_double; _p = lambda x: x.ctypes.data_as(ctypes.POINTER(ctypes.c_double))
def moments(R, z, m, lr0, dlr, NR, rcut, soft):
    A = np.empty((5, NR)); B = np.empty((5, NR)); az = _L.moments(R.size, _p(R), _p(z), _p(m), _d(lr0), _d(dlr), NR, _d(rcut), _d(soft), _p(A), _p(B)); return A, B, az
def push(R, z, vR, vz, Fr, Ft, lr0, dlr, NR, dt, az, gext, rref):
    Fr = np.ascontiguousarray(Fr); Ft = np.ascontiguousarray(Ft)
    _L.push(R.size, _p(R), _p(z), _p(vR), _p(vz), _p(Fr), _p(Ft), _d(lr0), _d(dlr), NR, _d(dt), _d(az), _p(gext), _d(rref))

class Grid:
    def __init__(s, r0, r1, NR):
        s.lr0 = math.log(r0); s.dlr = (math.log(r1) - s.lr0)/(NR-1); s.NR = NR; s.r = np.exp(s.lr0 + s.dlr*np.arange(NR))
def coeffs(gr, A, B, mode, a0, Mb, a, Mcore, bg, acc_extra):
    """returns Fr[l], Ft[l] (force = -grad phi_b - grad phi_q + grad chi) and the monopole charge field"""
    r = gr.r; l = np.arange(5)[:, None]
    I = np.cumsum(A, 1) - 0.5*A; O = np.cumsum(B[:, ::-1], 1)[:, ::-1] - 0.5*B
    I = I.copy(); I[0] += Mcore - bg*4*math.pi/3*r**3
    # potential psi_l of the charge, phi_l = -G (I/r^(l+1) + r^l O); E = +grad phi (outward field of the charge's pull)
    Er = G*((l+1)*I/r**(l+2) - l*r**(l-1.0)*O); phi = -G*(I/r**(l+1) + r**l*O); phi[0] = 0; Et = phi/r      # theta comp = -sin D_l Et
    Fr = -Er; Ft = -Et
    if mode == "law":
        e_r = Er.T @ PG; e_t = -(Et.T @ DG)*SG; e = np.hypot(e_r, e_t); y = np.minimum(e/a0, 0.99); nu = 1/(1-y)
        Vr = e_r*nu; Vt = e_t*nu
        c = (2*np.arange(5)+1)/2
        F = ((Vr*WG) @ PG.T).T*c[:, None]; T = ((-Vt*SG*WG) @ DG.T).T*c[:, None]
        dr = r*gr.dlr
        a_ = r**(l+1.0)*(l*F + T)*dr; b_ = r**(-1.0*l)*(-(l+1)*F + T)*dr
        AA = np.cumsum(a_, 1) - .5*a_; BB = np.cumsum(b_[:, ::-1], 1)[:, ::-1] - .5*b_
        ch = (AA/r**(l+1) + r**l*BB)/(2*l+1); dch = (-(l+1)*AA/r**(l+2) + l*r**(l-1.0)*BB)/(2*l+1) + F
        ch[0] = 0; Fr = Fr + dch; Ft = Ft + ch/r
    Fr = Fr.copy(); Fr[0] += -gN(r, Mb, a) + acc_extra
    return Fr, Ft, Er[0]
def enclosed(R, z, m, radii): r = np.hypot(R, z); return np.array([m[r < x].sum() for x in radii])

def halo(lm, foot, nr, nmu):
    """the law's own halo from RCORE to R_3, equal-mass shells, staggered in angle"""
    Mb = 10**lm; a = 0.695*RD[lm]; a0 = A0[foot]; rr = np.geomspace(RCORE, R3[lm], 4000); M = Mph(rr, Mb, a, a0)
    e = np.linspace(M[0], M[-1], nr+1); rs = np.interp(.5*(e[1:]+e[:-1]), M, rr); dm = (M[-1]-M[0])/nr
    mu = -1 + (np.arange(nmu)+.5)*2/nmu; Rg, Mg = np.meshgrid(rs, mu, indexing="ij")
    return (Rg*np.sqrt(1-Mg**2)).ravel(), (Rg*Mg).ravel(), np.full(nr*nmu, dm/nmu), float(M[0])
def held_run(lm, foot, w, d, start="comoving", mode="law", tG=10.0, L=300.0, nr=300, nmu=24, NR=220, wind=True, fine=1):
    w = float(w); Mb = 10**lm; a = .695*RD[lm]; a0 = A0[foot]; R, z, m, Mc = halo(lm, foot, nr, nmu); nh = R.size
    vz = np.zeros(nh) if start == "comoving" else np.full(nh, -w); vR = np.zeros(nh); bg = QBG*(1+d)
    if wind and d >= 0:
        nR, nz = 60, 120; Rw = (np.arange(nR)+.5)*L/nR; zw = -L + (np.arange(nz)+.5)*2*L/nz; RR, ZZ = np.meshgrid(Rw, zw, indexing="ij")
        mw = bg*2*math.pi*RR*(L/nR)*(2*L/nz); keep = (np.hypot(RR, ZZ) > R3[lm]).ravel()
        R = np.r_[R, RR.ravel()[keep]]; z = np.r_[z, ZZ.ravel()[keep]]; m = np.r_[m, mw.ravel()[keep]]; vR = np.r_[vR, np.zeros(keep.sum())]; vz = np.r_[vz, np.full(keep.sum(), -w)]
    else: bg = 0.0
    lab = R.copy(); gr = Grid(1.0, 1.5*L, NR); T = tG*GYR; ze = np.zeros(R.size)
    # step from the stiffest place kept: omega^2 = (g_q/r)(1+x)^2 at RCORE
    gc = gN(RCORE, Mb, a); g = law_g(gc, a0); om = math.sqrt((g-gc)/RCORE)*(1+g/a0 if mode == "law" else 1) + math.sqrt(gc/RCORE)
    n = int(T*om/0.35*fine*(4 if mode == 'dust' else 1))+1; dt = T/n; r100 = np.array(RADII); hist = []; vgal = 0.0
    for it in range(n):
        if it % 200 == 0 and not (np.isfinite(R).all() and np.isfinite(z).all()): break
        A, B, az = moments(R, z, m, gr.lr0, gr.dlr, NR, 0.9*L, a); ag = G*az
        Fr, Ft, _ = coeffs(gr, A, B, mode, a0, Mb, a, Mc, bg, 0.0)
        push(R, z, vR, vz, Fr, Ft, gr.lr0, gr.dlr, NR, dt, ag, ze, 1.0); vgal += ag*dt
        if wind and w > 0:
            out = z[nh:] < -L
            if out.any():
                i = nh + np.nonzero(out)[0]; z[i] += 2*L; R[i] = lab[i]; vR[i] = 0; vz[i] = -w - vgal
                z[i] = np.minimum(z[i], L)
        if it % max(1, n//100) == 0: hist.append([it*dt/GYR] + (enclosed(R[:nh], z[:nh], m[:nh], RADII)+Mc).tolist() + (enclosed(R, z, m, RADII)+Mc).tolist())
    Mst = np.array([Mph(min(x, R3[lm]), Mb, a, a0) for x in RADII]); hh = np.array(hist); late = hh[hh[:, 0] >= 0.8*tG]     # last 20 %, time average
    if not np.isfinite(R).all():                                              # solver runaway: reported, never graded
        nan = [float("nan")]*3; return dict(lm=lm, foot=foot, w=w, d=d, start=start, mode=mode, b_halo=nan, b_total=nan, b_total_min=nan, kept=float("nan"), t_off10=None, offset=float("nan"), vgal=float("nan"), steps=n, runaway_Gyr=float(it*dt/GYR))
    r = np.hypot(R[:nh], z[:nh]); off = hh[np.any(abs(hh[:, 1:4]/Mst - 1) > 0.1, axis=1), 0]
    return dict(lm=lm, foot=foot, w=w, d=d, start=start, mode=mode, b_halo=(late[:, 1:4].mean(0)/Mst).tolist(), b_total=(late[:, 4:7].mean(0)/Mst).tolist(),
                b_total_min=(late[:, 4:7].min(0)/Mst).tolist(), kept=float((r < 1.3*R3[lm]).mean()), t_off10=(float(off[0]) if off.size else None),
                offset=float((m[:nh]*z[:nh])[r < 2*R3[lm]].sum()/m[:nh].sum()), vgal=float(vgal), steps=n)

OM = 0.3161; OL = 1 - OM; H0 = 67.4e-3                                       # H0 in km/s/kpc
RHOM = OM*2.77536627e11*0.674**2/1e9                                          # Msun/kpc^3
def growth_table():
    a = np.geomspace(1e-3, 1, 4000); E = np.sqrt(OM/a**3 + OL); from_ = 1/(a*E)**3
    I = np.r_[0, np.cumsum(.5*(from_[1:]+from_[:-1])*np.diff(a))] + 0.4*a[0]**2.5/OM**1.5; D = E*I; D0 = D[-1]; return a, D/D0
_a, _D = growth_table()
def Dg(a): return float(np.interp(math.log(a), np.log(_a), _D))
def dDda(a): e = 1e-3; b = min(a*(1+e), 1.0); c = a*(1-e); return (Dg(b)-Dg(c))/(b-c)
def assembly(lm, w, prof=None, profile="DP", zi=30.0, nq=400, nmu=24, NR=260, dtMyr=0.5, eps=2.0, rcf=1.0):
    """mode dust from z = zi: patch of mean linear overdensity 1.686 R_L/q today, drift as the linear growing mode.
    prof = (q/R_L, signed rms drift normalised to 1 at 2 R_L)"""
    Mt = (1+X)*10**lm; RL = (3*Mt/(4*math.pi*RHOM))**(1/3); rta0 = RL/11.74**(1/3); ai = 1/(1+zi); H = lambda a: H0*math.sqrt(OM/a**3+OL)
    e = np.geomspace(0.1, 5.0, nq+1)*RL; q = np.sqrt(e[1:]*e[:-1]); ms = 4*math.pi/3*RHOM*np.diff(e**3)*X/(1+X)
    mu = -1+(np.arange(nmu)+.5)*2/nmu; Q, Mu = np.meshgrid(q, mu, indexing="ij"); Q = Q.ravel(); Mu = Mu.ravel(); m = np.repeat(ms/nmu, nmu)
    Mc = 4*math.pi/3*RHOM*e[0]**3*X/(1+X); sn = np.sqrt(1-Mu**2)
    dl = 1.686*RL/Q; Di = Dg(ai); Hi = H(ai); dDt = dDda(ai)*ai*Hi
    s = np.ones_like(Q) if profile == "DU" else np.interp(Q/RL, prof[0], prof[1])
    psi = -s*w/(dDda(1.0)*H0)                                                  # comoving displacement today, a D-dot psi = -s w
    x = ai*Q*(1-dl*Di/3); vr = Hi*x-ai*Q*dl*dDt/3
    R = x*sn; z = x*Mu+ai*Di*psi; vR = vr*sn; vz = vr*Mu+Hi*ai*Di*psi+ai*dDt*psi
    gr = Grid(eps, 6*RL, NR); a = ai; t = 0.0; r3 = R3[lm]
    while a < 1-1e-9:
        h_ = H(a); dt = min(0.01/h_, dtMyr*1e-3*GYR); 
        if a*(1+h_*dt) > 1: dt = (1-a)/h_
        rta = rta0*a**2 if a < 1 else rta0; rc = .5*rta; r = np.hypot(R, z); inn = r < rc
        Mb = min((m[inn].sum()+Mc)/X, 10**lm) if inn.any() else Mc/X; mf = np.where(inn, m, m*(1+1/X))
        A, B, az = moments(R, z, mf, gr.lr0, gr.dlr, NR, rcf*rta, 0.695*RD[lm])
        Fr, Ft, _ = coeffs(gr, A, B, "dust", 1.0, Mb, 0.695*RD[lm], Mc, 0.0, OL*H0**2*gr.r)
        gext = 1.5*OM*H0**2/a**3*a*Dg(a)*psi
        push(R, z, vR, vz, Fr, Ft, gr.lr0, gr.dlr, NR, dt, G*az, np.ascontiguousarray(gext), rta); a *= 1+h_*dt+0.5*(h_*dt)**2*(1-1.5*OM/a**3/(OM/a**3+OL)); t += dt
    M = enclosed(R, z, m, RADII+(r3, rta0))+Mc
    return dict(lm=lm, w=w, profile=profile, rcf=rcf, M10=M[0], M30=M[1], M100=M[2], M_R3=M[3], M_ta=M[4], share=float(M[4]/(X*10**lm)), age=t/GYR)
