#!/usr/bin/env python3
"""CLA3 (copied from CLA2, changed per CLA3 FROZEN_CRITERIA.md 1.1-1.3: argument 2 is the target T (baryon point 10^T, RNG stream
default_rng([3, seed, round(100 T)])), argument 6 the input mass T - Delta that sets box, patch, constraint radius and softening;
CLA2 docstring follows: fresh RNG streams, softening fixed per mass
at eps_c = epsfac * (L_box / 44) / 40 independent of N, 99th-percentile |a| computed on the GPU) isolated-patch collisionless N-body, direct sum on the GPU (torch MPS, float32).
  nice -n 19 python3 -B cla3_nbody.py <kind H|S> <T> <seed> <Ng> <epsfac> <input_logM>  -> runs/<tag>.npz (+ _ckpt.npz)
kind H: constrained Gaussian patch (hierarchical); S: the constraint's mean profile only (smooth spherical control);
R: RTN1's seed-patch device in 3D (dust only + uniform baryon background, delta_i = min(A M_b / M_X, 0.3), z_i 10).
Physical coordinates (kpc, Myr, Msun), Hubble flow + Lambda; law off. Checkpoint every 100 steps and on SIGTERM.
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time, signal
import numpy as np
import torch
HERE = os.path.dirname(os.path.abspath(__file__)); RUNS = os.path.join(HERE, "runs"); os.makedirs(RUNS, exist_ok=True)
S = json.load(open(os.path.join(HERE, "cla3_setup.json"))); C = S["cosmo"]
G, H0, Om, OL, rhoc0 = C["G"], C["H0"], C["Om"], C["OL"], C["rhoc0"]
kind, lMg, seed, Ng, epsfac = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5])
LIN = float(sys.argv[6]) if len(sys.argv) > 6 else lMg       # CLA3 1.1: input mass (box, patch, constraint, softening)
LAM = 0.0
TAG = f"cla3_{kind}_T{lMg:g}_s{seed}_N{Ng}_e{epsfac:g}"
OUTF = os.path.join(RUNS, TAG + ".npz"); CK = os.path.join(RUNS, TAG + "_ckpt.npz")
if os.path.exists(OUTF): print("exists", OUTF); sys.exit(0)
dev = torch.device("mps" if torch.backends.mps.is_available() else "cpu")
FB, XS = S["FB_ref"], S["XS"]
def E(a): return math.sqrt(Om / a ** 3 + OL)
def t_of_a(a): return 2 / (3 * H0 * math.sqrt(OL)) * math.asinh(math.sqrt(OL / Om) * a ** 1.5)
def a_of_t(t): return (Om / OL) ** (1 / 3) * math.sinh(1.5 * math.sqrt(OL) * H0 * t) ** (2 / 3)
ga, gD = np.array(S["growth"]["a"]), np.array(S["growth"]["D"])
def D(a): return float(np.exp(np.interp(math.log(a), np.log(ga), np.log(gD))))
def f_of(a, e=1e-3): return (math.log(D(a * (1 + e))) - math.log(D(a * (1 - e)))) / (2 * e)
def smoothstep(x): x = min(max(x, 0.0), 1.0); return x * x * (3 - 2 * x)
kP = np.array(S["pk"]["k_per_Mpc"]) / 1000.0; PP = np.array(S["pk"]["P_Mpc3"]) * 1e9   # 1/kpc, kpc^3
slope_hi = (math.log(PP[-1]) - math.log(PP[-20])) / (math.log(kP[-1]) - math.log(kP[-20]))
def Pk(k):
    k = np.asarray(k, float); out = np.zeros_like(k); m = k > 0
    lk = np.log(k[m]); v = np.interp(lk, np.log(kP), np.log(PP))
    hi = lk > math.log(kP[-1]); v[hi] = math.log(PP[-1]) + slope_hi * (lk[hi] - math.log(kP[-1]))
    out[m] = np.exp(v); return out
rho_m0 = Om * rhoc0; rho_d0 = C["Omd"] * rhoc0; rho_b0 = C["Omb"] * rhoc0
t10 = t_of_a(1 / 11.0); TRAMP = 977.792                        # 1 Gyr in Myr
NMAX = 64

# ---------------- initial conditions
if kind in ("H", "S"):
    zi = 50.0; ai = 1 / (1 + zi)
    Mta_t = XS / (1 - FB) * 10 ** LIN; Mb = 10 ** lMg
    RL = (3 * Mta_t / (4 * math.pi * rho_m0)) ** (1 / 3); Rp = 1.6 * RL; Lb = 2.2 * Rp; d = Lb / Ng
    kf = 2 * np.pi * np.fft.fftfreq(Ng, d=d); KX, KY, KZ = np.meshgrid(kf, kf, kf, indexing="ij"); K2 = KX ** 2 + KY ** 2 + KZ ** 2
    Kk = np.sqrt(K2); dV = d ** 3; V = Lb ** 3
    rng = np.random.default_rng([3, seed, int(round(100 * lMg))])
    W64 = np.fft.fftn(rng.standard_normal((NMAX, NMAX, NMAX)))
    idx = (np.fft.fftfreq(Ng) * Ng).astype(int) % NMAX
    Wn = W64[np.ix_(idx, idx, idx)] * (Ng / NMAX) ** 1.5
    Pg = Pk(Kk)
    F = Wn * np.sqrt(Pg / dV); F[0, 0, 0] = 0.0
    RLc = RL * 10 ** (LAM / 3); x = Kk * RLc; Wth = np.where(x > 1e-6, 3 * (np.sin(x) - x * np.cos(x)) / np.maximum(x, 1e-6) ** 3, 1.0)
    sig2 = float(np.sum(Pg * Wth ** 2) / V)
    xiR_k = Pg * Wth / dV                                       # FFT of xi_dR on the grid
    dRrand = float(np.real(np.sum(F * Wth)) / Ng ** 3)
    dt_ = S["turnaround"]["0.0"]["delta_lin_z0"]
    if kind == "H": Fc = F + xiR_k * (dt_ - dRrand) / sig2
    else: Fc = xiR_k * dt_ / sig2
    Fc[0, 0, 0] = 0.0
    psi = [np.real(np.fft.ifftn(1j * Kc / np.where(K2 > 0, K2, 1.0) * Fc)) for Kc in (KX, KY, KZ)]   # delta = -div psi
    q1 = (np.arange(Ng) - 0) * d; q1 = np.where(q1 >= Lb / 2, q1 - Lb, q1)                       # origin at index 0
    QX, QY, QZ = np.meshgrid(q1, q1, q1, indexing="ij")
    sel = QX ** 2 + QY ** 2 + QZ ** 2 < Rp ** 2
    q = np.stack([QX[sel], QY[sel], QZ[sel]], 1); ps = np.stack([p[sel] for p in psi], 1)
    Di = D(ai); fi = f_of(ai); Hi = H0 * E(ai)
    pos = ai * (q + Di * ps); vel = Hi * pos + ai * fi * Hi * Di * ps
    mass = np.full(len(q), rho_m0 * dV)
    eps_c = epsfac * (Lb / 44) / 40.0; eps_b_phys = None                  # baryon softening = particle softening (physical)
    bary_bg = False
    info = dict(T=lMg, input_logM=LIN, Mta_target=Mta_t, Mb=Mb, RL=RL, RL_constraint=RLc, lam=LAM, Rpatch=Rp, Lbox=Lb, d=d, sigma_R=math.sqrt(sig2), dR_rand=dRrand,
                delta_t=dt_, N=len(q), eps_comoving=eps_c)
elif kind == "R":
    zi = 10.0; ai = 1 / (1 + zi); Mb = 10 ** lMg; A = 11.3
    Rq = (3 * 250 * Mb / (4 * math.pi * rho_d0)) ** (1 / 3); Ntarget = 40000
    d = Rq * (4 * math.pi / 3 / Ntarget) ** (1 / 3); n1 = int(math.ceil(Rq / d)) + 1
    g1 = (np.arange(-n1, n1 + 1) + 0.5) * d; QX, QY, QZ = np.meshgrid(g1, g1, g1, indexing="ij")
    sel = QX ** 2 + QY ** 2 + QZ ** 2 < Rq ** 2; q = np.stack([QX[sel], QY[sel], QZ[sel]], 1)
    X = np.sqrt((q ** 2).sum(1)); MX = 4 * math.pi / 3 * rho_d0 * X ** 3
    dl = np.minimum(A * Mb / MX, 0.3); Hi = H0 * E(ai)
    pos = ai * q * (1 - dl / 3)[:, None]; vel = Hi * pos * (1 - dl / 3)[:, None]
    mass = np.full(len(q), rho_d0 * d ** 3)
    eps_c = epsfac * d / 40.0; eps_b_phys = 1.0; bary_bg = True
    info = dict(Mb=Mb, A=A, Rq=Rq, d=d, N=len(q), eps_comoving=eps_c)
else:
    raise SystemExit("kind")
N = len(mass); print(TAG, info, flush=True)

# ---------------- state
ti = t_of_a(ai); T_OUT = [t_of_a(1 / 1.3), t_of_a(1.0)]; Z_OUT = [0.3, 0.0]
st = dict(t=ti, step=0, nout=0, c=np.zeros(3), r200=0.0)
x = torch.tensor(pos, dtype=torch.float32, device=dev); v = torch.tensor(vel, dtype=torch.float32, device=dev)
m = torch.tensor(mass, dtype=torch.float32, device=dev)
asc = torch.ones(N, dtype=torch.bool, device=dev); rext = torch.zeros(N, dtype=torch.float32, device=dev)
nperi = torch.zeros(N, dtype=torch.int32, device=dev); turned = torch.zeros(N, dtype=torch.bool, device=dev)
snaps = {}
if os.path.exists(CK):
    z = np.load(CK, allow_pickle=True)
    x = torch.tensor(z["x"], device=dev); v = torch.tensor(z["v"], device=dev); asc = torch.tensor(z["asc"], device=dev)
    rext = torch.tensor(z["rext"], device=dev); nperi = torch.tensor(z["nperi"], device=dev); turned = torch.tensor(z["turned"], device=dev)
    st = z["st"].item(); snaps = z["snaps"].item(); print("resumed at step", st["step"], "t", st["t"], flush=True)
else:
    rext = torch.sqrt((x ** 2).sum(1))
STOP = [False]
signal.signal(signal.SIGTERM, lambda *a: STOP.__setitem__(0, True))
def save_ckpt():
    tmp = CK + ".tmp.npz"
    np.savez(tmp, x=x.cpu().numpy(), v=v.cpu().numpy(), asc=asc.cpu().numpy(), rext=rext.cpu().numpy(),
             nperi=nperi.cpu().numpy(), turned=turned.cpu().numpy(), st=np.array(st, dtype=object), snaps=np.array(snaps, dtype=object))
    os.replace(tmp, CK)

B = 2048
def accel(t):
    a = a_of_t(t); eps = max(eps_c * a, 0.5 * eps_c); e2 = eps * eps   # A2: physical floor eps_c / 2
    x2 = (x * x).sum(1); xa = torch.cat([x, torch.ones(N, 1, device=dev), x2[:, None]], 1)
    mx = torch.cat([m[:, None] * x, m[:, None]], 1); out = torch.empty_like(x)
    for i in range(0, N, B):
        xi = x[i:i + B]; xi2 = x2[i:i + B, None]
        Lm = torch.cat([-2 * xi, xi2 + e2, torch.ones_like(xi2)], 1)
        w = (Lm @ xa.T).clamp_min_(1e-3 * e2).pow_(-1.5)
        s = w @ mx; out[i:i + B] = s[:, :3] - xi * s[:, 3:4]
    out = out * G + (OL * H0 ** 2) * x
    if bary_bg: out = out - (4 * math.pi / 3) * G * rho_b0 * a ** -3 * x
    Mbt = Mb * smoothstep((t - t10) / TRAMP) if t > t10 else 0.0
    if Mbt > 0:
        cc = torch.tensor(st["c"] if kind != "R" else np.zeros(3), dtype=torch.float32, device=dev)
        dx = x - cc; eb = eps if eps_b_phys is None else eps_b_phys
        out = out - G * Mbt * dx / ((dx * dx).sum(1, keepdim=True) + eb * eb) ** 1.5
    return out, eps, Mbt

def centre(t):
    a = a_of_t(t); c = torch.tensor(st["c"], dtype=torch.float32, device=dev)
    Rpat = 0.25 * a * float(info.get("Rpatch", info.get("Rq")))
    R = Rpat
    while int((((x - c) ** 2).sum(1) < R * R).sum()) < 200 and R < 4 * Rpat: R *= 1.5   # CLA2 A2: never start below 200
    for _ in range(200):
        dd = ((x - c) ** 2).sum(1); s = dd < R * R; n = int(s.sum())
        if n < 200: break
        c = x[s].mean(0); R *= 0.85
    st["c"] = c.cpu().numpy().astype(float)
    r = torch.sqrt(((x - c) ** 2).sum(1)); rs, o = torch.sort(r); Menc = torch.cumsum(m[o], 0)
    Mbt = Mb * smoothstep((t - t10) / TRAMP) if t > t10 else 0.0
    dens = (Menc + Mbt) / (4 * math.pi / 3 * rs.clamp_min(1e-6) ** 3)
    ok = (dens >= 200 * rho_m0 * a ** -3); ok[:50] = False
    st["r200"] = float(rs[ok].max()) if bool(ok.any()) else 0.0

def track(eps):
    global asc, rext, nperi, turned
    c = torch.tensor(st["c"], dtype=torch.float32, device=dev); r = torch.sqrt(((x - c) ** 2).sum(1))
    # ascending: running max; switch to descending
    rmax = torch.where(asc, torch.maximum(rext, r), rext)
    to_desc = asc & (r < torch.minimum(0.95 * rmax, rmax - eps))
    rmin = torch.where(~asc, torch.minimum(rext, r), rext)
    to_asc = (~asc) & (r > torch.maximum(1.05 * rmin, rmin + eps))
    nperi = nperi + (to_asc & (rmin < st["r200"])).to(torch.int32)
    turned = turned | to_desc
    rext = torch.where(asc, rmax, rmin); rext = torch.where(to_desc | to_asc, r, rext)
    asc = torch.where(to_desc, torch.zeros_like(asc), torch.where(to_asc, torch.ones_like(asc), asc))

T0 = time.time(); centre(st["t"]); acc, eps, Mbt = accel(st["t"])
while st["nout"] < len(T_OUT):
    t = st["t"]; an = torch.sqrt((acc * acc).sum(1)); amax = float(torch.sort(an)[0][int(0.99 * (N - 1))])   # 99th percentile (GPU)
    dt = min(0.3 * math.sqrt(eps / amax), 0.02 * t, 10.0); tn = T_OUT[st["nout"]]
    last = t + dt >= tn - 1e-9
    if last: dt = tn - t
    v += 0.5 * dt * acc; x += dt * v; st["t"] = t + dt
    if st["step"] % 5 == 0 or last: centre(st["t"])
    acc, eps, Mbt = accel(st["t"]); v += 0.5 * dt * acc
    track(eps); st["step"] += 1
    if last:
        centre(st["t"]); zz = Z_OUT[st["nout"]]
        snaps[f"z{zz}"] = dict(t=st["t"], a=a_of_t(st["t"]), c=st["c"].copy(), r200=st["r200"], Mbt=Mbt, eps=eps,
                               x=x.cpu().numpy(), v=v.cpu().numpy(), nperi=nperi.cpu().numpy(), turned=turned.cpu().numpy())
        st["nout"] += 1
        print(f"  output z {zz}: step {st['step']} r200m {st['r200']:.1f} kpc  [{time.time() - T0:.0f} s]", flush=True)
    if st["step"] % 100 == 0:
        save_ckpt()
        if st["step"] % 500 == 0:
            print(f"  step {st['step']} z {1 / a_of_t(st['t']) - 1:.3f} dt {dt:.2f} Myr r200m {st['r200']:.1f} npmax {int(nperi.max())} [{time.time() - T0:.0f} s]", flush=True)
    if STOP[0]:
        save_ckpt(); print("SIGTERM: checkpoint saved", flush=True); sys.exit(3)
out = dict(info=info, tag=TAG, mass=mass, steps=st["step"], wall_s=time.time() - T0)
np.savez(OUTF, meta=np.array(out, dtype=object), snaps=np.array(snaps, dtype=object))
if os.path.exists(CK): os.remove(CK)
print(f"done {TAG}: {st['step']} steps, {time.time() - T0:.0f} s", flush=True)
