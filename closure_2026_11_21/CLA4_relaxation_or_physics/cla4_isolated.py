#!/usr/bin/env python3
"""CLA4 relaxation diagnostic (FROZEN_CRITERIA.md section 3): an isolated equilibrium Hernquist halo (and a clump) sampled
from its exact isotropic distribution function at the particle mass and physical softening of the 9.4 ladder rungs, evolved
13.8 Gyr in isolation with the same fused kernel and KDK step rule (no expansion, no baryon point). A collisionless system
in equilibrium should not change; drift of M(<R_k) and diffusion of particle energies / angular momenta measure two-body
relaxation and discreteness heating at that particle mass and softening.
  nice -n 19 python3 -B cla4_isolated.py <config> -> runs/cla4_iso_<config>.npz
Cold dark energy is a gravitating field component, never a particle. Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json, math, time
import numpy as np
from scipy.optimize import brentq
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE); from cla4_kernel import accel_np, pot_np
G = json.load(open(os.path.join(HERE, "cla4_setup.json")))["cosmo"]["G"]
# frozen halo (section 3): mean of the ladder seeds' rung-0 z 0 halos: C(<r_ta) 1.95e11 Msun, r_ta 466 kpc, F(R_3 = 33.2 kpc) 0.222
C_TA, R_TA, R3, R2, F3 = 1.95e11, 466.0, 33.2, 42.4, 0.222
MP0 = 1.4527e7; MP2 = MP0 / (58 / 44) ** 3            # rung-0 / rung-2 particle masses (CLA3 info: rho_m0 d^3)
CFG = {"I0": (MP0, 1.784, "halo"), "I2": (MP2, 0.7928, "halo"), "I2x4": (MP2 / 4, 0.7928, "halo"),
       "C2": (MP2, 0.7928, "clump"), "C2x4": (MP2 / 4, 0.7928, "clump")}
cfg = sys.argv[1]; mp, eps, typ = CFG[cfg]; OUTF = os.path.join(HERE, "runs", f"cla4_iso_{cfg}.npz" if "CLA4_SMOKE_TEND" not in os.environ else f"smoke_iso_{cfg}.npz")
if os.path.exists(OUTF): print("exists", OUTF); sys.exit(0)
ah = brentq(lambda a: (R3 / (R3 + a)) ** 2 / (R_TA / (R_TA + a)) ** 2 - F3, 0.1, 1e4)
Mh = C_TA * ((R_TA + ah) / R_TA) ** 2                  # Hernquist total mass with M(<r_ta) = C_TA
if typ == "halo": M, a, rmax = Mh, ah, 2 * R_TA
else: M = 300 * MP2; a = ah * (M / Mh) ** (1 / 3); rmax = 20 * a      # clump of 300 rung-2 particles, same mean density scaling
Mcut = M * (rmax / (rmax + a)) ** 2; N = int(round(Mcut / mp)); rng = np.random.default_rng(20261122)
u = rng.uniform(0, (rmax / (rmax + a)) ** 2, N); su = np.sqrt(u); r = a * su / (1 - su)
def fE(q):                                               # Hernquist (1990) DF shape, q = sqrt(-E a / GM) in (0, 1)
    q = np.clip(q, 1e-9, 1 - 1e-9)
    return (3 * np.arcsin(q) + q * np.sqrt(1 - q * q) * (1 - 2 * q * q) * (8 * q ** 4 - 8 * q * q - 3)) / (1 - q * q) ** 2.5
vg = math.sqrt(G * M / a); psi = G * M / (r + a); vesc = np.sqrt(2 * psi); v = np.zeros(N); todo = np.arange(N)
while todo.size:
    vv = rng.uniform(0, 1, todo.size) * vesc[todo]; E = 0.5 * vv ** 2 - psi[todo]
    w = vv ** 2 * fE(np.sqrt(-E * a / (G * M)) if True else 0); wmax = vesc[todo] ** 2 * fE(np.sqrt(psi[todo] * a / (G * M))) * 1.0
    # envelope: v^2 f(E) <= vesc^2 f(-psi) since f increases with binding
    acc = rng.uniform(0, 1, todo.size) * wmax < w; v[todo[acc]] = vv[acc]; todo = todo[~acc]
def iso(n):
    c = rng.standard_normal((n, 3)); return c / np.linalg.norm(c, axis=1)[:, None]
x = (r[:, None] * iso(N)).astype(np.float32); vel = (v[:, None] * iso(N)).astype(np.float32)
x -= x.mean(0); vel -= vel.mean(0); m = np.full(N, mp, np.float32); e2 = eps * eps
print(cfg, dict(M=M, a=a, rmax=rmax, N=N, mp=mp, eps=eps), flush=True)
def centre(x, c):
    R = 0.5 * rmax
    for _ in range(200):
        s = ((x - c) ** 2).sum(1) < R * R
        if s.sum() < 200: break
        c = x[s].mean(0); R *= 0.85
    return c
TEND = float(os.environ.get("CLA4_SMOKE_TEND", 13800.0)); TOUT = np.arange(0, TEND + 1, 1000.0) if TEND >= 1000 else np.array([0.0, TEND]); rec = dict(t=[], M_R3=[], M_R2=[], M_10=[], M_2eps=[], rhalf=[])
Es, Ls, Rs = [], [], []
acc = G * accel_np(x, m, e2); t = 0.0; c = centre(x, np.zeros(3, np.float32)); io = 0; step = 0; T0 = time.time()
def record():
    rr = np.sqrt(((x - c) ** 2).sum(1)); phi = G * pot_np(x, m, e2) + G * m / eps          # remove the self term
    vrel = vel - vel[rr < 2 * R2].mean(0)
    E = 0.5 * (vrel ** 2).sum(1) + phi; L = np.linalg.norm(np.cross(x - c, vrel), axis=1)
    rec["t"].append(t); rec["M_R3"].append(float(m[rr < R3].sum())); rec["M_R2"].append(float(m[rr < R2].sum()))
    rec["M_10"].append(float(m[rr < 10].sum())); rec["M_2eps"].append(float(m[rr < 2 * eps].sum())); rec["rhalf"].append(float(np.median(rr)))
    Es.append(E.astype(np.float32)); Ls.append(L.astype(np.float32)); Rs.append(rr.astype(np.float32))
record(); io = 1
while io < len(TOUT):
    an = np.sqrt((acc * acc).sum(1)); amax = float(np.percentile(an, 99))
    dt = min(0.3 * math.sqrt(eps / amax), 10.0); last = t + dt >= TOUT[io] - 1e-9
    if last: dt = TOUT[io] - t
    vel += 0.5 * dt * acc; x += dt * vel; t += dt
    acc = G * accel_np(x, m, e2); vel += 0.5 * dt * acc; step += 1
    if step % 5 == 0 or last: c = centre(x, c)
    if last:
        record(); io += 1; print(f"  t {t:.0f} Myr step {step} M(<R3)/M0 {rec['M_R3'][-1] / rec['M_R3'][0]:.4f} [{time.time() - T0:.0f} s]", flush=True)
np.savez(OUTF, meta=np.array(dict(cfg=cfg, M=M, a=a, rmax=rmax, N=N, mp=mp, eps=eps, steps=step, wall_s=time.time() - T0), dtype=object),
         rec=np.array(rec, dtype=object), E=np.array(Es), L=np.array(Ls), R=np.array(Rs))
print(f"done {cfg}: {step} steps {time.time() - T0:.0f} s", flush=True)
