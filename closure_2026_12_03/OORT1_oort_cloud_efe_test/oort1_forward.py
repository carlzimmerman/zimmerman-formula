#!/usr/bin/env python3
"""OORT1 step A/C, primary template: forward integration of a model Oort cloud, recording
dynamically new comets (jumpers) as they arrive.

Cloud: M comets, ln a uniform in [ln 1e4, ln 1e5] AU, thermal eccentricities (e^2 uniform),
isotropic orientations, uniform mean anomaly; initial q > 15 AU.  Each comet is integrated
forward for NORB of its own Kepler periods (kick-drift-kick, exact universal-variable Kepler
drift; step min(P/SPO, 0.03 sqrt(max(r, rc)^3/GM)), energy drift ~2e-4 per 5 orbits) in the model's Galactic tide plus anisotropic solar term.  At each perihelion passage
(r.v from < 0 to >= 0) the osculating q is read: q < 10 AU with previous perihelion > 15 AU is
a dynamically new arrival (recorded, comet removed); q < 15 AU otherwise removes the comet
(planetary region; creepers are not modelled).  Comets beyond 4e5 AU are removed (escaped).
The catalogue-frame 1/a is the osculating Kepler 1/a at the arrival perihelion (can be < 0).  Arrivals in the first NBURN orbits are flagged.
Event weight per unit time: a^-0.5 (reservoir N(a) ~ a^-1.5 on a log-uniform draw) times
1/P(a) (each comet runs NORB own periods) = a^-2 (PROVISIONAL reservoir slope).
No passing stars, no planets beyond the barrier criterion, no Coriolis term (PROVISIONAL).

Usage: oort1_forward.py MODEL FOOTING VARIANT M NORB SPO SEED OUTFILE
"""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import oort1_common as C

model, footing, variant = sys.argv[1], sys.argv[2], sys.argv[3]
M, NORB, SPO, seed, out = int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]), sys.argv[8]
NBURN = 5
ETA = 0.03
rng = np.random.default_rng(seed)
p = C.model_params(model, footing, variant)

a = np.exp(rng.uniform(np.log(1e4), np.log(1e5), M))
e = np.sqrt(rng.uniform(0, 1, M))
keep = a * (1 - e) > 15.0
while not keep.all():
    e[~keep] = np.sqrt(rng.uniform(0, 1, (~keep).sum()))
    keep = a * (1 - e) > 15.0
Mean = rng.uniform(0, 2 * np.pi, M)
E = Mean.copy()
for _ in range(50):
    E = E - (E - e * np.sin(E) - Mean) / (1 - e * np.cos(E))
# perifocal state then random rotation (isotropic)
n = np.sqrt(C.GM / a ** 3)
xp = np.stack([a * (np.cos(E) - e), a * np.sqrt(1 - e ** 2) * np.sin(E), np.zeros(M)], 1)
rr = a * (1 - e * np.cos(E))
vp = np.stack([-a * n * np.sin(E) / (rr / a), a * n * np.sqrt(1 - e ** 2) * np.cos(E) / (rr / a), np.zeros(M)], 1)
# random rotation via random orthonormal frame
u1 = C.random_unit(M, rng)
tmp = C.random_unit(M, rng)
u2 = np.cross(u1, tmp); u2 /= np.linalg.norm(u2, axis=1)[:, None]
u3 = np.cross(u1, u2)
x = xp[:, 0:1] * u1 + xp[:, 1:2] * u2 + xp[:, 2:3] * u3
v = vp[:, 0:1] * u1 + vp[:, 1:2] * u2 + vp[:, 2:3] * u3

P = 2 * np.pi / n
qlast = a * (1 - e)                     # previous perihelion distance
alive = np.ones(M, bool)
u_prev = np.einsum("ij,ij->i", x, v)
ev_a, ev_q, ev_qprev, ev_aph, ev_orb, ev_a0 = [], [], [], [], [], []
lost_planet = 0
lost_unbound = 0
t0 = time.time()
ap = C.accel_pert(x, p)
tcur = np.zeros(M)
TEND = NORB * P
nstep = 0
while True:
    idx = np.nonzero(alive & (tcur < TEND))[0]
    if idx.size == 0:
        break
    nstep += 1
    xs, vs = x[idx], v[idx]
    rs = np.sqrt(np.einsum("ij,ij->i", xs, xs))
    dts = np.minimum(P[idx] / SPO, ETA * np.sqrt(np.maximum(rs, p["rc"]) ** 3 / C.GM))
    dts = np.minimum(dts, TEND[idx] - tcur[idx])
    vs = vs + 0.5 * dts[:, None] * ap[idx]
    xs, vs, ub = C.kepler_drift(xs, vs, dts)
    apn = C.accel_pert(xs, p)
    vs = vs + 0.5 * dts[:, None] * apn
    x[idx], v[idx], ap[idx] = xs, vs, apn
    tcur[idx] += dts
    u = np.einsum("ij,ij->i", xs, vs)
    peri = (u_prev[idx] < 0) & (u >= 0)
    u_prev[idx] = u
    far = np.einsum("ij,ij->i", xs, xs) > 4e5 ** 2
    ub = ub | far
    if ub.any():
        lost_unbound += int(ub.sum())
        alive[idx[ub]] = False
    if np.any(peri):
        j = idx[peri]
        qq, inva = C.osc_q_a(x[j], v[j])
        new = (qq < 10.0) & (qlast[j] > 15.0)
        gone = qq < 15.0
        if np.any(new):
            jj = j[new]
            ev_a.append(inva[new]); ev_q.append(qq[new]); ev_qprev.append(qlast[jj])
            hh = np.cross(x[jj], v[jj])
            ev_ = np.cross(v[jj], hh) / C.GM - x[jj] / np.linalg.norm(x[jj], axis=1)[:, None]
            ev_aph.append(-ev_ / np.linalg.norm(ev_, axis=1)[:, None])   # minus osculating perihelion direction
            ev_orb.append(np.floor(tcur[jj] / P[jj]).astype(int)); ev_a0.append(a[jj])
        lost_planet += int((gone & ~new).sum())
        alive[j[gone]] = False
        qlast[j] = np.where(gone, qlast[j], qq)

cat = lambda L, s=None: np.concatenate(L) if L else np.zeros((0, 3) if s else 0)
ev = dict(inva=cat(ev_a), q=cat(ev_q), qprev=cat(ev_qprev), aph=cat(ev_aph, 1), orb=cat(ev_orb), a0=cat(ev_a0))
np.savez_compressed(out, **ev)
sel = (ev["orb"] >= NBURN) & (ev["inva"] < 1e-4)
w = ev["a0"][sel] ** -2.0
l, b = C.lb_of(ev["aph"][sel]) if sel.any() else (np.zeros(0), np.zeros(0))
cg = np.abs(ev["aph"][sel][:, 0]) if sel.any() else np.zeros(0)
summ = dict(model=model, footing=footing, variant=variant, M=M, NORB=NORB, SPO=SPO, seed=seed,
            n_new=int(len(ev["inva"])), n_new_sel=int(sel.sum()), lost_planet=lost_planet, lost_unbound=lost_unbound,
            mean_abs_sin2b=float(np.average(np.abs(np.sin(2 * np.radians(b))), weights=w)) if sel.any() else None,
            mean_abs_sin2thGC=float(np.average(2 * cg * np.sqrt(1 - cg ** 2), weights=w)) if sel.any() else None,
            nstep=nstep, seconds=round(time.time() - t0, 1))
print(json.dumps(summ))
