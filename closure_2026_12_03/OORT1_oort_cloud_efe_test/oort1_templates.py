#!/usr/bin/env python3
"""OORT1 step A/C, primary templates: aphelion-direction patterns of dynamically new comets by
backward integration of loss-cone arrivals (Liouville sampling).

Arrivals are sampled uniformly in the loss-cone phase space at perihelion: q uniform in
[0.5, 10] AU (uniform in J^2), isotropic perihelion direction, isotropic velocity azimuth, and
catalogue-frame 1/a (the osculating Kepler 1/a at perihelion, what an "original" 1/a measures)
uniform in [-1e-4, +1e-4] AU^-1.  Each is integrated BACKWARD (kick-drift-kick, exact
universal-variable Kepler drift, step min(P/150, 0.03 sqrt(max(r, rc)^3/GM)), at most 2.5
Kepler periods of |a|, with |a| floored at 1e4 AU for the period) through the model's Galactic
tide plus anisotropic solar term, to its previous perihelion.  Jumper (dynamically new) if the
previous perihelion exceeded 15 AU or it did not return.  With a full isotropic reservoir
upstream, flux per direction is proportional to the jump probability (Liouville).

Reservoir weight (PROVISIONAL): N(a) da ~ a^-1.5 da for true semi-major axes 3e3-1e5 AU,
flux ~ N(a) (q_lc/a) / P(a)  ->  weight ~ eps^2 per unit true binding energy eps, where
eps = -(E_kepler + dphi at perihelion), true a = Kbar/(2 eps) (Kbar the far-field angle-mean
strength; GM for Newton).  Zero weight for eps <= 0 (not bound: interstellar).

Usage: oort1_templates.py MODEL FOOTING VARIANT N SEED OUTFILE [RHO0]
"""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import oort1_common as C

model, footing, variant, N, seed, out = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]
rho0 = float(sys.argv[7]) if len(sys.argv) > 7 else C.RHO0
SPO, ETA = 150, 0.03
rng = np.random.default_rng(seed)
p = C.model_params(model, footing, variant)
p["TZZ"] = C.tzz_for(rho0)

inva = rng.uniform(-1e-4, 1e-4, N)
q = rng.uniform(0.5, 10.0, N)
phat = C.random_unit(N, rng)
tmp = C.random_unit(N, rng)
t1 = np.cross(phat, tmp)
t1 /= np.linalg.norm(t1, axis=1)[:, None]
vmag = np.sqrt(C.GM * (2.0 / q - inva))
x = phat * q[:, None]
v = t1 * vmag[:, None]
# true binding energy (dphi at perihelion is the inner constant offset)
eps = -(-0.5 * C.GM * inva + C.dphi(x, p))
Kbar = p["K_m"] * C._kbar(p["delta_m"]) if p["scale"] != 0.0 else C.GM
a_true = np.where(eps > 0, Kbar / (2.0 * np.maximum(eps, 1e-300)), np.inf)
wres = np.where((eps > 0) & (a_true >= 3e3) & (a_true <= 1e5), eps ** 2, 0.0)

aP = np.clip(np.where(eps > 0, a_true, 1e5), 1e4, 1e5)
P = 2 * np.pi * np.sqrt(aP ** 3 / C.GM)
TEND = 2.5 * P
phase = np.zeros(N, int)
qprev = np.full(N, np.inf)
fail = np.zeros(N, bool)
active = wres > 0                       # only weighted arrivals need integrating
tcur = np.zeros(N)
t0 = time.time()
ap = C.accel_pert(x, p)
nstep = 0
while True:
    idx = np.nonzero(active & (tcur < TEND))[0]
    if idx.size == 0:
        break
    nstep += 1
    xs, vs = x[idx], v[idx]
    rs = np.sqrt(np.einsum("ij,ij->i", xs, xs))
    dts = np.minimum(P[idx] / SPO, ETA * np.sqrt(np.maximum(rs, p["rc"]) ** 3 / C.GM))
    dts = -np.minimum(dts, TEND[idx] - tcur[idx])
    vs = vs + 0.5 * dts[:, None] * ap[idx]
    xs, vs, fl = C.kepler_drift(xs, vs, dts)
    apn = C.accel_pert(xs, p)
    vs = vs + 0.5 * dts[:, None] * apn
    x[idx], v[idx], ap[idx] = xs, vs, apn
    tcur[idx] -= dts
    u = np.einsum("ij,ij->i", xs, vs)
    ph = phase[idx]
    ph = np.where((ph == 0) & (u > 0), 1, ph)          # crossed aphelion (going back)
    done_now = (ph == 1) & (u < 0)                     # crossed previous perihelion
    if np.any(done_now):
        qq, _ = C.osc_q_a(xs[done_now], vs[done_now])
        qprev[idx[done_now]] = qq
        ph = np.where(done_now, 2, ph)
    far = rs > 4e5
    phase[idx] = ph
    fail[idx] |= fl
    active[idx] = (ph < 2) & ~fl & ~far
noreturn = (phase < 2) & (wres > 0)
jump = (wres > 0) & (noreturn | (qprev > 15.0))
aph = -phat
np.savez_compressed(out, inva=inva, q=q, aph=aph, qprev=qprev, noreturn=noreturn, jump=jump,
                    wres=wres, a_true=a_true)
w = wres * jump
l, b = C.lb_of(aph)
cg = np.abs(aph[:, 0])
sel = w > 0
summ = dict(model=model, footing=footing, variant=variant, rho0=rho0, N=N, seed=seed,
            n_weighted=int((wres > 0).sum()), n_jump=int(jump.sum()),
            jump_frac_w=float(w.sum() / wres.sum()), noreturn_frac=float(noreturn.sum() / max(1, (wres > 0).sum())),
            neff=float(w.sum() ** 2 / (w ** 2).sum()) if sel.any() else 0.0,
            mean_inva_new=float(np.average(inva, weights=w)) if sel.any() else None,
            frac_inva_neg=float(w[inva < 0].sum() / w.sum()) if sel.any() else None,
            mean_abs_sin2b=float(np.average(np.abs(np.sin(2 * np.radians(b))), weights=w)) if sel.any() else None,
            mean_abs_sin2thGC=float(np.average(2 * cg * np.sqrt(1 - cg ** 2), weights=w)) if sel.any() else None,
            fails=int(fail.sum()), nstep=nstep, seconds=round(time.time() - t0, 1))
print(json.dumps(summ))
