#!/usr/bin/env python3
"""SYL2: can a catalogued cluster or dwarf make the Sylgr bend in form B's field?

Criteria: FROZEN_CRITERIA.md (committed alone). The source's code (Zenodo 10.5281/zenodo.25418494)
is read as text and never executed; its sweep and flyby are re-implemented here. Machinery and
fitted orbits come from SYL1 (syl1.py, syl1.json). Information only; kappa = 1/2 FITTED; footings
never pooled.

Run:  python3 -I -B syl2.py                       (graded)
      SYL2_MUTATE=M1|M2|M3 python3 -I -B syl2.py   (mutation twins; separate outputs)
"""
import os, sys, json, math, time, io, contextlib, importlib.util
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
S1DIR = os.path.join(HERE, "..", "SYL1_sylgr_stream_form_b_eighth_model")
BND = os.path.join(ROOT, "_external_data", "alba_sylgr_zenodo_25418494", "extracted", "gaia-dr4-desi-sylgr-6d-stream-bend")
MUT = os.environ.get("SYL2_MUTATE", "")
assert MUT in ("", "M1", "M2", "M3")
TAG = "syl2" if not MUT else f"syl2_MUTATE_{MUT}"
T0 = time.time(); LOG = []


def P(*a):
    s = " ".join(str(x) for x in a); LOG.append(s); print(s, flush=True)


os.environ.pop("MUTATE", None)                       # SYL1's own switch must stay off
_sp = importlib.util.spec_from_file_location("syl1_for_syl2", os.path.join(S1DIR, "syl1.py"))
S1 = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(S1)
G, KK, K_PM = S1.G, S1.KPC_MYR_PER_KMS, S1.K_PM
G_PULL = G * (10.0 if MUT == "M3" else 1.0)          # mutation M3: G times ten in the perturber's pull only
MASS_X = 1.0e4 if MUT == "M1" else 1.0
SEED, N_MC, NSTEP, DT = 20261220, 100, 4000, 0.25
NODE_P1 = np.arange(-7.0, 24.01, 0.5)


def to_gc_vec(gc, ra, dec, d, pmra, pmdec, rv):
    a, b = np.deg2rad(ra), np.deg2rad(dec); ca, sa, cb, sb = np.cos(a), np.sin(a), np.cos(b), np.sin(b)
    Ph = np.stack([d * cb * ca, d * cb * sa, d * sb], 1); vra, vde = pmra * d * K_PM, pmdec * d * K_PM
    Vh = np.stack([rv * cb * ca - vra * sa - vde * sb * ca, rv * cb * sa + vra * ca - vde * sb * sa, rv * sb + vde * cb], 1)
    return Ph @ gc.M.T + gc.pos, Vh @ gc.M.T + gc.vel


def halo_vec(Pq):
    x, y, z = Pq[:, 0], Pq[:, 1], Pq[:, 2]; R2 = x * x + y * y; r = np.sqrt(R2 + z * z + 1e-12)
    fb = -G * 5.0e9 / (r * (r + 0.6) ** 2); zb = np.sqrt(z * z + 0.28 * 0.28); az = 3.0 + zb
    gd = -G * 6.8e10 / (R2 + az * az) ** 1.5; m = np.sqrt(R2 + z * z + 1e-12); um = m / 16.0
    fh = -G * 4.37e11 * (np.log(1.0 + um) - um / (1.0 + um)) / m ** 3
    return np.stack([(fb + fh + gd) * x, (fb + fh + gd) * y, (fb + fh) * z + gd * z * (az / zb)], 1)


class Field:
    """smooth field: scalar acc for the track (SYL1's), vectorised acc for the sweeps."""

    def __init__(self, name, scalar, par, obs, tab=None, far=None, a0=None):
        self.name, self.scalar, self.par, self.obs, self.tab, self.far, self.a0 = name, scalar, np.array(par), abs(obs), tab, far, a0
        self.last_out = None

    def vec(self, Pq):
        if self.tab is None:
            self.last_out = np.zeros(len(Pq), bool); return halo_vec(Pq)
        gRt, gzt = self.tab; nR, nz = gRt.shape
        x, y, z = Pq[:, 0], Pq[:, 1], Pq[:, 2]; Rr = np.hypot(x, y)
        fi = (Rr - S1.TR_LO) / S1.TD; fj = np.abs(z) / S1.TD
        out = (fi > nR - 1.000001) | (fj > nz - 1.000001)
        fi = np.clip(fi, 0.0, nR - 1.000001); fj = np.clip(fj, 0.0, nz - 1.000001)
        i = fi.astype(int); j = fj.astype(int); tx = fi - i; ty = fj - j
        bil = lambda T: (T[i, j] * (1 - tx) + T[i + 1, j] * tx) * (1 - ty) + (T[i, j + 1] * (1 - tx) + T[i + 1, j + 1] * tx) * ty
        gR, gz = bil(gRt), bil(gzt); Rs = np.maximum(Rr, 1e-9)
        A = np.stack([-gR * x / Rs, -gR * y / Rs, -gz * np.sign(z)], 1)
        if out.any():
            A[out] = self.far(Pq[out])
        self.last_out = out
        return A


def pull(r, GM, soft):
    """Plummer pull on a point at displacement r from the perturber; GM (..,), soft (..,) broadcast over the leading axis."""
    q = (r * r).sum(-1) + soft ** 2
    return -GM[..., None] * r / q[..., None] ** 1.5


def full_track(gc, Rf, F):
    o = S1.orbit(gc, F.scalar, F.par, 0.15)
    ra, dec, d, pmra, pmdec, rv = gc.to_icrs(o[:, :3], o[:, 3:]); p1, p2, _, _ = S1.to_stream(ra, dec, pmra, pmdec, Rf)
    ok = (p1 >= -15.0) & (p1 <= 26.0) & (np.abs(p2) <= 18.0); oo = np.argsort(p1[ok])
    return {k: v[ok][oo] for k, v in dict(xp=p1, p2=p2, ra=ra, dec=dec, d=d, pmra=pmra, pmdec=pmdec, rv=rv).items()}


def at_phi1(gc, tr, p1):
    return to_gc_vec(gc, *[np.interp(p1, tr["xp"], tr[k]) for k in ("ra", "dec", "d", "pmra", "pmdec", "rv")])


def sweep(F, Pn, Vn, Pp, Vp, nstep, dt):
    """nodes and perturbers back in time in the smooth field; the source's closest-approach bookkeeping."""
    N = len(Pn); npert = len(Pp); Pa = np.vstack([Pn, Pp]); Va = np.vstack([Vn, Vp]); A = F.vec(Pa); exits = int(F.last_out[:N].sum())
    XP = np.empty((nstep + 1, npert, 3)); XP[0] = Pp; h = -dt; ar = np.arange(npert)
    b = np.full(npert, 1e9); t = np.zeros(npert); v = np.zeros(npert); node = np.zeros(npert, int); bfar = np.full(npert, 1e9); pos = np.zeros((npert, 3))
    for st in range(1, nstep + 1):
        Vh = Va + 0.5 * h * A * KK; Pa = Pa + h * Vh * KK; A = F.vec(Pa); Va = Vh + 0.5 * h * A * KK
        exits += int(F.last_out[:N].sum()); XP[st] = Pa[N:]
        diff = Pa[N:, None, :] - Pa[None, :N, :]; dist = np.sqrt((diff * diff).sum(-1)); mj = dist.argmin(1); md = dist[ar, mj]
        ii = np.flatnonzero(md < b)
        if len(ii):
            b[ii] = md[ii]; t[ii] = st * h; node[ii] = mj[ii]; bfar[ii] = dist[ii].max(1)
            v[ii] = np.linalg.norm(Va[N + ii] - Va[mj[ii]], axis=1); pos[ii] = Pa[mj[ii]]
    return dict(XP=XP, Pn0=Pn, Pb=Pa[:N].copy(), Vb=Va[:N].copy(), b=b, t=t, v=v, node=node, bfar=bfar, pos=pos, exits=exits)


def respond(gc, Rf, F, tr, sw, mass, soft, boost, nstep, dt, star_p1, wall, tail):
    """nodes forward from the far end of the sweep to today, each copy pulled by one perturber (tide in the Galactocentric
    frame: pull at the node minus pull at the origin). Row 0 is a zero-mass copy. Returns bends, reversibility, exits."""
    XP = np.concatenate([sw["XP"][:, :1], sw["XP"]], axis=1); GM = np.concatenate([[0.0], G_PULL * mass * MASS_X]); sf = np.concatenate([[1.0], soft])
    npert = len(GM); N = len(sw["Pb"]); Pq = np.broadcast_to(sw["Pb"], (npert, N, 3)).copy(); Vq = np.broadcast_to(sw["Vb"], (npert, N, 3)).copy()
    GMb, sfb = GM[:, None], sf[:, None]; exits = 0

    def acc(Pq, k):
        A = F.vec(Pq.reshape(-1, 3)); ex = int(F.last_out.sum()); Xp = XP[k][:, None, :]
        tide = pull(Pq - Xp, GMb, sfb) - pull(-Xp, GMb, sfb)
        if boost:
            tide = tide * (1.0 + F.a0 / np.sqrt((A * A).sum(1)).reshape(npert, N))[..., None]
        return A.reshape(npert, N, 3) + tide, ex
    A, ex = acc(Pq, nstep); exits += ex
    for s in range(nstep):
        Vh = Vq + 0.5 * dt * A * KK; Pq = Pq + dt * Vh * KK; A, ex = acc(Pq, nstep - s - 1); Vq = Vh + 0.5 * dt * A * KK; exits += ex
    rev = float(np.abs(Pq[0] - sw["Pn0"]).max())
    ra, dec, d, pmra, pmdec, rv = gc.to_icrs(Pq.reshape(-1, 3), Vq.reshape(-1, 3)); p1, p2, _, _ = S1.to_stream(ra, dec, pmra, pmdec, Rf)
    dp2 = (p2 - np.interp(p1, tr["xp"], tr["p2"])).reshape(npert, N); delta = dp2 - dp2[0]
    bend = np.array([np.median(np.interp(star_p1[tail], NODE_P1, dl)) - np.median(np.interp(star_p1[wall], NODE_P1, dl)) for dl in delta[1:]])
    return bend, rev, exits


def hern_I(B, a):
    x, w = np.polynomial.legendre.leggauss(64); th = 0.25 * math.pi * (x + 1.0); wt = 0.25 * math.pi * w; c = np.cos(th)
    return np.sum((c[None, :] / (np.maximum(1e-8, B)[:, None] + a * c[None, :]) ** 2) * wt[None, :], axis=1)


def flyby(gc, Rf, F, tr, kick=True):
    """the source's flyby: 500 noisy tracers, back 880 Myr, one Hernquist impulse at phi1 = 14, forward to today."""
    rng = np.random.default_rng(2026); p1s = np.linspace(-7.5, 24.0, 500); P0, V0 = at_phi1(gc, tr, p1s)
    P0 = P0 + rng.normal(0.0, 0.04, P0.shape); V0 = V0 + rng.normal(0.0, 2.0, V0.shape); dt = 0.8; n = int(round(880.0 / dt))

    def leap(Pi, Vi, sg):
        Pq, Vq = Pi.copy(), Vi.copy(); h = sg * dt; A = F.vec(Pq)
        for _ in range(n):
            Vh = Vq + 0.5 * h * A * KK; Pq = Pq + h * Vh * KK; A = F.vec(Pq); Vq = Vh + 0.5 * h * A * KK
        return Pq, Vq
    Pb, Vb = leap(P0, V0, -1.0); Msub, bk, vrel = 3.0e7, 0.50, 120.0; ah = 0.15 * (Msub / 1.0e7) ** 0.35; dvmax = 0.0
    if kick:
        ix = int(np.argmin(np.abs(p1s - 14.0))); xs, vs = Pb[ix], Vb[ix]; th = vs / np.linalg.norm(vs)
        zh = np.cross(xs, vs); zh /= np.linalg.norm(zh); rh = np.cross(th, zh); rel = Pb - (xs - bk * zh)[None, :]
        dperp = rel - (rel @ rh)[:, None] * rh[None, :]; I = hern_I(np.linalg.norm(dperp, axis=1), ah)
        dv = -(2.0 * G * Msub / vrel) * dperp * I[:, None] * (-1.0 if MUT == "M2" else 1.0)
        Vb = Vb + dv; dvmax = float(np.linalg.norm(dv, axis=1).max())
    Pf, Vf = leap(Pb, Vb, +1.0); ra, dec, d, pmra, pmdec, rv = gc.to_icrs(Pf, Vf); f1, f2, _, _ = S1.to_stream(ra, dec, pmra, pmdec, Rf)
    w = (f1 >= -7.5) & (f1 <= 24.0) & (np.abs(f2) <= 18.0); dp = f2[w] - np.interp(f1[w], tr["xp"], tr["p2"]); f1 = f1[w]
    mw = (f1 >= 7.5) & (f1 < 10.0); mt = (f1 >= 10.0) & (f1 <= 24.0)
    return float(np.median(dp[mt]) - np.median(dp[mw])), dvmax


def main():
    P("=" * 100)
    P(f"SYL2 {'GRADED RUN' if not MUT else 'MUTATION ' + MUT}: catalogued clusters and satellites as perturbers of the Sylgr stream in form B's field")
    P("information only; kappa = 1/2 FITTED; footings never pooled; the source's code is not executed")
    P("=" * 100)
    CTRL = {}; RES = dict(tag=TAG, mutate=MUT, fields={}, words={}, controls={})
    gc = S1.GC("latest"); Rf = S1.build_frame(*S1.load_track())
    J1 = json.load(open(os.path.join(S1DIR, "syl1.json"))); assert not J1["partial"]
    led = S1.read_csv(os.path.join(BND, "results", "sylgr_105_id_ledger.csv")); sp1 = S1.fcol(led, "phi1")
    wall = (sp1 >= 7.5) & (sp1 < 10.0); tail = (sp1 >= 10.0) & (sp1 <= 24.0)
    gcs = S1.read_csv(os.path.join(BND, "inputs", "baumgardt_exact_165_gcs_6d.csv")); sat = S1.read_csv(os.path.join(BND, "inputs", "mw_satellites_6d.csv"))
    src = {r["name"]: r for r in S1.read_csv(os.path.join(BND, "results", "sylgr_perturbers_1gyr_exact.csv"))}
    names = [r["name"] for r in gcs] + [r["name"] for r in sat]; kind = ["GC"] * len(gcs) + ["SAT"] * len(sat); ng = len(gcs)
    col = lambda k: np.concatenate([S1.fcol(gcs, k), S1.fcol(sat, k)])
    cat = {k: col(k) for k in ("ra", "dec", "dist", "pmra", "pmdec", "rv", "mass_msun")}
    soft = np.array([0.005] * len(gcs) + [1.0] * len(sat)); mass = cat["mass_msun"]
    Pp, Vp = to_gc_vec(gc, cat["ra"], cat["dec"], cat["dist"], cat["pmra"], cat["pmdec"], cat["rv"])
    P(f"inputs: {len(gcs)} clusters, {len(sat)} satellites, {len(src)} rows in the source's sweep table; members: Wall {int(wall.sum())}, Tail {int(tail.sum())}; nodes {len(NODE_P1)}")

    # ---- fields
    FIELDS = {"H0": Field("H0", S1.halo_field(1.0, 1.0), J1["lines"]["H0"]["par"], J1["lines"]["H0"]["bend"])}
    hfun = lambda Rq, zq: (lambda A: (-A[:, 0], -A[:, 2]))(halo_vec(np.stack([Rq, np.zeros_like(Rq), zq], 1)))
    gRt, gzt = S1.tabulate(hfun)
    H0TAB = Field("H0 tabulated", S1.halo_field(1.0, 1.0), J1["lines"]["H0"]["par"], J1["lines"]["H0"]["bend"], tab=(gRt, gzt), far=halo_vec)
    pth = os.path.join(ROOT, "closure_2026_12_07", "PSR1_pulsar_line_of_sight_accelerations", "psr1_field.py")
    sp = importlib.util.spec_from_file_location("psr1_field_for_syl2", pth); M = importlib.util.module_from_spec(sp)
    from scipy.interpolate import RegularGridInterpolator as RGI
    with contextlib.redirect_stdout(io.StringIO()):
        sp.loader.exec_module(M); grd = M.Grid(2.0); rho, _ = M.census_density("mcm"); Mc = grd.cell_mass(rho)
    for foot in ("canonical", "alt"):
        with contextlib.redirect_stdout(io.StringIO()):
            sol = M.solve(grd, Mc, a0=M.A0[foot]); Rr, zr, gRr, gzr = M.out_arrays(grd, sol, Rlo=0.05, Rhi=46.0, zhi=36.0)
        pos = zr > 0; fR = RGI((Rr, zr[pos]), -gRr[:, pos] / M.ACC, bounds_error=False, fill_value=None); fz = RGI((Rr, zr[pos]), -gzr[:, pos] / M.ACC, bounds_error=False, fill_value=None)
        gRt, gzt = S1.tabulate(lambda Rq, zq: (fR(np.column_stack([Rq, zq])), fz(np.column_stack([Rq, zq]))))
        a0 = M.A0[foot] / M.ACC; Mtot = float(sol["Mtot"])

        def far(Pq, a0=a0, Mtot=Mtot):
            r = np.sqrt((Pq * Pq).sum(1)); gN = M.G * Mtot / r ** 2; g = 0.5 * (gN + np.sqrt(gN * gN + 4.0 * gN * a0)); return -(g / r)[:, None] * Pq
        key = f"FB-A|{foot}"; L = J1["lines"][key]
        FIELDS[key] = F = Field(key, S1.table_field(gRt, gzt), L["par"], L["bend"], tab=(gRt, gzt), far=far, a0=a0)
        edge = np.array([[44.9, 0.0, 0.0], [10.0, 0.0, 34.9], [44.9, 0.0, 34.9]]); gt = np.linalg.norm(F.vec(edge), axis=1); gf = np.linalg.norm(far(edge), axis=1)
        P(f"field {key}: a0 = {a0:.1f} (km/s)^2/kpc, total baryonic mass {Mtot:.4e} Msun; table vs point-mass law at the box edge (R,z) (44.9,0) (10,34.9) (44.9,34.9): "
          + ", ".join(f"{(a - b) / b:+.3f}" for a, b in zip(gt, gf)))

    # ---- K7 straight-line kick in zero field
    bb, aa, vv, Mk, Tk = 1.0, 0.2, 200.0, 1.0e6, 500.0; nk = int(2 * Tk / DT); x = np.zeros(3); v = np.zeros(3)
    Xp = lambda tt: np.array([bb, vv * tt * KK, 0.0]); GMk = np.array(G_PULL * Mk); sk = np.array(aa); A = pull(x - Xp(-Tk), GMk, sk)
    for s in range(nk):
        vh = v + 0.5 * DT * A * KK; x = x + DT * vh * KK; A = pull(x - Xp(-Tk + (s + 1) * DT), GMk, sk); v = vh + 0.5 * DT * A * KK
    Y = vv * Tk * KK; expk = 2.0 * G * Mk * bb / ((bb * bb + aa * aa) * vv) * (Y / math.sqrt(Y * Y + bb * bb + aa * aa))
    CTRL["K7"] = abs(v[0] / expk - 1.0) < 0.01
    P(f"K7 straight-line kick in zero field: {v[0]:.6f} km/s against 2GMb/((b^2+a^2)v) = {expk:.6f} (ratio {v[0] / expk:.5f}) -> {'PASS' if CTRL['K7'] else 'FAIL'}")

    # ---- per field: track, nodes, sweep, direct response
    quick = bool(MUT); OUT = {}
    for key, F in FIELDS.items():
        tr = full_track(gc, Rf, F); Pn, Vn = at_phi1(gc, tr, NODE_P1); sw = sweep(F, Pn, Vn, Pp, Vp, NSTEP, DT)
        dv_abs = 2.0 * G * mass / (np.maximum(0.01, sw["b"]) * np.maximum(10.0, sw["v"])); dv_far = 2.0 * G * mass / (np.maximum(0.01, sw["bfar"]) * np.maximum(10.0, sw["v"]))
        dv_diff = np.maximum(0.0, dv_abs - dv_far)
        bN, rev, ex = respond(gc, Rf, F, tr, sw, mass, soft, False, NSTEP, DT, sp1, wall, tail); exits = sw["exits"] + ex
        bB = None; boost_enc = np.ones(len(mass))
        if F.a0 is not None:
            bB, rev2, ex2 = respond(gc, Rf, F, tr, sw, mass, soft, True, NSTEP, DT, sp1, wall, tail); exits += ex2; rev = max(rev, rev2)
            boost_enc = 1.0 + F.a0 / np.linalg.norm(F.vec(sw["pos"]), axis=1)
        OUT[key] = dict(F=F, tr=tr, Pn=Pn, Vn=Vn, sw=sw, bN=bN, bB=bB, rev=rev, exits=exits, dv_abs=dv_abs, dv_diff=dv_diff, boost_enc=boost_enc)
        word_b = bB if bB is not None else bN; order = np.argsort(-np.abs(word_b))
        P(f"\n--- {key}: observed bend {-F.obs:+.3f} deg; nodes return after 1 Gyr back and forward to {rev:.1e} kpc; node evaluations outside the table box: {exits}")
        P(f"    closest cluster: {names[int(np.argmin(np.where(np.array(kind) == 'GC', sw['b'], 1e9)))]} at {np.min(sw['b'][:ng]):.3f} kpc; largest cluster impulse 2GM/(bv): {dv_abs[:ng].max():.4f} km/s"
          + (f" (times form B's factor there: {(dv_abs * boost_enc)[:ng].max():.4f})" if F.a0 is not None else ""))
        P("    ten largest bends (object, kind, mass, closest approach kpc, when Myr, rel. speed km/s, impulse km/s, form B factor, bend Newtonian pull, bend upper bracket, share of observed)")
        for i in order[:10]:
            P(f"    {names[i]:12s} {kind[i]:3s} {mass[i]:9.2e} b {sw['b'][i]:7.3f} t {sw['t'][i]:8.1f} v {sw['v'][i]:6.1f} dv {dv_abs[i]:8.4f} x{boost_enc[i]:.2f} | {bN[i]:+.5f} | "
              + (f"{bB[i]:+.5f}" if bB is not None else "   n/a  ") + f" | {abs(word_b[i]) / F.obs:.5f}")
        OUT[key]["order"] = order

    # ---- K1 sweep reproduction (H0), K2 flyby (H0), K3
    o = OUT["H0"]; idx = {n: i for i, n in enumerate(names)}
    ten = sorted([r for r in src.values() if r["kind"] == "GC"], key=lambda r: float(r["b_min_kpc"]))[:10]; k1 = True
    for r in ten:
        i = idx[r["name"]]; db = o["sw"]["b"][i] - float(r["b_min_kpc"]); rv_ = o["dv_abs"][i] / float(r["dv_abs_kms"]); ok = abs(db) < 0.05 and abs(rv_ - 1) < 0.05; k1 &= ok
        P(f"K1 {r['name']:10s} closest approach {o['sw']['b'][i]:.3f} vs source {float(r['b_min_kpc']):.3f} kpc (diff {db:+.4f}); impulse ratio {rv_:.4f} {'ok' if ok else 'MISS'}")
    dsg = o["sw"]["b"][idx["Sagittarius"]] - float(src["Sagittarius"]["b_min_kpc"]); k1 &= abs(dsg) < 0.5
    CTRL["K1"] = bool(k1); P(f"K1 Sagittarius closest approach diff {dsg:+.3f} kpc; sweep reproduction -> {'PASS' if k1 else 'FAIL'}")
    f0, _ = flyby(gc, Rf, FIELDS["H0"], o["tr"], kick=False); f1, dvm = flyby(gc, Rf, FIELDS["H0"], o["tr"], kick=True)
    CTRL["K2"] = abs(f0 - (-0.0482)) < 0.02 and abs(f1 - (-0.6809)) < 0.02
    P(f"K2 flyby in H0: no kick {f0:+.4f} (source -0.0482), kicked {f1:+.4f} (source -0.6809), largest kick {dvm:.3f} km/s -> {'PASS' if CTRL['K2'] else 'FAIL'}")
    RES["flyby"] = {"H0": dict(no_kick=f0, kicked=f1, dv_max=dvm)}
    for key in ("FB-A|canonical", "FB-A|alt"):
        a, _ = flyby(gc, Rf, FIELDS[key], OUT[key]["tr"], kick=False); b_, dvb = flyby(gc, Rf, FIELDS[key], OUT[key]["tr"], kick=True)
        RES["flyby"][key] = dict(no_kick=a, kicked=b_, dv_max=dvb)
        P(f"   the same dark clump in {key} (information): no kick {a:+.4f}, kicked {b_:+.4f} deg, largest kick {dvb:.3f} km/s")
    CTRL["K3"] = all(OUT[k]["rev"] < 1e-6 for k in OUT) and all(OUT[k]["exits"] == 0 for k in OUT if k != "H0")
    P(f"K3 reversibility (largest {max(OUT[k]['rev'] for k in OUT):.1e} kpc) and nodes inside the table box -> {'PASS' if CTRL['K3'] else 'FAIL'}")

    def sub(key, F, ii, nstep, dt, mfac=1.0, boost=None):
        oo = OUT[key]; sw = sweep(F, oo["Pn"], oo["Vn"], Pp[ii], Vp[ii], nstep, dt)
        return respond(gc, Rf, F, oo["tr"], sw, mass[ii] * mfac, soft[ii], (F.a0 is not None) if boost is None else boost, nstep, dt, sp1, wall, tail)[0]

    if not quick:
        # ---- K4 step halving, K5 tabulated field, K6 linearity
        k4 = True; worst4 = 0.0
        for key, F in FIELDS.items():
            oo = OUT[key]; ii = oo["order"][:10]; ref = (oo["bB"] if oo["bB"] is not None else oo["bN"])[ii]; half = sub(key, F, ii, 2 * NSTEP, 0.5 * DT)
            d = np.abs(half - ref); k4 &= bool(np.all((d < 0.002) | (d < 0.05 * np.abs(ref)))); worst4 = max(worst4, float(d.max()))
        CTRL["K4"] = k4; P(f"K4 step halving: largest change of a top-ten bend {worst4:.2e} deg -> {'PASS' if k4 else 'FAIL'}")
        oo = OUT["H0"]; ii = oo["order"][:10]; tb = sub("H0", H0TAB, ii, NSTEP, DT, boost=False); d = np.abs(tb - oo["bN"][ii])
        CTRL["K5"] = bool(np.all((d < 0.002) | (d < 0.10 * np.abs(oo["bN"][ii])))); P(f"K5 tabulated against analytic H0: largest difference of a top-ten bend {d.max():.2e} deg -> {'PASS' if CTRL['K5'] else 'FAIL'}")
        key = "FB-A|canonical"; oo = OUT[key]; ii = oo["order"][:1]; two = sub(key, FIELDS[key], ii, NSTEP, DT, mfac=2.0)[0]; one = oo["bB"][ii[0]]
        CTRL["K6"] = abs(two / one - 2.0) < 0.04; P(f"K6 linearity: doubling the mass of {names[ii[0]]} gives {two / one:.4f} times the bend -> {'PASS' if CTRL['K6'] else 'FAIL'}")

        # ---- errors: 100 draws for the ten clusters with the largest nominal bend in each field
        for key, F in FIELDS.items():
            oo = OUT[key]; wb = oo["bB"] if oo["bB"] is not None else oo["bN"]; gi = [i for i in oo["order"] if kind[i] == "GC"][:10]; rng = np.random.default_rng(SEED)
            dr = {k: [] for k in ("ra", "dec", "dist", "pmra", "pmdec", "rv", "m")}
            for i in gi:
                r = gcs[i]; e = lambda k: float(r[k])
                dr["ra"].append(np.full(N_MC, e("ra"))); dr["dec"].append(np.full(N_MC, e("dec")))
                dr["dist"].append(np.maximum(0.5, e("dist") + rng.normal(0, max(0.02, e("e_dist")), N_MC)))
                dr["pmra"].append(e("pmra") + rng.normal(0, max(0.005, e("e_pmra")), N_MC)); dr["pmdec"].append(e("pmdec") + rng.normal(0, max(0.005, e("e_pmdec")), N_MC))
                dr["rv"].append(e("rv") + rng.normal(0, max(0.2, e("e_rv")), N_MC)); dr["m"].append(np.maximum(1e4, e("mass_msun") + rng.normal(0, max(1e4, e("e_mass_msun")), N_MC)))
            c = {k: np.concatenate(v) for k, v in dr.items()}; Pm, Vm = to_gc_vec(gc, c["ra"], c["dec"], c["dist"], c["pmra"], c["pmdec"], c["rv"])
            sw = sweep(F, oo["Pn"], oo["Vn"], Pm, Vm, NSTEP, DT)
            bm = respond(gc, Rf, F, oo["tr"], sw, c["m"], np.full(len(Pm), 0.005), F.a0 is not None, NSTEP, DT, sp1, wall, tail)[0].reshape(len(gi), N_MC)
            oo["mc"] = {names[i]: dict(p95=float(np.percentile(np.abs(bm[j]), 95)), nominal=float(wb[i]), b_min_p05=float(np.percentile(sw["b"].reshape(len(gi), N_MC)[j], 5))) for j, i in enumerate(gi)}
            P(f"\n--- {key}: error draws ({N_MC} each) for the ten clusters with the largest nominal bend: 95th percentile of |bend| (deg), 5th percentile of the closest approach (kpc)")
            for n_, v_ in oo["mc"].items():
                P(f"    {n_:12s} nominal {v_['nominal']:+.5f}  p95 {v_['p95']:.5f}  closest approach p05 {v_['b_min_p05']:.3f}")
            P(f"    elapsed {time.time() - T0:.0f} s")
    else:
        for k in ("K4", "K5", "K6"):
            CTRL[k] = None

    # ---- words
    P("\n--- F = largest share of the observed bend that any catalogued object reaches (nominal, and the 95th percentile of the error draws)")
    for key, F in FIELDS.items():
        oo = OUT[key]; wb = oo["bB"] if oo["bB"] is not None else oo["bN"]; fn = np.abs(wb) / F.obs; iN = int(np.argmax(fn)); Fnom = float(fn[iN])
        Fmc = max((v["p95"] / F.obs for v in oo.get("mc", {}).values()), default=0.0); Fnewt = float(np.abs(oo["bN"]).max() / F.obs); Fall = max(Fnom, Fmc)
        word = None
        if key != "H0":
            word = "SYL2-NO-KNOWN-PERTURBER" if Fall < 0.10 else ("SYL2-MINOR-CONTRIBUTOR" if Fall < 0.50 else "SYL2-CANDIDATE-PERTURBER")
            RES["words"][key.split("|")[1]] = word
        RES["fields"][key] = dict(obs=F.obs, F=Fall, F_nominal=Fnom, F_mc=Fmc, F_newtonian=Fnewt, top=names[iN], top_bend=float(wb[iN]), rev=oo["rev"], exits=oo["exits"], word=word,
                                  closest_gc=float(oo["sw"]["b"][:ng].min()), mc=oo.get("mc", {}),
                                  objects={names[i]: dict(kind=kind[i], mass=float(mass[i]), b_min=float(oo["sw"]["b"][i]), t_enc=float(oo["sw"]["t"][i]), v_rel=float(oo["sw"]["v"][i]),
                                                          dv_abs=float(oo["dv_abs"][i]), dv_diff=float(oo["dv_diff"][i]), boost=float(oo["boost_enc"][i]), bend_newton=float(oo["bN"][i]),
                                                          bend_upper=(float(oo["bB"][i]) if oo["bB"] is not None else None)) for i in range(len(names))})
        P(f"  {key:15s} F = {Fall:.5f} (nominal {Fnom:.5f} from {names[iN]}, bend {wb[iN]:+.5f} deg; error draws {Fmc:.5f}; Newtonian pull {Fnewt:.5f})" + (f"  ->  {word}" if word else "  (comparison, no word)"))
    if MUT == "M1":
        Jg = json.load(open(os.path.join(HERE, "syl2.json")))
        for key in ("FB-A|canonical", "FB-A|alt"):
            ratio = RES["fields"][key]["F_nominal"] / Jg["fields"][key]["F_nominal"]
            P(f"M1 (all masses x 10,000) {key}: F nominal is {ratio:.1f} times the graded value; bites if >= 100 -> {'BITES' if ratio >= 100 else 'DOES NOT BITE'}")
            RES["fields"][key]["m1_ratio"] = ratio
    P("\n--- controls")
    for k in ("K1", "K2", "K3", "K4", "K5", "K6", "K7"):
        P(f"  {k}: {'PASS' if CTRL[k] else ('not run under mutation' if CTRL[k] is None else 'FAIL')}")
    ok = all(v for v in CTRL.values() if v is not None); RES["controls"] = CTRL
    if not MUT:
        P("  ALL CONTROLS PASS: the words above stand as frozen" if ok else "  CONTROLS DO NOT ALL PASS: the lane reads NOT EVALUABLE")
    P(f"\nelapsed {time.time() - T0:.0f} s"); P(f"EXIT {0 if ok else 1}")
    json.dump(RES, open(os.path.join(HERE, TAG + ".json"), "w"), indent=1, default=lambda x: bool(x) if isinstance(x, np.bool_) else float(x))
    open(os.path.join(HERE, TAG + ".out"), "w").write("\n".join(LOG) + "\n"); sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
