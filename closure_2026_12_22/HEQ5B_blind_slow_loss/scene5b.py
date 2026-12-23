"""HEQ5B side B: CXC1's blind particle program (part 2) with a slow loss added. Made from cxc_run_scene.py. Example:
python3 cxc_run.py --n 1 --R 0.5 --b 0.3 [--twin] [--macs] [--G 1.15] [--heat] [--vf 1.3] [--res 1] [--nopress] [--alone]"""
import argparse, json, time, sys, os
from sph import *
from scipy.ndimage import maximum_filter, gaussian_filter, map_coordinates
ap = argparse.ArgumentParser()
for a, d in (("n", 1.), ("R", 1.), ("b", .3), ("G", 1.), ("vf", 1.), ("res", 1.), ("alpha", 1.), ("mgal", 0.), ("scene", 0.), ("gas", .17), ("lens", 1.), ("tau", 0.), ("nb", 1e6)): ap.add_argument("--" + a, type=float, default=d)
for a in ("twin", "macs", "heat", "nopress", "alone", "plain", "plainlate", "test2"): ap.add_argument("--" + a, action="store_true")
ap.add_argument("--mesh", type=int, default=160); ap.add_argument("--out", default="runs"); ap.add_argument("--tag", default="")
A = ap.parse_args(); DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../_external_data/heq5b"); G = G0 * A.G; RG = 1.0; rng = np.random.default_rng(5); torch.manual_seed(5)
name = ("twin" if A.twin else "clock") + f"_n{A.n:g}_R{A.R:g}_b{A.b:g}" + (f"_gal{A.mgal*100:g}e12" if A.mgal else "") + ("_macs" if A.macs else "") + (f"_G{A.G:g}" if A.G != 1 else "") + ("_heat" if A.heat else "") \
     + (f"_vf{A.vf:.4g}" if A.vf != 1 or A.scene else "") + (f"_res{A.res:g}" if A.res != 1 else "") + ("_nopress" if A.nopress else "") + ("_alone" if A.alone else "") + (f"_gas{A.gas:g}" if A.gas != .17 else "") + (f"_lens{A.lens:g}" if A.lens != 1 else "") + (f"_v{A.scene:g}" if A.scene else "") + (f"_tau{A.tau:g}" if A.tau else "_noloss") + ("_plain" if A.plain else "") + ("_plainlate" if A.plainlate else "") + A.tag
log = open(f"{A.out}/{name}.txt", "w")
def say(*a):
    s = " ".join(str(q) for q in a); print(s, flush=True); log.write(s + "\n"); log.flush()

def halo(M300, rc, n, R):
    r = np.linspace(0, max(R, RG), 6001)[1:]; r = np.concatenate([[1e-6], r]); dr = np.diff(r)
    cum = lambda y: np.concatenate([[0], np.cumsum(0.5 * (y[1:] + y[:-1]) * dr)])
    gs = np.where(r <= RG, 1 / (1 + (r / rc) ** 2), 0); gs /= cum(4 * np.pi * r ** 2 * gs)[-1]
    th = np.clip(1 - (r / R) ** 2, 0, None); cyl = 1 - np.sqrt(np.clip(1 - (0.3 / np.maximum(r, .3)) ** 2, 0, None))
    for it in range(400):
        rc_ = np.where(r < R, th ** n, 0); mc = cum(4 * np.pi * r ** 2 * rc_)[-1]
        rho = rc_ / mc + A.gas * gs; Mc = M300 / cum(4 * np.pi * r ** 2 * rho * cyl)[-1]
        m = cum(4 * np.pi * r ** 2 * rho) * Mc; g = G * m / r ** 2 + G * A.mgal * r / (r ** 2 + .03 ** 2) ** 1.5; g[0] = 0
        p = cum(g); h = np.interp(R, r, p) - p; new = np.clip(h / h[0], 0, None)
        if np.abs(new - th).max() < 1e-10: break
        th = 0.5 * th + 0.5 * new
    rhoc = rc_ / mc * Mc; hh = np.clip(h, 0, None); C = rhoc[0] / hh[0] ** n
    rhog = A.gas * Mc * gs; q = rhog * g; P = cum(q); P = P[r <= RG][-1] - P; P = np.clip(P, 0, None)
    return dict(r=r, h=hh, rhoc=rhoc, rhog=rhog, P=P, Mc=Mc, Mg=A.gas * Mc, C=C, K=C ** (-1 / n) / (n + 1), it=it,
                mc=cum(4 * np.pi * r ** 2 * rhoc), mg=cum(4 * np.pi * r ** 2 * rhog))
def lattice(N):
    a = (4 / (N / (4 * np.pi / 3))) ** (1 / 3); k = int(1.2 / a) + 2; i = np.arange(-k, k + 1)
    b = np.stack(np.meshgrid(i, i, i, indexing="ij"), -1).reshape(-1, 3).astype(float)
    p = np.concatenate([b + o for o in ([0, 0, 0], [.5, .5, 0], [.5, 0, .5], [0, .5, .5])]) * a + a * np.array([.21, .13, .29])
    q, _ = np.linalg.qr(rng.normal(size=(3, 3))); 
    with np.errstate(all="ignore"): p = p @ q.T
    return p[(p ** 2).sum(1) < 1]
def stretch(p, r, m):
    u = np.sqrt((p ** 2).sum(1)); rn = np.interp(u ** 3, m / m[-1], r); return p * (rn / u)[:, None], rn
T = lambda a: torch.tensor(np.asarray(a), dtype=F, device=DEV)

Ms = (2.5, 2.6) if A.macs else (3.5 * A.lens, 2.3 * A.lens); hs = [halo(Ms[i], (.15, .10)[i], A.n, A.R) for i in (0, 1)]
Mt = [h["Mc"] + h["Mg"] for h in hs]; NC = (int(A.nb) if A.twin else 64000) * A.res; NG = 32000 * A.res
say(f"# {name}  units: Mpc, 1000 km/s, 1e14 Msun; G x {A.G}")
for h in hs: say(f"# halo: clock mass {h['Mc']:.3f}, gas {h['Mg']:.3f}, central clock density {h['rhoc'][0]:.4g}, K {h['K']:.4g}, sound speed centre {math.sqrt(h['h'][0]/A.n)*1000:.0f} km/s")
L = 2 * max(A.R, RG); f2 = Mt[1] / sum(Mt); f1 = 1 - f2; half = L * max(f1, f2) + max(A.R, RG) + .15
cell = 2 * half / A.mesh; nr = [k for k in (64, 80, 96, 108, 128, 160, 192, 216, 256, 320) if k * cell > 2.3 * max(A.R, RG)][0]
HM = (.030 if A.n > 2 else .012) / A.res ** (1 / 3); parts = []; rest = Mesh(nr * cell / 2, nr, G)
import os
os.makedirs(f"{DATA}/cache", exist_ok=True); cf = f"{DATA}/cache/{int(A.nb)}_{'twin' if A.twin else 'clock'}_{A.n:g}_{A.R:g}_{A.macs}_{A.G:g}_{A.res:g}_{A.mesh}" + (f"_gas{A.gas:g}_lens{A.lens:g}" if (A.gas, A.lens) != (.17, 1.) else "") + (f"_{A.mgal:g}" if A.mgal else "") + ".pt"   # settled halos are used again
if os.path.exists(cf): parts, notes = torch.load(cf); parts = [[None if q is None else q.to(DEV) for q in p] for p in parts]; [say(q) for q in notes]
for i, h in enumerate(hs):
    if len(parts) == 2: break
    n1 = int(NC * h["Mc"] / (hs[0]["Mc"] + hs[1]["Mc"])); n2 = int(NG * h["Mg"] / (hs[0]["Mg"] + hs[1]["Mg"]))
    if A.twin:
        n1 = n1 // 2; x = rng.normal(size=(n1, 3)); x /= np.sqrt((x ** 2).sum(1))[:, None]
        k = h["r"] <= A.R; rr = np.interp((np.arange(n1) + rng.random(n1)) / n1, h["mc"][k] / h["mc"][k][-1], h["r"][k]); x *= rr[:, None]
        s2 = rng.beta(1.5, A.n - .5, n1); w = rng.normal(size=(n1, 3)); w /= np.sqrt((w ** 2).sum(1))[:, None]
        w *= np.sqrt(2 * np.interp(rr, h["r"], h["h"]) * s2)[:, None]; xc = np.concatenate([x, -x]); vc = np.concatenate([w, -w])
    else:
        k = h["r"] <= A.R; xc, rr = stretch(lattice(n1), h["r"][k], h["mc"][k]); vc = 0 * xc
    k = h["r"] <= RG; xg, rg = stretch(lattice(n2), h["r"][k], h["mg"][k])
    mc = T(np.full(len(xc), h["Mc"] / len(xc))); mg = T(np.full(len(xg), h["Mg"] / len(xg)))
    Kc = torch.full_like(mc, h["K"]); Kg = T(np.interp(rg, h["r"], h["P"]) / np.interp(rg, h["r"], h["rhog"]) ** (5 / 3)).clamp(min=1e-6)
    xc, vc, xg = T(xc), T(vc), T(xg); vg = 0 * xg
    fg = Fluid(xg, mg, Kg, 5 / 3, False); fg.seedH(T(np.interp(rg, h["r"], h["rhog"])))
    if not A.twin: fc = Fluid(xc, mc, Kc, 1 + 1 / A.n, False, Hmin=HM); fc.seedH(T(np.interp(rr, h["r"], h["rhoc"])).clamp(min=h["rhoc"][0] * 1e-3))
    uc = 0 * xc
    st = -1; back = None
    while st < 119:                                    # settle with friction
        st += 1
        if st % 4 == 0:
            if math.isfinite(float(xc.sum() + xg.sum() + vg.sum() + uc.sum() + fg.H.sum() + (0 if A.twin else fc.H.sum()))): back = (st, xc, uc, xg, vg, fg.H, None if A.twin else fc.H)
            else:
                print("# settling: not finite at", st, "- repeated", flush=True); st, xc, uc, xg, vg, fg.H, h_ = back
                if not A.twin: fc.H = h_
        if st % 4 == 0: al = torch.cat([xc, xg, 0 * xg[:1]]); a = rest.acc(al, *rest.solve(al, torch.cat([mc, mg, T([A.mgal])])))[:-1]
        ag = a[len(xc):] + fg.forces(xg, vg, st % 4 == 0); dt = fg.dt if st % 4 == 0 else dt
        if not A.twin: ac = a[:len(xc)] + fc.forces(xc, uc, st % 4 == 0); dt = torch.minimum(dt, fc.dt) if st % 4 == 0 else dt
        dt = torch.clamp(dt, max=.01); vg = (vg + ag * dt) * .9; xg = xg + vg * dt
        if not A.twin: uc = (uc + ac * dt) * .9; xc = xc + uc * dt
    c0 = (xc * mc[:, None]).sum(0) / mc.sum()
    if not A.twin:
        rr2 = ((xc - c0) ** 2).sum(1).sqrt(); say(f"# settled halo {i}: central density / analytic {(fc.rho[rr2 < .08 * A.R].mean() / T(np.interp(rr2[rr2 < .08 * A.R].cpu(), h['r'], h['rhoc'])).mean()).item():.4f}; smoothing length centre {fc.H[rr2 < .08*A.R].mean().item()*500:.0f} kpc, mass median {fc.H.median().item()*500:.0f} kpc")
    parts.append([xc - c0, vc if A.twin else 0 * xc, mc, Kc, xg - c0, 0 * vg, mg, Kg, None if A.twin else fc.H, fg.H, -c0 if A.mgal else 0 * c0])
if not os.path.exists(cf): torch.save(([[None if q is None else q.cpu() for q in p] for p in parts], [q for q in open(log.name).read().splitlines() if "settled" in q]), cf)
if not A.alone: del rest
torch.mps.empty_cache()
D = math.hypot(L, A.b); vr = A.vf * math.sqrt(2 * G * sum(Mt) / D)
off = [T([-L * f2, -A.b * f2, 0]), T([L * f1, A.b * f1, 0])]; vo = [T([vr * f2, 0, 0]), T([-vr * f1, 0, 0])]
if A.alone: parts = parts[:1]; off = [T([0, 0, 0])]; vo = [T([0, 0, 0])]
say(f"# start distance {D:.3f} Mpc, closing speed {vr*1000:.0f} km/s")
cat = lambda j, o=None: torch.cat([p[j] + (o[i] if o else 0) for i, p in enumerate(parts)])
xc, vc, mc, Kc, xg, vg, mg, Kg = cat(0, off), cat(1, vo), cat(2), cat(3), cat(4, off), cat(5, vo), cat(6), cat(7)
xs = torch.stack(off) + (torch.stack([p[10] for p in parts]) if len(parts[0]) > 10 else 0); vs = torch.stack(vo); nc, ng = len(xc), len(xg)
M = rest if A.alone else Mesh(half, A.mesh, G)
say(f"# particles {nc} clock, {ng} gas; mesh cell {M.dx*1000:.1f} kpc")
fg = Fluid(xg, mg, Kg, 5 / 3, True); fg.H = cat(9)
fc = None
if not A.twin:
    fc = Fluid(xc, mc, Kc, 1 + 1 / A.n, A.heat, alpha=A.alpha, beta=2 * A.alpha, Hmin=HM); fc.H = cat(8)
    if A.nopress: fc.press = 0.0
m = torch.cat([mc, mg, T([A.mgal] * len(xs))]); PX = .01; NP = 560; ext = NP * PX / 2
def smap(x, w):
    q = (x[:, :2] + ext) / PX - .5; i = torch.floor(q); f = q - i; ok = ((i >= 0) & (i < NP - 1)).all(1); i = i.clamp(0, NP - 2).long(); o = torch.zeros(NP * NP, device=DEV)
    for a in (0, 1):
        for b in (0, 1): o.index_add_(0, (i[:, 0] + a) * NP + i[:, 1] + b, w * ok * (f[:, 0] if a else 1 - f[:, 0]) * (f[:, 1] if b else 1 - f[:, 1]))
    return o.view(NP, NP).cpu().numpy().astype(float)
blur = lambda S, k=.05: gaussian_filter(S, k / PX, truncate=4)
def peaks(S):
    k = np.argwhere((S == maximum_filter(S, 3)) & (S > .1 * S.max())); k = k[((k > 0) & (k < NP - 1)).all(1)]; out = []
    for i, j in k:
        o = []
        for a, b, c in ((S[i - 1, j], S[i, j], S[i + 1, j]), (S[i, j - 1], S[i, j], S[i, j + 1])): q = a - 2 * b + c; o.append(.5 * (a - c) / q if q < 0 else 0)
        out.append([(i + .5 + o[0]) * PX - ext, (j + .5 + o[1]) * PX - ext])
    return np.array(out)
PA = np.linspace(0, 2 * np.pi, 24, endpoint=False); PR = .1 * np.sqrt((np.arange(12) + .5) / 12); PQ = np.stack([np.outer(PR, np.cos(PA)).ravel(), np.outer(PR, np.sin(PA)).ravel()])
disc = lambda S, c: float(map_coordinates(S, (PQ + np.asarray(c)[:, None] + ext) / PX - .5, order=1).mean()) * 1e14 / (PX * 1000) ** 2 / 1e9
vpass = tpass = 0.; rows = []; t = 0.; st = 0; tn = 0.; smin = 9.; tp = None; t0 = time.time(); step = .01 / TGYR
nA = len(parts[0][0]); LOST = 0.
def loss(al, ids, w, h):
    """change of speed per unit time from the loss, held over a time h. Page's rule: halo against halo. Plain rule: body against the mean of its place."""
    n = M.n ** 3; ids = ids[:nc]; w = w[:nc]; R_ = []; U_ = []
    for a, b in ((0, nA), (nA, nc)):
        i = ids[a:b].reshape(-1); q = w[a:b] * mc[a:b, None]; d = torch.zeros(n, device=DEV).index_add_(0, i, q.reshape(-1)); R_.append(d)
        U_.append([torch.zeros(n, device=DEV).index_add_(0, i, (q * vpc[a:b, k:k + 1]).reshape(-1)) for k in range(3)])
    tot = (R_[0] + R_[1]).clamp(min=1e-20); f = (1 - math.exp(-h / (A.tau / TGYR))) / h; out = torch.zeros_like(xc); both = (R_[0] > 0) & (R_[1] > 0)
    for k in range(3):
        if A.plain or A.plainlate:
            V = (U_[0][k] + U_[1][k]) / tot; out[:, k] = -f * (vpc[:, k] - (V[ids] * w).sum(1))
        else:
            du = torch.where(both, U_[0][k] / R_[0].clamp(min=1e-20) - U_[1][k] / R_[1].clamp(min=1e-20), torch.zeros_like(tot))
            for a, b, o, sg in ((0, nA, R_[1], -1), (nA, nc, R_[0], 1)): out[a:b, k] = sg * f * ((o / tot * du)[ids[a:b]] * w[a:b]).sum(1)
    if A.plainlate: 
        g = 4 * (R_[0] / tot) * (R_[1] / tot); out = out * (g[ids] * w).sum(1)[:, None]
    return out
def forces(reb):
    global hold, hdt
    if reb:
        al = torch.cat([xc, xg, xs]); sv = M.solve(al, m); hold = M.acc(al, *sv)
        if A.tau: hold = torch.cat([hold[:nc] + loss(al, sv[0], sv[1], 3 * (hdt if "hdt" in globals() else .004)), hold[nc:]])
    a = hold; ac = a[:nc].clone(); ag = a[nc:nc + ng] + fg.forces(xg, vpg, reb); dt = fg.dt
    if fc: ac = ac + fc.forces(xc, vpc, reb); dt = torch.minimum(dt, fc.dt)
    if reb: hdt = float(torch.clamp(dt, 2e-5, .008))
    return ac, ag, a[nc + ng:], hdt
if A.test2:                                            # two equal streams lying on each other, places held: exp(-t/tau)?
    k = min(nA, nc - nA); mc[:] = 1.; c_ = [xc[:nA].mean(0), xc[nA:].mean(0)]; xc[:nA] -= c_[0]; xc[nA:] -= c_[1]; xc[nA:nA + k] = xc[:k]; mc[k:nA] = 0; mc[nA + k:] = 0
    vpc = torch.zeros_like(vc); vpc[:nA, 0] = 2.7; ids, w_, _ = M.cic(xc); h = .01 / TGYR; p_ = float((mc * vpc[:, 0]).sum()); N_ = int(round(A.tau / .01))
    for q in range(N_): vpc = vpc + h * loss(None, ids, w_, h)
    say("# TWO STREAMS tau", A.tau, "relative speed after tau over exp(-1):", float(vpc[:k, 0].mean() - vpc[nA:nA + k, 0].mean()) / 2.7 * math.e, "momentum kept to", abs(float((mc * vpc[:, 0]).sum()) / p_ - 1)); sys.exit(0)
vpc, vpg = vc, vg; ac, ag, as_, dt = forces(True)
def mom():
    q = lambda a: a.cpu().double()
    return [float((q(mc) * q(vc[:, k])).sum() + (q(mg) * q(vg[:, k])).sum() + A.mgal * q(vs[:, k]).sum()) for k in range(3)]
p0 = mom(); pscale = float(sum(Mt)) * vr / 4; dens0 = None
say("#   t_Gyr  gal_sep_kpc | d1 s1 f1 | d2 s2 f2 | mean f | lens peaks, xray peaks | f with 100 kpc map | surface mass galaxy - gas, 1e9 Msun/kpc2 (two halves), chi2   (kpc)")
NAMES = "xc xg xs vc vg vs vpc vpg ac ag as_ hold hdt dt t st sep".split(); FN = "K H dK rho P".split(); redo = 0; good = None; sep = 9.
def save(): return [globals()[q] for q in NAMES], [[getattr(f_, q) for q in FN] for f_ in (fg, fc) if f_]
def load(g):
    globals().update(zip(NAMES, g[0]))
    for f_, z in zip([q for q in (fg, fc) if q], g[1]):
        for q, w in zip(FN, z): setattr(f_, q, w)
while True:
    if st % 3 == 0:                                    # the shared graphics processor now and then returns an array of NaN: step back and repeat
        ok_ = math.isfinite(float(sum(q.sum() for q in (xc, xg, vc, vg, ac, ag, xs, fg.H, fg.K, fg.rho)) + (fc.H.sum() + fc.K.sum() if fc else 0)))
        if ok_: good = save()
        else:
            redo += 1; print("# not finite at step", st, "- repeated", flush=True)
            if redo > 60: say("# NOT FINITE"); sys.exit(2)
            load(good); continue
    sep = sep if A.scene else (float((xs[0] - xs[-1]).norm()) if not A.alone else 0.) if st % 3 == 0 or t >= tn else sep
    if A.scene and (st % 3 == 0 or (.68 < sep < .75 and tpass > 0 and sep > smin + .1)):
        dx_ = (xs[0] - xs[1]); dv_ = vs[0] - vs[1]; sep, vrel, rate = torch.stack([dx_.norm(), dv_.norm(), (dx_ * dv_).sum() / dx_.norm()]).tolist()
        if sep < smin: smin = sep; vpass = vrel; tpass = t
        gone = sep > smin + .02 and rate > 0
        if gone and sep >= .721 or (rate < 0 and t > tpass + .03 and sep > smin + .02) or t > 4:
            RS = dict(name=name, vf=A.vf, scene=gone and sep >= .721, sep=sep * 1000, rate=rate * 1000, start=vr * 1000, passage=vpass * 1000, closest=smin * 1000, since=(t - tpass) * TGYR, wall=time.time() - t0, steps=st, momentum=max(abs(a - b) for a, b in zip(p0, mom())) / pscale)
            if RS["scene"]:
                S = smap(torch.cat([xc, xg, xs]), m); X = smap(xg, mg * fg.rho * torch.sqrt(fg.P / fg.rho)); g = xs[:, :2].cpu().numpy(); al = torch.cat([xc, xg, xs])[:, :2]
                RS["m300"] = [float(m[((al - T(q)) ** 2).sum(1) < .09].sum()) for q in g]; np.savez_compressed(f"{DATA}/cache/{name}_maps.npz", S=S.astype("f4"), X=X.astype("f4"), g=g)
                for k in (.05, 0, .1):
                    B = blur(S, k) if k else S; pl = peaks(blur(S, k) if k else blur(S, .02)); px = peaks(blur(X)); e = {}; ip = [int(np.argmin(((px - q) ** 2).sum(1))) for q in g]
                    e["d"] = [1000 * float(np.sqrt(((pl - q) ** 2).sum(1)).min()) for q in g]; e["s"] = [1000 * float(np.sqrt(((px[ip[i]] - g[i]) ** 2).sum())) for i in (0, 1)]
                    e["gal"] = [disc(B, q) for q in g]; e["atgas"] = [disc(B, px[i]) for i in ip]; e["npeaks"] = [len(pl), len(px)]; u = (g[1] - g[0]) / np.linalg.norm(g[1] - g[0])
                    e["fixedgas"] = [disc(B, g[0] + .209 * u), disc(B, g[1] - .194 * u)]; e["middle"] = disc(B, g.mean(0)); e["pl"] = pl.tolist(); e["px"] = px.tolist(); RS[f"map{int(k*1000)}"] = e
                RS["g"] = g.tolist()
            say("# SCENE", json.dumps(RS)); json.dump(RS, open(f"{A.out}/{name}.json", "w")); sys.exit(0)
    elif not A.scene and st % 3 == 0 and t >= tn:
        tn += step * (1 if tp is not None or A.alone or sep < .6 else 5)
        if A.alone:
            c0 = (xc * mc[:, None]).sum(0) / mc.sum(); r_ = ((xc - c0) ** 2).sum(1).sqrt(); k = r_ < .1 * A.R
            dn = float(mc[k].sum()) if A.twin else float(fc.rho[k].mean()); dens0 = dens0 or dn
            rows.append([t * TGYR, dn / dens0]); 
            if len(rows) % 10 == 1: say(f"{t*TGYR:.3f} central density / start {dn/dens0:.4f}")
        else:
            if tp is None and sep > smin + .02: tp = t; say(f"# passage: closest galaxies {smin*1000:.0f} kpc, about t = {t*TGYR:.3f} Gyr")
            smin = min(smin, sep)
            S = smap(torch.cat([xc, xg, xs]), m); S5 = blur(S); pl = peaks(S5); p1 = peaks(blur(S, .1)); px = peaks(blur(smap(xg, mg * fg.rho * torch.sqrt(fg.P / fg.rho)))); g = xs[:, :2].cpu().numpy()
            d = [1000 * np.sqrt(((pl - q) ** 2).sum(1)).min() for q in g]; dw = [1000 * np.sqrt(((p1 - q) ** 2).sum(1)).min() for q in g]; s = [1000 * np.sqrt(((px - q) ** 2).sum(1)).min() for q in g]
            f = [d[i] / max(s[i], 1e-3) for i in (0, 1)]; ip = [np.argmin(((px - q) ** 2).sum(1)) for q in g]; dk = [disc(S5, g[i]) - disc(S5, px[ip[i]]) for i in (0, 1)]      # 1e9 Msun per square kpc
            ch = [sum(max(0, o - k / u) ** 2 / e ** 2 for o, e, k in zip((.31, .18), (.085, .078), dk)) for u in (1.83, 3.1)]
            rows.append([t * TGYR, sep * 1000, d[0], s[0], d[1], s[1], .5 * (f[0] + f[1]), len(pl), len(px), tp is not None, .5 * (dw[0] / max(s[0], 1e-3) + dw[1] / max(s[1], 1e-3)), ch[0], ch[1], dk[0], dk[1]])
            say(f"{t*TGYR:.3f} {sep*1000:6.0f} | {d[0]:5.0f} {s[0]:5.0f} {f[0]:.3f} | {d[1]:5.0f} {s[1]:5.0f} {f[1]:.3f} | {.5*(f[0]+f[1]):.3f} | {len(pl)} {len(px)} | {rows[-1][10]:.3f} | {dk[0]:.2f} {dk[1]:.2f} chi2 {min(ch):.1f}  [step {st}, {time.time()-t0:.0f} s]")
        if tp is not None and (t - tp > 1.5 / TGYR or sep > 1.5) or t * TGYR > (2.5 if A.alone else 6): break
    vc = vc + ac * dt / 2; vg = vg + ag * dt / 2; vs = vs + as_ * dt / 2
    fg.K = torch.clamp(fg.K + fg.dK * dt / 2, min=1e-7)
    if fc: fc.K = fc.K + fc.dK * dt / 2
    xc = xc + vc * dt; xg = xg + vg * dt; xs = xs + vs * dt; vpc = vc + ac * dt / 2; vpg = vg + ag * dt / 2; h0 = dt
    ac, ag, as_, dt = forces(st % 3 == 0)
    vc = vc + ac * h0 / 2; vg = vg + ag * h0 / 2; vs = vs + as_ * h0 / 2
    fg.K = torch.clamp(fg.K + fg.dK * h0 / 2, min=1e-7)
    if fc: fc.K = fc.K + fc.dK * h0 / 2
    t += h0; st += 1
p1 = mom(); dp = max(abs(a - b) for a, b in zip(p0, p1)) / pscale
res = dict(name=name, n=A.n, R=A.R, b=A.b, twin=A.twin, macs=A.macs, mgal=A.mgal, G=A.G, heat=A.heat, vf=A.vf, res=A.res, nopress=A.nopress, alone=A.alone,
           momentum_drift=dp, mass_kept=1.0, steps=st, repeats=redo, wall_s=time.time() - t0, cell_kpc=M.dx * 1000, h_med_kpc=None if A.twin else float(fc.H.median()) * 500)
wf = lambda f: 2 if f >= .54 else 0 if f < .37 else 1
wc = lambda c: 2 if c >= 28.7 else 0 if c < 11.8 else 1
if not A.alone:
    ok = [r for r in rows if r[9] and 500 <= r[1] <= 1000 and min(r[3], r[5]) >= 100]
    post = [r for r in rows if r[9]]; first = []
    for r in post:
        if r[1] > 1000 or (first and r[1] < first[-1][1]): break
        first.append(r)
    fo = [r for r in first if r in ok]; b = min(ok, key=lambda r: r[6]) if ok else None; bo = min(fo, key=lambda r: r[6]) if fo else None
    s7 = min(first, key=lambda r: abs(r[1] - 720)) if first else None
    res.update(kind=b, kind_outbound=bo, at720=s7, closest_kpc=smin * 1000, max_sep=max(r[1] for r in post), n_ok=len(ok), min_chi2=min(min(r[11:13]) for r in ok) if ok else None, chi2_at_kind=min(b[11:13]) if b else None,
               both=sorted((max(wf(r[6]), wc(min(r[11:13]))) for r in ok))[0] if ok else None, share_f=float(np.mean([wf(r[6]) == 0 for r in ok])) if ok else None, share_both=float(np.mean([max(wf(r[6]), wc(min(r[11:13]))) == 0 for r in ok])) if ok else None,
               best_both=min(ok, key=lambda r: (max(wf(r[6]), wc(min(r[11:13]))), max(r[6] / .37, min(r[11:13]) / 11.8))) if ok else None, median_f=float(np.median([r[6] for r in ok])) if ok else None)
else: res.update(dens_min=min(r[1] for r in rows), dens_max=max(r[1] for r in rows))
say("# RESULT", json.dumps(res)); json.dump(dict(res, rows=rows), open(f"{A.out}/{name}.json", "w"))
