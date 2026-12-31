"""LSS2: the program's own checks, RULES section 8, as far as they apply to a satellite in a host.

    python3 -B lss2_checks.py [c2 c3 ...]         prints PASS or FAIL for each, and the numbers

c2  held: 100,000 light bits in a known potential, 3 per cent under and over the speed of escape; a clump at 1,000 km/s
c3  meetings: every outcome against the rules written out a second time, one meeting at a time; momentum, motion,
    height and warmth; the rates against the density laid down
Each check is written from RULES.md, not from lss2.py.
LSS2; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import sys, math
import numpy as np
import lss2
from lss2 import G, A0, D0, STAR, CG, CC, CX, KMEET, GYR


def c2():
    rng = np.random.default_rng(11); b = lss2.Body("draco_1", "O", ncold=20000, nstar=4000, L=0); nh = len(b.m); b.v[:] = 0.         # heavy bits at rest make the known potential
    d = b.x; r = np.sqrt((d * d).sum(1)); o = np.argsort(r); ro = r[o]; mo = b.m[o]; Min = np.cumsum(mo) - .5 * mo; out = np.cumsum((mo / ro)[::-1])[::-1] - .5 * mo / ro; phi_tab = -G * (Min / ro + out)
    n = 100000; rt = np.exp(rng.uniform(np.log(.02), np.log(2.), n)); q = rng.normal(size=(n, 3)); q /= np.sqrt((q * q).sum(1))[:, None]; p = rng.normal(size=(n, 3)); p /= np.sqrt((p * p).sum(1))[:, None]
    over = rng.random(n) < .5; vesc = np.sqrt(-2 * np.interp(rt, ro, phi_tab)); sp = vesc * np.where(over, 1.03, .97)
    nc = 2000; cl = np.array([.3, 0, 0]) + .01 * rng.normal(size=(nc, 3)); vcl = np.array([0, 1000., 0]) + 3 * rng.normal(size=(nc, 3))
    b.x = np.concatenate([b.x, rt[:, None] * q, cl]); b.v = np.concatenate([b.v, sp[:, None] * p, vcl]); b.m = np.concatenate([b.m, np.full(n + nc, 1e-9)]); b.k = np.concatenate([b.k, np.full(n + nc, CX)]); b.cen = np.zeros(3); b.vcen = np.zeros(3)
    held = b.state()["held"]; right = float((held[nh:nh + n] == ~over).mean()); clump = float(held[nh + n:].mean()); heavy = float(held[:nh].mean())
    ok = right >= .99 and clump == 0 and heavy > .999
    print("c2 %s: told right %.4f of 100,000 (line 0.99); of the clump at 1,000 km/s held %.4f (must be 0); of the bits at rest held %.4f" % ("PASS" if ok else "FAIL", right, clump, heavy)); return ok


# ------------------------------------------------------------------ the rules of section 4 a second time, one meeting at a time
def may(bit, halo): return bit["held"] if halo == CG else not bit["held"]
def hown(bit, k): return bit["Hg"] if k == CG else bit["Hc"]
def rest(bit, k): return bit["restG"] if k == CG else bit["restC"]
def depth(bit, k): return bit["yg"] if k == CG else bit["yc"]


def rule_own(setP, ka, kb, w, A, Bb):
    if ka == CX and kb == CX: return ka, kb, w                                         # 1
    if (ka == CX) != (kb == CX):                                                       # 2
        x, kc = (A, kb) if ka == CX else (Bb, ka)
        if w >= 375 or not may(x, kc): return ka, kb, w
        w2 = (.85 * w)**2 - 4 * max(hown(x, kc), 0)
        if w2 < 0: return ka, kb, w
        return (kc, kb, math.sqrt(w2)) if ka == CX else (ka, kc, math.sqrt(w2))
    if w < 750:                                                                        # 3
        if ka != kb and (rest(A, ka) or rest(Bb, kb)): return ka, kb, w
        if setP and w * w < .2 * .5 * (depth(A, ka) + depth(Bb, kb)): return ka, kb, w
        if ka != kb:
            fa = hown(A, ka) - hown(A, kb); fb = hown(Bb, kb) - hown(Bb, ka)            # how far each one's height falls by going over
            if fa >= fb:
                if fa > 0 and may(A, kb): return kb, kb, .85 * w
            elif fb > 0 and may(Bb, ka): return ka, ka, .85 * w
        return ka, kb, .85 * w
    ma, mb = not rest(A, ka), not rest(Bb, kb)                                         # 4
    if not (ma or mb): return ka, kb, w
    cost = (max(-hown(A, ka), 0) if ma else 0) + (max(-hown(Bb, kb), 0) if mb else 0)
    if w * w / 4 < cost: return ka, kb, w
    return (CX if ma else ka), (CX if mb else kb), math.sqrt(w * w - 4 * cost)


def rule_host(setP, k, w, bit, loose, pmoves):
    if k == CX:                                                                        # 5
        if w >= 375: return k, w
        halo = CC if not loose else (CG if bit["held"] else CC)
        if not may(bit, halo): return k, w
        w2 = (.85 * w)**2 - 4 * max(hown(bit, halo), 0)
        return (halo, math.sqrt(w2)) if w2 >= 0 else (k, w)
    moves = not rest(bit, k)
    if w < 750:                                                                        # 7
        if not (loose or (k == CC and not loose) or (moves and pmoves)): return k, w
        if setP and w * w < .2 * .5 * (depth(bit, k) + bit["yl"]): return k, w
        if k == CG and not loose and bit["Hc"] < bit["Hg"] and not bit["held"]: return CC, .85 * w
        return k, .85 * w
    if not moves: return k, w                                                          # 8
    if not loose and pmoves: return k, w                                               # a settled partner that moves: more than can be paid
    cost = max(-hown(bit, k), 0)
    return (CX, math.sqrt(w * w - 4 * cost)) if w * w / 4 >= cost else (k, w)


def c3():
    ok = True; host = lss2.Host()
    for setk in "PJ":
        rng = np.random.default_rng(5 + ord(setk)); b = lss2.Body("draco_1", setk, ncold=40000, nstar=100, L=0); b.host = host; N = len(b.m); cold = np.flatnonzero(b.k != STAR)
        b.k[cold] = rng.choice([CG, CC, CX], len(cold), p=[.5, .25, .25]); b.v = rng.normal(size=(N, 3)) * rng.choice([3., 60., 300., 700.], N)[:, None]
        q = dict(held=rng.random(N) < .5, restG=rng.random(N) < .4, restC=rng.random(N) < .4, Hg=rng.uniform(-4000, 2000, N), Hc=rng.uniform(-4000, 2000, N), yg=rng.uniform(0, 3000, N), yc=rng.uniform(0, 30000, N), yl=rng.uniform(0, 30000, N))
        bit = lambda i: {key: q[key][i] for key in q}
        # own meetings: 20,000 pairs that share no bit
        p = rng.permutation(cold)[:40000]; a, c = p[:20000], p[20000:]; k0, v0 = b.k.copy(), b.v.copy(); b.warm = b.paid = 0.; b.own(a, c, q); bad = 0; kinds = {}
        for i, j in zip(a, c):
            w = float(np.sqrt(((v0[i] - v0[j])**2).sum())); ka, kb, wn = rule_own(setk == "P", k0[i], k0[j], w, bit(i), bit(j)); w1 = float(np.sqrt(((b.v[i] - b.v[j])**2).sum()))
            bad += not (ka == b.k[i] and kb == b.k[j] and abs(wn - w1) < 1e-6 * max(w, 1)); kinds[(k0[i], k0[j], ka, kb, wn != w)] = kinds.get((k0[i], k0[j], ka, kb, wn != w), 0) + 1
        mom = float(np.abs((b.m[:, None] * (b.v - v0)).sum(0)).max() / np.abs(b.m[:, None] * v0).sum()); dK = float((.5 * b.m * ((b.v**2).sum(1) - (v0**2).sum(1))).sum()); books = abs(dK + b.warm + b.paid) / abs(dK)
        good = bad == 0 and mom < 1e-12 and books < 1e-9; ok &= good
        print("c3 set %s own %s: %d of 20,000 pairs differ from the rules written out; %d kinds of outcome met; momentum off by %.1e; motion + warmth + height off by %.1e of the motion lost" % (setk, "PASS" if good else "FAIL", bad, len(kinds), mom, books))
        # meetings with the host's charge
        i = rng.permutation(cold)[:20000]; loose = rng.random(len(i)) < .5; pm = loose | (rng.random(len(i)) < .5); vp = rng.normal(size=(len(i), 3)) * 120.; k0, v0 = b.k.copy(), b.v.copy(); b.host_rules(i, vp, loose, pm, q); bad = 0; kinds = {}
        for n_, ii in enumerate(i):
            wv = v0[ii] - vp[n_]; w = float(np.sqrt((wv**2).sum())); kn, wn = rule_host(setk == "P", k0[ii], w, bit(ii), bool(loose[n_]), bool(pm[n_])); want = v0[ii] + .5 * (wn - w) / max(w, 1e-300) * wv
            bad += not (kn == b.k[ii] and np.abs(want - b.v[ii]).max() < 1e-6 * max(w, 1)); kinds[(k0[ii], kn, wn != w)] = kinds.get((k0[ii], kn, wn != w), 0) + 1
        good = bad == 0; ok &= good; print("c3 set %s host %s: %d of 20,000 meetings differ from the rules written out; %d kinds of outcome met" % (setk, "PASS" if good else "FAIL", bad, len(kinds)))
    # rates: a body as laid down; the count of meetings in one look against the odds from the density it was laid down with
    for name in ("draco_1", "fornax_1"):
        b = lss2.Body(name, "P", L=0); b.middle(); h = 4e-3 * GYR; q = b.state(); r = q["r"]; cold = b.k != STAR; o = np.argsort(r[cold]); rc = r[cold][o]
        ed = rc[::200]; rho = 200 * b.mc1 / (4 / 3 * math.pi * np.diff(ed**3)); mid = .5 * (ed[1:] + ed[:-1]); want = float((1 - np.exp(-KMEET * np.interp(rc, mid, rho) * h)).sum())      # the density in shells of 200 bits
        got = []
        for _ in range(5): c0 = b.count["own"]; v = b.v.copy(); kk = b.k.copy(); b.meet(h); got.append(b.count["own"] - c0); b.v, b.k = v, kk
        good = abs(np.mean(got) / want - 1) < .03; ok &= good; print("c3 rate own %s %s: %.0f meetings in 4 Myr, %.0f from the density laid down, ratio %.4f (line 3 per cent)" % (name, "PASS" if good else "FAIL", np.mean(got), want, np.mean(got) / want))
    b = lss2.Body("draco_1", "P", L=0); b.host = host; b.x += np.array([80., 0, 0]); b.cen = np.array([80., 0, 0]); b.middle(); q = b.state(); h = 100e-3 * GYR; cold = b.k != STAR
    want = float((1 - np.exp(-KMEET * host.at(host.rho, q["R"][cold]) * h)).sum()); got = []
    for _ in range(20): c0 = b.count["host"]; v = b.v.copy(); kk = b.k.copy(); b.with_host(q, h); got.append(b.count["host"] - c0); b.v, b.k = v, kk
    good = abs(np.mean(got) / want - 1) < .03; ok &= good; print("c3 rate host %s: %.0f meetings in 100 Myr at 80 kpc, %.0f from the host's density, ratio %.4f" % ("PASS" if good else "FAIL", np.mean(got), want, np.mean(got) / want))
    return ok


def c1():
    """the acceleration of single bits against the numerical slope of the energy, pull (W) and push (F) apart, the middle held where it is.
    Raw forces, before the net force on the body is taken out. The round part of the push steps by a few per cent whenever two bits swap
    their order in distance, so each bit is shifted outward by a fifth of the gap to its nearest neighbour in distance, and sideways by R_h/5000."""
    ok = True; host = lss2.Host()
    for tag, kw, squash, where in (("as laid", {}, 0., None), ("squashed by 3 per cent", {}, .03, None), ("random directions", dict(quiet=False), 0., None), ("as laid, in the host at 200 kpc", {}, 0., 200.), ("squashed, in the host at 200 kpc", {}, .03, 200.)):
        b = lss2.Body("draco_1", "N", **kw); b.middle(); b.x = b.x * np.array([1 + squash, 1 - squash, 1.])
        if where: b.host = host; b.x += np.array([where, 0, 0]); b.cen = b.cen + np.array([where, 0, 0])
        cen = b.cen.copy(); g = b.k == CG; rng = np.random.default_rng(3); a = b.acc(raw=True); b.k[g] = CX; ag = b.acc(raw=True); b.k[g] = CG; ap = a - ag
        if where: ag = ag - host.acc(b.x)
        d = b.x - cen; r = np.sqrt((d * d).sum(1)); n = d / r[:, None]; rsort = np.sort(r); jj = np.clip(np.searchsorted(rsort, r), 1, len(r) - 2); gaps = np.minimum(r - rsort[jj - 1], rsort[jj + 1] - r); roomy = (r > .2 * b.Rh) & (gaps > np.median(gaps))   # a bit with a neighbour at almost its own distance has no room for the shift
        pick = np.concatenate([rng.choice(np.flatnonzero(g & roomy), 16, replace=False), rng.choice(np.flatnonzero(~g & roomy), 4, replace=False)]); worstW = worstF = 0.
        for i in pick:
            j = np.searchsorted(rsort, r[i]); gap = min(r[i] - rsort[j - 1], rsort[j + 1] - r[i]); t1 = np.cross(n[i], [0, 0, 1.]); t1 /= np.sqrt((t1**2).sum()); t2 = np.cross(n[i], t1); sl = np.zeros((3, 2)); want = np.zeros((3, 2))
            for c_, (dvec, h) in enumerate(((n[i], .2 * gap), (t1, b.Rh / 5000), (t2, b.Rh / 5000))):
                E = []
                for sgn in (1, -1): b.x[i] += sgn * h * dvec; b.cen = cen; E.append(b.acc(energy=True, raw=True)[1]); b.x[i] -= sgn * h * dvec
                sl[c_] = [-(E[0]["W"] - E[1]["W"]) / (2 * h * b.m[i]), -(E[0]["F"] - E[1]["F"]) / (2 * h * b.m[i])]; want[c_] = [ag[i] @ dvec, ap[i] @ dvec]
            worstW = max(worstW, float(np.sqrt(((sl[:, 0] - want[:, 0])**2).sum() / (ag[i]**2).sum())))
            if g[i]: worstF = max(worstF, float(np.sqrt(((sl[:, 1] - want[:, 1])**2).sum() / (ap[i]**2).sum())))
        good = worstW < .01 and worstF < .01; ok &= good; print("c1 %-34s %s: 20 bits; worst miss of the pull %.4f, of the push %.4f of its size (line 0.01)" % (tag, "PASS" if good else "FAIL", worstW, worstF), flush=True)
    return ok


def c4():
    """set J: the force against the slope of the shape energy, momentum, and a body that turns as a whole.
    Shapes are first carried through a made-up flow that strains them by about 30 per cent. Then every bit is given a made-up small velocity, smooth part and rough part;
    the shapes are carried forward and backward through a short time with places held, and the change of the energy is set against the work of the forces."""
    ok = True
    for name, fast in (("draco_1", True), ("draco_1", False), ("fornax_1", True), ("segue_1", True)):
        b = lss2.Body(name, "J"); b.fast = fast; b.middle(); rng = np.random.default_rng(5); N = len(b.m); d = b.x - b.cen; r = np.maximum(np.sqrt((d * d).sum(1)), b.smin); o = np.argsort(r, kind="stable")
        mG = np.where(b.k == CG, b.m, 0.); Mg = np.empty(N); Mg[o] = np.cumsum(mG[o]) - mG[o]; D1 = G * (Mg + .5 * mG) / (r * r * A0); b.vcen = np.zeros(3)
        def field(amp, rough): return amp * (d @ rng.normal(size=(3, 3)) + b.Rh * np.sin(d @ rng.normal(size=(3, 3)) * 3 / b.Rh) + rough * b.Rh * rng.normal(size=(N, 3)))
        b.shapes(D1); b.v = field(.15, 0.); b.shapes(D1, 1.); hs0 = b.hs.copy(); S2 = b.S2
        b.v = field(1., .3); a, E0 = b.shapes(D1); power = float((b.m[:, None] * a * b.v).sum()); eps = 1e-4; Es = []
        for sg in (1, -1): b.hs = hs0.copy(); Es.append(b.shapes(D1, sg * eps)[1])
        slope = (Es[0] - Es[1]) / (2 * eps); miss = abs(slope + power) / abs(power); net = float(np.sqrt(((b.m[:, None] * a).sum(0)**2).sum()) / (b.m * np.sqrt((a * a).sum(1))).sum())
        b.hs = hs0.copy(); om = np.array([.3, -.5, .8]); om /= np.sqrt((om**2).sum()); Wm = np.array([[0, -om[2], om[1]], [om[2], 0, -om[0]], [-om[1], om[0], 0]]); dt = .04; Rc = (np.eye(3) + .5 * dt * Wm) @ np.linalg.inv(np.eye(3) - .5 * dt * Wm)
        for _ in range(50): b.v = (b.x - b.cen) @ Wm.T; b.shapes(D1, dt); b.x = b.cen + (b.x - b.cen) @ Rc.T
        b.v = np.zeros((N, 3)); E1 = b.shapes(D1)[1]; turn = abs(E1 / E0 - 1); good = miss < 1e-3 and net < 1e-10 and turn < 1e-6; ok &= good
        print("c4 %-9s %s %s: shapes strained to S^2 %.3f in the mean, %.2f at most; slope of the shape energy %+.5e against the work of the forces %+.5e, miss %.1e (line 1e-3); net force %.1e of the sum of sizes; after a turn of 2 radians the energy changed by %.1e of itself; the guard at S^2 = 100 acted on %d bits while the shapes were strained" % (
            name, "kernel   " if fast and lss2.KERN is not None else "reference", "PASS" if good else "FAIL", S2[0], S2[1], slope, -power, miss, net, turn, b.count["guard"]), flush=True)
    return ok


def c5():
    """the compiled kernel against the reference lines: forces, energies and shapes on six bodies"""
    import time
    ok = True; h = lss2.Host(); rng = np.random.default_rng(2)
    def both(b, tag, flow=0.):
        out = []
        for fast in (False, True):
            b.fast = fast; keep = b.hs.copy(), b.has.copy(), dict(b.count), b.thrown; t0 = time.time(); a, en = b.acc(energy=True, flow=flow); out.append((a, en, b.hs.copy(), time.time() - t0, b.count["guard"]))
            if not fast: b.hs, b.has, b.count, b.thrown = keep[0], keep[1], keep[2], keep[3]
        (a0, e0, h0, t0, g0), (a1, e1, h1, t1, g1) = out; da = float(np.abs(a1 - a0).max() / np.sqrt((a0 * a0).sum(1)).max()); de = max(abs(e1[k] - e0[k]) / max(abs(e0[k]), 1e-300) for k in e0); dh = float(np.abs(h1 - h0).max())
        good = da < 1e-9 and de < 1e-9 and dh < 1e-9 and g0 == g1
        print("c5 %-48s %s: forces differ by %.1e of the largest, energies by %.1e, shapes by %.1e; the guard acted on %d and %d bits; %.3f s against %.3f s" % (tag, "PASS" if good else "FAIL", da, de, dh, g0, g1, t0, t1), flush=True); return good
    if lss2.KERN is None: print("c5: no kernel loaded; the reference lines are what runs"); return True
    b = lss2.Body("draco_1", "N"); b.middle(); ok &= both(b, "lone, as laid")
    b.x = b.x * np.array([1.03, .97, 1.]); b.middle(); ok &= both(b, "lone, squashed by 3 per cent")
    b = lss2.Body("draco_1", "N", L=0); b.middle(); ok &= both(b, "lone, round part only")
    for R in (80., 200.):
        b = lss2.Body("fornax_1", "P"); b.z = dict(b.z, far=R); b.into_host(h); b.x = (b.x - b.cen) * np.array([1.02, 1., .98]) + b.cen; b.middle(); b.k[40000:42000] = CC; b.k[42000:43000] = CX; ok &= both(b, "in the host at %.0f kpc, bits in C and broken" % R)
    b = lss2.Body("draco_1", "J"); b.z = dict(b.z, far=200.); b.into_host(h); b.middle(); d = b.x - b.cen; v0 = b.v.copy(); b.acc(); b.v = v0 + .15 * (d @ rng.normal(size=(3, 3))); b.acc(flow=1.)
    b.v = v0 + d @ rng.normal(size=(3, 3)) + .05 * rng.normal(size=d.shape); b.k[4000:4400] = CX; ok &= both(b, "set J in the host, shapes strained, one step of flow", flow=.01)
    b.v = v0 + 1.5 * d @ rng.normal(size=(3, 3)); ok &= both(b, "set J, a flow that takes many beyond the guard", flow=1.)
    return ok


if __name__ == "__main__":
    which = sys.argv[1:] or ["c1", "c2", "c3", "c4", "c5"]; res = {w: globals()[w]() for w in which}; print("ALL PASS" if all(res.values()) else "SOME FAIL", res)
