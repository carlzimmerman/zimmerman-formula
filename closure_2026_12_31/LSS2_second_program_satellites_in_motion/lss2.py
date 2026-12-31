"""LSS2, stage (a): bodies, host, gravity and the round push, about the middle of ALL bits. Written from LTF1's RULES.md and
SSF1's frozen page with its addendum; no line of LTF1's second program is used. Fits nothing.

python3 -B lss2.py alone NAME KIND GYR [DT_MYR]     a lone body; KIND P (push, no meetings yet) or O (ordinary cold matter)
python3 -B lss2.py orbit NAME KIND GYR [DT_MYR]     the same body in the host, against a single point on the same orbit

Stage (a) has no meetings, no held search, no shapes and only the round part of pull and push; these come in later stages.
Units kpc, km/s, Msun. LSS2; information only; adopts nothing; moves no gate word; kappa = 1/2, 5.41 and L* FITTED."""
import os, re, sys, json, math, time
import numpy as np
ME = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(ME))
G, A0, GYR = 4.30197e-6, 3490.54, 1.022712
D0, EPS, B = 0.0740741, 0.003, 0.0752; E1 = D0 / (1 - D0)
LIST = ROOT + "/closure_2026_12_24/SDR1_satellites_under_the_drag/sdr1_list.out"
PAT = re.compile(r"^(\S+)\s+(\S+)\s+Rh ([\d.]+) kpc, spread ([\d.]+) \+- ([\d.]+), stars ([\d.e+]+) Msun, now at (\d+) kpc, orbit without drag (\d+) to (\d+)")


def sats():
    z = {}
    for l in open(LIST):
        m = PAT.match(l)
        if m: z[m.group(1)] = dict(kind=m.group(2), Rh=float(m.group(3)), spread=float(m.group(4)), err=float(m.group(5)), stars=float(m.group(6)), near=float(m.group(8)), far=min(float(m.group(9)), 300.))
    return z


def E_of_D(D):
    """the push of RULES section 2"""
    q = 1 + EPS - D; root = (-q + np.sqrt(q * q + 4 * EPS * D)) / (2 * EPS)
    return np.where(D <= D0, 0., np.minimum((D - D0) / EPS, root))


def wall(D):
    t = np.clip(2 * D / D0 - 1, 0, 1); return 12 * B * t * (1 - t) / D0


def solve_E(g):
    """E with E - D = g and D = max(D0, E/(1+E)) + eps E (section 5); g = the pull of the ordinary matter over a0"""
    lo = np.zeros_like(g); hi = 10 + 10 * g
    for _ in range(80):
        mid = .5 * (lo + hi); f = mid - np.maximum(D0, mid / (1 + mid)) - EPS * mid - g
        lo = np.where(f < 0, mid, lo); hi = np.where(f < 0, hi, mid)
    return .5 * (lo + hi)


class Host:
    """6.6e10 Msun, Hernquist of scale 3 kpc; settled charge on the law to its edge; loose beyond, straight to 20 times at 300 kpc"""
    def __init__(s):
        s.R = np.geomspace(1e-3, 3000., 8000); ms = 6.6e10 * (s.R / (s.R + 3.))**2; g = G * ms / (s.R**2 * A0)
        mc = (solve_E(g) - g) * A0 * s.R**2 / G; s.edge = float(s.R[np.argmax(g < E1 - (D0 + EPS * E1))]); me = float(np.interp(s.edge, s.R, mc))
        mc = np.where(s.R <= s.edge, mc, me + (20 * 6.6e10 - me) * np.clip((s.R - s.edge) / (300. - s.edge), 0, 1)); s.M = ms + mc
        f = G * s.M / s.R**2; s.phi = -(np.concatenate([np.cumsum((.5 * (f[1:] + f[:-1]) * np.diff(s.R))[::-1])[::-1], [0.]]) + G * s.M[-1] / s.R[-1])

    def acc(s, x):
        R = np.sqrt((x * x).sum(-1)); return (-G * np.interp(R, s.R, s.M) / np.maximum(R, 1e-9)**3)[..., None] * x

    def start(s, far, near):
        pa, pp = np.interp([far, near], s.R, s.phi); return math.sqrt(2 * (pp - pa) / (1 - far * far / (near * near)))


class Body:
    def __init__(s, name, kind="P", draw=1, body="T", ncold=40000, nstar=4000):
        z = sats()[name]; s.z, s.kind, s.Rh = z, kind, z["Rh"]; a = s.Rh / 1.8153; rc = 60 * a; rng = np.random.default_rng(7919 * draw + len(name))
        r = np.geomspace(1e-4 * s.Rh, rc, 20000); ms = z["stars"] * (r / (r + a))**2 / (rc / (rc + a))**2; g = G * ms / (r * r * A0)
        mc = np.maximum.accumulate((solve_E(g) - g) * A0 * r * r / G); rend = 4 * s.Rh if body == "T" else float(r[np.argmax(g < E1 - (D0 + EPS * E1))])
        mend = float(np.interp(rend, r, mc)); mc = np.minimum(mc, mend); s.rend, s.mcold = rend, mend
        rs = np.interp(rng.random(nstar) * ms[-1], ms, r); rcold = np.interp((np.arange(ncold) + .5) / ncold * mend, mc, r)
        def dirs(n): q = rng.normal(size=(n, 3)); return q / np.sqrt((q * q).sum(1))[:, None]
        mt = ms + mc; f = G * mt / (r * r); rho = np.gradient(ms, r) / (4 * np.pi * r * r) + 1e-300
        I = np.concatenate([np.cumsum((.5 * ((rho * f)[1:] + (rho * f)[:-1]) * np.diff(r))[::-1])[::-1], [0.]]); sig = np.sqrt(I / rho)
        psi = np.concatenate([np.cumsum((.5 * (f[1:] + f[:-1]) * np.diff(r))[::-1])[::-1], [0.]]) + G * mt[-1] / r[-1]
        def speeds(rad):
            v = rng.normal(size=(len(rad), 3)) * np.interp(rad, r, sig)[:, None]; sp = np.sqrt((v * v).sum(1)); top = .95 * np.sqrt(2 * np.interp(rad, r, psi))
            return v * np.minimum(1., top / np.maximum(sp, 1e-12))[:, None]
        s.x = np.concatenate([rs[:, None] * dirs(nstar), rcold[:, None] * dirs(ncold)]); vc = speeds(rcold) if kind == "O" else np.zeros((ncold, 3))
        s.v = np.concatenate([speeds(rs), vc]); s.m = np.concatenate([np.full(nstar, ms[-1] / nstar), np.full(ncold, mend / ncold)])
        s.star = np.arange(nstar + ncold) < nstar; s.G = (~s.star) & (kind != "O"); s.cen = np.zeros(3); s.vcen = np.zeros(3); s.smin = .03 * s.Rh; s.host = None; s.pt = None; s.t = 0.
        s.x -= np.average(s.x, 0, s.m); s.v -= np.average(s.v, 0, s.m)

    def middle(s):
        """mean place and velocity of all bits within 10/3 R_h of the last middle, repeated until it stands still"""
        rb2 = (10 / 3 * s.Rh)**2
        for _ in range(30):
            k = ((s.x - s.cen)**2).sum(1) < rb2; c = np.average(s.x[k], 0, s.m[k]); done = ((c - s.cen)**2).sum() < (1e-5 * s.Rh)**2; s.cen = c
            if done: break
        s.vcen = np.average(s.v[k], 0, s.m[k])

    def acc(s):
        d = s.x - s.cen; r = np.sqrt((d * d).sum(1)); o = np.argsort(r); n = len(r); rs = np.maximum(r, s.smin)
        Ma = np.empty(n); Ma[o] = np.cumsum(s.m[o]) - .5 * s.m[o]; mg = np.where(s.G, s.m, 0.)[o]; Mg = np.empty(n); Mg[o] = np.cumsum(mg) - .5 * mg
        ar = -G * Ma / (rs * rs); D1 = G * Mg / (rs * rs * A0); ar += np.where(s.G, A0 * (E_of_D(D1) - wall(D1)), 0.)
        a = (ar / np.maximum(r, 1e-12))[:, None] * d
        return a + s.host.acc(s.x) if s.host is not None else a

    def run(s, gyr, dt_myr, look=0.1, say=True):
        dt = dt_myr * 1e-3 * GYR; nl = max(1, round(look * GYR / dt)); steps = round(gyr * GYR / dt); s.middle(); out = [s.read()]; a = s.acc()
        for i in range(1, steps + 1):
            s.v += .5 * dt * a; s.x += dt * s.v; s.t += dt; s.middle(); a = s.acc(); s.v += .5 * dt * a
            if s.pt is not None:         # a single point, moved with the same step in the host's pull alone
                p, q = s.pt; q = q + .5 * dt * s.host.acc(p); p = p + dt * q; q = q + .5 * dt * s.host.acc(p); s.pt = [p, q]
            if i % nl == 0:
                out.append(s.read())
                if say: print("  t %.2f  middle at %.4f R_h (host %.2f kpc)  stars' half radius %.4f  spread %.3f  cold inside 4/3 R_h %.4e" % (out[-1]["t"], out[-1]["off"] / s.Rh, out[-1]["R"], out[-1]["rh"], out[-1]["sp"], out[-1]["cold"]), flush=True)
        return out

    def read(s):
        d = s.x - s.cen; r = np.sqrt((d * d).sum(1)); st = s.star; k = st & (r < s.Rh); w = s.v[k] - s.vcen
        return dict(t=s.t / GYR, off=float(np.sqrt(((s.cen - s.point())**2).sum())), R=float(np.sqrt((s.cen**2).sum())),
                    rh=float(np.median(r[st])), sp=float(np.sqrt((w * w).mean())) if k.sum() > 5 else 0., cold=float(s.m[(~st) & (r < 4 / 3 * s.Rh)].sum()))

    def point(s):
        """where a single point on the same orbit is now (the start, for a lone body)"""
        return s.pt[0] if s.pt is not None else np.zeros(3)


def main():
    cmd, name, kind, gyr = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4]); dtm = float(sys.argv[5]) if len(sys.argv) > 5 else .2; t0 = time.time()
    b = Body(name, kind); print("%s %s: R_h %.3f kpc, stars %.2e, cold %.3e Msun out to %.3f kpc, step %.3f Myr" % (name, kind, b.Rh, b.z["stars"], b.mcold, b.rend, dtm), flush=True)
    if cmd == "orbit":
        h = Host(); b.host = h; x0 = np.array([b.z["far"], 0., 0.]); v0 = np.array([0., h.start(b.z["far"], b.z["near"]), 0.]); b.x += x0; b.v += v0; b.cen = x0.copy(); b.pt = [x0.copy(), v0.copy()]
        print("host: edge %.1f kpc, cold inside the edge %.3e, inside 300 kpc %.3e Msun; start at %.0f kpc with %.1f km/s for a near point of %.0f" % (h.edge, np.interp(h.edge, h.R, h.M) - 6.6e10 * (h.edge / (h.edge + 3))**2, np.interp(300., h.R, h.M) - 6.6e10 * (300 / 303.)**2, b.z["far"], v0[1], b.z["near"]), flush=True)
        out = b.run(gyr, dtm); R = [o["R"] for o in out]
        print("near point reached by the body %.2f kpc (asked %.0f); largest distance from the point %.3f kpc = %.3f of its distance from the host" % (min(R), b.z["near"], max(o["off"] for o in out), max(o["off"] / o["R"] for o in out)))
    else:
        out = b.run(gyr, dtm); print("middle moved at most %.4f R_h; half radius %.4f to %.4f; cold inside 4/3 R_h %.4e to %.4e" % (max(o["off"] for o in out) / b.Rh, out[0]["rh"], out[-1]["rh"], out[0]["cold"], out[-1]["cold"]))
    print("%.0f s" % (time.time() - t0))


if __name__ == "__main__": main()
