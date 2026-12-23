"""TCL3 blind: probes of weak places (no vote). python3 -B probe.py nobody | switch SEED | curl TAG  -> appended to probes.out"""
from nb import *
def say(s): print(s, flush=True); open(os.path.join(HERE, 'probes.out'), 'a').write(s + '\n')
md = sys.argv[1]; t1 = age(ZOBS)
def peak(S, R=500., b=60.):                      # densest cold place near the body
    xc = S.x[:S.nc]; near = np.where(((xc - S.body['x']) ** 2).sum(1) < R * R)[0]; T = cKDTree(xc[near]); X = xc[near]
    return X[int(np.argmax([((1 - ((X[j] - X[i]) ** 2).sum(1) / b ** 2) ** 2).sum() for i, j in enumerate(T.query_ball_point(X, b))]))]
def ratio(S, c, a0, R=RAD):
    r = np.sqrt(((S.x - c) ** 2).sum(1)); C = np.array([S.m[:S.nc][r[:S.nc] < q].sum() for q in R]); B = np.array([S.m[S.nc:][r[S.nc:] < q].sum() for q in R])
    if S.body['m'] > 1:                          # body as a shifted sphere: mean over directions of its enclosed mass by sampling
        rng = np.random.default_rng(3); n = 40000; u = np.interp(rng.random(n), fbody(np.linspace(1, 2000, 4000)), np.linspace(1, 2000, 4000)) * S.Rb() / 2000; d = rng.normal(size=(n, 3)); p = S.body['x'] + u[:, None] * d / np.sqrt((d * d).sum(1))[:, None]
        rr = np.sqrt(((p - c) ** 2).sum(1)); B = B + S.body['m'] * np.array([(rr < q).mean() for q in R])
    f = G / (a0 * np.asarray(R) ** 2); return C * f / Klaw(B * f), C
def back(tag, a0, tau):
    d = np.load(os.path.join(EXT, tag + '.npz')); return Run(d['x'].astype(float), d['v'].astype(float), d['m'], int(d['nc']), a0, tau, float(d['t']), body=dict(x=d['bx'].copy(), v=d['bv'].copy(), m=float(d['bm'])))
if md == 'nobody':                               # control in which ordinary matter stays as points
    x, v, m, nc, t0, link, info = start(int(sys.argv[2]), 80); S = Run(x, v, m, nc, None, 0., t0, eps=28.); S.join = lambda: None; T0 = time.time()
    while S.t < age(2.) - 1e-9: S.step(age(2.))
    nl = info['nlight']; S.startbody(.2 * link / 3); S.body['m'] = 1e-6; S.acc(); Q = []; nx = t1 - 2
    while S.t < t1 - 1e-9:
        S.step(t1)
        if S.n % 5 == 0 or S.t >= nx: S.body['x'] = peak(S); S.body['v'] = np.zeros(3)   # massless marker that sits on the densest place
        if S.t >= nx: Q.append([ratio(S, S.body['x'], A0[f])[0] for f in A0]); nx += .1
    Q = np.array(Q).mean(0); say(f"nobody seed {sys.argv[2]} (80^3 places, softening 28): control with ordinary matter as points, about the densest cold place: k {'; '.join(f + ' ' + ' '.join(f'{np.log(max(y, 1e-3)):.2f}' for y in q) for f, q in zip(A0, Q))} at {RAD.astype(int)} kpc; {time.time() - T0:.0f} s")
if md == 'switch':                               # the finished ordinary cluster, push switched on: how long does its core last?
    for f in A0:
        S = back(f's{sys.argv[2]}_ctrl', A0[f], 0.); S.join = lambda: None; ts = S.t; nx = 0; L = []
        while S.t < ts + 1.5 - 1e-9:
            if S.t >= ts + nx - 1e-9: q, C = ratio(S, peak(S), A0[f]); L.append(f'{nx:.2f}: {q[1]:.2f} ({q[3]:.2f})'); nx += .05 if nx < .39 else .2
            S.step(min(ts + max(nx, .001), ts + 1.5))
        say(f'switch seed {sys.argv[2]} {f}: push switched on in the finished control cluster; Gyr: K/K_law at 100 (200) kpc about the densest cold place: ' + ', '.join(L))
if md == 'curl':                                 # how far is the stand-in push from being the gradient of anything? net force of the push on the whole
    tag = sys.argv[2]; f = tag.split('_')[1]; a0 = A0[f]; S = back(tag, a0, 0.); net = np.sqrt((S.pnet ** 2).sum()); D0 = .08 / 1.08 * H(ZOBS) / H0
    q = np.sqrt((S.gc[:S.nc] ** 2).sum(1)); tot = (S.m[:S.nc] * a0 * push(S.D, D0)).sum(); w = np.sqrt(((S.x[:S.nc] - S.body['x']) ** 2).sum(1)) < 1000
    n = 64
    for half in (1000., 3000.):
        g = (np.arange(n) + .5) / n * 2 * half - half; X = np.stack(np.meshgrid(g, g, g, indexing='ij'), -1).reshape(-1, 3); P = X + S.body['x']
        ac = pull(np.r_[S.x[:S.nc], P], np.r_[S.m[:S.nc], np.zeros(n ** 3)], np.zeros((S.nc + n ** 3, 3)), S.nc, 20., False)[0][S.nc:] * G; ac += 4 * np.pi * G / 3 * RC * Om * FC * (1 + ZOBS) ** 3 * P
        A = np.sqrt((ac ** 2).sum(1)); E = (-a0 * push(A / a0, D0) / A)[:, None] * ac; W = np.cos(np.pi / 2 * np.clip(np.sqrt((X ** 2).sum(1)) / half, 0, 1)) ** 2
        F = np.stack([np.fft.fftn((E[:, i] * W).reshape(n, n, n)) for i in range(3)], -1); k = np.fft.fftfreq(n); K = np.stack(np.meshgrid(k, k, k, indexing='ij'), -1); k2 = (K ** 2).sum(-1); k2[0, 0, 0] = 1; lon = (F * K).sum(-1)[..., None] * K / k2[..., None]
        say(f'curl {tag}: part of the push field that is no gradient, within {half:.0f} kpc (tapered): {np.sqrt((np.abs(F - lon) ** 2).sum() / (np.abs(F) ** 2).sum()):.3f} of its size')
    say(f'curl {tag}: net force of the push on all cold matter over the sum of its sizes {net / tot:.3f}; the net alone moves the cold matter by {net / S.m[:S.nc].sum() * KMS:.1f} km/s in 1 Gyr')
