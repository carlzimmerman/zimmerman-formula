"""Step 8: could something fake a low q of the slow hosts? usage: s8_fakes.py mocks|noise|cells|old|blue"""
import os, sys, time, json, numpy as np, core as c, real
mode = sys.argv[1]; foot = 'canonical'; a0 = c.A0[foot]; CL = dict(slow=(70, 190), middle=(190, 225), fast=(225, 450)); t0 = time.time()
src = open(os.path.join(c.HERE, 's4b_mocks.py')).read(); exec(src[src.index('def draw'):src.index('NM = 60')]); rng = np.random.default_rng(21)
if mode == 'mocks':
    P, D = real.load(); O = json.load(open(os.path.join(c.HERE, 'tmp', 'main_canonical_0.json')))
    for nm, (lo, hi) in CL.items():
        S = c.Sample(P, hostcut=(P['h5_S'] > lo) & (P['h5_S'] <= hi) & (P['h5_m'] > 10.9)); w = 1/S.n[S.h]; Mb = (c.held(S, foot)*10**S.H['m'])[S.h]; lq, k0, k1, b = O['p'][nm]
        x = np.exp(k0 + k1*(S.m - 11.2))*(S.R/c.R0)**-b; phi = x/(1 + x); gam = b + 1
        res = {}
        for world in ('law everywhere', 'Hubble flow beyond 1 Mpc'):
            for q in ((np.exp(lq), 1.) if world[0] == 'l' else (1.,)):
                L = []
                for t in range(30):
                    comp = rng.random(len(S.R)) < phi; dv = draw(S, q*Mb, comp, gam)
                    if world[0] == 'H':       # those far along the line of sight move with the expansion, held back near 1 Mpc
                        zz = S.R*rng.standard_t(gam - 1, len(S.R))/np.sqrt(gam - 1); r = np.sqrt(S.R**2 + zz**2); s2 = c.s2_law(q*Mb, np.minimum(r, 3000.), gam, a0); far = comp & (r > 1000.)
                        # same law dispersion inside, flow outside
                        vv = .07*zz*(1 - (1000./np.maximum(r, 1000.))**1.5) + rng.normal(size=len(r))*100.; dv = np.where(far, vv, dv); near = comp & ~far; dv = np.where(near, rng.normal(size=len(r))*np.sqrt(s2 + c.EPAIR**2), dv); k = np.abs(dv) < 2000
                    else: k = np.ones(len(dv), bool)
                    L.append(c.fit(S, np.where(k, dv, 1999.), Mb, w*k, a0, start=[np.log(q), k0, k1, b])['lnq'])
                L = np.array(L); print('%-6s %-26s planted q %.2f back %.3f, ratio %.3f +- %.3f, scatter of ln q %.3f' % (nm, world, q, np.exp(L.mean()), np.exp(L.mean())/q, L.std()/np.sqrt(30), L.std()))
if mode == 'noise':
    P, D = real.load(); P = {k: P[k] for k in P.files}; S0 = P['h5_S'].copy(); e = P['h5_Serr']; k = (P['h5_m'] > 10.9)
    print('formal error of the central speed, median: slow %.3f middle %.3f fast %.3f' % tuple(np.median(e[k & (S0 > a) & (S0 <= b)]) for a, b in CL.values()))
    for f in (0., .6, 1.2):
        L = []
        for t in range(1 if f == 0 else 8):
            P['h5_S'] = np.clip(S0*np.exp(f*e*rng.normal(size=len(S0))), 71, 449); o = real.run(P, D, foot, nd=0); L.append([o['p'][n][0] for n in ('slow', 'middle', 'fast')])
        L = np.exp(np.mean(L, 0)); print('extra noise of %.1f times the formal error (0.6 is its true size, step 2b) added to the central speeds: q slow %.2f middle %.2f fast %.2f' % (f, *L))
if mode == 'cells':
    P, D = real.load()
    for a, b in ((10.6, 10.9), (10.9, 11.1), (11.1, 11.3), (11.3, 11.8)):
        o = real.run(P, D, foot, nd=20, mlo=a, mhi=b); print('log M %.1f-%.1f: ' % (a, b), '; '.join('%s q %.2f +- %.2f (held %.2f)' % (n, np.exp(o['p'][n][0]), np.exp(o['p'][n][0])*np.std(np.array(o['dr'][n])[:, 0]), o['held'][i]) for i, n in enumerate(('slow', 'middle', 'fast'))))
if mode == 'old':
    from astropy.io import fits
    from scipy.spatial import cKDTree
    P, D = real.load('old')
    for f in c.A0: print('OLD SKY (instrument check, not evidence)', real.line('main', real.run(P, D, f, nd=30, seed=3)), flush=True)
    d = fits.open(os.path.join(c.HERE, '..', '..', '..', '_external_data', 'desi_dr1_bgs_groups_v1.0', 'bgs-groups-dr1-v1.0.fits'), memmap=True)[1].data
    fl = np.array(d['Z_ASSIGNED_FLAG']); z = np.array(d['Z'], float); m = np.array(d['LOGMSTAR'], float); q = np.array(d['QUIESCENT'], bool); s = (z > .01) & (z < .16) & (m > 9.5); fl, z, m, q = fl[s], z[s], m[s], q[s]
    un = lambda r, e: np.c_[np.cos(e)*np.cos(r), np.cos(e)*np.sin(r), np.sin(e)]; u = un(np.radians(np.array(d['RA'], float)[s]), np.radians(np.array(d['DEC'], float)[s]))
    g = np.load(os.path.join(c.HERE, 'tmp', 'gal.npz')); co = g['co']; m = np.where(fl == -1, m + np.where(q, co[0][0] + co[0][1]*(m - 11) + co[0][2]*(z - .08), co[1][0] + co[1][1]*(m - 11) + co[1][2]*(z - .08)), m)
    T = cKDTree(u); H = {k: P['h5_' + k] for k in ('m', 'z', 'S', 'da', 'ra', 'dec')}; uh = un(np.radians(H['ra']), np.radians(H['dec'])); L = T.query_ball_point(uh, 2*np.sin(1/H['da']/2)); n = np.array([len(x) for x in L]); a = np.repeat(np.arange(len(n)), n); b = np.concatenate([np.array(x, int) for x in L]).astype(int)
    R = 2*np.arcsin(np.linalg.norm(u[b] - uh[a], axis=1)/2)*H['da'][a]*1000; dvn = 299792.458*(z[b] - H['z'][a])/(1 + H['z'][a]); own = (fl[b] == 0) | (fl[b] == -1)
    bad = (R > 5) & (np.abs(dvn) < 1500) & (m[b] > H['m'][a] - .5) & own; one = np.bincount(a[bad], minlength=len(n)) > 0; unk = np.bincount(a[(R > 5) & (R < 300) & (m[b] > H['m'][a] - .5) & (np.abs(dvn) < 1500) & ~own], minlength=len(n)) > 0
    for nm, (lo, hi) in CL.items(): k = (H['S'] > lo) & (H['S'] <= hi) & (H['m'] > 10.9); hp = np.zeros(len(k), bool); hp[np.unique(P['p5_h'][(P['p5_R'] > 30) & (P['p5_R'] < 300)])] = True; print('%-6s share of SDSS-lone hosts with a companion that DESI shows to have a neighbour above host - 0.5 dex: %.2f; with an unmeasured one inside 300 kpc: %.2f' % (nm, one[k & hp].mean(), unk[k & hp].mean()))
    for f in c.A0: print('OLD SKY', real.line('lone by DESI too', real.run(P, D, f, nd=30, seed=4, hostcut=~one & ~unk)), flush=True)
if mode == 'blue':
    P, D = real.load('freshblue')
    for nm, lo, hi, a, b in (('all', 70, 190, 10.9, 11.8), ('', 70, 190, 10.6, 10.9), ('', 70, 190, 10.9, 11.1), ('', 70, 190, 11.1, 11.8)):
        S = c.Sample(P, hostcut=(P['h5_S'] > lo) & (P['h5_S'] <= hi) & (P['h5_m'] > a) & (P['h5_m'] < b)); dv = D['dv5'][S.idx]; w = 1/S.n[S.h]; f = c.fit(S, dv, None, w, 1., free_sigma=True); n = len(S.hu); e = []
        for t in range(25): e.append(100*np.exp(c.fit(S, dv, None, w*np.bincount(rng.integers(0, n, n), minlength=n)[S.pos], 1., free_sigma=True, start=f['p'])['lnq']))
        print('BLUE lone hosts, central speed 70-190, log M %.1f-%.1f: dispersion %.0f +- %.0f km/s, hosts %d, mean log M %.2f' % (a, b, 100*np.exp(f['lnq']), np.std(e), n, P['h5_m'][S.hu].mean()))
print('seconds %.0f' % (time.time() - t0))
