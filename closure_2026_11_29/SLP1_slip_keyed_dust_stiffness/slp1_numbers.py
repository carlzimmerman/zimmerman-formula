#!/usr/bin/env python3
"""SLP1 numbers (criteria sha256 581a66a1...): T1 ratio, T2 transit Hessian on 12 keys x 12 cells per footing,
T3 read-back, band rows, drag ratio, KA3-KA5. Flags: --mt1 (frame coupling dropped), --mt2 (C -> -C).
Units inside T2: kpc, c = 1. Inputs: neon_push/work/NEON01_relativistic_scope/neon01.json (cells, v_k, R_k, v_f) and
closure_2026_11_28/AEK1_aether_kinetic_law_frame/aek1_numbers.json (s_gal, rho_bg/rho_law, M1_ratio_at_mu_in).
"""
import json, sys, time
import mpmath as mp
import sympy as sp
sys.path.insert(0, '.')
import slp1_derive as SD

mp.mp.dps = 60
MT1 = '--mt1' in sys.argv; MT2 = '--mt2' in sys.argv; A1 = '--A1' in sys.argv   # A1 POST HOC: rho_d at the amount line
tag = '_MT1' if MT1 else ('_MT2' if MT2 else ('_A1_posthoc' if A1 else ''))
ROOT = '../../'
t0 = time.time()
log = []
def p(*a):
    s = " ".join(str(x) for x in a); print(s); log.append(s)

c = mp.mpf('299792458'); G = mp.mpf('6.67430e-11'); kpc = mp.mpf('3.0856775814913673e19'); Mpc = 1000*kpc
A0 = {'canonical': mp.mpf('9.3603e-11'), 'alt': mp.mpf('1.1312e-10')}
MU_HI = mp.mpf('8.89e6')/Mpc                      # per m
MU_LO = {'canonical': mp.mpf('1.00')/Mpc, 'alt': mp.mpf('0.77')/Mpc}
W1_GAL = {'canonical': {'KiDS': mp.mpf('1.00'), 'SPARC': mp.mpf('7.08')}, 'alt': {'KiDS': mp.mpf('0.77'), 'SPARC': mp.mpf('5.62')}}
LINE_AMT = {'canonical': 0.345, 'alt': 0.215}

rows = json.load(open(ROOT + 'neon_push/work/NEON01_relativistic_scope/neon01.json'))['rows']
aek = json.load(open(ROOT + 'closure_2026_11_28/AEK1_aether_kinetic_law_frame/aek1_numbers.json'))
OUT = dict(lane='SLP1', mutate=tag or None, criteria_sha256='581a66a1efedb09fb4de7f897cfe5dbfd3ba560648ca95bb8f2bbd6100b1aeb1')

# ---------- symbolic -> numeric quartic ----------
L1, H, vars_ = SD.build_H(mt1=MT1)
om, k = sp.symbols('omega k')
D = sp.Matrix([[-sp.I*om, 0], [sp.I*k, 0], [0, 1], [0, -sp.I*om], [0, sp.I*k]])
hs = sp.symbols('h0:25')
Hg = sp.Matrix(5, 5, lambda i, j: hs[min(i, j)*5 + max(i, j)])
Dc = D.applyfunc(lambda e: e.subs(sp.I, -sp.I))
Mg = (Dc.T*Hg*D)
detp = sp.Poly(sp.expand(Mg.det()), om)
coef_fns = [sp.lambdify((k,) + hs, cf, 'mpmath') for cf in detp.all_coeffs()]
syms = (SD.Q0, SD.E0, SD.En, SD.f0, SD.f1, SD.f2, SD.C, SD.c123)
H_fns = [[sp.lambdify(syms, H[i, j], 'mpmath') for j in range(5)] for i in range(5)]
tad_fn = sp.lambdify(syms, sp.diff(L1, SD.z), 'mpmath')
Kfr00 = H[0, 0].subs(SD.E0, 1)
Kfr_fn = sp.lambdify(syms, Kfr00, 'mpmath')
Kdu = [H[0, 0].subs(SD.En, 1), H[3, 3].subs(SD.En, 1)]   # dust rest: background frame moves, dust at rest
Kdu_fn = [sp.lambdify(syms, e, 'mpmath') for e in Kdu]

def keyset(xe, mlo2, mhi2):
    keys = {}
    R = (mhi2 - mlo2)/mlo2 - 1
    for n in ['1/2', '1', '2', '4', '8']:
        nn = mp.mpf(sp.Rational(n)); xc = xe/R**(1/nn)
        keys['K1(n=%s)' % n] = (lambda X, xc=xc, nn=nn: mlo2 + (mhi2 - mlo2)/(1 + (X/xc)**nn))
    for n in ['1/2', '1', '2']:
        nn = mp.mpf(sp.Rational(n)); xc = xe/mp.log((mhi2 - mlo2)/mlo2)**(1/nn)
        keys['K2(n=%s)' % n] = (lambda X, xc=xc, nn=nn: mlo2 + (mhi2 - mlo2)*mp.exp(-(X/xc)**nn))
    for w in ['0.25', '0.5', '1', '2']:
        ww = mp.mpf(w)
        phi = (mp.log(2*mlo2) - mp.log(mhi2))/(mp.log(mlo2) - mp.log(mhi2))
        u = mp.atanh(2*phi - 1); lxm = mp.log10(xe) - ww*u
        keys['K3(w=%s)' % w] = (lambda X, ww=ww, lxm=lxm: mp.exp(mp.log(mhi2) + (mp.log(mlo2) - mp.log(mhi2))*(1 + mp.tanh((mp.log10(X) - lxm)/ww))/2))
    return keys

def gam(v): return 1/mp.sqrt(1 - v**2)

def cell_inputs(r):
    foot = r['footing']; key = '%s|%s|%d|%s' % (foot, r['z'], r['k'], r['logMb'])
    Rk = mp.mpf(r['R_k_kpc'])*kpc; vf = mp.mpf(r['v_f_kms'])*1000; vk = mp.mpf(r['v_k_kms'])*1000
    a = vf**2/Rk; a0 = A0[foot]
    Cc = 2*a0**2/(a0 + a)**2
    s_gal = mp.mpf(aek['galaxy'][key]['s_gal_kms'])*1000
    c123 = (s_gal/c)**2
    rho_law = vf**2/(4*mp.pi*G*Rk**2)
    rho_d = (mp.mpf(LINE_AMT[foot]) if A1 else mp.mpf(aek['Q4'][key]['rho_bg_over_rho_law']))*rho_law
    return dict(key=key, foot=foot, Rk=Rk, vf=vf, vk=vk, a=a, C=Cc, c123=c123, rho_law=rho_law, rho_d=rho_d,
                M1=aek['Q4'][key]['M1_ratio_at_mu_in'])

def evaluate(ci, fkey, v0):
    """T2 at dust speed v0 (m/s); returns dict. kpc, c = 1 inside."""
    b = v0/c; g0 = gam(b); x0 = g0 - 1
    fx = lambda X: fkey(X)*kpc**2            # kpc^-2
    F0 = fx(x0); F1 = mp.diff(fx, x0); F2 = mp.diff(fx, x0, 2)
    q = 4*mp.pi*G*ci['rho_d']/(c**2*(F0/kpc**2))   # Q0 - 1 at fixed charge, leading order
    Q0v = 1 + q
    Cc = -ci['C'] if MT2 else ci['C']
    En = mp.sqrt((1 + b)/(1 - b))
    args = (Q0v, mp.mpf(1), En, F0, F1, F2, Cc, ci['c123'])
    Hn = [[H_fns[i][j](*args) for j in range(5)] for i in range(5)]
    hv = [Hn[min(i, j)][max(i, j)] for i in range(5) for j in range(5)]
    Rk_kpc = ci['Rk']/kpc
    kmin = 2*mp.pi/Rk_kpc; kmax = 2*mp.pi/mp.mpf('1e-3')
    Nmax = mp.mpf(0); resmax = mp.mpf(0); kat = None
    for i in range(400):
        kk = kmin*(kmax/kmin)**(mp.mpf(i)/399)
        cf = [fn(kk, *hv) for fn in coef_fns]
        cf = [complex(0, 0) + x_ for x_ in cf]
        cf = [mp.mpc(x_) for x_ in cf]
        scale = max(abs(x_) for x_ in cf)
        cfn = [x_/scale for x_ in cf]
        rts = mp.polyroots(cfn, maxsteps=400, extraprec=200)
        for rt in rts:
            val = mp.polyval(cfn, rt)
            dv = mp.polyval([cfn[j]*(len(cfn) - 1 - j) for j in range(len(cfn) - 1)], rt)
            rel = abs(val)/(abs(dv)*abs(rt) + mp.mpf('1e-300')) if abs(rt) > 0 else abs(val)
            resmax = max(resmax, rel)
            Ng = mp.im(rt)*Rk_kpc/b
            if Ng > Nmax: Nmax = Ng; kat = kk
    kfr = Kfr_fn(*args); kdu = [fn(Q0v, mp.mpf(1)/En, mp.mpf(1), F0, F1, F2, Cc, ci['c123']) for fn in Kdu_fn]
    G0_fr = (kfr > 0) and (Cc/2 > 0)
    G0_du = (kdu[0] > 0) and (kdu[1] > 0)
    tad = tad_fn(*args)                         # /K, kpc^-2
    F_SI = abs(tad)/kpc**2/(4*mp.pi*G/c**2)     # Pa
    drag = F_SI/(ci['rho_law']*ci['a']*ci['Rk'])
    cs2 = q/(1 + q)
    return dict(v0_kms=float(v0/1000), x0=float(x0), mu_over_mulo=float(mp.sqrt(F0/kpc**2)/MU_LO[ci['foot']]),
                Q0m1=float(q), cs_kms=float(mp.sqrt(cs2)*c/1000), f1=float(F1), f2=float(F2),
                G0_frame_rest=bool(G0_fr), G0_dust_rest=bool(G0_du), G0=bool(G0_fr or G0_du),
                Kfr00=float(kfr), N=float(Nmax), k_at_N_per_kpc=(float(kat) if kat is not None else None),
                root_residual=float(resmax), drag_ratio=float(drag))

# ---------- KA3 / KA4 / KA5 ----------
KA3 = abs(2*A0['canonical']**2/(A0['canonical'] + 0)**2 - 2) < 1e-40
vks = {f: [r['v_k_kms'] for r in rows if r['footing'] == f] for f in A0}
KA4 = abs(min(vks['canonical']) - 163.1444889952455) < 1e-9 and 162.5 < min(vks['canonical']) < 164 and 578 < max(vks['canonical']) < 580 \
    and 170.5 < min(vks['alt']) < 172 and 605 < max(vks['alt']) < 607
p("KA3 C_law(a=0) = 2:", KA3, "; KA4 v_k ranges", [round(min(vks[f]), 1) for f in A0], [round(max(vks[f]), 1) for f in A0], KA4)
OUT['KA3'] = bool(KA3); OUT['KA4'] = bool(KA4)

# ---------- T1 ----------
T1 = {}
for f in A0:
    rK = MU_HI*Mpc/W1_GAL[f]['KiDS']; rS = MU_HI*Mpc/W1_GAL[f]['SPARC']
    T1[f] = dict(ratio_KiDS=float(rK), ratio_SPARC=float(rS), word='STANDING DUST FAILS W1' if min(rK, rS) > 1 else 'STANDING DUST MEETS W1')
    p("T1", f, "mu_hi / W1 galaxy line: KiDS %.3e, SPARC %.3e ->" % (rK, rS), T1[f]['word'])
OUT['T1'] = T1

# ---------- T2 ----------
OUT['T2'] = {}; OUT['T3'] = {}; OUT['band'] = {}; words = {}
for f in A0:
    cells = [cell_inputs(r) for r in rows if r['footing'] == f]
    xe = min(gam(ci['vk']/c) - 1 for ci in cells)
    keys = keyset(xe, MU_LO[f]**2, MU_HI**2)
    # KA5 SI hand check on the first cell
    ci = cells[0]
    xk = gam(ci['vk']/c) - 1
    p("KA5", f, ci['key'], "x_k = %.6e (v_k^2/2c^2 = %.6e); rho_law %.4e kg/m3, rho_d %.4e" % (xk, (ci['vk']/c)**2/2, ci['rho_law'], ci['rho_d']))
    res = {}
    for kname, fk in keys.items():
        rr = {}
        for ci in cells:
            ev = evaluate(ci, fk, ci['vk'])
            # E: f <= 2 mu_lo^2 for gamma >= gamma(v_k) (grid to 0.99 c)
            gk = gam(ci['vk']/c) - 1
            ok = all(fk(gk*mp.mpf(10)**(j/10.)) <= 2*MU_LO[f]**2*(1 + mp.mpf('1e-30')) for j in range(0, 80))
            ev['E'] = bool(ok); rr[ci['key']] = ev
        Ns = [v['N'] for v in rr.values()]
        passes = all(v['E'] and v['G0'] and v['N'] <= 1 for v in rr.values())
        res[kname] = dict(cells=rr, N_max=max(Ns), N_min=min(Ns), G0_all=all(v['G0'] for v in rr.values()),
                          G0_frame_rest_all=all(v['G0_frame_rest'] for v in rr.values()),
                          E_all=all(v['E'] for v in rr.values()), passes=bool(passes),
                          resid_max=max(v['root_residual'] for v in rr.values()),
                          drag_max=max(v['drag_ratio'] for v in rr.values()), drag_min=min(v['drag_ratio'] for v in rr.values()),
                          cs_kms=[min(v['cs_kms'] for v in rr.values()), max(v['cs_kms'] for v in rr.values())])
        p("T2 %s %-10s N %.3e..%.3e  G0 %s (frame-rest %s)  E %s  resid %.1e  drag %.2e..%.2e  c_s %.1f-%.1f km/s  -> %s" % (
            f, kname, res[kname]['N_min'], res[kname]['N_max'], res[kname]['G0_all'], res[kname]['G0_frame_rest_all'],
            res[kname]['E_all'], res[kname]['resid_max'], res[kname]['drag_min'], res[kname]['drag_max'],
            res[kname]['cs_kms'][0], res[kname]['cs_kms'][1], 'PASS' if passes else 'fail'))
        # band rows
        cb = [c_ for c_ in cells if c_['key'] == '%s|0.0|3|10.45' % f][0]
        OUT['band'].setdefault(f, {})[kname] = {str(vb): evaluate(cb, fk, mp.mpf(vb)*1000) for vb in (100, 300)}
    OUT['T2'][f] = res
    OUT['T3'][f] = dict(M1_range=[min(ci['M1'] for ci in cells), max(ci['M1'] for ci in cells)], line=LINE_AMT[f])
    p("T3", f, "cold part inside R_k at mu_lo (AEK1 Q4, conditional): %.4f-%.4f vs %.3f" % (
        OUT['T3'][f]['M1_range'][0], OUT['T3'][f]['M1_range'][1], LINE_AMT[f]))
    for kname in keys:
        b100 = OUT['band'][f][kname]['100']; b300 = OUT['band'][f][kname]['300']
        p("  band %s %-10s v0 100: N %.3e mu/mu_lo %.3e G0 %s | v0 300: N %.3e mu/mu_lo %.3e G0 %s" % (
            f, kname, b100['N'], b100['mu_over_mulo'], b100['G0'], b300['N'], b300['mu_over_mulo'], b300['G0']))
    anyp = [kn for kn in keys if res[kn]['passes']]
    resid_bad = any(res[kn]['resid_max'] > 1e-8 for kn in keys)
    ka_ok = OUT['KA3'] and OUT['KA4'] and json.load(open('slp1_derive.json'))['KA1'] and json.load(open('slp1_derive.json'))['KA2']
    if not ka_ok or resid_bad: w = 'NO VERDICT'
    elif T1[f]['word'] == 'STANDING DUST FAILS W1': w = 'CLOSED AT REST, TRANSIT WINDOW (CANDIDATE)' if anyp else 'SLIP KEY CLOSED'
    else: w = 'SLIP KEY OPEN (CANDIDATE)' if anyp else 'SLIP KEY CLOSED'
    words[f] = dict(word=w, keys_passing=anyp, resid_bad=resid_bad, ka_ok=bool(ka_ok))
    p("LANE", f, ":", w, "; keys passing T2:", anyp)
OUT['words'] = words
OUT['T4'] = json.load(open('slp1_derive.json'))['T4']['word']
OUT['runtime_s'] = time.time() - t0
json.dump(OUT, open('slp1_numbers%s.json' % tag, 'w'), indent=1, default=str)
open('slp1_numbers%s.out' % tag, 'w').write("\n".join(log) + "\n")
