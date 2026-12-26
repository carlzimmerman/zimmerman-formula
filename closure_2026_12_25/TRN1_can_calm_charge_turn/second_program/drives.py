"""TRN1B drives.py: what could turn the calm charge near the last ring in 10 billion years, sized on 25 model discs a footing. See RULES_B.md, Q4.
Everything is momentum round the axis given per area of the ring zone (0.7 to 1.3 of the last ring), over what the calm charge there would need. Units kpc, km/s, Msun, Gyr (1 km/s = 1.0227 kpc/Gyr)."""
import json, os, sys
import numpy as np
from multiprocessing import Pool
from flat import Disc, solve, zone, round_g, lawg, A, G, EPS
H = os.path.dirname(os.path.abspath(__file__)); GYR = 1.022712; C = 299792.458; CM2G = 4.7864e9    # 1 kpc^2/Msun in cm^2/g
MS = (1e9, 3e9, 1e10, 3e10, 1e11); QS = (.1, .3, 1., 3., 10.)
def contact(v):
    """largest sigma/m allowed at speed v, cm^2/g, and its power (1311.2937 table I, CMB + forest, heavy cold part, 95 per cent)"""
    c = {0: 3.3e-3, -1: 1.4e-6, -2: 6.2e-10, -4: 1.7e-17, 2: 9.5e3}; x = {n: s*(v/C)**n for n, s in c.items()}; n = max(x, key=x.get); return x[n], n
def lnlam(V, w, a):
    u = (np.arange(20000)+.5)/20000; u, j = u**3, 3*u**2; return float((np.exp(-(w*a/(u*V))**2)/u*j).mean())
def resonant(S1, k, w, rho, h):
    """turning given per area and time by a flat pattern (surface density S1, wave number k, shaking rate w) to charge whose ripples can answer: the band 4 pi G rho h < w^2 < 4 pi G rho (2h+h^2). rho is taken where the answer is largest, at most rho. Returns energy per area and time"""
    best = 0
    for r in rho*np.geomspace(.02, 1, 60):
        W = 4*np.pi*G*r; m = 1/(1+w*w/W); c2 = (1/(1+h)-m)/(1/(1+h)-1/(1+h)**2)          # share of k along the push that rings at w
        if not .02 < c2 < 1: continue
        kz = k*np.sqrt(1/c2-1); d = 1e-4*k; f = lambda q: W*(1/((k*k/(k*k+q*q))/(1+h)**2+(q*q/(k*k+q*q))/(1+h))-1); sl = abs(f(kz+d)-f(max(kz-d, 0)))/(d+min(kz, d))
        best = max(best, r*2/(2*np.pi)*np.pi/2*w*16*np.pi**2*G*G*S1*S1/(k*k+kz*kz)/max(sl, 1e-9))
    return best
def one(j):
    foot, M, q, o = j; a0 = A[foot]; d = Disc(M, q, RLx=o.get('rl', 1.)); f = solve(d, foot); L = d.RL; V = f['V_L']; Om = V/L; g = V*V/L; T = 10*GYR; x = g/a0
    Rz = np.linspace(.7*L, 1.3*L, 400); area = np.pi*L*L*(1.69-.49); Mg = np.trapz(2*np.pi*Rz*d.sg(Rz), Rz); Mc = zone(f, L, L); Mq = zone(f, L, L/4); M1 = zone(f, L, 1.); Sg = Mg/area; rho = M1/area/2; need = Mc if not o.get('part') else Mq
    wlo = np.sqrt(4*np.pi*G*rho*x); whi = np.sqrt(4*np.pi*G*rho*(2*x+x*x)); r = {}; per = lambda s: s*area/need/V        # s: momentum per area gained -> share of the circle's speed
    mcl = 5e6*o.get('clump', 1); a = .2; ln = lnlam(V, wlo, a); fr = lambda m, S: 4*np.pi*G*G*m*S*rho*ln/V**2*T        # friction: momentum per area
    r['clumps'] = per(fr(mcl, Sg)); r['bubbles and blow-outs'] = per(fr(1e7, .1*Sg)); r['falling gas'] = per(fr(1e7, 4*Sg)*(L/V)/T)
    k = 2*np.pi/(L/2); S1 = .5*Sg; w = 2*Om; amp = 2*np.pi*G*S1*w/abs(w*w-.5*(wlo**2+whi**2)); inband = wlo < w < whi; npass = 2*Om/(2*np.pi)*T
    if o.get('slow'): w = (2-np.sqrt(2))*Om; E = resonant(S1, k, w, rho, x); r['arms'] = per(E*2/w/L*T)
    else: r['arms'] = per(2*rho*(1/(2*k))*.5*amp**2/V*npass)                       # all motion an arm makes is lost once for each arm that passes
    E = resonant(.2*Sg, 1/L, Om, rho, x); r['lopsided gas'] = per(E/Om/L*T*.1)
    s, n = contact(V); r['contact'] = per(s/CM2G*V*V*rho*Sg*T); r['dragging of frames'] = 4*G*M/(C*C*L); r['uneven warmth'] = (V/C)**2*Om*T; r['bar, inner arms'] = 0.
    gas = sum(r.values()); keep = 1. if o.get('all') else .5; loads = o.get('loads', 1); brake = keep*Mg*loads/need; bg = min(gas, brake); one_ = {k_: min(v, brake) for k_, v in r.items()}
    rM = np.sqrt(G*M/a0); t = INH[foot]; bi = 0. if o.get('noinh') else float(np.interp(L/rM, t[0], t[1]))*o.get('spin', 1)
    if o.get('step'): fg = q/(1+q); bi *= (fg/.5)**.4
    gN = g-a0*(x/(1+x)+EPS*x)                                                      # the pull the round law gives the same speed for
    def lost(b):
        if b <= 0: return 0.
        if o.get('field'):
            b_ = b*V; p = solve(d, foot, vrot=lambda R: b_*np.minimum(R/L, 1)); return float(np.log10(p['V_L']/V))*(b/(b_/p['V_L']))**2
        return .5*np.log10(round_g(gN, b, a0)/lawg(gN, a0))
    out = dict(foot=foot, M=M, q=q, RL=L, V=V, x=x, Mg=Mg, Mc=Mc, Mq=Mq, rho=rho, ln=ln, wlo=wlo/Om, whi=whi/Om, inband=bool(inband), brake=brake, b=one_, raw=r, inh=bi, gas=bg, sig=s, pw=n)
    out['D'] = {**{k_: lost(v) for k_, v in one_.items() if v > 1e-4 and not o.get('field')}, 'gas drives together': lost(bg), 'inherited alone': lost(bi), 'all together': lost(bg+bi), 'brake filled': lost(brake)}; return out
def slope(rows, key):
    y = np.array([r['D'].get(key, 0.) for r in rows]); lm = np.log10([r['M'] for r in rows])-10; X = np.c_[np.ones(len(rows)), np.log10([r['q'] for r in rows]), lm, lm**2]; return float(np.linalg.lstsq(X, y, rcond=None)[0][1])
word = lambda s: 'ENOUGH' if s <= -.030 else 'A PART' if s <= -.011 else 'TOO WEAK'
INH = json.load(open(H+'/inherited.json')) if os.path.exists(H+'/inherited.json') else {f: [[0, 1], [0, 0]] for f in A}
ROWS = [('as in the rules', {}), ('clumps ten times heavier', dict(clump=10)), ('gas replaced four times', dict(loads=5)), ('gas gives all its turning', dict(all=1)), ('twice the usual spin', dict(spin=2)), ('only charge within RL/4 of the plane', dict(part=1)), ('slow arms, ripples answer', dict(slow=1)), ('last ring at 1.3 gas sizes', dict(rl=1.3)), ('flat field for the speed lost', dict(field=1)), ('no inherited part', dict(noinh=1)), ("inherited in step with the disc's spin", dict(step=1))]
MORE = [('clumps x10, gas replaced', dict(clump=10, loads=5)), ('those two, gas gives all', dict(clump=10, loads=5, all=1)), ('those three, only RL/4', dict(clump=10, loads=5, all=1, part=1)), ('clumps x10, gas replaced, only RL/4', dict(clump=10, loads=5, part=1)), ('in step and flat field', dict(step=1, field=1)), ('in step, twice the spin', dict(step=1, spin=2)), ('clumps x10, gas replaced, flat field', dict(clump=10, loads=5, field=1)), ('in step, twice the spin, flat field', dict(step=1, spin=2, field=1))]
if __name__ == '__main__':
    print('known answers: contact and friction by hand for V 100, gas 2 and charge 10 Msun/pc^2 in 2 kpc:'); s, n = contact(100.); print('  sigma/m at 100 km/s %.2e cm^2/g (power %d); 4 pi G^2 m lnLam/V^4 of a 5e6 clump with lnLam 5 is %.2e cm^2/g' % (s, n, 4*np.pi*G*G*5e6*5/1e8*CM2G))
    F = list(A)
    with Pool(2) as P:
        res = {}
        for name, o in ROWS+MORE: res[name] = P.map(one, [(f, M, q, o) for f in F for M in MS for q in QS], 2)
    for f in F:
        R = [r for r in res['as in the rules'] if r['foot'] == f]; print('\n==== %s ====' % f); print('   M    gas/st  RL   V    pull/a0 charge   gas in ring zone  brake b  ripples lo-hi/Om  inherited b | b of clumps, arms, contact, lopsided, falling, bubbles')
        for r in R: print('%.0e %5.1f %5.1f %5.0f %6.3f  %.2e %.2e  %.4f  %.2f-%.2f  %.4f | %.4f %.4f %.5f %.4f %.4f %.4f%s' % (r['M'], r['q'], r['RL'], r['V'], r['x'], r['Mc'], r['Mg'], r['brake'], r['wlo'], r['whi'], r['inh'], *[r['raw'][k] for k in ('clumps', 'arms', 'contact', 'lopsided gas', 'falling gas', 'bubbles and blow-outs')], ' ARMS IN BAND' if r['inband'] else ''))
        poor = lambda k, b='b': np.mean([r[b][k] for r in R if r['q'] < .2]); rich = lambda k, b='b': np.mean([r[b][k] for r in R if r['q'] > 9])
        print('drive: b before the brake, gas-poor (0.1) and gas-rich (10), mean of five masses; after the brake; slope of speed on log gas/stars')
        for k in R[0]['raw']: print('  %-24s %.5f %.5f   %.5f %.5f   %+.5f' % (k, poor(k, 'raw'), rich(k, 'raw'), poor(k), rich(k), slope(R, k)))
        for k, z in (('gas drives together', 'gas'), ('inherited alone', 'inh'), ('brake filled', 'brake')): print('  %-24s %.5f %.5f   slope %+.5f' % (k, np.mean([r[z] for r in R if r['q'] < .2]), np.mean([r[z] for r in R if r['q'] > 9]), slope(R, k)))
        s = slope(R, 'all together'); print('  ALL TOGETHER slope %+.5f: %s' % (s, word(s)))
        print('rows (gas alone, inherited alone, all together)')
        for name, o in ROWS+MORE:
            Q = [r for r in res[name] if r['foot'] == f]; s2 = slope(Q, 'all together'); print('  %s%-42s %+.5f %+.5f %+.5f  %s%s' % ('' if (name, o) in ROWS else '(info) ', name, slope(Q, 'gas drives together'), slope(Q, 'inherited alone'), s2, word(s2), '' if word(s2) == word(s) else '   <- another word'))
    json.dump(res, open(H+'/drives.json', 'w'))
