#!/usr/bin/env python3
"""SHO6: numbers for every candidate, round by round, plus checks. Information only; adopts nothing.
kappa = 1/2 and 5.41 FITTED; footings never pooled.   python3 sho6.py [--mutate]
Constants typed here come from the record files named in RESULT.md section 7."""
import math, sys
MUT = '--mutate' in sys.argv
bad = 0
def chk(name, ok, msg=''):
    global bad
    bad += (not ok)
    print(f"  [{'PASS' if ok else 'FAIL'}] {name} {msg}")
G, c, hbar, Msun, kpc, yr = 6.6743e-11, 2.99792458e8, 1.054571817e-34, 1.98847e30, 3.0856775814913673e19, 3.15576e7
Mb = 10**10.75 * Msun
FT = {'canonical': dict(a0=9.3603e-11, C=8.9683, R3=86.53*kpc, sup=59.486124),
      'alt':       dict(a0=1.1312e-10, C=9.8998, R3=86.48*kpc, sup=59.502850)}
X = 5.41
AGE = 13.8e9*yr                       # upper bound on any system's age
# C_law/M_b at the record's R_3, z 0 (CSD1 S-seed), log M_b 8 .. 11.5
TREND = {'canonical': {8:28.4478, 9:19.4761, 10:13.1726, 10.7:9.9705, 11.5:7.2294},
         'alt':       {8:31.3252, 9:21.4591, 10:14.5253, 10.7:11.0045, 11.5:7.9881}}
nu = lambda y: math.sqrt(0.25 + 1/y) - 0.5     # phantom per baryon of g^2/(a0+g) = g_N at y = g_N/a0
print('== controls')
for f, d in FT.items():
    y = G*Mb/d['R3']**2/d['a0']
    d['y'] = y; d['req'] = d['C'] - X
    chk(f'law reproduces C_law(R_3)/M_b {f}', abs(nu(y)/d['C']-1) < 2e-3, f"{nu(y):.4f} vs {d['C']}")
    d['rhoDE'] = 4*d['a0']**2/(c*c*G)          # a0 = (1/2) c sqrt(G rho_DE)
    chk(f'Q_req {f}', abs(d['req'] - {'canonical':3.5583,'alt':4.4898}[f]) < 1e-9, f"{d['req']:.4f}")
def r1():
    print('== round 1')
    for f, d in FT.items():
        print(f' -- {f}: need Q/M_b = {d["C"]} (total) or {d["req"]:.4f} (beyond the share)')
        V = 4*math.pi/3*d['R3']**3
        q = d['rhoDE']*V/Mb
        print(f'  A1 whole vacuum energy inside R_3 = {q:.3e} M_b; needed/available = {d["req"]/q:.0f}')
        chk('A1 cannot reach Q_req even with 100% conversion', q < d['req'])
        rb = 0.02237*1.87834e-26
        lnV = math.log(V/(Mb/rb/1091**3))
        eps = math.log(d['C']/X)/lnV
        print(f'  A2 m ~ V^eps: ln(V_R3/V_rec) = {lnV:.2f}; eps for the ratio = {eps:.4f}; background drift of the cold density rec->0 = {1091**(3*eps):.2f}x')
        chk('A2 the needed eps changes the background cold density by > 50%', 1091**(3*eps) > 1.5)
        print('  A3 free edge: J^n = 0 (amplitude 0); fixed-J edge: amplitude = the datum put in')
        m = G*Mb*(1+d['C'])/c**2
        lp = math.sqrt(hbar*G/c**3)
        I = 2*m*m*(c*AGE)/(math.pi*d['R3']**3)
        q = I*math.sqrt(hbar*c/G)/Mb
        print(f'  A4 anomaly integral {I:.2e} per unit k, with the largest unit (Planck mass): Q = {q:.1e} M_b')
        chk('A4 short by more than 50 orders', q < 1e-50)
        print(f'  A5 locked: Q = {X} M_b, D_3 = {X/d["C"]:.6f}')
        chk('A5 misses', X/d['C'] < 1)
        k = round(d['C'])
        t = TREND[f]
        print(f'  A6 nearest integer k = {k} ({(k/d["C"]-1)*100:+.2f}%); over log M_b 8..11.5 the need runs {t[8]:.1f} -> {t[11.5]:.1f}')
        chk('A6/A8 no constant ratio fits the mass range within 10%', t[8]/t[11.5] > 1.21, f'ratio {t[8]/t[11.5]:.2f}')
        print('  A7 current is identically conserved: tau-equation unchanged, extra flux 0')
        print(f'  A8 cosmic neutrality sets |q_b/q_c| = {X}: same miss as A5, D_3 = {X/d["C"]:.6f}')

def r2():
    print('== round 2')
    HL = lambda d: math.sqrt(8*math.pi*G*d['rhoDE']/3)
    for f, d in FT.items():
        print(f' -- {f}')
        # B1: vacuum mass inside r_max is M/2 whatever M is
        for lab, M in (('brought by baryons only, M = M_b', 1.0), ('M = (1+5.41) M_b', 1+X), ('M = (1+C_law) M_b', 1+d['C'])):
            r = (3*M*Mb/(8*math.pi*d['rhoDE']))**(1/3)
            q = d['rhoDE']*4*math.pi/3*r**3/Mb
            print(f'  B1 {lab}: r_max = {r/kpc:.0f} kpc, vacuum mass = {q:.4f} M_b; over Q_req {q/d["req"]:.3f}')
        q = (1+X)/2
        chk('B1 near but outside 5% of Q_req', abs(q/d['req']-1) > 0.05, f'{q:.4f} vs {d["req"]:.4f}')
        print(f'  B1 needs 100% of the vacuum energy there turned to matter; the background w = -1 is lost')
        t = TREND[f]
        lo, hi = t[11.5]-X, t[8]-X
        chk('B1 constant 3.205 against a need that runs over mass', hi/lo > 1.5, f'{hi:.1f} -> {lo:.1f}')
        # B2: a0-sector energy scale a0^2/(8 pi G) x O(ln) inside R_3; dimensionless Gamma.t needed
        # energy inside R_3 from J: u - ln(1+u), u = g/a0; integrate the law field from 1 kpc
        n = 4000; E = 0.0; r0 = kpc
        for i in range(n):
            a = r0*(d['R3']/r0)**(i/n); b = r0*(d['R3']/r0)**((i+1)/n); r = math.sqrt(a*b)
            gN = G*Mb/r**2; g = gN*(1+nu(gN/d['a0'])); u = g/d['a0']
            E += d['a0']**2/(4*math.pi*G)*(u-math.log(1+u))*4*math.pi*r*r*(b-a)
        m = E/c**2/Mb
        print(f'  B2 field energy of the a0 sector inside R_3 = {m:.2e} M_b; Gamma t needed = {d["req"]/m:.2e}')
        chk('B2 needs the whole sector energy recycled > 1e5 times', d['req']/m > 1e5)
        # B3: static region: dN/dt = 3 H_L N
        gr = math.exp(3*HL(d)*AGE); need = d['C']/X
        print(f'  B3 growth of any static cold mass: exp(3 H_L t) = {gr:.2f}x over 13.8 Gyr; e-fold {1/(3*HL(d))/yr/1e9:.2f} Gyr; needed factor {need:.4f} at {math.log(need)/(3*HL(d))/yr/1e9:.2f} Gyr')
        chk('B3 creates mass locally at > 10% per Gyr', 3*HL(d)*1e9*yr > 0.10)
        # B4: Newtonian Bernoulli with p ~ N^2: -c_s^2/2 = c_inf^2 at a sonic point
        gam = 2.0
        chk('B4 no sonic point for gamma = 2', (5-3*gam) < 0, 'c_s^2 (5-3 gamma)/(2(gamma-1)) = c_inf^2/(gamma-1) has no root')
        V2 = math.sqrt(G*Mb*d['a0']); mu = 1e9/(1e3*kpc)
        rat = (mu*d['R3'])**2/2; mus = math.sqrt(2)/d['R3']*1e3*kpc
        print(f'  B4 under the law a sonic point can exist, but its density is mu_K^2 V^2/(8 pi G): {rat:.1e} x the law density at R_3 for mu_K = 1e9/Mpc; it needs mu_K = {mus:.1f}/Mpc')
        chk('B4 needed mu_K is below the record floor 198/Mpc', mus < 198)
        # B5
        mm = G*Mb*(1+d['C'])/c**2; l = c*c/d['a0']
        q = 64*math.pi*mm*mm*(c*AGE)*l/d['R3']**3*c*c/G/Mb
        print(f'  B5 per unit integer: {q:.2e} M_b; clock-Gauss-Bonnet coupling gives alpha_T of order l H/c = {l*HL(d)/c:.2f}')
        chk('B5 tensor speed off by more than 1e-15', l*HL(d)/c > 1e-15)
        # B6
        Fb = X/d['C']
        print(f'  B6 D_3 >= 1 needs F_b <= {Fb:.6f}; record supply {d["sup"]:.3f} M_b (F_b = {X/d["sup"]:.4f}) is {d["sup"]/d["C"]:.2f} x C_law, {d["sup"]/d["req"]:.2f} x Q_req')
        chk('B6 supply covers C_law(R_3)', d['sup'] > d['C'])
        # B7
        xta = 0.5*math.sqrt((2*d['sup']+1)**2-1)
        rM = math.sqrt(G*Mb/d['a0'])/kpc
        print(f'  B7 gives D_3 = 1 by construction; held out to where C_law = supply: {xta:.2f} r_M = {xta*rM:.0f} kpc')
def r3():
    print('== round 3')
    for f, d in FT.items():
        print(f' -- {f}')
        print(f'  C1 D_3 = min(C_law, Q_ta)/C_law = {min(d["C"], d["sup"])/d["C"]:.3f} with Q_ta = {d["sup"]:.2f} M_b; = {min(d["C"], X)/d["C"]:.4f} if only 5.41 M_b came in')
        # C1 flow: at fixed r in the deep law Q ~ r sqrt(a0 M_b/G); v = (dQ/dt)/(dQ/dr) = r Mbdot/(2 M_b)
        v = d['R3']/(2*AGE)/1e3
        print(f'  C1 inflow speed at R_3 while M_b doubles per age: ~ {v:.1f} km/s; free-fall speed there {math.sqrt(2)*(G*Mb*d["a0"])**0.25/1e3:.0f} km/s: the difference in kinetic energy needs an outlet')
        KE = d['C']*Mb*math.sqrt(G*Mb*d['a0'])       # order N V^2
        print(f'  C1 energy to remove ~ C_law M_b V^2 = {KE:.1e} J; the record outlet carries at most 2.7e-8 of what is needed')
        print('  C2 conserved: the free family of section "no selection" applies unchanged')
        D = d['R3']**2/AGE
        print(f'  C3 D needed ~ R_3^2/age = {D:.1e} m^2/s, a new constant')
        k = 0.1/(1e6*3.0857e16)  # 0.1 per Mpc
        damp = math.exp(-2*(k*10)**2*D*AGE)
        print(f'  C3 the same D damps 1/Mpc power by {damp:.4f}; not the reason it dies: D is free')
        print(f'  C4 residual memory of initial data exp(-Gamma t); to forget to 1% Gamma > {math.log(100)/(AGE/yr/1e9):.3f}/Gyr')
        G01 = math.log(100)/AGE
        chk('C4 with N_eq = law density (0 on the background) erases the cosmic cold charge', math.exp(-G01*AGE) < 0.02)
        for m in (8, 9, 10, 10.75, 11.5):
            M = 10**m*Msun
            r = math.sqrt(3*math.sqrt(G*M*d['a0'])/(8*math.pi*G*d['rhoDE']))
            q = d['rhoDE']*4*math.pi/3*r**3/M
            nd = {**TREND[f], 10.75: d['C']}[m]
            print(f'  C5 log M_b {m}: r = {r/kpc:.0f} kpc, made charge {q:.2f} M_b; need {nd:.2f}; ratio {q/nd:.2f}')
            if m == 10.75: q0 = q/nd
        chk('C5 misses by more than 25%', abs(q0-1) > 0.25, f'{q0:.3f}')

def r4():
    print('== round 4')
    for f, d in FT.items():
        print(f' -- {f}')
        tb = 10.3e9*yr
        for t in (0.25, 0.5, 1.0):
            M = (1+d['C'])*Mb
            e = 0.5*(math.pi*G*M/(t*tb))**(2/3)
            back = math.pi*G*M/(2*e)**1.5
            print(f'  D1 shell of mass (1+C_law) M_b turns round at {t:.2f} x 10.3 Gyr if its energy is -{e:.3e} J/kg')
            chk('D1 any turnaround time has its energy', abs(back/(t*tb)-1) < 1e-12)
        print('  D2 the end state is still the constraint value; gamma_d sets only how fast; gamma_d is a new constant')
        D = c**3/d['a0']; need = d['R3']**2/AGE
        print(f'  D3 D = c^3/a0 = {D:.2e} m^2/s, {D/need:.1e} x what R_3 needs; diffusion length over the age {math.sqrt(D*AGE)/kpc/1e6:.1f} Gpc: cold charge is uniform on every scale')
        chk('D3 overshoots by more than 1e6', D/need > 1e6)
        print(f'  D4 D_3 = {X/d["C"]:.6f}: A5 again')
def second():
    print('== second clause: which premise makes D_3 >= 1 unreachable')
    for f, d in FT.items():
        s = d['C']/X
        print(f'  {f}: C_law/share = {s:.6f}; reachable iff baryons brought >= {s:.4f} x baryons counted (F_b <= {1/s:.6f}); record patch has {d["sup"]/X:.3f} x')
        chk('closed patch (F_b = 1) cannot', X < d['C'])
        chk('record patch can (budget only)', d['sup'] >= d['C'])
        chk('patch left with non-negative charge after giving C_law', d['sup']-d['C'] > 0, f'{d["sup"]-d["C"]:.2f} M_b left')
def family():
    print('== no selection: exact self-gravitating inflows with any amplitude (Kepler form, units GM: SI)')
    d = FT['canonical']; R = d['R3']; k = 4.5*G
    for A in (0.1, 1.0, 8.9683, 50.0):              # M_b per age
        rate = A*Mb/AGE; M0 = 2*Mb
        expo = 2/3 if not MUT else 1/2
        r = lambda M, t: (k*M)**(1/3)*(math.sqrt(R**3/(k*M)) - (t-(M-M0)/rate))**expo * (1 if not MUT else R**0.25)
        M = M0+0.5*A*Mb; tc = (M-M0)/rate; h = 1e-3*math.sqrt(R**3/(k*M))
        acc = (r(M, tc+h)-2*r(M, tc)+r(M, tc-h))/h**2
        chk(f'A = {A} M_b/age: r = R at crossing and r\'\' = -G M/r^2', abs(r(M, tc)/R-1) < 1e-9 and abs(acc/(-G*M/R**2)-1) < 1e-4,
            f'ratio {acc/(-G*M/R**2):.6f}')
r1(); r2(); r3(); r4(); second(); family()
print(f'trials: 8 + 7 + 5 + 4 = {8+7+5+4}; no hit is claimed; addendum figure 1-(6/7)^24 = {1-(6/7)**24:.3f}')
print('RESULT', 'FAIL' if bad else 'PASS', f'({bad} failed)' + (' [MUTATE: wrong infall exponent]' if MUT else ''))
sys.exit(1 if bad else 0)
