"""ASC1 driver. Commands: known | points | discs | sat | sab | fine
Each writes its own output file in this folder (the sabotage writes asc1_sab.out, never another's)."""
import sys, os, json, math, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '..', '..'))
AMS2 = os.path.join(ROOT, 'codex_gravity', 'fable_jobs', 'AMS2_canonical')
sys.path.insert(0, HERE)
import asc1 as A

LAM, R0, U = 0.125, 8.122, 2*math.pi*A.G*1e6
NAMES = ['v(8.122)', 'v(20)', 'v(50)', 'K_z(1.1)', 'P400', 'cold density']
LINES = np.array([.005, .005, .005, .01, .01, .03])
OUT = []


def say(*a):
    line = ' '.join(str(x) for x in a)
    print(line, flush=True)
    OUT.append(line)


def save(name):
    open(os.path.join(HERE, name), 'w').write('\n'.join(OUT)+'\n')


def grid(fine=1., rout=3000.):
    return A.Solver(A.radial_faces(a=.03/fine, rout=rout), A.latitude_faces(a=.04/fine, hmax=.05/fine))


def six(S, s):
    P, C = S.reader(s['phib']+s['psi']), S.reader(s['cold'])
    v = [float(np.sqrt(r*P.grad(r, 0.)[0])) for r in (R0, 20., 50.)]
    return np.array(v+[float(P.grad(R0, 1.1)[1])/U, float(P(R0, .4)-P(R0, 0.)), float(C(R0, 0.))/1e9])


def six_ams(F, C):
    """The same six numbers read off AMS's force fields (total F, cold C) with this lane's arithmetic."""
    one = lambda f, R, z: [float(np.ravel(q)[0]) for q in f(np.array([R]), float(z))]
    v = [math.sqrt(-r*one(F, r, 0.)[0]) for r in (R0, 20., 50.)]
    z = np.linspace(0, .4, 161)
    kz = np.array([-one(F, R0, q)[1] for q in z])
    p400 = float(np.sum((kz[1:]+kz[:-1])*np.diff(z))/2)
    h = .02
    div = (((R0+h)*one(C, R0+h, 0.)[0]-(R0-h)*one(C, R0-h, 0.)[0])/(2*h*R0)
           + (one(C, R0, h)[1]-one(C, R0, -h)[1])/(2*h))
    return np.array(v+[-one(F, R0, 1.1)[1]/U, p400, -div/(4*math.pi*A.G)/1e9])


def ams():
    sys.path.insert(0, AMS2)
    import split, mass, predict
    return split, mass, predict


def point(which):
    """(density, footing, AMS2's total and cold force fields) at point a (canonical, split) or b (alt)."""
    split, mass, predict = ams()
    if which == 'a':
        x = np.array(json.loads((split.HERE/'split_inputs.json').read_text())['joint'])
        t = np.r_[x[:4], 0., 0., 0.]
        m = split.Split(2)
        m.length = x[4]
        F, _, s = m.solution(t, 'canonical')
        return split.split_rho(t, x[4]), 'canonical', F, mass.S.Field(m.m.g, s['psi'])
    t = predict.point('alt')
    m = mass.MW(2)
    F, _, s = m.solution(t, 'alt')
    return mass.rho_of(t), 'alt', F, mass.S.Field(m.m.g, s['psi'])


def compare(tag, mine, theirs):
    d = mine/theirs-1
    ok = np.abs(d) <= LINES
    for n, a, b, q, l, o in zip(NAMES, mine, theirs, d, LINES, ok):
        say("  %-13s second program %10.5g   AMS2 %10.5g   difference %+.3f %%   line %.1f %%   %s"
            % (n, a, b, 100*q, 100*l, 'holds' if o else 'FAILS'))
    say("  %s: %s" % (tag, 'every line holds' if ok.all() else 'a line fails'))
    return bool(ok.all())


def plummer(M, b, z0=0.):
    return lambda R, z: 3*M/(4*math.pi*b**3)*(1+(R*R+(z-z0)**2)/b**2)**-2.5


def disc(Ms, Rd, Mg):
    hs, hg, Rg = Rd/5, .15, 2*Rd
    return lambda R, z: (Ms/(4*math.pi*Rd**2*hs)*np.exp(-R/Rd-np.abs(z)/hs)
                         + Mg/(4*math.pi*Rg**2*hg)*np.exp(-R/Rg-np.abs(z)/hg))


DISCS = [('D1 gas-rich dwarf', 3e7, .8, 3e8), ('D2 dwarf', 3e8, 1.2, 6e8), ('D3 low surface brightness', 3e9, 5., 3e9),
         ('D4 spiral', 1e10, 2.5, 5e9), ('D5 bright spiral', 5e10, 3., 1e10), ('D6 massive spiral', 1.5e11, 4.5, 2e10)]


def known():
    from scipy.special import i0, i1, k0, k1
    S = grid()
    say("ASC1 known answers. Grid %d x %d cells, outer sphere %.0f kpc." % (S.nr, S.nt, S.rf[-1]))
    allok = True
    # K1
    r = np.array([1., 2, 5, 10, 20, 50])
    gb = A.G*1e10*r/(r*r+.09)**1.5
    m = S.cells(plummer(1e10, .3))
    for foot in ('canonical', 'alt'):
        for lam in (LAM, 0.):
            s = S.solve(m, A.A0[foot], lam)
            P = S.reader(s['phib']+s['psi'])
            q = np.r_[P.grad(r, 0*r)[0], P.grad(0*r+1e-9, r)[1]]/np.r_[A.law(gb, A.A0[foot]), A.law(gb, A.A0[foot])]-1
            ok = np.abs(q).max() < .005
            allok &= ok
            say("K1 round body, %s, lambda %.3f: pull over the law's, 1 to 50 kpc, plane and axis: largest difference %.3f %%; largest chi %.1e: %s"
                % (foot, lam, 100*np.abs(q).max(), np.abs(s['chi']).max(), ok))
    # K2
    M, Rd = 5e10, 3.
    s = S.ordinary(S.cells(lambda R, z: M/(4*math.pi*Rd**2*.03)*np.exp(-R/Rd-np.abs(z)/.03))).reshape(S.nr, S.nt)
    B = S.reader(s)
    R = Rd*np.arange(1., 5.01, .5)
    y = R/(2*Rd)
    vf = np.sqrt(2*A.G*M/Rd*y*y*(i0(y)*k0(y)-i1(y)*k1(y)))
    q = np.sqrt(R*B.grad(R, 0*R)[0])/vf-1
    ok = np.abs(q).max() < .01
    allok &= ok
    say("K2 cold field off, thin exponential disc (5e10 Msun, 3 kpc, height 0.03 kpc) against Freeman's formula, 1 to 5 lengths: "
        + ' '.join('%+.3f' % (100*v) for v in q) + " %%: %s" % ok)
    # K3
    b = .5
    m = S.cells(lambda R, z: 1e7*np.exp(-(R*R+z*z)/18.)*(R*R+z*z)/9.*(1.5*z*z/(R*R+z*z+1e-300)-.5))
    s = S.solve(m, A.A0['canonical'], LAM, const=b)
    want = b/(1-b+6*LAM*b)
    big = np.abs(s['phib']) > 1e-3*np.abs(s['phib']).max()
    q = (s['psi'][big]/s['phib'][big])/want-1
    ok = np.abs(q).max() < .01
    allok &= ok
    say("K3 constant susceptibility %.1f, pure quadrupole: cold potential over ordinary, wanted %.5f; largest difference over %d cells %.4f %%: %s"
        % (b, want, big.sum(), 100*np.abs(q).max(), ok))
    s0 = S.solve(m, A.A0['canonical'], 0., const=b)
    say("   (the same with lambda = 0: ratio %.5f, wanted %.5f)" % (np.median(s0['psi'][big]/s0['phib'][big]), b/(1-b)))
    say("K1 to K3: %s" % ('ALL HOLD' if allok else 'A KNOWN ANSWER FAILS'))
    save('asc1_known.out')


def points():
    say("ASC1 part 1 and part 2. Second program against AMS2 at its own points; lambda = %.3f." % LAM)
    S = grid()
    say("Grid %d x %d cells (AMS2: 1013 x 176), outer sphere %.0f kpc (AMS2: 4000)." % (S.nr, S.nt, S.rf[-1]))
    word = {}
    for w in ('a', 'b'):
        rho, foot, F, C = point(w)
        m = S.cells(rho)
        t0 = time.time()
        s = S.solve(m, A.A0[foot], LAM)
        say("\nPoint (%s), %s; ordinary mass inside the outer sphere %.4e Msun; %d Newton steps, residual %.1e, %.0f s"
            % (w, foot, S.mass_inside(m)[-1], s['iterations'], s['residual'], time.time()-t0))
        word[foot] = compare('point (%s), %s' % (w, foot), six(S, s), six_ams(F, C))
        P, B = S.reader(s['phib']+s['psi']), S.reader(s['phib'])
        one = lambda f, R, z: [float(np.ravel(q)[0]) for q in f(np.array([R]), float(z))]
        say("  ordinary matter alone (the sums of the two programs): v_b(8.122) %.3f against %.3f; K_z,b(1.1) %.3f against %.3f; inner curve v(5.27) %.2f against %.2f"
            % (math.sqrt(R0*B.grad(R0, 0.)[0]), math.sqrt(-R0*(one(F, R0, 0.)[0]-one(C, R0, 0.)[0])),
               B.grad(R0, 1.1)[1]/U, -(one(F, R0, 1.1)[1]-one(C, R0, 1.1)[1])/U,
               math.sqrt(5.27*P.grad(5.27, 0.)[0]), math.sqrt(-5.27*one(F, 5.27, 0.)[0])))
        if w == 'a':
            say("\nPart 2, point (a): numbers the fit did not use (second program; information, no word)")
            tg = [('K_z(0.35)  Bienayme 2014', P.grad(R0, .35)[1]/U, 44.2, None),
                  ('K_z(0.5)   Li & Widrow 2022', P.grad(R0, .5)[1]/U, 48.8, .4),
                  ('K_z(0.5)   Bienayme 2024 (5 %)', P.grad(R0, .5)[1]/U, 45.4, 2.27),
                  ('Phi(0.5)   Li & Widrow 2021', float(P(R0, .5)-P(R0, 0.)), 376.1, 4.6),
                  ('K_z(1.0)   Bienayme 2014', P.grad(R0, 1.)[1]/U, 68.5, 1.0),
                  ('K_z(1.0)   Guo 2020', P.grad(R0, 1.)[1]/U, 74.7, 1.4),
                  ('K_z(1.0)   Xia 2016', P.grad(R0, 1.)[1]/U, 78.7, 4.7),
                  ('K_z(1.0)   Zhang 2013', P.grad(R0, 1.)[1]/U, 67., 6.),
                  ('K_z(1.1)   Kuijken & Gilmore 1991', P.grad(R0, 1.1)[1]/U, 71., 6.)]
            for n, v, c, e in tg:
                say("  %-34s measured %6.1f%s   model %6.2f   %s" % (n, c, (' +- %.1f' % e) if e else '        ', v,
                                                                   ('%+.1f sigma' % ((v-c)/e)) if e else ''))
            for h in (.35, .5, 1., 1.1):
                say("  z %.2f kpc: K_z/(2 pi G) total %.2f = cold %.2f + ordinary %.2f Msun/pc^2"
                    % (h, P.grad(R0, h)[1]/U, (P.grad(R0, h)[1]-B.grad(R0, h)[1])/U, B.grad(R0, h)[1]/U))
    say("")
    for foot in ('canonical', 'alt'):
        say("WORD part 1, %s: %s" % (foot, 'CONFIRMED' if word[foot] else 'NOT CONFIRMED'))
    save('asc1_points.out')


def fine():
    say("ASC1 known answer K4: point (a) on a grid of half the spacing, and with the outer sphere twice as far.")
    rho, foot, F, C = point('a')
    base = None
    ok = True
    for tag, S in (('base', grid()), ('outer sphere 6000 kpc', grid(rout=6000.)), ('half the spacing', grid(fine=2.))):
        t0 = time.time()
        s = S.solve(S.cells(rho), A.A0[foot], LAM)
        v = six(S, s)
        say("%-22s %d x %d cells, %d steps, %.0f s: " % (tag, S.nr, S.nt, s['iterations'], time.time()-t0) + ' '.join('%.6g' % q for q in v))
        if base is None:
            base = v
        else:
            d = np.abs(v/base-1)
            o = bool((d <= LINES/2).all())
            ok &= o
            say("   moved by " + ' '.join('%.3f' % (100*q) for q in d) + " %%; half lines " + ' '.join('%.2f' % (50*q) for q in LINES) + ": %s" % o)
    say("K4: %s" % ('HOLDS' if ok else 'FAILS'))
    save('asc1_fine.out')


def sab():
    say("ASC1 sabotage at point (a): the sign of lambda turned, and lambda = 0. At least one number must leave its line.")
    rho, foot, F, C = point('a')
    S = grid()
    m = S.cells(rho)
    theirs = six_ams(F, C)
    for lam in (-LAM, 0.):
        try:
            s = S.solve(m, A.A0[foot], lam, itmax=25)
            v = six(S, s)
            d = v/theirs-1
            out = np.abs(d) > LINES
            say("lambda %+.3f: %d steps, residual %.1e: " % (lam, s['iterations'], s['residual']) + ' '.join('%.6g' % q for q in v))
            say("   differences " + ' '.join('%+.2f' % (100*q) for q in d) + " %%; numbers outside their lines: %d of 6: %s"
                % (out.sum(), 'BITES' if out.any() and s['residual'] < 1e-5 else ('no solution (residual %.1e): BITES' % s['residual'] if s['residual'] >= 1e-5 else 'DOES NOT BITE')))
        except Exception as e:
            say("lambda %+.3f: the solve stops (%s): no field exists to read: BITES" % (lam, type(e).__name__))
    save('asc1_sab.out')


def discs():
    split, mass, predict = ams()
    Sg, Modes = mass.S, mass.Modes
    g = Sg.SphGrid(2)
    modes = Modes(g)
    S = grid()
    say("ASC1 part 3: six discs. Pull in the plane at 1 to 5 star lengths; lambda = %.3f; second program %d x %d cells." % (LAM, S.nr, S.nt))
    for foot in ('canonical', 'alt'):
        a0 = A.A0[foot]
        worst_ag, dex, dex0, bad = 0., [], [], []
        say("\n%s" % foot)
        say("disc                        radii kpc: second program km/s | AMS1 km/s | difference %% | log10(pull / law's pull): lambda 1/8 | lambda 0")
        for name, Ms, Rd, Mg in DISCS:
            rho = disc(Ms, Rd, Mg)
            m = S.cells(rho)
            R = Rd*np.arange(1., 5.01)
            s = S.solve(m, a0, LAM)
            s0 = S.solve(m, a0, 0.)
            gm = S.reader(s['phib']+s['psi']).grad(R, 0*R)[0]
            g0 = S.reader(s0['phib']+s0['psi']).grad(R, 0*R)[0]
            gb = S.reader(s['phib']).grad(R, 0*R)[0]
            sol = modes.solve(g.cell_mass(rho), Sg.A0[foot], lam=LAM)
            F = Sg.Field(g, sol['P'])
            ga = np.array([-float(np.ravel(F(np.array([q]), 0.)[0])[0]) for q in R])
            d = gm/ga-1
            lg, lg0 = np.log10(gm/A.law(gb, a0)), np.log10(g0/A.law(gb, a0))
            worst_ag = max(worst_ag, np.abs(d).max())
            dex += list(lg)
            dex0 += list(lg0)
            if np.abs(lg).max() > .10:
                bad.append(name.split()[0])
            say("%-27s %s: %s | %s | %s | %s | %s" % (name, ' '.join('%.1f' % q for q in R), ' '.join('%.2f' % math.sqrt(a*b) for a, b in zip(gm, R)),
                                                  ' '.join('%.2f' % math.sqrt(a*b) for a, b in zip(ga, R)), ' '.join('%+.2f' % (100*q) for q in d),
                                                  ' '.join('%+.3f' % q for q in lg), ' '.join('%+.3f' % q for q in lg0)))
        dex, dex0 = np.array(dex), np.array(dex0)
        say("(i) the two programs, 30 radii: largest difference in the pull %.2f %% (line 1 %%): %s" % (100*worst_ag, 'AGREE' if worst_ag <= .01 else 'DO NOT AGREE'))
        kept = np.abs(dex).max() <= .10 and np.abs(dex).mean() < .05
        say("(ii) against the law: lambda 1/8: largest %.3f dex, mean of absolute %.3f dex, mean %+.3f; lambda 0: largest %.3f, mean of absolute %.3f, mean %+.3f"
            % (np.abs(dex).max(), np.abs(dex).mean(), dex.mean(), np.abs(dex0).max(), np.abs(dex0).mean(), dex0.mean()))
        say("WORD part 3, %s: %s; %s" % (foot, 'AGREE' if worst_ag <= .01 else 'DO NOT AGREE', 'KEPT' if kept else 'NOT KEPT (%s)' % ', '.join(bad or ['by the mean'])))
    save('asc1_discs.out')


def sat():
    rho, foot, F, C = point('a')
    body = plummer(1e8, 2., 40.)
    S = A.Solver(A.radial_faces(fine=lambda r: .12+.08*abs(r-40.)), A.latitude_faces(pole=(.06, .04)), half=False)
    say("ASC1 part 4: a round body (Plummer, 1e8 Msun, 2 kpc) at 40 kpc on the axis of point (a)'s Milky Way; the host's centre is the centre of the term.")
    say("Whole sphere, %d x %d cells; near the body the cells are %.2f kpc by %.2f kpc." % (S.nr, S.nt, np.diff(S.rf)[np.searchsorted(S.rf, 40.)], 40*np.diff(S.lat)[-1]))
    m0 = S.cells(rho)
    m1 = m0+S.cells(body)
    say("the body's mass on the grid: %.4e Msun" % (S.mass_inside(m1)[-1]-S.mass_inside(m0)[-1]))
    z = np.array([38., 42., 36., 44.])
    gN = A.G*1e8*np.abs(z-40)/((z-40)**2+4.)**1.5
    res = {}
    for lam in (LAM, 0.):
        P = []
        for m in (m0, m1):
            t0 = time.time()
            s = S.solve(m, A.A0[foot], lam)
            P.append((S.reader(s['phib']+s['psi']), S.reader(s['phib'])))
            say("  lambda %.3f, %s the body: %d steps, residual %.1e, %.0f s" % (lam, 'with' if m is m1 else 'without', s['iterations'], s['residual'], time.time()-t0))
        d = np.array([P[1][0].grad(1e-9, q)[1]-P[0][0].grad(1e-9, q)[1] for q in z])*np.sign(z-40)
        dN = np.array([P[1][1].grad(1e-9, q)[1]-P[0][1].grad(1e-9, q)[1] for q in z])*np.sign(z-40)
        res[lam] = d
        say("  lambda %.3f: the body's own pull toward it at 38, 42, 36, 44 kpc on the axis: %s (km/s)^2/kpc; its ordinary pull on the grid %s, exact %s"
            % (lam, ' '.join('%.4f' % q for q in d), ' '.join('%.4f' % q for q in dN), ' '.join('%.4f' % q for q in gN)))
        say("     the body's pull over its ordinary pull: %s" % ' '.join('%.3f' % q for q in d/gN))
        if lam == LAM:
            v = [math.sqrt(r*P[0][0].grad(r, 0.)[0]) for r in (R0, 20., 50.)]
            say("     (check of the whole-sphere grid, without the body: v at 8.122, 20, 50 kpc %.2f %.2f %.2f)" % tuple(v))
    ratio = res[LAM][:2].mean()/res[0.][:2].mean()
    say("ratio of the body's pull at its scale radius, lambda 1/8 over lambda 0: %.3f (line 0.75)" % ratio)
    say("WORD part 4 (%s): %s" % (foot, "THE HOST'S CENTRE BREAKS THEM" if ratio < .75 else "THE HOST'S CENTRE KEEPS THEM"))
    # the estimate for the listed satellites: K3's transfer at l = pi D / r_half, against lambda = 0
    say("\nEstimate (information): the cold response of a body of size r_half at distance D is cut to (1 - b)/(1 - b + lambda b l(l+1)), l = pi D / r_half, of its value without the term")
    for D, rh in ((23., .04), (40., .3), (76., .25), (86., .3), (105., .7), (147., .9), (254., .3)):
        l = math.pi*D/rh
        for b in (.5, .9):
            pass
        say("  D %5.0f kpc, r_half %.2f kpc: l = %6.0f; cut to %.1e (b = 0.5), %.1e (b = 0.9)"
            % (D, rh, l, .5/(.5+LAM*.5*l*(l+1)), .1/(.1+LAM*.9*l*(l+1))))
    save('asc1_sat.out')


def profile():
    """For the lanes that measure near the Sun: the potential and the vertical pull by height at both points,
    and the length over which the term smooths the cold field at each radius, l = r sqrt(lambda (1 - mu))."""
    say("ASC1, for other lanes: the angular stiffness near the Sun by height (second program), lambda = %.3f." % LAM)
    S = grid()
    for w in ('a', 'b'):
        rho, foot, F, C = point(w)
        s = S.solve(S.cells(rho), A.A0[foot], LAM)
        P, B = S.reader(s['phib']+s['psi']), S.reader(s['phib'])
        say("\nPoint (%s), %s" % (w, foot))
        say("  height kpc                 " + ' '.join('%7.2f' % h for h in (.2, .3, .4, .5, .6, .8, 1., 1.1)))
        say("  Phi(z) - Phi(0), (km/s)^2  " + ' '.join('%7.1f' % float(P(R0, h)-P(R0, 0.)) for h in (.2, .3, .4, .5, .6, .8, 1., 1.1)))
        say("  K_z/(2 pi G), Msun/pc^2    " + ' '.join('%7.2f' % (P.grad(R0, h)[1]/U) for h in (.2, .3, .4, .5, .6, .8, 1., 1.1)))
        say("  of which cold              " + ' '.join('%7.2f' % ((P.grad(R0, h)[1]-B.grad(R0, h)[1])/U) for h in (.2, .3, .4, .5, .6, .8, 1., 1.1)))
        r = np.array([2., 4., 6., R0, 12., 16., 20., 30., 50.])
        x = P.grad(r, 0*r)[0]/A.A0[foot]
        say("  radius kpc                 " + ' '.join('%7.2f' % q for q in r))
        say("  pull over a0               " + ' '.join('%7.2f' % q for q in x))
        say("  l = r sqrt(lambda (1-mu))  " + ' '.join('%7.2f' % q for q in r*np.sqrt(LAM*(1-A.mu(x)))))
    save('asc1_profile.out')


def stretch():
    """Addendum 1: a satellite stretched along the axis, about its own centre, with and without the term."""
    S = A.Solver(A.radial_faces(r1=.005, rout=300.), A.latitude_faces(a=.04, e=.3, hmax=.03))
    a0, a, M = A.A0['canonical'], .3, 1e6
    b = float(1-A.mu(.31))
    say("ASC1 addendum 1: a stretched Plummer body of 1e6 Msun, a = 0.3 kpc, about its own centre; canonical; %d x %d cells." % (S.nr, S.nt))
    R = S.rc[:, None]*np.sqrt(1-S.xc**2)[None]
    Z = S.rc[:, None]*S.xc[None]
    for q in (1.5, 3.):
        c = q*a
        m = S.cells(lambda R, z: 3*M/(4*math.pi*a*a*c)*(1+R*R/a**2+z*z/c**2)**-2.5)
        say("\naxis ratio %.1f; mass on the grid %.4e" % (q, S.mass_inside(m)[-1]))
        for tag, const in (("(i) alone, the full law", None), ("(ii) inside a host's pull of 0.31 a0, uniform b = %.3f" % b, b)):
            W, g = {}, {}
            for lam in (LAM, 0.):
                s = S.solve(m, a0, lam, const=const)
                P = S.reader(s['phib']+s['psi'])
                gR, gz = P.grad(R, Z)
                W[lam] = float((m*(R*gR+Z*gz)).sum()/m.sum())
                g[lam] = np.array([P.grad(1e-9, c)[1], P.grad(1e-9, 2*c)[1], P.grad(a, 0.)[0], P.grad(2*a, 0.)[0]])
            d = math.log10(W[LAM]/W[0.])
            say("  %s: W %.4f with the term, %.4f without: %+.4f dex (%+.2f per cent in speed); pull with over without at c and 2c on the axis, a and 2a in the plane: %s: %s"
                % (tag, W[LAM], W[0.], d, 100*(10**(d/2)-1), ' '.join('%.3f' % v for v in g[LAM]/g[0.]), 'IT KEEPS ITS PULL' if abs(d) < .04 else 'IT LOSES PULL'))
    save('asc1_stretch.out')


if __name__ == '__main__':
    dict(known=known, points=points, discs=discs, sat=sat, sab=sab, fine=fine, profile=profile, stretch=stretch)[sys.argv[1]]()
