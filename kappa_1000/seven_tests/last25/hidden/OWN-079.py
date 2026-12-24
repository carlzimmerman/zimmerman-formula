# OWN-079: thin hollow shell of calm charge at rest. Units G = c = a0 = 1. D = push flux at the shell, R = radius.
from math import log, sqrt, pi
def w(D): return -log(1-D) - D
def E(D): return D/(1-D)
print("A. Push as in electrostatics (field energy density W>0). Balance of the shell as a whole, straight from the")
print("   two junction conditions; residue > 0 means it flies apart. Largest and smallest residue/D^3 on a grid:")
lo, hi, n, err = 1e9, -1e9, 0, 0
for L in (0, .01, .1, 1, 3, 10, 30, 100):
    for i in range(1, 60):
        for j in range(1, 60):
            D = i/60.; R = j/60.*2
            if L*R*R/3 >= .999: continue
            b = sqrt(1-L*R*R/3); a = b-D*R
            if a <= 0.001: continue
            m2 = R*(b*b-a*a)                       # 2 m just outside, from the first junction condition
            fo = m2/R**2 - 2*w(D)*R - 2*L*R/3; fi = -2*L*R/3
            res = -(fo/(2*a) - fi/(2*b) - D)       # second junction condition (no tension in the shell)
            formula = R/a*(w(D)-D*D/2+L*D*R/(3*b))
            err = max(err, abs(res-formula)/(1+abs(res))); n += 1
            lo = min(lo, res/D**3); hi = max(hi, res/D**3)
print("   %d cases, smallest %.4f, largest %.1f, formula against direct: %.1e" % (n, lo, hi, err))

print("B. Letter of the action (y couples through the clock). Whole-shell balance: (1+y)^2 = 2 w/D^2")
def rhs(r, s, K, L):
    m, lnN, y = s
    f = 1-2*m/r-L*r*r/3
    N = 2.718281828459045**lnN; D = K/(N*r*r)
    return (r*r*(w(D)-D*E(D)), (m-r**3*w(D)-L*r**3/3)/(r*r*f), -E(D)/sqrt(f)), D, f
def outer(D, R, L=0., h0=2e-3, rmax=3e4, top=.995):
    b = sqrt(1-L*R*R/3)
    A = w(D)*R*R; B = L*R*R/(3*b)                  # q^2/2 = R^2 w + L R^2 q/(3 b)
    q = B+sqrt(B*B+2*A); a = b-q
    if a <= 0: return None
    ys = q/(D*R)-1; s = [R*(b*b-a*a)/2, 0., ys]; r = R; K = D*R*R; Dl = D; f = a*a; Dtop = D
    while r < rmax:
        h = h0*r
        if L > 0:                                      # small steps where the flux climbs to its ceiling
            try: g = abs(rhs(r, s, K, L)[0][1])
            except (ValueError, ZeroDivisionError): return ys, s, r, Dl, f, 'stop'
            h = min(h, .1*max(1-Dl, 1e-3)/(g+1e-9))
        try:
            k1, d, f = rhs(r, s, K, L)
            k2, _, _ = rhs(r+h/2, [x+h/2*k for x, k in zip(s, k1)], K, L)
            k3, _, _ = rhs(r+h/2, [x+h/2*k for x, k in zip(s, k2)], K, L)
            k4, d, f = rhs(r+h, [x+h*k for x, k in zip(s, k3)], K, L)
        except (ValueError, ZeroDivisionError, OverflowError):
            return ys, s, r, Dl, f, "stop"
        s = [x+h/6*(p+2*q1+2*u+v) for x, p, q1, u, v in zip(s, k1, k2, k3, k4)]; r += h; Dl = d
        if d > top: return ys, s, r, d, f, "ceiling"
        if f < 1e-9: return ys, s, r, d, f, "horizon"
    return ys, s, r, Dl, f, "far"
def Rstar(D, h0):
    a, b = 1e-3, 1/sqrt(2*w(D))*.9999             # y left over at infinity: + for small R, - for large
    if outer(D, b, 0., h0) is None: return None
    g = lambda R: outer(D, R, 0., h0)[1][2]
    if g(a)*g(b) > 0: return None
    for _ in range(32):
        m = .5*(a+b)
        if g(a)*g(m) <= 0: b = m
        else: a = m
    return .5*(a+b)
print("     D     y at shell   R (c^2/a0)   R, step halved   pull/push on innermost bits (1+y)^2")
for D in (.02, .1, .2, .3, .5, .7):
    R1, R2 = Rstar(D, 2e-2), Rstar(D, 1e-2)
    y = sqrt(2*w(D))/D-1
    print("  %5.2f   %8.4f   %s   %s   %8.4f" % (D, y, "%9.4f" % R1 if R1 else "   none  ", "%9.4f" % R2 if R2 else "   none  ", (1+y)**2))
print("   A whole one-parameter family (D free), and in each the innermost layer is pulled harder than pushed.")
print("   Share x of the charge below a layer, net outward force/D^2 to lowest order = x^2 - 2xR at R = 1/3:")
print("   " + "  ".join("x=%.2f:%+.3f" % (x, x*x-2*x/3) for x in (.1, .33, .5, .67, .9, 1.)))
print("C. The same with Lambda, clock slices at rest with the shell. Where the outside solution ends:")
print("   Lambda    D     R     1+y    ends at r   D there   f there    y left   word")
for L in (.01, .1, 1.):
    for D, R in ((.1, .33), (.3, .33), (.3, .6)):
        o = outer(D, R, L, 2e-3, 100.)
        if o is None: print("  %6.2f  %.2f  %.2f   shell already inside its own horizon" % (L, D, R)); continue
        print("  %6.2f  %.2f  %.2f  %6.3f  %8.3f  %8.3f  %.1e  %8.3f   %s" % (L, D, R, 1+o[0], o[2], o[3], o[4], o[1][2], o[5]))
print("   The flux runs into its ceiling D = 1 outside the shell, before any cosmic horizon: no still outside.")
print("   Whole shell only, y set to zero by hand where D reaches the value 'cut': largest Lambda with a balance")
for cut in (.9, .99):
    best = None
    for L in [.25*i for i in range(1, 41)]:
        ok = False
        for i in range(1, 20):
            for j in range(1, 25):
                D = i*.05; R = j/25.*sqrt(3/L)
                if D >= cut: continue
                o = outer(D, R, L, 2e-2, 100., cut)
                if o and o[0] > 0 and o[5] == "ceiling" and o[1][2] <= 0: ok = True; break
            if ok: break
        if ok: best = L
    print("   cut %.2f: Lambda about %.2f (grid step 0.25), kappa = sqrt(8 pi/Lambda) = %.2f / %.2f" % (cut, best, sqrt(8*pi/best), sqrt(8*pi/best)/1.21))
print("D. Lambda = 8 pi/kappa^2 in these units: kappa 0.83, 0.5, 0.29 -> %.1f, %.1f, %.1f;" % tuple(8*pi/k**2 for k in (.83, .5, .29)))
print("   cosmic horizon sqrt(3/Lambda) = %.3f, %.3f, %.3f c^2/a0, all smaller than 1/3." % tuple(sqrt(3*k*k/8/pi) for k in (.83, .5, .29)))
print("Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
