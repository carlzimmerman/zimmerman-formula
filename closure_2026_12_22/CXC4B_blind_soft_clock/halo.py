"""CXC4 blind: resting halos of the soft clock (or the plain one) with gas and a galaxy in them. Units Mpc, 1000 km/s, 1e14 Msun."""
import ctypes, numpy as np, os
G0 = .430091; A0 = dict(canonical=2.888307771, alt=3.49054384); H = os.path.dirname(os.path.abspath(__file__))
L = ctypes.CDLL(H + "/librest.dylib"); D = ctypes.c_double; P = np.ctypeslib.ndpointer(np.float64)
L.rest.argtypes = [D]*4 + [ctypes.c_int] + [D]*5 + [P]*8 + [ctypes.POINTER(ctypes.c_int)]
def one(mu, th, a0, G, plain, Xic, Mg, rc, mg, eps=.03):
    b = [np.zeros(9000) for _ in range(8)]; no = ctypes.c_int(0); n = L.rest(mu, th, a0, G, int(plain), Xic, Mg, rc, mg, eps, *b, ctypes.byref(no)); r, N, mc, Xi, info, ro, xo, uo = b; k = no.value
    return dict(r=r[:n], N=N[:n], mc=mc[:n], Xi=Xi[:n], R=info[0], Mc=info[1], Nedge=info[2], ro=ro[:k], xo=xo[:k], uo=uo[:k])
def cyl(r, q, a=.3):   # mass inside a cylinder of radius a; q density
    return np.trapezoid(4*np.pi*r**2*q*(1 - np.sqrt(np.clip(1 - (a/np.maximum(r, a))**2, 0, None))), r) if hasattr(np, "trapezoid") else np.trapz(4*np.pi*r**2*q*(1 - np.sqrt(np.clip(1 - (a/np.maximum(r, a))**2, 0, None))), r)
def halo(M300, rc, mu, th, a0, G=G0, plain=False, mg=.015, gas=.17):
    rg = np.linspace(1e-4, 1, 4000); gs = 1/(1 + (rg/rc)**2); gs /= 4*np.pi*rc**2*(1 - rc*np.arctan(1/rc)); gc = cyl(rg, gs)
    Mg = .17*M300; 
    for it in range(12):
        lo, hi = np.log(.02), np.log(300.)
        for k in range(34):
            m = .5*(lo + hi); h = one(mu, th, a0, G, plain, -np.exp(m), Mg, rc, mg); q = cyl(h["r"], h["N"]) + Mg*gc
            if q < M300: lo = m
            else: hi = m
        new = gas*h["Mc"]; done = abs(new/Mg - 1) < 1e-5; Mg = .3*Mg + .7*new
        if done: break
    h.update(Mg=Mg, M300=q, rg=rg, gs=gs*Mg, gm=Mg*(rg - rc*np.arctan(rg/rc))/(1 - rc*np.arctan(1/rc)))
    # gas pressure from balance
    mc = np.interp(rg, h["r"], h["mc"]); g = G*(mc + h["gm"])/rg**2 + G*mg*rg/(rg**2 + .0009)**1.5; f = h["gs"]*g; c = np.concatenate([[0], np.cumsum(.5*(f[1:] + f[:-1])*np.diff(rg))]); h["P"] = c[-1] - c; h["g"] = g
    return h
if __name__ == "__main__":
    for ft in A0:
        for th, mu in ((.5, 3.5), (.5, 5), (.5, 6.3), (.5, 8), (.5, 10), (.8, 5), (.8, 8)):
            for M, rc in ((3.5, .15), (2.3, .1)):
                h = halo(M, rc, mu, th, A0[ft]); print(ft, th, mu, M, "R %.3f Mc %.3f Mg %.3f M300 %.3f N0 %.2f Nedge %.3f Xi0 %.2f" % (h["R"], h["Mc"], h["Mg"], h["M300"], h["N"][0], h["Nedge"], h["Xi"][0]), "u at 0.2:", round(float(np.interp(.2, h["rg"], h["g"]))/A0[ft], 2))
    for mu in (5.5, 6.28, 7):
        for M, rc in ((3.5, .15), (2.3, .1)):
            h = halo(M, rc, mu, .5, 1, plain=True); print("plain", mu, M, "R %.3f Mc %.3f Mg %.3f" % (h["R"], h["Mc"], h["Mg"]))
