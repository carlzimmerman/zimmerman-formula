"""LATE step 3: an ordinary cold halo is there first; at redshift z_s the clock goes soft. Does the halo settle on the law, and when? CLF6's shells (streams summed), its infall, one stiffness; only the moment of softening is new.
python3 -B late_settle.py trunk <M_b> | go <M_b> <foot> <mu_K today, per Mpc> [turned]. -> settle/<M>_<foot>_<mu>.npz: D (log10 pull over the law's) at CLF6's eight radii every 0.1 Gyr since z_s. "turned" = the push turned into a pull, control."""
import os, sys; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(os.path.dirname(HERE)); TMP = os.environ["LATE_TMP"]; sys.path.insert(0, UP + "/CLF6_can_the_halo_form"); from clf6_lib import *
O = HERE + "/settle"; os.makedirs(O, exist_ok=True); ZS = (.5, .3, .2, .1); NM = "r v j jf m turn inn t1 t2".split(); rad = lambda M: radii(M, R3(M))
def D(s, foot, M): r = rad(M); q = G * M * body(1, r / s.h) / r ** 2 / A0[foot]; return np.interp(np.log(r), np.log(s.rf[:-1]), np.log10(s.pull[:-1])) - np.log10(A0[foot] * law(q))
if __name__ == "__main__":
    M = float(sys.argv[2])
    if sys.argv[1] == "trunk":
        s = setup(M, "canonical", 1., "none", shells=5000); t = s.ti; st = {}
        for z in ZS: x = float(t_of_z(z)); s.go(t, x); t = x; st.update({f"{n}_{z}": getattr(s, n).copy() for n in NM}); print("z", z, "D canonical", np.round(D(s, "canonical", M), 2).tolist(), "alt", np.round(D(s, "alt", M), 2).tolist(), flush=True)
        L = []; g = np.linspace(t, T0, 14)
        for a, b in zip(g[:-1], g[1:]): s.go(a, b); L.append(s.pull[:-1].copy())
        np.savez(f"{TMP}/trunk_{M:.0e}.npz", pull0=np.array(L), rf=s.rf, **st); print("today, no clock:", np.round(D(s, "canonical", M), 2).tolist()); sys.exit()
    foot, mu = sys.argv[3], float(sys.argv[4]); tw = len(sys.argv) > 5; S = np.load(f"{TMP}/trunk_{M:.0e}.npz"); out = {}
    for z in ZS:
        s = setup(M, foot, mu, "none", shells=5000); ti = s.ti; zz = lambda t: np.maximum(1 / a_of_t(t) - 1, 0); s.p.mode = s.mode = 1; s.p.sign = -1 if tw else 1
        s.tables(ti, T0, lambda t: np.full_like(t, max(mu, 1e-3)), lambda t: M * np.exp(-.75 * zz(t)), lambda t: hdisc(M) * (1 + zz(t)) ** -.5)
        for n in NM: setattr(s, n, S[f"{n}_{z}"].copy())
        t = float(t_of_z(z)); g = np.linspace(t, T0, max(int(round((T0 - t) * TU / .1)), 2) + 1); L = []
        try:
            for a, b in zip(g[:-1], g[1:]): s.go(a, b); L.append(D(s, foot, M))
        except RuntimeError as x: print("STOPPED", z, x)
        L = np.array(L); out[f"t_{z}"] = (g[1:len(L) + 1] - g[0]) * TU; out[f"D_{z}"] = L; w = L[-10:] if len(L) >= 10 else L; m = w.mean(0); print(f"{M:.0e} {foot} mu {mu:g} z_s {z}: after {(g[-1]-g[0])*TU:.2f} Gyr, mean D of the last Gyr", np.round(m, 2).tolist(), "swing", np.round((w.max(0) - w.min(0)).max(), 2), "ON THE LAW" if np.abs(m).max() <= .1 and (w.max(0) - w.min(0)).max() <= .1 else "off", flush=True)
    np.savez(f"{O}/{M:.0e}_{foot}_{mu:g}{'_turned' if tw else ''}.npz", rad=rad(M), **out)
