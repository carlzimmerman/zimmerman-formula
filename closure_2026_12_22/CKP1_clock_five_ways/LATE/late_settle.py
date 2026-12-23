"""LATE step 3: an ordinary cold halo is there first; at redshift z_s the clock goes soft. Does the halo settle on the law, and when? CLF6's shells (streams summed), its infall, one stiffness; only the moment of softening is new.
python3 -B late_settle.py trunk <M_b> [q30] | go <M_b> <foot> <mu_K today, per Mpc> [turned|q30]. -> settle/<M>_<foot>_<mu>.npz: D (log10 pull over the law's) at CLF6's eight radii every 0.05 Gyr since z_s, first line at the softening.
turned = the push turned into a pull, control. q30 = half the charge falls in (30 instead of 59.5 ordinary masses). z_s 0.05 and 0.02 start from the state at 0.1 and run on without a clock first. The first version (no 0.05, 0.02, steps 0.1 Gyr) is in first/."""
import os, sys; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(os.path.dirname(HERE)); TMP = os.environ["LATE_TMP"]; sys.path.insert(0, UP + "/CLF6_can_the_halo_form"); from clf6_lib import *; HERE = os.path.dirname(os.path.abspath(__file__))   # clf6_lib sets HERE to its own folder
O = HERE + "/settle"; os.makedirs(O, exist_ok=True); ZT = (.5, .3, .2, .1); ZS = ZT + (.05, .02); NM = "r v j jf m turn inn t1 t2".split(); rad = lambda M: radii(M, R3(M)); OPT = sys.argv[-1] if sys.argv[-1] in ("q30", "turned") else ""; Q30 = "_q30" if OPT == "q30" else ""; KW = dict(shells=5000, qtot=30. if Q30 else 59.5)
def D(s, foot, M): r = rad(M); q = G * M * body(1, r / s.h) / r ** 2 / A0[foot]; return np.interp(np.log(r), np.log(s.rf[:-1]), np.log10(s.pull[:-1])) - np.log10(A0[foot] * law(q))
if __name__ == "__main__":
    M = float(sys.argv[2])
    if sys.argv[1] == "trunk":
        s = setup(M, "canonical", 1., "none", **KW); t = s.ti; st = {}
        for z in ZT: x = float(t_of_z(z)); s.go(t, x); t = x; st.update({f"{n}_{z}": getattr(s, n).copy() for n in NM}); print("z", z, "D canonical", np.round(D(s, "canonical", M), 2).tolist(), "alt", np.round(D(s, "alt", M), 2).tolist(), flush=True)
        L = []; g = np.linspace(t, T0, 14)
        for a, b in zip(g[:-1], g[1:]): s.go(a, b); L.append(s.pull[:-1].copy())
        np.savez(f"{TMP}/trunk_{M:.0e}{Q30}.npz", pull0=np.array(L), rf=s.rf, **st); print("today, no clock:", np.round(D(s, "canonical", M), 2).tolist()); sys.exit()
    foot, mu = sys.argv[3], float(sys.argv[4]); S = np.load(f"{TMP}/trunk_{M:.0e}{Q30}.npz"); out = {}
    for z in ZS:
        s = setup(M, foot, mu, "none", **KW); ti = s.ti; zz = lambda t: np.maximum(1 / a_of_t(t) - 1, 0); s.p.sign = -1 if OPT == "turned" else 1
        s.tables(ti, T0, lambda t: np.full_like(t, max(mu, 1e-3)), lambda t: M * np.exp(-.75 * zz(t)), lambda t: hdisc(M) * (1 + zz(t)) ** -.5)
        for n in NM: setattr(s, n, S[f"{n}_{max(z, .1)}"].copy())
        t = float(t_of_z(z)); t1 = float(t_of_z(max(z, .1))); s.go(t1 * (1 - 1e-6), t)          # no clock up to z_s (a last step of nothing for z_s of 0.1 and more)
        L = [D(s, foot, M)]; s.p.mode = s.mode = 1; g = np.linspace(t, T0, max(int(round((T0 - t) * TU / .05)), 2) + 1)
        try:
            for a, b in zip(g[:-1], g[1:]): s.go(a, b); L.append(D(s, foot, M))
        except RuntimeError as x: print("STOPPED", z, x)
        L = np.array(L); T = (g[:len(L)] - g[0]) * TU; out[f"t_{z}"] = T; out[f"D_{z}"] = L; w = L[1:][-20:]; m = w.mean(0); at = lambda q: np.round([np.interp(q, T, L[:, k]) for k in (0, 2, 4, 7)], 2).tolist()
        print(f"{M:.0e} {foot} mu {mu:g} z_s {z}: {T[-1]:.2f} Gyr to today; before {at(0)}; " + " ".join(f"after {q} {at(q)}" for q in (.1, .3, .6, 1., 2., 4.) if q <= T[-1]) + f"; last Gyr mean {np.round(m, 2).tolist()} swing {np.round((w.max(0) - w.min(0)).max(), 2)}", "ON THE LAW" if np.abs(m).max() <= .1 and (w.max(0) - w.min(0)).max() <= .1 else "off", flush=True)
    np.savez(f"{O}/{M:.0e}_{foot}_{mu:g}{'_' + OPT if OPT else ''}.npz", rad=rad(M), **out)
