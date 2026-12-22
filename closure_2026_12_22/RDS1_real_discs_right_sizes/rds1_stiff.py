"""RDS1 step 1: how stiff an exponential disc is, for heights 0.1, 0.2, 0.3 R_d, by two separate programs of SYN14, both imported unedited: SYN12's Legendre series (12 rings) and the blind repeat's mesh (16 rings).
python3 -B rds1_stiff.py series|mesh <h>  -> _external_data/rds1/stiff_<kind>_<h>.npz. Units R_d, a0; q = G M_b/(a0 R_d^2). Density exp(-R) sech^2(z/h). Reads no measured warp."""
import sys, os, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE)); SYN = os.path.join(ROOT, "closure_2026_12_21", "SYN_joins_and_outside_equations"); XD = os.path.join(ROOT, "_external_data", "rds1"); sys.dont_write_bytecode = True
kind, h = sys.argv[1], float(sys.argv[2]); t0 = time.time(); sys.path[:0] = [os.path.join(SYN, "SYN12_unequal_fall_warps"), os.path.join(SYN, "SYN14_real_discs", "repeat")]
if kind == "series":
    import syn12_disc as sd; import numpy as np; sd.HZ = h; QG = np.geomspace(0.003, 60, 15); T = []                        # syn14_bend.py's grid of q
    for q in QG:
        SN, SL, E = sd.system(q, 1e-4); m = np.array([(sd.fields(0 * sd.R, q, 0.0, False)[0] * b * sd.dV).sum() for b in sd.BR]); T.append(np.concatenate([m, E / E.sum(), (0.5 * (SN + SN.T) / q).ravel(), (0.5 * (SL + SL.T) / q).ravel()]))
        if q in QG[::7]: print(f"series h {h} q {q:.3f}: asymmetry {max(np.abs(X-X.T).max()/np.abs(X).max() for X in (SN,SL)):.1e}, shift {max(np.abs(X.sum(1)).max()/np.abs(X).max() for X in (SN,SL)):.1e} [{time.time()-t0:.0f} s]", flush=True)
    np.savez(os.path.join(XD, f"stiff_series_{h}.npz"), QG=QG, T=np.array(T))
else:
    import stiff, numpy as np; stiff.HZ = h / 2; dz = min(0.03, 0.15 * h); M = stiff.Mesh(dz=dz); ly = np.linspace(-2.2, 2.2, 23); Z = [stiff.solve(M, 10 ** q)[:2] for q in ly]
    K = Z[11][0]; print(f"mesh h {h}, dz {dz:.3f}, {M.n} x {M.m}: Newton asymmetry {np.abs(K-K.T).max()/np.abs(K).max():.1e}, shift {np.abs(K.sum(1)).max()/np.abs(K).max():.1e} [{time.time()-t0:.0f} s]"); np.savez(os.path.join(XD, f"stiff_mesh_{h}.npz"), ly=ly, KN=[z[0] for z in Z], KL=[z[1] for z in Z])
