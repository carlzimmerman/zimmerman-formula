#!/usr/bin/env python3
"""XCF1 runner (FROZEN_CRITERIA.md section 1). Executes FLD1's fld1_shells.py with stated text insertions only:
per-shell centre-passage count and passage times, XJ1's R_1..R_3 series columns, snapshots at z 3 and 0.3, and (arm EX
only) the exact enclosed charge in place of the Lagrangian charge MX.
  python3 -I -B xcf1_shells.py <footing> <logMb> <REC|EX|ON>  -> runs/xcf1_<arm>_<footing>_M<logMb>.json
Adopts nothing. kappa = 1/2 FITTED; not theory closed."""
import os, sys, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
SRC = os.path.join(REPO, "fable52_push", "FLD1_fold_reach", "fld1_shells.py"); code = open(SRC).read()
ft, lM, arm = sys.argv[1], float(sys.argv[2]), sys.argv[3]
KMAX = 6
def ins(a, b, n=1):
    global code
    assert code.count(a) == n, (a, code.count(a))
    code = code.replace(a, b)
# (i) per-shell counts and passage times; snapshots
ins("    crossed = np.zeros(N, bool)\n",
    "    crossed = np.zeros(N, bool)\n    nhit = np.zeros(N, int); thit = np.full((N, %d), np.nan)\n"
    "    zsn = [3.0, 0.3]; tsn = [cos.t_of_a(1 / (1 + zz)) for zz in zsn]; SNAP = {}\n" % KMAX)
ins("            rn[hit] = 2 * rw[hit] - rn[hit]; vh[hit] = np.abs(vh[hit])\n",
    "            rn[hit] = 2 * rw[hit] - rn[hit]; vh[hit] = np.abs(vh[hit])\n"
    "            _h = np.where(hit)[0]; nhit[_h] += 1; _kk = nhit[_h] - 1; _m = _kk < %d; thit[_h[_m], _kk[_m]] = t + dt\n" % KMAX)
ins("        nsteps += 1\n",
    "        nsteps += 1\n"
    "        while tsn and t >= tsn[0]:\n"
    "            SNAP[str(zsn[0])] = dict(t=float(t), r=r.tolist(), nhit=nhit.tolist()); zsn.pop(0); tsn.pop(0)\n")
# (ii) XJ1's series columns
ins("                       float(crossed.mean())])\n",
    "                       float(crossed.mean())] + [float(r[nhit >= k].max()) if (nhit >= k).any() else 0.0 for k in (1, 2, 3)])\n")
# export
ins("    turned = rmax > 1.01 * r\n",
    "    EXTRA.update(X=X.tolist(), dM=dM.tolist(), thit=thit.tolist(), nhit_end=nhit.tolist(), r_end=r.tolist(), SNAP=SNAP,\n"
    "                 t_start=float(ti), t_end=float(t))\n    turned = rmax > 1.01 * r\n")
# (iii) EX arm: exact enclosed charge (shells sorted each full evaluation)
if arm == "EX":
    ins("    dM = np.diff(np.concatenate([[0.0], MX]))\n",
        "    dM = np.diff(np.concatenate([[0.0], MX]))\n    SORT = [None, None]\n"
        "    def _menc(r, idx, MXs):\n"
        "        if idx is None:\n"
        "            o = np.argsort(r, kind='stable'); rs = r[o]; cm = np.cumsum(dM[o]); out = np.empty_like(r); out[o] = cm\n"
        "            SORT[0] = rs; SORT[1] = cm; return out\n"
        "        n = np.searchsorted(SORT[0], r, side='right'); return np.where(n > 0, SORT[1][np.maximum(n - 1, 0)], 0.0)\n")
    ins("L.G * MXs / r ** 2", "L.G * _menc(r, idx, MXs) / r ** 2", n=2)
EXTRA = {}
NS = {"__file__": SRC, "__name__": "fld1_shells_xcf1", "EXTRA": EXTRA}
exec(compile(code, SRC, "exec"), NS)
law = "on" if arm == "ON" else "off"
res = NS["run"](ft, lM, law=law)
L = NS["L"]; KD1 = NS["KD1"]; s = KD1["footings"][ft]["setting"]; cos = L.Cosmo(s["h"], s["omega_d"], s["omega_b"])
out = dict(lane="XCF1", arm=arm, law=law, footing=ft, logMb=lM, KMAX=KMAX, TU=L.TU,
           t_start_cosmic_gyr=EXTRA["t_start"] * L.TU, t_end_cosmic_gyr=EXTRA["t_end"] * L.TU,
           t_cosmic_gyr_at_z={str(z): cos.t_of_a(1 / (1 + z)) * L.TU for z in (0.0, 0.3, 1.0, 3.0, 10.0)},
           series_cols=res["series_cols"] + ["R_1_kpc", "R_2_kpc", "R_3_kpc"], series=res["series"],
           R_fold_end_kpc=res["R_fold_end_kpc"], steps=res["steps"], wall_s=res["wall_s"],
           X=EXTRA["X"], dM=EXTRA["dM"], Mb=10 ** lM,
           thit_cosmic_gyr=(np.array(EXTRA["thit"]) * L.TU).tolist(), nhit_end=EXTRA["nhit_end"], r_end=EXTRA["r_end"],
           SNAP={k: dict(t_cosmic_gyr=v["t"] * L.TU, r=v["r"], nhit=v["nhit"]) for k, v in EXTRA["SNAP"].items()},
           note="Adopts nothing. kappa = 1/2 FITTED; not theory closed.")
os.makedirs(os.path.join(HERE, "runs"), exist_ok=True)
json.dump(out, open(os.path.join(HERE, "runs", f"xcf1_{arm}_{ft}_M{lM:g}.json"), "w"))
print(f"XCF1 {arm} {ft} {lM:g}: R_fold(end) {res['R_fold_end_kpc']:.2f} kpc; steps {res['steps']}; {res['wall_s']:.0f}s; "
      f"shells with >=2 / >=3 passages at end: {int(np.sum(np.array(EXTRA['nhit_end']) >= 2))} / {int(np.sum(np.array(EXTRA['nhit_end']) >= 3))}")
