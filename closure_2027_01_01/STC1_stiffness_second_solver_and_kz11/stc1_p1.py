#!/usr/bin/env python3
"""STC1, program 1 read-outs: STF1B's own solver (stf1b.sc_2d, imported unchanged) on A3's working layouts, to read
K_z at 0.5, 0.8, 1.0, 1.1 kpc, ST (MPD4's formula) and Phi(0.5) from its converged field (FROZEN_CRITERIA.md section 1).

    STC1_FEET=canonical|alt python3 -I -B stc1_p1.py      -> stc1_p1_<foot>.out, stc1_p1_<foot>.json

Information only; adopts nothing; no gate word moves; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.
"""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import sys, json, math, time, importlib.util
sys.dont_write_bytecode = True
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
for v in ("STF1B_SAB", "THK1B_SAB", "MPD2_SAB", "ODF1_SABOTAGE", "RSV1A_SAB", "RSV1B_SAB", "STC1_SAB"):
    os.environ.pop(v, None)
FOOT = os.environ.get("STC1_FEET", "canonical")
LOG = []; T0 = time.time()


def say(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.append(s)


def load(name, path):
    s = importlib.util.spec_from_file_location(name, path); m = importlib.util.module_from_spec(s); sys.modules[name] = m
    s.loader.exec_module(m); return m


os.environ["STF1B_FEET"] = FOOT
B = load("stf1b_ro", os.path.join(ROOT, "closure_2027_01_01", "STF1B_stiffness_length_self_consistent", "stf1b.py"))
R2 = load("rsv1b_ro", os.path.join(ROOT, "closure_2027_01_01", "RSV1_rest_solution_variants_near_sun", "rsv1_addendum2.py"))
C = load("stc1_ro", os.path.join(HERE, "stc1.py"))          # only its tables (A3, MEAS, INFO) and scoring
G = B.G; R0 = B.R0; TWOPIG = 2 * math.pi * G; PC2 = 1e6


def quantities(P):
    F = B.S.Field(B.GR, P); o = {}
    dR = 0.05
    for Z in (0.35, 0.5, 0.8, 1.0, 1.1):
        gz = float(np.asarray(F(np.array([R0]), np.array([Z]))[1])[0]); o[f"KZ{Z}"] = abs(gz) / TWOPIG / PC2
        zz = np.linspace(-Z, Z, 401)
        gRp = np.asarray(F(np.full_like(zz, R0 + dR), zz)[0]); gRm = np.asarray(F(np.full_like(zz, R0 - dR), zz)[0])
        rad = ((R0 + dR) * gRp - (R0 - dR) * gRm) / (2 * dR) / R0
        o[f"ST{Z}"] = (-2 * gz - float(np.trapz(rad, zz))) / (2 * TWOPIG) / PC2
    for Zt, key in ((0.4, "Phi400"), (0.5, "Phi500")):
        zs = np.linspace(0.0, Zt, 801); o[key] = float(np.trapz(-np.asarray(F(np.full_like(zs, R0), zs)[1]), zs))
    o["vc"] = {f"{R:g}": B.vcirc(P, R) for R in (R0, 12.0, 16.0)}
    return o


def main():
    a0 = B.A0F[FOOT]; B.EPSM_CUR[0] = B.EPSM[FOOT]; rows = []
    say(f"STC1 program 1 (STF1B's sc_2d, unchanged) on A3's working layouts, {FOOT}")
    for key, ref in C.A3[FOOT].items():
        t = time.time(); rho = R2.layout(key[0], 2.0, True, key[1], key[2]); Mb = B.GR.cell_mass(rho)
        Mbt = 4 * math.pi * Mb.sum(); P0 = B.S.solve(B.GR, Mb, a0)["P"]; l = B.LMW * math.sqrt(Mbt / B.MMW)
        o = B.sc_2d(Mb, P0, a0, l=l); q = quantities(o["P"]); q0 = quantities(P0); sc = C.score11(q)
        rows.append(dict(layout=key, l=l, conv=o["conv"], it=o["it"], M=q, aqual=q0, kz11=sc, info=C.info(q)))
        say(f"  Rd1 {key[0]} s {key[1]} b {key[2]} l {l:.4f} ({o['it']} it, conv {o['conv']}) [{time.time() - t:.0f} s]")
        say(f"     AQUAL Phi400 {q0['Phi400']:.1f} KZ0.35 {q0['KZ0.35']:.2f} v_c {q0['vc'][f'{R0:g}']:.2f} | M Phi400 {q['Phi400']:.1f} (A3 {ref[2][0]}) KZ0.35 {q['KZ0.35']:.2f} (A3 {ref[2][1]}) v_c {q['vc'][f'{R0:g}']:.2f} / {q['vc']['12']:.2f} / {q['vc']['16']:.2f}")
        say(f"     KZ 0.5 {q['KZ0.5']:.1f} 0.8 {q['KZ0.8']:.1f} 1.0 {q['KZ1.0']:.1f} 1.1 {q['KZ1.1']:.1f}; ST 0.8 {q['ST0.8']:.1f} 1.0 {q['ST1.0']:.1f} 1.1 {q['ST1.1']:.1f}; Phi(0.5) {q['Phi500']:.1f}")
        say(f"     1.1 kpc: " + " ".join(f"{k} {v['n']:+.1f}{'*' if v['used'] == 'ST' else ''}" for k, v in sc["n"].items())
            + f" | agree {len(sc['agree'])} of 6; in tension {sc['tension']}; LINE {'HOLDS' if sc['holds'] else 'FAILS'}")
    json.dump(rows, open(os.path.join(HERE, f"stc1_p1_{FOOT}.json"), "w"), indent=1,
              default=lambda x: float(x) if isinstance(x, (np.floating, np.integer)) else (bool(x) if isinstance(x, np.bool_) else str(x)))
    say(f"run time {time.time() - T0:.0f} s")
    open(os.path.join(HERE, f"stc1_p1_{FOOT}.out"), "w").write("\n".join(LOG) + "\n")


if __name__ == "__main__":
    main()
