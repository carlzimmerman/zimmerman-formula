#!/usr/bin/env python3
"""RHOC2 / R21: re-run of the record's matter-level forest number at the third caustic (Ec3), per footing.

A copy of closure_2026_11_14/XJ1_exact_junction_zero_velocity_surface/xj1_matter3.py (XJ1 AMENDMENT_A5) with two
changes only: the case list is cut to J3 (the anchor: FZS1's junction at f 3 must reproduce JNT2's stored value within
1 %) and Ec3 (the exact junction at the third caustic, rule 6 with k = 3), and the outputs are written here
(r21_rerun_<footing>.json / .out), never in the XJ1 folder. The XJ1 library, its shell runs, FWN1R's library, FZS1's
halo model, FRZ1's forest_eval and the record's SS1 pipeline on DESI DR1 P1D are all executed read-only from their
own folders. SIGTERM is blocked while the imported pipeline registers its own handlers, so no other lane's folder
can receive a partial file.
  XJ1_FOOT=canonical|alt nice -n 10 python3 -I -B r21_rerun.py
Information only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, json, time, signal, warnings
warnings.filterwarnings("ignore")
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"): os.environ[_v] = "1"
sys.dont_write_bytecode = True
signal.pthread_sigmask(signal.SIG_BLOCK, {signal.SIGTERM})
FOOT = os.environ.get("XJ1_FOOT", "canonical"); assert FOOT in ("canonical", "alt")
os.environ["HLF1_FOOT"] = FOOT; os.environ.pop("HLF1_MUTATE", None)
import numpy as np
OUTDIR = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(OUTDIR, "..", "..", ".."))
XJ1 = os.path.join(REPO, "closure_2026_11_14", "XJ1_exact_junction_zero_velocity_surface")
sys.path.insert(0, XJ1)
import xj1_lib2 as XL                                    # read-only
dev = XL.install()
X = XL.X
Z = X.rec(); F, L = Z["F"], Z["L"]; layout, set_z, CUR, KK, ZB = Z["layout"], Z["set_z"], Z["CUR"], Z["KK"], Z["ZB"]
FRZ = os.path.join(REPO, "closure_2026_11_10", "FRZ1_forest_redistribution_at_z")
SRC = os.path.join(FRZ, "frz1_forest.py"); code = open(SRC).read()
cut = code.index('FZ = json.load(open(os.path.join(HERE, "frz1_hm.json")))')
N = {"__file__": SRC, "__name__": "frz1_forest_lib"}
exec(compile(code[:cut], SRC, "exec"), N)
forest_eval, Rkz_z, perz, FD, BGB = (N[k] for k in ("forest_eval", "Rkz_z", "perz", "FD", "BGB"))
def _term(sig, frm):
    print("SIGTERM: stopped; nothing written", flush=True); os._exit(143)
signal.signal(signal.SIGTERM, _term)
signal.pthread_sigmask(signal.SIG_UNBLOCK, {signal.SIGTERM})
OUT = []
def P(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); OUT.append(s)
T0 = time.time()
def ratios(fn):
    """JNT2's ratios_J with the layout function as an argument (xj1_matter3.py, unchanged)."""
    CUR[0] = 0.0
    Ustd = L["U_std"](); Pstd, _, _ = L["spectra_std"](Ustd)
    UL, _ = L["U_set"](lambda hb: layout(hb, FOOT, mode="L")); PLta, _, _ = L["spectra_ta"](UL)
    UR, _ = L["U_set"](lambda hb: layout(hb, FOOT, mode="Rb")); PR, _, _ = L["spectra_ta"](UR)
    US, inf = L["U_set"](fn); PS, _, _ = L["spectra_ta"](US); CUR[0] = 0.0
    Rtot = 1 + (PS - PLta) / Pstd; Rbar = 1 + (PR - PLta) / Pstd
    return Rtot / Rbar
CASES = {"J3": lambda z, vs: X.split_fn(FOOT, z, 3.0, vs),
         "Ec3": lambda z, vs: XL.exact_fn(FOOT, z, vs, XL.COL_K[3], 1.0)}
STORED = {"canonical": {"J3": 1.9898, "Ec3": 2.8721}, "alt": {"J3": 6.4321, "Ec3": 6.3684}}[FOOT]
RES = dict(lane="RHOC2/R21", part="re-run of XJ1's matter-level chain (J3 anchor, Ec3)", footing=FOOT, gate=4.0,
           data_md5_ok=bool(FD["md5"] == "33d7fc21bfd3d745ed71a0bbe80ca433"), n_points=int(FD["NB"]), shell_install_dev=dev, cases={})
P(f"R21 re-run, footing {FOOT}. DESI DR1 P1D {FD['NB']} points, md5 ok {RES['data_md5_ok']}; shell columns equal FLD1's to {dev:.1e}.")
for name, mk in CASES.items():
    Rz = {}
    for z in ZB:
        set_z(z); vs = X.vstar(FOOT, z); Rz[str(z)] = ratios(mk(z, vs)).tolist()
    RZ = Rkz_z(Rz); r_ = forest_eval(FD, BGB, RZ)
    rel = r_["dchi2"] / STORED[name] - 1
    RES["cases"][name] = dict(dchi2=r_["dchi2"], r_min=r_["r_min"], r_max=r_["r_max"], per_z=perz(RZ),
                              word="PASS" if r_["dchi2"] <= 4 else "FAIL", record_value=STORED[name], rel=rel)
    P(f"[{FOOT}] {name:4s}: Delta chi^2 {r_['dchi2']:.4f} (1D ratio {r_['r_min']:.5f}-{r_['r_max']:.5f}) -> "
      f"{'PASS' if r_['dchi2'] <= 4 else 'FAIL'} against the gate 4; record {STORED[name]} (rel {rel:+.2e})   [{time.time() - T0:.0f} s]")
json.dump(RES, open(os.path.join(OUTDIR, f"r21_rerun_{FOOT}.json"), "w"), indent=1, default=float)
open(os.path.join(OUTDIR, f"r21_rerun_{FOOT}.out"), "w").write(
    "\n".join(OUT) + "\nInformation only; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled.\n")
