"""CAG3 library: ESH1's grader definitions (esh1_grade.py, read only, exec'd up to its run section) plus a hook on the record's
cold-share function (zn1_fn, "fs" mode) so frozen candidates can be applied on the HSC key. Nothing is written in other lanes' folders.
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import os, sys, math, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); C19 = os.path.dirname(HERE)
ESH = os.path.join(C19, "ESH1_erass1_independent_shear_outer"); EF = os.path.join(ESH, "esh1_grade.py")
_T = open(EF).read(); _K = _T.index("RES = dict(tag=TAG, checks={}, sets={})")
_argv = sys.argv; sys.argv = [EF]
E = {"__file__": EF, "__name__": "esh1_defs"}
exec(compile(_T[:_K], EF, "exec"), E)
sys.argv = _argv
F, NS, NZ, RM, MSUN, MPC = E["F"], E["NS"], E["NZ"], E["RM"], E["MSUN_"], E["MPC"]
ORIG_ZN1 = NZ["zn1_fn"]
HOOK = {"fn": None}          # HOOK["fn"](f, foot, pp, z) -> g  (candidate cold function), None = record unchanged
def _zn1_hooked(foot, tag, pp, z):
    f = ORIG_ZN1(foot, tag, pp, z)
    return f if HOOK["fn"] is None else HOOK["fn"](f, foot, pp, z)
NZ["zn1_fn"] = _zn1_hooked
def set_hook(fn):
    HOOK["fn"] = fn; E["_FB"].clear()
A0 = NS["A0"]; G = NS["G"]
def pieces(c, fs, h, foot="canonical"):
    """record's per-cluster build (same body as ESH1 formb_full): returns dict of enclosed-mass arrays on RM (kg) and pp."""
    z = c["cat_z"]; q = F.qd(z, h); mg = c["MGAS500"] * 1e11 * 10 ** 0.005 * q ** 2.5; R500 = c["R500_kpc"] / 1e3 * q
    NS["FSTAR_INJ"] = fs
    Mb, Mbt = NS["_gc2_ext"](mg, R500, z, mg * MSUN * (1 + fs) * 3.0)
    rta = NS["r_ta_com"](Mbt) / (1 + z); pp = dict(Mb=Mb, rta=rta, Mfair=NS["NAT_RRAT"] * Mbt, R500=R500)
    f = NZ["zn1_fn"](foot, "A_c2b_refit", pp, z)
    Mfs, R2, thr = NZ["zn1_m200_fs"](Mb, z)
    return dict(Mb=Mb, Mbt=Mbt, rta=rta, pp=pp, f=f, M2=Mfs, R2=R2, thr=thr, q=q, z=z, R500=R500, mg=mg)
def dsig_of_M(M):
    rho = np.gradient(M, RM) / (4 * np.pi * RM ** 2); Sig = NS["project_floor"](rho)
    return NS["RF"].copy(), NS["dsig_from_sig"](Sig) / NS["KG_PC2"]
