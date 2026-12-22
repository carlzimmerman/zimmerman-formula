"""CLD10 model layer: form B's profile per cluster through ESH1's own functions (read only, exec up to its checks), SBC1's stars, GLC3's outskirts gas.
Everything that reads data over model, stacks, errors and joint fits is this lane's own. kappa = 1/2 and 5.41 FITTED; cold dark energy, never a particle."""
import os, sys, math, json
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
import numpy as np, warnings
warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.dirname(os.path.dirname(os.path.dirname(HERE)))
NOV = os.path.join(REPO, "closure_2026_11_19"); ESH = os.path.join(NOV, "ESH1_erass1_independent_shear_outer")
SCR = os.environ.get("CLD10_SCRATCH", os.path.join(__import__("tempfile").gettempdir(), "cld10"))
def load_esh():
    p = os.path.join(ESH, "esh1_grade.py"); s = open(p).read(); cut = s.index("# ---------------- checks (central run only)")
    ns = {"__file__": p, "__name__": "esh1_ro"}; a = sys.argv; sys.argv = [p]
    try: exec(compile(s[:cut], p, "exec"), ns)
    finally: sys.argv = a
    return ns
E = load_esh(); F = E["F"]; NS = F.NS; RM = F.RM; MSUN = F.MSUN
sys.path.insert(0, os.path.join(NOV, "GLC3_where_the_gas_went")); import glc3_gas as GG; sys.path.pop(0)
GG.install(NS, dict(mode="M1", anch=GG.anchors("primary"))); NS.setdefault("GLC3_STAT", [])
def gas_mode(m):  # M1, off (record) or P24 (Popesso+24's G200 2.19 and 1.96 at both ends, x200 1.541)
    GG.set_cfg(NS, dict(mode="off") if m == "off" else dict(mode="M1", anch=GG.anchors("P24", P24=((2.194, GG.K26["x200"]), (1.964, GG.K26["x200"]))) if m == "P24" else GG.anchors("primary")))
Ez = lambda z: math.sqrt(0.3 * (1 + z) ** 3 + 0.7)
def mstar(M, z, icl=0.07): e = Ez(z); return 1e12 * math.exp(0.76 + 0.85 * math.log(M * e / 1e14)) / e * (1 + icl)   # Akino+22 table 1, own transcription
def profile(mg, r5, z, fs, h, outsk="M1", foot="canonical"):
    """form B in h 0.70 units: (R [Mpc], dSigma, Sigma [Msun/pc^2]) and M_tot(<r) as a function; mg [Msun], r5 [Mpc] at h 0.70."""
    gas_mode(outsk); q = F.qd(z, h); Rp, o = E["formb_full"](mg * q ** 2.5, r5 * q, z, fs, False, foot); ds, sg = o["B"]; return Rp / q, ds * q, sg * q, q
def aperture(mg, r5, z, fs, h, rap, outsk="M1"):
    gas_mode(outsk); q = F.qd(z, h); NS["FSTAR_INJ"] = fs; m = mg * q ** 2.5
    Mb, Mbt = NS["_gc2_ext"](m, r5 * q, z, m * MSUN * (1 + fs) * 3.0); rta = NS["r_ta_com"](Mbt) / (1 + z)
    f = F.NZ["zn1_fn"]("canonical", "A_c2b_refit", dict(Mb=Mb, rta=rta, Mfair=NS["NAT_RRAT"] * Mbt, R500=r5 * q), z)
    M = Mb + f(RM); return float(np.interp(rap * q * 3.0857e22, RM, M)) / MSUN / q      # back to h 0.70 mass units
def ilog(x, y, X): return np.exp(np.interp(np.log(X), np.log(x), np.log(np.maximum(y, 1e-30))))
