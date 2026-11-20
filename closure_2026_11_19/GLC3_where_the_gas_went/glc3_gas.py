"""GLC3 outskirts gas model (NOT ADOPTED). Source text GLC3_SRC is exec'd into a record namespace (OCS1's NS for the HSC / CAG2 /
CAG5 graders, X30's NX inside the record grader). It redefines the record's `_gc2_ext` (X73 GC2_EXT_CODE) with the SAME signature.

Record (mode "off", byte-identical to X73): gas = beta model (r_c 0.15 R500, beta 2/3) normalised to the measured M_gas500, density
slope -2.777 beyond R500 out to r_ta; baryons = (1 + f*) x gas; r_ta self-consistent.

Model (mode "M1", FROZEN_CRITERIA.md section 2): inside R500 the record's gas is unchanged. Beyond R500 the cumulative gas is
    M_gas(< x R500) = M_gas500 [1 + k (x^p - 1) / p],   p = 3 - s,
with (k, s) interpolated linearly in log10 M500 between a group anchor and a cluster anchor (clamped outside), M500 = 500 rho_c(z)
(4/3) pi R500^3 on the record's native background. Stars stay the record's: f* x the RECORD gas profile (not the model gas).
MUTATE ("mut": True): the model's change in gas is applied with the opposite sign (2 M_rec - M_model), floored at M_gas500, monotone.
kappa = 1/2 and X FITTED; cold dark energy is a gravitating field component, never a particle; not theory closed."""
import math

# ---------------------------------------------------------------- frozen anchors (FROZEN_CRITERIA.md section 2)
XCOP_G15 = 1.547          # median M_gas(<1.5 R500)/M_gas500 of the 11 X-COP clusters with x_max >= 1.5 (fgas_profile.fits on disk)
XCOP_LM = math.log10(5.64e14)
K26 = dict(lM500=math.log10(2.54e13), lM200=13.57, f500=0.0432, sf500=0.0042, f200=0.0578, sf200=0.0069, beta_out=0.76, sbeta_out=0.19)
K26["x200"] = (10 ** (K26["lM200"] - K26["lM500"]) * 500 / 200) ** (1 / 3)
K26["G200"] = K26["f200"] * 10 ** K26["lM200"] / (K26["f500"] * 10 ** K26["lM500"])
S_REC = 2.7774425603108597

def k_of(G, xa, s):
    p = 3.0 - s
    return (G - 1.0) * p / (xa ** p - 1.0)

def anchors(name="primary", P24=None, s_cl=None):
    """(lM_g, k_g, s_g, lM_c, k_c, s_c) for the frozen variants."""
    sg = 3 * K26["beta_out"]; Gg = K26["G200"]; xg = K26["x200"]; sc = S_REC; Gc = XCOP_G15; xc = 1.5
    rel = math.hypot(K26["sf500"] / K26["f500"], K26["sf200"] / K26["f200"])
    if name == "UP": Gg = Gg * (1 + rel); sg = 3 * (K26["beta_out"] - K26["sbeta_out"])
    if name == "DN": Gg = Gg * (1 - rel); sg = 3 * (K26["beta_out"] + K26["sbeta_out"])
    if name == "CL": sg = s_cl
    if name == "P24":
        (Gg, xg), (Gc, xc) = P24
    return (K26["lM500"], k_of(Gg, xg, sg), sg, XCOP_LM, k_of(Gc, xc, sc), sc)

GLC3_SRC = r'''
GC2_LOG = globals().get("GC2_LOG", [])
def _glc3_ks(R500, z):
    A = GLC3_CFG["anch"]; H0 = NAT_h * 100e3 / MPC; Ez2 = NAT_OM * (1 + z) ** 3 + (1 - NAT_OM)
    rhoc = 3 * H0 * H0 * Ez2 / (8 * np.pi * 6.674e-11); M500 = 500 * rhoc * 4 / 3 * np.pi * (R500 * MPC) ** 3 / MSUN
    t = min(max((np.log10(M500) - A[0]) / (A[3] - A[0]), 0.0), 1.0)
    return A[1] + t * (A[4] - A[1]), A[2] + t * (A[5] - A[2]), float(np.log10(M500))
def _gc2_ext(Mg500, R500, z, Mbt_cut):
    r = RG; rc = 0.15*R500; beta = 2/3; sh = (1 + (r/rc)**2)**(-1.5*beta)
    Rm = R500; sm = (1 + (Rm/rc)**2)**(-1.5*beta)
    sh = np.where(r > Rm, sm*(r/Rm)**-GC2_SLOPE, sh)
    dm = 4*np.pi*(r*MPC)**2*sh; M = np.r_[0, np.cumsum(0.5*(dm[1:] + dm[:-1])*np.diff(r*MPC))]
    if GLC3_CFG["mode"] == "off":
        Mbx = (1 + FSTAR_INJ)*M*(Mg500*MSUN/np.interp(R500, r, M))
    else:
        M0 = M*(Mg500*MSUN/np.interp(R500, r, M)); k, s, lm = _glc3_ks(R500, z); p = 3.0 - s; x = r / R500
        Mm = np.where(x <= 1.0, M0, Mg500 * MSUN * (1.0 + k * (np.maximum(x, 1.0) ** p - 1.0) / p))
        if GLC3_CFG.get("mut"):
            Mm = np.where(x <= 1.0, M0, np.maximum(2 * M0 - Mm, Mg500 * MSUN)); Mm = np.maximum.accumulate(Mm)
        Mbx = Mm + FSTAR_INJ * M0
        GLC3_STAT.append((lm, k, s))
    rta = r_ta_com(Mbt_cut)/(1 + z); n = 0
    for n in range(1, 200):
        Mbt = float(np.interp(rta, RM, Mbx)); new = r_ta_com(Mbt)/(1 + z)
        if abs(new/rta - 1) < 1e-6: rta = new; break
        rta = new
    Mbt = float(np.interp(rta, RM, Mbx))
    GC2_LOG.append((float(Mg500), float(Mbt/Mbt_cut), int(n), float(rta/MPC)))
    return np.where(RM <= rta, Mbx, Mbt), Mbt
'''

def install(ns, cfg):
    """define the GLC3 _gc2_ext in namespace ns with config cfg (mode off / M1, anch, mut)."""
    ns["GLC3_CFG"] = dict(cfg); ns.setdefault("GLC3_STAT", []); exec(GLC3_SRC, ns)

def set_cfg(ns, cfg):
    ns["GLC3_CFG"] = dict(cfg)
