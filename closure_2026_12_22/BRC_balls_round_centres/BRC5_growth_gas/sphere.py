"""BRC5 section 2: one halo from shells of cold and ordinary matter. Module, used by halo.py. Units Mpc, 1/H0, G M/(H0^2 Mpc^3)."""
from law import *
from scipy.optimize import brentq
import scipy.integrate as si
L_ = lib("sphere")
class Term(ctypes.Structure): _fields_ = [("on", ctypes.c_int), ("X", D_), ("al", D_), ("e", ctypes.POINTER(D_)), ("I", ctypes.POINTER(D_)), ("inv", ctypes.POINTER(D_)), ("le0", D_), ("de", D_), ("ne", ctypes.c_int), ("emax", D_)]
GMU = G * MS / (H0 ** 2 * MPC ** 3); RM0 = 3 * Om / (8 * math.pi); LAWS = {"none": (0, 0, 0), "T1T2": (1, 1, 0), "T2": (0, 1, 0), "T1": (1, 0, 0), "big": (1, 1, 1)}
def terms(foot, lw, sig=SIG0, x2=X2):
    al = FOOT[foot] / (H0 ** 2 * MPC); a, b, big = LAWS[lw]; q1, q2 = LAW(1), LAW(2, sig); mk = lambda on, X, q, i: Term(on, X, al, dp(q.e), dp(q.I), dp(i), getattr(q, "LE0", 0.), getattr(q, "DE", 1.), getattr(q, "NE", 0), 0.); return mk(a, X1, q1, q1.inv), mk(b, x2, q2, q2.e), big
_kv, _P = plin(); _w = lambda x: 3 * (np.sin(x) - x * np.cos(x)) / x ** 3
def _S(R1, R2): return float(np.sum(_P * _w(_kv * R1) * _w(_kv * R2) * _kv ** 3) / (2 * math.pi ** 2) * math.log(_kv[1] / _kv[0]))
OLf = 1 - Om
def _D(a):
    H = lambda x: math.sqrt(Om / x ** 3 + OLf); I = si.quad(lambda x: 1 / (x * H(x)) ** 3, 0, a)[0]; D = H(a) * I; f = -1.5 * Om / a ** 3 / H(a) ** 2 + 1 / (a * H(a)) ** 2 / (H(a) * I) / 1.; return D, f
AI = 1 / 51.; D0 = _D(1.)[0]; Di, fi = _D(AI)
PROF = "mean"; ZHALF = {10: 1.45, 11: 1.25, 12: 1.05, 13: .8, 14: .6, 15: .45}      # redshift at which half the mass is in place in standard histories, from memory, PROVISIONAL
def profile(M, qr):
    """linear contrast inside q = qr q_L over that inside q_L. "mean": the mean round a place that stands out at mass M (Msun). "hist": the same outside; inside such that Newton gives the usual growth history M(z) = M 2^(-z/zhalf), capped at z 6"""
    qL = (M * GMU / (4 * math.pi / 3 * RM0)) ** (1 / 3); s0 = _S(qL, qL); x = np.geomspace(max(qr.min(), 1e-3), qr.max(), 60); f = np.interp(np.log(qr), np.log(x), [_S(qL, qL * y) / s0 for y in x])
    if PROF == "hist": zh = np.interp(math.log10(M), list(ZHALF), list(ZHALF.values())); z = np.minimum(np.maximum(-3 * np.log2(np.maximum(qr, 1e-6)), 0) * zh, 6); zz = np.linspace(0, 6, 61); f = np.where(qr < 1, D0 / np.interp(z, zz, [_D(1 / (1 + q))[0] for q in zz]), f)
    return qL, f
_pr = {}
def halo(M, height, foot="canonical", lw="none", sig=SIG0, n=500, eta=.05, j2=.1, zs=(0,), stop=False, qmax=6., aend=1., soft=.01, x2=X2):
    """height: linear contrast today at the shell holding M. Returns dict: M200c(z) Msun, redshift of first fall of the shells against their mass"""
    e = np.geomspace(.08, qmax, n + 1); e[0] = 0; qc = (.5 * (e[1:] ** 3 + e[:-1] ** 3)) ** (1 / 3); k = (M, n, qmax, PROF)
    if k not in _pr: _pr[k] = profile(M, np.concatenate([qc, [1.]]))
    qL, pf = _pr[k]; de = height * pf[:-1] / pf[-1] * Di / D0; q = qc * qL; dm = 4 * math.pi / 3 * RM0 * np.diff(e ** 3) * qL ** 3; Hi = math.sqrt(Om / AI ** 3 + OLf); r0 = AI * q * (1 - de / 3); v0 = Hi * r0 - Hi * AI * q * de * fi / 3
    r = np.concatenate([r0 * (1 - 1e-7), r0 * (1 + 1e-7)]); v = np.concatenate([v0, v0]); m = np.concatenate([dm * fb, dm * (1 - fb)]); b = np.concatenate([np.ones(n, np.int8), np.zeros(n, np.int8)]); o = np.argsort(r, kind="stable"); r, v, m, b = r[o].copy(), v[o].copy(), m[o].copy(), b[o].copy(); mL = np.cumsum(m) - m / 2
    az = np.array([1 / (1 + z) for z in sorted(zs, reverse=True) if 1 / (1 + z) <= aend * 1.0001]); rec = np.zeros(3 * len(az)); tin = np.zeros(2 * n); st = ctypes.c_int(0); T1, T2, big = terms(foot, lw, sig, x2); R2 = (M * GMU / (100)) ** (1 / 3); ep = soft * R2; stp = int(np.searchsorted(mL, M * GMU)) if stop else -1
    c = L_.run(2 * n, dp(r), dp(v), dp(m), b.ctypes.data_as(ctypes.c_char_p), D_(AI), D_(aend), D_(OLf), D_(Om), ctypes.byref(T1), ctypes.byref(T2), D_(3 * ep), D_(ep), D_(j2), D_(eta), big, D_(L0), D_(DL), NT, len(az), dp(az), dp(rec), dp(tin), stp, ctypes.byref(st))
    return dict(code=c, steps=st.value, z=(1 / az - 1).tolist(), M200=(rec[0::3] / GMU).tolist(), r200=rec[1::3].tolist(), fbar=(rec[2::3] / np.maximum(rec[0::3], 1e-300)).tolist(), mL=mL / GMU, ain=tin, b=b, r=r, v=v, m=m)
def fallen(H, a=1.):
    """largest mass whose shell has fallen in by a, all shells inside it included (cold shells)"""
    ok = (H["ain"] > 0) & (H["ain"] <= a) | (H["b"] == 1); i = int(np.argmin(ok)) if not ok.all() else len(ok); return float(H["mL"][max(i - 1, 0)])
def barrier(M, foot, lw, sig=SIG0, z=0., **kw):
    """linear height (today's growth) at which the shell holding M falls in at z"""
    a = 1 / (1 + z)
    def f(d):
        H = halo(M, d, foot, lw, sig, stop=True, aend=a, **kw); i = int(np.searchsorted(H["mL"], M)); t = H["ain"][i]; return t
    lo, hi = .3 * D0 / _D(a)[0], 2. * D0 / _D(a)[0]
    for _ in range(10):
        m = .5 * (lo + hi); t = f(m); lo, hi = (lo, m) if t > 0 else (m, hi)
    return .5 * (lo + hi)
