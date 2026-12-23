"""KWH1: the whole halos. See FROZEN_CRITERIA.md section 3, DEPARTURES.md. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys, ctypes as C, hashlib, subprocess, tempfile
for v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"): os.environ[v] = "1"
sys.dont_write_bytecode = True; HERE = os.path.dirname(os.path.abspath(__file__)); UP = os.path.dirname(HERE); REPO = os.path.dirname(UP); STORE = os.path.join(REPO, "_external_data", "kwh1"); os.makedirs(STORE, exist_ok=True)
import numpy as np
END = "information only; adopts nothing; changes no gate word; kappa = 1/2, 5.41 and L* FITTED; footings never pooled"
_h = hashlib.sha256(open(HERE + "/kwh1_halo.c", "rb").read()).hexdigest()[:12]; _so = os.path.join(tempfile.gettempdir(), f"kwh1_{_h}.dylib")
if not os.path.exists(_so): subprocess.run(["cc", "-O2", "-shared", "-fPIC", "-o", f"{_so}.{os.getpid()}", HERE + "/kwh1_halo.c", "-lm"], check=True); os.replace(f"{_so}.{os.getpid()}", _so)
L = C.CDLL(_so); d = C.c_double; pd = C.POINTER(d); p = lambda a: a.ctypes.data_as(pd); L.lSout.restype = d; L.U1.restype = d
NL, NA, H, NMAX = 1001, 900, .01, 1000; _OU, _OS = (np.ctypeslib.as_array((d * (NL * NA)).in_dll(L, k)) for k in ("OU", "OS")); _th = d.in_dll(L, "othet")
def outside(th):
    """load or make the outside table of one theta"""
    if _th.value == th: return
    f = f"{STORE}/outside_{_h}_{th:g}.npy"
    if os.path.exists(f): z = np.load(f); _OU[:], _OS[:], _th.value = z[0], z[1], th
    else: L.outside(d(th)); t = f"{f}.{os.getpid()}.npy"; np.save(t, np.array([_OU, _OS])); os.replace(t, f)
def halo(W0, m, th, fr=1., h=H, n=NMAX):
    """rows r, M, W, u, phase, D; info: radius where the soft part ends, shell start, why it stops"""
    outside(th); o = np.zeros((n, 6)); f = np.zeros(3); k = L.halo(d(W0), d(m), d(th), d(fr), d(h), p(o), n, p(f)); return o[:k], f
_buf = np.zeros((20000, 6))
def ends(W0, m, th, fr=1., h=H, n=NMAX):
    """every place where all charge may end: X, R, core radius, shell start (-1: none), W0, fr"""
    outside(th); e = np.zeros((24, 6)); k = L.ends(d(W0), d(m), d(th), d(fr), d(h), p(_buf), n, p(e), 24); e = e[:k]; return e[e[:, 1] > .25]
