#!/usr/bin/env python3
"""GKV1: the graviton vertex of the khronon + P action (route U'), off-axis gravitons (route C'), and the decays they rate.

Charter FROZEN_CRITERIA.md; addendum CHARTER_ADDENDUM_A1.md. The vertex is gkv1_vertex.pkl (gkv1_vertex.py, K0v there).
GDK1's gdk1_decay.py is executed up to its G1 marker (dispersions, kinematics helpers, C5 and LVUV1 rebinding; GDK1's
mutation switch forced off); GDK1's gdk1_cubic.pkl is read for route C' one-graviton channels and K0b. Information only;
frozen v3s kappa = 1/2 FITTED; footings never pooled.

  OMP_NUM_THREADS=1 nice -n 10 python3 -B gkv1_rates.py [--mutate M1|M2|M3]
"""
import json, os, sys, time, pickle, resource, itertools
import multiprocessing as mpr

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
GDK = os.path.join(ROOT, "closure_2026_12_20", "GDK1_superluminal_graviton_decay")
MUTG = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None
TAGG = f"_MUTATE_{MUTG}" if MUTG else ""
OUTG = os.path.join(HERE, f"gkv1_rates{TAGG}.out")
JSONG = os.path.join(HERE, f"gkv1_results{TAGG}.json")
T0G = time.time()

# ------------------------------------------------------------------ rebinding: GDK1 up to its G1 marker (A1 s9)
gsrc = open(os.path.join(GDK, "gdk1_decay.py")).read()
gsrc = gsrc[:gsrc.index("# ------------------------------------------------------------------ G1 kinematics")]
_m = 'MUT = sys.argv[sys.argv.index("--mutate") + 1] if "--mutate" in sys.argv else None'
assert gsrc.count(_m) == 1
gsrc = gsrc.replace(_m, "MUT = None")
G = {"__name__": "gdk1lib", "__file__": os.path.join(GDK, "gdk1_decay.py")}
_saved = sys.stdout; sys.stdout = open(os.devnull, "w")
exec(compile(gsrc, os.path.join(GDK, "gdk1_decay.py"), "exec"), G)
sys.stdout = _saved
mp, sp = G["mp"], G["sp"]
eft_modes, Lin, SlowT, qscan, open_set, unique_k, is_open, lab = (G[n] for n in (
    "eft_modes", "Lin", "SlowT", "qscan", "open_set", "unique_k", "is_open", "lab"))
FM, PN = G["FM"], G["PN"]
BETA, GAM, KEFT, K20 = G["BETA"], G["GAM"], G["KEFT"], G["K20"]
ETAS = [mp.mpf("0.99"), mp.mpf("0.9"), mp.mpf("0.5"), mp.mpf("0.25"), mp.mpf("0.1")]
CAND = ETAS[0]
G_L = G["G_L"]
MPL_EV = G["MPL_EV"]
if MUTG == "M2":
    G_L = G_L * (MPL_EV / mp.mpf("1e12")) ** 2
mp.mp.dps = 130
THR = mp.mpf("1e-3")
NPROC = 8
BUDGET_NUM_S = 12 * 3600

lines, checks, res = [], [], {"mutate": MUTG}
def log(s):
    print(s, flush=True); lines.append(s)
def check(cid, ok, val, thr):
    checks.append({"id": cid, "pass": bool(ok), "value": str(val), "threshold": thr})
    log(f"{cid} {'PASS' if ok else 'FAIL'}  {val}  [{thr}]")
def ns_(x, n=6): return mp.nstr(x, n)
def cpu_all():
    a = resource.getrusage(resource.RUSAGE_SELF); b = resource.getrusage(resource.RUSAGE_CHILDREN)
    return a.ru_utime + a.ru_stime + b.ru_utime + b.ru_stime
log(f"GKV1  mutate={MUTG}  beta=1e-3 gamma_F=gamma_L=1/2 flat values; eta/gamma_L {[ns_(e, 3) for e in ETAS]}; "
    f"G = {ns_(G_L, 5)} (L* units); dps 130")

# ------------------------------------------------------------------ vertices
beta_s, eta_s, gL_c5, gF_c5 = G["beta_s"], G["eta_s"], G["gL_c5"], G["gF_c5"]
LOC = {"beta": beta_s, "eta": eta_s, "gamma_L": gL_c5, "gamma_F": gF_c5}
def lam(cstr): return sp.lambdify([beta_s, eta_s, gL_c5, gF_c5], sp.sympify(cstr, locals=LOC), "mpmath")
pk_g = pickle.load(open(os.path.join(GDK, "gdk1_cubic.pkl"), "rb"))
pk_v = pickle.load(open(os.path.join(HERE, "gkv1_vertex.pkl"), "rb"))
MONO_C = [(lam(c), m) for c, m in pk_g["mono_tau0"] + pk_g["mono_tau1"]]     # GDK1 basis (10), graviton along z
MONO_U = [(lam(c), m) for c, m in pk_v["mono_tau1"]]                          # GKV1 basis (14), general H
MONO_2 = [(lam(c), m) for c, m in pk_v["mono_tau2"]]
NV = pk_v["NAMES"]
LAPSE_SHIFT = {NV.index(n_) for n_ in ("n", "Nx", "Ny", "Nz")}
if MUTG == "M1":                                  # drop mode-leg lapse/shift monomials from U' (A1 s7)
    MONO_U = [(f_, m) for f_, m in MONO_U if not any(sl[0] in LAPSE_SHIFT for sl in m)]
log(f"vertices: GDK1 route C {len(MONO_C)} monomials; U' (tau^1) {len(MONO_U)}; two-graviton (tau^2) {len(MONO_2)}; "
    f"K0v (gkv1_vertex) {'PASS' if pk_v['K0v_pass'] else 'FAIL'}")
_CV = {}
def cvals(which, eta):
    key = (which, str(eta))
    if key not in _CV:
        par = [BETA, eta * GAM, GAM, GAM]
        src_ = {"C": MONO_C, "U": MONO_U, "2": MONO_2}[which]
        _CV[key] = [(f_(*par), m) for f_, m in src_]
        _CV[key] = [(c, m) for c, m in _CV[key] if c != 0]
    return _CV[key]

# ------------------------------------------------------------------ polarisations
BLOCK = {"S": [0, 3, 4, 9], "Vx": [1, 7], "Vy": [2, 8], "Tp": [5], "Tx": [6]}
POLS = {"S": ["S"], "V": ["Vx", "Vy"], "T": ["Tp", "Tx"]}
K0C = {"max_trans": mp.mpf(0), "max_trace": mp.mpf(0), "max_krein": mp.mpf(0)}
def c5_mats(eta, kk):
    par = dict(P0=0, g=0, mu_K=0, xi=1, W1=mp.mpf(1) / 2, W2=0, beta=BETA, eta=eta * GAM, gamma_L=GAM, gamma_F=GAM,
               theta=0, k=kk)
    a = [mp.mpf(par[nm]) for nm in PN]
    return [mp.matrix(f(*a).tolist()) for f in FM]
def pol_z(eta, kind, kk, W):
    """Krein-normalised polarisation (C5's 10 fields) along z: e^dag dM/dw e = 2w"""
    Ms = c5_mats(eta, kk)
    A = Ms[0] + W * Ms[1] + W * W * Ms[2]
    dMw = Ms[1] + 2 * W * Ms[2]
    bl = BLOCK[kind]
    sub = mp.matrix([[A[i, j] for j in bl] for i in bl])
    if len(bl) == 1:
        v = [mp.mpf(1)]
    else:
        U, Sv, Vm = mp.svd_c(sub)
        Vh = Vm.transpose_conj()
        j = min(range(len(bl)), key=lambda i_: Sv[i_])
        v = [Vh[i, j] for i in range(len(bl))]
    e = [mp.mpc(0)] * 10
    for i, b in enumerate(bl): e[b] = v[i]
    kr = mp.re(sum(mp.conj(e[i]) * dMw[i, j] * e[j] for i in range(10) for j in range(10)))
    sc = mp.sqrt(2 * W / abs(kr))
    e = [x_ * sc for x_ in e]
    kr2 = mp.re(sum(mp.conj(e[i]) * dMw[i, j] * e[j] for i in range(10) for j in range(10)))
    K0C["max_krein"] = max(K0C["max_krein"], abs(kr2 - 2 * W) / (2 * W))
    return e

def Rto(v):
    """rotation taking z-hat to v-hat: Rz(phi) Ry(theta)"""
    r = mp.sqrt(sum(c * c for c in v))
    th = mp.acos(max(-1, min(1, v[2] / r))); ph = mp.atan2(v[1], v[0])
    ct, st, cp, spp = mp.cos(th), mp.sin(th), mp.cos(ph), mp.sin(ph)
    Ry = [[ct, 0, st], [0, 1, 0], [-st, 0, ct]]
    Rz = [[cp, -spp, 0], [spp, cp, 0], [0, 0, 1]]
    return [[sum(Rz[a][c] * Ry[c][b] for c in range(3)) for b in range(3)] for a in range(3)]
def mm(A, B): return [[sum(A[a][c] * B[c][b] for c in range(3)) for b in range(3)] for a in range(3)]
def tr(A): return [[A[b][a] for b in range(3)] for a in range(3)]
def mv(R, v): return [sum(R[a][b] * v[b] for b in range(3)) for a in range(3)]

def leg_c(e10, R):
    """GDK1 basis: rotate the mode vectors (N_i, p_i) of a C5 polarisation by R"""
    e = list(e10)
    for trip in ((1, 2, 3), (7, 8, 9)):
        nv = mv(R, [e[i] for i in trip])
        for a, i in enumerate(trip): e[i] = nv[a]
    return e
def leg_u_mode(e10, R):
    """GKV1 basis (14): mode fields from a C5 polarisation, vectors rotated by R; no graviton components"""
    e = leg_c(e10, R)
    return [e[0], e[1], e[2], e[3], e[4], e[7], e[8], e[9]] + [mp.mpc(0)] * 6
def leg_u_grav(eta, kind, kv, W):
    """GKV1 basis: graviton of momentum kv, H = c R eps R^T (A1 s2); K0c bookkeeping"""
    kk = mp.sqrt(sum(c * c for c in kv))
    e10 = pol_z(eta, kind, kk, W)
    c = e10[5] if kind == "Tp" else e10[6]
    if kind == "Tp":
        eps = [[1, 0, 0], [0, -1, 0], [0, 0, 0]]
        if MUTG == "M3": eps = [[0, 0, 0], [0, 0, 0], [0, 0, 1]]      # longitudinal n n (A1 s7)
    else:
        eps = [[0, 1, 0], [1, 0, 0], [0, 0, 0]]
    R = Rto(kv)
    H = mm(mm(R, [[mp.mpf(x_) for x_ in r_] for r_ in eps]), tr(R))
    nh = [x_ / kk for x_ in kv]
    K0C["max_trans"] = max(K0C["max_trans"], max(abs(sum(nh[i] * H[i][j] for i in range(3))) for j in range(3)))
    K0C["max_trace"] = max(K0C["max_trace"], abs(H[0][0] + H[1][1] + H[2][2]))
    return [mp.mpc(0)] * 8 + [c * H[0][0], c * H[0][1], c * H[0][2], c * H[1][1], c * H[1][2], c * H[2][2]]

def amplitude(cv, legs):
    """legs: (e, kvec, w, incoming); sum over monomials and the 6 leg assignments"""
    facs = []
    for e, kv, W, inc in legs:
        sg = 1 if inc else -1
        ee = e if inc else [mp.conj(x_) for x_ in e]
        facs.append((ee, -1j * sg * W, [1j * sg * kv[0], 1j * sg * kv[1], 1j * sg * kv[2]]))
    cache = {}
    def fv(li, sl):
        key = (li, sl)
        if key not in cache:
            fi, nt, nx, ny, nz = sl
            ee, dt, dk = facs[li]
            v = ee[fi]
            if v != 0: v = v * dt ** nt * dk[0] ** nx * dk[1] ** ny * dk[2] ** nz
            cache[key] = v
        return cache[key]
    tot = mp.mpc(0)
    for c, m in cv:
        sl = [tuple(s_) for s_ in m]
        acc = mp.mpc(0)
        for perm in itertools.permutations(range(3)):
            a = fv(perm[0], sl[0])
            if a == 0: continue
            b = fv(perm[1], sl[1])
            if b == 0: continue
            acc += a * b * fv(perm[2], sl[2])
        tot += c * acc
    return tot

# ------------------------------------------------------------------ summed |M|^2 in three frames
def sumM2_U(eta, which, spec, mom):
    """GKV1 basis; every leg built at its own direction. spec: {'X','Y','Z'} species; mom: momenta (X incoming)"""
    Mods = eft_modes(eta); cv = cvals(which, eta)
    legs = {}
    for lb in ("X", "Y", "Z"):
        kv = mom[lb]; kk = mp.sqrt(sum(c * c for c in kv)); W = Mods[spec[lb]].w(kk)
        if spec[lb] == "T":
            legs[lb] = [(leg_u_grav(eta, pk_, kv, W), kv, W, lb == "X") for pk_ in POLS["T"]]
        else:
            R = Rto(kv)
            legs[lb] = [(leg_u_mode(pol_z(eta, pk_, kk, W), R), kv, W, lb == "X") for pk_ in POLS[spec[lb]]]
    tot = mp.mpf(0)
    for a in legs["X"]:
        for b in legs["Y"]:
            for c in legs["Z"]:
                tot += abs(amplitude(cv, [a, b, c])) ** 2
    return tot / len(legs["X"])

def sumM2_C(eta, spec, mom):
    """GDK1 basis and frame: the (single) graviton along z; mode legs rotated about y (GDK1 route C)"""
    Mods = eft_modes(eta); cv = cvals("C", eta)
    gl = [lb for lb in ("X", "Y", "Z") if spec[lb] == "T"][0]
    R0 = tr(Rto(mom[gl]))                                        # takes the graviton direction to z
    mom = {lb: mv(R0, mom[lb]) for lb in mom}
    legs = {}
    for lb in ("X", "Y", "Z"):
        kv = mom[lb]; kk = mp.sqrt(sum(c * c for c in kv)); W = Mods[spec[lb]].w(kk)
        R = Rto(kv) if spec[lb] != "T" else None
        legs[lb] = [((pol_z(eta, pk_, kk, W) if R is None else leg_c(pol_z(eta, pk_, kk, W), R)), kv, W, lb == "X")
                    for pk_ in POLS[spec[lb]]]
    tot = mp.mpf(0)
    for a in legs["X"]:
        for b in legs["Y"]:
            for c in legs["Z"]:
                tot += abs(amplitude(cv, [a, b, c])) ** 2
    return tot / len(legs["X"])

# ------------------------------------------------------------------ rates
def kin_emit(X, Y, k, q):
    """X(k) along z -> Y(k') + T(q): returns (k', cos theta) or None"""
    WY = X.w(k) - q
    if WY < Y.wmin(): return None
    kp, uniq = unique_k(Y, WY)
    if kp is None: return None
    c = (k * k + q * q - kp * kp) / (2 * k * q)
    if abs(c) >= 1: return None
    return kp, c
def moms_emit(k, q, c):
    s = mp.sqrt(1 - c * c)
    qv = [q * s, mp.mpf(0), q * c]
    return {"X": [mp.mpf(0), mp.mpf(0), k], "Y": [-q * s, mp.mpf(0), k - q * c], "Z": qv}

def rate_U(eta, Xs, Ys, k):
    """route U' (A1 s3): X(k) -> Y + T in Moore-Nelson form; returns (dN/dt, dE/dt)"""
    M = eft_modes(eta); X, Y, T = M[Xs], M[Ys], M["T"]
    qc = X.w(k)
    spec = {"X": Xs, "Y": Ys, "Z": "T"}
    def f(q, energy):
        r_ = kin_emit(X, Y, k, q)
        if r_ is None: return mp.mpf(0)
        kp, c = r_
        m2 = sumM2_U(eta, "U", spec, moms_emit(k, q, c))
        v = m2 / (4 * k) * (q / T.w(q)) * kp / (Y.wp(kp) * Y.w(kp))
        return v * T.w(q) if energy else v
    ivs = open_set(lambda q: mp.mpf(0) if kin_emit(X, Y, k, q) is None else mp.mpf(1), qscan(qc))
    if not ivs: return mp.mpf(0), mp.mpf(0)
    pre = G_L / X.w(k)
    N_ = sum(mp.quad(lambda q: f(q, False), [a, b], maxdegree=4) for a, b in ivs)
    E_ = sum(mp.quad(lambda q: f(q, True), [a, b], maxdegree=4) for a, b in ivs)
    return pre * N_, pre * E_

def rate_golden(eta, which, Xs, Ys, Zs, k):
    """golden rule (GDK1 rate_C assembly): X(k) along z -> Y(k1) + Z(k2), integrated over k1.
    which = 'C' (GDK1 vertex, graviton along z), 'U' (U' vertex), '2' (two-graviton vertex)"""
    M = eft_modes(eta)
    if which == "C" and Zs == "T" and Ys != "T": Ys, Zs = Zs, Ys
    DX, DY, DZ = M[Xs], M[Ys], M[Zs]
    WX = DX.w(k)
    s = DY.kinv(WX - DZ.wmin()) if WX - DZ.wmin() >= DY.wmin() else []
    if not s: return mp.mpf(0)
    spec = {"X": Xs, "Y": Ys, "Z": Zs}
    def kin(k1):
        W2 = WX - DY.w(k1)
        if W2 < DZ.wmin() or k1 == 0: return None
        k2, uniq = unique_k(DZ, W2)
        if k2 is None: return None
        c = (k * k + k1 * k1 - k2 * k2) / (2 * k * k1)
        if abs(c) >= 1: return None
        return k2, c
    def f(k1):
        r_ = kin(k1)
        if r_ is None: return mp.mpf(0)
        k2, c = r_
        sn = mp.sqrt(1 - c * c)
        mom = {"X": [mp.mpf(0), mp.mpf(0), k], "Y": [k1 * sn, mp.mpf(0), k1 * c], "Z": [-k1 * sn, mp.mpf(0), k - k1 * c]}
        m2 = sumM2_C(eta, spec, mom) if which == "C" else sumM2_U(eta, which, spec, mom)
        return k1 * k2 * m2 / (16 * mp.pi * WX * DY.w(k1) * DZ.w(k2) * DZ.wp(k2) * k)
    ivs = open_set(lambda k1: mp.mpf(0) if kin(k1) is None else mp.mpf(1), qscan(max(s)))
    sym = mp.mpf(1) / 2 if Ys == Zs else 1
    return 4 * mp.pi * G_L * sym * sum(mp.quad(f, [a, b], maxdegree=4) for a, b in ivs)

def rate_cross_U(eta, Ys, Zs, q):
    """route U' crossing (A1 s3): T(q) along z -> Y(k1) + Z(k2); GDK1's crossing assembly with
    V^2 k1^4 sin^4 -> Sigma|M'|^2 / 4"""
    M = eft_modes(eta); T, DY, DZ = M["T"], M[Ys], M[Zs]
    WT = T.w(q)
    s = DY.kinv(WT - DZ.wmin()) if WT - DZ.wmin() >= DY.wmin() else []
    if not s: return mp.mpf(0)
    spec = {"X": "T", "Y": Ys, "Z": Zs}
    def kin(k1):
        W2 = WT - DY.w(k1)
        if W2 < DZ.wmin() or k1 == 0: return None
        k2, uniq = unique_k(DZ, W2)
        if k2 is None: return None
        c = (q * q + k1 * k1 - k2 * k2) / (2 * q * k1)
        if abs(c) >= 1: return None
        return k2, c
    def f(k1):
        r_ = kin(k1)
        if r_ is None: return mp.mpf(0)
        k2, c = r_
        sn = mp.sqrt(1 - c * c)
        mom = {"X": [mp.mpf(0), mp.mpf(0), q], "Y": [k1 * sn, mp.mpf(0), k1 * c], "Z": [-k1 * sn, mp.mpf(0), q - k1 * c]}
        m2 = sumM2_U(eta, "U", spec, mom)
        w1, w2, wp2 = DY.w(k1), DZ.w(k2), DZ.wp(k2)
        if w1 == 0 or w2 == 0 or wp2 == 0: return mp.mpf(0)
        return (m2 / 4) * k1 * k2 / (4 * WT * q * w1 * w2 * wp2)
    ivs = open_set(lambda k1: mp.mpf(0) if kin(k1) is None else mp.mpf(1), qscan(max(s)))
    return G_L * sum(mp.quad(f, [a, b], maxdegree=4) for a, b in ivs)

def graded(eta, ch, k):
    """Gamma for the K3/K4 cell: one-graviton emission by U' (max of dN/dt, dE/dt / w), crossing by U',
    two-graviton channels by the tau^2 vertex (golden rule)"""
    X, Y, Z = ch
    W = eft_modes(eta)[X].w(k)
    nT = [Y, Z].count("T") + (X == "T")
    if nT >= 2:
        return rate_golden(eta, "2", X, Y, Z, k) / W
    if X == "T":
        return rate_cross_U(eta, Y, Z, k) / W
    Ym = Y if Z == "T" else Z
    N_, E_ = rate_U(eta, X, Ym, k)
    return max(N_, E_ / W) / W

def pool_map(f, tasks, chunks=1):
    with mpr.get_context("fork").Pool(NPROC) as pool:
        return pool.map(f, tasks, chunksize=chunks)
def w_task(task):
    kind = task[0]
    try:
        if kind == "graded":
            _, eta, ch, k = task; r = graded(eta, ch, k)
        elif kind == "U":
            _, eta, X, Y, k = task; r = rate_U(eta, X, Y, k)
        elif kind == "C":
            _, eta, X, Y, Z, k = task; r = rate_golden(eta, "C", X, Y, Z, k)
        elif kind == "open":
            _, eta, ch, ki = task; M = eft_modes(eta); r = is_open(M[ch[0]], M[ch[1]], M[ch[2]], KEFT[ki])
        elif kind == "graded160":
            _, eta, ch, k = task
            with mp.workdps(160): r = graded(eta, ch, k)
        return task, r, dict(K0C)
    except Exception as e:                                       # noqa
        return task, f"error {type(e).__name__}: {e}", dict(K0C)
def merge_k0c(outs):
    for _, _, kc in outs:
        for k_ in K0C: K0C[k_] = max(K0C[k_], kc[k_])

# ================================================================== K0 controls
# K0a: the U' engine with the minimal vertex, Moore-Nelson eq. (6)
def rate_U_minimal(X, Y, T, k, Gn):
    qc = X.w(k)
    def kinm(q):
        WY = X.w(k) - T.w(q)
        if WY < Y.wmin(): return None
        kp, u_ = unique_k(Y, WY)
        if kp is None: return None
        c = (k * k + q * q - kp * kp) / (2 * k * q)
        return None if abs(c) >= 1 else (kp, c)
    def f(q):
        r_ = kinm(q)
        if r_ is None: return mp.mpf(0)
        kp, c = r_
        m2 = 4 * k ** 4 * ((X.Fp(k) + Y.Fp(kp)) / 2) ** 2 * (1 - c * c) ** 2
        return m2 / (4 * k) * (q / T.w(q)) * kp / (Y.wp(kp) * Y.w(kp)) * T.w(q)
    ivs = open_set(lambda q: mp.mpf(0) if kinm(q) is None else mp.mpf(1), qscan(qc * 2))
    return Gn / X.w(k) * sum(mp.quad(f, [a, b]) for a, b in ivs)
n_ = 1 + mp.mpf("1e-3")
k0a = rate_U_minimal(Lin(1), Lin(1), SlowT(n_), mp.mpf(1), mp.mpf(1)) / ((n_ - 1) ** 2 / 3)
K0a_ok = abs(k0a - 1) < mp.mpf("0.01")
check("K0a", K0a_ok, f"U' engine, minimal vertex: dE/dt / (G p^4 (n-1)^2/3) = {ns_(k0a, 8)} at n-1 = 1e-3",
      "Moore-Nelson eq. (6) within 1%")
check("K0v", pk_v["K0v_pass"], "gkv1_vertex: order-2 part (H = TT along z) equals C5 Mloc (flat)", "all 100 entries")

# K0b: amplitude-level rotation control at the candidate, kL* = 1e3
def kin_window(eta, Xs, Ys, k):
    M = eft_modes(eta)
    ivs = open_set(lambda q: mp.mpf(0) if kin_emit(M[Xs], M[Ys], k, q) is None else mp.mpf(1), qscan(M[Xs].w(k)))
    return ivs
def rotate_all(mom, R): return {lb: mv(R, v) for lb, v in mom.items()}
k0b_rows, k0b_max = [], mp.mpf(0)
if MUTG in (None, "M1", "M3"):
    DIRS = [(mp.mpf("0.7"), mp.mpf("0.3")), (mp.mpf("1.9"), mp.mpf("2.1")), (mp.mpf("2.8"), mp.mpf("4.0"))]
    for Xs, Ys in (("S", "S"), ("V", "V")):
        kk = mp.mpf(1000)
        ivs = kin_window(CAND, Xs, Ys, kk)
        a, b = ivs[0][0], ivs[-1][1]
        M = eft_modes(CAND)
        for fr in (mp.mpf("0.1"), mp.mpf("0.3"), mp.mpf("0.6")):
            q = a + fr * (b - a)
            r_ = kin_emit(M[Xs], M[Ys], kk, q)
            if r_ is None: continue
            kp, c = r_
            mom = moms_emit(kk, q, c)
            spec = {"X": Xs, "Y": Ys, "Z": "T"}
            ref = sumM2_C(CAND, spec, mom)
            R0 = tr(Rto(mom["Z"]))                                   # graviton to z
            momz = rotate_all(mom, R0)
            for th, ph in DIRS:
                nh = [mp.sin(th) * mp.cos(ph), mp.sin(th) * mp.sin(ph), mp.cos(th)]
                Rn = Rto(nh)
                val = sumM2_U(CAND, "U", spec, rotate_all(momz, Rn))
                rel = abs(val / ref - 1)
                k0b_max = max(k0b_max, rel)
                k0b_rows.append((f"{Xs}->{Ys}+T", ns_(fr, 2), ns_(th, 2), ns_(ph, 2), ns_(ref, 6), ns_(rel, 3)))
    K0b_ok = k0b_max <= mp.mpf("1e-20")
    res["K0b"] = k0b_rows
    check("K0b", K0b_ok, f"max relative difference U' (graviton along 3 off-axis directions) vs GDK1 route C "
          f"(graviton along z), Sigma|M|^2 at 6 points: {ns_(k0b_max, 3)}", "<= 1e-20")
else:
    K0b_ok = True

def k0c_check():
    ok = K0C["max_trans"] <= mp.mpf("1e-40") and K0C["max_trace"] <= mp.mpf("1e-40") and K0C["max_krein"] <= mp.mpf("1e-40")
    return ok, (f"max |k_i eps_ij| {ns_(K0C['max_trans'], 3)}, max |eps_ii| {ns_(K0C['max_trace'], 3)}, "
                f"max Krein deviation {ns_(K0C['max_krein'], 3)}")
if MUTG == "M3":
    # one longitudinal polarisation leg is enough: evaluate the K0b graviton legs only
    ok, val = k0c_check()
    check("K0c", ok, val + " (K0b graviton legs)", "each <= 1e-40")
    res["checks"] = checks
    open(OUTG, "w").write("\n".join(lines) + "\n"); json.dump(res, open(JSONG, "w"), indent=1, default=str)
    log(f"done in {time.time() - T0G:.0f} s; exit {0 if ok else 1}"); open(OUTG, "w").write("\n".join(lines) + "\n")
    sys.exit(0 if ok else 1)

# ================================================================== K1: Weinberg's soft limit
K1_ok, k1_rows = True, []
m1_bite = False
if MUTG in (None, "M1"):
    for Xs in ("S", "V"):
        M = eft_modes(CAND); X = M[Xs]
        for p in (3, 4, 5):
            kk = mp.mpf(10) ** p
            om, vg = X.w(kk), X.wp(kk)
            for qq in (mp.mpf("1e-6"), mp.mpf("1e-8"), mp.mpf("1e-10")):
                q = qq * kk
                r_ = kin_emit(X, X, kk, q)
                if r_ is None:
                    k1_rows.append((Xs, p, ns_(qq, 2), "closed")); K1_ok = False; continue
                kp, c = r_
                mom = moms_emit(kk, q, c); spec = {"X": Xs, "Y": Xs, "Z": "T"}
                tgt = 4 * om ** 4 * vg ** 4 * (1 - c * c) ** 2
                RU = sumM2_U(CAND, "U", spec, mom) / tgt
                RC = sumM2_C(CAND, spec, mom) / tgt if MUTG is None else mp.nan
                alt = (vg / (om / kk)) ** 2                             # A1 s5's information quantity, as written
                Rkv = RU * (om / kk * vg) ** 2                          # vs eps_ij k^i v^j: 4 w^2 k^2 v_g^2 sin^4 (info)
                ok_ = abs(RU - 1) <= mp.mpf("0.01") and (MUTG is not None or abs(RC - 1) <= mp.mpf("0.01"))
                if not ok_: K1_ok = False
                if MUTG == "M1" and qq == mp.mpf("1e-8") and not (mp.mpf("0.5") <= RU <= 2): m1_bite = True
                k1_rows.append((f"{Xs}->{Xs}+T", f"1e{p}", ns_(qq, 2), ns_(RU, 8), ns_(RC, 8), ns_(alt, 8), ns_(Rkv, 10)))
                log(f"  K1 {Xs}->{Xs}+T kL*=1e{p} q/k={ns_(qq, 2)}: R_U'={ns_(RU, 8)} R_C={ns_(RC, 8)} "
                    f"(v_g/v_ph)^2={ns_(alt, 8)}; info R_kv (target 4 w^2 k^2 v_g^2 sin^4)={ns_(Rkv, 10)}")
    res["K1"] = k1_rows
    check("K1", K1_ok, f"R = Sigma|M|^2 / (4 w^4 v_g^4 sin^4 theta), both routes, 18 points: "
          f"U' in [{ns_(min(mp.mpf(r_[3]) for r_ in k1_rows), 6)}, {ns_(max(mp.mpf(r_[3]) for r_ in k1_rows), 6)}]"
          + ("" if MUTG else f"; C in [{ns_(min(mp.mpf(r_[4]) for r_ in k1_rows), 6)}, "
             f"{ns_(max(mp.mpf(r_[4]) for r_ in k1_rows), 6)}]"), "|R - 1| <= 0.01")
if MUTG == "M1":
    log(f"M1 (mode-leg lapse/shift monomials dropped from U'): bite (R_U' outside [0.5, 2] at q/k = 1e-8): {m1_bite}")
    res["M1_bite"] = m1_bite; res["checks"] = checks
    json.dump(res, open(JSONG, "w"), indent=1, default=str)
    log(f"done in {time.time() - T0G:.0f} s; exit {1 if m1_bite else 0}"); open(OUTG, "w").write("\n".join(lines) + "\n")
    sys.exit(1 if m1_bite else 0)

# ================================================================== K3 / K4 selection (A1 s6)
CH_K3 = [("S", "T", "T"), ("V", "T", "T"), ("T", "S", "T"), ("T", "V", "T")]
CH_K4 = [("S", "S", "T"), ("V", "V", "T"), ("S", "V", "T"), ("V", "S", "T"), ("T", "S", "S"), ("T", "S", "V"),
         ("T", "V", "V")]
log(f"open tables on EFT y = 0  [{time.time() - T0G:.0f} s]")
otasks = [("open", e_, ch, i) for e_ in ETAS for ch in CH_K3 + CH_K4 for i in range(len(KEFT))]
oout = pool_map(w_task, otasks, 16)
OPEN = {}
for (kd, e_, ch, i), r, _ in oout:
    if r is True: OPEN.setdefault((str(e_), ch), []).append(i)
def select(e_, ch):
    op = sorted(OPEN.get((str(e_), ch), []))
    if not op: return []
    sel = sorted(set(op[int(round(j * (len(op) - 1) / 11))] for j in range(12))) if len(op) > 12 else op
    if op[-1] not in sel: sel.append(op[-1])
    return sel
res["open_ranges"] = {f"{ns_(mp.mpf(e_), 3)} {lab(*ch)}": [ns_(KEFT[min(v)], 3), ns_(KEFT[max(v)], 3)]
                      for (e_, ch), v in OPEN.items()}
log(f"  open (eta, channel) pairs: {len(OPEN)}")

if MUTG == "M2":
    gt = [("graded", e_, ch, KEFT[sorted(OPEN[(str(e_), ch)])[-1]]) for e_ in ETAS for ch in CH_K4
          if (str(e_), ch) in OPEN]
    out = pool_map(w_task, gt)
    worst = max((r for _, r, _ in out if not isinstance(r, str)), default=mp.mpf(0))
    nf = sum(1 for _, r, _ in out if not isinstance(r, str) and r >= THR)
    ok = nf == 0
    check("K4", ok, f"top open point per channel and eta: {nf} of {len(out)} cells with Gamma/omega >= 1e-3; worst "
          f"{ns_(worst, 4)}", "Gamma/omega < 1e-3")
    res["checks"] = checks; json.dump(res, open(JSONG, "w"), indent=1, default=str)
    log(f"done in {time.time() - T0G:.0f} s; exit {0 if ok else 1}"); open(OUTG, "w").write("\n".join(lines) + "\n")
    sys.exit(0 if ok else 1)

# ================================================================== K2 + K3 + K4 (one pool)
K2pts = [(e_, X, Y, mp.mpf(10) ** p) for e_ in (CAND, mp.mpf("0.5")) for X, Y in
         (("S", "S"), ("V", "V"), ("S", "V"), ("V", "S")) for p in (3, 4, 5)]
tasks = [("U", e_, X, Y, kk) for e_, X, Y, kk in K2pts] + [("C", e_, X, Y, "T", kk) for e_, X, Y, kk in K2pts]
for e_ in ETAS:
    for ch in CH_K3 + CH_K4:
        for i in select(e_, ch): tasks.append(("graded", e_, ch, KEFT[i]))
top = [("graded160", CAND, ch, KEFT[select(CAND, ch)[-1]]) for ch in CH_K4 if select(CAND, ch)]
log(f"rates: {len(tasks)} tasks + {len(top)} dps-160 repeats  [{time.time() - T0G:.0f} s]")
out = pool_map(w_task, tasks + top)
merge_k0c(out)
R = {t_: r for t_, r, _ in out}
cpu_num = cpu_all()

# K2
k2_rows, K2_ok = [], True
for e_, X, Y, kk in K2pts:
    u, c = R[("U", e_, X, Y, kk)], R[("C", e_, X, Y, "T", kk)]
    row = {"eta": ns_(e_, 3), "channel": f"{X}->{Y}+T", "kL": ns_(kk, 3)}
    if isinstance(u, str) or isinstance(c, str):
        row["NE"] = str(u if isinstance(u, str) else c)
        if e_ == CAND: K2_ok = False
    else:
        gu = u[0]
        row.update({"G_U'": ns_(gu, 6), "G_C": ns_(c, 6)})
        if gu > 0:
            row["ratio_U'_over_C"] = ns_(gu / c, 6) if c > 0 else "inf"
            if e_ == CAND and not (c > 0 and mp.mpf(1) / 3 <= gu / c <= 3): K2_ok = False
        elif e_ == CAND: K2_ok = False
    k2_rows.append(row)
    gu_s, rt_s = row.get("G_U'", "-"), row.get("ratio_U'_over_C", row.get("NE", "-"))
    log(f"  K2 eta={row['eta']} {row['channel']} kL*={row['kL']}: G_U'={gu_s} G_C={row.get('G_C', '-')} ratio={rt_s}")
res["K2"] = k2_rows
cand_r = [r_.get("ratio_U'_over_C", "NE") for r_ in k2_rows if r_["eta"] == ns_(CAND, 3)]
check("K2", K2_ok, f"candidate ratios U'/C (a),(c) at kL* = 1e3, 1e4, 1e5: {cand_r}", "each in [1/3, 3]")

# K3, K4
def grade(chs):
    cells, ne, worst, nf = [], [], None, 0
    for t_, r in R.items():
        if t_[0] != "graded" or t_[2] not in chs: continue
        _, e_, ch, kk = t_
        if isinstance(r, str):
            ne.append((ns_(e_, 3), lab(*ch), ns_(kk, 4), r)); continue
        cells.append((ns_(e_, 3), lab(*ch), ns_(kk, 4), r))
        if r >= THR: nf += 1
        if worst is None or r > worst[3]: worst = cells[-1]
    return cells, ne, worst, nf
c3, ne3, w3, nf3 = grade(CH_K3)
c4, ne4, w4, nf4 = grade(CH_K4)
fam = {}
for e_, ch, kk, r in c3 + c4:
    if ch not in fam or r > fam[ch][2]: fam[ch] = (e_, kk, r)
res["max_by_channel"] = {ch: [v[0], v[1], ns_(v[2], 4)] for ch, v in fam.items()}
for ch, v in sorted(fam.items()): log(f"  max {ch}: Gamma/omega = {ns_(v[2], 4)} at eta {v[0]} kL* {v[1]}")
K3_ok = nf3 == 0 and not ne3 and len(c3) > 0
K4_ok = nf4 == 0 and not ne4 and len(c4) > 0
check("K3", K3_ok, f"two-graviton channels: {len(c3)} cells, {nf3} with Gamma/omega >= 1e-3, {len(ne3)} errors; worst "
      f"{(w3[1], w3[0], w3[2], ns_(w3[3], 4)) if w3 else '-'}", "Gamma/omega < 1e-3 on every graded cell")
check("K4", K4_ok, f"U' re-grade, EFT y = 0: {len(c4)} cells, {nf4} with Gamma/omega >= 1e-3, {len(ne4)} errors; worst "
      f"{(w4[1], w4[0], w4[2], ns_(w4[3], 4)) if w4 else '-'}; surrogate and z = 3 NOT EVALUABLE for U' (A1 s6; "
      f"GDK1 route U info: 3.5e-17 and 1.2e-27)", "Gamma/omega < 1e-3 on every graded EFT y = 0 cell")
res["K3_errors"], res["K4_errors"] = ne3, ne4
# T -> S + T lifetimes (information)
lt = {}
for e_, ch, kk, r in c3:
    if ch == "T->S+T" and e_ == ns_(CAND, 3): lt[kk] = r
res["T->S+T_candidate"] = {kk: ns_(v, 4) for kk, v in sorted(lt.items(), key=lambda a: mp.mpf(a[0]))}
rep = []
for t_ in top:
    a_, b_ = R.get(("graded",) + t_[1:]), R.get(t_)
    if not isinstance(a_, str) and not isinstance(b_, str) and a_:
        rep.append((lab(*t_[2]), ns_(t_[3], 4), ns_(abs(b_ / a_ - 1), 3)))
res["dps160_rel_change"] = rep
log(f"  dps 160 repeats (rel change): {rep}")
ok, val = k0c_check()
check("K0c", ok, val + " (all graviton legs built)", "each <= 1e-40")
K0_ok = K0a_ok and pk_v["K0v_pass"] and K0b_ok and ok
budget_ok = cpu_num <= BUDGET_NUM_S
log(f"numeric cpu (incl. workers) {cpu_num:.0f} s  [budget 12 CPU-hours: {'within' if budget_ok else 'EXCEEDED'}]")

# ================================================================== word
if not K0_ok or not budget_ok:
    word = "NOT EVALUABLE (" + ("a K0 control failed" if not K0_ok else "numeric budget exceeded") + ")"
elif not (K3_ok and K4_ok):
    word = "GKV1-HARMFUL" if (nf3 or nf4) else "NOT EVALUABLE (K3/K4 cells errored)"
elif K1_ok and K2_ok:
    word = "GKV1-BENIGN"
else:
    word = "GKV1-ROUTES-DISAGREE (" + ", ".join(n_ for n_, o in (("K1", K1_ok), ("K2", K2_ok)) if not o) + " failed)"
log(f"WORD: {word}")
res["word"] = word; res["checks"] = checks; res["cpu_numeric_s"] = cpu_num
json.dump(res, open(JSONG, "w"), indent=1, default=str)
log(f"done in {time.time() - T0G:.0f} s; exit 0")
open(OUTG, "w").write("\n".join(lines) + "\n")
