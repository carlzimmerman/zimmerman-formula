"""SYN12 steps 3 and 4: the bend, w1, the words. python3 -B syn12_bend.py [MUTATE] -> syn12_bend.out / syn12_bend_MUTATE.out (exit 1)
Information only; footings never pooled; kappa = 1/2, 5.41 and L* FITTED."""
from syn12_lib import *
import syn12_disc as sd
from scipy.stats import spearmanr
MUT = "MUTATE" in sys.argv[1:]; O = open(os.path.join(HERE, "syn12_bend" + ("_MUTATE" if MUT else "") + ".out"), "w"); BAD = []
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
def ck(ok, m): P("PASS" if ok else "FAIL", m); BAD.append(0 if ok else 1)
KPC = 1e-3; LOW = 0.55; SCAT, NS = 1.4e-3, 3968
BUD = (np.array([9.5, 10, 10.5, 10.75, 11, 11.3, 11.5]), np.array([35.6, 30.3, 25.1, 29.1, 39.3, 36.0, 27.3]))      # NWT28 counted budget (nwt28_budget.out; RESULT.md 30, 29, 36), unreviewed
BHI = (np.array([10, 10.75, 11.3]), np.array([48.0, 48.0, 74.0]))                                               # its upper 1 sigma edge (RESULT.md step 1)
class Power:
    """the paper's halo: a bare power law with M(<R_e) = share x M_star"""
    def __init__(s, g, Re, m): s.g, s.Re, s.m = g, Re, m
    def pull(s, r): return GM * s.m * (r / s.Re) ** (3 - s.g) / (r * KPC) ** 2
def mcold(Mb, kind):
    if kind == "budget_hi": return (np.interp(math.log10(Mb), *BHI) - 1) * Mb
    return 5.41 * Mb if kind == "fair" else (np.interp(math.log10(Mb), *BUD) - 1) * Mb
RHOC = 3 * H0 ** 2 / (8 * math.pi * G) * MPC ** 3 / MS                                                         # Msun/Mpc^3
class Halo:
    def __init__(s, M, g):
        s.R200 = (M / (4 / 3 * math.pi * 200 * RHOC)) ** (1 / 3) * 1e3; s.c = 10 ** (0.905 - 0.101 * math.log10(h * M / 1e12)); s.rs = s.R200 / s.c; s.g = g; s.x = np.geomspace(1e-5, 1e2, 4000)
        f = s.x ** (3 - g) * (1 + s.x) ** (g - 3); lx = math.log(s.x[1] / s.x[0]); m = np.concatenate([[0], np.cumsum(0.5 * (f[1:] + f[:-1]) * lx)]) + s.x[0] ** (3 - g) / (3 - g); s.m = m / np.interp(s.c, s.x, m) * M
    def M(s, r): return np.exp(np.interp(np.log(np.maximum(r / s.rs, 1e-5)), np.log(s.x), np.log(s.m)))         # r in kpc
    def pull(s, r): return GM * s.M(r) / (r * KPC) ** 2
rr = (np.arange(1200) + 0.5) * 0.01; B1 = sd.basis(rr); Lx = 3 * 1.678; xx = np.linspace(-Lx, Lx, 201); yy = np.linspace(-14, 14, 1401)
RXY = np.sqrt(xx[:, None] ** 2 + yy ** 2); WL = np.exp(-RXY); WL /= WL.sum(1, keepdims=True)
trap = lambda f: float(np.sum(0.5 * (f[1:] + f[:-1]) * np.diff(xx)))
def w1of(zx): return trap(np.abs(xx) * (zx - trap(zx) / (2 * Lx))) / Lx ** 3 * Lx                                 # z in units of L_x here, so w1 = (1/L^3) int |x| z' dx with x, z in the same unit
def w1_len(zx): return trap(np.abs(xx) * (zx - trap(zx) / (2 * Lx))) / Lx ** 3                                    # z and x in R_d
BXY = None
def response(d, halo, stiff, f, project=True):
    """d: disc record; returns w1 and mean offset (kpc) per unit dA [m/s^2] along the disc axis, and ring shifts"""
    global BXY
    nb = sd.NB; Mb, Rd, q = d[:3]; m = d[3:3 + nb]; E = d[3 + nb:3 + 2 * nb]; SN = d[3 + 2 * nb:3 + 2 * nb + nb * nb].reshape(nb, nb); SL = d[3 + 2 * nb + nb * nb:].reshape(nb, nb)
    if BXY is None: BXY = sd.basis(RXY)
    a0Rd = GM * Mb / (Rd * KPC) ** 2 / q                                                                     # = a0 in m/s^2
    nu = halo.pull(rr * Rd) / rr / a0Rd; sg = np.exp(-rr) * rr * 0.01; Hm = np.einsum("ik,jk,k->ij", B1, B1, sg * nu); mt = (B1 * sg).sum(1)
    S = {"law": SN + SL, "newton": SN, "none": 0 * SN}[stiff]; S = 0.5 * (S + S.T); S = S - np.diag(S.sum(1)); z = np.linalg.solve(S + Hm, (E if stiff != "newton" else mt) * f / a0Rd) if stiff != "none" else np.linalg.solve(Hm, mt * f / a0Rd)
    zx = (np.einsum("jxy,xy->xj", BXY, WL) if project else sd.basis(np.abs(xx)).T) @ z; return w1_len(zx), float(mt @ z) * Rd, z * Rd
def maxpull(halo, Rd):
    s = np.geomspace(0.01, 100, 300); sg = np.exp(-rr) * rr * 0.01; return max(float((sg * halo.pull(np.sqrt(rr ** 2 + z * z) * Rd) * z / np.sqrt(rr ** 2 + z * z)).sum()) for z in s)
def load(foot, sc=1.0):
    D = np.load(os.path.join(HERE, f"disc_{foot}.npz")); return [D[f"{sc}_{lm}"] for lm in D["LMS"]]
def table(foot, kind, g, stiff="law", sc=1.0, mult=1.0):
    """per disc mass: lg M_b, w1 and offset per unit dA, largest pull, R_e, all for interpolation"""
    T = []
    for d in load(foot, sc):
        Mb, Rd = d[0], d[1]; Mc = mcold(Mb, kind) * mult; H = Halo(Mc, g); w, o, _ = response(d, H, stiff, Mc / (Mc + Mb)); T.append((math.log10(Mb), w, o, maxpull(H, Rd) * (Mc + Mb) / Mc, Rd * 1.678))
    return np.array(T)
def at(T, lm, j): return np.exp(np.interp(lm, T[:, 0], np.log(np.abs(T[:, j])))) * np.sign(T[0, j])
rng = np.random.default_rng(5); NA = 200
def axes(n): v = rng.normal(size=(n, NA, 3)); return v / np.linalg.norm(v, axis=2, keepdims=True)
def getf(foot, n, N, st="main"): return np.load(os.path.join(HERE, f"field_{foot}_{n}_{N}_{st}.npz"))
def grade(F, T, low=1.0, tkey="t8"):
    dA = F["dA"] * low * (1e-4 if MUT else 1.0); lm = np.log10(F["Mb"]); ax = axes(len(dA)); a = np.einsum("tk,tak->ta", dA, ax); w = a * at(T, lm, 1)[:, None]; t = np.einsum("tk,tak->ta", F[tkey], ax)
    aw = np.abs(w); med = float(np.median(aw)); cl = np.minimum(aw, 5 * med); rms = float(np.sqrt((cl ** 2).mean())); s_ = np.sign(w) * cl; tc = np.clip(t, -5 * np.median(np.abs(t)), 5 * np.median(np.abs(t)))
    pe, sp = float(np.corrcoef(s_.ravel(), tc.ravel())[0, 1]), float(spearmanr(w.ravel(), t.ravel())[0]); r = min(pe, sp); big = np.linalg.norm(dA, axis=1); lost = (big > at(T, lm, 3)) | (np.abs(np.median(np.abs(a), 1) * at(T, lm, 2)) > 3 * at(T, lm, 4))
    return dict(med=med, p16=float(np.percentile(aw, 16)), p84=float(np.percentile(aw, 84)), p99=float(np.percentile(aw, 99)), rms=rms, r=r, pe=pe, sp=sp, sig=math.sqrt(NS) * rms / SCAT * r, lost=float(lost.mean()), off=float(np.median(np.abs(a) * at(T, lm, 2)[:, None])))
def word(q): return "LEAVES ITS HALO" if q["lost"] > 0.5 else "BENT TOO MUCH" if q["med"] > SCAT else "BENT TOO MUCH IF ALIGNED" if q["sig"] >= 5 else "SURVIVES"

P(f"SYN12{' MUTATE (extra pull times 1e-4)' if MUT else ''}. Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled")
P("\n== 0. Controls")
d0 = load("canonical")[2]; H5 = Halo(mcold(d0[0], "budget"), 0.5); H1 = Halo(mcold(d0[0], "budget"), 1.0); Rd = d0[1]
for H, g in ((H5, 0.5), (H1, 1.0)):
    zx = np.abs(xx) ** g; an = g * Lx ** (g - 1) / ((g + 1) * (g + 2)); ck(abs(w1_len(zx) / an - 1) < 0.01, f"w1 of |x|^{g}: {w1_len(zx):.4e}, closed form {an:.4e}")
w, o, z = response(d0, H1, "law", 0.0); ck(w == 0 and o == 0, "equal fall (form B, everything falls alike): w1 = 0, offset 0")
P(f"   cold mass inside R_e over M_star at lg M* 10.2: slope 0.5 {H5.M(1.678*Rd)/10**10.2:.2f}, slope 1 {H1.M(1.678*Rd)/10**10.2:.2f} (paper: 0.09 median)")
for g in (0.5, 1.0):
    for kind in ("budget", "fair"):
        S = []
        for d in load("canonical"):
            H = Halo(mcold(d[0], kind), g); w0 = response(d, H, "none", 1.0, False)[0]; S.append([response(d, H, k, 1.0)[0] / w0 for k in ("none", "newton", "law")])
        S = np.array(S); P(f"   reduction of w1, slope {g}, {kind}: projection alone {np.median(S[:,0]):.2f} (paper about 0.58); with Newton's disc stiffness " + " ".join(f"{v:.2f}" for v in S[:, 1]) + "; with the law's " + " ".join(f"{v:.2f}" for v in S[:, 2]) + " (lg M* 9.2 to 11)")
MSL = np.load(os.path.join(HERE, "disc_canonical.npz"))["LMS"]; S = []
for d, l in zip(load("canonical"), MSL):
    Re = d[1] * 1.678; H = Power(0.5, Re, 0.09 * 10 ** l); an = 0.5 * Lx ** -0.5 / (1.5 * 2.5) * 1.678 ** 0.5 / H.pull(Re); S.append([response(d, H, k, 1.0)[0] / an for k in ("none", "newton", "law")])
S = np.median(S, 0); est = S[1] * 0.58 / S[0]
ck(0.05 <= est <= 0.39, f"the paper's halo (power law 0.5, 0.09 M_star inside R_e), Newton's stiffness: {S[1]:.2f}; its projection and image step give 0.58 where the bare projection here gives {S[0]:.2f}, so like for like {est:.2f} (paper 0.27, range 0.05 to 0.39); the law's stiffness {S[2]:.2f}")
def pick(foot, n, sets, N): F = [getf(foot, n, N, q) for q in sets]; return {k: np.concatenate([f[k] for f in F]) for k in ("dA", "t8", "t2", "Mb")}
# the paper's own model: force on the cold part, DeltaG/G = 1.7e-3 at 8 Mpc, Newton stiffness
T = np.array([(math.log10(d[0]), response(d, Power(0.5, d[1] * 1.678, 0.09 * 10 ** l), "newton", 1.0)[0] * 0.58 / S[0]) for d, l in zip(load("canonical"), MSL)])
for nm, sets in (("lone discs only", ("main",)), ("lone and member discs", ("main", "member")), ("the same and lone discs of 1e9 to 1e10, nearer to the paper's M_r < -17.7", ("main", "member", "small"))):
    F = pick("canonical", 0, sets, 256); ax = axes(len(F["Mb"])); wp = np.abs(np.einsum("tk,tak->ta", F["t8"], ax) * at(T, np.log10(F["Mb"]), 1)[:, None]); p99 = float(np.percentile(wp, 99)) * 1.7e-3
    P(f"   the paper's model, {nm}: field at 8 Mpc range, median {np.median(np.linalg.norm(F['t8'],axis=1)):.1e}, 99 per cent {np.percentile(np.linalg.norm(F['t8'],axis=1),99):.1e} m/s^2; 99th percentile of w1 at 1.7e-3: {p99:.1e}")
    if nm == "lone and member discs": keep = p99
P(f"{'PASS' if 0.5 < keep / 3.2e-4 < 2 else 'MISS'} the paper's model, lone and member discs: {keep:.1e} against its 3.2e-4, ratio {keep/3.2e-4:.2f} (line: factor 2; see RESULT.md)")

P("\n== 1. Extra pull and bend, by case (173 lone discs, 200 random axes each)")
REACH = {0: "no limit", 8: "n = 8", 10: "n = 10"}; RES = {}
for foot in FOOT:
    P(f"\n[{foot}]  halo    slope reach     | median w1 (16 to 84 per cent)      99 per cent | offset kpc  lost | rms clipped  corr   sigma || times {LOW}: median   lost  corr  sigma  word")
    for kind in ("fair", "budget"):
        for g in (0.5, 1.0):
            T = table(foot, kind, g)
            for n in (0, 8, 10):
                F = getf(foot, n, 192); a, b = grade(F, T), grade(F, T, LOW); RES[(foot, kind, g, n)] = (a, b)
                P(f"  {'':10s} {kind:7s} {g:3.1f}  {REACH[n]:9s} | {a['med']:.2e} ({a['p16']:.1e} to {a['p84']:.1e})  {a['p99']:.1e} | {a['off']:.3f}  {a['lost']:.2f} | {a['rms']:.2e}  {a['r']:.2f}  {a['sig']:5.1f} || {b['med']:.2e}  {b['lost']:.2f}  {b['r']:.2f}  {b['sig']:5.1f}  {word(b)}")
P("\n== 2. Words"); W_ = {}
for foot in FOOT:
    ks = [k for k in RES if k[0] == foot]; m = min(ks, key=lambda k: RES[k][1]["med"]); lo = RES[m][1]; surv = [k[1:] for k in ks if word(RES[k][1]) == "SURVIVES"]
    W_[foot] = "LEAVES ITS HALO" if lo["lost"] > 0.5 else "BENT TOO MUCH" if lo["med"] > SCAT else "SURVIVES" if surv else "BENT TOO MUCH IF ALIGNED"
    P(f"[{foot}] {W_[foot]}.  Most favourable case {m[1:]}: median {lo['med']:.2e} against {SCAT}, {lo['sig']:.1f} sigma if aligned.  Cases that survive: {surv if surv else 'none'};  without the lowering: {[k[1:] for k in ks if word(RES[k][0]) == 'SURVIVES'] or 'none'}")

P("\n== 3. Attacks (median w1, sigma if aligned; field not lowered)")
for foot in FOOT:
    f0 = getf(foot, 0, 192); f1 = getf(foot, 10, 192); T = table(foot, "budget", 1.0); T5 = table(foot, "fair", 0.5)
    def L_(nm, F, T, **k): q = grade(F, T, **k); P(f"[{foot}] {nm:62s} {q['med']:.2e}  {q['sig']:6.1f}  corr {q['pe']:.2f} / {q['sp']:.2f}")
    L_("budget, slope 1, no limit", f0, T); L_("   grid 384 instead of 192", getf(foot, 0, 384), T); L_("   2.5 Mpc more scatter in distance", getf(foot, 0, 256, "scatter"), T); L_("   discs of 1e9 to 1e10 Msun", getf(foot, 0, 256, "small"), T); L_("   discs that are group members", getf(foot, 0, 256, "member"), T)
    L_("   template with 2 Mpc range", f0, T, tkey="t2"); L_("budget, slope 1, n = 10", f1, T); L_("   template with 2 Mpc range", f1, T, tkey="t2")
    for s in (0.75, 1.33): L_(f"   n = 10, disc size x {s}", f1, table(foot, "budget", 1.0, sc=s))
    L_("   n = 10, NWT28 budget at its upper 1 sigma edge", f1, table(foot, "budget_hi", 1.0)); L_("   n = 10, halo twice as heavy", f1, table(foot, "budget", 1.0, mult=2.0)); L_("   n = 10, Newton's stiffness", f1, table(foot, "budget", 1.0, "newton")); L_("fair share, slope 0.5, n = 10, Newton's stiffness", f1, table(foot, "fair", 0.5, "newton"))
    big = np.percentile(np.linalg.norm(f0["dA"], axis=1), [50, 99]); P(f"[{foot}] largest halo pull on the whole disc (lg M* 10.2) over the median extra pull: " + ", ".join(f"{k} {g}: {table(foot,k,g)[2,3]/big[0]:.0f}" for k in ("fair", "budget") for g in (0.5, 1.0)))
P("\n== 3b. The paper's sample is not made of lone discs only. All discs of 1e10 to 5e10 Msun, members of groups included (38 per cent), and members alone; field times 0.55 (after the result, no word)")
for foot in FOOT:
    for n in (0, 8, 10):
        for nm, sets in (("all", ("main", "member")), ("members", ("member",)), ("lone 1e9 to 1e10", ("small",))):
            F = pick(foot, n, sets, 256); R_ = []
            for kind, g in (("fair", 1.0), ("budget", 0.5)):
                q = grade(F, table(foot, kind, g), LOW); R_.append(f"{kind} {g}: median {q['med']:.2e}, rms clipped {q['rms']:.2e}, corr {q['r']:.2f}, sigma {q['sig']:.1f}")
            P(f"[{foot}] {REACH[n]:9s} {nm:17s} dA {np.median(np.linalg.norm(F['dA'],axis=1)):.2e} | " + " | ".join(R_))
P("   grid check, canonical members n = 10: median dA " + " / ".join(f"{np.median(np.linalg.norm(getf('canonical',10,N,'member')['dA'],axis=1)):.2e}" for N in (256, 384)) + "; lone n = 10: " + " / ".join(f"{np.median(np.linalg.norm(getf('canonical',10,N)['dA'],axis=1)):.2e}" for N in (128, 192, 384)))
P("\n== 4. A satellite like Fornax at 147 kpc (no word)")
for foot in FOOT:
    a0 = A0[foot]; M1, M2 = 4e7, 7e10; gN = GM * M2 / 0.147 ** 2; ext = 2 / 3 * math.sqrt(GM * a0) / 0.147 * ((M1 + M2) ** 1.5 - M1 ** 1.5 - M2 ** 1.5) / M1 - gN; tp = W(gN / a0) * gN; Mh = 1e9
    P(f"[{foot}] Newton pull of the Milky Way's baryons {gN:.1e}, extra pull on the stars {tp:.1e} (two-body deep form {ext:.1e}) m/s^2; largest pull of a 1e9 Msun cold halo on stars of 0.7 kpc: slope 1 {maxpull(Halo(Mh,1.0),0.4):.1e}, slope 0.5 {maxpull(Halo(Mh,0.5),0.4):.1e}")
CW = " ".join(word(RES[k][1]).replace(" ", "_") for k in sorted(RES)); P("words of the 24 cases, lowered field: " + CW)
if MUT:
    base = open(os.path.join(HERE, "syn12_bend.out")).read(); same = CW in base; P(f"MUTATE: {'NOT caught' if same else 'the words of the cases change, caught'}"); sys.exit(0 if same else 1)
P("controls: " + ("ALL PASS" if not sum(BAD) else f"{sum(BAD)} FAIL")); sys.exit(1 if sum(BAD) else 0)
