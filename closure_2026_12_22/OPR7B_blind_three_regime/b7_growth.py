"""OPR7B gates G2, G3, G4. python3 -B b7_growth.py. No a0 enters: one answer for both footings.
G3: two fluids in ln a, RK4, own right side. Pull of the cold part on itself: arm S mu^2/(mu^2 + k^2); arm B (mu^2 - theta k^2)/(mu^2 + (1 - theta) k^2), k physical. All else gravitates in full. Background, linear power and distances from CAMB; Limber sum with the potential's k^-4; PR4 band powers read as data."""
import json, math; from b7_core import *; import camb
OB, OD, H, NS = 0.0215, 0.11958, 0.65, 0.95; MUE = 8.9e6; ZF = 6.0
P_ = camb.CAMBparams(); P_.set_cosmology(H0=100 * H, ombh2=OB, omch2=OD, mnu=0, nnu=3.046, tau=0.06, TCMB=2.7255); P_.InitPower.set_params(As=2.0e-9, ns=NS); P_.set_for_lmax(2600, lens_potential_accuracy=2); P_.NonLinear = camb.model.NonLinear_none
zg = np.linspace(0.02, 20, 160); kg = np.geomspace(1e-4, 10, 90); P_.set_matter_power(redshifts=sorted(np.r_[0, np.linspace(0.02, 20, 60)], reverse=True), kmax=12.0); RC = camb.get_results(P_); PK = RC.get_matter_power_interpolator(nonlinear=False, hubble_units=False, k_hunit=False, extrap_kmax=12)
lx = np.linspace(math.log(1 / 3500), 0, 4001); HZ = np.array([RC.hubble_parameter(math.exp(-x) - 1) for x in lx]) / 299792.458; lH = np.log(HZ); dlH = np.gradient(lH, lx); H0c = HZ[-1]; ob0, od0 = OB / H ** 2, OD / H ** 2
def hist(muL, zs, w, muE=MUE): return lambda a: np.exp(math.log(muL) + 0.5 * math.log(muE / muL) * (1 - np.tanh((np.log(a) + math.log(1 + zs)) / w)))
def step(muL, zs): return lambda a: np.where(1 / a - 1 < zs, muL, 1e8)
def grow(mu, th, k, zout, y0=None, a0_=1 / 3401., n=6000, zend=0.0):
    """ratio-ready total density; th None: arm S. mu None: dust"""
    t = np.linspace(math.log(a0_), -math.log(1 + zend), n + 1); y = np.zeros((4, len(k))) if y0 is None else y0.copy()
    if y0 is None: y[0] = y[1] = a0_
    def f(x, y):
        a = math.exp(x); E2 = (math.exp(np.interp(x, lx, lH)) / H0c) ** 2; fr = 2 + np.interp(x, lx, dlH); c, b = 1.5 * od0 * a ** -3 / E2, 1.5 * ob0 * a ** -3 / E2; on = a > 1 / 1091.
        if mu is None: g = 1.0
        else: q = (k / (a * float(mu(a)))) ** 2; g = 1 / (1 + q) if th is None else (1 - th * q) / (1 + (1 - th) * q)
        return np.array([y[1], c * g * y[0] + (b * y[2] if on else 0) - fr * y[1], y[3] if on else 0 * y[3], (c * y[0] + b * y[2] - fr * y[3]) if on else 0 * y[3]])
    Y = [y.copy()]
    for i in range(n):
        h = t[i + 1] - t[i]; k1 = f(t[i], y); k2 = f(t[i] + h / 2, y + h / 2 * k1); k3 = f(t[i] + h / 2, y + h / 2 * k2); k4 = f(t[i + 1] - 1e-12, y + h * k3); y = y + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4); Y.append(y.copy())
    Y = np.array(Y); D = (od0 * Y[:, 0] + ob0 * Y[:, 2]) / (od0 + ob0); return np.array([[np.interp(-math.log(1 + z), t, D[:, j]) for z in zout] for j in range(len(k))]), y
KH = 1.0 * H; ks = np.unique(np.r_[kg, KH]); iH = int(np.argmin(abs(ks - KH))); ig = np.array([int(np.argmin(abs(ks - q))) for q in kg])
_, YF = grow(None, None, ks, [ZF], n=5000, zend=ZF); zl = zg[zg <= ZF]; zall = np.r_[0.0, zl]; REF, _ = grow(None, None, ks, zall, YF, 1 / (1 + ZF), 1500)
D_ = os.path.join(REPO, "..", "_external_data", "cmb_lensing_raw", "planck_PR4_lensing", "planckpr4lensing", "data_pr4", "pp_consext8_npipe_smicaed_TiPi_jTP_pre30T_kfilt_rdn0cov_PS1"); LM = 2500
def win(fn):
    w = np.loadtxt(fn, ndmin=2); o = np.zeros(LM + 1); g = (w[:, 0] >= 2) & (w[:, 0] <= LM); o[w[g, 0].astype(int)] = w[g, 1]; return o
bp = np.loadtxt(D_ + "_bandpowers.dat"); CI = np.linalg.inv(np.loadtxt(D_ + "_CMBmarged_cov.dat")); WM = np.array([win(D_ + f"_window/window{b}.dat") + win(D_ + f"_CMBmarged_lens_delta_window/window{b}.dat") for b in range(1, 10)]); FD = np.loadtxt(D_ + "_CMBmarged_lensing_fiducial_correction.dat")[:, 1]; dd = bp[:, 4]
cl = RC.get_lens_potential_cls(LM)[:, 0][: LM + 1]                                              # [L(L+1)]^2 C_L/(2 pi), the band powers' convention
def fit(X):
    u = WM @ X; b = u @ CI @ u; A = (u @ CI @ (dd + FD)) / b; r = A * u - FD - dd; return float(r @ CI @ r), float(A), float(1 / math.sqrt(b))
chi = np.array([RC.comoving_radial_distance(z) for z in zg]); cs = RC.comoving_radial_distance(1089.0); Hz = np.exp(np.interp(-np.log(1 + zg), lx, lH)); PZ = PK.P(zg, kg)
def limber(R):
    """R[k, z] on kg, zg -> C_L ratio; weight ((cs - c)/(c cs))^2 (1+z)^2 / H * P(k)/ (chi^2 k^4), k = (L + 1/2)/chi"""
    Ls = np.arange(2, LM + 1); a = np.zeros(len(Ls)); b = a.copy()
    for j in range(len(zg)):
        k = (Ls + 0.5) / chi[j]; g = (k >= kg[0]) & (k <= kg[-1]); p = np.exp(np.interp(np.log(k[g]), np.log(kg), np.log(PZ[j]))); r = np.interp(np.log(k[g]), np.log(kg), R[:, j]); w = ((cs - chi[j]) / (chi[j] * cs)) ** 2 * (1 + zg[j]) ** 2 / Hz[j] / chi[j] ** 2 / k[g] ** 4; a[g] += w * p * r * r; b[g] += w * p
    S = np.ones(LM + 1); S[2:] = np.where(b > 0, a / np.maximum(b, 1e-300), 1); return S
C0, A_0, SA = fit(cl)
def grade(mu, th):
    D, _ = grow(mu, th, ks, zall, YF, 1 / (1 + ZF), 1500); r = D / REF; R = np.ones((len(kg), len(zg))); R[:, : len(zl)] = r[ig][:, 1:]; c, A, _ = fit(cl * limber(R)); return dict(dchi2=c - C0, amp=A / A_0 - 1, T2=float(r[iH, 0] ** 2))
if __name__ == "__main__":
    O = []; p = lambda s: (O.append(s), print(s, flush=True)); p(f"PR4 shape with CAMB: chi2 {C0:.3f}, amplitude {A_0:.4f}, its error {SA/A_0:.4f} (record, CLASS: 8.571, 1.0210, 0.0241)"); K = grade(step(1.0, 0.5), None); p(f"known answer, step at z 0.5 to 1.00 per Mpc, arm S: T^2 {K['T2']:.4f} (CTS1 0.972), dchi2 {K['dchi2']:.4f} (0.0002), amplitude {100*K['amp']:+.4f} per cent (0.003)"); K2 = grade(step(2 * math.pi / 19.952623, 0.5), None); p(f"   to 0.3149: T^2 {K2['T2']:.4f} (0.942)"); ok = abs(K["T2"] - 0.972) < 0.01 and abs(K["dchi2"]) < 0.05 and abs(K2["T2"] - 0.942) < 0.01; p("KNOWN ANSWER " + ("PASS" if ok else "FAIL")); RES = {}
    z34, aB = 1 / 3401., 2.7255 * 8.617333e-5 / 1e5                                              # a at T = 0.1 MeV from the photon temperature today, no e+e- heating put in
    for zs in (1.0, 1.5, 2.0):
        for w in (0.05, 0.1):
            for mL in (1, 2, 3, 4, 5, 6.3, 8, 10):
                h = hist(mL, zs, w); m34, mB = float(h(z34)), float(h(aB)); zz = np.linspace(2.2, 12, 3000); co = float(np.min(h(1 / (1 + zz)) / (1 + zz))); g = {"S": grade(h, None), **{f"B{t:g}": grade(h, t) for t in (0.5, 0.8, 0.95)}}; ln = lambda q: q["dchi2"] <= 4 and abs(q["amp"]) <= 3 * SA / A_0 and q["T2"] >= 0.835
                r = dict(mu3400=m34, muBBN=mB, G2=dict(canonical=bool(mB >= 8.890e6 and m34 >= 198.25), alt=bool(mB >= 8.889e6 and m34 >= 198.24)), a_mu_min=co, G4="PASS" if co >= 200 else ("FAIL" if float(h(1 / 3.2)) / 3.2 <= 30 else "NOT EVALUABLE"), arms=g, G3={f"{t:g}": bool(ln(g["S"]) and ln(g[f"B{t:g}"])) for t in (0.5, 0.8, 0.95)}); RES[f"{mL:g}|{zs:g}|{w:g}"] = r
                p(f"mu_L {mL:4g} z_s {zs} w {w}: mu(3400) {m34:.3g}, mu(0.1 MeV) {mB:.4g}, smallest a mu from z 2.2 {co:.3g} G4 {r['G4']}; T^2 S {g['S']['T2']:.3f} B " + " ".join(f"{g[f'B{t:g}']['T2']:.3f}" for t in (0.5, 0.8, 0.95)) + f"; dchi2 S {g['S']['dchi2']:.3f} B " + " ".join(f"{g[f'B{t:g}']['dchi2']:.3f}" for t in (0.5, 0.8, 0.95)) + "; amp per cent " + " ".join(f"{100*g[q]['amp']:+.2f}" for q in g) + "; G3 " + " ".join("PASS" if r["G3"][f"{t:g}"] else "FAIL" for t in (0.5, 0.8, 0.95)))
    json.dump(RES, open(HERE + "/b7_growth.json", "w"), indent=0); open(HERE + "/b7_growth.out", "w").write("\n".join(O) + "\n")
