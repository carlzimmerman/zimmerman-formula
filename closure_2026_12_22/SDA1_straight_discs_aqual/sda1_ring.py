"""SDA1 step 1: SYN15's ring program with only the curve mu changed. python3 -B sda1_ring.py table <law> <h> -> ring_<law>_<h>.npz ; check -> known answers. Reads no measured warp.
Units R_d, a0; q = G M_b/(a0 R_d^2). Mesh, rings, projection and the balance S z = (E - m) g are SYN15's (imported, not copied)."""
from sda1_laws import *
HERE = os.path.dirname(os.path.abspath(__file__)); S15 = os.path.join(os.path.dirname(os.path.dirname(HERE)), "closure_2026_12_21", "SYN_joins_and_outside_equations", "SYN15_law_alone_bends"); sys.path.insert(0, S15)
import syn15_ring as r15
CUR = {"law": LAW["simple"], "fell": True}
def coeff(M, phi, law, deriv):
    l = CUR["law"]
    def A(q):
        a, b = M.grad(phi, q); g = np.sqrt(a * a + b * b) + 1e-14
        if not law: o = np.ones_like(g); return o, 0 * g, o
        mu = l.mu(g)
        if not deriv: return mu, 0 * g, mu
        L = l.L(g); return mu * (1 + L * a * a / g ** 2), mu * L * a * b / g ** 2, mu * (1 + L * b * b / g ** 2)
    return A
def background(M, rho, q, law=True, eout=0.0, tol=1e-10):
    b = -4 * math.pi * q * M.load(lambda p: rho(p["R"], p["z"])); v = math.sqrt(q) * np.log(M.rn / M.rn[-1, 0]).ravel(); l = CUR["law"]
    if not law: return r15.solve(M.mat(coeff(M, v, False, False)), b, M.outer, -q / M.rn[-1])
    en = lambda f: sum((p["w"] * l.e(np.sqrt(sum(c * c for c in M.grad(f, p))))).sum() for p in M.Q) - b @ f; e0 = en(v)
    for it in range(60):
        K = M.mat(coeff(M, v, True, False)); d = r15.solve(M.mat(coeff(M, v, True, True)), b - K @ v, M.outer, 0.0); t = 1.0
        while (e1 := en(v + t * d)) > e0 + 1e-10 * abs(e0) and t > 1e-4: t /= 2
        if e1 > e0 + 1e-10 * abs(e0): CUR["fell"] = False
        v = v + t * d; e0 = e1
        if np.abs(d).max() * t < tol * max(np.ptp(v), 1): break
    CUR["it"] = it; return v
r15.coeff, r15.background = coeff, background
def one(M, law, q, h): CUR["law"], CUR["fell"] = LAW[law], True; d = r15.rings(M, q, h); return d, r15.B_of(d)
if __name__ == "__main__":
    import time; t0 = time.time(); M = r15.Mesh(); QG = np.geomspace(0.05, 40, 13); T15 = np.load(S15 + "/ring.npz"); bad = 0
    if sys.argv[1] == "check":
        for q, h in ((QG[2], 0.2), (QG[6], 0.1), (QG[10], 0.3)):
            d, b = one(M, "simple", q, h); ref = T15[f"{h}"][list(np.isclose(QG, q)).index(True), 0]; ok = abs(b / ref - 1) < 0.005 and CUR["fell"]; bad += not ok; print("PASS" if ok else "FAIL", f"simple curve through the new code, q {q:.3f} h {h}: B {b:+.6f}, SYN15 {ref:+.6f}; energy fell at each step {CUR['fell']} [{time.time()-t0:.0f} s]", flush=True)
        sys.exit(bad > 0)
    law, h = sys.argv[2], float(sys.argv[3]); T = []; O = open(os.path.join(HERE, f"ring_{law}_{h}.out"), "w")
    for i, q in enumerate(QG):
        d, b = one(M, law, q, h); sc = np.abs(d["S"]).max(); sym = np.abs(d["S"] - d["S"].T).max() / sc; rig = np.abs(d["S"].sum(1)).max() / sc; ok = sym < 0.05 and rig < 0.03 and CUR["fell"]; bad += not ok; T.append(np.concatenate([[b, d["raw"]], d["m"], d["E"], d["S"].ravel()]))
        s = f"{'PASS' if ok else 'FAIL'} {law} h {h} q {q:7.3f}: B {b:+.5f}, over the simple curve's {b/T15[f'{h}'][i,0]:.3f}; asymmetry {sym:.0e}, rigid shift {rig:.0e}, steps {CUR['it']}, energy fell {CUR['fell']} [{time.time()-t0:.0f} s]"; print(s, flush=True); print(s, file=O, flush=True)
    np.savez(os.path.join(HERE, f"ring_{law}_{h}.npz"), QG=QG, T=np.array(T)); print("ALL PASS" if not bad else f"{bad} FAIL", file=O); sys.exit(bad > 0)
