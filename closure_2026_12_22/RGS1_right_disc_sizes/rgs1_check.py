"""RGS1 known answers: with the old size, window and noise classes every lane's own numbers must come back. python3 -B rgs1_check.py <foot> -> rgs1_check_<foot>.out. Lines: SYN14, SYN15 within 0.002; SYN16, CLF1, CLF2 within 0.005."""
from rgs1_lib import *
foot = sys.argv[1]; todo = sys.argv[2].split(",") if len(sys.argv) > 2 else ["syn14", "syn15", "syn15h", "syn16", "syn16b", "clf1b", "clf1c", "clf1d", "clf2"]; O = open(os.path.join(HERE, f"rgs1_check_{foot}{'_' + todo[0] if len(sys.argv) > 2 else ''}.out"), "w"); BAD = 0; L = Lane(foot); np = L.np
def P(*a): print(*a, flush=True); print(*a, file=O, flush=True)
rd = lambda f: open(f).read().split("\n"); num = lambda l: float(l.split("A = ")[1].split()[0])
def find(f, *t): return next((num(l) for l in rd(f) if all(x in l for x in t) and "A = " in l), None)
fam = np.load(C1 + "/ring.npz")
def stored(ln, c, h):
    if ln == "syn14": n, g, md = c.split()[1], c.split()[3], c.split()[4]; return None if md == "live2" else find(f"{S14}/syn14_fit_real_{foot}.out", "all ", f"n {int(n):2d} slope {g} {md:5s}:")
    if ln == "syn15": return find(f"{S15}/syn15_fit_real_{foot}.out", "AQUAL", f"reach {int(c.split()[-1]):2d} h {h}:")
    if ln == "syn15h": t = c.split(); r = next(l for l in rd(f"{S15}/syn15_extra_{foot}.out") if l.startswith(f"   slope {t[1]} {t[2]:5s} share {float(t[4]):5.3f} reach {t[6]}:")); return float(re.search(r": A ([+-][0-9.]+)", r).group(1))
    if ln == "syn16": r, cut = c.split(); return find(f"{S16}/syn16_fit_real_{foot}_{r}.out", f"thickness {h}:") if cut == "frozen" else None
    if ln == "syn16b":
        t = c.split(); n = t[1]; un = {"full": "u 1 ", "slow": "u g/"}[t[-1]]
        if t[2] == "s": return find(f"{S16}/syn16_fit_shield_{foot}_{n}.out", f"s {float(t[3]):5.2f} {un}")
        return find(f"{S16}/syn16_halosize_{foot}.out", f"reach {n if n != '0' else 'none'}, {'half R_3' if 'half' in c else 'R_3'}, {'u 1' if t[-1] == 'full' else 'u mu_e'}")
    if ln == "clf1b": n = c.split()[-1]; return find(f"{C1}/clf1_fit_B_real_{foot}.out", f"reach {n if n != '0' else 'none':>4} thickness {h}:")
    if ln == "clf1c": t = c.split(); f = f"{C1}/clf1_fit_C{t[2]}_real_{foot}.out"; return find(f, f"cut ({t[4]:2s}) thickness {h}:") if os.path.exists(f) else None
    if ln == "clf1d": t = c.split(); return find(f"{C1}/clf1_fit_D{float(t[2])}_real_{foot}.out", f"reach {t[4] if t[4] != '0' else 'none':>4} thickness {h}:")
    if ln == "clf2": t = c.split(); return find(f"{C2}/clf2_fit_k1_m{t[1]}_real_{foot}.out", f"cut ({t[3]:2s}) thickness {h}:")
P(f"RGS1 known answers, {foot}: old size (k {KOLD}), old window, noise by angular size")
for ln in todo:
    if ln == "syn15h": C = L.syn15h(True, shares=(0.02, 0.15, 1.0))
    else: C = getattr(L, ln)(True)
    d = []; miss = 0
    for c, rows in C.items():
        for h, F, s, D, k in rows:
            v = stored(ln, c, h)
            if v is None: miss += 1; continue
            A, er = L.fit(F, s, k, old=True)[:2]; d.append((abs(A - v), er, c, h, A, v))
    line = 0.002 if ln in ("syn14", "syn15", "syn15h") else 0.005; m = max(d, key=lambda t: t[0]) if d else None; ok = m is not None and (m[0] <= line or m[0] <= 0.02 * m[1]); BAD += not ok; P(("PASS " if ok else "FAIL ") + f"{ln}: {len(d)} fits against the lane's own files; largest difference {m[0]:.4f} ({m[2]}, height {m[3]}: {m[4]:+.4f} here, {m[5]:+.4f} there, stated error {m[1]:.3f}); {miss} without a stored value" if m else f"FAIL {ln}: nothing stored found")
P("ALL PASS" if not BAD else f"{BAD} FAIL"); sys.exit(1 if BAD else 0)
