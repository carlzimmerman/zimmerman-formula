"""SFD1: one threshold in surface density for the ultra-diffuse galaxies and SPARC. usage: sfd1.py [mutate_match|mutate_div30]"""
import os, sys, math, runpy
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
# import OSS1's readers without running its main part
src = open(os.path.join(HERE, "..", "OSS1_one_sound_speed", "oss1.py")).read().split("# known answers")[0]
ns = {"__file__": os.path.join(HERE, "..", "OSS1_one_sound_speed", "oss1.py"), "__name__": "oss1_lib"}
exec(compile(src, "oss1.py", "exec"), ns)
G, K, nu, udgs, sparc = ns["G"], ns["KMS2_KPC"], ns["nu"], ns["udgs"], ns["sparc"]
MODE = sys.argv[1] if len(sys.argv) > 1 else ""

def sig(M, R): return M / (math.pi * R ** 2) / 1e6           # Msun/pc^2

def model(gN, S, Sc, n, a0):
    gl = gN * nu(gN / a0); f = 1.0 / (1.0 + (Sc / S) ** n); return gl, gN + f * (gl - gN)

def prep(q1=False):
    M, R, nA = udgs(); VN = np.sqrt(G * M / R); gNu = VN ** 2 / R * K; Su = sig(M, R)
    lo, hi = np.percentile(VN, [10, 90])
    def arr(rows):
        R_ = np.array([s[1] for s in rows]); Vo = np.array([s[2] for s in rows]); Vb = np.array([s[3] for s in rows])
        return Vb ** 2 / R_ * K, Vo ** 2 / R_ * K, sig(R_ * Vb ** 2 / G, R_)
    allS = sparc(q1=q1); bin_ = [s for s in allS if lo <= s[3] <= hi]
    return dict(gNu=gNu, Su=Su, nA=nA, bin=arr(bin_), all=arr(allS), nbin=len(bin_), nall=len(allS), names=[s[0] for s in bin_])

def scan(P, n=1.0, a0=1.2e-10, label="canonical", Sfac=1.0):
    gNu, Su = P["gNu"], P["Su"] * Sfac
    print(f"\n== {label}: n {n}, a0 {a0:.2e}, UDGs {len(gNu)}, dwarf bin {P['nbin']}, all SPARC {P['nall']}")
    print(f"   median Sigma_b (Msun/pc^2): UDG {np.median(Su):.2f}  dwarf bin {np.median(P['bin'][2]):.2f}  all SPARC {np.median(P['all'][2]):.2f}")
    both = []
    for lS in np.arange(-1.0, 2.0001, 0.05):
        Sc = 10 ** lS
        gl, gm = model(gNu, Su, Sc, n, a0); du = np.median(np.log10(gm / gl))
        r = []
        for k in ("bin", "all"):
            gN, go, S = P[k]; _, g2 = model(gN, S, Sc, n, a0); r.append(np.median(np.log10(go / g2)))
        uok = -0.53 <= du <= -0.22; sok = abs(r[0]) <= 0.10 and abs(r[1]) <= 0.10
        if uok and sok: both.append(round(lS, 2))
        if abs(lS * 4 - round(lS * 4)) < 1e-9 or (uok and sok):
            print(f"   log Sigma_c {lS:+.2f}  UDG {du:+.3f} {'ok' if uok else '  '}  dwarfs {r[0]:+.3f}  all SPARC {r[1]:+.3f} {'ok' if sok else '  '}")
    word = "CANNOT TELL" if P["nbin"] < 10 else ("ONE THRESHOLD DOES BOTH" if both else "NO THRESHOLD DOES BOTH")
    print(f"   log Sigma_c that do both: {both if both else 'none'}  ->  {word}")
    return word, both

P = prep()
ka = []
gl, gm = model(P["gNu"], P["Su"], 1e-12, 1.0, 1.2e-10); ka.append(np.max(np.abs(np.log10(gm / gl))) < 1e-6)
d = [s for s in sparc() if s[0] == "DDO154"][0]; sd = sig(d[1] * d[3] ** 2 / G, d[1]); ka.append(abs(sd - 3.30) < 0.01)
oss1_bin = [l for l in open(os.path.join(HERE, "..", "OSS1_one_sound_speed", "oss1.out")) if l.startswith("== canonical")][0]
ka.append(f"SPARC dwarf bin {P['nbin']}" in oss1_bin)
print("known answers:", ka, f"(DDO154 Sigma {sd:.3f})")
if not all(ka): print("WORD: NOT EVALUABLE"); sys.exit()

if MODE == "mutate_match":
    w, _ = scan(P, label="MUTATION: UDG Sigma matched to dwarfs", Sfac=np.median(P["bin"][2]) / np.median(P["Su"]))
elif MODE == "mutate_div30":
    w, _ = scan(P, label="MUTATION: UDG Sigma / 30", Sfac=1 / 30)
else:
    w, _ = scan(P)
    print("\nWORD (canonical):", w)
    print("\n-- rows, no vote --")
    scan(P, n=0.5, label="n 1/2"); scan(P, n=2.0, label="n 2"); scan(P, a0=0.94e-10, label="a0 0.94e-10"); scan(prep(q1=True), label="SPARC Q=1")
