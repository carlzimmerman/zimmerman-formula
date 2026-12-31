"""OSS1: one sound speed for the ultra-diffuse galaxies and the SPARC dwarfs. usage: oss1.py [mutate]"""
import os, sys, csv, math, importlib.util
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(os.path.join(HERE, "..", ".."))
G = 4.30091e-6                      # kpc (km/s)^2 / Msun
KMS2_KPC = 1e6 / 3.0857e19          # (km/s)^2/kpc -> m/s^2
MUT = len(sys.argv) > 1 and sys.argv[1] == "mutate"

def nu(y): return 0.5 + np.sqrt(0.25 + 1.0 / y)

def lib():
    p = os.path.join(REPO, "closure_2026_12_24", "HBM1_gas_rich_ultra_diffuse_best_measurement", "hbm1_lib.py")
    s = importlib.util.spec_from_file_location("hbm1_lib", p); m = importlib.util.module_from_spec(s); s.loader.exec_module(m); return m

def udgs():
    L = lib(); out = []
    for r in csv.DictReader(open(os.path.join(L.R10, "raw10_table.csv"))):
        if r["kind"] == "hud": out.append((float(r["Mb"]), float(r["R_kpc"])))
    nA = len(out)
    for r in L.sample_B(): out.append((r["Mb"], r["R"]))
    M, R = np.array(out).T
    return M, R, nA

def sparc(shell=False, q1=False):
    D = os.path.join(REPO, "real_research", "data"); meta = {}
    for l in open(os.path.join(D, "SPARC_Lelli2016c.mrt")):
        p = l.split()
        if len(p) >= 19 and p[1].isdigit():
            try: meta[p[0]] = (float(p[5]), int(p[17]))
            except ValueError: pass
    rows = []
    for nm, (inc, q) in meta.items():
        if inc < 30 or q > (1 if q1 else 2): continue
        f = os.path.join(D, "sparc_data", nm + "_rotmod.dat")
        if not os.path.exists(f): continue
        a = np.atleast_2d(np.loadtxt(f, comments="#"))[-1]
        R, Vo, Vg, Vd, Vb = a[0], a[1], a[3], a[4], a[5]
        vb2 = Vg * abs(Vg) + 0.5 * Vd * abs(Vd) + 0.7 * Vb * abs(Vb)
        if vb2 <= 0: continue
        rows.append((nm, R, Vo, math.sqrt(vb2)))
    return rows

def offs(gN, cs, VN, a0, k):
    gl = gN * nu(gN / a0); f = 1.0 / (1.0 + k * cs ** 2 / VN ** 2)
    return gl, gN + f * (gl - gN)

def scan(a0=1.2e-10, k=4 * math.pi / 3, q1=False, label="canonical"):
    M, R, nA = udgs(); VNu = np.sqrt(G * M / R)
    if MUT: VNu = 3 * VNu
    gNu = VNu ** 2 / R * KMS2_KPC
    lo, hi = np.percentile(VNu, [10, 90])
    S = sparc(q1=q1); S = [s for s in S if lo <= s[3] <= hi]
    Rs = np.array([s[1] for s in S]); Vo = np.array([s[2] for s in S]); Vb = np.array([s[3] for s in S])
    gNs = Vb ** 2 / Rs * KMS2_KPC; gobs = Vo ** 2 / Rs * KMS2_KPC
    print(f"\n== {label}: a0 {a0:.2e}, k {k:.3f}, UDGs {len(M)} (A {nA}), V_N 10-90% {lo:.1f}-{hi:.1f} km/s, SPARC dwarf bin {len(S)}")
    print(f"   SPARC bin at c_s=0: median log g_obs/g_law {np.median(np.log10(gobs / (gNs * nu(gNs / a0)))):+.3f}")
    both = []
    for cs in np.arange(0, 40.01, 0.5):
        gl, gm = offs(gNu, cs, VNu, a0, k); du = np.median(np.log10(gm / gl))
        gl2, gm2 = offs(gNs, cs, Vb, a0, k); ds = np.median(np.log10(gobs / gm2))
        uok = -0.53 <= du <= -0.22; sok = abs(ds) <= 0.10
        if uok and sok: both.append(cs)
        if cs % 2.5 == 0 or (uok and sok): print(f"   c_s {cs:5.1f}  UDG model {du:+.3f} {'ok' if uok else '  '}   SPARC obs/model {ds:+.3f} {'ok' if sok else '  '}")
    n = len(S)
    word = "CANNOT TELL" if n < 10 else ("ONE SOUND SPEED DOES BOTH" if both else "NO SOUND SPEED DOES BOTH")
    print(f"   c_s that do both: {both if both else 'none'}  ->  {word}")
    return word

# known answers
ka = []
M, R, _ = udgs(); VN = np.sqrt(G * M / R); gN = VN ** 2 / R * KMS2_KPC
gl, gm = offs(gN, 0.0, VN, 1.2e-10, 4 * math.pi / 3); ka.append(np.max(np.abs(np.log10(gm / gl))) < 1e-12)
ka.append(abs(nu(1.0) - 1.6180) < 5e-5)
d = [s for s in sparc() if s[0] == "DDO154"][0]; ka.append(abs(d[3] - 16.25) < 0.01)
print("known answers:", ka, "(DDO154 V_bar %.3f)" % d[3])
if not all(ka): print("WORD: NOT EVALUABLE"); sys.exit()
w = scan()
print("\nWORD (canonical):", w, "(MUTATION RUN)" if MUT else "")
if not MUT:
    print("\n-- rows, no vote --")
    scan(a0=0.94e-10, label="a0 0.94e-10"); scan(k=4 * math.pi, label="shell density"); scan(q1=True, label="SPARC Q=1")
