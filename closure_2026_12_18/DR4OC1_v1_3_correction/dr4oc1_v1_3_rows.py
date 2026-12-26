#!/usr/bin/env python3
"""DR4OC1 version 1.3: single speeds and published values (added 2026-12-26, after the data).

The registered like-for-like Milky Way scorer (lane LFL1, pinned by sha256, unedited) labels a whole curve and also the
speed at single radii. With that scorer's own bands and rules this program asks:
  A  at which radii, and with what error, can a single speed read FORM B PREFERRED at all?
  B  what do the four published Gaia DR4 measurements on record read, one by one and together?
  C  with the errors registered for the self-built curve, does a form B curve read LEVEL at every baryon scale of the band?
  D  what do the registered rows for the pull near the disc read, which can only count against form B?

  python3 -B dr4oc1_v1_3_rows.py                  writes dr4oc1_v1_3_rows.out
  ROWS_MUTATE=1 python3 -B dr4oc1_v1_3_rows.py    the predicted halo's bands are made 12 km/s wider on each side: A must fail
  ROWS_MUTATE=2 python3 -B dr4oc1_v1_3_rows.py    lane SWP1's paper is left out, as it was in the note's draft of 22 December: B must fail
  ROWS_MUTATE=3 python3 -B dr4oc1_v1_3_rows.py    the error of the density near the Sun is doubled: D must fail
Only published values are read, no Gaia data. kappa = 1/2 FITTED; footings never pooled; nothing here says the data favour the framework.
"""
import hashlib, importlib.util, json, math, os, re, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = os.environ.get("ROWS_MUTATE", "0")
LFL = os.path.join(ROOT, "closure_2026_11_28", "LFL1_like_for_like_milky_way", "lfl1_score.py")
PIN = "32ca3d1f9f3f0f907067975c29e6f97ec588add7e0739e96eb5cd5069ceb1411"
MCC = "closure_2026_12_21/MCC1_monari_cepheid_curve/"
SWP = "closure_2026_12_21/SWP1_every_paper_since_gaia_dr4/"
SB1 = "dr4_push_2026_11_05/DP3_release_day/release_2026_12_02/milky_way/frozen/sb1_dr4_mwb1.json"
LIT = "deepseek_push/AGENTS_2026_12_21_DR4_SWING2/DR4LIT7_third_party_dr4_mw_score/"
FORM_B, HALO = "FORM B PREFERRED", "PREDICTED HALO PREFERRED"
LOG, BAD = [], []

if hashlib.sha256(open(LFL, "rb").read()).hexdigest() != PIN:
    raise SystemExit("REFUSED: lfl1_score.py is not the pinned file")
_s = importlib.util.spec_from_file_location("lfl1_score", LFL)
LF = importlib.util.module_from_spec(_s); _s.loader.exec_module(LF)
MW = LF.MW
S = MW.Sealed(MW.load_sealed()); H = LF.Halo(S)
RADII = dict(LF.SCAL)


def remember(fn):
    """The scorer asks for the same model curves thousands of times; each is worked out once and kept. No number changes."""
    kept = {}
    def g(*a):
        k = tuple(np.asarray(x).tobytes() if isinstance(x, np.ndarray) else x for x in a)
        if k not in kept:
            kept[k] = fn(*a)
        return kept[k]
    return g


S.curve, H.curve, S.band, H.band = remember(S.curve), remember(H.curve), remember(S.band), remember(H.band)


def say(t=""):
    print(t, flush=True); LOG.append(t)


def check(name, ok):
    say(f"  {'PASS' if ok else 'FAIL'}  {name}")
    if not ok:
        BAD.append(name)


def load(rel):
    return json.load(open(os.path.join(ROOT, rel)))


def bands(row, foot):
    w = 12.0 if MUT == "1" else 0.0
    lo, hi = H.band(RADII[row])
    return S.band("RMv", foot, row)[:2], (lo - w, hi + w)


def single(row, foot, v, e):
    F, L = bands(row, foot)
    dF, dL = MW.dist(v, e, *F), MW.dist(v, e, *L)
    return dF, dL, LF.scalar_label(dF, dL)


say(f"DR4OC1 version 1.3, single speeds and published values. Scorer lfl1_score.py {PIN[:8]}, unedited. After the data.")
say("kappa = 1/2 FITTED; footings never pooled; nothing here says the data favour the framework.")
if MUT != "0":
    say(f"ROWS_MUTATE = {MUT}")

# ---------------------------------------------------------------- A: what a single speed can read
say("\n== A: can a single speed read FORM B PREFERRED? The rule: within 2 sigma of form B's band and 3 or more from the predicted halo's ==")
LIMIT = {}
for row, r in LF.SCAL:
    for foot in MW.FOOTS:
        F, L = bands(row, foot)
        lim = max(L[0] - F[0], F[1] - L[1])        # how far form B's band sticks out of the halo's: no larger error can do it
        LIMIT[row, foot] = lim
        # the same limit found by trying values with the scorer's own rule, just inside and just outside of it
        def tried(e):
            v = np.concatenate([np.linspace(F[0] - 3 * e, F[1] + 3 * e, 4001), [L[0] - 3 * e, L[1] + 3 * e]])
            return any(single(row, foot, x, e)[2] == FORM_B for x in v)
        same = (tried(0.98 * lim) and not tried(1.02 * lim)) if lim > 0 else not any(tried(e) for e in (0.01, 0.1, 1.0, 5.0, 20.0))
        def inside(e):       # the same, for values inside form B's own band only
            return any(single(row, foot, x, e)[2] == FORM_B for x in np.linspace(F[0], F[1], 4001))
        same = same and ((inside(0.98 * lim / 3) and not inside(1.02 * lim / 3)) if lim > 0 else True)
        word = f"yes, with an error of up to {lim:.3f} km/s; for a value inside form B's own band up to {lim / 3:.3f} km/s" if lim > 0 else "never"
        say(f"  {row:<9} {r:>6} kpc [{foot:<9}] form B {F[0]:.1f} to {F[1]:.1f}; predicted halo {L[0]:.1f} to {L[1]:.1f}: {word}")
        if not same:
            check(f"{row} [{foot}] the limit agrees with values tried one by one", False)
check("every limit above agrees with values tried one by one", not BAD)
V, E = 224.0, 1.5
lab = {f: single("P2_Vc_R0", f, V, E) for f in MW.FOOTS}
say(f"  example: {V:.0f} +- {E} km/s at the Sun's radius: " + "; ".join(f"[{f}] {x[0]:.2f} sigma from form B, {x[1]:.2f} from the halo -> {x[2]}" for f, x in lab.items()))
check("that example reads FORM B PREFERRED on both footings", all(x[2] == FORM_B for x in lab.values()))
check("at the Sun it is reachable on both footings, at 20 kpc on canonical only, at 40 and 50 kpc on neither",
      LIMIT["P2_Vc_R0", "canonical"] > 1 and LIMIT["P2_Vc_R0", "alt"] > 1 and LIMIT["P2_V20", "canonical"] > 1
      and all(LIMIT[k] <= 0 for k in (("P2_V20", "alt"), *((q, f) for q in ("P5_V40", "P5_V50") for f in MW.FOOTS))))

# ---------------------------------------------------------------- B: the published measurements
say("\n== B: the published Gaia DR4 measurements on record, by the registered rules ==")
PAPERS = [("Monari", "2612.31334", [MCC + "mcc1_curve_external.json"]),
          ("Dillamore", "2612.25297", [LIT + "mwb1_dillamore_2612.25297.json"]),
          ("Khoperskov", "2612.26826", [LIT + "mwb1_khoperskov_2612.26826_primary.json"]),
          ("Brooks", "2612.27403", [SWP + f"swp1_brooks_cut{i}.json" for i in (1, 2, 3)])]
if MUT == "2":
    PAPERS = PAPERS[:3]
NOT_LEVEL = {f: set() for f in MW.FOOTS}
SEEN = {}
TOGETHER = [LF.score(S, H, load(SB1))]     # the self-built curve is one of the analyses the registered rule combines
for name, arx, files in PAPERS:
    for k, rel in enumerate(files):
        a = load(rel)
        if "curve" in a:
            res = LF.score(S, H, a)
            for f in MW.FOOTS:
                d, labels = res[f]["detail"], res[f]["labels"]
                say(f"  {name:<11} [{f:<9}] whole curve, {d['N']} points taken as independent: gap {d['delta']:+.2f} -> {labels['vector']}")
                for q, x in d["scalars"].items():
                    say(f"  {name:<11} [{f:<9}] {q}: {x['value']:.1f} +- {x['sigma']:.1f} km/s; {x['d_F']:.2f} sigma from form B, {x['d_L']:.2f} from the halo -> {labels[q]}")
                    SEEN[name, k, f, q] = labels[q]
            TOGETHER.append(res)
            for f in MW.FOOTS:
                labels = res[f]["labels"]
                if {labels["vector"], *labels.values()} & {HALO, FORM_B}:
                    NOT_LEVEL[f].add((name, *sorted({HALO, FORM_B} & set(labels.values()))))
            continue
        part = {f: dict(labels={}) for f in MW.FOOTS}
        for q, x in a["scalars"].items():
            if q not in RADII:
                continue
            e = math.hypot(x["sigma_stat"], x.get("sigma_sys", 0.0))
            for f in MW.FOOTS:
                dF, dL, l = single(q, f, x["value"], e)
                say(f"  {name:<11} [{f:<9}] {q}{f' (way {k + 1} of leaving out the stream)' if len(files) > 1 else ''}: {x['value']:.1f} +- {e:.1f} km/s; {dF:.2f} sigma from form B, {dL:.2f} from the halo -> {l}")
                SEEN[name, k, f, q] = part[f]["labels"][q] = l
                if l in (HALO, FORM_B):
                    NOT_LEVEL[f].add((name, l))
                if l == HALO:
                    say(f"  {'':<11}  {'':<9}  an extra error of {math.sqrt((dF * e / 3) ** 2 - e ** 2):.2f} km/s would bring it to 3 sigma and take the label away")
        if k == 0:           # the paper's own first way
            TOGETHER.append(part)
say(f"  measurements: {len(PAPERS)}; not LEVEL: " + "; ".join(f"[{f}] " + (", ".join(f"{n} ({l})" for n, l in sorted(NOT_LEVEL[f])) or "none") for f in MW.FOOTS))
listed = set(re.findall(r"^\s+P\d_\S+\s+(\w+)", open(os.path.join(ROOT, SWP, "swp1_g12_rule.out")).read(), re.M))
check(f"every paper in lane SWP1's list is here ({', '.join(sorted(listed))})", listed == {p[0] for p in PAPERS})
old = re.findall(r"^\s+(P\d_V\S+)\s+(Monari, curve|Dillamore|Khoperskov|Brooks, cut 1)\s+(?:not )?against\s+[A-Z -]+ \| ([A-Z ]+?)\s*$", open(os.path.join(ROOT, SWP, "swp1_g12_rule.out")).read(), re.M)
half = len(old) // 2
want = {(n.split(",")[0], 0, f, q): l for f, part in (("canonical", old[:half]), ("alt", old[half:])) for q, n, l in part}
check(f"the labels printed there come back ({len(want)} of them)", len(want) == 10 and all(SEEN.get(k) == l for k, l in want.items()))
check("no measurement prefers form B; the predicted halo is preferred once on each footing, by two different papers",
      NOT_LEVEL == {"canonical": {("Monari", HALO)}, "alt": {("Brooks", HALO)}})
ALL = LF.common(TOGETHER)
for f in MW.FOOTS:
    say(f"  together with the self-built curve, by the scorer's rule for several analyses (one label only if all agree) [{f}]: " + "; ".join(f"{q} {l}" for q, l in ALL[f].items()))
DEP = "LEVEL (analysis dependent)"
check("together: on canonical 20 kpc and the whole curve read LEVEL (analysis dependent) and the rest LEVEL; on alt 50 kpc reads for the halo and the rest LEVEL",
      ALL == {"canonical": {"P2_V20": DEP, "P2_Vc_R0": "LEVEL", "P5_V50": "LEVEL", "vector": DEP}, "alt": {"P2_V20": "LEVEL", "P2_Vc_R0": "LEVEL", "P5_V50": HALO, "vector": "LEVEL"}})
GN, MK, EK = 4.30091e-6, 2.29e11, 0.10e11   # kpc km^2/s^2 per solar mass; the mass inside 20 kpc in the abstract of arXiv:2612.26826
vk = math.sqrt(GN * MK / 20.0); ek = 0.5 * vk * EK / MK
kh = {f: single("P2_V20", f, vk, ek) for f in MW.FOOTS}
say(f"  not scored, because its stars do not reach 20 kpc: Khoperskov's mass inside 20 kpc, 2.29 +- 0.10 e11 solar masses, is {vk:.1f} +- {ek:.1f} km/s there; "
    + "; ".join(f"[{f}] {x[0]:.2f} sigma from form B, {x[1]:.2f} from the halo, would read {x[2]}" for f, x in kh.items()))
check("it would prefer the halo on canonical and read LEVEL on alt", kh["canonical"][2] == HALO and kh["alt"][2] == "LEVEL")
u = load(MCC + "mcc1_curve_uniform.json")
for f in MW.FOOTS:
    per = [(r0, LF.one(S, H, u, f, r0)) for r0 in (float(u["R0_kpc"]), *MW.R0_SET)]
    x = load(MCC + "mcc1_scalar_uniform.json")["scalars"]["P2_Vc_R0"]
    dF, dL, l = single("P2_Vc_R0", f, x["value"], x["sigma_stat"])
    say(f"  Monari, the paper's other priors [{f}]: at the Sun's radius {x['value']} +- {x['sigma_stat']:.1f} km/s, {dF:.2f} sigma from form B, {dL:.2f} from the halo -> {l}")
    e3 = math.hypot(x["sigma_stat"], load(MCC + "mcc1_scalar_uniform_sys3.json")["scalars"]["P2_Vc_R0"]["sigma_sys"])
    say(f"  Monari, the paper's other priors [{f}]: the same speed with 3 km/s added for streaming motions, +- {e3:.1f}: {single('P2_Vc_R0', f, x['value'], e3)[1]:.2f} from the halo -> {single('P2_Vc_R0', f, x['value'], e3)[2]}")
    check(f"[{f}] with the other priors no single speed is preferred either way", l == "LEVEL" and all(v == "LEVEL" for k, v in LF.score(S, H, u)[f]["labels"].items() if k != "vector"))
    say(f"  Monari, the paper's other priors [{f}]: gap " + ", ".join(f"{d['delta']:+.2f} at {r0:g} kpc" for r0, d in per) + f" -> {LF.score(S, H, u)[f]['labels']['vector']}")

# ---------------------------------------------------------------- C: the registered errors at every baryon scale
say("\n== C: form B's own curve as the truth, with the errors registered for the self-built curve (3 % to 22 kpc, 15 % beyond, 3 % common) ==")
ou = load("closure_2026_11_25/SB1_self_built_dr4_curve/ou24_table1.json")["rows"]
R = np.array([x["R"] for x in ou]); FR = np.where(R <= 22.0, 0.03, 0.15)
for f in MW.FOOTS:
    C = S.curve("RMv", f, R)
    q = [LF.one(S, H, {"R0_kpc": 8.122, "curve": {"R": list(R), "V": list(C[k]), "sigma_stat": list(FR * C[k]), "norm_frac": 0.03}}, f, 8.122, lite=True) for k in range(len(S.sg))]
    top = max(range(len(q)), key=lambda k: q[k]["delta"])
    say(f"  [{f:<9}] {len(q)} baryon scales: largest gap {q[top]['delta']:+.2f}, at s = {S.sg[top]:.4f}")
    check(f"[{f}] every one of them reads LEVEL", all(d["label"] == "LEVEL" for d in q))

# ---------------------------------------------------------------- D: the rows that can only count against form B
say("\n== D: the registered rows for the pull near the disc (decision of 24 November 2026, before the data): they can exclude form B, never support it ==")
from scipy.interpolate import CubicSpline
KILL, OPEN = "EXCLUDED (vertical)", "NO VERDICT FOR FORM B"
stored = json.loads(next(x for x in open(os.path.join(ROOT, LIT, "dr4lit7_score.out")) if x.startswith("COMMON: "))[8:])
READ = {}
for way in ("primary", "slow", "fast"):
    K = load(LIT + f"mwb1_khoperskov_2612.26826_{way}.json")["scalars"]
    for q, what in (("P3_rho_dark_Msun_pc3", "density of dark matter near the Sun, solar masses per cubic parsec"), ("P1_Kz11_R0", "column of matter within 1.1 kpc of the plane, solar masses per square parsec")):
        v = K[q]["value"]; e = math.hypot(K[q]["sigma_stat"], K[q]["sigma_sys"]) * (2.0 if MUT == "3" and q.startswith("P3") else 1.0)
        for f in MW.FOOTS:
            B = {m: S.band(m, f, q)[:2] for m in ("RMv", "RMphi", "PD")}
            lab, d = MW.vertical_scalar(v, e, list(B.values())); dr = min(MW.dist(v, e, *B[m]) for m in ("RMv", "RMphi"))
            READ[way, q, f] = (lab, d, dr)
            say(f"  Khoperskov, {'the headline value' if way == 'primary' else 'the ' + way + '-bar solution alone'} [{f:<9}] {what}: {v} +- {e:g}; {d:.2f} sigma from the nearest of form B's three sealed readings, {dr:.2f} from the nearer round one -> {lab}"
                + (f"; an extra error of {math.sqrt((d * e / 3) ** 2 - e ** 2):.5f} would bring it to 3 sigma" if lab == KILL and way == "primary" else ""))
P3 = "P3_rho_dark_Msun_pc3"
check("the headline values: the density reads EXCLUDED (vertical) on canonical and NO VERDICT on alt, the column NO VERDICT on both",
      [READ["primary", q, f][0] for q in (P3, "P1_Kz11_R0") for f in ("canonical", "alt")] == [KILL, OPEN, OPEN, OPEN])
check("lane DR4LIT7's stored labels are the same", all(stored[f][q] == READ["primary", q, f][0] for f in MW.FOOTS for q in (P3, "P1_Kz11_R0")))
check("the round readings alone, form B's local prediction since Carl's decision of 21 December, give the density the same distances", all(abs(READ["primary", P3, f][1] - READ["primary", P3, f][2]) < 1e-9 for f in MW.FOOTS))
v = load(LIT + "mwb1_khoperskov_2612.26826_primary.json")["scalars"][P3]; e = v["sigma_stat"]; v = v["value"]
fit = S.band("NFW", "canonical", P3)[:2]
R2 = np.array(S.d["grids"]["P2_R"]); R0 = 8.122; HR = []
for M in LF.MASSES:
    for var in MW.VAR:
        vis = CubicSpline(R2, LF.baryon_profile(S.d, var)(R2))
        mass = lambda r: float(LF.cautun_dm(M, LF.c200(M), vis, np.array([r]))[0])
        HR.append((mass(R0 + 0.4) - mass(R0 - 0.4)) / 0.8 / (4 * math.pi * R0 ** 2) / 1e9)
pre = (min(HR), max(HR))
say(f"  for comparison, no rule registered: the same density lies {MW.dist(v, e, *fit):.2f} sigma from the halo fitted to earlier data ({fit[0]:.5f} to {fit[1]:.5f}) and {MW.dist(v, e, *pre):.1f} from the halo predicted in advance ({pre[0]:.5f} to {pre[1]:.5f}, four masses)")
check("both haloes lie below that density too, by 2 to 3 sigma", all(b[1] < v and 2 <= MW.dist(v, e, *b) < 3 for b in (fit, pre)))

say(f"\nfailed checks: {len(BAD)}" + (" (a ROWS_MUTATE run: at least one must fail)" if MUT != "0" else ""))
open(os.path.join(HERE, "dr4oc1_v1_3_rows" + (f"_MUTATE{MUT}" if MUT != "0" else "") + ".out"), "w").write("\n".join(LOG) + "\n")
sys.exit(0 if (len(BAD) == 0) == (MUT == "0") else 1)
