#!/usr/bin/env python3
"""DR4OC1 version 1.3: can the registered test tell a predicted halo when it is the truth? (added 2026-12-26, after the data)

Version 1.2 says that it can, at per-point errors of 0.88 to 7.55 %. Like the sentence about form B, that was worked out at the
centre of the baryon band only (s = 1). Here each of the four predicted haloes is taken as the truth at every one of the 201 baryon
scales, on both footings, with the error going to zero (one part in a million; the scorer's own 2 % allowance for the model stays).
The registered scorer (lane LFL1, pinned by sha256) is unedited; the radii are those of the band scan of 18 December.

  python3 -B dr4oc1_v1_3_halo_truth.py                  writes dr4oc1_v1_3_halo_truth.out (four processes, about a minute)
  HALO_MUTATE=1 python3 -B dr4oc1_v1_3_halo_truth.py    looks at s = 1 only, as version 1.2 did: the check that every halo can be told somewhere must fail
Synthetic curves only, no Gaia data. kappa = 1/2 FITTED; footings never pooled; nothing here says the data favour the framework.
"""
import hashlib, importlib.util, json, multiprocessing, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
MUT = os.environ.get("HALO_MUTATE", "0")
LFL = os.path.join(ROOT, "closure_2026_11_28", "LFL1_like_for_like_milky_way", "lfl1_score.py")
PIN = "32ca3d1f9f3f0f907067975c29e6f97ec588add7e0739e96eb5cd5069ceb1411"
HALO, FORM_B = "PREDICTED HALO PREFERRED", "FORM B PREFERRED"
if hashlib.sha256(open(LFL, "rb").read()).hexdigest() != PIN:
    raise SystemExit("REFUSED: lfl1_score.py is not the pinned file")
_s = importlib.util.spec_from_file_location("lfl1_score", LFL)
LF = importlib.util.module_from_spec(_s); _s.loader.exec_module(LF)
MW = LF.MW
S = MW.Sealed(MW.load_sealed()); H = LF.Halo(S)
R = np.array([x["R"] for x in json.load(open(os.path.join(ROOT, "closure_2026_11_25", "SB1_self_built_dr4_curve", "ou24_table1.json")))["rows"]])


def remember(fn):
    """The scorer asks for the same model curves again and again; each is worked out once and kept. No number changes."""
    kept = {}
    def g(*a):
        k = tuple(np.asarray(x).tobytes() if isinstance(x, np.ndarray) else x for x in a)
        if k not in kept:
            kept[k] = fn(*a)
        return kept[k]
    return g


S.curve, H.curve = remember(S.curve), remember(H.curve)
CENTRE = int(np.argmin(np.abs(S.sg - 1)))


def case(a):
    foot, i = a
    C = H.curve(str(i), foot, R)
    q = [LF.one(S, H, {"R0_kpc": 8.122, "curve": {"R": list(R), "V": list(C[k]), "sigma_stat": list(1e-6 * C[k]), "norm_frac": 0.0}}, foot, 8.122, lite=True)
         for k in ([CENTRE] if MUT == "1" else range(len(S.sg)))]
    return [(d["delta"], d["label"]) for d in q]


if __name__ == "__main__":
    LOG, BAD = [], []

    def say(t=""):
        print(t, flush=True); LOG.append(t)

    def check(name, ok):
        say(f"  {'PASS' if ok else 'FAIL'}  {name}")
        if not ok:
            BAD.append(name)

    todo = [(f, i) for f in MW.FOOTS for i in range(len(LF.MASSES))]
    with multiprocessing.get_context("fork").Pool(4) as pool:
        got = dict(zip(todo, pool.map(case, todo, chunksize=1)))
    sg = S.sg[[CENTRE]] if MUT == "1" else S.sg
    say(f"DR4OC1 version 1.3, a predicted halo as the truth. Scorer lfl1_score.py {PIN[:8]}, unedited. After the data.")
    say("kappa = 1/2 FITTED; footings never pooled; nothing here says the data favour the framework.")
    say(f"radii {len(R)} from {R.min():.2f} to {R.max():.2f} kpc; baryon scales {len(sg)} from {sg[0]:.4f} to {sg[-1]:.4f}; error one part in a million" + ("; HALO_MUTATE = 1" if MUT == "1" else ""))
    width = S.sg[-1] - S.sg[0]; j = 0 if MUT == "1" else CENTRE
    told, centre, whole, upper = {}, {}, {}, {}
    for f, i in todo:
        q = got[f, i]; ok = [k for k, x in enumerate(q) if x[1] == HALO]
        told[f, i], centre[f, i], whole[f, i] = bool(ok), q[j][1] == HALO, len(ok) == len(q)
        upper[f, i] = not ok or ok == list(range(ok[0], len(q)))
        part = 0.0 if not ok else 100.0 if len(ok) == len(q) else 100.0 * (S.sg[-1] - sg[ok[0]]) / width
        say(f"  [{f:<9}] truth = predicted halo {LF.MASSES[i] / 1e12:.2f}e12: gap {q[0][0]:+.2f} at s = {sg[0]:.4f}, {q[j][0]:+.2f} at {sg[j]:.4f}, {q[-1][0]:+.2f} at {sg[-1]:.4f}; "
            + (f"the test can say so from s = {sg[ok[0]]:.4f} up, the upper {part:.0f} % of the band" if ok else "the test can say so at no baryon scale looked at"))
    say(f"  at the centre of the band the test can say so in {sum(centre.values())} of {len(todo)} cases; somewhere in the band in {sum(told.values())}; everywhere in the band in {sum(whole.values())}")
    check("at the centre it cannot in two cases: 0.85e12 on canonical and 1.17e12 on alt, as lane LFL1's own table says", [k for k in todo if not centre[k]] == [("canonical", 0), ("alt", 2)])
    check("somewhere in the band it can for every one of the eight", all(told.values()))
    check("where it can, that is the upper part of the band in one piece", all(upper.values()))
    check("a halo as the truth never reads FORM B PREFERRED", all(x[1] != FORM_B for q in got.values() for x in q))
    say(f"\nfailed checks: {len(BAD)}" + (" (a HALO_MUTATE run: at least one must fail)" if MUT != "0" else ""))
    open(os.path.join(HERE, "dr4oc1_v1_3_halo_truth" + ("_MUTATE1" if MUT != "0" else "") + ".out"), "w").write("\n".join(LOG) + "\n")
    sys.exit(0 if (len(BAD) == 0) == (MUT == "0") else 1)
