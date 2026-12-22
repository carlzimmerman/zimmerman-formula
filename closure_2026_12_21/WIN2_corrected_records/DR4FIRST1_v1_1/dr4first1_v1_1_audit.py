#!/usr/bin/env python3
"""DR4FIRST1 version 1.1 audit. Every number of the correction is read again from the output that produced it and looked
for in the note and in the record description; and the note with the three edits undone must be version 1.0's source.

  python3 -B dr4first1_v1_1_audit.py            writes dr4first1_v1_1_audit.out
  python3 -B dr4first1_v1_1_audit.py --mutate   every source number is shifted first; every entry must then fail
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Adopts nothing.
"""
import io, json, os, re, sys, zipfile
import dr4first1_v1_1_make as K

MUT = "--mutate" in sys.argv; L = os.path.join(K.ROOT, K.LANE)
rd = lambda *p: open(os.path.join(*p), encoding="utf-8").read()
sq = lambda s: " ".join(s.split())
F = lambda x: float(x) + (1.7 if MUT else 0.0)
N = lambda x: int(x) + (1 if MUT else 0)


def one(pat, text):
    m = re.search(pat, text)
    if not m: sys.exit(f"AUDIT CANNOT READ ITS SOURCE: {pat}")
    return m


tex = rd(K.TEX); note = sq(tex); desc = sq(json.load(open(os.path.join(K.HERE, "zenodo.json")))["metadata"]["description"])
m31, gate, who = rd(L, "ocr1c_m31.out"), rd(L, "ocr1c_gate.out"), rd(L, "ocr1c_who.out")
V = {}   # rotation speed at the Sun and its labels, for the run as published and for each repair, on both footings
for k in ("frozen", "nofar", "clean3", "clean5", "clean8"):
    o = rd(L, f"ocr1c_{k}.out")
    V[k] = [one(r"\[" + f + r"\] P2_Vc_R0\s+MWB1: (NOT DIAGNOSTIC|\S+)\s+LFL1: (\S+)\s+data ([\d.]+) \+- ([\d.]+);", o).groups() for f in ("canonical", "alt")]
rep = [float(V[k][0][2]) for k in ("nofar", "clean3", "clean5", "clean8")]
n_s = N(one(r"OCR1's frozen sample (\d+)", m31).group(1)); n_f = N(one(r"of which such stars: (\d+)", m31).group(1))
rerun = float(one(r"D1 Cepheids RAW: N \d+, median parallax x d = ([\d.]+)", gate).group(1))
old = zipfile.ZipFile(io.BytesIO(open(K.OLD_ZIP, "rb").read())).read(K.OLD_TEX).decode()
raw = float(one(r"Gate D1 FAILS on DR4: median parallax x d = ([\d.]+)", old).group(1)) + (0.017 if MUT else 0)   # as version 1.0 prints it
cor = float(one(r"D1 Cepheids L26-corrected: N \d+, median parallax x d = ([\d.]+)", gate).group(1)) + (0.017 if MUT else 0)
a, b = V["frozen"][0][2:], V["clean5"][0][2:]
E = [("stars", f"Of the {n_s:,} Cepheids behind it, {n_f} are not in the Milky Way", note),
     ("published speed", f"as {F(a[0]):.1f} +- {F(a[1]):.1f} km/s", note),
     ("corrected speed", f"\\textbf{{{F(b[0]):.1f} +- {F(b[1]):.1f} km/s}}", note),
     ("corrected speed, section OCR1", f"Corrected: Vc(R0) {F(b[0]):.1f} +- {F(b[1]):.1f} km/s, with the same two labels on both footings", note),
     ("range of the four repairs", f"four ways of removing them give {F(min(rep)):.1f} to {F(max(rep)):.1f}", note),
     ("distance check", f"raw parallaxes ({raw:.3f}, allowed 0.93 to 1.07) gives {cor:.3f}", note),
     ("description: stars", f"{n_f} of the {n_s:,} Cepheids", desc),
     ("description: speeds", f"{F(a[0]):.1f} +- {F(a[1]):.1f} km/s", desc),
     ("description: corrected", f"{F(b[0]):.1f} +- {F(b[1]):.1f} km/s", desc)]
back = tex
for x, y in reversed(K.EDITS): back = back.replace(y, x)
far = one(r"inside 30 kpc with the gradient term: (\d+); in the M31 or M33 field (\d+)", m31)
X = [("the note with the three edits undone is version 1.0's source, byte for byte", back == old),
     ("the raw distance check as version 1.0 prints it is what the rerun gives, to its last digit", MUT or abs(raw - rerun) <= 0.0006),
     ("each edit is in the note once", all(tex.count(y) == 1 for _, y in K.EDITS)),
     ("labels equal in the published run and all four repairs, both footings", len({v[:2] for k in V for v in V[k]}) == 1 and V["frozen"][0][:2] == ("NOT DIAGNOSTIC", "LEVEL")),
     ("both footings read the same speed in every run", all(v[0][2:] == v[1][2:] for v in V.values())),
     ("most of the misplaced stars are in the two galaxies' fields", 2 * int(far.group(2)) > int(far.group(1))),
     ("misplaced means beyond 100 kpc", "stars beyond 100 kpc" in m31),
     ("the wrong speed is never printed without its withdrawal", tex.count("240.2") == 2),
     ("no home path, repository URL or retired word in the added text", not any(w in K.BOX + desc for w in ("/" + "Users/", "github" + ".com", "own" + "er")))]
out = [f"{'pass' if w in t else 'FAIL'}  {n}: {w}" for n, w, t in E]; good = sum(w in t for _, w, t in E); bad = [n for n, ok in X if not ok]
if MUT:
    last = f"MUTATE: {len(E) - good} of {len(E)} entries fail (every one must)"; code = int(good != 0)
else:
    out += [f"{'pass' if ok else 'FAIL'}  extra: {n}" for n, ok in X]
    last = f"AUDIT: {good} of {len(E)} entries pass; extra checks failed: {len(bad)} of {len(X)}"; code = int(good != len(E) or bool(bad))
print("\n".join(out + [last])); open(os.path.join(K.HERE, "dr4first1_v1_1_audit" + ("_MUTATE" if MUT else "") + ".out"), "w").write("\n".join(out + [last]) + "\n"); sys.exit(code)
