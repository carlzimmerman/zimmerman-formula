# PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). Nothing here is the framework's theory.
"""PA9 departure D2 (POST RESULT, see DEPARTURES.md): the same pa9.py, run with the record's own crossing speed v*(0)
on each footing (668.53 km/s canonical, 807.93 km/s alt; JNT2, as printed in
closure_2026_11_13/DSC1_joint_on_resolved_discs/RESULT.md, KA-B) in place of 669 km/s on both.
    python3 -I -B pa9_d2.py   -> pa9_d2_v668.out / .json, pa9_d2_v808.out / .json, pa9_d2.out (this folder only)
pa9.py is read and patched in memory only; pa9.py, pa9.out and pa9.json are not written.
Read the canonical block only from the v668 run and the alt block only from the v808 run.
kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."""
import os, sys, subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "pa9.py")
RUNS = (("canonical", 668.53, "v668"), ("alt", 807.93, "v808"))
BANNER = "PATH A, a quarantined lane: the no-particle rule is lifted here only (owner decision 2026-11-30). " \
         "Nothing here is the framework's theory."
FOOTER = "kappa = 1/2 and 5.41 FITTED. Footings never pooled. Rule 6 and P9 stay ADOPTED. Adopts nothing."


def one(vkms, tag):
    s = open(SRC).read()
    for a, b in (("VSTAR = 669.0e3", "VSTAR = %.2fe3" % vkms),
                 ('"pa9.json"', '"pa9_d2_%s.json"' % tag),
                 ('"pa9.out"', '"pa9_d2_%s.out"' % tag),
                 ("vstar_kms=669.0", "vstar_kms=%.2f" % vkms),
                 ("v* = 669 km/s (pasted text's number)",
                  "v* = %.2f km/s (D2: the record's v*(0) of ONE footing; read only that footing's block)" % vkms),
                 ("the pasted text's number; not found in the record",
                  "D2: the record's v*(0), JNT2 as printed in DSC1 RESULT.md KA-B")):
        assert s.count(a) == 1, a
        s = s.replace(a, b)
    sys.argv = [SRC]
    exec(compile(s, SRC, "exec"), {"__file__": SRC, "__name__": "__main__"})


if len(sys.argv) == 4 and sys.argv[1] == "--one":
    one(float(sys.argv[2]), sys.argv[3]); sys.exit(0)

for foot, vkms, tag in RUNS:
    r = subprocess.run([sys.executable, "-I", "-B", os.path.abspath(__file__), "--one", "%.2f" % vkms, tag],
                       stdout=subprocess.DEVNULL)
    assert r.returncode == 0, (foot, r.returncode)

keep = ("================ [", "  L    |", "  S1   |", "  S2   |", "       WORD [", "       CONTROL v* x 3", "  CONTROL s=0")
lines = [BANNER, "PA9 D2 (POST RESULT): forms S1 / S2 with the record's v*(0) on each footing "
         "(668.53 km/s canonical, 807.93 km/s alt). The frozen words in pa9.out (v* = 669 km/s on both) stand; "
         "these rows are printed beside them."]
for foot, vkms, tag in RUNS:
    txt = open(os.path.join(HERE, "pa9_d2_%s.out" % tag)).read().split("================ [")
    blk = [b for b in txt if b.startswith(foot + "]")]
    assert len(blk) == 1, foot
    lines.append("")
    lines.append("v* = %.2f km/s, footing %s (from pa9_d2_%s.out):" % (vkms, foot, tag))
    for ln in ("================ [" + blk[0]).splitlines():
        if ln.startswith(keep):
            lines.append(ln)
lines += ["", FOOTER]
open(os.path.join(HERE, "pa9_d2.out"), "w").write("\n".join(lines) + "\n")
print("\n".join(lines))
