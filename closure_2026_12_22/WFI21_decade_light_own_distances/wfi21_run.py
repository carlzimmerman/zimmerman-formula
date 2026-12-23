"""WFI21 step 3: WFI7's own later steps on the new sums. python3 -W ignore -B wfi21_run.py excess | extra | forecast | checks | mutate | real | rival. The programs are WFI7's files, run as they stand but for the replacements listed here, each of which must hit once."""
from wfi21_lib import *; import shutil
GR = [("""nzs = 0. if nm == "kids" else abs(Run(Sky(nm, "b"), sim).f()[0] - M["f"][0]) / 2""", """nzs = abs(Run(Sky(nm, "u"), sim).f()[0] - Run(Sky(nm, "d"), sim).f()[0]) / 2"""),        # the authors' errors in place of two assumed shapes
      ("shape of the source redshifts {nzs", "errors of the source redshifts {nzs"), ('("other shape of the source redshifts", lambda', '("WFI7\'s borrowed distances", lambda'),
      ("""("hiding as on KiDS", lambda: Run(Sky(nm, "k"), sim))""", """("hiding as on KiDS", lambda: Run(Sky(nm, "k"), sim)), ("source means lower by two errors", lambda: Run(Sky(nm, "s"), sim))"""),
      ("""(("north", sky.fresh), ("south", ~sky.fresh))""", """(("NEW PART", sky.unread), ("old part", ~sky.unread), ("north", sky.fresh), ("south", ~sky.fresh))""")]
if __name__ == "__main__":
    mode = sys.argv[1]; shutil.copy(os.path.join(H7, "wfi7_kids_real.json"), WORK)
    if mode == "excess": sys.argv = ["wfi7_new.py", mode]; load("wfi7_new.py")
    elif mode == "extra":
        nf, ns = np.load(os.path.join(STORE, "nshape.npy")); m = mask(); gs = grids(); LB = SH.ctypes.CDLL(os.path.join(STORE, "wfi7_loop.so")); SH.NT = 6; sys.argv = ["wfi7_new.py", mode]
        # WFI7's join() has no cap in its arguments: here the lens weights of the two caps' distances, 0.8 north and 0.2 south (they differ by less than 0.5 per cent)
        load("wfi7_new.py", sources=lambda *a, **k: (np.zeros((6, 1)), nf), sky=lambda x: m, split=lambda x: gs, lib=lambda: LB, bend=lambda z, b, s: .8 * kfac(z, b, "n") + .2 * kfac(z, b, "s"))
    elif mode == "rival": sys.argv = ["wfi7_rival.py", "x", "x"]; load("wfi7_rival.py", stop="# 3. DECADE's near")
    else: sys.argv = ["wfi7_grade.py", "new", mode]; load("wfi7_grade.py", edits=GR)
    for e in ("out", "json"):
        f = os.path.join(WORK, f"wfi7_{'' if mode == 'rival' else 'new_'}{mode}.{e}")
        if os.path.exists(f): shutil.copy(f, os.path.join(H21, f"wfi21_{mode}.{e}"))
