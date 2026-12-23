"""WLS1 amendment A1: the frozen reading (wls1_grade.py real, unchanged) with the random points put through the lenses' own rule. python3 -W ignore -B wls1_a1.py sight | both | part1
sight: empty places that pass part 2 of the rule (gives the word); both: places that pass both parts (its row "nothing taken off for around" is the one to read); part1: lenses alone by part 1 only, plain random points"""
import sys; tag = sys.argv[1]; import wls1_lib as L; from wls1_lib import *; Old = L.Field; HERE = os.path.dirname(os.path.abspath(__file__))
class Field_(Old):
    def __init__(F, reps=(("main", range(4), True), ("far", (2, 3), True), ("near", (0, 1), True), ("norep", range(4), False)), forecasts=True):
        super().__init__(reps, forecasts)
        if tag == "part1": p = np.load(SW + "/part1.npy"); o = F.d.old.values; F.set = np.where(p, np.where(o, 1, 0), np.where(o, 3, 2)); return
        for sk in SKY:
            f = [np.load(q) for q in sorted(glob.glob(f"{SW}/places_{tag}_{sk}_*_2.npz"))]; I = np.concatenate([q["I"] for q in f]); R = np.concatenate([q["R"] for q in f], 1); z = F.z[I]; A = F.Q["main", sk][0]; j = np.searchsorted(A, I); assert (A[j] == I).all() and np.isin(np.flatnonzero(F.d.lone & F.d[sk]), I).all()
            for t, bins, _ in reps:
                if sk == "kids": r = R[0][:, :3].astype(float); r[:, :2] *= np.interp(z, KC["GR"], KC["cal"])[:, None, None]
                else: r = W21.join(R, z, N.con(F.ra[I]), bins=bins, dz=.15)[:, :3]
                A, o, r0 = F.Q[t, sk]; r1 = r0.copy(); r1[j] = r; F.Q[t, sk] = A, o, r1
L.Field = Field_; s = open(os.path.join(HERE, "wls1_grade.py")).read(); a = 'f"wls1_{mode}.out"'; assert s.count(a) == 1; sys.argv = ["wls1_grade.py", "real"]; exec(compile(s.replace(a, f'"wls1_a1_{tag}.out"'), "wls1_grade", "exec"), {"__name__": "__main__", "__file__": os.path.join(HERE, "wls1_grade.py")})
