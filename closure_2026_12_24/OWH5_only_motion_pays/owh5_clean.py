"""OWH5, heavy pairs: the miss at the last printed time at which the energy had strayed by less than 0.05 so far, beside the vote; thought of after the vote. Writes nothing: python3 -B owh5_clean.py > owh5_clean.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import glob, os, re, sys
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "_external_data", "owh5", "runs", "")
for f in sorted(glob.glob(R + "vote_*_1e1[01]_*.txt")):
    last = None; n = 0; tmax = 0
    for l in open(f):
        m = re.match(r"t (\S+) apart (\S+) marks (\d+) (\d+) energy strays (\S+) .*\| miss (.*)", l)
        if not m: continue
        t = float(m[1]); tmax = t
        if abs(float(m[5])) >= .05: n = 1
        if not n: last = (t, float(m[2]), int(m[3]), int(m[4]), float(m[5]), [float(x) for x in m[6].split()])
    t, d, a, b, e, q = last
    w = max(q[:10], key=abs)
    print("%-28s clean to %.2f of %.2f Gyr: worst %+.3f of ten, apart %.0f kpc, left %d/%d, strays %.4f | %s" % (os.path.basename(f)[:-4], t, tmax, w, d, a, b, e, " ".join("%+.2f" % x for x in q)))
