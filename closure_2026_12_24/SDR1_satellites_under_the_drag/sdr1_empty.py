"""SDR1, control asked for after the result (ADDENDUM_1.md): each satellite of the vote with its own table of times, but nothing around it: no host charge, no drag, no push. Whatever breaks here is broken by the program.
python3 -B sdr1_empty.py FOOTING PART OF -> sdr1_empty_FOOTING_PART.jsonl. Information only; adopts nothing; kappa = 1/2, 5.41 FITTED."""
import sys, json, os; sys.dont_write_bytecode = True
f, p, n = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]); sys.argv = ["x"]
import sdr1 as S
HERE = os.path.dirname(os.path.abspath(__file__)); out = open("%s/sdr1_empty_%s_%d.jsonl" % (HERE, f, p), "w")
real = S.b.run
def empty(Ms, Rh, sig, tab, foot, **kw):
    t = tab.copy(); t[:, 1] = 0.; t[:, 5:] = 0.; return real(Ms, Rh, sig, t, foot, **kw)
S.b.run = empty
for i, z in enumerate(S.o.satellites()):
    if i % n != p: continue
    r = S.one(z, f, {}); out.write(json.dumps(r) + "\n"); out.flush()
