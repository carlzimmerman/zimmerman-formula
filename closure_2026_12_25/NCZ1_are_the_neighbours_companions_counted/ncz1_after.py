"""NCZ1 after the word, no votes: the side towards the neighbour against the side away from it; CGS1's worrying hosts with a big neighbour at 500 to 700 kpc. python3 -W ignore -B ncz1_after.py sides | place | wide
Information only; adopts nothing; kappa = 1/2, 5.41 and L* FITTED; footings never pooled."""
import os, sys; HERE_ = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE_); from ncz1 import *; part = sys.argv[1]; s = Sky(iso=300.) if part == "wide" else Sky(); d = np.hypot(*s.B["X"].T); k = abs(s.B["dv"]) < 1000; o = np.flatnonzero(k)[np.argsort(-d[k], kind="stable")]; near = np.full(len(s.u), 9999.); XN = np.zeros((len(s.u), 2)); near[s.B["h"][o]] = d[o]; XN[s.B["h"][o]] = s.B["X"][o]; dn = near[s.inv]; to = (s.X * XN[s.inv]).sum(1) > 0; al = np.ones(len(s.i), bool)
def tell(lab, *subs, n=60):
    rg = np.random.default_rng(1); nh = len(s.u); f = lambda w=None: np.array([s.b(w=w, sub=q) for q in subs]); b = f(); D = np.array([f(np.bincount(rg.integers(0, nh, nh), minlength=nh)[s.inv] + 1e-9) for _ in range(n)]); e = D.std(0); t = "; ".join("%d: %+.3f +- %.3f" % (q.sum(), v, a) for q, v, a in zip(subs, b, e)); P("   %-62s %s%s" % (lab, t, "; second less first %+.3f +- %.3f" % (b[1] - b[0], (D[:, 1] - D[:, 0]).std()) if len(subs) > 1 else ""))
P("slope b as read (the law should read +0.016, halos by star mass -0.045 to -0.059); companions: slope")
if part == "sides":
    for lab, q in (("nearest big neighbour within 1 Mpc", dn < 1000), ("1 to 2 Mpc", (dn >= 1000) & (dn < 2000)), ("within 3.2 Mpc", dn < 3200)): P("%s: companions on the side towards it %d, away %d" % (lab, (q & to).sum(), (q & ~to).sum())); tell("side away; side towards", q & ~to, q & to)
if part == "place":
    q = (dn >= 500) & (dn < 700); tell("neighbour at 500 to 700 kpc: all; outside zones", q, q & ~s.m1); tell("all other hosts: all; outside zones", ~q, ~q & ~s.m1); tell("no big neighbour within 1 Mpc: all; outside zones", dn >= 1000, (dn >= 1000) & ~s.m1); tell("neighbour at 500 to 700 kpc: side away; side towards", q & ~to, q & to)
if part == "wide":
    q = (dn >= 300) & (dn < 500); tell("lone to 300, neighbour at 300 to 500 kpc: all; outside zones", q, q & ~s.m1); tell("the same: side away; side towards", q & ~to, q & to); q = dn >= 500; tell("lone to 300, neighbour beyond 500 kpc: all; outside zones", q, q & ~s.m1)
save("ncz1_after_" + part)
