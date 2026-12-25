"""LOV1: leftover speeds of RFS1's radio discs, distances 20 to 300 Mpc. No companion is opened here."""
import sys, os, pickle; sys.dont_write_bytecode = True; ft, how, lo, hi, p = sys.argv[1:6]; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "closure_2026_12_23", "RFS1_speed_through_the_cosmos")); from rfs1_lib import sets
pickle.dump([dict(tag=q.tag, u=q.u, D=q.D, e=q.e, sp=q.sp, cz=q.d.cz.values, inc=q.d.inc.values, mb=q.d.mb.values, x=q.d.x.values) for q in sets(ft, how=how, lo=float(lo), hi=float(hi))], open(p, "wb"))
