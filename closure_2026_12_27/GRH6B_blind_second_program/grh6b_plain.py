"""Known answer 1 for clusters: GWP14's cluster program and this lane's, both built without the compiler's freedom to reorder sums, on the X-COP-like body, history 0.4, canonical, GWP14's law.  python3 -W ignore -B grh6b_plain.py new|old FILE
Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled."""
import json; from grh6b_lib import *; import grh6b_lib as B
which = sys.argv[1]; big = B.BIG + "/plain_" + which; os.makedirs(big, exist_ok=True); P.BIG = big; P.change = B.change if which == "new" else B.c14
if which == "old": P.MEET = W.MEET
x = P.build("gwp_cluster.c", "cl.dylib", []); y = NEW[0]
for k in ("gwp_run", "sct_now", "th_now", "tr_now", "node_calm", "node_y", "node_q", "node_n", "al_now", "y_now", "cf_now", "wmx", "warm", "rbr", "books_lost", "books_thrown", "books_pool") + (("st_now", "sh_r", "sh_a", "h_now", "vc2_now", "npu_now") if which == "new" else ()): getattr(x, k).restype = getattr(y, k).restype
x.books_reset.argtypes = [C.c_ulonglong]; P.NEW = S.NEW = W7.NEW = B.NEW = (x, NEW[1])
if which == "new": z = cluster("xcop", "canonical", .4, **OLD14)
else: P.law = lambda x, o: (put(x, KX=500. * CM2G, GRAZE=.15, BORN=1., BOUNCE=0., BOOK=1., WB=900., REST=0., CHAIN=1., BINS=1., FREES=0., POW=1., FIXL=1.), x.meet0()); z = P.cluster("xcop", "canonical", .4)
json.dump(z["q"], open(sys.argv[2], "w"))
