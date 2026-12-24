"""GWP12, departure D2: the row "places, nodes and steps half as wide" for clusters and groups, made again with room for 1400 field nodes.
The program has room for 700. With nodes 1.5 per cent apart the grid ended at 336 kpc, the outer body never fell in, and nothing complained. Only that number is changed.
  python3 -W ignore -B gwp12_fine.py N      the void files are kept in _external_data/gwp12/cl_void. Information only; adopts nothing."""
import sys, os, json, time; from concurrent.futures import ProcessPoolExecutor
import gwp12_lib as P; from gwp12_lib import *
c0 = P.change; P.change = lambda name, s: rep(c0(name, s), "#define NN 700", "#define NN 1400"); BIN = BIG + "/room"; os.makedirs(BIN, exist_ok=True); P.BIG = BIN
NEW = P.NEW = P.build("gwp_cluster.c", "cl12r.dylib", ["-ffast-math"]), P.build("gwp_galaxy.c", "gal12r.dylib", [])
NEW[0].gwp_run.restype = C.c_long; NEW[1].slow.argtypes, NEW[1].slow.restype = P.OLD[1].slow.argtypes, C.c_long; NEW[1].sg_now.restype = C.POINTER(C.c_double)
for x in NEW:
    x.sct_now.restype = C.c_double; x.books_reset.argtypes = [C.c_ulonglong]; x.th_now.restype = C.POINTER(C.c_int)
    for k in ("tr_now", "node_calm", "node_y", "node_q", "node_n", "al_now", "y_now", "cf_now", "wmx", "warm", "rbr"): getattr(x, k).restype = C.POINTER(C.c_double)
    for k in ("books_lost", "books_thrown", "books_pool"): getattr(x, k).restype = C.c_double
S.NEW = NEW; import gwp12 as W; ROOM = BIG
def one(a):
    p = ROOM + "/cl/" + "_".join(("%g" % x if isinstance(x, float) else str(x)) for x in a[1:]) + ".json"; v = p.replace("/cl/", "/cl_void/"); os.makedirs(os.path.dirname(v), exist_ok=True)
    if not os.path.exists(v): os.replace(p, v)
    if not os.path.exists(p): t = time.time(); o, half = W.opts(a[1], a[4]); z = P.cluster(a[2], a[1], a[3], nodes=1.5, **o); z["sec"] = time.time() - t; json.dump(z, open(p + ".tmp", "w")); os.replace(p + ".tmp", p)
    return a, json.load(open(v))["q"], json.load(open(p))["q"]
if __name__ == "__main__":
    with ProcessPoolExecutor(int(sys.argv[1])) as ex:
        for a, u, q in ex.map(one, W.c_("canonical", W.KD + W.GR, (.4,), "fine") + W.c_("alt", W.KD + W.GR, (.4,), "fine")): print("%s %s: K/law at 100, 200, 300, 1000 kpc: void %s; now %s" % (a[1], a[2], " ".join("%.2f" % u[j] for j in (1, 3, 4, 7)), " ".join("%.2f" % q[j] for j in (1, 3, 4, 7))), flush=True)
