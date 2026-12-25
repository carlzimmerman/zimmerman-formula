"""FDS1: MWF1's Milky Way at the centre of its priors, written out ring by ring from MWF1's own program (read only), and MWF1's own exact field for it: the reference of known answer 1.
python3 -B fds1_matter.py -> _external_data/fds1/matter.txt (R z mass, both sides of the plane together), fds1_matter.out. Information only; adopts nothing; kappa = 1/2 and 5.41 FITTED; footings never pooled"""
import importlib.util, os, sys
import numpy as np
H = os.path.dirname(os.path.abspath(__file__)); REPO = os.path.abspath(H + "/../.."); E = REPO + "/_external_data/fds1"; os.makedirs(E, exist_ok=True)
s = importlib.util.spec_from_file_location("mwf1_field", H + "/../MWF1_milky_way_with_free_ordinary_matter/mwf1_field.py"); F = importlib.util.module_from_spec(s); s.loader.exec_module(F)
P = (2.6, 33.1, 1.3e10, 1.); O = []; say = lambda x: (print(x), O.append(x))
gr = F.grid(); M = np.asarray(F.mix(P)); say("cells %s; sum of the map %.4e" % (M.shape, M.sum()))
import inspect; print(inspect.getsource(gr.cell_mass)); print("G", F.G, "ACC", F.FB.ACC)
np.save(E + "/map.npy", M); np.savez(E + "/grid.npz", Rc=gr.Rc, zc=gr.zc, dR=gr.dR, dz=gr.dz)
for f in F.FT:
    a = F.reads(F.field(M, F.A0[f])); say("%s speeds at 8.122 20 50 kpc: %s km/s; down at 1.1 kpc, %s" % (f, " ".join("%.2f" % np.sqrt(r * v) for r, v in zip(F.RIN, a[:3])), " ".join("%.2f" % v for v in a[14:25]))); np.save(E + "/mwf1_%s.npy" % f, a)
a = F.reads(F.field(M)); say("ordinary matter alone: %s; %s" % (" ".join("%.2f" % np.sqrt(r * v) for r, v in zip(F.RIN, a[:3])), " ".join("%.2f" % v for v in a[14:25]))); np.save(E + "/mwf1_newton.npy", a)
open(H + "/fds1_matter.out", "w").write("\n".join(O) + "\n")
