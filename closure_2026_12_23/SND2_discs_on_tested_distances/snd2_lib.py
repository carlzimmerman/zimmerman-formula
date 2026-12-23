"""SND2: distances of supernovae and discs from the map of snd2_map.py, spread 300 km/s (picked on made-up skies). Mpc for h = 0.7."""
import os, sys; HERE_ = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [HERE_, os.path.join(HERE_, "..", "SND1_supernova_distances_in_crowds")]; from snd1_lib import *; import snd2_map as S; HERE = HERE_; OUT.clear(); MP = S.Map.__new__(S.Map); z_ = np.load(S.PUB + "/map.npz"); MP.v, MP.d, MP.beta, MP.vext = z_["v"], z_["d"], S.BETA, S.VEXT
def mapratio(ra, dec, cz_cmb, sig=300., beta=None): return MP.distance(B.unit(ra, dec), np.asarray(cz_cmb, float), sig=sig, beta=beta) - np.log10(np.asarray(cz_cmb, float) / 100.)   # log10 of map distance over cz / H0
def save(name): open(os.path.join(HERE, name), "w").write("\n".join(OUT) + "\n")
