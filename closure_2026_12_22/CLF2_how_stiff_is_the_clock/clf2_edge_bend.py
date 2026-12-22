"""CLF2 control 8: the bend of a disc whose own standing region ends at 10 disc lengths instead of 150. python3 -B clf2_edge_bend.py. No data. CLF1's ring solver (lam 0, form B's equation), the even outside pull set on the outer rim. Rim at 150, 20, 10 and 7 R_d; q as at the discs."""
import sys, os, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); C1 = os.path.join(os.path.dirname(HERE), "CLF1_does_the_clock_fall"); src = open(C1 + "/clf1_ring.py").read().split('\nif __name__ == "__main__":')[0]; g = {"__name__": "g", "__file__": C1 + "/clf1_ring.py"}; exec(compile(src, "ring", "exec"), g); bend, L_, MESH = g["bend"], g["_L"], g["MESH"]; Mesh = g["Mesh"]
q = float(sys.argv[1]); out = []
for rim in (150.0, 20.0, 10.0, 7.0): L_.clear(); m = dict(MESH); m["nr"] = max(110, int(round(MESH["nr"] * np.log(rim / 0.003) / np.log(150 / 0.003)))); m["nt"] = 100; m["r1"] = rim; out.append(bend(Mesh(**m), q, 0.0, 0.2)[0])
print(f"q {q:g}: bend per unit pull with the rim at 150, 20, 10, 7 R_d: " + ", ".join(f"{b:+.5f}" for b in out) + "; over the first: " + ", ".join(f"{b/out[0]:.3f}" for b in out[1:]), flush=True)
