"""SDR1, letter runs, control: a body whose own stars hold it (1e6 Msun within 20 pc) must live through the host's push, though it loses its calm charge; Draco's orbit. python3 -B sdr1_push_control.py"""
import numpy as np, sdr1_orbits as o, sdr1_body as b
from sdr1_push import Letter
z = [z for z in o.satellites() if z["name"] == "draco_1"][0]; H = Letter("canonical"); P = o.arrival(o.follow(z["X"], z["V"], H, 75.), H); t = o.table(P, H, 75.); t[:, 5:8] += t[:, 8:11]; L = []
b.build(); r = b.run(1e6, .02, 5., t, "canonical", N=3000, light=True, push=True)
L.append("stars of 1e6 Msun within 20 pc: size %.2f, spread %.2f of the start, own calm charge left %.2f" % (r["size"], r["sig"] / r["start"], r["own"]))
print(L[-1]); open("sdr1_push_control.out", "w").write("\n".join(L) + "\n")
