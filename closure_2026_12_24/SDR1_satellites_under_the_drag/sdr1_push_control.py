"""SDR1, letter runs, control: a body whose own stars hold it (1e6 Msun within 5 pc) must live through the host's push, though it loses its calm charge; Draco's orbit. python3 -B sdr1_push_control.py"""
import numpy as np, sdr1_orbits as o, sdr1_body as b
from sdr1_push import Letter
z = [z for z in o.satellites() if z["name"] == "draco_1"][0]; H = Letter("canonical"); P = o.arrival(o.follow(z["X"], z["V"], H, 75.), H); t = o.table(P, H, 75.); t[:, 5:8] += t[:, 8:11]; t = t[t[:, 0] < .15]; L = ["Written after a first try with 20 pc, where the calm charge gives about a third of the pull: that body swelled 4 times when the charge was torn away, as it should lose something, so it was no clean control."]
b.build(); r = b.run(1e6, .005, 5., t, "canonical", N=600, light=True, push=True)
L.append("stars of 1e6 Msun within 5 pc, 0.15 Gyr: size %.2f, spread %.2f of the start, own calm charge left %.2f" % (r["size"], r["sig"] / r["start"], r["own"]))
print(L[-1]); open("sdr1_push_control.out", "w").write("\n".join(L) + "\n")
