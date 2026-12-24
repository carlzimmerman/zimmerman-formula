"""Beside the known answers: does a halo that breaks all at once keep its energy (motion + stars + its own pull)?"""
from halolib import *
js = [job("steps", .5, .05, 0, broken=True, T=(3.2,)), job("half_steps", .5, .05, 0, broken=True, T=(3.2,), dtf=.5)]
r = subprocess.run([binary(), starfile(4)[0], "chk"], input="\n".join(js) + "\n", capture_output=True, text=True)
print(r.stderr.strip())
