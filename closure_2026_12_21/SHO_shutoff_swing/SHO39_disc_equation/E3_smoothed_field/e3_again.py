"""the best fixed length once more after the shared fit changed at 21:11, and with no mass-to-light gradient. python e3_again.py"""
import e3_core as E, s39_try as Y
for l in (.1,.3): Y.score(f"E3_smooth_l{l} again",Y.load(f"E3_smooth_l{l}"),"E3 fixed",constants=f"l = {l} kpc",log="E3")
Y.score("E3_smooth_l0.3 no gradient",Y.load("E3_smooth_l0.3"),"E3 fixed",constants="l = 0.3 kpc, gam 0",log="E3",gam=0.)
