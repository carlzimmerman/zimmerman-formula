"""Extra density for the part of the l=2 light that the outer-shape factor multiplies: rho_2 x ramp, ramp = 0 inside 1.5, 1 beyond 6 half-light radii, linear in log radius.
The l=2 response is linear, so shape(F) = shape(1) + (F-1) shape(ramp). usage: w_ramp.py P|gauss|poisson OUTSTEM n4 [n6 n2.5]"""
import sys, os, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../HFL2_window_law_halo_shape/blind'))
import w_tab as W
from w_tab import *
base = W.light
ramp = lambda x: np.clip(np.log(x/1.5)/np.log(4.), 0, 1)
def light_ramp(n): r0, r2, m = base(n); return r0, r2*ramp(L.x), m
if __name__ == '__main__':
    W.light = light_ramp
    for n in sys.argv[3:]:
        t = time.time(); x, o = W.tab(sys.argv[1], n, np.exp(ET)); np.savez(f'{sys.argv[2]}_{sys.argv[1]}_ramp_{n}.npz', x=x, o=o, et=ET); print(sys.argv[1], n, round(time.time()-t), flush=True)
