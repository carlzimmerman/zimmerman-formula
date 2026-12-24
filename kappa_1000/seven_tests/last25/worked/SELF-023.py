"""SELF-023: critical ratio of settling to free-fall time for a condensing blob in a layered medium."""
import numpy as np
np.seterr(all="ignore")
END="Adopts nothing. kappa = 1/2 FITTED; not theory closed."
gam=5/3
Nt=np.sqrt(2*2*(gam-1)/gam)   # N_buoyancy * t_ff ; rho, P ~ r^-2, t_ff=sqrt(2r/g)
print(f"buoyancy frequency x free-fall time = {Nt:.4f}")
def gr(R):  # R=t_TI/t_ff ; blob: d'=d/t_TI - N^2 z, z'=d (scaled)
    e=np.linalg.eigvals(np.array([[1/R,-Nt**2],[1,0]])); return e.real.max(),abs(e.imag).max()
print("t_TI/t_ff   growth x t_ff   swing x t_ff")
for R in (.1,.3,.39,.4,1,5,10,30): a,b=gr(R); print(f" {R:6.2f}   {a:10.4f}   {b:10.4f}")
lo,hi=.01,10
for _ in range(80):
    m=(lo+hi)/2
    if gr(m)[1]>1e-7: hi=m
    else: lo=m
Rc=1/(2*Nt)
print(f"growth never stops; it only changes from sinking to swinging at t_TI/t_ff = {Rc:.4f} (search: {hi:.4f})")
print(f"meetings lose rho^2 T: heat put in evenly by volume gives t_TI = gamma t_cool, so t_cool/t_ff = {Rc/gam:.4f}; heat put in by mass gives no growth at all")
f=np.sqrt(3/(4*np.pi)); print(f"sqrt(2r/g) with g = H_L^2 r: {f:.4f}/sqrt(G rho)")
print("ratio N     kappa=1/N can/alt    kappa=1/(N x 0.4886) can/alt")
for N in (Rc/gam,Rc,1,2,5,10,30): print(f" {N:7.3f}   {1/N:7.3f}/{1/N/1.21:.3f}      {1/N/f:7.3f}/{1/N/f/1.21:.3f}")
c=2.998e8; yr=3.156e7
for n,a0 in (("canonical",9.36e-11),("alt",1.131e-10)): print(f"c/a0 {n}: {c/a0/yr/1e9:.0f} Gyr")
print(END)
