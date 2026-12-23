"""tau_up of the frozen rules: a galaxy that still gathers ordinary matter outgrows its halo. Information only; kappa = 1/2 FITTED; footings never pooled.
Law g^2/(a0+g) = g_N at an inner pull; today's inner pull 0.1 a0 (two readings: the ordinary pull, or the whole pull). M_b grows evenly from zero at t = 0 to today, 13.8 Gyr; place fixed; halo on the law at 1 Gyr; dM/dt = (M_law - M)/tau."""
import math,os
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
G=6.674e-11; f=open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"parts/rs_tauup.out"),"w")
def extra(gN,a0): return math.sqrt(gN*gN/4+gN*a0)-gN/2          # g - gN from the law
def lag(tau,a0,gn0,t0=0.):
    gN=lambda t:gn0*a0*(t-t0)/(13.8-t0); s=solve_ivp(lambda t,y:[(extra(gN(t),a0)/a0-y[0])/tau],(1,13.8),[extra(gN(1.),a0)/a0],rtol=1e-10,atol=1e-13); g=gn0*a0
    return math.log10((g+extra(g,a0))/(g+s.y[0,-1]*a0))
def say(*a): print(*a); print(*a,file=f)
for ft,a0 in (("canonical",9.3603e-11),("alt",1.1312e-10)):
    for nm,y in (("ordinary pull 0.1 a0",.1),("whole pull 0.1 a0",.01/1.1)):
        try: tu=brentq(lambda t:lag(t,a0,y)-.068,.01,500)
        except ValueError: tu=float("inf")
        say(ft,nm,"tau_up = %.2f Gyr"%tu,"; lag in dex at tau 0.3, 1, 3, 10 Gyr:",[round(lag(t,a0,y),4) for t in (.3,1,3,10)],"most (halo frozen since 1 Gyr) %.3f"%lag(1e6,a0,y))
