"""PART-053: does the rescaling anomaly give D = E/(1+E)?  a = N g^2/(8 pi^2)."""
import math
END="Adopts nothing. kappa = 1/2 FITTED; not theory closed."
print("A. Shifman-Vainshtein: 1/a_h = 1/a + ln a + C.  D = a_h, E = a, against the law 1/D = 1/E + 1")
def D(E,C=0.): return 1/(1/E+math.log(E)+C)
print("      E      D(C=0)   law D    g_N/a0 = E-D (C=0)   law g_N/a0")
for E in (0.01,0.1,0.5,1.,2.,10.): print(f"   {E:6.2f}  {D(E):.5f}  {E/(1+E):.5f}   {E-D(E):+.5f}            {E*E/(1+E):.5f}")
print("   ordinary matter would have to weigh less than nothing for every E < 1")
print("   with a constant C the sign turns at E = exp(-C):", ", ".join(f"C={C}: {math.exp(-C):.4f}" for C in (1,2.3,5)))
print("B. The relation gives the known running: da/dt from d(1/a_h)/dt = 3, against 3 a^2/(1-a) downwards")
def inv(y):  # solve 1/a + ln a = y, a<1
    lo,hi=1e-6,1.
    for _ in range(200):
        m=(lo+hi)/2
        if 1/m+math.log(m)>y: lo=m
        else: hi=m
    return lo
for a in (0.05,0.2,0.5):
    y=1/a+math.log(a); h=1e-5
    print(f"   a={a}: numeric {(inv(y+3*h)-inv(y-3*h))/(2*h):+.6f}  formula {-3*a*a/(1-a):+.6f}")
print("C. Where E/(1+E) does come from: one-loop running alone, 1/D = 1/E + C, over a stretch C")
for C in (0.5,1.,2.): print(f"   C={C}: D(E=1) = {1/(1+C):.4f}, greatest D = {1/C:.2f}")
print("   (C can be taken into the unit of a0; it is a length of running somebody chooses)")
print("D. Energy: unbroken supersymmetry gives V = 0, so s = 0 and no kappa.")
print("   What one gets by simply calling 8 pi^2/N the number s:")
for N in (1,2,3,4,5): 
    k=math.sqrt(4*math.pi/(8*math.pi**2/N)); print(f"   N={N}: s={8*math.pi**2/N:6.2f} kappa {k:.3f} / {k/1.21:.3f}   sqrt(N/2pi) = {math.sqrt(N/2/math.pi):.3f}")
print(f"   kappa = 1/2 would need N = {2*math.pi/4:.3f}")
print(END)
