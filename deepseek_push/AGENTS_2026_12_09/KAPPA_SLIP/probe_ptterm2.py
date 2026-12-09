#!/usr/bin/env python3
"""Probe: stress of L=-(g/2)(D.P)^2 by NUMERICAL variation of the discrete
spherical action w.r.t. A_i and B_i.  Return T^r_r, T^th_th, trace, vs g Theta^2."""
import numpy as np

N = 401
r = np.linspace(0.05, 5.0, N)
dr = r[1]-r[0]
# a smooth test configuration
A = 1.0 + 0.1*np.exp(-r**2)      # g_rr
B = 1.0 + 0.05*np.exp(-r**2)     # g_thth / r^2
P = 1.0 + 0.3*np.exp(-r**2)      # P^r

def Theta(A, B, P):
    S = np.sqrt(A)*B
    F = r**2*S*P
    Fp = np.gradient(F, dr, edge_order=2)
    return Fp/(r**2*S)

def action(A, B, P, gam=1.0):
    Th = Theta(A, B, P)
    integ = r**2*np.sqrt(A)*B**2*Th**2      # r^2 sqrt(A B^2) = r^2 sqrt(A) B
    return -0.5*gam*4*np.pi*np.sum(integ)*dr

i = N//2
eps = 1e-6
S0 = action(A, B, P)
# dS/dA_i
Ap = A.copy(); Ap[i] += eps
Am = A.copy(); Am[i] -= eps
dSdA = (action(Ap,B,P)-action(Am,B,P))/(2*eps)
Bp = B.copy(); Bp[i] += eps
Bm = B.copy(); Bm[i] -= eps
dSdB = (action(A,Bp,P)-action(A,Bm,P))/(2*eps)
sq = np.sqrt(A[i])
T_rr = -dSdA*A[i]/(r[i]**2*sq*B[i])
T_tt = -dSdB*B[i]/(r[i]**2*sq*B[i])
Th = Theta(A,B,P)[i]
print(f"at r={r[i]:.3f}: A={A[i]:.6f} B={B[i]:.6f} P={P[i]:.6f} Theta={Th:.6f}")
print(f"  T^r_r  = {T_rr:.8f}   (g Theta^2 = {Th**2:.6f})")
print(f"  T^th_th= {T_tt:.8f}")
print(f"  ratio T^r_r/T^th_th = {T_rr/T_tt:.6f}")
print(f"  trace  = {T_rr+2*T_tt:.8f}   / (g Theta^2) = {(T_rr+2*T_tt)/Th**2:.6f}")
print(f"  T^r_r/(g Theta^2) = {T_rr/Th**2:.6f};  T^th_th/(g Theta^2) = {T_tt/Th**2:.6f}")
