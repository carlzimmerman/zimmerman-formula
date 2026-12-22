"""What mass the Local Group may have under T2, and the counted sum. python3 -W ignore edge2.py"""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[HERE,os.path.join(HERE,"..","..","BLW_window_law","BLW6_with_cold")]; sys.dont_write_bytecode=True
import blw6_lib as L6; from edge import *
mw,m31=6e10,1.1e11; a,b=L6.m200(mw),L6.m200(m31); print("counted halos: Milky Way %.2e, Andromeda %.2e, sum %.2e; ordinary matter %.1e"%(a,b,a+b,mw+m31))
print("which M gives 0.93, 1.09 (one error up), 1.25 (two up) Mpc today?")
def inv(R,**k):
    lo,hi=1e10,3e13
    for _ in range(26):
        m=math.sqrt(lo*hi); lo,hi=(m,hi) if edge(m,**k)[0]<R else (lo,m)
    return m
for lab,k in (("Newton",dict(a0=1,sig=0,t2=False)),("canonical 0.03",dict(a0=A0["canonical"],sig=.03)),("canonical 0.05",dict(a0=A0["canonical"],sig=.05)),("alt 0.05",dict(a0=A0["alt"],sig=.05))): print("%-15s"%lab,["%.2e"%inv(R,**k) for R in (.93,1.09,1.25)],"| R0 for the counted sum: %.2f"%edge(a+b,**k)[0],flush=True)
