"""Do the largest ripples of s3 really stop, or is it the grid?  Same equations, finer grids; what is it that stops them."""
import sys; N=int(sys.argv[1]); LIM=float(sys.argv[2])
import numpy as np
sys.argv=[sys.argv[0],str(N)]
src=open('s3_large.py').read().replace("> 45:","> %g:"%LIM).replace("6*per0","2*per0").split("if __name__")[0]
exec(src)
for E0,av,ap in ((0.3,0,0.75),(0.3,0,0.9),(0.3,0.9,0),(10.,0,0.6)):
    t=np.pi/4; D=float(Dof(E0)); Dp=1/(1+E0)**2+EPS; beta=E0*D; K=(E0/D+1/Dp)/2; per0=2*np.pi/np.sqrt((beta+E0*D/2)*K/(E0**2/2))
    s,e=run(E0,t,beta,av,ap,2*per0)
    if s is None or s=='slow': print(N,E0,av,ap,'none' if s is None else 'slow',flush=True); continue
    Z=D*np.sin(t); q=Z+s.y[N:]; sp=np.abs(np.fft.rfft(s.y[N:],axis=0)); tail=(sp[N//4:N//3+1].max(0)/sp[1:].max(0))[-1]
    ok=np.where(np.abs(e[:,0]/e[0,0]-1)<1e-3)[0][-1]
    print(f"N={N} E={E0} slope {av} flux {ap}: ran {s.t[-1]/per0:.4f} periods, status {s.status}; energy {e[0,0]:.5f} -> {e[-1,0]:.5f}, good to 1e-3 until {s.t[ok]/per0:.4f}; there largest slope {e[ok,1]:.4f}, least q/Z {q[:,ok].min()/Z:.4f}, at end {e[-1,1]:.4f} {q[:,-1].min()/Z:.4f}; short-wave share at end {tail:.1e}",flush=True)
