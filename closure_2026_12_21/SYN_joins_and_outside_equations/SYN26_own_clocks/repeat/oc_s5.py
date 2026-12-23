"""S5: heat, self-pull energy and push energy of one clock, for the three galaxies of SYN25. Erg. All held charge X M inside the resting edge."""
import numpy as np
G=43007.1;E=1e10*1.989e33*1e10;r=np.geomspace(1e-3,3e5,400001);I=lambda y:float(np.sum((y[1:]*r[1:]+y[:-1]*r[:-1])/2*np.diff(np.log(r))))
print("K = heat from the virial theorem, W = self-pull energy (size), B = Int r g_b dq (ordinary matter's part of the virial), U = push energy of one clock, Vb = energy in the pull of ordinary matter\nshape: law = at the resting radii; nfw = same charge, 1/(r (r+c)^2), c = edge/8, cut at the edge; big = nfw stretched so that its edge is the ball of 200 times critical (H0 70)\nneed = [energy of the cold rest state with one clock] - [energy of the hot halo without a push]; negative: the change can pay for the clock out of its own energy when the charge is free to move to the rest radii")
for ft,a0 in(("canonical",9.3603e-11*3.0857e13),("alt",1.1312e-10*3.0857e13)):
    for M,rh,X in((.1,2.,20.),(2.,4.,12.),(10.,8.,9.)):
        a=rh/(1+2**.5);gb=G*M/(r+a)**2;D=-gb/2+np.sqrt(gb**2/4+gb*a0);Q=D*r*r/G;edge=np.interp(X*M,Q,r);QL=np.minimum(Q,X*M)
        def en(q):
            dq=np.gradient(q,r);d=G*q/r**2;x=d/a0;W=I(d*d*r*r)/(2*G);B=I(dq*r*gb);Vb=I(dq*G*M/(r+a));U=I(np.where(x<1,-x-np.log(1-np.minimum(x,.999999999)),np.inf)*a0**2*r*r)/G if x.max()<1 else np.inf;return W,B,Vb,U,x.max()
        def nfw(e,c):f=lambda y:np.log1p(y/c)-y/(y+c);return X*M*np.minimum(f(r)/f(e),1)
        R2=(X*M*G/(100*.07**2))**(1/3);sh=dict(law=QL,nfw=nfw(edge,edge/8),big=nfw(R2,R2/8));W0,B0,V0,U0,_=en(QL);rest=-W0-V0+U0
        for k,q in sh.items():
            W,B,Vb,U,x=en(q);K=.5*(W+B);hot=K-W-Vb;print(f"{ft} {M*1e10:.0e} {k}: K {K*E:.2e} W {W*E:.2e} B/W {B/W:.2f} K/W {K/W:.2f} U {U*E:.2e} U/W {U/W:.2f} U/K {U/K:.2f} largest D/a0 {x:.2f} | need {(rest-hot)*E:+.2e} = {(rest-hot)/K:+.2f} K")
