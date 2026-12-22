"""How even is the law's push over the disc? A uniform outer Newton field acts out to Rcut on the law's F about the disc's own field."""
from stiff import *; np.seterr(all="ignore")
M=Mesh(); print("push h_z at R/R_d = 0.3,1,2,3,4,6 over its mass mean, and w1 of an even push that gives the same bend is NOT computed")
for y0 in (.2,.5,3.,20.):
    a0=1/y0; gR,gZ,_,_=solve(M,y0)[2]; zR,rZ=M.cross(gR,gZ,False)
    def coef(a,b):
        g=np.sqrt(a*a+b*b)+1e-30; y=np.maximum(g/a0,1e-9); q=np.sqrt(.25+1/y); return q-.5,-1/(2*y*q),a/g,b/g
    wr,dr,nr,tr=coef(gR,zR); wz,dz,nz,tz=coef(gZ,rZ); cr=np.hypot(M.Rf[:,None],M.z[None]); cz=np.hypot(M.R[:,None],M.zf[None])
    for Rc in (10,30,100):
        LR=dr*nr*tr/(1+(cr/Rc)**4); LZ=(wz+dz*nz*nz)/(1+(cz/Rc)**4); LR[-1]=0; LZ[:,-1]=0
        # push field is even in z: grad psi_z even, psi odd
        q=M.op(True,True).solve(M.div(LR,LZ).ravel()).reshape(M.n,M.m); gz=q[:,0]/M.hZ[0]
        w=np.exp(-M.R)*M.dA; print("y0 %5.1f Rcut %3d R_d: mean %.3f  shape"%(y0,Rc,(gz*w).sum()/w.sum()),np.round(np.interp([.3,1,2,3,4,6],M.R,gz)/((gz*w).sum()/w.sum()),2))
