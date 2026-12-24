"""known answer 1: total push on a small calm body at rest in an even outside field, over charge x outside push"""
from hps1b import *
foot=sys.argv[1]; a0=A0[foot]; e_out=(.1,.3); print(foot,'mesh box/edge  e_out  ratio along, across (all charge)')
for nm,Rh,sig,Ms in (('light',.06,3.3,8.6e3),('heavy',.8,12.,3.9e7)):
    b=body(foot,Rh,sig,Ms); x,m=charge(b,40000)
    for eo in e_out:
        for N,bx in ((31,5),(63,5),(95,5),(95,7.5)):
            M=Mesh(N,bx*b.re,a0); u=np.array([.48,.6,.64]); he=eo*u; o=np.full(3,-M.W/2)+.23*M.h
            rho,ins=M.dep(x,m,o); c=x.mean(0)-o-M.W/2
            h=M.push(rho,M.ywall(m.sum(),c,he),he,tol=1e-3,itmax=600); a,_=M.gath(M.nodes(h),x,o); F=a.mean(0)/eo
            print(nm,N,bx,eo,round(float(F@u),4),round(float(np.linalg.norm(F-(F@u)*u)),4),'it',M.it,'err',round(float(M.err),4),flush=True)
