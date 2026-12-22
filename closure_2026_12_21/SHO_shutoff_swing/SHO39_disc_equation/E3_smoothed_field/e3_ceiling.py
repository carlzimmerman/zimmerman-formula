"""a description, not an equation: the shape 'pot' gives for a perfectly smooth exponential disc, put on every set-A galaxy by R/Rd and GM/(Rd^2 a0). Shows whether the smooth shape would help if the real ripples did not enter. python e3_ceiling.py"""
import e3_core as E, numpy as np, s39_ideal as I, s39_try as Y; S=E.S; W=Y.W; A0=I.A0; ys=np.geomspace(.01,10,7); q=np.geomspace(.1,14,40)
def table(eq):
    o=[]
    for y in ys: g,m=I.disc("exp",3.,.3,y*A0*9/S.G); R=q*3; N=g.gplane(g.newton(m),R); o.append(np.log(g.gplane(eq(g,m,A0),R)/(S.nu_s(N/A0)*N)))
    o=np.array(o)
    def f(x,i,j):
        y,gN,a=W.yb(x,i,j); u=np.clip(np.interp(np.log(gN[-1]*x["R"][-1]**2/x["Rd"]**2/a),np.log(ys),np.arange(7)),0,5.999); k=int(u); r=np.log(np.clip(x["R"]/x["Rd"],.1,14)); return (1-u+k)*np.interp(r,np.log(q),o[k])+(u-k)*np.interp(r,np.log(q),o[k+1])
    return W.tabf(f)
for n,e in (("smooth-disc shape, quasi-linear",E.fixed(0)),("smooth-disc shape, pot c=.2",E.local("pot",.2)),("smooth-disc shape, pot c=.3",E.local("pot",.3))): Y.score(n,table(e),"E3 description only",constants="shape of an ideal disc in R/Rd",log="E3")
