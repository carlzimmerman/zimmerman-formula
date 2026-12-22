"""does the fit with own dampings give back the truth? and what does the one-damping fit read when stars are damped to 0.53 and gas is not"""
import sys; KN=sys.argv[1]; NM=int(sys.argv[2])
sys.argv=["att3.py","none",KN]; exec(open("att3.py").read().split('if part=="halo":')[0])
src=open("att3.py").read(); i=src.index("    def cur6"); j=src.index("    S=Sample(G,A,curvefun=cur6"); import textwrap; exec(textwrap.dedent(src[i:j]))
S1=Sample(G,A,**KW); S6=Sample(G,A,curvefun=cur6,**KW); res={}
for t in (0.,1.):
    Y=[(.53*c[0]+c[1]+c[2]+t*(.53*c[3]+c[4]+c[5])) for c in (cur6(g,a) for g in G)]; r=lin_reading(S1,Y); res["reading_oneq_truth%d"%t]=r; print("noise free, stars .53, gas and rest 1, truth t=%d: one-damping fit reads t %+.2f q %.2f"%(t,*r),flush=True)
rng=np.random.default_rng(9); cf=lambda p:(p[0],p[2],p[2],p[0]*p[1],p[2]*p[1],p[2]*p[1]); sw,sc,ell=NZ; out=[]
for i in range(NM):
    for t in (0.,1.):
        Y=[]
        for g in G:
            c=cur6(g,a,np.exp(SM*rng.normal()),np.exp(SG*rng.normal())); s=np.sqrt(NU/rng.chisquare(NU)); x=np.log(g["r"]); z=abs(x[:,None]-x[None,:])/ell; C=np.exp(-z) if KN=="exp" else (1+3**.5*z)*np.exp(-3**.5*z)
            Y.append(.53*c[0]+c[1]+c[2]+t*(.53*c[3]+c[4]+c[5])+s*np.linalg.cholesky(np.diag((g["e"]/g["V"])**2+sw**2+1e-10)+sc**2*C)@rng.normal(size=len(x)))
        S6.setY(Y); F=fit(S6,fast=True,x0=X0,coef=cf,p0=[.6,.4,.9]); r6,_=summarize(S6,F); S1.setY(Y); F1=fit(S1,fast=True,x0=X0); r1,_=summarize(S1,F1)
        out.append([t,r6["t"],r6["se"],r1["t"],r1["se"],float(r6["word"]=="SMOOTH")]); res["mocks"]=out; json.dump(res,open("att4_%s.json"%KN,"w"),default=float)
o=np.array(out)
for t in (0.,1.):
    q=o[o[:,0]==t]; print("mocks truth",t,"split fit: mean %.2f sd %.2f claimed %.2f, words SMOOTH %d of %d | one damping: mean %.2f sd %.2f claimed %.2f"%(q[:,1].mean(),q[:,1].std(ddof=1),np.median(q[:,2]),q[:,5].sum(),len(q),q[:,3].mean(),q[:,3].std(ddof=1),np.median(q[:,4])))
