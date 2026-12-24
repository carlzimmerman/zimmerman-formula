import sys
p_=float(sys.argv[4])
src=open("t7.py").read().split("def fit(mode")[0]
src=src.replace("a=np.minimum((ang(dE,dN,pr)","Mr=R['gN']*(R['sk']*H.KAU)**2/H.G/H.MSUN; kf=(Mr/1.4)**p_; R['vt']=R['vt']/kf; R['gN']=R['gN']*kf**2\na=np.minimum((ang(dE,dN,pr)",1); exec(src)
def prob2(A,al,sc,f): 
    P=np.zeros((nz,NA,nv)); 
    P1=prob(A,al,sc,f[0]); P2=prob(A,al,sc,f[1]); P[:6]=P1[:6]; P[6:]=P2[6:]; return P
def ft(mode,ss,A):
    def un(p):
        al=np.full(nz,np.clip(p[0],0,2.49)); al[:6]=np.clip(p[1],0,2.49); f1=np.clip(p[3]*.1,0,.95); f2=np.clip(p[4]*.1,0,.95) if ss else f1; return A,al,p[2]*.05,(f1,f2)
    r=min((minimize(lambda p:like(prob2(*un(p)),mode),[1.4,1.1,20.2,f0,f1],method="Nelder-Mead",options=dict(maxiter=2500,maxfev=2500,xatol=2e-3,fatol=5e-3,adaptive=True)) for f0,f1 in((2.5,2.5),(4,5),(1.5,4.5))),key=lambda r:r.fun); return r.fun,un(r.x)
g_=np.array([-.6,-.3,-.1,.1,.3,.5,.7,1.0])
for mode in("speed","speed+angle"):
    for ss in(False,True):
        F=[ft(mode,ss,A) for A in g_]; L=np.array([q[0] for q in F]); i=int(np.argmin(L)); L-=L[i]; co=np.polyfit(g_,L,2,w=1/(1+L)); u=F[-1][1]; b=F[i][1]
        print(s,foot,kk,"mass p",p_,mode,"al split","share split" if ss else "one share","A %+.2f +- %.2f  dlnL"%(-co[1]/2/co[0],1/np.sqrt(2*co[0])),np.round(L,1),"best f weak/strong %.2f/%.2f al %.2f/%.2f; at boost f %.2f/%.2f al %.2f/%.2f s %.3f"%(b[3][0],b[3][1],b[1][2],b[1][7],u[3][0],u[3][1],u[1][2],u[1][7],u[2]),flush=True)
