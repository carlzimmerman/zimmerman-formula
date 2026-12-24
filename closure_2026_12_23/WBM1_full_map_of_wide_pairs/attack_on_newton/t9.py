from lib import *
s,foot=sys.argv[1:3]; D=draws(s); mx=M2(s,foot); nr=rdata(mx,s).sum(1); z=np.digitize(D["gN"],X.ZG)-1; sh=shape(D,foot); slow=np.load(f"slow_{s}.npy"); hf=np.load(f"hf_{s}.npy"); c=cat(s); K=int(D["n_draws"]); Mt=np.tile(c["M1_msun"]+c["M2_msun"],K); rng=np.random.default_rng(4); ms=np.exp(.07*rng.standard_normal(len(z))); weak=D["g3"]<9.36e-11
def plant(A=1.0,f=.25,kick=None,al=1.0,rest=1.0,fac=None,hid=None,alw=None,shp=None):
    kick=D["kick"] if kick is None else kick; f=np.broadcast_to(f,(mx.nz,)); a=np.where(z<=5,al if alw is None else alw,al); w=(1+a)/2*np.maximum(D["e"],.02)**(a-1); o=D["orb"]*(1+A*(sh if shp is None else shp))[:,None]
    if fac is not None:o=o*fac[:,None]
    n=np.zeros((mx.nz,len(X.VB)-1))
    for j in(0,1):
        x=o*(1 if hid is None or j==0 else hid[:,None])+D["rest"]*rest+(kick if j else 0); x=np.hypot(*x.T); ok=(z>=0)&(z<mx.nz)&(x<D["lim"])&(x<6)&(x>.01); h=np.histogram2d(z[ok],x[ok],[np.arange(mx.nz+1)-.5,X.VB],weights=w[ok])[0]; n+=(f if j else 1-f)[:,None]*h/np.maximum(h.sum(1,keepdims=True),1e-9)
    return n*nr[:,None]
fs=lambda w,t:np.where(np.arange(mx.nz)<=5,w,t); D2=D
T={"base f.25 al1":{}, "al1.5":dict(al=1.5),"f .46":dict(f=.46),"f .75":dict(f=.75),"slow kicks f.14":dict(f=.14,kick=slow),"slow kicks f.45":dict(f=.45,kick=slow),"kicks x0.4":dict(kick=.4*D["kick"],f=.5),"kicks x2":dict(kick=2*D["kick"]),"hidden mass f.46":dict(f=.46,hid=hf),
"share weak .15 strong .45":dict(f=fs(.15,.45)),"share weak .45 strong .15":dict(f=fs(.45,.15)),"noise x1.5":dict(rest=1.5),"al weak 2 strong 1.3":dict(al=1.3,alw=2.0),"al weak 1 strong 1.4 (measured)":dict(al=1.4,alw=1.0),
"mass trend p-.07":dict(fac=(Mt/1.4)**-.07),"mass scatter 14%":dict(fac=ms),"mass off 20% where M>2":dict(fac=np.where(Mt>2,.9,1.0)),"no hidden":dict(f=0.0)}
for k,v in T.items():
    r=summ(mx,plant(**v)); r0=summ(mx,plant(A=0.0,**v)); print(s,foot,"%-32s"%k,"boost in: A %.2f f %.2f al %.2f s %.3f dev %.0f | Newton in: A %+.2f dev %.0f"%(r["A"],r["f"],r["al"],r["s"],r["dev"],r0["A"],r0["dev"]),flush=True)
