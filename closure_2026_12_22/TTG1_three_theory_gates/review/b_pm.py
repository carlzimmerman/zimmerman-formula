#!/usr/bin/env python3
"""b_pm.py -- reviewer B, PART 2.  My own particle-mesh box of the real web (own code, no line shared with ttg1_box.py), to read how much harder light is bent.
Equations of the action, comoving, time in 1/H0:  lap Psi = 1.5 Om d/a;  lap phi = 1.5 Ob d_b/a + a^2 (T/4) u;  lap u = div[W(|grad phi|/(a a0)) grad phi];  ordinary matter falls in Psi+u, cold in Psi.
Pull from waves longer than the box:  ext=0 none (what the range term leaves is 1e-6 to 1e-5 a0);  ext=1 Newton's pull, unweakened, as ttg1_box.py adds it (to see what that choice does).
Numbers of the universe: cos=box (0.315, 0.674, sigma8 0.81, 0.965, as ttg1_box) or cos=fit (the refit: h 0.6867, ob 0.0225, oc 0.1178, lnA 3.02, ns 0.973).
  python3 -B b_pm.py <foot|off> <L> <N> <M> <seed> <ext> <cos> [smear]     -> json in the reviewer's temporary folder.  smear: ordinary matter spread by a Gaussian of that size in Mpc in every source (a crude stand-in for gas blown out of haloes)"""
import sys, os, math, json, time, numpy as np, torch
TMP='/private/tmp/claude-501/s/962609819237/scratchpad/revB'
foot,L,N,M,seed,ext,cos=sys.argv[1],float(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]),int(sys.argv[6]),sys.argv[7]
SM=float(sys.argv[8]) if len(sys.argv)>8 else 0.0
dev=torch.device('mps' if torch.backends.mps.is_available() else 'cpu'); c0=2.99792458e8; Mpc=3.0856775814913673e22
A0={'canonical':9.3603e-11,'alt':1.1312e-10}; XI={'canonical':1.29e4,'alt':1.17e4}
if cos=='box': h,obh,och,ns,s8,lnA=0.674,0.315/6.41*0.674**2,0.315*5.41/6.41*0.674**2,0.965,0.81,None
else: h,obh,och,ns,s8,lnA=0.6867,0.0225,0.1178,0.973,None,3.02
Ob,Oc=obh/h**2,och/h**2; Om=Ob+Oc; H0=h*1e5/Mpc; U=H0**2*Mpc
E=lambda a:math.sqrt(Om/a**3+1-Om); AI=1/50.
def tau(a): return a*a*0.5*XI[foot]*(3*67400/c0)**2*(h/0.674*E(a))**8
import camb
def lin():
    f=os.path.join(TMP,f'pmlin_{cos}.npz')
    if os.path.exists(f): return np.load(f)
    q=camb.CAMBparams(); q.set_cosmology(H0=100*h,ombh2=obh,omch2=och,mnu=0.,num_massive_neutrinos=0,nnu=3.046,TCMB=2.7255,tau=0.05); As=math.exp(lnA)*1e-10 if lnA else 2e-9
    q.InitPower.set_params(As=As,ns=ns); z=1/AI-1; q.set_matter_power(redshifts=[z*1.02,z,z/1.02,0.],kmax=60.); q.NonLinear=camb.model.NonLinear_none; r=camb.get_results(q)
    fac=1.0 if lnA else (s8/float(r.get_sigma8()[-1]))**2; t=r.get_matter_transfer_data(); zz=np.array(r.transfer_redshifts); ix=[int(np.argmin(abs(zz-v))) for v in (z*1.02,z,z/1.02,0.)]; k=t.transfer_data[0,:,0]*h
    dl=math.log((1+z*1.02)/(1+z/1.02)); P=2*np.pi**2/k**3*As*fac*(k/0.05)**(ns-1); o=dict(k=k,P=P,s8=float(r.get_sigma8()[-1])*math.sqrt(fac))
    for nm,j in (('c',1),('b',2)): d=[t.transfer_data[j,:,i]*k**2 for i in ix]; o[nm]=d[1]; o['v'+nm]=(d[2]-d[0])/dl; o[nm+'0']=d[3]
    np.savez(f,**o); return np.load(f)
S=lin()
def grow(a):
    x=np.linspace(math.log(1e-3),0,4001); e=np.sqrt(Om*np.exp(-3*x)+1-Om); q=np.cumsum(np.exp(-2*x)/e**3)*(x[1]-x[0])+0.4*np.exp(2.5*x[0])/Om**1.5; D=e*q; return float(np.interp(math.log(a),x,D)/D[-1])
def extpull(a):
    if not ext or foot=='off': return 0.0
    k,T=S['k'],(Ob*S['b0']+Oc*S['c0'])/Om; m=k<2*np.pi/L; return 1.5*Ob*math.sqrt(np.trapz(S['P'][m]*T[m]**2,k[m])/(2*np.pi**2))*grow(a)/a**2*U/A0[foot]
torch.manual_seed(0)
# mesh waves
def kv(n): return torch.tensor(2*np.pi/L*np.fft.fftfreq(n,1/n),dtype=torch.float32,device=dev),torch.tensor(2*np.pi/L*np.fft.rfftfreq(n,1/n),dtype=torch.float32,device=dev)
kx,kz=kv(M); K=[kx[:,None,None],kx[None,:,None],kz[None,None,:]]; k2=K[0]**2+K[1]**2+K[2]**2; ik2=torch.where(k2>0,1/torch.clamp(k2,min=1e-20),torch.zeros_like(k2)); cut=[(q.abs()<np.pi*M/L*0.999).float() for q in K]
soft=torch.exp(-0.5*k2*(L/M)**2)
rf=lambda f:torch.fft.rfftn(f); irf=lambda f:torch.fft.irfftn(f,s=(M,M,M))
def corners(x):
    y=torch.remainder(x*(M/L),M); i=torch.floor(y); d=y-i; i=i.long()%M; j=(i+1)%M; return i,j,d
def deposit(x):
    r=torch.zeros(M**3,device=dev)
    for s in range(0,len(x),1<<21):
        i,j,d=corners(x[s:s+(1<<21)])
        for a in (0,1):
            for b in (0,1):
                for g in (0,1):
                    w=(d[:,0] if a else 1-d[:,0])*(d[:,1] if b else 1-d[:,1])*(d[:,2] if g else 1-d[:,2]); q=((j if a else i)[:,0]*M+(j if b else i)[:,1])*M+(j if g else i)[:,2]; r.index_add_(0,q,w)
    return r.reshape(M,M,M)*(M**3/len(x))-1
def sample(F,x):
    out=[]
    F=[f.reshape(-1) for f in F]
    for s in range(0,len(x),1<<21):
        i,j,d=corners(x[s:s+(1<<21)]); acc=[0.,0.,0.]
        for a in (0,1):
            for b in (0,1):
                for g in (0,1):
                    w=(d[:,0] if a else 1-d[:,0])*(d[:,1] if b else 1-d[:,1])*(d[:,2] if g else 1-d[:,2]); q=((j if a else i)[:,0]*M+(j if b else i)[:,1])*M+(j if g else i)[:,2]
                    for t in range(3): acc[t]=acc[t]+w*F[t][q]
        out.append(torch.stack(acc,1))
    return torch.cat(out)
grad=lambda fk:[irf(1j*K[t]*cut[t]*fk) for t in range(3)]
last={'phi':None,'res':0.}
wtT=torch.where((K[2]>0),2.0,1.0); pin=torch.where(k2>0,1/torch.sqrt(torch.clamp(k2,min=1e-20)),torch.zeros_like(k2))/torch.sqrt(1+k2*0)
def law(bk,a,npic=4,ncg=6,tol=5e-3):
    """solve lap phi = S + t u, lap u = div[W(|grad phi + e|)(grad phi + e)].  Equivalent to the minimum of the convex energy  Int (lap phi - S)^2/2t + Q(|grad phi+e|), so there is one answer.
    Slope field frozen, linear problem by conjugate gradients in wave space (preconditioner k^4/t + Wm k^2), slope field renewed; residual of the full equation is reported."""
    S_=1.5*Ob/a*bk; t4=tau(a); a0=A0[foot]/U; e=extpull(a)*a*a0; dot=lambda p,q:float((p.conj()*q).real.mul(wtT).sum()); k4=k2*k2/t4
    ph=last['phi'] if last['phi'] is not None else -S_/(k2+20*t4+1e-30); rhs0=-k2*S_/t4; nr=math.sqrt(dot(rhs0*pin,rhs0*pin)); 
    def slope(ph):
        g=grad(ph); y=torch.sqrt((g[0]+e)**2+g[1]**2+g[2]**2)/(a*a0)+1e-6; return g,y,torch.sqrt(0.25+1/y)-0.5
    for it in range(npic):
        g,y,W=slope(ph); Wm=float(W.mean())
        div=lambda v:-sum(1j*K[t]*cut[t]*rf(v[t]) for t in range(3))
        r=rhs0-k4*ph-div([W*(g[0]+e),W*g[1],W*g[2]]); r[0,0,0]=0; last['res']=math.sqrt(dot(r*pin,r*pin))/nr; last['it']=it
        if last['res']<tol: break
        M_=torch.where(k2>0,1/(k4+Wm*k2+1e-30),torch.zeros_like(k2)); d=torch.zeros_like(ph); z=M_*r; p=z.clone(); rz=dot(r,z); r0=rz
        for _ in range(ncg):
            gp=grad(p); Ap=k4*p+div([W*q for q in gp]); al=rz/dot(p,Ap); d=d+al*p; r=r-al*Ap; z=M_*r; r1=dot(r,z)
            if r1<1e-4*r0: break
            p=z+(r1/rz)*p; rz=r1
        ph=ph+1.25*d
    last['phi']=ph; u=(-k2*ph-S_)/t4; u[0,0,0]=0
    if last['res']>=tol: g,y,W=slope(ph)
    last['W']=float(W.mean()); last['y']=float(torch.sqrt((y**2).mean())); last['ymed']=float(torch.median(y.flatten()[::211])); return u
kb=np.geomspace(2*np.pi/L*0.99,np.pi*M/L,26); km=torch.sqrt(k2).cpu().numpy().ravel(); wt=np.where((K[2]>0).expand(k2.shape).cpu().numpy().ravel(),2.,1.); ib=np.digitize(km,kb); nb=np.bincount(ib,wt,28)
def pw(f): p=(f.abs()**2).cpu().numpy().ravel()*L**3/float(M)**6; return (np.bincount(ib,wt*p,28)/np.maximum(nb,1))[1:26].tolist()
kc=(np.bincount(ib,wt*km,28)/np.maximum(nb,1))[1:26].tolist()
# start
rng=np.random.default_rng(1000+seed); wn=np.fft.rfftn(rng.standard_normal((N,N,N)))*(N/L)**1.5; kn=2*np.pi/L*np.fft.fftfreq(N,1/N); kzn=2*np.pi/L*np.fft.rfftfreq(N,1/N); KN=[kn[:,None,None],kn[None,:,None],kzn[None,None,:]]; q2=KN[0]**2+KN[1]**2+KN[2]**2; q2[0,0,0]=1; lq=0.5*np.log(q2); amp=wn*np.exp(0.5*np.interp(lq,np.log(S['k']),np.log(S['P'])))/q2
X,V=[],[]
g=(np.arange(N)+0.5)*L/N; GR=np.meshgrid(g,g,g,indexing='ij')
for nm,sh in (('b',0.),('c',0.5)):
    x,v=[],[]
    ph=np.exp(1j*sh*L/N*(KN[0]+KN[1]+KN[2]))
    for t in range(3):
        ok=abs(KN[t])<np.pi*N/L*0.999; x.append((GR[t]+sh*L/N+np.fft.irfftn(1j*KN[t]*ok*ph*amp*np.interp(lq,np.log(S['k']),S[nm]),s=(N,)*3)).ravel()); v.append((AI**2*E(AI)*np.fft.irfftn(1j*KN[t]*ok*ph*amp*np.interp(lq,np.log(S['k']),S['v'+nm]),s=(N,)*3)).ravel())
    X.append(torch.tensor(np.stack(x,1),dtype=torch.float32,device=dev)); V.append(torch.tensor(np.stack(v,1),dtype=torch.float32,device=dev))
fb=Ob/Om; OUT={}; snaps=[1/3.,0.4,0.5,0.5714,2/3.,0.8,1.0]
def force(a,snap):
    bk=rf(deposit(X[0]))*soft*(torch.exp(-0.5*k2*SM*SM) if SM else 1.0); ck=rf(deposit(X[1]))*soft; mk=fb*bk+(1-fb)*ck; psi=-1.5*Om/a*mk*ik2; on=foot!='off' and a>0.24; uk=law(bk,a,18 if snap else 3,10 if snap else 5,4e-3 if snap else 1e-2) if on else None
    if snap:
        q=dict(k=kc,n=nb[1:26].tolist(),pm=pw(mk/soft),pb=pw(bk/soft))
        if on: q.update(pl=pw((mk-k2*uk*a/(1.5*Om))/soft),res=last['res'],it=last['it'],W=last['W'],y=last['y'],ymed=last['ymed'])
        OUT[f'{a:.4f}']=q
    g=grad(psi); Ac=-sample(g,X[1])
    if on: gu=grad(uk); g=[p+q for p,q in zip(g,gu)]
    return -sample(g,X[0]),Ac
I=lambda f,a,b:sum(w*f(a+(b-a)*x) for x,w in ((0.5-math.sqrt(.15),5/18),(.5,8/18),(.5+math.sqrt(.15),5/18)))*(b-a)
fk=lambda q:1/(q*E(q)); fd=lambda q:1/(q**3*E(q))
st=[AI]
while st[-1]<1: st.append(min(1.,st[-1]*1.07 if st[-1]*0.07<0.012 else st[-1]+0.012))
st=sorted(set([q for q in st if min(abs(q-o) for o in snaps)>0.004]+snaps)); t0=time.time(); A=force(AI,False)
for i in range(len(st)-1):
    a1,a2=st[i],st[i+1]; am=0.5*(a1+a2)
    for s in (0,1): V[s]+=A[s]*I(fk,a1,am); X[s]+=V[s]*I(fd,a1,a2)
    A=force(a2,any(abs(a2-o)<1e-9 for o in snaps))
    for s in (0,1): V[s]+=A[s]*I(fk,am,a2)
    if i%25==0: print(f'{foot} L{L:g} s{seed} ext{ext} {cos}: a {a2:.3f} {time.time()-t0:.0f}s it {last.get("it")} res {last["res"]:.1e}',flush=True)
json.dump(dict(P=OUT,s8=float(S['s8'])),open(os.path.join(TMP,f'pm_{foot}_L{L:g}_N{N}_M{M}_s{seed}_e{ext}_{cos}{f"g{SM:g}" if SM else ""}.json'),'w')); print(f'done {time.time()-t0:.0f}s',flush=True)
