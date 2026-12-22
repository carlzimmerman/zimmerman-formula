"""E4 step 3: candidates scored on set A with s39_try.score. All pulls from e4_make.py's stored ingredients. nice -n 10 python3 -B e4_score.py KEY [KEY ...]   (keys: see LIST; no key = print them)"""
import os,sys,time; H=os.path.dirname(os.path.abspath(__file__)); L=os.path.dirname(H); sys.path.insert(0,L); sys.dont_write_bytecode=True; os.chdir(L)
import numpy as np, s39_try as Y, s39_fit as F, sho23_solver as S
G=S.G; A0=np.array([.4,.6,.9,1.35,2.025])*1e-10/S.ACC; AA=A0[None,:,None]; RC=136.; _c={}          # RC: rho_crit0, Msun/kpc^3 (H0 70)
def z(x):
    n=x["n"]
    if n not in _c: q=np.load(os.path.join(L,"cache","e4_"+n+".npz")); _c[n]={k:q[k] for k in q.files}; _c[n]["M"]=_c[n]["Mb"][:,:,None]
    return _c[n]
rnd=lambda q:S.nu_s(np.maximum(q["gN"],1e-9)/AA)*q["gN"]
def tab(pull):
    def f(x): q=z(x); p=pull(q,q["R"][None,None]); r=rnd(q); ok=(p>0)&(r>0); return np.where(ok,np.log(np.where(ok,p,1)/np.where(ok,r,1)),x["T"])
    return f
def nfw(q,R):
    M=q["M"]; X=5.41; R2=(3*(1+X)*M/(800*np.pi*RC))**(1/3); c=5.71*((1+X)*M/(2e12/.7))**-.084; m=lambda u:np.log1p(u)-u/(1+u); return G*X*M*m(np.minimum(R,R2)*c/R2)/m(c)/R**2
def need(A,mono,Rd=None):
    """ceiling, a description: exactly the needed mass; mono: the smallest never-falling enclosed mass above it"""
    def p(q,R): T=np.log(q["act"]/rnd(q)); m=(rnd(q)*np.exp(A*T)-q["act"])*R*R; m=np.maximum(np.maximum.accumulate(m,axis=2),0) if mono else m; return q["act"]+m/R**2
    return p
def sph(q,R): s=np.maximum(G*q["msph"]/R**2,1e-9); return s
LIST={}
def add(k,fam,const,f): LIST[k]=(fam,const,f)
for f in (.05,.1,.2,.4,.8): add(f"iso29_{f:g}","isothermal",f"k=2/9 (deep-law virial), amount {f:g} M_b FITTED",lambda q,R,f=f:q["act"]+f*q["i22"])
for f in (.05,.1,.2,.4): add(f"iso10_{f:g}","isothermal",f"k=0.1 FITTED, amount {f:g} M_b FITTED (two constants)",lambda q,R,f=f:q["act"]+f*q["i10"])
def reads(c):
    """reading (b), law reads the total: action's pull times (round law at g_N + c)/(round law at g_N), first order in a round cloud"""
    return lambda q,R:q["act"]*S.nu_s((q["gN"]+c(q,R))/AA)*(q["gN"]+c(q,R))/rnd(q)
for f in (.05,.1,.2,.4): add(f"iso29b_{f:g}","isothermal, read by the law",f"k=2/9, amount {f:g} M_b FITTED",reads(lambda q,R,f=f:f*q["i22"]))
for w in (1e5,1e6): add(f"satb_{w:g}","saturated density, read by the law",f"density {w:g} rho_crit0 FITTED, amount 5.41 M_b",reads(lambda q,R,w=w:np.minimum(4*np.pi/3*G*w*RC*R,5.41*G*q["M"]/R**2)))
for k in (.02,.05,.1,.2): add(f"sis_{k:g}","singular isothermal",f"sigma^2=k sqrt(GMa0), k={k:g} FITTED",lambda q,R,k=k:q["act"]+2*k*np.sqrt(G*q["M"]*AA)/R)
for w in (1e4,3e4,1e5,3e5,1e6): add(f"sat_{w:g}","saturated density",f"density {w:g} rho_crit0 FITTED, amount 5.41 M_b",lambda q,R,w=w:q["act"]+np.minimum(4*np.pi/3*G*w*RC*R,5.41*G*q["M"]/R**2))
for c in (.01,.02,.05,.1): add(f"col_{c:g}","saturated column",f"pull {c:g} a0 (rho = c a0/(2 pi G r)) FITTED, amount 5.41 M_b",lambda q,R,c=c:q["act"]+np.minimum(c*AA,5.41*G*q["M"]/R**2))
for e in (.05,.1,.2): add(f"ph_{e:g}","share of the phantom",f"{e:g} of the law's extra FITTED",lambda q,R,e=e:q["act"]+e*(q["act"]-q["gN"]))
for f in (.1,.2,.4): add(f"cap_{f:g}","captured, traces baryons",f"{f:g} M_b FITTED",lambda q,R,f=f:q["act"]+f*q["gN"])
add("nfw541","rule-of-record halo (DB)","5.41 M_b, NFW as NWT7/DCS1, nothing new",lambda q,R:q["act"]+nfw(q,R))
add("RMv","round cloud, record's RM-v","none; M_c = R^2 g_round/G - M_b(<r)",lambda q,R:q["gN"]+rnd(q)-sph(q,R))
add("RMphi","round cloud, record's RM-phi","none; M_c = the law's own flux through the sphere",lambda q,R:q["gN"]+G*q["mph"]/R**2)
for w in (.5,.7,.85): add(f"mix_{w:g}","law's own halo, partly made round",f"round share {w:g} FITTED",lambda q,R,w=w:q["gN"]+(1-w)*(q["act"]-q["gN"])+w*G*q["mph"]/R**2)
add("RMs","round cloud, law on the mean baryons","none; M_c from the law with M_b(<r)",lambda q,R:q["gN"]+(S.nu_s(sph(q,R)/AA)-1)*sph(q,R))
for w in (1e5,2e5,3e5,5e5,1e6):
    add(f"capphi_{w:g}","round cloud, capped density",f"RM-phi with M_c <= (4 pi/3) rho_w R^3, rho_w = {w:g} rho_crit0 FITTED",lambda q,R,w=w:q["gN"]+np.minimum(G*q["mph"]/R**2,4*np.pi/3*G*w*RC*R))
    add(f"caps_{w:g}","round cloud, capped density",f"RM-s with M_c <= (4 pi/3) rho_w R^3, rho_w = {w:g} rho_crit0 FITTED",lambda q,R,w=w:q["gN"]+np.minimum((S.nu_s(sph(q,R)/AA)-1)*sph(q,R),4*np.pi/3*G*w*RC*R))
for w in (2e5,3e5):
    add(f"capr_{w:g}","control: round relation, extra capped",f"extra of the plane round relation <= (4 pi/3) G rho_w R, rho_w = {w:g} rho_crit0",lambda q,R,w=w:q["gN"]+np.minimum(rnd(q)-q["gN"],4*np.pi/3*G*w*RC*R))
    add(f"capa_{w:g}","control: action's field, extra capped",f"extra of the action's field <= (4 pi/3) G rho_w R, rho_w = {w:g} rho_crit0",lambda q,R,w=w:q["gN"]+np.minimum(q["act"]-q["gN"],4*np.pi/3*G*w*RC*R))
add("ceil0","ceiling, description","needed mass to A=0, never falling",need(0.,True)); add("ceil9","ceiling, description","needed mass to A=-0.9, never falling",need(-.9,True)); add("exact9","check, description","needed mass to A=-0.9, negative shells",need(-.9,False))
if __name__=="__main__":
    if len(sys.argv)<2: print(" ".join(LIST)); sys.exit()
    for k in sys.argv[1:]:                       # KEY, KEY@g0 (no mass-to-light gradient), KEY@can / KEY@alt (a0 held at that footing for all three)
        k0,_,op=k.partition("@"); kw=dict(g0=dict(gam=0.),can=dict(la=F.L0),alt=dict(la=F.LALT)).get(op,{}); fam,c,f=LIST[k0]; t=time.time(); r=Y.score(k0+(" "+op if op else ""),tab(f),fam,constants=c,log="E4",samples=("clean","clean inside","beyond"),**kw)
        for s in ("clean","beyond"): e=sorted(r[s]["each"].items(),key=lambda v:-v[1]); print(f"   {s}: gain over round without its three best galaxies {r[s]['gain']-sum(v for _,v in e[:3]):+.1f}; best "+", ".join(f"{n} {v:+.0f}" for n,v in e[:4])+"; worst "+", ".join(f"{n} {v:+.0f}" for n,v in e[-3:])+f"; {sum(v>0 for _,v in e)} of {len(e)} gain")
        print(f"   ({time.time()-t:.0f} s)",flush=True)
