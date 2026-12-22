"""How much of the disc's velocity change was gained in the last T Myr (main row)."""
import sys; sys.argv=["x","can","main"]
exec(open(__file__.replace("rp_window","rp_D")).read().split("if __name__")[0])
np.seterr(all="ignore"); out=open(HERE+"/rp_window.out","w")
for ft in ("can","alt"):
    P=Pair(*bodies(ft,{}),G,A0[ft],.01,1e9,dens=.4); sol,t0,yf,mu,v0,_=orbit(P,{}); r=[]
    for T in (50,100,150,200,300,500,1000): u=-mu*(v0-sol(-T/TU)[3:]); r.append(f"{T}: {np.linalg.norm(u):.1f} {lb(u)}")
    vc=np.sqrt(60*P.one(0,np.array([60.]))[0]); t=f"{ft}: disc velocity gained in the last T Myr, km/s (l,b): "+"; ".join(r)+f". A circle at 60 kpc takes {2*np.pi*60/vc*TU:.0f} Myr (speed {vc:.0f})"; print(t); print(t,file=out)
