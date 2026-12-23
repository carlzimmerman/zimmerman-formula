"""review: own counts from the stored cases. Run from the repository root."""
import json,glob,math,numpy as np
from scipy.stats import norm,chi2
G=.430091; A0=dict(canonical=2.888307771,alt=3.49054384); BIG="_external_data/cxc4"
err=lambda c,k:float(norm.isf(chi2.sf(c,k)/2)); line=lambda s,k:float(chi2.isf(2*norm.sf(s),k))
print("lines 3,5 errors: 4 numbers %.1f %.1f; 5: %.1f %.1f; 8: %.1f %.1f"%tuple(line(s,k) for k in(4,5,8) for s in(3,5)))
def score(r,sig="50",place=False,ef=.195):
    if min(r["s"])<.1: return None
    q=r["maps"][sig];k=q["k"];h=4 if place else 2;s=(.209,.194) if place else r["s"]
    m=min(sum(max(0,a-(k[i]-k[i+h])/u)**2/e**2 for i,(a,e) in enumerate(((.31,.085),(.18,.078)))) for u in(18.27,31.)); p=sum((d/x/ef)**2 for d,x in zip(q["d"],s))
    return m+p,m
def w(z): return "-" if not z else "SHUT" if z[0]>=34.6 and z[1]>=11.8 else "WINDOW" if z[0]<16.3 and z[1]<11.8 else "CT"
def halo(s,i):
    z=np.load(f"{BIG}/halo_mu{s['mu']:g}_th{s['th']:g}_{s['foot']}_{i}_g{s['fgas']:g}_m{s['ml']:g}.npz");return float(z["R"]),float(z["Mc"]),float(z["Mg"]),float(z["psi0"])
def fall(M,Mb,a0,d,far=10.):
    r=np.geomspace(d,far,4001);g=G*Mb/r**2;ex=np.sqrt(g*g/4+g*a0)-g/2;return math.sqrt(2*G*M*(1/d-1/far)+2*float(((ex[1:]+ex[:-1])*np.diff(r)).sum()/2))
rows=[];bad=0
for f in glob.glob(BIG+"/cases/*.json")+glob.glob(BIG+"/wide/cases/*.json"):
    o=json.load(open(f));s=o["set"]
    for r in o["reads"]:
        z=score(r);y=r["score"]["main"]
        if (z is None)!=(y is None) or z and (abs(z[0]-y["c"])>1e-6 or (w(z)!=y["word"].replace("CANNOT TELL","CT"))): bad+=1
        rows.append((o["name"],s,r,z))
print("readings",len(rows),"misfits that my own formula does not give back:",bad)
print("worst mass kept %.4f mom %.4f res %.4f over all"%(max(abs(r["kept"]-1) for _,_,r,_ in rows),max(r["mom"] for _,_,r,_ in rows),max(r["res"] for _,_,r,_ in rows)))
S=[(n,s,r,z) for n,s,r,z in rows if s["kind"]=="soft" and z and s["dx"]==1 and s["m"]==.015 and s["fgas"]==.17 and s["ml"]==1]
print("start x free fall %.2f to %.2f, pass speed %.0f to %.0f"%(min(r["vf"] for _,_,r,_ in S),max(r["vf"] for _,_,r,_ in S),min(r["v_pass"] for _,_,r,_ in S),max(r["v_pass"] for _,_,r,_ in S)))
for b in(.3,.45,.6): q=[r["near"] for _,s,r,_ in S if s["b"]==b];print("start %d off: passes at %.0f to %.0f"%(1000*b,min(q),max(q)))
print("\nevery WINDOW or CT of the soft clock: name, speed, misfit, mass, word; unsmoothed; 100 kpc; gas where the Bullet's is; start, fall, missing, with start; streams' start for the same speed")
def vtwin(v,v1=2.651,v0=3.139): return math.sqrt(v0**2+v*v-v1*v1)
L=[]
for n,s,r,z in S:
    h=[halo(s,i) for i in(0,1)];M=sum(x[1]+x[2] for x in h);Mb=sum(x[2] for x in h);d=math.hypot(2,s["b"]);v0=r["vf"]*math.sqrt(2*G*M/d);u=fall(M,2*Mb,A0[s["foot"]],d);m=math.sqrt(max(0,v0*v0-u*u))
    L.append((n,s,r,z,v0,u,m,h))
for n,s,r,z,v0,u,m,h in sorted(L,key=lambda q:q[4]):
    if w(z)!="SHUT" or z[0]<75: print("  %-40s v%5.0f c%5.1f m%5.1f %-6s| %s %.1f| %s %.1f| %s %.1f| start%5.0f fall%5.0f miss%5.0f tot%5.1f =%.1f err | streams %4.0f"%(n,r["v"],*z,w(z),w(score(r,"0")),score(r,"0")[0],w(score(r,"100")),score(r,"100")[0],w(score(r,place=True)),score(r,place=True)[0],1e3*v0,1e3*u,1e3*m,z[0]+m*m,err(z[0]+m*m,5),1e3*vtwin(r["v"]/1e3)))
W=[q for q in L if w(q[3])=="WINDOW"];print("WINDOW starts %.0f to %.0f (all), misfit<14: %.0f"%(1e3*min(q[4] for q in W),1e3*max(q[4] for q in W),1e3*min(q[4] for q in W if q[3][0]<14)),"falls %.0f to %.0f"%(1e3*min(q[5] for q in W),1e3*max(q[5] for q in W)))
print("\nedges, sum of the two edges, cold masses")
for mu in(3.5,5,6.3,7,8,10):
  for ft in A0: h=[halo(dict(mu=mu,th=.5,foot=ft,fgas=.17,ml=1),i) for i in(0,1)];print("  %g %s R %.3f %.3f sum %.3f; cold %.2f %.2f"%(mu,ft,h[0][0],h[1][0],h[0][0]+h[1][0],h[0][1],h[1][1]))
print("\ngalaxy less gas in 3.1e9 (measured .31,.18), 5 per Mpc")
for n,s,r,z,*_ in L:
  if s["mu"]==5 and s["th"]==.5 and s["b"]>=.3: k=r["maps"]["50"]["k"];print("  %-40s %5.0f  %+.2f %+.2f"%(n,r["v"],(k[0]-k[2])/31,(k[1]-k[3])/31))
print("\ngas place")
def gas(q):
    x,g=np.array(q["gal"]),np.array(q["gas"]);e=x[1]-x[0];e/=np.linalg.norm(e);nn=np.array([-e[1],e[0]]);p=[((g[0]-x[0])@e,(g[0]-x[0])@nn),(-(g[1]-x[1])@e,(g[1]-x[1])@nn)]
    return min(sum(((a-A)/.05)**2+((t*c-C)/.05)**2 for(a,c),(A,C) in zip(p,((.1991,.0648),(.1882,.0473)))) for t in(1,-1))
for n,s,r,z,*_ in L:
  if w(z)=="WINDOW": g=gas(r);t=z[0]+g;print("  %-40s %.1f + %.1f = %.1f %s"%(n,z[0],g,t,"SHUT" if t>=44 and z[1]>=11.8 else "WINDOW" if t<23.6 else "CT"))
q=[z for n,s,r,z in S if s["th"] in(.25,.4)];print("theta .25/.4: %d readings %.0f to %.0f, all shut %s"%(len(q),min(a[0] for a in q),max(a[0] for a in q),all(w(a)=="SHUT" for a in q)))
