"""SHO41 step 2: which galaxies are used, their star and gas profiles, and the split into a practice group and a locked group. No speed is used.
Rules (in this order) are the list CUT. Star mass: SPARC's scale, 0.5 Msun per solar light at 3.4 to 3.6 micron for the whole galaxy; its spread follows the sharp z image and the colour profile (p41_field.py).
Gas: 1.33 x HI; HI mass from ALFALFA or FASHI where matched, else from light, size and colour; spread as a Gaussian ring (Martinsson et al. 2016) whose size follows the mass (Wang et al. 2016).
python3 -I p41_sample.py  -> SAMPLE.tsv, cache/sample.pkl"""
import os,sys,json,pickle,re,hashlib
import numpy as np
HERE=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,HERE); ROOT=os.path.abspath(os.path.join(HERE,"..","..","..")); AS=206.265; MS=5.91
R5="CVnIdwA DDO52 DDO70 DDO101 DDO133 IC1613 NGC1569 UGC8508 Haro36 NGC925 NGC4736 IC1954 IC5273 NGC1087 NGC1097 NGC1385 NGC1546 NGC1559 NGC1792 NGC2775 NGC3511 NGC3627 NGC4254 NGC4298 NGC4321 NGC4536 NGC4579 NGC4654 NGC4689 NGC4781 NGC4951 NGC5042 NGC7456".split()
nz=lambda s:re.sub(r"(?<=[A-Z])0+","",re.sub(r"[^A-Z0-9]","",s.upper())); OLD={nz(s) for s in R5}; POS=np.array([(v["ra"],v["dec"]) for v in json.load(open(os.path.join(ROOT,"real_research","data","sparc_positions_merged.json"))).values() if v.get("ra") is not None])
SPN={nz(l.split()[0]) for l in open(os.path.join(ROOT,"real_research","data","SPARC_Lelli2016c.mrt")) if len(l.split())>=18 and l.split()[1].isdigit()}
def sep(a,d,A,D): a,d,A,D=(np.radians(q) for q in (a,d,A,D)); return np.degrees(2*np.arcsin(np.sqrt(np.sin((d-D)/2)**2+np.cos(d)*np.cos(D)*np.sin((a-A)/2)**2)))*60
def old(x): return "SPARC" in x["survey"] or sep(x["ra"],x["dec"],POS[:,0],POS[:,1]).min()<1.5 or nz(x["n"]) in OLD|SPN
def width(x): return max(2.,.25*x["Rd"])                                        # bin width, arcsec
def nbins(x):
    r=abs(x["rcR"]); s=np.sign(x["rcR"]); k=((r-2)//width(x)).astype(int); return sum(((k==j)&(s>0)).any() and ((k==j)&(s<0)).any() for j in range(0,int(k.max())+1)) if len(k) else 0
CUT=[("not in SPARC nor among the 33 galaxies of lane R5",lambda x:not old(x)),("no fault flag on the images",lambda x:x["flags"]=="-"),("disc length settled, straight line good to 0.3 mag",lambda x:x["conv"] and x["rms"]<.3),("tilt 35 to 78 degrees",lambda x:35<=x["inc"]<=78),
     ("disc length at least 4.5 arcsec",lambda x:x["Rd"]>=4.5),("both sides measured to 1.5 disc lengths",lambda x:x["both"]>=1.5*x["Rd"]),("central light above the disc line under 25 per cent",lambda x:x["excess"]<.25),("farther than 10 Mpc",lambda x:x["D"]>10),("at least 4 bins with both sides, beyond 2 arcsec",lambda x:nbins(x)>=4)]
def light(x):
    """infrared light profile (solar units per pc^2 of the face-on disc) on the galaxy's isophotes, and the total"""
    R=x["R"]; z,w=x["m_z"],x["m_w1"]; k=np.isfinite(z)&np.isfinite(w)&(R>min(9,.4*R[-1]))&(R<.95*R[-1]); d=np.median((z-w)[k]) if k.sum()>=4 else np.nan; q=np.isfinite(z); m=np.interp(R,R[q],z[q])-d
    I=10**(-.4*(m-MS-21.572))*x["axis"]*(1+x["z"]); r=R*x["D"]/(1+x["z"])/AS; return r,I,float(2e6*np.pi*np.sum((I[1:]*r[1:]+I[:-1]*r[:-1])/2*np.diff(r))+1e6*np.pi*I[0]*r[0]**2),float(d)
def flux(x):
    """ALFALFA first, then FASHI; none if a catalogue has two galaxies within 100 arcsec at that redshift"""
    A=[h for h in x["hi"] if h[1]==0]; F=[h for h in x["hi"] if h[1]==1]; return (np.nan if len(A)>1 or len(F)>1 else A[0][0] if A else F[0][0] if F else np.nan)
def robust(A,y):
    w=np.ones(len(y))
    for _ in range(40): c=np.linalg.lstsq(A*w[:,None],y*w,rcond=None)[0]; r=y-A.dot(c); s=1.4826*np.median(abs(r-np.median(r))); w=np.sqrt(1/(1+(r/2/s)**2))
    return c,s
if __name__=="__main__":
    np.seterr(all="ignore"); X=pickle.load(open(os.path.join(HERE,"cache","phot.pkl"),"rb")); n0=len(X); why={}
    for x in X: x["r"],x["I"],x["L"],x["zw"]=light(x); q=np.isfinite(x["m_g"]-x["m_r"]); x["gr"]=float(np.interp(1.5*x["Rd"],x["R"][q],(x["m_g"]-x["m_r"])[q])) if q.sum()>3 else np.nan; x["rd"]=x["Rd"]*x["D"]/(1+x["z"])/AS; x["S"]=flux(x)
    G=[x for x in X if np.isfinite(x["S"]) and np.isfinite(x["L"]) and np.isfinite(x["gr"]) and x["inc"]<82 and not old(x)]; A=np.array([[1,np.log10(x["L"])-10.3,np.log10(x["rd"])-.55,x["gr"]-.55] for x in G]); y=np.array([np.log10(2.356e5*x["D"]**2*x["S"]) for x in G]); c,s=robust(A,y); print(f"HI mass from light, length, colour: {c.round(3)}, scatter {s:.3f} dex, {len(y)} galaxies")
    Y=X; print(f"{'images good enough for a profile':52s} {n0}")
    for n,f in CUT: Y=[x for x in Y if f(x)]; print(f"{n:52s} {len(Y)}")
    Y=[x for x in Y if np.isfinite(x["L"]) and np.isfinite(x["gr"])]; print(f"{'infrared light and colour measured':52s} {len(Y)}")
    for x in Y:
        x["meas"]=bool(np.isfinite(x["S"])); x["lHI"]=float(np.log10(2.356e5*x["D"]**2*x["S"])) if x["meas"] else float(c.dot([1,np.log10(x["L"])-10.3,np.log10(x["rd"])-.55,x["gr"]-.55])); x["sHI"]=.12 if x["meas"] else float(s)
        x["group"]="practice" if int(hashlib.sha256(("SHO41 "+x["n"]).encode()).hexdigest(),16)%100<12 else "locked"; x["bar"]="B" if x["morph"].startswith("SB") else "AB" if x["morph"].startswith("SAB") else "A" if x["morph"].startswith("SA") and x["morph"][:3]!="SAB" else "?"
    pickle.dump(Y,open(os.path.join(HERE,"cache","sample.pkl"),"wb")); K=("n","group","survey","morph","D","how","inc","dinc","Rd","rd","excess","L","gr","lHI","meas","both")
    with open(os.path.join(HERE,"SAMPLE.tsv"),"w") as h:
        h.write("name\tgroup\tcurve_from\ttype\tMpc\tdistance_from\ttilt_deg\ttilt_spread\tdisc_length_arcsec\tdisc_length_kpc\tcentral_light\tlog_infrared_light\tg_r\tlog_HI_mass\tHI_measured\treach_both_sides_arcsec\n")
        for x in sorted(Y,key=lambda x:x["n"]): h.write("\t".join(str(round(v,3) if isinstance(v,float) else v) for v in (np.log10(x[k]) if k=="L" else x[k] for k in K))+"\n")
    print("practice",sum(x["group"]=="practice" for x in Y),"locked",sum(x["group"]=="locked" for x in Y),"| HI measured",sum(x["meas"] for x in Y)); pc=lambda v:np.percentile(v,[5,25,50,75,95]).round(2)
    print("log star mass",pc([np.log10(.5*x["L"]) for x in Y]),"disc length kpc",pc([x["rd"] for x in Y]),"star mass per pc^2 at one length",pc([.5*np.interp(x["rd"],x["r"],x["I"]) for x in Y])); print({b:sum(x["bar"]==b for x in Y) for b in ("A","AB","B","?")})
