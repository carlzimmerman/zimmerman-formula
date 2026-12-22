from blind_lib import *
LIGHT=json.load(open(GIV+"apf1_light.json")); KD=LIGHT["size"]["k"]
_all=ALL=json.load(open(WORK+"all_galaxies.json"))
def pick(e):
    for q in e["cands"]:
        if q["dv"] is not None and abs(q["dv"])<=600 and q["g_mag_sb26"]>0 and q["r_mag_sb26"]>0: return q
def eligible(e,inclo=40,inchi=80,minr=3,inter=True):
    return e["flag"] in (1,2) and (e["inter"]=="0" or not inter) and inclo<=e["inc"]<=inchi and e["nr"]>=minr and e["D"]>0 and all(not(x>0) or abs(np.log10(x/e["D"]))<=0.1 for x in (e["D2"],e["D3"])) and pick(e) is not None
def tail_nodes(rk,sig,Mg):
    """profile as listed inside; whatever listed gas is missing goes into an exponential tail beyond the last ring"""
    def nd(h):
        e=rk[-1]+h*np.array([.15,.3,.5,.75,1,1.5,2,2.5,3,4,5,6]); return np.r_[0.,rk,e,e[-1]+h],np.r_[sig[0],sig,sig[-1]*np.exp(-(e-rk[-1])/h),0.]*1e6
    a,b=0.02*rk[-1],3*rk[-1]
    if mass_nodes(*nd(a))>=Mg: return nd(a)
    if mass_nodes(*nd(b))<=Mg: return nd(b)
    for _ in range(40):
        h=(a*b)**.5
        if mass_nodes(*nd(h))<Mg: a=h
        else: b=h
    return nd(h)
def build(ring=-1,band="fr",dscale=1.,taper="linear",mstar=None,normgas=False,fstar=1.,es=None,vrot=False,geom=1.33,kd=KD):
    es=es or [e for e in _all if eligible(e)]
    c={k:[] for k in "name r ug us Ms Mg D sD V eV inc incm flag nr ba d26 r50 Rd gr z flux sep dv bmaj nres sn rkin theta gasin Mprof dv12 lastd edge sig_out ra dec".split()}
    for e in es:
        q=pick(e); D=e["D"]*dscale; kpa=D*1e3*np.pi/180/3600
        g=q["g_mag_sb26"]-3.214*q["ebv"]; r=q["r_mag_sb26"]-2.165*q["ebv"]; zz=q["z_mag_sb26"]-1.211*q["ebv"] if q["z_mag_sb26"]>0 else np.nan
        m=r if band=="fr" else zz; P=LIGHT[band]
        lL=P["c0"]+0.4*(22.5-m)+P["c1"]*(g-r-0.6)+2*np.log10(D)
        Ms=0.5*10**lL*fstar if mstar is None else mstar(g,r,zz,D)*fstar
        Rd=kd*q["r_sma50"]*kpa; j=ring if ring>=0 else len(e["kr"])+ring
        rr=e["kr"][j]*kpa
        Mg=geom*e["MHI"]*1e9*dscale**2
        if taper=="tail": Rn,Sn=tail_nodes(np.array(e["dr"])*kpa,np.array(e["ds"])*geom,Mg)
        else: Rn,Sn=gas_nodes(np.array(e["dr"])*kpa,np.array(e["ds"])*geom,taper)
        Mp=mass_nodes(Rn,Sn); f=Mg/Mp if normgas else 1.
        ug=v2_thin(Rn,Sn,rr)*f
        vv=e["kv"] if not vrot else e["kvr"]
        for k,v in dict(name=e["name"],r=rr,ug=ug,us=v2_expo(Ms,Rd,rr),Ms=Ms,Mg=Mg,D=D,sD=e["eD"]/e["D"]/LN10,V=vv[j],eV=e["ke"][j],inc=e["ki"][j],incm=e["inc"],flag=e["flag"],nr=e["nr"],ba=q["ba"],d26=q["d26"],r50=q["r_sma50"],Rd=Rd,gr=g-r,z=zz,flux=m,sep=q["sep"],dv=q["dv"],bmaj=e["bmaj"],nres=e["nres"],sn=e["sn"],rkin=e["kr"][j],theta=q["r_sma50"],gasin=ug,Mprof=Mp,dv12=np.log10(vv[-1]/vv[-2]) if len(vv)>1 else 0,lastd=e["dr"][-1]/e["kr"][-1],edge=float(e["edge"]),sig_out=e["ds"][-1],ra=e["ra"],dec=e["dec"]).items(): c[k].append(v)
    s=S()
    for k,v in c.items(): s.__dict__[k]=np.array(v)
    return s
