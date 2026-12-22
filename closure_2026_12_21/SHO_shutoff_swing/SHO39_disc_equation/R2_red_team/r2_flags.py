"""R2 question 3: gains of the frozen rule against catalogue flags fixed without looking at the gains: bar type in S4G (Buta 2015), distance in the UNGC catalogue off SPARC's by over 15 %, inclination error >= 7 deg, top speed < 60 km/s, kinematic lopsidedness"""
import json,os,re,sys,numpy as np; H=os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0,H); import r2_core as Q
DAT=Q.C.DATA; nm=lambda s:re.sub(r"^(UGC|NGC|IC|DDO|UGCA)0*",r"\1",s.upper().replace(" ","").replace("ESO0","ESO"))
P=json.load(open(os.path.join(DAT,"sparc_positions_merged.json"))); G=json.load(open(os.path.join(H,"parts","parts_gal.json")))
def table(f,ra,de,*c):
    o=[]
    for l in open(os.path.join(DAT,f)):
        w=[q.strip() for q in l.rstrip("\n").split("\t")]
        try: o.append((float(w[ra]),float(w[de]),[w[i] for i in c]))
        except (ValueError,IndexError): pass
    return o
S4=table("s4g_morph_buta2015_cvrhs.tsv",7,8,0,5); UN=table("ungc_karachentsev2013.tsv",1,2,0,7,8); RC=table("rc3_devaucouleurs1991_colors.tsv",0,1,2)
def near(t,n):
    if n not in P: return None
    p=P[n]; b=min(t,key=lambda q:((q[0]-p["ra"])*np.cos(np.radians(p["dec"])))**2+(q[1]-p["dec"])**2); return b[2] if np.hypot((b[0]-p["ra"])*np.cos(np.radians(p["dec"])),b[1]-p["dec"])<.03 else None
LOP=set("UGC05253 UGC05721 UGC05829 NGC3726 UGC07524 UGC12732 UGC02953 UGC05918 UGC06787 NGC4088 NGC4100 UGC07323 UGC07603 UGC09133 UGC12632 NGC2903 NGC4559 UGC00731".split())   # van Eymeren+ 2011 table 2, types 2 to 5; UGC00731 from Swaters+ 1999 (van Eymeren: type 1)
rows=[]
for s in "ABX":
    for n,g,k in G[s]:
        x=Q.F.NM[n]; a=near(S4,n); u=near(UN,n); t=re.sub(r"\\underline|[{}]","",a[1]) if a else ""; f=dict(bar=bool(re.search(r"(SB|SAB|IB|IAB|AB)",t)),dist=bool(u and u[1] and abs(float(u[1])/x["D"]-1)>.15),inc=np.degrees(x["ei"])>=7,slow=x["V"].max()<60,low=n in LOP); rows.append((s,n,g,t,u[1:] if u else "",x["D"],round(np.degrees(x["ei"])),f))
if __name__=="__main__":
    for s in "ABX":
        R=sorted([r for r in rows if r[0]==s],key=lambda r:-r[2]); print("SET",s)
        for r in R[:10]+R[-6:]: print(f"   {r[1]:12s}{r[2]:+6.1f}  type {r[3] or '-':20s} D SPARC {r[5]:5.1f} UNGC {r[4]}  e_inc {r[6]}  flags {','.join(k for k,v in r[7].items() if v)}")
    print("mean gain per galaxy, flagged | not flagged (number); share of the total gain")
    for k in ("bar","dist","inc","slow","low","any"):
        o=f"{k:5s}"
        for s in "ABX":
            v=[(r[2],any(r[7].values()) if k=="any" else r[7][k]) for r in rows if r[0]==s]; a=[g for g,q in v if q]; b=[g for g,q in v if not q]; o+=f" | {s}: {np.mean(a) if a else 0:+.2f} ({len(a)}) {np.mean(b):+.2f} ({len(b)}) flagged total {sum(a):+.1f}, rest {sum(b):+.1f}"
        print(o)
