"""SHO38: merges the readers' tables into one beam table (python3 s38_beams.py build), and turns it into per-point beams (per_point). Uses radii and catalogue data only, no speeds.
Rules, fixed before any fit. Resolution: HI = geometric mean of the beam axes of the data behind the curve (round if smoothed to a round beam; width along the galaxy's major axis where a reader derived it). Optical = the larger of seeing and
bin or fibre (definition of the readers' brief); not found: the larger of 2 arcsec and the spacing of the compiled points. Reading: as the paper read it; unknown or mixed = peak, model cubes = peak.
Class: S if the resolution is at most a quarter of the disc length; else C if the authors corrected the curve, or its smeared points (dB96); U if they say or show they did not (also where smeared points were only dropped: No07, SG06); X if not stated or not found."""
import os,sys
import numpy as np, s38_core as C
INF=1e4; SEG={}; W={"yes":"C","partly":"C","no":"U","drop":"U","ns":"X","NF":"X"}
def seg(names,*s):
    """s: (r_to arcsec, tracer O/H, resolution arcsec, reading, statement, source[, which radii])"""
    for n in names.split(): SEG[n]=[tuple(q)+(("all",) if len(q)==6 else ()) for q in s]
g=lambda a,b:round((a*b)**.5,1)
# Swaters et al. 2009, 2002: cubes at 30 arcsec, corrected with model cubes; edge-on ones not said
seg("UGC00731 UGC04325 UGC04499 UGC05414 UGC05829 UGC05918 UGC07232 UGC07261 UGC07323 UGC07399 UGC07524 UGC07559 UGC07577 UGC07603 UGC07690 UGC07866 UGC08490 UGC08837 UGC09992 UGC10310 UGC12632 UGC12732",(INF,"H",30,"peak","yes","Sw09"))
seg("UGC05986 UGC07125 UGC07151 UGC08286 UGC08550",(INF,"H",30,"envelope","ns","Sw09"))
seg("UGC05721",(70,"O",6,"peak","ns","dB02"),(INF,"H",30,"peak","yes","Sw02")); seg("DDO064",(80,"O",6,"peak","ns","dB02"),(INF,"H",30,"peak","ns","dB02 (Stil)"))
seg("UGC01281",(115,"O",6,"peak","ns","dB02"),(INF,"H",30,"envelope","ns","Sw02")); seg("UGC04278 NGC0100",(INF,"O",6,"peak","ns","dB02")); seg("UGC11557",(55,"O",2,"peak","ns","dB01"),(INF,"H",30,"peak","yes","Sw02"))
# Noordermeer et al. 2007: optical spectra and HI rings interleaved; HI rings sit at multiples of the ring step
for n,b,st in (("UGC02916",g(13.2,10.8),10),("UGC02953",g(14.4,10.7),10),("UGC03205",g(24.5,10.6),10),("UGC03546",g(14.9,12.2),10),("UGC03580",g(10.2,9.1),15),("UGC05253",g(12.4,11.6),10),("UGC06786",g(36,15.5),15),("UGC06787",g(13.8,12.6),10),("UGC08699",g(16.9,10.7),10),("UGC09133",g(28.8,15.8),10),("UGC11914",g(23.5,10.5),10)):
    seg(n,(INF,"O",2,"peak","partly","No07",f"not x{st}"),(INF,"H",b,"peak","drop","No07",f"x{st}"))
seg("UGC02487",(INF,"H",g(22.2,11.8),"peak","ns","No05"))
# Verheijen and Sancisi 2001: beam allowed for by eye on position-velocity maps; resolution from the ring step (10: native beam, 20: 30 arcsec)
for n in "NGC3726 NGC3769 NGC3893 NGC3953 NGC4051 NGC4088 NGC4138 NGC4157 UGC06930".split(): seg(n,(INF,"H",30,"envelope","yes","VS01"))
for n,b in (("NGC3877",16.2),("NGC3917",15.2),("NGC3949",16.1),("NGC3972",14.5),("NGC4010",16.3),("NGC4085",15.5),("NGC4100",15.7),("NGC4183",17.3),("NGC4217",16.3),("UGC06446",14.8),("UGC06667",15.3),("UGC06818",16.7),("UGC06917",15.5),("UGC06923",14.9),("UGC06983",15.0),("UGC07089",17.5)): seg(n,(INF,"H",g(b,12),"envelope","yes","VS01"))
seg("UGC06399",(INF,"H",g(16.6,12.9),"envelope","yes","VS01")); seg("NGC3992",(INF,"H",60,"envelope","yes","VS01")); seg("NGC4013",(INF,"H",g(17.2,12),"envelope","ns","VS01"))
# low-surface-brightness discs
seg("F565-V2",(INF,"H",g(37.2,12.7),"peak","partly","dB96")); seg("F571-V1",(INF,"H",g(14.3,13.4),"peak","partly","dB96"))
seg("F568-3",(24,"O",3,"peak","ns","KN08"),(INF,"H",g(14,12.9),"peak","partly","dB96")); seg("F583-1",(47,"O",3,"peak","ns","KN08"),(INF,"H",g(35,13),"peak","partly","dB96")); seg("F583-4",(INF,"O",3,"peak","ns","KN08"))
seg("F568-V1",(26,"O",2,"peak","ns","dB01"),(INF,"H",g(13.9,13.3),"peak","partly","dB96")); seg("F571-8 F574-1",(INF,"O",2,"peak","ns","dB01"))
seg("UGC06614",(40,"O",2,"peak","ns","dB01"),(INF,"H",40,"peak","ns","VH93")); seg("UGC05750",(45,"O",2,"peak","ns","dB01"),(INF,"H",40,"peak","ns","VdH93")); seg("UGC05005",(65,"O",6,"peak","ns","dB02"),(INF,"H",40,"peak","ns","VH93")); seg("UGC00128",(INF,"H",40,"peak","ns","VH93"))
seg("UGC00191",(30,"O",3,"peak","ns","KN08"),(INF,"H",g(42.6,37.7),"mean","ns","vZ97")); seg("UGC11820",(15,"O",3,"peak","ns","KN08"),(INF,"H",g(44,35.2),"mean","ns","vZ97"))
seg("UGC00634",(INF,"H",g(42.4,37.3),"mean","ns","vZ97")); seg("UGC00891",(INF,"H",g(38.2,33.5),"mean","ns","vZ97")); seg("UGC05716",(INF,"H",g(25.3,22.3),"mean","ns","vZ97")); seg("UGC05764",(INF,"H",g(22.6,22.3),"mean","ns","vZ97"))
# Spekkens and Giovanelli 2006: speeds not corrected, HI inside 1.5 beams dropped
for n,r,b,o in (("ESO563-G021",31,g(22,12),3.),("IC4202",25,g(15,13),2),("NGC2955",21,g(16,14),2),("NGC6195",24,g(14,13),2),("UGC11455",31.5,g(15,13),2)): seg(n,(r,"O",o,"peak","no","SG06"),(INF,"H",b,"envelope","drop","SG06"))
# Gentile et al. 2004, 2007: approximate beam term or model cubes for the HI
for n,r,o,b in (("ESO079-G014",55,5.7,g(27.4,23)),("ESO116-G012",90,8.7,g(30.4,24.4)),("NGC1090",70,7.7,g(17.6,14.7))): seg(n,(r,"O",o,"peak","ns","Ge04"),(INF,"H",b,"envelope","yes","Ge04"))
seg("NGC3741",(180,"H",g(15.2,11.7),"envelope","yes","Ge07"),(INF,"H",60,"envelope","yes","Ge07"))
seg("UGC09037",(INF,"H",g(7.5,5.7),"mean","ns","Ha14")); seg("UGC12506",(INF,"H",g(8.6,5.8),"envelope","ns","Ha14"))
seg("D512-2",(INF,"H",18,"mean","ns","Tr09")); seg("D564-8",(INF,"H",31,"mean","ns","Tr09")); seg("D631-7",(INF,"H",20,"mean","ns","Tr09"))
# classical curves (theses of Begeman and Broeils could not be opened: NF, no beam)
seg("NGC3198",(110,"O",4.8,"peak","ns","Da06"),(INF,"H",30,"peak","yes","Be89")); seg("NGC2841",(170,"O",5,"peak","ns","Di08"),(INF,"H",g(32,25),"peak","yes","Be87 via Bl04")); seg("NGC6503",(INF,"H",None,"peak","yes","Be87 via Bottema 1989"))
seg("NGC2903 NGC7331 NGC5371 NGC0801 NGC1003 NGC2998 NGC6674 DDO168",(INF,"H",None,"peak","NF","thesis not opened")); seg("NGC5033",(INF,"H",g(43,26),"peak","NF","Be87, beam inferred"))
seg("NGC5985",(132,"O",4,"peak","no","Bl04"),(INF,"H",30,"peak","yes","Bl04")); seg("NGC2683",(INF,"H",g(62.7,55),"envelope","ns","CvG91")); seg("NGC3521",(175,"O",4.8,"peak","ns","Da06"),(INF,"H",g(74.1,53.4),"envelope","ns","CvG91"))
seg("NGC5907",(INF,"H",49,"envelope","ns","SA87")); seg("UGC02885",(40,"O",None,"peak","NF","innermost points, source not found"),(INF,"H",g(23.2,13.7),"peak","no","RA85")); seg("NGC6015",(112,"O",4,"peak","no","VM97"),(INF,"H",25,"mean","no","VM97"))
seg("DDO154",(INF,"H",45,"mean","ns","CB89")); seg("DDO170",(INF,"H",g(23.9,19.5),"mean","no","La90")); seg("UGC02259",(INF,"H",30,"peak","no","Ca88")); seg("NGC3109",(INF,"H",40,"mean","no","JC90"))
# single-galaxy papers
seg("NGC2403",(262,"O",4.8,"peak","ns","Da06"),(INF,"H",g(15.2,13.3),"peak","ns","Fr02")); seg("NGC0024",(100,"O",2,"peak","ns","Di08"),(INF,"H",40,"mean","no","Ch06")); seg("NGC7793",(45,"O",2,"peak","ns","Di08"),(INF,"H",45,"mean","no","Ca90"))
seg("NGC5585",(55,"O",5,"peak","ns","Bl99"),(INF,"H",31,"mean","no","Co91, Bl99")); seg("NGC5055",(400,"H",g(23.5,13.9),"peak","ns","Ba06"),(INF,"H",g(31.6,25),"peak","ns","Ba06")); seg("NGC0891",(INF,"H",g(23.4,16),"envelope","ns","Fr11")); seg("NGC7814",(INF,"H",g(54.5,12.9),"envelope","ns","Fr11"))
seg("NGC2915",(INF,"H",g(18.2,17),"peak","ns","El10")); seg("NGC4559",(INF,"H",g(24.5,12.2),"peak","ns","Ba05")); seg("NGC6946",(INF,"H",22,"peak","ns","Bo08")); seg("NGC5005",(36.5,"O",5,"peak","ns","Ri15"),(INF,"H",g(26.4,17.2),"mean","ns","Ri15")); seg("NGC2976",(INF,"O",4,"peak","ns","Si03"))
seg("UGC04483",(INF,"H",10,"peak","yes","Le12")); seg("NGC4068",(INF,"H",20,"peak","yes","Le14")); seg("NGC6789",(INF,"H",g(13.7,12.7),"peak","yes","Le14"))
seg("CamB",(80,"H",g(24,22),"mean","no","Bm03"),(INF,"H",g(40,38),"mean","no","Bm03")); seg("KK98-251",(62,"H",g(11.5,10),"mean","ns","BC04"),(INF,"H",g(26,21),"mean","ns","BC04"))
seg("DDO161",(35,"O",3.6,"peak","no","Co00"),(INF,"H",13,"mean","no","Co00")); seg("ESO444-G084",(INF,"H",22,"mean","no","Co00")); seg("UGCA442",(INF,"H",40,"mean","no","Co00"))
seg("NGC0300",(INF,"H",50,"mean","ns","Pu90")); seg("NGC0247 NGC0055",(INF,"H",45,"mean","ns","CP90, Pu91")); seg("IC2574",(INF,"H",15,"mean","ns","MC94")); seg("NGC0289",(70,"O",10,"peak","no","Wa97"),(INF,"H",g(88,31),"mean","no","Wa97")); seg("UGCA444",(540,"H",g(16.17,10.59),"mean","no","Ke07"),(INF,"H",g(83.84,59.11),"mean","no","Ke07"))
T=os.path.join(C.HERE,"BEAM_TABLE.tsv")
def pick(r,lo,hi,sel):
    k=(r>lo)&(r<=hi)
    if sel!="all": m=float(sel.split("x")[1]); near=abs(r-m*np.round(r/m))<.13; k&=~near if sel[0]=="n" else near
    return k
def per_point(path=T):
    """beam (FWHM arcsec, 0 = none known), how, opt, cls for every point of every galaxy; scale: 1 for S and U, 0 for C and X (main number)"""
    L={}
    for l in list(open(path))[1:]: w=l.rstrip("\n").split("\t"); L.setdefault(w[0],[]).append(w)
    o={}
    for x in C.RAW:
        r=x["R"]*206.265/x["D"]; n=len(r); b=dict(beam=np.zeros(n),how=np.full(n,"peak     "),opt=np.zeros(n,bool),cls=np.full(n,"X"),scale=np.zeros(n))
        for w in L[x["n"]]:
            k=pick(r,float(w[1]),float(w[2]),w[3]); b["beam"][k]=0 if w[5]=="NF" else float(w[5]); b["how"][k]=w[6]; b["opt"][k]=w[4]=="optical"; b["cls"][k]=w[8]; b["scale"][k]=float(w[8] in "SU")
        b["how"]=np.char.strip(b["how"]); o[x["n"]]=b
    return o
def build(path=T):
    miss=[x["n"] for x in C.RAW if x["n"] not in SEG]; assert not miss,miss; extra=[n for n in SEG if n not in C.NAME]; print("in the table but not in the sample:",extra)
    with open(path,"w") as f:
        f.write("galaxy\tr_from\tr_to\tradii\ttracer\tresolution\treading\tauthors\tclass\tsource\tdisc_length\tpoints\n")
        for x in C.RAW:
            lo=0.; h=x["Rd"]*206.265/x["D"]; r=x["R"]*206.265/x["D"]; tot=0
            for hi,tr,b,how,st,src,sel in SEG[x["n"]]:
                k=pick(r,lo,hi,sel); tot+=k.sum(); c="S" if b is not None and b<=h/4 else W[st] if not(tr=="O" and st=="partly") else "C"
                f.write(f"{x['n']}\t{lo:g}\t{hi:g}\t{sel}\t{'optical' if tr=='O' else 'HI'}\t{'NF' if b is None else format(b,'g')}\t{how}\t{dict(yes='corrected',partly='partly corrected',no='not corrected',drop='smeared points dropped, rest not corrected',ns='not stated',NF='not found')[st]}\t{c}\t{src}\t{h:.1f}\t{k.sum()}\n"); lo=hi if sel=="all" else 0.
            assert tot==len(r),(x["n"],tot,len(r))
if __name__=="__main__":
    build(); P=per_point(); import collections
    for nm,z in (("whole",lambda x:x["R"]>0),("inside 2 lengths",lambda x:x["R"]<2*x["Rd"]),("inside 1 length",lambda x:x["R"]<x["Rd"]),("beyond 2 lengths",lambda x:x["R"]>=2*x["Rd"])):
        n=collections.Counter(); G=collections.defaultdict(set)
        for x in C.RAW:
            k=C.used(x,z)
            for c in P[x["n"]]["cls"][k]: n[c]+=1; G[c].add(x["n"])
        print(f"{nm:18s}"," ".join(f"{c}: {n[c]} points, {len(G[c])} galaxies;" for c in "SCUX"))
    q=[]
    for x in C.RAW:
        k=C.used(x); b=P[x["n"]]["beam"][k]; r=x["R"][k]*206.265/x["D"]
        if len(r)>1 and b[0]>0: q.append(b[0]/(2*np.median(np.diff((x["R"]*206.265/x["D"])[:6]))))
    print("real resolution of the first point over SHO37's stand-in: 16, 50, 84 per cent",np.percentile(q,[16,50,84]).round(2))
