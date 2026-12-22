from winlib import *
from multiprocessing import Pool
G=Q8.load_sparc()
def f(i):
    q=G[i]; g=Q8.grid_for(q,Q8.GRID); C=Q8.components(q,g,Q8.Dep(g)); r=np.exp(g.xc); v=C["v2"]["gas"]; y=np.sign(q["Vgas"])*q["Vgas"]**2
    return i,q["name"],2*C["Mg"].sum()/(1.33e9*q["meta"]["MHI"]),2*(C["Md"].sum()+C["Mb"].sum())/(1e9*q["meta"]["L36"]),float(np.max(np.abs(v-y))/max(np.max(np.abs(y)),1))
if __name__=="__main__":
    with Pool(4) as p: R=p.map(f,range(len(G)))
    bad=[x for x in R if x[2]>3 or x[2]<.3 or x[3]>1.6 or x[3]<.6 or x[4]>.3]
    print("outliers (gas/HI, light/catalogue, worst gas-curve miss):"); [print("  ",x[0],x[1],"%.3g %.3g %.3g"%x[2:]) for x in bad]
    import spd1 as SP
    Z=[np.load("peak_parts/%03d.npz"%i) for i in range(len(G))]; drop={x[0] for x in bad if x[2]>3 or x[2]<.3}
    for lab,S in (("all",list(range(len(G)))),("without gas outliers",[i for i in range(len(G)) if i not in drop])):
        for ft,a0 in FOOT.items():
            for m in (3,4):
                r=SP.grade_set([G[i] for i in S],[Z[i][f"{ft}_{m}"] for i in S],a0,range(len(S)),False,np.random.default_rng(SP.SEED)); print(lab,len(S),ft,m,"rms %.4f U %.2f tilt %+.2f"%(r["S_ex"]["rms"],r["S_ex"]["U_median"],r["t_ex"]))
    i=[x[0] for x in R if x[1]=="UGC02953"][0]; print("UGC02953 T, m=3 canonical, U .6:",np.round(Z[i]["canonical_3"][2],3)[::8])
