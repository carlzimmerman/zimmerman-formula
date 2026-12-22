# UGC02953: gas rings refitted with a smooth, bounded fit; then the peaked law on it, and the grade again
from peak import *
from winlib import Q8,A,FOOT,NODES
import spd1 as SP, sp2
from scipy.optimize import lsq_linear
import scipy.sparse.linalg as spla
G=Q8.load_sparc(); gi=[i for i,q in enumerate(G) if q["name"]=="UGC02953"][0]; q=G[gi]; R=np.asarray(q["R"]); y=np.sign(q["Vgas"])*q["Vgas"]**2
g=Q8.grid_for(q,Q8.GRID); dep=Q8.Dep(g)
def robust(q,g,dep,lam=.03):
    R=q["R"]; e=np.unique(np.concatenate([[0.],np.exp(np.linspace(math.log(R[0]),math.log(1.1*R[-1]),26))])); lu=spla.splu(A.assemble(g,np.zeros((g.nr,g.nt)),1.,True).tocsc()); sol=lambda M:lu.solve(4*math.pi*A.G*M.ravel()).reshape(g.nr,g.nt); Ms=[];B=[]
    for a,b in zip(e[:-1],e[1:]):
        M=dep(lambda X,z:((X>=a)&(X<b))/(2*Q8.ZG*np.cosh(np.clip(z/Q8.ZG,-50,50))**2)); Ms.append(M*1e6); B.append(Q8.vc2(g,sol(M*1e6),R))      # 1 Msun/pc^2 in each ring
    B=np.array(B).T; D=np.diff(np.eye(B.shape[1]),2,axis=0)*lam*np.abs(y).max()/5; x=lsq_linear(np.vstack([B,D]),np.concatenate([y,np.zeros(len(D))]),bounds=(0,np.inf)).x
    return np.tensordot(x,np.array(Ms),axes=1),x,B@x
Mg,x,fit=robust(q,g,dep); print("rings, Msun/pc^2:",np.round(x,1)); print("gas/(1.33 HI) %.3f, worst miss of V_gas^2 / max %.3f"%(2*Mg.sum()/(1.33e9*q["meta"]["MHI"]),np.max(np.abs(fit-y))/np.abs(y).max()))
orig=Q8.components
def comp(qq,gg,dd):
    C=orig(qq,gg,dd)
    if qq["name"]=="UGC02953":
        lu=spla.splu(A.assemble(gg,np.zeros((gg.nr,gg.nt)),1.,True).tocsc()); M,_,_=robust(qq,gg,dd); C["Mg"]=M; C["v2"]["gas"]=Q8.vc2(gg,lu.solve(4*math.pi*A.G*M.ravel()).reshape(gg.nr,gg.nt),qq["R"])
    return C
Q8.components=comp; sp2.OUT="fix_parts"; os.makedirs("fix_parts",exist_ok=True); sp2.one(gi); z=np.load("fix_parts/%03d.npz"%gi); print("T at U 0.6, m=3 canonical:",np.round(z["canonical_3"][2],3)[::8])
Z=[np.load("peak_parts/%03d.npz"%i) if i!=gi else z for i in range(len(G))]; n=len(G)
for ft,a0 in FOOT.items():
    TA=[np.load(os.path.join(Q8.PARTS,ft,f"{i:03d}.npz"))["T"] for i in range(n)]; print(ft,"AQUAL parts, same galaxy, U .6:",np.round(TA[gi][2],3)[::16])
    for nm,T_ in [("algebraic",[0*t for t in TA]),("AQUAL",TA)]+[("m=%d"%m,[w[f"{ft}_{m}"] for w in Z]) for m in (0,2,3,4)]:
        r=SP.grade_set(G,T_,a0,range(n),False,np.random.default_rng(SP.SEED)); S=[i for i in range(n) if i!=gi]; r2=SP.grade_set([G[i] for i in S],[T_[i] for i in S],a0,range(n-1),False,np.random.default_rng(SP.SEED)); print("  %-10s rms %.4f U %.2f tilt %+.2f +- %.2f | without this galaxy rms %.4f"%(nm,r["S_ex"]["rms"],r["S_ex"]["U_median"],r["t_ex"],r["sd_ex"],r2["S_ex"]["rms"]),"G10a",SP.sline(r["S_ex"]),"G10b",abs(r["t_ex"])<=SP.LINE_T)
