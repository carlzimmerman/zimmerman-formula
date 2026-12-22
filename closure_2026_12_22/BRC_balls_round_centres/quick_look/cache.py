from ball import *
import pickle
def main():
    out=[]
    for q in Q8.load_sparc():
        g=Q8.grid_for(q,Q8.GRID); dep=Q8.Dep(g); C=Q8.components(q,g,dep); R=np.asarray(q["R"],float)
        if q["name"]=="UGC02953":
            ns["y"]=np.sign(q["Vgas"])*q["Vgas"]**2; M,_,_=ns["robust"](q,g,dep); lu=spla.splu(A.assemble(g,np.zeros((g.nr,g.nt)),1.,True).tocsc()); C["Mg"]=M; C["v2"]["gas"]=Q8.vc2(g,lu.solve(4*math.pi*A.G*M.ravel()).reshape(g.nr,g.nt),R)
        out.append(dict(r=np.exp(g.xc),m={k:2*C[k].sum(1) for k in ("Mg","Md","Mb")},h={"Mg":Q8.ZG,"Md":float(np.mean(C["zd"])),"Mb":0.},v2={k:np.asarray(C["v2"][k]) for k in ("gas","disk","bul")},R=R))
    pickle.dump(out,open(os.path.join(HERE,"rings.pkl"),"wb"))
if __name__=="__main__": main()
