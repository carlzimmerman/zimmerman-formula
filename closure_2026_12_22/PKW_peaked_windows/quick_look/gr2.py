from winlib import *
import spd1 as SP
D=sys.argv[1] if len(sys.argv)>1 else "peak_parts"; G=Q8.load_sparc(); n=len(G); Z=[np.load(f"{D}/{i:03d}.npz") for i in range(n)]
print("lines: rms <= %.4f, median U 0.50 to 0.80, |tilt| <= %.2f"%(SP.LINE_S,SP.LINE_T))
for f,a0 in FOOT.items():
    TA=[np.load(os.path.join(Q8.PARTS,f,f"{i:03d}.npz"))["T"] for i in range(n)]
    for name,T in [("algebraic law",[0*t for t in TA]),("AQUAL",TA)]+[("peaked m=%d"%m if m else "plain heat m=0",[z[f"{f}_{m}"] for z in Z]) for m in (0,2,3,4)]:
        r=SP.grade_set(G,T,a0,range(n),False,np.random.default_rng(SP.SEED)); print("%-10s %-15s rms %.4f  U %.2f  tilt %+.2f +- %.2f"%(f,name,r["S_ex"]["rms"],r["S_ex"]["U_median"],r["t_ex"],r["sd_ex"]), "G10a",SP.sline(r["S_ex"]),"G10b",abs(r["t_ex"])<=SP.LINE_T)
