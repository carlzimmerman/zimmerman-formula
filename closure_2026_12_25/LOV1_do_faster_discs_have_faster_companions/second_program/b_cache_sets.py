import sys,os,pickle; sys.dont_write_bytecode=True
REPO=sys.argv[1]; ft=sys.argv[2]; how=sys.argv[3]; cut=float(sys.argv[4]); out=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,os.path.join(REPO,"closure_2026_12_23/RFS1_speed_through_the_cosmos"))
import rfs1_lib as R
Q=R.sets(ft,how=how,lo=20,hi=300,cut=cut)
o=[dict(tag=q.tag,d=q.d,u=q.u,D=q.D,e=q.e,sp=q.sp,S=q.S,g=q.g,Pkeys=[k for k in vars(q.P)]) for q in Q]
pickle.dump(o,open(os.path.join(out,"sets_%s_%s_%g.pkl"%(ft,how,cut)),"wb"))
for q in o: print(q["tag"],len(q["d"]),len(q["e"]),list(q["d"].columns),q["Pkeys"])
