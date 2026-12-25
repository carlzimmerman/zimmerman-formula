import sys,os,pickle; sys.dont_write_bytecode=True; sys.path.insert(0,sys.argv[1]+"/closure_2026_12_24/CGS1_companions_by_gas_share")
import cgs1_lib as G; o=os.path.dirname(os.path.abspath(__file__)); H=G.hosts(); N=G.neighbours(); pickle.dump((H,N,G.A0,list(G.MID.c)),open(o+"/near.pkl","wb")); print({k:len(v) for k,v in H.items()},{k:v.shape for k,v in N.items()},G.MID)
