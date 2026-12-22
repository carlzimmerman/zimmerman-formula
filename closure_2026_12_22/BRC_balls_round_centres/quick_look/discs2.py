"""3,968 real edge-on discs (SYN14's list, depths, bends and likelihood, read-only) against the push of 'balls round the centre' joined with counted halos.
Ordinary matter feels D[h(b)-c]_+ more than its own halo does; the halo feels D times the open part of b less (the reaction). Quick look, unreviewed."""
import os,sys; HERE=os.path.dirname(os.path.abspath(__file__)); C22=os.path.join(HERE,"..",".."); D0=os.path.abspath(os.path.join(C22,"OVL1_count_once")); os.chdir(D0); sys.path.insert(0,D0); sys.argv=["ovl1_discs.py"]; __file__=D0+"/ovl1_discs.py"; sys.dont_write_bytecode=True
src=open("ovl1_discs.py").read(); i1=src.index('for f in FEET:\n        a0 = A0[f]; lk') if 'for f in FEET:\n        a0 = A0[f]; lk' in src else None
a=src.index("        a0 = A0[f]; lk"); b=src.index("\nfor k, f in enumerate(FEET):",a)
new='''        a0 = A0[f]; Cv = Nt - Pb; c_ = np.linalg.norm(Cv, axis=1); t = np.minimum(c_/a0, .999999); g1 = a0*t*t/(1-t); op = p_ > g1; h_ = law(p_,a0)-p_; rr = np.sqrt((X**2).sum(2)); wt = np.linalg.norm(B_,axis=2); deff = (wt*rr).sum(0)/np.maximum(wt.sum(0),1e-300); Mef = p_*deff**2/GSI; fg = lambda X_: (1/(1+X_*6.7e9*(2*math.pi*deff**2/3)**1.5/np.maximum(Mef,1)))**1.5; DD = fg(1.)
        for kk,X_ in enumerate((1,10,100,1000,10000)): FLD[f][i,:,kk] = Pb*(np.where(op, h_-c_, 0)*fg(X_)/np.maximum(p_,1e-300))[:,None]
        SH[f][i] = np.where(op,(h_-c_)*DD/np.maximum(h_,1e-300),0)'''
src=src[:a]+new+src[b:]; src=src.replace("FLD = {f: np.zeros((n, ND, 2, 3)) for f in FEET}","FLD = {f: np.zeros((n, ND, 5, 3)) for f in FEET}; SH = {f: np.zeros((n, ND)) for f in FEET}")
c1=src.index("\nfor k, f in enumerate(FEET):",a); c2=src.index('P("\\n== 4. Against'); c3=src.index("for f in FEET:\n    foot = f; exec"); 
exec(compile(src[:c1]+"\n"+src[c2:c3],"part","exec"),globals())
for k,f in enumerate(FEET):
    foot=f; exec(_s,L_); held=L_["held"]; a=dA[:,:,k,0]; print("[%s] share of the bare law's push that is left (16, 50, 84):"%f,np.percentile(SH[f],[16,50,84]).round(2),"; push along the axis, root mean square over the baryon-only law's:",[round(math.sqrt((np.clip(FLD[f][:,:,j,0],-5e-12,5e-12)**2).mean()/(np.clip(a,-5e-12,5e-12)**2).mean()),2) for j in range(5)])
    A,er=fit(w,e,(a*Bn[f"{f}|0.5|live"][:,None]).mean(1),(a*Bn[f"{f}|0.5|live"][:,None]).std(1),held)[:2]; print("   control, SYN14's own forecast: %+.4f +- %.4f (on record -0.0077 / -0.0127)"%(A,er),flush=True)
    for j,l in enumerate(("lets go at 1x","at 10x","at 100x","at 1000x","at 10000x")):
        for g,md in ((.5,"live"),(1.,"live")): D=FLD[f][:,:,j,0]*Bn[f"{f}|{g}|{md}"][:,None]; A,er,ef,_,_=fit(w,e,D.mean(1),D.std(1),held,200,rng); E=max(er,ef); print("   %-26s halo %-5s slope %.1f: bend found over forecast %+.3f +- %.3f; 0.55 is %.1f errors away; 0.55 itself is %.1f errors tall"%(l,md,g,A,E,(.55-A)/E,.55/E),flush=True)
