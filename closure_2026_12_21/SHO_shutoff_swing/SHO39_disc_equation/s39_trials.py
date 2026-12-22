"""SHO39: gather every template and equation tried on set A into TRIALS.tsv (failures included). Shapes tried by the lead come from parts/*.json, equations of the lanes from parts/trials_*.tsv."""
import json,glob,os
H=os.path.dirname(os.path.abspath(__file__)); P=os.path.join(H,"parts"); rows=[]; add=lambda *a:rows.append("\t".join("" if v is None else (f"{v:.3f}" if isinstance(v,float) else str(v)) for v in a))
for f in sorted(glob.glob(P+"/vars_*.json"))+sorted(glob.glob(P+"/side_*.json")):
    z=os.path.basename(f)[5:-5]; src="s39_"+os.path.basename(f)[:4]+".py"
    for n,v in json.load(open(f)).items():
        if n=="T alone" or "c" not in v: continue
        add("lead","shape",n,src,"set A, "+z,"no gas effects",*map(float,v["c"]),float(v["gain"]),*map(float,v["cT"]),float(v["both"]))
for f in sorted(glob.glob(P+"/phys_*.json")):
    s,z=os.path.basename(f)[5:-5].split("_")
    for n,v in json.load(open(f)).items():
        if not isinstance(v,dict): continue
        k={q:v[q] for q in v}; c=k.get("c") or [None,None]; t=k.get("cT") or [None,None]; add("lead","ordinary or law shape (old gas rings, superseded where gas enters)",n,"s39_phys.py",f"{s}, {z}","no gas effects",c[0],c[1],k.get("gain"),t[0],t[1],k.get("both"))
for f in sorted(glob.glob(P+"/round_*.json")):
    s,z=os.path.basename(f)[6:-5].split("_")
    for n,v in json.load(open(f)).items():
        a,b=n.split(" | "); add("lead","shape: extra pull of the enclosed mass (old gas rings)",a,"s39_round.py",f"{s}, {z}",b,*map(float,v["c"]),float(v["gain"]),*map(float,v["cT"]),float(v["both"]))
for f in sorted(glob.glob(P+"/ord2_A_*.json")):
    z=os.path.basename(f)[7:-5]
    for n,v in json.load(open(f)).items(): add("lead","ordinary effect at fixed size; column size = T on top",n,"s39_ord.py",z,"as named",*map(float,v["A"]),float(v["field"]-v["round"]),None,None,None)
n0=len(rows)
for f in sorted(glob.glob(P+"/trials_*.tsv")):
    L=[l.split("\t") for l in open(f).read().splitlines()]; h=L[0]
    for l in L[1:]:
        d=dict(zip(h,l))
        if "family" not in d: add(os.path.basename(f)[7:-4],"data side",d.get("try","")+": "+d.get("what",""),"own",d.get("sample",""),d.get("note",""),*(float(d[k]) if d.get(k) not in (None,"","nan") else None for k in ("A_or_shift","err")),None,None,None,None); continue
        add(os.path.basename(f)[7:-4],"equation: "+d["family"],d["name"]+(f" ({d['constants']})" if d["constants"] not in ("none","") else ""),"s39_try.py",d["sample"],"thick gas and random motion",*(float(d[k]) if d.get(k) not in (None,"","nan") else None for k in ("size_if_free","size_err","gain_over_round","leftover_T","leftover_err","gain_over_action")))
open(os.path.join(H,"TRIALS.tsv"),"w").write("who\tkind\tname\tscript\tsample\tprediction_includes\tsize\tsize_err\tgain_over_round\tT_with_it\tT_err\tgain_with_T_or_over_action\n"+"\n".join(rows)+"\n")
names={(r.split("\t")[0],r.split("\t")[2]) for r in rows}; print(len(rows),"rows,",n0,"from the lead;",len(names),"different shapes or equations")
