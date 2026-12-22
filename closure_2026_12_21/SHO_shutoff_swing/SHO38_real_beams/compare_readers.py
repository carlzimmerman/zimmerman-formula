"""SHO38: second readers against first readers, line by line (source, galaxy, tracer). Writes compare_readers.out"""
import csv,glob
rd=lambda f:list(csv.DictReader(open(f),delimiter="\t")); A=[r for f in sorted(glob.glob("readers/R[1-6].tsv")) for r in rd(f)]; B=[r for f in ("second_readers/T1.tsv","second_readers/T2.tsv") for r in rd(f)]; tr=lambda t:"HI" if "HI" in t else "opt"; out=[]; n=dict(lines=0,resolution=0,statement=0,reading=0); gal=set()
def num(s):
    try: return float(s.split()[0].split("-")[-1])
    except (ValueError,IndexError): return None
for b in B:
    gal.add(b["galaxy"]); a=[r for r in A if r["galaxy"]==b["galaxy"] and r["source"]==b["source"] and tr(r["tracer"])==tr(b["tracer"])]
    if not a: out.append(f"only second: {b['galaxy']} {b['source']} {b['tracer']} {b['used_res']} {b['corrected']}"); continue
    a=a[0]; n["lines"]+=1; u,v=[num(r["used_res"]) or num(r["beam_maj"]) for r in (a,b)]; f=lambda r:" ".join(r[c][:12] for c in ("beam_maj","beam_min","used_res","vel_method","corrected"))
    d=[]
    if (u is None)!=(v is None) or (u and v and abs(u/v-1)>.15): d.append("resolution")
    if a["corrected"]!=b["corrected"]: d.append("statement")
    if a["vel_method"]!=b["vel_method"]: d.append("reading")
    for q in d: n[q]+=1
    if d: out.append(f"{b['galaxy']:12s}{b['source']:6s}{tr(b['tracer']):4s} {'+'.join(d):32s} first: {f(a):44s} second: {f(b)}")
print(f"{len(gal)} galaxies read twice, {n['lines']} lines in common; different: resolution {n['resolution']}, correction statement {n['statement']}, way of reading {n['reading']}"); print("\n".join(out))
