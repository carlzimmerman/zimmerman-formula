import json
R=[json.loads(l) for l in open("runs.jsonl")]; base=lambda r:(r["gas"],r["lens"],r["mg"],r["res"],r["dx"])==(.17,1.,1.5,1.,.032); rows={}
for r in sorted(R,key=lambda r:r["speed"]):
    m=r["read"]["map50"]; v=[]
    for k,n,d in (("gas","gas ",.17),("lens","lens x",1.),("mg","galaxies e12 ",1.5),("res","particles x",1.),("dx","cells ",.032)):
        if r[k]!=d: v.append(f"{n}{r[k]}")
    w=m["word"].replace("NO SCENE (gas lag)","no scene"); w={"SHUT":"S","WINDOW":"**W**","CANNOT TELL":"**C**"}.get(w,w)
    if not r["counts"]: w="out"
    rows.setdefault((r["ft"]!="canonical",not base(r),r["th"],r["mu"],-r["b"],", ".join(v)),[]).append(f"{r['speed']:.0f}: {m['chi2']:.0f} = {m['mass']:.0f}+{m['peaks']:.0f} ({m['dS'][0]:+.2f}, {m['dS'][1]:+.2f}) {w}" if m["chi2"]>45 else f"{r['speed']:.0f}: {m['chi2']:.1f} = {m['mass']:.1f}+{m['peaks']:.1f} ({m['dS'][0]:+.2f}, {m['dS'][1]:+.2f}) {w}")
T="| setting (theta, mu) | offset | speed at 721 kpc: chi2 = mass + peaks (galaxy minus gas, main, small) word |\n|---|---|---|\n"+"\n".join(f"| {'alt' if k[0] else 'canonical'} {k[2]}, {k[3]}{' ['+k[5]+']' if k[5] else ''} | {-k[4]} | {'; '.join(v)} |" for k,v in sorted(rows.items()))
open("RESULT_BLIND.md","w").write(open("result_text.in").read().replace("@TABLE@",T))
