"""review: every reading of every stored case, own reader, own misfit from k, d, s. Run from the repository root."""
import json,glob,math
O=[.31,.18];EO=[.085,.078]
def word(c,m): return "SHUT" if c>=34.6 and m>=11.8 else "WINDOW" if c<16.3 and m<11.8 else "CT"
if __name__=="__main__":
  for f in sorted(glob.glob("_external_data/cxc4/cases/*.json"))+sorted(glob.glob("_external_data/cxc4/wide/cases/*.json")):
    o=json.load(open(f));print(o["name"],"hit",o["hit"],"tried"," ".join("%.2f:%.2f"%tuple(t) for t in o["tried"]))
    for r in o["reads"]:
        z=r["score"]["main"]; p=r["score"]["place"]; k=r["maps"]["50"]["k"]
        print("   v%5.0f near%4.0f vp%6.0f vf%.2f"%(r["v"],r["near"],r["v_pass"],r["vf"]),("c%6.1f m%6.1f p%6.1f %s chk %s"%(z["c"],z["mass"],z["peaks"],z["word"],word(z["c"],z["mass"]))) if z else "NO READING","place",("%.1f %s"%(p["c"],p["word"])) if p else None,"s %.0f %.0f"%(1e3*r["s"][0],1e3*r["s"][1]),"d %.0f %.0f"%(1e3*r["maps"]["50"]["d"][0],1e3*r["maps"]["50"]["d"][1]),"np",r["maps"]["50"]["npeaks"],"ng",r["npeaks_gas"],"res%.4f mom%.4f kept%.4f"%(r["res"],r["mom"],r["kept"]))
