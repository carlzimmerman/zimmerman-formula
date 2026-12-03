"""Linear superposition of the new response on ISO1's exterior neighbors."""
import json
import sys

import numpy as np

import joint as j

folder = j.root.parent / "ISO1_g11a_isolation_selection"
ns = {"__file__":str(folder/"iso1_g11a.py")}
prefix = (folder/"iso1_g11a.py").read_text().split("def show(tag, g, GROUPS):")[0]
exec(compile(prefix,ns["__file__"],"exec"),ns)
src = ns["SRC_P"]
ns["SRC_P"] = src[:src.index("# SRH1 prefix")] + src[src.index("def M3_formB"):src.index("# neighbour projection")]
lib = ns["build"](str(folder/"iso1_nb_iso.npz"),None)

def offsets(x,s,b0,p,k,width,area=False,n=64):
    t,w = np.polynomial.legendre.leggauss(n)
    cosine = np.cos(np.pi*(1+t)/2)
    R = j.r[:,None,None]
    if area:
        edges = np.geomspace(.03,3.,16)[3:]
        left, right = edges[:-1], edges[1:]
        nodes, weight = np.polynomial.legendre.leggauss(8)
        rad = (left+right + (right-left)*nodes[:,None])/2
        rw = weight[:,None]*rad/(left+right)
        R = rad.ravel()[:,None,None]
    s = np.array(s)[None,:,None]
    d2 = R*R + s*s - 2*R*s*cosine
    numerator = R*R - 2*R*s*cosine + s*s*(2*cosine*cosine-1)
    inside = 1.-s*cosine/R
    b = b0*x**p
    c = k*b if k else b+width
    def component(a):
        z = np.sqrt(d2+a*a)
        shear = numerator/(z*(a+z)**2)
        flux = inside * 2/(a+z) - 1/z
        val = np.einsum("ijk,k->ij", shear,w/2)
        check = np.einsum("ijk,k->ij", flux,w/2)
        assert np.max(abs(val-check))<2e-6
        if area:
            return np.einsum("ij,ijk->jk",rw,val.reshape(8,len(j.r),-1))
        return val
    return np.sqrt(x)*(component(b)-component(c))

def evaluate(b0,p,k,width,area=False,n=64):
    neighbour = {}
    for i,m in enumerate(lib["MJ"]):
        if any(np.any(count[:,i]) for count in lib["NCNT"]):
            neighbour[i] = offsets(m*10**.17/j.M0,lib["SC"],b0,p,k,width,area,n)
    result = {}
    x,weights = j.stacks["CENTRAL"]
    centered = weights @ j.projection(j.r,x,b0,p,.5,k,width,area)
    for foot,amp in j.amps.items():
        ext = np.zeros_like(centered)
        inner = np.zeros_like(centered)
        host = np.zeros_like(centered)
        for q,bin_ in enumerate(lib["BINS"]):
            lg = bin_["lmG_med"] + .095 + .15*bin_["fe"]
            rta = lib["r_ta"](foot,lg)
            mask = lib["SC"] >= rta
            for i,term in neighbour.items():
                count = lib["NCNT"][q][:,i]
                ext[q] += term @ (count*mask)
                inner[q] += term @ (count*~mask)
            rh = min(3., np.sqrt(lib["G"]*10**lg*lib["MS"]/1e-15)/lib["MPC"])
            host[q] = .013*offsets(3*10**lg/j.M0,[.68*rh],b0,p,k,width,area,n).ravel()
        def grade(term):
            model = np.zeros(60)
            model[lib["ALLIDX"]] = j.base[foot+"/CENTRAL"] + amp*(centered+term).ravel()
            return lib["grade"](model)
        result[foot] = dict(original=grade(0.),exterior=grade(ext+host),
                            all_neighbors=grade(ext+host+inner),extra_exterior=(amp*ext).tolist(),
                            extra_inner=(amp*inner).tolist(), extra_host=(amp*host).tolist())
    return result

if __name__=="__main__":
    result = dict(primary=evaluate(.25,1/6,6.5,None),
                  second=evaluate(.23,.2,None,1.20),
                  constant_width=evaluate(.25,1/6,None,1.43),
                  area_width=evaluate(.25,1/6,None,1.43,area=True),
                  favourable_width=j.galaxy(.25,1/6,width=1.43,corner="FAVOURABLE"))
    refined = evaluate(.25,1/6,None,1.43,n=128)
    for f,v in refined.items():
        assert abs(v["exterior"]["chi2"]-result["constant_width"][f]["exterior"]["chi2"])<1e-6
    report = json.dumps(result,indent=2,allow_nan=False)
    if len(sys.argv)>1:
        with open(sys.argv[1],"x") as out:
            print(report,file=out)
    else:
        print(report)
