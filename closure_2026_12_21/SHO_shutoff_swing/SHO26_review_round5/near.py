import sys,re
sys.dont_write_bytecode=True
sys.path.insert(0,'../SHO19_gap_map')
import regmap
def near(lo=0.45*0.7,hi=0.63*1.3):
    out=[]
    for x in regmap.load():
        v=[]
        for f in (x['kappa'],x['options']):
            for t in re.findall(r'\d*\.?\d+(?:e[-+]?\d+)?',f or ''):
                try: 
                    if lo<=float(t)<=hi: v.append(float(t))
                except ValueError: pass
        if v: out.append((x,v,regmap.classify(x)))
    return out
if __name__=='__main__':
    for x,v,c in near():
        if c!='N': print(x['kid'],c,x['cls'],v,'|',x['mechanism'][:140],'|',x['verdict'][:260],'|',x['path'])
