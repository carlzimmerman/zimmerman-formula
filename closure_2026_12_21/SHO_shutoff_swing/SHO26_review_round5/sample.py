import sys,random
sys.dont_write_bytecode=True
sys.path.insert(0,'../SHO19_gap_map')
import regmap
rows=regmap.load(); SEED=20261221
s=random.Random(SEED).sample(rows,40)
print('seed',SEED,'rows',len(rows))
for x in s:
    print('###',x['kid'],'=>',regmap.classify(x),'|',' | '.join(f'{k}={v}' for k,v in x.items() if k!='kid' and v))
