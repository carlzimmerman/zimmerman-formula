import sys,json; from lib2 import *
# skies.py law hidden seed count tagout [slope table tag]
law,hid,seed,cnt,out=sys.argv[1],float(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),sys.argv[5]
S=Sky(law,seed); rng=np.random.default_rng(seed+7); Mo=Model(); res=[]
xs=[0,.5,1,1.3,2,3]
for i in range(0,cnt,10):
    x=[xs[(i+j)%6] for j in range(10)]; rr=Mo.run([S.make(rng,hid,a) for a in x])
    for a,r in zip(x,rr): res.append(dict(law=law,hid=hid,x=a,D=[round(float(t),3) for t in r['D']],can=float(r['can']),alt=float(r['alt']),gap=float(r['gap'])))
    json.dump(res,open(f'{HERE}/out/{out}_{law}_{int(hid*100)}_{seed}.json','w'))
