"""Rest state of n evenly mixed equal clocks (S3) at the eight radii, against T2; and how much charge of another clock an otherwise perfect halo may hold."""
import json,os,numpy as np
G=43007.1;H=os.path.dirname(os.path.abspath(__file__));law=lambda g,a0:g/2+np.sqrt(g*g/4+g*a0)
def xx(g,k):b=g+k;return ((k-g)+np.sqrt((g-k)**2+4*(1+k)*g))/(2*(1+k))   # x^2 = (1-x)(g + k x), k = other charge over own charge, g = g_b/a0
r=np.geomspace(.01,3000,40000)
for l in open(H+"/parts/T2.jsonl"):
    o=json.loads(l);a0=dict(can=9.3603e-11*3.0857e13,alt=1.1312e-10*3.0857e13)[o["ft"]];n=int(o["a4"]);a=4/(1+2**.5);g=G*2/(r+a)**2;D=n*a0*xx(g/a0,n-1);Q=np.minimum(np.maximum.accumulate(D*r*r/G),24);R=np.geomspace(2,.8*o["edge"],8);t=np.interp(R,r,g+G*Q/r**2);gR=G*2/(R+a)**2
    print(o["ft"],"n",n,o["a3"],"run",o["mean"],"rest state",np.log10(t/law(gR,a0)).round(3).tolist(),"R1",o["R1"],"energy miss %.1e"%o["miss"],"cap %.1e"%o["cap"],"largest swing",max(o["swing"]))
print("limit x -> (n-1)/n at vanishing ordinary pull:",[(n,float(n*xx(1e-9,n-1))) for n in(2,3,10)])
for ft,a0 in(("canonical",2888.3),("alt",3490.6)):
  for M,rh,edge in((.1,2,(25.8,23.5)),(2.,4,(69.7,63.5)),(10.,8,(118.7,108.2))):
    a=rh/(1+2**.5);R=np.geomspace(2,.8*edge[ft=="alt"],8);g=G*M/(R+a)**2/a0;f=np.linspace(0,.6,6001);m=np.array([np.log10((g+xx(g,k)*(1+k))/(g/2+np.sqrt(g*g/4+g))).max() for k in f/(1-f)]);print(ft,f"{M*1e10:.0e} share of another clock, mixed evenly, that raises the pull by 0.068 dex somewhere: {f[m>.068][0]:.3f}, by 0.10: {f[m>.1][0]:.3f}")
