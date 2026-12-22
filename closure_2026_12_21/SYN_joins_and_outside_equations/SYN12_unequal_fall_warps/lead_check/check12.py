# Lead's check of SYN12's size: the bend of one typical disc from the balance alone, own numbers, no lane code opened. python3 -B check12.py [MUT]
import sys, math
G=6.674e-11; Ms=1.989e30; kpc=3.0857e19; mut='MUT' in sys.argv; out={}
def gh(r, M200, c, gam):                       # pull at r of a halo with inner slope gam, outer slope 3, same M200 and scale radius as an NFW
    R200=(3*M200*Ms/(800*math.pi*8.53e-27))**(1/3)/kpc; rs=R200/c; n=4000
    f=lambda x: x**(2-gam)*(1+x)**(gam-3)
    I=lambda X: sum(f((i+.5)*X/n) for i in range(n))*X/n
    return G*M200*Ms*I(r/rs)/I(c)/(r*kpc)**2
for foot, full, lim in (('canonical',8.4e-13,1.7e-13),('alt',9.3e-13,1.8e-13)):
    if mut: full*=1e-4
    for name, dA in (('no reach limit',full),('reach as NWT26',lim)):
        for M200,c in ((1.2e12,8.5),(1.6e11*1.5,10.)):   # a counted halo and a fair-share one for about 3.7e10 Msun of baryons
            g=gh(12.,M200,c,.5); raw=.5/(1.5*2.5)*dA/g
            w=raw*.5*.27/2.4                       # half the pull across the line of sight, the paper's median reduction, and the law's extra stiffness (1.8 to 3.1)
            w2=raw*.5*.27
            print(f'{foot:9s} {name:15s} halo {M200:.1e}: halo pull at 12 kpc {g:.1e}, offset/radius {dA/g:.4f}, w1 {w:.1e} (stiffness from the law) to {w2:.1e} (from Newton); scatter 1.4e-3')
            out[foot,name,M200]=w2
big=max(v for k,v in out.items() if k[1]=='reach as NWT26'); free=max(v for k,v in out.items() if k[1]=='no reach limit')
print('limited reach stays under the whole scatter:', big<1.4e-3, '| without a limit the bend is larger by', round(free/big,1))
sys.exit(0 if big<1.4e-3 and free/big>3 else 1)
