"""BREAKER's own deep-law join for ONEMU, from E1 to E3 only. Units r_0 (balance radius), V^2 = sqrt(G M a0), m = mu V/H.
Rest: n' = -s^2 (3 + m^2 X), X' = sqrt(n)/s.  Outside, law weak and 1/mu long: X = -A/s.
Join: slope and level equal gives X = -sqrt n; charge zero gives s^3 (3 + m^2 X) = 2 n. CHECK_MUTATE=1 leaves Lambda out: exit 1."""
import math, os, sys
L=0. if os.environ.get('CHECK_MUTATE')=='1' else 3.
def run(m,c,h=.004):
    s=1e-3; n=1.; X=math.log(s)+c; z=math.log(s)
    f=lambda z,n,X:(-math.exp(3*z)*(L+m*m*X),math.sqrt(max(n,0)))
    last=None
    while z<4:
        q=math.exp(3*z)*(L+m*m*X)-2*n
        if q>0: return s0+(s-s0)*(-q0)/(q-q0), n0+(n-n0)*(-q0)/(q-q0), X0+(X-X0)*(-q0)/(q-q0)
        s0,n0,X0,q0=math.exp(z),n,X,q
        a=f(z,n,X); b=f(z+h/2,n+h/2*a[0],X+h/2*a[1]); d=f(z+h/2,n+h/2*b[0],X+h/2*b[1]); e=f(z+h,n+h*d[0],X+h*d[1])
        n+=h/6*(a[0]+2*b[0]+2*d[0]+e[0]); X+=h/6*(a[1]+2*b[1]+2*d[1]+e[1]); z+=h; s=math.exp(z)
        if n<=0: return None
    return None
def joins(m):
    out=[]; p=None
    for i in range(120):
        c=2-.1*i; r=run(m,c); v=None if r is None else r[2]+math.sqrt(r[1])
        if p and v is not None and p[1]*v<0:
            a,b,fa=p[0],c,p[1]
            for _ in range(25):
                q=(a+b)/2; r=run(m,q)
                if r is None: break
                g=r[2]+math.sqrt(r[1])
                if g*fa>0:a=q
                else:b=q
            if r and abs(r[2]+math.sqrt(r[1]))<1e-3: out.append((round(r[0],4),round(r[1],4)))
        p=None if v is None else (c,v)
    return out
ok=False
for m in (.001,.3,.9,1.2,1.4,1.47,1.5,2,3):
    j=joins(m); print('m',m,'joins (r_j/r_0, mass left)',j,flush=True)
    if m==.001 and j: ok=abs(j[0][0]-.4**(1/3))<2e-3
print('m = 0 by hand: r_j^3 = 2/5, mass left 3/5'); print('checks failed',0 if ok else 1); sys.exit(0 if ok else 1)
