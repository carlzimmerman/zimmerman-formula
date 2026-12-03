"""Exact symbolic checks of linear dark stress on flat FLRW, in cosmic time."""
from pathlib import Path
import hashlib
import json
import sympy as sp

HERE = Path(__file__).resolve().parent


def require_zero(value):
    assert sp.simplify(sp.expand(value)) == 0


def polarization_tensor():
    # Generic scalar perturbation with an additional transverse component. All
    # components can depend on t and x; isotropy supplies the other directions.
    t,x,y,z = coords = sp.symbols('t x y z')
    a = sp.Function('a')(t)
    h = a.diff(t)/a
    metric = sp.diag(-1,a*a,a*a,a*a)
    inv = metric.inv()
    u = [1,0,0,0]
    fields = [sp.Function('P'+str(i))(t,x) for i in range(3)]
    pol = [0]+[f/a for f in fields]
    def gamma(i,j,k):
        return sum(inv[i,b]*(metric[k,b].diff(coords[j])+metric[j,b].diff(coords[k])
                             -metric[j,k].diff(coords[b]))/2 for b in range(4))
    # Exact FLRW covariant derivative of variation of the connection in P.a,
    # i.e. div A^{c a b} at linear order in P.
    def tensor(c,i,j):
        return pol[c]*u[i]*u[j]-u[c]*(u[i]*pol[j]+pol[i]*u[j])
    for i in range(4):
        for j in range(4):
            covdiv=sum(sp.diff(tensor(c,i,j),coords[c])+
                       sum(gamma(c,c,b)*tensor(b,i,j)+gamma(i,c,b)*tensor(c,b,j)+
                           gamma(j,c,b)*tensor(c,i,b) for b in range(4)) for c in range(4))
            if i==0 and j==0:
                expected=fields[0].diff(x)/a
            elif i==0 or j==0:
                p=fields[max(i,j)-1]
                expected=-(p.diff(t)+2*h*p)/a
            else:
                expected=0
            require_zero(covdiv-expected)
    return 16


def matter_variation():
    q,U,m,e,v,H,dq,b,f1,chi_x,amp_x,lf,lx,lxx,lxf = sp.symbols(
        'q U m e v H dq b f1 chi_x amp_x L_f L_X L_XX L_Xf')
    ls,dls,L = sp.symbols('L_S deltaL_S L')
    I=2*q*lx
    dI=(2*lx+4*q*q*lxx)*dq+2*q*lxf*f1
    rate=q+e*dq
    speed=U+e*b
    lxval=lx+e*(2*q*dq*lxx+lxf*f1)
    lsval=ls+e*dls
    # Physical orthonormal components; time component of covariant phase
    # gradient is +rate. lambda comes from normal unit equation.
    lam=2*lsval*rate**2
    pressure=speed**2/(2*m**2)+L+e*(lf*f1+I*dq)
    energy=-pressure+speed**2/m**2+2*(lxval-lsval)*rate**2+lam
    flux=-speed*e*amp_x/m**2-2*(lxval-lsval)*rate*e*chi_x+lam*e*v
    R=2*ls*q*(chi_x+q*v)
    def first(expr):
        return expr.diff(e).subs(e,0)
    require_zero(first(energy)-(U*b/m**2+q*dI-lf*f1))
    require_zero(first(pressure)-(U*b/m**2+lf*f1+I*dq))
    require_zero(first(flux)-(-U*amp_x/m**2-I*chi_x+R))
    # Independent shift derivative with the frame relative to the ADM normal.
    beta=sp.symbols('beta')
    normal_q=rate-beta*e*chi_x
    normal_U=speed-beta*e*amp_x
    X=normal_q**2-(e*chi_x)**2
    # S=|Dchi+qv|² to second order, no linear shift contribution.
    S=(e*chi_x+normal_q*e*v)**2
    Lshift=normal_U**2/(2*m**2)+lx*(X-q*q)+ls*S
    require_zero(first(Lshift.diff(beta).subs(beta,0))-(-U*amp_x/m**2-I*chi_x))
    # Hamiltonian of homogeneous phase: N L(f,q/N) varies as L-qI.
    N=sp.symbols('N', positive=True)
    localL=sp.Function('locL')
    adm=N*((U/N)**2/(2*m**2)+localL(q/N))
    require_zero(-adm.diff(N).subs(N,1)-(U**2/(2*m**2)+q*localL(q).diff(q)-localL(q)))
    return 5


def ward_identities():
    H,q,qt,U,Ut,I,It,If,Iq,Lf,Lff,m=sp.symbols('H q qt U Ut I It If Iq Lf Lff m')
    b,bt,s,dq,dIdt,dotpsi,phi=sp.symbols('b bt s dq dIdt psit phi')
    divj,divJ,lapS,lapC,X,Xt,divR=sp.symbols('divj divJ lapS lapC X Xt divR')
    st=b+U*phi
    dI=If*s+Iq*dq
    dlf=Lff*s+If*dq
    dLft=Lff*U+If*qt
    # No division by a background derivative (valid also at q=0,U=0).
    rho=U*b/m**2+q*dI-Lf*s+X
    p=U*b/m**2+I*dq+Lf*s
    rt=(Ut*b+U*bt)/m**2+qt*dI+q*dIdt-dLft*s-Lf*st+Xt
    enthalpy=U**2/m**2+q*I
    cont=dIdt+3*H*dI+divj-3*I*dotpsi
    amp=bt+3*H*b-lapS-3*U*dotpsi-phi*(Ut+3*H*U)-m**2*dlf
    energy=rt+3*H*(rho+p)-3*enthalpy*dotpsi+divJ
    diff=sp.expand(energy-q*cont-U*amp/m**2)
    diff=diff.subs(divJ,-U*lapS/m**2-I*lapC).subs(q*divj, -I*lapC+divR)
    # SymPy may present q*divj with negative sign; explicit additive substitution.
    diff=sp.expand(diff).subs(divR,Xt+3*H*X)
    bgF=(Ut+3*H*U)/m**2-Lf
    bgI=If*U+Iq*qt+3*H*I
    require_zero(diff-(bgF*(b+U*phi)+bgI*dq))
    Ds,Dc,Db,Ddq,Dphi=sp.symbols('Ds Dc Db Ddq Dphi')
    flux=-U*Ds/m**2-I*Dc
    flux_t=-Ut*Ds/m**2-U*(Db+U*Dphi-H*Ds)/m**2-It*Dc-I*(Ddq+q*Dphi-H*Dc)
    gradp=U*Db/m**2+Lf*Ds+I*Ddq
    require_zero(flux_t+4*H*flux+gradp+enthalpy*Dphi+bgF*Ds+(It+3*H*I)*Dc)
    return 2


def einstein_constraints():
    # All continuum variables below are Fourier amplitudes; L acts as D².
    H,Ht,K,h,rho,p,phi,psi,psit,B,Bt,j,jt,F,rt,L=sp.symbols(
        'H Ht K h rho p phi psi psit B Bt j jt F rt L')
    energy=L*psi-3*H*B-K*rho
    energy_t=L*(psit-2*H*psi)-3*Ht*B-3*H*Bt-K*rt
    momentum=B+K*j
    trace=K*p-Ht*phi-3*H*B-L*(phi-psi)/3
    continuity=-3*H*(rho+p)+3*h*psit-L*j
    constraints={Bt:trace,rt:continuity,B:psit+H*phi,Ht:-K*h}
    value=(energy_t+3*H*energy-L*momentum)
    for key,replacement in constraints.items():
        value=value.subs(key,replacement)
    require_zero(value)
    momentum_t=Bt+K*jt
    value=(momentum_t+3*H*momentum).subs(Bt,trace).subs(jt,-3*H*j-p-h*phi)
    require_zero(value.subs(Ht,-K*h).subs(phi,psi))
    return 2


if __name__=='__main__':
    counts=dict(polarization_Hilbert_components=polarization_tensor(),
                wave_and_ADM_variations=matter_variation(),
                energy_momentum_identities=ward_identities(),
                Einstein_constraint_propagation=einstein_constraints())
    print(json.dumps(dict(exact_zero_checks=counts,sympy=sp.__version__,
                          source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest()),indent=2))
