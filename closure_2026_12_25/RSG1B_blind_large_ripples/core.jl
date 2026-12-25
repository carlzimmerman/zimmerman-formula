# Reduced large-ripple equations, one wave along z, flux F through each layer constant:
#   N = F/P_z(s),   d(theta)/dt = N_zz,   d(s)/dt = -(C/F) d_z( N^2 theta_z )   (s = Dy_z/a0, P in a0/(4 pi G))
# kept exactly: mean of s; mean of Q(s) - C theta^2/2, Q = int P ds
# units: length 1/k, time = small-ripple e-folding time (then C = D_z0^2/K_zz0). sgn=-1: lam of opposite sign.
const X0="0.3"; const EPS="0.003"
struct Par{T}; sx::T; s0::T; F::T; C::T; D0::T; eps::T; K::T; end
Dlaw(x,D0,e)= max(D0,x/(1+x))+e*x
function Pz(s,p::Par)            # flux along z
  p.sx==0 && return s>0 ? Dlaw(s,p.D0,p.eps) : (s==0 ? p.D0 : -Dlaw(-s,p.D0,p.eps))
  r=sqrt(s*s+p.sx*p.sx); Dlaw(r,p.D0,p.eps)*s/r
end
function par(T,Adeg;sgn=1)
  x0=parse(T,X0); e=parse(T,EPS); D0=T(8)/T(108)
  c = Adeg==45 ? sqrt(T(2))/2 : cos(T(Adeg)*T(pi)/180); sn = Adeg==0 ? T(0) : sqrt(1-c*c)
  P=Dlaw(x0,D0,e); Kl=1/(1+x0)^2+e; K=Kl*c*c+P/x0*sn*sn
  F=P*c; Par{T}(x0*sn,x0*c,F,sgn*F*F/K,D0,e,K)
end
# (1) Galerkin on half a wavelength (even ripples): s and theta in cosines up to M, n points
struct Spec{T}; M::Int; n::Int; cs::Matrix{T}; sn::Matrix{T}; end
zpts(T,n)=[T(pi)*(2i-1)/(2n) for i=1:n]
Spec(T,M,n)=(z=zpts(T,n); Spec{T}(M,n,[cos(m*z[i]) for i=1:n,m=1:M],[sin(m*z[i]) for i=1:n,m=1:M]))
nth(o::Spec)=o.M
function rhs!(du,u,p::Par{T},o::Spec{T}) where T   # u = s at points (always inside the M modes), theta modes
  n,M=o.n,o.M; N=[p.F/Pz(u[i],p) for i=1:n]; f=similar(N)
  for i=1:n; a=zero(T); for m=1:M; a-=o.sn[i,m]*(m*u[n+m]); end; f[i]=N[i]*N[i]*a; end
  b=similar(u,M)
  for m=1:M; a=zero(T); c=zero(T); for i=1:n; a+=o.cs[i,m]*N[i]; c+=o.sn[i,m]*f[i]; end
    du[n+m]=-m*m*a*2/n; b[m]=-p.C/p.F*m*c*2/n; end
  for i=1:n; a=zero(T); for m=1:M; a+=o.cs[i,m]*b[m]; end; du[i]=a; end
end
# (2) cells of size h, differences that keep both conserved quantities exactly. per: whole periodic box, else mirror ends
struct FD{T}; n::Int; h::T; per::Bool; end
nth(o::FD)=o.n
function rhs!(du,u,p::Par{T},o::FD{T}) where T
  n=o.n; ih=1/o.h^2; N=[p.F/Pz(u[i],p) for i=1:n]; g=p.C/p.F*ih
  for i=1:2n; du[i]=zero(T); end
  for i=1:n
    r=i+1; if i==n; o.per || break; r=1; end
    a=(N[r]-N[i])*ih; du[n+i]+=a; du[n+r]-=a
    b=g*N[i]*N[r]*(u[n+r]-u[n+i]); du[i]-=b; du[r]+=b
  end
end
# adaptive Dormand-Prince
const A21=1//5; const TAB=((1//5,),(3//40,9//40),(44//45,-56//15,32//9),(19372//6561,-25360//2187,64448//6561,-212//729),
 (9017//3168,-355//33,46732//5247,49//176,-5103//18656),(35//384,0//1,500//1113,125//192,-2187//6784,11//84))
const E5=(71//57600,0//1,-71//16695,71//1920,-17253//339200,22//525,-1//40)
function run(u0::Vector{T},p,o,n;tol,tmax,dt0,stop=(u,t)->false,smin,rec=(u,t)->nothing,maxstep=10^6) where T
  tab=map(r->map(T,r),TAB); e5=map(T,E5); u=copy(u0); t=zero(T); dt=T(dt0)
  k=[similar(u) for _=1:7]; rhs!(k[1],u,p,o); ns=0; Nmax=one(T); w=similar(u); tc=T(-1); why="time limit"
  while t<tmax && ns<maxstep
    ns+=1; dt=min(dt,tmax-t); bad=false
    for j=1:6
      for i in eachindex(u); a=zero(T); for l=1:j; c=tab[j][l]; c==0 || (a+=c*k[l][i]); end; w[i]=u[i]+dt*a; end
      if minimum(@view w[1:n])<=0; bad=true; break; end
      rhs!(k[j+1],w,p,o)
    end
    if bad
      dt/=2; if dt<T(1e-13)*max(t,T(1e-3)); why="Dy_z reached 0"; break; end
      continue
    end
    er=zero(T); for i in eachindex(u); a=zero(T); for l=1:7; a+=e5[l]*k[l][i]; end; er=max(er,abs(a)*dt/(abs(u[i])+(i>n ? T(1e-6) : T(0)))); end
    if er<=tol
      t+=dt; u.=w; k[1].=k[7]; m=minimum(@view u[1:n])
      Nm=maximum(p.F/Pz(u[i],p) for i=1:n); Nmax=max(Nmax,Nm); rec(u,t)
      if tc<0 && p.sx==0 && m<T(8)/100; tc=t; end
      if m<smin; why="Dy_z reached 0"; break; end
      if stop(u,t); why="stopped"; break; end
    end
    dt*= er==0 ? T(4) : clamp(T(0.9)*(tol/er)^(T(1)/5),T(0.2),T(4))
  end
  (u=u,t=t,why=why,Nmax=Nmax,tcorner=tc,ns=ns)
end
function start(p::Par{T},o,a) where T
  z=zpts(T,o.n); s=[p.s0*(1+a*cos(x)) for x in z]; g=a*p.s0*p.K/p.F
  th= o isa FD ? [g*cos(x) for x in z] : [m==1 ? g : zero(T) for m=1:o.M]; vcat(s,th)
end
function books(u,p,o,n) # mean s, mean e = Q - C theta^2/2
  th2= o isa FD ? sum(abs2,u[n+1:2n])/n : sum(abs2,u[n+1:end])/2
  (sum(u[1:n])/n, sum(Qof(u[i],p) for i=1:n)/n-p.C*th2/2)
end
Qof(s,p::Par{T}) where T = begin # potential part of the push, integral of P d|Dy|
  r=sqrt(s*s+p.sx*p.sx); xc=T(8)/100; b=p.eps*r*r/2
  r<=xc ? p.D0*r+b : p.D0*xc+(r-xc)-log((1+r)/(1+xc))+b
end
