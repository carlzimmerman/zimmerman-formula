# A ripple that has grown from nothing (no loose short ripples in it): boundary problem in time, not a march.
# Q_m'' = -C m^4 N_m(Q);  early: Q_m' = m^2 Q_m ; at the last instant Q = Qbar + B cos z, B set by the wanted smallest Dy_z.
include("core.jl"); using Printf, LinearAlgebra
Kz(s,p)= begin h=1e-7*max(s,1e-3); (Pz(s+h,p)-Pz(s-h,p))/(2h) end
Qmin(p)=Qof(0.0,p)
function sofQ(Q,p) # invert on s>0
  lo,hi=0.0,1.0; while Qof(hi,p)<Q; hi*=2; end
  for _=1:60; m=(lo+hi)/2; Qof(m,p)<Q ? (lo=m) : (hi=m); end; (lo+hi)/2
end
function solve(A,M,Nt;T=7.5,cut=0.01)
  p=par(Float64,A); n=4M+8; z=zpts(Float64,n); cs=[cos(m*x) for x in z,m=1:M]; pr=2/n*cs'
  Qb=Qof(p.s0,p); Bf=Qb-Qof(cut*p.s0,p)
  y=range(0,1,length=Nt+1); t=[T*(1-(1-x)^2.0*0.97-0.03*(1-x)) for x in y]   # finer near the end
  W=zeros(M,Nt+1); ok=true
  for fr in vcat(0.05:0.05:0.95,0.97,0.98,0.99,1.0)
    B=Bf*fr; W .*= fr==0.05 ? 0 : 1; fr==0.05 && (W[1,:].=B.*exp.(t.-T)); W[:,end].=0; W[1,end]=B
    for it=1:60
      # block tridiagonal Newton for nodes 1..Nt
      Dg=Vector{Matrix{Float64}}(undef,Nt); up=Vector{Vector{Float64}}(undef,Nt); lw=similar(up); R=Vector{Vector{Float64}}(undef,Nt)
      for j=1:Nt
        q=Qb.+cs*W[:,j]; q=max.(q,Qmin(p)+1e-12); s=[sofQ(x,p) for x in q]; P=[Pz(x,p) for x in s]; N=p.F./P; dN=[-p.F*Kz(s[i],p)/P[i]^3 for i=1:n]
        g=[-p.C*m^4 for m=1:M].*(pr*N); J=[-p.C*m^4 for m=1:M].*(pr*(dN.*cs))
        if j==1
          h=t[2]-t[1]; m2=[Float64(m^2) for m=1:M]   # half-cell: Q'' ~ 2/h[(Q2-Q1)/h - m^2 Q1]
          R[1]=2/h*((W[:,2]-W[:,1])/h-m2.*W[:,1])-g; Dg[1]=diagm(-2/h^2 .-2/h*m2)-J; up[1]=fill(2/h^2,M); lw[1]=zeros(M)
        else
          a=t[j]-t[j-1]; b=t[j+1]-t[j]; ca=2/(a*(a+b)); cb=2/(b*(a+b))
          R[j]=ca*W[:,j-1]+cb*W[:,j+1]-(ca+cb)*W[:,j]-g; Dg[j]=diagm(fill(-(ca+cb),M))-J; up[j]=fill(cb,M); lw[j]=fill(ca,M)
        end
      end
      G=Vector{Matrix{Float64}}(undef,Nt); r=copy(R)
      Dl=lu(Dg[1]); G[1]=Dl\diagm(up[1]); r[1]=Dl\r[1]
      for j=2:Nt; Dl=lu(Dg[j]-lw[j].*G[j-1]); G[j]=Dl\diagm(up[j]); r[j]=Dl\(r[j]-lw[j].*r[j-1]); end
      d=zeros(M,Nt); d[:,Nt]=r[Nt]; for j=Nt-1:-1:1; d[:,j]=r[j]-G[j]*d[:,j+1]; end
      st=min(1.0,0.3*Bf/maximum(abs,d)); it>25 && (st*=0.5); W[:,1:Nt].-=st*d
      maximum(abs,d)<1e-11*Bf && break
      it==60 && (ok=false; @printf("   not converged at B fraction %.2f, last step %.1e\n",fr,maximum(abs,d)/Bf))
    end
  end
  # start: first cosine part of Dy_z equal to 0.01 s0
  amp=[ (s=[sofQ(max(x,Qmin(p)),p) for x in Qb.+cs*W[:,j]]; 2/n*sum(s.*cs[:,1])/p.s0) for j=1:Nt+1]
  j=findfirst(>(0.01),amp); ts=t[j-1]+(t[j]-t[j-1])*log(0.01/amp[j-1])/log(amp[j]/amp[j-1])
  q=Qb.+cs*W[:,j]; w2=M>1 ? W[2,j]/W[1,j] : 0.0
  (T-ts, amp[end], w2, ok, p.F/Pz(sofQ(minimum(Qb.+cs*W[:,Nt+1]),p),p))
end
println(" A  smallest Dy_z/its rest value at end | M  time steps | time from 1 per cent to end | N at end | share of 2nd harmonic at start")
for A in (0,45), cut in (0.3,0.1,0.01)
  for (M,Nt) in (cut==0.01 ? ((4,400),(8,400),(8,800),(16,400)) : ((8,400),))
    r=solve(A,M,Nt;cut=cut); @printf("%2d  %.2f | %2d %4d | %.4f | %.4g | %.2e  %s\n",A,cut,M,Nt,r[1],r[5],r[3],r[4] ? "" : "(NOT CONVERGED)"); flush(stdout)
  end
end
