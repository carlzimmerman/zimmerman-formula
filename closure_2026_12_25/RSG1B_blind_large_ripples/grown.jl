# A ripple with no loose short ripples in it: it has grown out of nothing. Solved as a boundary problem in time (not a march):
# early: every mode purely growing, theta = (K/F)(s - s0); last instant: s = s0 (1 + (1-cut) cos z). Cells as in core.jl, midpoint rule in time.
include("core.jl"); using Printf, LinearAlgebra, SparseArrays
function jac(u,p,o) # d rhs/du by complex-free central differences on colours of cells (coupling reaches 1 cell)
  n=o.n; I=Int[];J=Int[];V=Float64[]; a=similar(u); b=similar(u)
  for blk=0:1, col=1:3
    ids=col:3:n; h=[1e-6*(blk==0 ? max(u[i],1e-4) : 1.0) for i in ids]; up=copy(u); um=copy(u)
    for (q,i) in enumerate(ids); up[blk*n+i]+=h[q]; um[blk*n+i]-=h[q]; end
    rhs!(a,up,p,o); rhs!(b,um,p,o)
    for (q,i) in enumerate(ids), r=max(1,i-1):min(n,i+1), w=0:1
      v=(a[w*n+r]-b[w*n+r])/(2h[q]); v!=0 && (push!(I,w*n+r);push!(J,blk*n+i);push!(V,v)); end
  end
  sparse(I,J,V,2n,2n)
end
function solve(A,n,Nt,cuts;T=7.0)
  p=par(Float64,A); o=FD(n,pi/n,false); z=zpts(Float64,n); q=p.K/p.F
  y=range(0,1,length=Nt+1); t=[T*(1-0.985*(1-x)^2.5-0.015*(1-x)) for x in y]
  U=vcat([vcat(p.s0*(1 .+0.05*exp(tt-T)*cos.(z)),q*p.s0*0.05*exp(tt-T)*cos.(z)) for tt in t]...); D=2n; tot=D*(Nt+1); out=[]
  seq=vcat(0.95:-0.05:0.35,0.3:-0.02:0.1,0.09:-0.01:0.02)
  seq=filter(x->x>=minimum(cuts)-1e-9,sort(union(seq,cuts),rev=true))
  for cut in seq
    good=false
    for it=1:40
      I=Int[];J=Int[];V=Float64[]; R=zeros(tot); pu(i,j,v)=(push!(I,i);push!(J,j);push!(V,v))
      for i=1:n; R[i]=U[n+i]-q*(U[i]-p.s0); pu(i,n+i,1.0); pu(i,i,-q); end
      f=zeros(D)
      for j=1:Nt
        a=(j-1)*D; b=j*D; dt=t[j+1]-t[j]; um=(U[a+1:a+D]+U[b+1:b+D])/2; rhs!(f,um,p,o); Jm=jac(um,p,o); r0=n+(j-1)*D
        R[r0+1:r0+D]=U[b+1:b+D]-U[a+1:a+D]-dt*f
        for i=1:D; pu(r0+i,a+i,-1.0); pu(r0+i,b+i,1.0); end
        rI,rJ,rV=findnz(Jm); for q2 in eachindex(rV); pu(r0+rI[q2],a+rJ[q2],-dt/2*rV[q2]); pu(r0+rI[q2],b+rJ[q2],-dt/2*rV[q2]); end
      end
      r0=n+Nt*D; for i=1:n; R[r0+i]=U[Nt*D+i]-p.s0*(1+(1-cut)*cos(z[i])); pu(r0+i,Nt*D+i,1.0); end
      d=sparse(I,J,V,tot,tot)\R; st=1.0
      for j=0:Nt, i=1:n; k=j*D+i; d[k]>0 && (st=min(st,0.7*U[k]/d[k])); end   # keep Dy_z positive
      it>15 && (st*=0.5); U-=st*d; m=maximum(abs,d)
      m<1e-9 && (good=true; break)
    end
    if any(c->isapprox(c,cut),cuts) || !good
      amp=[2/n*sum(U[j*D+i]*cos(z[i]) for i=1:n)/p.s0 for j=0:Nt]; j=findfirst(>(0.01),amp)
      ts=t[j-1]+(t[j]-t[j-1])*log(0.01/amp[j-1])/log(amp[j]/amp[j-1]); a2=2/n*sum(U[(j-1)*D+i]*cos(2z[i]) for i=1:n)/p.s0
      b1=books(U[Nt*D+1:end],p,o,n); smin=minimum(U[Nt*D+1:Nt*D+n]); V=0.0
      @printf("%2d  %.2f | %2d %4d | %8.4f | %.4g | %.1e | %.1e %s\n",A,cut,n,Nt,T-ts,p.F/Pz(smin,p),a2,b1[2]/Qof(p.s0,p)-1,good ? "" : "NOT CONVERGED, stopped here"); flush(stdout)
      good || return
    end
  end
end
println(" A  1-(last ripple size) | cells  time steps | time from 1 per cent | largest N | 2nd harmonic at 1 per cent | change of mean e")
for A in (0,45); solve(A,8,300,[0.5,0.2,0.1,0.05,0.02]); solve(A,16,300,[0.5,0.2,0.1,0.05,0.02]); solve(A,16,600,[0.5,0.2,0.1,0.05,0.02]); solve(A,24,300,[0.5,0.2,0.1,0.05,0.02]); end
