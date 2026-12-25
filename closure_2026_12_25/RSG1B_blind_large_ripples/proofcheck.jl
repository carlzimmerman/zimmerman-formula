# V = mean of (T - mean T)(e - mean e): V' = mean N (Q - ebar) - (3/2) C mean N theta^2, first part <= 0 if ebar >= Q(sbar).
# And how the end is approached.
include("core.jl"); using Printf
function labT(v,n,h)
  T=eltype(v); d=zeros(T,n); sl=zero(T)
  for i=1:n-1; sl+=v[n+i]*h; d[i+1]=d[i]+sl*h; end
  d.-sum(d)/n
end
Vf(v,p,n,h)=(d=labT(v,n,h); sum(d[i]*(Qof(v[i],p)-p.C*v[n+i]^2/2) for i=1:n)/n)
function parts(v,p,o,n)
  N=[p.F/Pz(v[i],p) for i=1:n]; b=books(v,p,o,n)[2]
  sum(N[i]*(Qof(v[i],p)-b) for i=1:n)/n, -p.C*3/2*sum(N[i]*v[n+i]^2 for i=1:n)/n
end
function go(A,g)
  T=BigFloat; n=6; p=par(T,A); o=FD(n,T(pi)/n,false); u=start(p,o,T(1)/100); u[n+1:2n].*=T(g); H=Tuple{T,Vector{T}}[]
  r=run(u,p,o,n;tol=T(1e-9),tmax=T(30),dt0=1e-5,smin=1e-4*p.s0,rec=(v,t)->push!(H,(t,copy(v))))
  Vs=[Vf(h[2],p,n,o.h) for h in H]; mono=all(diff(Vs).<0); up=maximum(parts(h[2],p,o,n)[1] for h in H)
  j=length(H)*2÷3; Vd=(Vs[j+1]-Vs[j-1])/(H[j+1][1]-H[j-1][1]); q=parts(H[j][2],p,o,n)
  @printf("A=%d clock ripple x %.1f: ebar-Q(rest) = %.1e; V falls at every step: %s; largest first part %.2e; V' at one instant %.4e, formula %.4e; largest Dy_z %.3f a0\n",A,g,Float64(books(u,p,o,n)[2]-Qof(p.s0,p)),mono,Float64(up),Float64(Vd),Float64(q[1]+q[2]),Float64(maximum(maximum(h[2][1:n]) for h in H)))
  g==1 || return
  m=[Float64(minimum(h[2][1:n])/p.s0) for h in H]; tt=[Float64(h[1]-H[end][1]) for h in H]
  pw= A==0 ? 1 : 3; k1=findfirst(<(0.01),m); k2=length(m); te=tt[k2]+m[k2]^pw/(m[k1]^pw-m[k2]^pw)*(tt[k2]-tt[k1])
  ks=[findfirst(<(q),m) for q in (0.1,0.03,0.01,0.003)]
  for k in ks; @printf("   smallest Dy_z/rest %.4f, time left %.3e\n",m[k],te-tt[k]); end
  println("   local power ",[round(log(m[ks[i]]/m[ks[i+1]])/log((te-tt[ks[i]])/(te-tt[ks[i+1]])),digits=3) for i=1:3])
end
for A in (0,45), g in (1.0,0.0,-0.5); go(A,g); end
