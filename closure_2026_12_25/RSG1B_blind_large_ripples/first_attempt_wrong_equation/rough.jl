# rough starts, whole periodic box, plain differences on cells of fixed size; and the control (lam with opposite sign)
include("core.jl"); using Printf, Random
struct FD{T}; n::Int; h::T; end
function rhs!(du,u,p::Par{T},o::FD{T}) where T
  n=o.n; ih=1/o.h^2; N=[p.F/Pz(u[i],p) for i=1:n]
  for i=1:n; l=i==1 ? n : i-1; r=i==n ? 1 : i+1
    du[n+i]=(N[l]+N[r]-2N[i])*ih; du[i]=-p.C*(u[n+l]+u[n+r]-2u[n+i])*ih*N[i]/p.F; end
end
seps(T,x)=parse(T,x)
println("== rough starts: random numbers in every cell, rms 1 per cent, unit wave = 2 pi; 4 seeds each: time to end (earliest, latest)")
println(" A cells-per-wave box(waves) | t_end min max | predicted ln(1/a)/rate of fastest | largest N")
for A in (0,45), cpw in (8,16,32), box in (4,8,16)
  p=par(Float64,A); n=cpw*box; h=2pi/cpw; ts=Float64[]; Nm=0.0; w=""
  for sd=1:4
    rng=MersenneTwister(100sd+1); s=[p.s0*(1+0.01*randn(rng)) for _=1:n]; th=[0.01*p.s0*p.K/p.F*randn(rng) for _=1:n]; th.-=sum(th)/n
    r=run(vcat(s,th),p,FD(n,h),n;tol=1e-9,tmax=30.0,dt0=1e-4,smin=1e-5*p.s0); push!(ts,r.t); Nm=max(Nm,r.Nmax); w=r.why
  end
  @printf("%2d %3d %3d | %.4f %.4f | %.4f | %.4g  %s\n",A,cpw,box,minimum(ts),maximum(ts),log(100)*(h/2)^4^1/4^0/1*0+log(100)/(4/h^2),Nm,w); flush(stdout)
end
println("== rough but smooth: random waves of lengths 1 to 1/4 only (1 per cent rms), 50 digits, same start on finer cells")
setprecision(BigFloat,170)
for A in (0,45), cpw in (12,16,24,32)
  T=BigFloat; p=par(T,A); n=cpw*2; h=2T(pi)/cpw; rng=MersenneTwister(7); am=[(randn(rng),randn(rng)) for _=2:8]
  z=[h*i for i=0:n-1]; d=[sum(am[j-1][1]*cos(T(j)/2*x)+am[j-1][2]*sin(T(j)/2*x) for j=2:8)/sqrt(T(7)) for x in z]
  s=p.s0*(1 .+d/100); th=p.K*p.s0/p.F*d/100
  r=run(vcat(s,th),p,FD(n,h),n;tol=T(1e-8),tmax=T(30),dt0=1e-5,smin=1e-5*p.s0)
  @printf("%2d cells per wave %2d: t_end %.4f  %s largest N %.4g\n",A,cpw,Float64(r.t),r.why,Float64(r.Nmax)); flush(stdout)
end
println("== control: lam of the opposite sign, same program, asked start; also a large start")
for A in (0,45), a in (0.01,0.3), M in (4,8)
  p=par(Float64,A;sgn=-1); n=4M+4; o=Spec(Float64,M,n); u=start(p,o,a); hi=0.0; z=zpts(Float64,n); prev=1.0; cr=Float64[]; mn=9.0; mx=0.0
  f=(u,t)->begin; c=2/n*sum((u[i]-p.s0)*cos(z[i]) for i=1:n)/p.s0; if c*prev<0; push!(cr,t); end; prev=c; mn=min(mn,minimum(u[1:n])/p.s0); mx=max(mx,maximum(u[1:n])/p.s0); end
  r=run(u,p,o,n;tol=1e-9,tmax=100.0,dt0=1e-4,smin=1e-5*p.s0,rec=f)
  @printf("%2d a=%.2f M=%d: %s at t=%.2f; Dy_z/rest between %.3f and %.3f; crossings %d, mean period %.4f (2 pi = 6.2832); largest N %.4f\n",A,a,M,r.why,r.t,mn,mx,length(cr),2*(cr[end]-cr[1])/(length(cr)-1),r.Nmax); flush(stdout)
end
