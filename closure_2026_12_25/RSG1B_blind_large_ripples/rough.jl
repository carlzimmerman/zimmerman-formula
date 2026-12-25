# rough starts, whole periodic box, cells of fixed size; and the control (lam of opposite sign)
include("core.jl"); using Printf, Random
println("== rough starts: a random number in every cell, 1 per cent rms, unit wave = 2 pi; 4 seeds: time to end")
println(" A cells-per-wave box(waves) | earliest latest | in e-folds of the shortest ripple | largest N")
for A in (0,45), cpw in (8,16,32), box in (4,8,16)
  p=par(Float64,A); n=cpw*box; h=2pi/cpw; ts=Float64[]; Nm=0.0; w=""
  for sd=1:4
    rng=MersenneTwister(100sd+1); s=[p.s0*(1+0.01*randn(rng)) for _=1:n]; th=[0.01*p.s0*p.K/p.F*randn(rng) for _=1:n]; th.-=sum(th)/n
    r=run(vcat(s,th),p,FD(n,h,true),n;tol=1e-9,tmax=30.0,dt0=1e-5,smin=1e-3*p.s0); push!(ts,r.t); Nm=max(Nm,r.Nmax); w=r.why
  end
  @printf("%2d %3d %3d | %.5f %.5f | %.2f %.2f | %.4g  %s\n",A,cpw,box,minimum(ts),maximum(ts),minimum(ts)*4/h^2,maximum(ts)*4/h^2,Nm,w); flush(stdout)
end
println("== random but smooth: waves of length 2 to 1/2 only (1 per cent), box of 2 waves, 50 digits, one start on finer and finer cells")
setprecision(BigFloat,170)
for A in (0,45), cpw in (8,12,16,24)
  T=BigFloat; p=par(T,A); n=cpw*2; h=2T(pi)/cpw; rng=MersenneTwister(7); am=[(randn(rng),randn(rng)) for _=1:4]
  z=[h*i for i=0:n-1]; d=[sum(am[j][1]*cos(T(j)/2*x)+am[j][2]*sin(T(j)/2*x) for j=1:4)/2 for x in z]
  r=run(vcat(p.s0*(1 .+d/100),p.K*p.s0/p.F*d/100),p,FD(n,h,true),n;tol=T(1e-8),tmax=T(30),dt0=1e-5,smin=1e-3*p.s0)
  @printf("%2d cells per wave %2d: t_end %.4f  %s largest N %.4g\n",A,cpw,Float64(r.t),r.why,Float64(r.Nmax)); flush(stdout)
end
println("== control: lam of the opposite sign, same program")
for A in (0,45), a in (0.01,0.3), n in (8,16)
  p=par(Float64,A;sgn=-1); o=FD(n,pi/n,false); u=start(p,o,a); z=zpts(Float64,n); prev=1.0; cr=Float64[]; mn=9.0; mx=0.0
  f=(u,t)->begin; c=2/n*sum((u[i]-p.s0)*cos(z[i]) for i=1:n)/p.s0; if c*prev<0; push!(cr,t); end; prev=c; mn=min(mn,minimum(u[1:n])/p.s0); mx=max(mx,maximum(u[1:n])/p.s0); end
  r=run(u,p,o,n;tol=1e-8,tmax=60.0,dt0=1e-4,smin=1e-3*p.s0,rec=f); b=books(r.u,p,o,n)
  @printf("%2d a=%.2f cells %d: %s at t=%.2f; Dy_z/rest between %.4f and %.4f; %d crossings, mean period %.4f (small ripple on these cells %.4f); largest N %.4f\n",A,a,n,r.why,r.t,mn,mx,length(cr),length(cr)>1 ? 2*(cr[end]-cr[1])/(length(cr)-1) : 0.0,2pi/(2-2cos(pi/n))*(pi/n)^2,r.Nmax); flush(stdout)
end
println("== starts passing through zero size (kept quantity below its rest value), and dying starts: 6 cells on half a wave, 50 digits")
for A in (0,45), g in (0.0,-0.5,-0.99,-1.0)
  T=BigFloat; p=par(T,A); o=FD(6,T(pi)/6,false); u=start(p,o,T(1)/100); u[7:12].*=T(g); r=run(u,p,o,6;tol=T(1e-9),tmax=T(30),dt0=1e-5,smin=1e-3*p.s0)
  @printf("%2d clock ripple x %.2f: %s at t=%.3f, largest N %.4g\n",A,g,r.why,Float64(r.t),Float64(r.Nmax)); flush(stdout)
end
println("== start size and time to end, 6 cells on half a wave")
for A in (0,45), a in ("1e-4","1e-3","1e-2","1e-1")
  T=BigFloat; p=par(T,A); o=FD(6,T(pi)/6,false); r=run(start(p,o,parse(T,a)),p,o,6;tol=T(1e-9),tmax=T(30),dt0=1e-5,smin=1e-3*p.s0)
  @printf("%2d a=%s: %.4f\n",A,a,Float64(r.t)); flush(stdout)
end
