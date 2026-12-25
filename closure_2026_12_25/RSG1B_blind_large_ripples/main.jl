include("core.jl"); using Printf
f(x)=Float64(x)
println("== known answer: days for 10 kpc, x=0.3, lam=0.001")
for (nm,a0) in (("canonical",9.3603e-11),("alt",1.1312e-10)), A in (0,45)
  p=par(Float64,A); k=2pi/3.0856776e20; c=2.99792458e8; a=a0/c^2
  @printf("%s A=%d: e-folding %.4f days\n",nm,A,1/sqrt(0.001*k^4/(2a^2*p.C))/c/86400)
end
println("== small ripples: measured rate / 1 (amplitude 1e-6, modes 1 to 3)")
for A in (0,45,70), m in 1:3
  p=par(BigFloat,A); o=Spec(BigFloat,3,12); a=big"1e-6"; z=zpts(BigFloat,12)
  u=vcat([p.s0*(1+a*cos(m*x)) for x in z],zeros(BigFloat,3)); u[12+m]=a*p.s0*p.K/p.F/1
  t=big"0.5"/m^2; r=run(u,p,o,12;tol=big"1e-12",tmax=t,dt0=1e-3,smin=big"1e-9")
  g=log(sum((r.u[i]-p.s0)*cos(m*z[i]) for i=1:12)*2/12/(a*p.s0))/t
  @printf("A=%d mode %d: rate/m^2 = %.8f\n",A,m,f(g)/m^2)
end
println("== the asked start, a=0.01. G = modes (size M, points n on half a wave); D = cells (n on half a wave)")
println(" A kind   M   n digits |  t(x=.08)  t(end)   what   largest N   change of mean s, of mean e | e-Q(rest) at start | steps")
function endrun(A,kind,M,n,dig;tol="1e-10",a="0.01")
  if dig>16; setprecision(BigFloat,ceil(Int,dig*3.33)); T=BigFloat else T=Float64 end
  p=par(T,A); o= kind=='G' ? Spec(T,M,n) : FD(n,T(pi)/n,false); u=start(p,o,parse(T,a)); b0=books(u,p,o,n)
  r=run(u,p,o,n;tol=parse(T,tol),tmax=T(30),dt0=1e-5,smin=p.s0*T(1e-3)); b1=books(r.u,p,o,n)
  @printf("%2d %s %3d %3d %4d | %8.5f  %8.5f  %s  %.4g | %.1e %.1e | %.2e | %d\n",A,kind,M,n,dig,f(r.tcorner),f(r.t),r.why,f(r.Nmax),f(b1[1]/b0[1]-1),f(b1[2]/b0[2]-1),f(b0[2]-Qof(p.s0,p)),r.ns); flush(stdout)
end
for A in (0,45)
  for M in (1,2,3,4,6,8); endrun(A,'G',M,4M+4,50); end
  for n in (2,3,4,6,8,12,16); endrun(A,'D',0,n,50); end
  println(" - rounding"); for d in (16,100); endrun(A,'G',4,20,d); endrun(A,'G',8,36,d); endrun(A,'D',0,8,d); endrun(A,'D',0,16,d); end
  println(" - points and step size"); endrun(A,'G',4,10,50); endrun(A,'G',4,40,50); endrun(A,'D',0,8,50;tol="1e-13")
  println(" - finer"); endrun(A,'G',12,30,70;tol="1e-8"); endrun(A,'G',16,40,90;tol="1e-8"); endrun(A,'D',0,32,120;tol="1e-8")
end
