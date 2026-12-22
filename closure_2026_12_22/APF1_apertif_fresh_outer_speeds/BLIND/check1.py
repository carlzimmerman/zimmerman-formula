from blind_lib import *
# exponential disc by nodes against Freeman
M,Rd=1e10,3.
Rn=np.r_[np.linspace(0,30,601),30.01]; Sn=M/(2*np.pi*Rd**2)*np.exp(-Rn/Rd); Sn[-1]=0
print("mass",mass_nodes(Rn,Sn)/M)
for R in (1,3,6,10,20,29): print(R, v2_thin(Rn,Sn,R)**.5, v2_expo(M,Rd,R)**.5)
# far away: point mass
print("far", v2_thin(Rn,Sn,300.)/(G*M/300)); print("RHOC",RHOC, "a0",a0_kms(9.36e-11))
# Mestel disc truncated? constant-density disc: V2 at centre slope check vs Kuzmin
a=2.; Rn=np.r_[0,np.geomspace(0.01,2000,3000)]; Sn=M*a/(2*np.pi*(Rn**2+a*a)**1.5); Sn[-1]=0
for R in (1,4,15): print("Kuzmin",R,v2_thin(Rn,Sn,R)/(G*M*R*R/(R*R+a*a)**1.5))
for lm in (8,9,10,11): print(lm,logM200_counted(lm),moster13(lm),behroozi19(lm))
print(v2_nfw(12.,np.array([10.,200.]))**.5)
