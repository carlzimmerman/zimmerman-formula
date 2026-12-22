from peak import *
class Old(Law):
    def fields(s,rho,q,p,ss,G,a0): a,b=Law.fields(s,rho,q,ss,G,a0); return a,b,0*a
