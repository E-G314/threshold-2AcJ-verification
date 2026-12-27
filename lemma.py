import sympy as sp
H,l,u1,u2,u3,u4=sp.symbols('H ell u1 u2 u3 u4',positive=True)
J=l*(H+1); G=H*J; lam=-l
def tup(A,x,A2,x2): return (A-H,(G/A-G/x)/l,G/x2-x,(x2-A2)/l,J-G/A2)
def inv(c):
    a,p,b,r,d=c; S=a+b+d; T=p+r; P=b*p*r
    return [S,T,T*a+r*b,(b-lam*T)*P,(d-lam*(a-1))*P,a*d*P]
g1=tup(u1,u2,u3,u4); g2=tup(u3,u4,u1,u2)
Rel=sp.together((u1+G/u1)+(u4+G/u4)-(u2+G/u2)-(u3+G/u3))
Rn=sp.numer(Rel)
names='S T C E F H0'.split()
for nm,x,y in zip(names,inv(g1),inv(g2)):
    D=sp.numer(sp.together(x-y))
    q,rem=sp.div(sp.Poly(sp.expand(D),u4,u1,u2,u3,H,l),sp.Poly(sp.expand(Rn),u4,u1,u2,u3,H,l))
    # check divisibility in the polynomial ring: compute remainder via resultant-free test: substitute u4 root
    print(nm, 'difference vanishes mod relation:', sp.simplify(sp.rem(sp.expand(D),sp.expand(Rn),u4))==0)
