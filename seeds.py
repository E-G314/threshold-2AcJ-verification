"""Lemma 5.4, Theorem 5.5 and Corollary 5.6: checks every seed in seeds.txt (and n=3)."""
import re, subprocess, sys
from fractions import Fraction as F
from common import UV, alpha_beta
def cosp(A,B,lam):
    ma,mb=alpha_beta(A),alpha_beta(B)
    if ma[1]!=mb[1] or sum(A)!=sum(B): return False
    k=min(ma[0],mb[0]); f=lambda X,e,t:(t-1)**(e-k)*(UV(X,t)[0]+lam*(t+1)*UV(X,t)[1])
    return all(f(A,ma[0],t)==f(B,mb[0],t) for t in range(2,16))
canon=lambda c:(c[1]+1,)+tuple(c[2:]) if c[0]==1 else tuple(c)
def pair(P,Q,H,u):
    J=P*(H+1)//Q; G=H*J; u1,u2,u3,u4=u; v=[G//x for x in u]
    assert all(G%x==0 and x>H for x in u) and u1<u2 and u3<u4 and u2*u4<G
    assert (u2-u1)%P==0 and (u4-u3)%P==0 and (v[0]-v[1])%P==0 and (v[2]-v[3])%P==0
    assert sum(u)+0==sum(u) and u1+v[0]+u4+v[3]==u2+v[1]+u3+v[2]
    g1=(u1-H,(v[0]-v[1])*Q//P,v[3]-u2,(u4-u3)*Q//P,J-v[2]); g2=(u3-H,(v[2]-v[3])*Q//P,v[1]-u4,(u2-u1)*Q//P,J-v[0])
    return canon(g1),canon(g2)
n=0; fracs=set()
for l in open('seeds.txt'):
    m=re.search(r'(\d+)/(\d+) m=(\d+) H=(\d+) J=(\d+) A,x=(\d+),(\d+) A.,x.=(\d+),(\d+)',l)
    P,Q,y,H,J,u1,u2,u3,u4=map(int,m.groups()); assert H==Q*y-1
    a,b=pair(P,Q,H,(u1,u2,u3,u4)); assert a!=b and cosp(a,b,F(-P,Q))
    X0=2*H+1; D=X0*X0-1; X,Y=X0,1
    for _ in range(2): X,Y=X*X0+D*Y,X+Y*X0
    a,b=pair(P,Q,(X-1)//2,tuple(Y*x for x in (u1,u2,u3,u4))); assert a!=b and cosp(a,b,F(-P,Q))
    n+=1; fracs.add((P,Q))
import math
want={(P,Q) for P in range(3,93) for Q in range(2,P) if math.gcd(P,Q)==1}
assert fracs==want, want-fracs
print('seeds',n,'all fractions with 2<=Q<P<=92 covered')
print('ALL OK')
