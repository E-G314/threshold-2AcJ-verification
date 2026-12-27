"""Theorems 5.7 and 5.8 (rational seed and its construction): exact checks for P<=120 and six end-to-end pairs."""
import sys, math, random
sys.path.insert(0,".")
from fractions import Fraction as F
from common import UV, alpha_beta
def cosp(A,B,lam):
    ma,mb=alpha_beta(A),alpha_beta(B)
    if ma[1]!=mb[1] or sum(A)!=sum(B): return False
    k=min(ma[0],mb[0]); f=lambda X,e,t:(t-1)**(e-k)*(UV(X,t)[0]+lam*(t+1)*UV(X,t)[1])
    return all(f(A,ma[0],t)==f(B,mb[0],t) for t in range(2,16))
def rational_seed(P,Q,k=1):
    N=P*Q; x=2; y=2*P-1; C=y*y-4*N; S=y*y+4*N; R=k*y*S
    z=16*N*R*(2+C*S*R); K=N*z-1; M=z*K
    T1=N*(z+4*C*R); T=N*(z-4*C*R)-F(8*N,S)
    u=[F(2*T,y),F(2*K,y),F(2*K,y),F(y*T,2*N)]
    v=[F(y*T1,2*N),F(y*z,2),F(y*z,2),F(2*T1,y)]
    return z,K,M,u,v
bad=0
for P in range(2,121):
  for Q in range(1,P):
    if math.gcd(P,Q)!=1: continue
    z,K,M,u,v=rational_seed(P,Q)
    ok = all(a*b==M for a,b in zip(u,v)) and u[0]+v[0]+u[3]+v[3]==u[1]+v[1]+u[2]+v[2]
    ok&= u[0]<u[1] and u[2]<u[3] and u[1]*u[3]<M and min(u)>=Q*z
    D=1
    for w in u+v: D=D*w.denominator//math.gcd(D,w.denominator)
    ok&= D%2==1 and z%D==0
    if not ok: bad+=1; print('FAIL',P,Q)
print('rational seed check P<=120: failures',bad)
# end-to-end for a few small ones
def seed_from(P,Q):
    z,K,M,u,v=rational_seed(P,Q)
    D=1
    for w in u+v: D=D*w.denominator//math.gcd(D,w.denominator)
    H=K; X0=2*H+1; De=X0*X0-1; n=D
    # compute (X0+sqrt De)^n by fast power
    def mul(a,b): return (a[0]*b[0]+De*a[1]*b[1], a[0]*b[1]+a[1]*b[0])
    r=(1,0); b=(X0,1); e=n
    while e:
        if e&1: r=mul(r,b)
        b=mul(b,b); e>>=1
    X,Y=r; Hn=(X-1)//2; assert X*X-De*Y*Y==1
    U=[P*Y*w for w in u]; assert all(w.denominator==1 for w in U); U=[int(w) for w in U]
    return Hn,U,D
for (P,Q) in [(3,2),(2,1),(5,3),(4,3),(7,2),(5,4)]:
    Hn,U,D=seed_from(P,Q); J=P*(Hn+1)//Q; assert (Hn+1)%Q==0; G=Hn*J; u1,u2,u3,u4=U; v=[G//w for w in U]
    assert all(G%w==0 and w>Hn for w in U) and u1<u2 and u3<u4 and u2*u4<G
    assert (u2-u1)%P==0 and (u4-u3)%P==0 and (v[0]-v[1])%P==0 and (v[2]-v[3])%P==0
    assert u1+v[0]+u4+v[3]==u2+v[1]+u3+v[2]
    g1=(u1-Hn,(v[0]-v[1])*Q//P,v[3]-u2,(u4-u3)*Q//P,J-v[2]); g2=(u3-Hn,(v[2]-v[3])*Q//P,v[1]-u4,(u2-u1)*Q//P,J-v[0])
    assert min(g1+g2)>0 and g1!=g2 and g1[0]>=2 and g2[0]>=2
    print(P,Q,'D=',D,'digits of H',len(str(Hn)),'cospectral',cosp(g1,g2,F(-P,Q)))
