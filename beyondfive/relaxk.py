"""Real relaxation of |P(H)| for k-block graphs (same block count mates only):
for random real k-tuples H, for every flip set S (even size >=4) and every range of s, find zeros of f_S(s)=sum_{j in S} mu_j(s)
(strictly decreasing, so bisection), flip the roots, recover (U',V') from (M',g) and invert the continuant to real block
lengths. Count the (s,S) giving positive real tuples different from H."""
import sys, random, itertools
import numpy as np
from numpy.polynomial import polynomial as Pn
sys.path.insert(0,'..')
def UVc(a):
    # coefficients (low->high) in y of U_k, U_{k-1}
    k=len(a); e=[(-1)**(k-1-j) for j in range(k)]; q=np.array([-1.0,0,1.0])
    u0=np.array([-e[0]*1.0]); u1=np.array([-(2*a[0]-1.0), e[0]*1.0])
    for j in range(1,k):
        u0,u1=u1, Pn.polyadd(2*e[j]*a[j]*u1, Pn.polymul(q,u0))
    return u1,u0
def roots_sorted(c): return np.sort(np.roots(c[::-1]).real)
def invert(U,k):
    # U coefficients low->high in y. Split U=E(q)+y O(q): need E,O as polynomials in q.
    # substitute: even part in y -> poly in y^2 = q+1
    ev=U[0::2]; od=U[1::2]
    def y2_to_q(c):  # c: coeffs in t=y^2 ; return coeffs in q with t=q+1
        out=np.zeros(len(c))
        for i,ci in enumerate(c):
            out[:i+1]+=ci*np.array([__import__("math").comb(i,m) for m in range(i+1)],dtype=float)
        return out
    E=y2_to_q(ev); O=y2_to_q(od)
    e=[(-1)**(k-1-j) for j in range(k)]
    C2=O/e[0]; rho=-E[0]/C2[0]; a=[(rho+1)/2]
    if k==1: return a
    num=Pn.polyadd(E,rho*C2)
    # divide by q: num[0] should be ~0
    C3=-e[0]*num[1:]
    Ci,Cn=C2,C3
    for i in range(2,k+1):
        d=Ci[0]/Cn[0] if len(Cn) else None
        a.append(d/(2*e[i-1]))
        nxt=Pn.polysub(Ci,d*Cn)
        nxt=nxt[1:] if len(nxt)>1 else np.array([0.0])
        Ci,Cn=Cn,nxt
        if i==k: break
    return a
def mate_tuple(a,s,S):
    k=len(a); U,V=UVc(a); B=Pn.polysub(Pn.polymul([1,-1],V),U)
    M=Pn.polyadd(U,s*B); mu=roots_sorted(M)
    c=2*s/(1-2*s); kap=c/2; eta=1+kap
    g=Pn.polyadd(eta*U, kap*Pn.polymul([1,1],V))
    nu=mu.copy()
    for j in S: nu[j-1]=-nu[j-1]
    Mp=np.poly(nu)[::-1]*M[-1]
    # V' = (g-(1+c)M')/(2 kap y), U'=(g-kap(y+1)V')/eta
    num=Pn.polysub(g,(1+c)*Mp); Vp=num[1:]/(2*kap)
    Up=Pn.polysub(g,kap*Pn.polymul([1,1],Vp))/eta
    Up=Up[:k+1]
    return invert(Up,k)
def fS(a,s,S):
    U,V=UVc(a); B=Pn.polysub(Pn.polymul([1,-1],V),U); mu=roots_sorted(Pn.polyadd(U,s*B))
    return sum(mu[j-1] for j in S)
def zeros(a,S,lo,hi):
    flo,fhi=fS(a,lo,S),fS(a,hi,S)
    if flo*fhi>0: return None
    for _ in range(80):
        m=(lo+hi)/2
        if fS(a,m,S)*flo>0: lo=m
        else: hi=m
    return (lo+hi)/2
def count(a):
    k=len(a); K=k
    res=[]
    ranges=[(1e-9,0.5-1e-9,'c>0'),(0.5+1e-9,1-1e-9,'c<-2'),(-1e6,-1e-9,'-1<c<0'),(1+1e-9,1e6,'-2<c<-1')]
    for d in range(4,K+1,2):
        for S in itertools.combinations(range(1,K+1),d):
            for lo,hi,nm in ranges:
                z=zeros(a,S,lo,hi)
                if z is None: continue
                try: b=mate_tuple(a,z,S)
                except Exception: continue
                if all(np.isfinite(b)) and all(x>1e-7 for x in b) and max(abs(x-y) for x,y in zip(a,b))>1e-5:
                    res.append((nm,S,round(z,6),[round(x,3) for x in b]))
    return res
if __name__=='__main__':
    k=int(sys.argv[1]); N=int(sys.argv[2]); random.seed(int(sys.argv[3]) if len(sys.argv)>3 else 1)
    from collections import Counter
    hist=Counter(); ex=[]
    for it in range(N):
        a=[10**random.uniform(0,1.5) for _ in range(k)]; a[0]=max(a[0],1.5)
        r=count(a); hist[len(r)]+=1
        if len(r)>=3 and len(ex)<3: ex.append((a,r))
    print(k,dict(sorted(hist.items())))
    for e in ex: print([round(x,3) for x in e[0]]); [print('   ',x) for x in e[1]]
