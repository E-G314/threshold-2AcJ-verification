"""Theorem 4.6 (five blocks), Steps 3-4: for random real five-cell tuples and c in each range, the values n(mu_j)
(number of roots of g above each root of M) have the pattern used in the proof. Cases that fail in double precision
are recomputed with 60 digits."""
import sys, random; sys.path.insert(0,'..')
import numpy as np, sympy as sp, mpmath as mp
from common import UV
mp.mp.dps=60
y=sp.Symbol('y'); random.seed(5); bad=0; tot=0
def roots(coeffs): return sorted([mp.re(z) for z in mp.polyroots(coeffs,maxsteps=400,extraprec=400)])
for it in range(600):
    t=[10**random.uniform(0,2) for _ in range(5)]; t[0]=max(t[0],1.0)
    cs=[random.uniform(0.05,20),-random.uniform(2.05,40),-random.uniform(0.05,0.95),-random.uniform(1.05,1.95)]
    U,V=UV(t,y); Uc=np.array([float(c) for c in sp.Poly(sp.expand(U),y).all_coeffs()]); Vc=np.array([float(c) for c in sp.Poly(sp.expand(V),y).all_coeffs()])
    Bc=np.polysub(np.polymul([-1,1],Vc),Uc)
    flag=False
    for c in cs:
        s=c/(2+2*c); mu=np.sort(np.roots(np.polyadd(Uc,s*Bc)).real); g=np.polyadd((1+c/2)*Uc,(c/2)*np.polymul([1,1],Vc)); ga=np.sort(np.roots(g).real)
        n=[int((ga>m).sum()) for m in mu]
        exp={True:None}
        if 0<s<1: ok = n==([5,4,3,2,1] if c>0 else [4,3,2,1,0])
        elif s<0: ok = n==[4,3,2,1,0]
        else: ok = n==[5,4,3,2,1] if mu[2]<0 else n==[5,4,2,2,1]
        if not ok: flag=True; break
    if not flag: continue
    tot+=1
    # high precision recheck
    tq=[mp.mpf(x) for x in t]
    Y=sp.Symbol('Y'); U2,V2=UV([sp.Float(x,60) for x in t],Y)
    Up=[mp.mpf(str(c)) for c in sp.Poly(sp.expand(U2),Y).all_coeffs()]; Vp=[mp.mpf(str(c)) for c in sp.Poly(sp.expand(V2),Y).all_coeffs()]
    Bp=[ -Up[0] ]+[ (-Vp[i]+ (Vp[i-1] if i-1>=0 else 0)) - Up[i] for i in range(1,5)]+[Vp[4]-Up[5]]
    # B=(1-y)V-U : coefficients: (1-y)V = -y*V + V
    Vy=[-v for v in Vp]+[0]; V0=[0]+Vp; Bp=[Vy[i]+V0[i]-Up[i] for i in range(6)]
    sm=mp.mpf(c)/(2+2*mp.mpf(c)); M=[Up[i]+sm*Bp[i] for i in range(6)]
    G=[(1+mp.mpf(c)/2)*Up[i]+(mp.mpf(c)/2)*( (Vp[i] if i<5 else 0) + (Vp[i-1] if i>=1 else 0)) for i in range(6)]
    mu=roots(M); ga=roots(G); n=[sum(1 for gg in ga if gg>m) for m in mu]
    if 0<sm<1: ok = n==([5,4,3,2,1] if c>0 else [4,3,2,1,0])
    elif sm<0: ok = n==[4,3,2,1,0]
    else: ok = n==[5,4,3,2,1] if mu[2]<0 else n==[5,4,2,2,1]
    if not ok: bad+=1; print('REAL VIOLATION',t,c,[float(x) for x in mu],[float(x) for x in ga])
print('flagged in double precision',tot,'violations at 60 digits',bad)
assert bad==0
print('ALL OK')
