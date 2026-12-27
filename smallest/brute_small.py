"""Brute-force cross-check of search45 for orders n <= 20, without the invariants of Theorem 4.1.
det(xI-2A-cJ) = phi0(x) - c*psi(x) with phi0 = charpoly(2A), psi = phi0 - charpoly(2A+J). Two graphs are A_c-cospectral
iff phi0-phi0' = c(psi-psi'). Every pair of four- or five-block graphs of the same order is tested exactly."""
import sys; sys.path.insert(0,'..')
from fractions import Fraction as Fr
from common import adjacency
import flint
def cp(t,s):
    A=adjacency(list(t)); n=len(A)
    return [int(v) for v in flint.fmpz_mat([[2*A[i][j]+s for j in range(n)] for i in range(n)]).charpoly().coeffs()]
def comps(n,k):
    if k==1: yield (n,); return
    for f in range(1,n-k+2):
        for r in comps(n-f,k-1): yield (f,)+r
def canon5(t):
    a,p,b,r,d=t; return (p+1,b,r,d) if a==1 else (a,p,b,r,d)
NMAX=int(sys.argv[1]) if len(sys.argv)>1 else 20
found=set()
for n in range(5,NMAX+1):
    G=[canon5(t) for t in comps(n,5)]
    data=[]
    for g in G:
        f0=cp(g,0); f1=cp(g,1); data.append((g,f0,[u-v for u,v in zip(f0,f1)]))
    for i in range(len(data)):
        gi,a0,a1=data[i]
        for j in range(i+1,len(data)):
            gj,b0,b1=data[j]
            d0=[u-v for u,v in zip(a0,b0)]; d1=[u-v for u,v in zip(a1,b1)]
            c=None; ok=True
            for u,v in zip(d0,d1):
                if v==0:
                    if u!=0: ok=False; break
                else:
                    q=Fr(u,v)
                    if c is None: c=q
                    elif c!=q: ok=False; break
            if ok and c is not None and c not in (0,-1):
                found.add((n,)+tuple(sorted([gi,gj]))+(c,))
mine=set()
for L in open('pairs130.txt'):
    w=L.split(); n=int(w[0])
    if n<=NMAX: mine.add((n,)+tuple(sorted([canon5(tuple(map(int,w[1:6]))),canon5(tuple(map(int,w[6:11])))]))+(Fr(int(w[11]),int(w[12])),))
print('brute force pairs',len(found),' search45 pairs',len(mine),' identical:',found==mine)
assert found==mine
print('ALL OK')
