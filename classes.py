"""Exhaustive tests at small order: Theorem 1.1, Theorem 4.1, Theorem 4.3 and Proposition 3.4 (c=-1)."""
import itertools, math, random
from fractions import Fraction as F
from collections import defaultdict
def UV(a,y):
    k=len(a); e=[(-1)**(k-1-j) for j in range(k)]; q=y*y-1
    u0=-e[0]; u1=e[0]*y-(2*a[0]-1)
    for j in range(1,k): u0,u1=u1,2*e[j]*a[j]*u1+q*u0
    return u1,u0
def ab(a):
    k=len(a); return (sum(a[j]-1 for j in range(k) if (k-1-j)%2),sum(a[j]-1 for j in range(k) if (k-1-j)%2==0))
def comps(n,k):
    for c in itertools.combinations(range(1,n),k-1):
        p=(0,)+c+(n,); t=tuple(p[i+1]-p[i] for i in range(k))
        if t[0]>=2: yield t
P=(1<<61)-1
def keyfull(a,lam_num,lam_den):  # charpoly of A_c up to scalar: x^al (x+2)^be (U+lam(y+1)V), eval at 2 random points mod P plus exact beta
    # comparison at three random points modulo 2^61-1: classes are never split, so bounds are tested safely
    al,be=ab(a); r=[be]
    for y in PTS:
        U,V=UV(a,y); r.append(pow(y-1,al,P)*pow(y+1,be,P)*(lam_den*U+lam_num*(y+1)*V)%P)
    return tuple(r)
random.seed(5); PTS=[random.randrange(10**15,10**17) for _ in range(3)]
# Seidel c=-1: lambda=-1: class sizes vs binom(K-1,(K-1)/2)
bad=0; mx=defaultdict(int); pr=0
for n in range(2,19):
    cl=defaultdict(list)
    for k in range(1,n):
        for a in comps(n,k) if k>1 else [(n,)]: cl[keyfull(a,-1,1)].append(a)
    for v in cl.values():
        for a in v:
            K=len(a)|1; mx[K]=max(mx[K],len(v))
            if len(v)>math.comb(K-1,(K-1)//2): bad+=1
print('Seidel violations',bad,'max class by K',dict(mx),[ (K,math.comb(K-1,(K-1)//2)) for K in mx])
# P(H) all rational c: pair cospectral iff exists lam; group by (n,beta) and solve lam from y=0-type evaluation
tot=defaultdict(list)
N=15
for n in range(2,N+1):
    G=defaultdict(list)
    for k in range(1,n):
        for a in (comps(n,k) if k>1 else [(n,)]):
            G[ab(a)[1]].append(a)
    for be,L in G.items():
        ev={}
        for a in L:
            al=ab(a)[0]; r=[]
            for y in (3,5,PTS[0]):
                U,V=UV(a,y); s=(y-1)**al if y<10 else pow(y-1,al)
                r.append((s*U,s*(y+1)*V))
            ev[a]=r
        for a,b in itertools.combinations(L,2):
            ea,eb=ev[a],ev[b]
            du=ea[0][0]-eb[0][0]; dv=ea[0][1]-eb[0][1]
            if dv==0 :
                if du!=0: continue
                du=ea[1][0]-eb[1][0]; dv=ea[1][1]-eb[1][1]
                if dv==0: 
                    du=ea[2][0]-eb[2][0]; dv=ea[2][1]-eb[2][1]
                    if dv==0: continue
            # lam=-du/dv check at others
            if all((x[0]-z[0])*dv==du*(x[1]-z[1]) for x,z in zip(ea,eb)):
                lam=F(-du,dv)
                if lam==-1: continue
                tot[a].append((lam,b)); tot[b].append((lam,a))
def bnd(k):
    K=k|1; return sum(math.comb(K-1,d-1) for d in range(4,K+1,2))
m=defaultdict(int); viol=0
for a,l in tot.items():
    m[len(a)]=max(m[len(a)],len(l)); viol+= len(l)>(2 if len(a)==4 else bnd(len(a)))
    if len(a) in(4,5): 
        c=defaultdict(int)
        for lam,_ in l:c[lam]+=1
        viol+= max(c.values())>1
print('Thm1.1 order<=',N,'violations',viol,'max |P| by k',dict(m),{k:bnd(k) for k in m})
print('min block by sign: inner(-1,0):',min((min(len(a),len(b)) for a,l in tot.items() for lam,b in l if -1<lam<0),default=None),' (-2,-1):',min((min(len(a),len(b)) for a,l in tot.items() for lam,b in l if lam<-1),default=None))

# eccentricity bound: no mate at all for order(core)<=16, t<=12 (all block counts)
hits=0
for n in range(2,17):
    for t in range(1,13):
        seen={}
        for k in range(1,n):
            for a in (comps(n,k) if k>1 else [(n,)]):
                al,be=ab(a); r=[be]
                for y in PTS:
                    U,V=UV(a,y); r.append(pow(y-1,al,P)*((2*y-t)*U+t*(y+1)*V)%P)
                r=tuple(r); hits+= r in seen; seen[r]=a
print('eccentricity collisions',hits)
assert bad==0 and viol==0 and hits==0
print('ALL OK')
