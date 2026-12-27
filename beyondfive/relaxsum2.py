import sys,random
from relaxk import count
from collections import Counter
k=int(sys.argv[1]); N=int(sys.argv[2]); random.seed(int(sys.argv[3]))
tot=Counter(); mx=0; ex=None
for it in range(N):
    a=[1+10**random.uniform(-1,2) for _ in range(k)]; a[0]+=1
    r=[x for x in count(a) if x[3][0]>=2-1e-9 and all(v>=1-1e-9 for v in x[3])]
    tot[len(r)]+=1
    if len(r)>mx: mx=len(r); ex=(a,r)
print(k,'with a1>=2, aj>=1:',dict(sorted(tot.items())))
print(ex)
