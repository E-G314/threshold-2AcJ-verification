import sys,random
from relaxk import count
from collections import Counter
k=int(sys.argv[1]); N=int(sys.argv[2]); random.seed(int(sys.argv[3]))
tot=Counter(); byr=Counter()
for it in range(N):
    a=[10**random.uniform(0,2) for _ in range(k)]; a[0]=max(a[0],1.2)
    r=count(a); tot[len(r)]+=1
    ext=sum(1 for x in r if x[0] in('c>0','c<-2')); inn=len(r)-ext
    byr[(ext,inn)]+=1
print(k,'total',dict(tot),'(exterior,interior)',dict(byr))
