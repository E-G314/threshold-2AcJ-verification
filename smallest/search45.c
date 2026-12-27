/* Exhaustive search for A_c-cospectral pairs among connected threshold graphs with four or five blocks,
   by order n, using the invariants S,T,C,E,F,H0 of Theorem 4.1 (eq. (4.1)).
   A graph is written in five cells (a,p,b,r,d), all >=1; a=1 is the four-block graph (p+1,b,r,d).
   S,T,C,H0 do not depend on lambda; E and F are linear in lambda. Pairs with equal (n,T,C,H0) are tested.
   Output: one line per pair "n a p b r d a' p' b' r' d' num den" with c = num/den, plus per-order counts.
   Usage: search45 nmin nmax step offset  (handles n = nmin+offset, nmin+offset+step, ...) */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef struct { int32_t T, C; int64_t H; uint8_t a,p,b,r,d; } rec;
static int cmp(const void*x,const void*y){const rec*u=x,*v=y;
  if(u->T!=v->T) return u->T<v->T?-1:1; if(u->C!=v->C) return u->C<v->C?-1:1;
  if(u->H!=v->H) return u->H<v->H?-1:1; return 0;}
static int64_t gcd64(int64_t a,int64_t b){if(a<0)a=-a;if(b<0)b=-b;while(b){int64_t t=a%b;a=b;b=t;}return a;}
int main(int argc,char**argv){
  int nmin=atoi(argv[1]),nmax=atoi(argv[2]),step=argc>3?atoi(argv[3]):1,off=argc>4?atoi(argv[4]):0;
  for(int n=nmin+off;n<=nmax;n+=step){
    size_t cap=1; /* C(n-1,4) */ { long long m=n-1; cap=(size_t)(m*(m-1)*(m-2)*(m-3)/24)+1; }
    rec*R=malloc(cap*sizeof(rec)); size_t N=0;
    for(int a=1;a<=n-4;a++)for(int p=1;a+p<=n-3;p++)for(int b=1;a+p+b<=n-2;b++)for(int r=1;a+p+b+r<=n-1;r++){
      int d=n-a-p-b-r; int T=p+r; int64_t P=(int64_t)b*p*r;
      rec x={T,T*a+r*b,(int64_t)a*d*P,a,p,b,r,d}; R[N++]=x; }
    qsort(R,N,sizeof(rec),cmp);
    long cnt=0,flag=0;
    for(size_t i=0;i<N;){ size_t j=i; while(j<N&&cmp(&R[i],&R[j])==0) j++;
      for(size_t u=i;u<j;u++)for(size_t v=u+1;v<j;v++){
        rec*x=&R[u],*y=&R[v]; int64_t P=(int64_t)x->b*x->p*x->r, Q=(int64_t)y->b*y->p*y->r;
        int64_t A1=x->b*P-y->b*Q, B1=(int64_t)x->T*(P-Q), A2=x->d*P-y->d*Q, B2=(x->a-1)*P-(y->a-1)*Q;
        int64_t num,den;
        if(B1){ if(A2*B1!=A1*B2) continue; num=A1; den=B1; }
        else { if(A1) continue; if(B2){num=A2;den=B2;} else { if(A2) continue; flag++; printf("FLAG %d %d %d %d %d %d | %d %d %d %d %d\n",n,x->a,x->p,x->b,x->r,x->d,y->a,y->p,y->b,y->r,y->d); continue; } }
        if(den<0){num=-num;den=-den;} int64_t g=gcd64(num,den); if(g){num/=g;den/=g;}
        if(num==0) continue;            /* lambda = 0, c = 0 */
        if(num==-den) continue;         /* lambda = -1, c = -1 (Seidel) */
        if(num==den) continue;          /* lambda = 1: the degenerate "c = infinity" (J alone), not a pair */
        /* c = 2 lambda/(1-lambda) */
        int64_t cn=2*num, cd=den-num; if(cd<0){cn=-cn;cd=-cd;} g=gcd64(cn,cd); cn/=g; cd/=g;
        printf("%d %d %d %d %d %d %d %d %d %d %d %lld %lld\n",n,x->a,x->p,x->b,x->r,x->d,y->a,y->p,y->b,y->r,y->d,(long long)cn,(long long)cd);
        cnt++; }
      i=j; }
    fprintf(stderr,"n=%d graphs=%zu pairs=%ld flags=%ld\n",n,N,cnt,flag); fflush(stdout); free(R);
  }
  return 0; }
