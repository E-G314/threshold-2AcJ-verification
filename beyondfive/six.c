/* Search 6-block connected threshold graphs of order n (nmin..nmax) for A_c-mates with 6 blocks at lambda=u/v
   (c = 2 lambda/(1-lambda)), using a hash of g/eta = U + lambda (y+1) V at two random points mod p plus beta.
   Prints candidate pairs: n u v tupleA tupleB.  Candidates must be verified exactly afterwards. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
typedef unsigned __int128 u128;
static const uint64_t P=(1ULL<<61)-1;
static inline uint64_t mulm(uint64_t a,uint64_t b){u128 z=(u128)a*b; uint64_t lo=(uint64_t)(z&P), hi=(uint64_t)(z>>61); uint64_t r=lo+hi; if(r>=P) r-=P; return r;}
static inline uint64_t addm(uint64_t a,uint64_t b){uint64_t r=a+b; if(r>=P) r-=P; return r;}
static inline uint64_t subm(uint64_t a,uint64_t b){return a>=b?a-b:a+P-b;}
static uint64_t md(int64_t x){x%=(int64_t)P; if(x<0) x+=P; return (uint64_t)x;}
typedef struct { uint64_t key; uint32_t idx; } rec;
static int cmp(const void*a,const void*b){const rec*x=a,*y=b; return x->key<y->key?-1:(x->key>y->key);}
#define K 6
int main(int argc,char**argv){
  int nmin=atoi(argv[1]),nmax=atoi(argv[2]),VMAX=atoi(argv[3]),UMAX=atoi(argv[4]);
  uint64_t Y[2]={123456789012345ULL%P, 987654321098765ULL%P};
  int lu[2000],lv[2000],nl=0;
  for(int v=1;v<=VMAX;v++)for(int u=-UMAX;u<=UMAX;u++){ if(u==0||u==v||u==-v) continue; int a=u<0?-u:u,b=v; while(b){int t=a%b;a=b;b=t;} if(a!=1) continue; lu[nl]=u; lv[nl]=v; nl++; }
  fprintf(stderr,"%d lambdas\n",nl);
  for(int n=nmin;n<=nmax;n++){
    long long cap=1; {long long m=n-1; cap=m*(m-1)*(m-2)*(m-3)*(m-4)/120+1;}
    uint8_t (*T)[K]=malloc(cap*K); uint64_t (*UV)[4]=malloc(cap*32); uint32_t *beta=malloc(cap*4); long long N=0;
    int a[K];
    for(a[0]=2;a[0]<=n-5;a[0]++)for(a[1]=1;a[0]+a[1]<=n-4;a[1]++)for(a[2]=1;a[0]+a[1]+a[2]<=n-3;a[2]++)
    for(a[3]=1;a[0]+a[1]+a[2]+a[3]<=n-2;a[3]++)for(a[4]=1;a[0]+a[1]+a[2]+a[3]+a[4]<=n-1;a[4]++){
      a[5]=n-a[0]-a[1]-a[2]-a[3]-a[4];
      for(int j=0;j<K;j++) T[N][j]=a[j];
      int b=0; for(int j=0;j<K;j++) if(((K-1-j)%2)==0) b+=a[j]-1; beta[N]=b;
      for(int t=0;t<2;t++){
        uint64_t y=Y[t], q=subm(mulm(y,y),1);
        int e0=((K-1)%2)?-1:1;
        uint64_t u0=md(-e0), u1=subm(mulm(md(e0),y), md(2*a[0]-1));
        for(int j=1;j<K;j++){ int ej=((K-1-j)%2)?-1:1; uint64_t nu=addm(mulm(md(2*ej*a[j]),u1),mulm(q,u0)); u0=u1; u1=nu; }
        UV[N][2*t]=u1; UV[N][2*t+1]=mulm(addm(y,1),u0);
      }
      N++;
    }
    rec*R=malloc(N*sizeof(rec));
    for(int l=0;l<nl;l++){
      uint64_t U_=md(lu[l]), V_=md(lv[l]);
      for(long long i=0;i<N;i++){
        uint64_t h0=addm(mulm(V_,UV[i][0]),mulm(U_,UV[i][1]));
        uint64_t h1=addm(mulm(V_,UV[i][2]),mulm(U_,UV[i][3]));
        R[i].key=h0 ^ (h1*0x9E3779B97F4A7C15ULL) ^ ((uint64_t)beta[i]<<56); R[i].idx=i;
      }
      qsort(R,N,sizeof(rec),cmp);
      for(long long i=0;i+1<N;i++) if(R[i].key==R[i+1].key){
        long long x=R[i].idx,y=R[i+1].idx;
        printf("%d %d %d",n,lu[l],lv[l]); for(int j=0;j<K;j++) printf(" %d",T[x][j]); for(int j=0;j<K;j++) printf(" %d",T[y][j]); printf("\n");
      }
    }
    fflush(stdout); fprintf(stderr,"n=%d N=%lld\n",n,N); free(R); free(T); free(UV); free(beta);
  }
}
