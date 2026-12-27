// Fast seed search. usage: ./s P Q M0 M1 mode maxfound timeout_s
// mode 0: general (iterate m, G=(Qm-1)*P*m, divisors in [Qm,Pm-1], congruences mod P)
// mode 1: reduced (iterate z, m=Pz, G'=z(PQz-1), divisors in [Qz,Pz-1]); printed in general form.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
typedef long long ll; typedef unsigned long long ull; typedef __int128 LL;
#define B 32768
static int *pr; static int np;
static ll P,Q,N;
static ll ra[B], rb[B]; static ll fa[B][24]; static unsigned char ea[B][24]; static int na[B];
static void addf(int i, ll p, int e){ for(int k=0;k<na[i];k++) if(fa[i][k]==p){ea[i][k]+=e;return;} fa[i][na[i]]=p; ea[i][na[i]]=e; na[i]++; }
static ll inv(ll a, ll m){ ll t=0,nt=1,r=m,nr=a%m; if(nr<0)nr+=m; while(nr){ll q=r/nr,x;x=t-q*nt;t=nt;nt=x;x=r-q*nr;r=nr;nr=x;} if(r!=1)return -1; if(t<0)t+=m; return t;}
static ll D[200000]; static ll E[100000]; static int ne;
typedef struct {LL k; ll a,x;} K; static K L[2000000]; static int nl;
static int cmpk(const void*a,const void*b){LL x=((K*)a)->k,y=((K*)b)->k; return x<y?-1:x>y;}
static int cmpl(const void*a,const void*b){ll x=*(ll*)a,y=*(ll*)b; return x<y?-1:x>y;}
static void canon(ll*g){ if(g[0]==1){ g[0]=g[1]+1; for(int i=1;i<4;i++) g[i]=g[i+1]; g[4]=0; } }
int main(int argc,char**argv){
 P=atoll(argv[1]);Q=atoll(argv[2]);ll M0=atoll(argv[3]),M1=atoll(argv[4]);int mode=atoi(argv[5]);int mx=atoi(argv[6]);double TO=atof(argv[7]);
 N=P*Q; ll A=mode?N:Q; // second number is A*t-1 where t is iterated var
 ll S=1; while((LL)S*S<=(LL)A*M1+10) S++;
 char*sv=calloc(S+1,1); pr=malloc(sizeof(int)*(S/2+10)); np=0;
 for(ll i=2;i<=S;i++) if(!sv[i]){pr[np++]=i; for(ll j=i*i;j<=S;j+=i) sv[j]=1;}
 ll *ainv=malloc(sizeof(ll)*np); for(int k=0;k<np;k++) ainv[k]=inv(A,pr[k]);
 clock_t c0=clock(); int found=0;
 for(ll t0=M0;t0<=M1;t0+=B){
  if((double)(clock()-c0)/CLOCKS_PER_SEC>TO){printf("%lld/%lld TIMEOUT at t=%lld mode %d\n",P,Q,t0,mode);return 0;}
  int n=(t0+B-1<=M1)?B:(int)(M1-t0+1);
  for(int i=0;i<n;i++){ra[i]=t0+i; rb[i]=A*(t0+i)-1; na[i]=0;}
  ll lim=(ll)A*(t0+n); for(int k=0;k<np;k++){ ll p=pr[k]; if((LL)p*p>lim) break;
   ll s=(p-t0%p)%p; for(ll i=s;i<n;i+=p){int e=0; while(ra[i]%p==0){ra[i]/=p;e++;} addf(i,p,e);}
   if(ainv[k]>=0){ ll r=ainv[k]; s=((r-t0)%p+p)%p; for(ll i=s;i<n;i+=p){int e=0; while(rb[i]%p==0){rb[i]/=p;e++;} if(e)addf(i,p,e);} }
  }
  for(int i=0;i<n;i++){ ll t=t0+i; if(ra[i]>1) addf(i,ra[i],1); if(rb[i]>1) addf(i,rb[i],1);
   ll lo,hi; LL G;
   if(mode==0){ lo=Q*t; hi=P*t-1; G=(LL)(Q*t-1)*P*t; ll pp=P; for(ll p=2;p<=pp;p++) if(pp%p==0){int e=0;while(pp%p==0){pp/=p;e++;} addf(i,p,e);} }
   else { lo=Q*t; hi=P*t-1; G=(LL)t*(N*t-1); }
   int nd=1; D[0]=1;
   for(int k=0;k<na[i];k++){ int s0=nd; ll q=1; for(int e=1;e<=ea[i][k];e++){ if((LL)q*fa[i][k]>hi)break; q*=fa[i][k]; for(int j=0;j<s0;j++){ LL v=(LL)q*D[j]; if(v<=hi&&nd<200000) D[nd++]=(ll)v; } } }
   ne=0; for(int j=0;j<nd;j++) if(D[j]>=lo) E[ne++]=D[j];
   if(ne<3) continue;
   qsort(E,ne,sizeof(ll),cmpl);
   nl=0;
   for(int a=0;a<ne;a++) for(int b=a+1;b<ne;b++){ ll u=E[a],x=E[b]; if((LL)x*lo>=G) break;
     LL va=G/u, vx=G/x;
     if(mode==0){ if((x-u)%P) continue; if((ll)((va-vx)%P)) continue; }
     if(nl>=2000000) continue; L[nl].k=(va-vx)-(LL)(x-u); L[nl].a=u; L[nl].x=x; nl++; }
   if(nl<2) continue;
   qsort(L,nl,sizeof(K),cmpk);
   for(int a=0;a<nl;a++) for(int b=a+1;b<nl&&L[b].k==L[a].k;b++){
     ll u1=L[a].a,u2=L[a].x,u3=L[b].a,u4=L[b].x; if((LL)u2*u4>=G) continue;
     ll m,H,J,sc; if(mode==0){m=t;sc=1;}else{m=P*t;sc=P;}
     H=Q*m-1; J=P*m; LL GG=(LL)H*J; ll U[4]={u1*sc,u2*sc,u3*sc,u4*sc}; LL V[4]; for(int r=0;r<4;r++) V[r]=GG/U[r];
     ll g1[5]={U[0]-H,(ll)((V[0]-V[1])*Q/P),(ll)(V[3]-U[1]),(U[3]-U[2])*Q/P,(ll)(J-V[2])};
     ll g2[5]={U[2]-H,(ll)((V[2]-V[3])*Q/P),(ll)(V[1]-U[3]),(U[1]-U[0])*Q/P,(ll)(J-V[0])};
     canon(g1);canon(g2); if(!memcmp(g1,g2,sizeof g1)) continue;
     printf("%lld/%lld m=%lld H=%lld J=%lld A,x=%lld,%lld A',x'=%lld,%lld  (%lld,%lld,%lld,%lld,%lld)(%lld,%lld,%lld,%lld,%lld) [mode %d, %.1fs]\n",P,Q,m,H,J,U[0],U[1],U[2],U[3],g1[0],g1[1],g1[2],g1[3],g1[4],g2[0],g2[1],g2[2],g2[3],g2[4],mode,(double)(clock()-c0)/CLOCKS_PER_SEC);
     fflush(stdout); if(++found>=mx) return 0; }
  }
 }
 printf("%lld/%lld none up to %lld mode %d (%.1fs)\n",P,Q,M1,mode,(double)(clock()-c0)/CLOCKS_PER_SEC);
}
