// Independent checker for Erdős #413 barriers of omega up to hi. Definition used literally:
// n is a barrier iff max_{1<=m<n} (m + omega(m)) <= n.  (n=1 counted as barrier: empty max.)
// omega exact in integers: sieve counts distinct p<=sqrt(R) dividing m and multiplies prod[m] by every prime power p^k | m;
// m has a prime factor > sqrt(R) iff prod[m] != m. No bound on omega is assumed: the running maximum is carried across
// chunks exactly (each chunk returns its local max and the candidates n with local prefix max <= n; final filter uses the
// true incoming maximum).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
typedef uint64_t u64;
static u64 *bp; static long nb;
#define SEG (1<<20)
typedef struct{ u64 a,b; u64 lmax; u64 *cand; long nc,cap; } job;
static void* run(void*vp){ job*J=vp; u64*prod=malloc(8*SEG); uint8_t*om=malloc(SEG); u64 pm=0; // local prefix max of m+omega(m) over m in [a, n)
  for(u64 L=J->a; L<J->b; L+=SEG){ u64 R=L+SEG; if(R>J->b) R=J->b; u64 len=R-L; for(u64 k=0;k<len;k++) prod[k]=1; memset(om,0,len);
    u64 lim=(u64)sqrtl((long double)R); while(lim*lim>R) lim--; while((lim+1)*(lim+1)<=R) lim++;
    for(long i=0;i<nb && bp[i]<=lim;i++){ u64 p=bp[i]; u64 s=(L+p-1)/p*p; for(u64 m=s;m<R;m+=p){ om[m-L]++; prod[m-L]*=p; }
      u64 pk=p; while(pk<=(R-1)/p){ pk*=p; u64 s2=(L+pk-1)/pk*pk; for(u64 m=s2;m<R;m+=pk) prod[m-L]*=p; } }
    for(u64 m=L;m<R;m++){ u64 w = (m>=2) ? om[m-L] + (prod[m-L]!=m) : 0; u64 n=m; // test n=m first (uses max over m'<n), then include m
      if(n>=2 && pm<=n){ if(J->nc==J->cap){J->cap=J->cap?2*J->cap:1024; J->cand=realloc(J->cand,8*J->cap);} J->cand[J->nc++]=n; }
      if(m+w>pm) pm=m+w; } }
  J->lmax=pm; free(prod); free(om); return 0; }
static job*J; static int CH; static long nxt=0; static pthread_mutex_t mu=PTHREAD_MUTEX_INITIALIZER;
static void* wk(void*vp){ while(1){ pthread_mutex_lock(&mu); long k=nxt++; pthread_mutex_unlock(&mu); if(k>=CH) break; run(&J[k]); } return 0; }
static int lg10(u64 x){int k=0; while(x>=10){x/=10;k++;} return k;}
int main(int argc,char**argv){ u64 hi=strtoull(argv[1],0,10); int T=atoi(argv[2]); CH=atoi(argv[3]);
  u64 P=(u64)sqrtl((long double)hi)+10; char*c=calloc(P+1,1); bp=malloc(8*P); for(u64 i=2;i<=P;i++) if(!c[i]){bp[nb++]=i; for(u64 j=i*i;j<=P;j+=i)c[j]=1;}
  J=calloc(CH,sizeof(job)); for(int i=0;i<CH;i++){ J[i].a=1+(hi-1)*(u64)i/CH; J[i].b=1+(hi-1)*(u64)(i+1)/CH; } // m in [1,hi)
  pthread_t th[64]; for(int t=0;t<T;t++) pthread_create(&th[t],0,wk,0); for(int t=0;t<T;t++) pthread_join(th[t],0);
  u64 gmax=1; /* m=1: 1+omega(1)=1 */ long cnt[20]={0}; u64 last[20]={0}; long long tot=1; /* n=1 */ u64 prev=1, mg=0, ga=0; u64 h=1469598103934665603ULL;
  for(int i=0;i<CH;i++){ for(long k=0;k<J[i].nc;k++){ u64 n=J[i].cand[k]; if(gmax<=n){ tot++; int d=lg10(n); cnt[d]++; last[d]=n; if(n>=13){ if(prev>=13 && n-prev>mg){mg=n-prev;ga=prev;} h=(h^n)*1099511628211ULL; } prev=n; } } if(J[i].lmax>gmax) gmax=J[i].lmax; free(J[i].cand); }
  printf("barriers n<%llu (n=1 included): total %lld\n",(unsigned long long)hi,tot); long long cum=1;
  for(int d=0;d<20;d++) if(cnt[d]){cum+=cnt[d]; printf("decade [1e%d,1e%d): %ld barriers, last %llu, cumulative (incl. n=1) %lld\n",d,d+1,cnt[d],(unsigned long long)last[d],cum);}
  printf("largest gap between consecutive barriers >=13: %llu after %llu\nlast barrier: %llu\nfnv64 of barriers >=13 in order: %016llx\n",(unsigned long long)mg,(unsigned long long)ga,(unsigned long long)prev,(unsigned long long)h); }
