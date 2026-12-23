// Erdős #413: barriers for omega. n is a barrier iff m + omega(m) <= n for all m < n.
// Segmented sieve: omega(m) = #{p <= sqrt(R): p | m} + [cofactor > 1], cofactor detected by log-sum of p^e | m.
// Since omega(m) <= 11 for m < 7.4*10^12 (primorial 37# > 7.4e12), only m in [n-11, n-1] matter for n >= 13; window 11 is used (k=11 test is vacuous below 2e11). Valid for hi <= 7.4e12.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
typedef uint64_t u64;
static u64 *bp; static long nb;
#define SEG (1<<21)
typedef struct{ u64 a,b; long cnt[20]; u64 last[20]; u64 maxgap, gapa; u64 first,lastb; u64 fnv; long long nb_; } job;
static int lg10(u64 x){int k=0; while(x>=10){x/=10;k++;} return k;}
static void* run(void*vp){ job*J=vp; uint8_t*om=malloc(SEG+16); float*ls=malloc(4*(SEG+16)); u64 prevb=0; J->fnv=1469598103934665603ULL;
  u64 start = J->a>13? J->a-13:1; // need omega for m in [n-11,n-1]
  uint8_t win[16]={0}; // ring of last omegas
  for(u64 L=start; L<J->b; L+=SEG){ u64 R=L+SEG; if(R>J->b) R=J->b; u64 len=R-L; memset(om,0,len); memset(ls,0,4*len);
    u64 lim=(u64)sqrt((double)R)+1;
    for(long i=0;i<nb && bp[i]<=lim;i++){ u64 p=bp[i]; float lp=logf((float)p); u64 s=(L+p-1)/p*p; for(u64 m=s;m<R;m+=p){ om[m-L]++; ls[m-L]+=lp; }
      for(u64 pk=p*p; pk<R && pk/p==p*(pk/(p*p)); pk*=p){ u64 s2=(L+pk-1)/pk*pk; for(u64 m=s2;m<R;m+=pk) ls[m-L]+=lp; if(pk>R/p) break; } }
    for(u64 m=L;m<R;m++){ int w=om[m-L]; if(m>1 && ls[m-L] < logf((float)m)-1.0f) w++; 
      // omega(m) known; n=m+1 is barrier iff for k=1..11: omega(n-k)<=k (win holds omegas of m, m-1, ..., m-10)
      memmove(win+1,win,15); win[0]=w; u64 n=m+1;
      if(n>=J->a && n<J->b && n>=13){ int ok=1; for(int k=1;k<=11;k++) if(win[k-1]>k){ok=0;break;} 
        if(ok){ int d=lg10(n); J->cnt[d]++; J->last[d]=n; if(!J->first) J->first=n; if(prevb && n-prevb>J->maxgap){J->maxgap=n-prevb; J->gapa=prevb;} prevb=n; J->lastb=n; J->fnv=(J->fnv^n)*1099511628211ULL; J->nb_++; } } } }
  free(om); free(ls); return 0; }
int main(int argc,char**argv){ u64 lo=strtoull(argv[1],0,10), hi=strtoull(argv[2],0,10); if(hi>7400000000000ULL){fprintf(stderr,"hi too large\n");return 1;} int T=atoi(argv[3]); int CH=atoi(argv[4]);
  u64 P=(u64)sqrt((double)hi)+10; char*c=calloc(P+1,1); bp=malloc(8*P); for(u64 i=2;i<=P;i++) if(!c[i]){bp[nb++]=i; for(u64 j=i*i;j<=P;j+=i)c[j]=1;}
  job*J=calloc(CH,sizeof(job)); for(int i=0;i<CH;i++){J[i].a=lo+(hi-lo)*i/CH; J[i].b=lo+(hi-lo)*(i+1)/CH;}
  pthread_t th[64]; for(int d=0;d<CH;d+=T){int k; for(k=0;k<T&&d+k<CH;k++) pthread_create(&th[k],0,run,&J[d+k]); for(int j=0;j<k;j++) pthread_join(th[j],0);}
  long cnt[20]={0}; u64 last[20]={0}; u64 mg=0,ga=0,prev=0; long long tot=0; u64 h=1469598103934665603ULL;
  for(int i=0;i<CH;i++){ for(int d=0;d<20;d++){cnt[d]+=J[i].cnt[d]; if(J[i].last[d])last[d]=J[i].last[d];} if(J[i].first){ if(prev && J[i].first-prev>mg){mg=J[i].first-prev;ga=prev;} if(J[i].maxgap>mg){mg=J[i].maxgap;ga=J[i].gapa;} prev=J[i].lastb; } tot+=J[i].nb_; h=(h^J[i].fnv)*1099511628211ULL; }
  printf("barriers n in [%llu,%llu) (n>=13): total %lld\n",(unsigned long long)lo,(unsigned long long)hi,tot);
  long long cum=0; for(int d=0;d<20;d++) if(cnt[d]){cum+=cnt[d]; printf("decade [1e%d,1e%d): %ld barriers, last %llu, cumulative %lld\n",d,d+1,cnt[d],(unsigned long long)last[d],cum);}
  printf("largest gap between consecutive barriers: %llu after %llu\nlast barrier: %llu\nchunkhash=%016llx\n",(unsigned long long)mg,(unsigned long long)ga,(unsigned long long)prev,(unsigned long long)h); }
