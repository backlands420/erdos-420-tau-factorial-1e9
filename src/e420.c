/* Erdos #420: F(n) = tau((n+k)!)/tau(n!) with k = floor(log n), for every n in [3, X].
   tau(m!) = prod_p (v_p(m!)+1), so F = prod over primes p | (n+1)...(n+k) of (E_p + D_p + 1)/(E_p + 1),
   E_p = v_p(n!) (Legendre), D_p = sum_i v_p(n+i). Factorisation from a smallest-prime-factor table.
   Output per band k (n in [ceil(e^k), ceil(e^(k+1))) ): count, #F>=2, #F<3/2, min F (and n), max F (and n);
   log F accumulated in long double; the comparisons F>=2 and F<3/2 are redone exactly (128-bit fractions or
   cross-multiplied products of small integers) when |log F - log c| < 1e-12. */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <omp.h>
typedef uint32_t u32; typedef uint64_t u64;
static u32 *spf;
static inline u64 leg(u64 n,u64 p){ u64 s=0; while(n){ n/=p; s+=n; } return s; }
/* collect (p, E_p, D_p) for n, k */
static int factors(u64 n,int k,u64*P,u64*E,u64*D){
  int m=0;
  for(int i=1;i<=k;i++){ u64 x=n+i; while(x>1){ u64 p=spf[x]; int e=0; while(x%p==0){ x/=p; e++; }
      int f=-1; for(int t=0;t<m;t++) if(P[t]==p){f=t;break;} if(f<0){ P[m]=p; D[m]=0; f=m++; } D[f]+=e; } }
  for(int t=0;t<m;t++) E[t]=leg(n,P[t]);
  return m; }
/* exact compare of prod (E+D+1)/(E+1) with a/b: returns sign(F - a/b). Uses repeated reduction with GCD in 128-bit. */
static unsigned __int128 g128(unsigned __int128 a,unsigned __int128 b){ while(b){ unsigned __int128 t=a%b; a=b; b=t; } return a; }
static int cmp_exact(int m,u64*E,u64*D,u64 a,u64 b){
  unsigned __int128 num=1, den=1;
  for(int t=0;t<m;t++){ unsigned __int128 x=E[t]+D[t]+1, y=E[t]+1; unsigned __int128 g=g128(x,y); x/=g; y/=g;
    num*=x; den*=y; g=g128(num,den); num/=g; den/=g;
    if(num>((unsigned __int128)1<<100) || den>((unsigned __int128)1<<100)){ fprintf(stderr,"overflow in exact compare\n"); exit(2);} }
  unsigned __int128 L=num*b, R=den*a; return (L>R)-(L<R); }
int main(int argc,char**argv){
  u64 X=strtoull(argv[1],0,10); int KMAX=0; while(expl((long double)(KMAX+1))<=X) KMAX++;
  u64 L=X+64; spf=calloc(L+1,4);
  for(u64 i=2;i<=L;i++) if(!spf[i]){ spf[i]=i; if(i*i<=L) for(u64 j=i*i;j<=L;j+=i) if(!spf[j]) spf[j]=i; }
  fprintf(stderr,"sieve done X=%llu\n",(unsigned long long)X);
  printf("# X=%llu  k = floor(log n); band k = [ceil(e^k), ceil(e^(k+1)) - 1] intersected with [3, X]\n",(unsigned long long)X);
  printf("# k lo hi count F>=2 F<3/2 minF n_min maxF n_max\n");
  /* density question: histogram of F over all n, bins of width 1/1000 on [1, 1000) */
  const int NB=999000; static unsigned long long hist[999000];
  for(int k=1;k<=KMAX;k++){
    long double ek=expl((long double)k), ek1=expl((long double)(k+1));
    u64 lo=(u64)ceill(ek), hi=(u64)ceill(ek1)-1; if(lo<3) lo=3; if(hi>X) hi=X;
    if(fabsl(ek-roundl(ek))<1e-6L || fabsl(ek1-roundl(ek1))<1e-6L){ fprintf(stderr,"e^k too close to an integer\n"); return 1; }
    u64 c2=0,c15=0; long double mn=1e300L,mx=-1; u64 nmn=0,nmx=0;
    #pragma omp parallel
    { u64 P[256],E[256],D[256]; unsigned long long *lh=calloc(NB,8); u64 lc2=0,lc15=0; long double lmn=1e300L,lmx=-1; u64 lnmn=0,lnmx=0;
      #pragma omp for schedule(dynamic,65536)
      for(u64 n=lo;n<=hi;n++){
        int m=factors(n,k,P,E,D); long double lf=0;
        for(int t=0;t<m;t++) lf+=log1pl((long double)D[t]/(long double)(E[t]+1));
        int ge2 = lf > logl(2.0L)+1e-12L ? 1 : (lf < logl(2.0L)-1e-12L ? 0 : (cmp_exact(m,E,D,2,1)>=0));
        int lt15 = lf < logl(1.5L)-1e-12L ? 1 : (lf > logl(1.5L)+1e-12L ? 0 : (cmp_exact(m,E,D,3,2)<0));
        lc2+=ge2; lc15+=lt15;
        { long double F=expl(lf); long double b=(F-1.0L)*1000.0L; if(b>=0 && b<NB){ long b0=(long)b;
            /* bin boundaries decided in floating point; values within 1e-9 of a boundary are rare and only move one count */
            lh[b0]++; } }
        if(lf<lmn || (lf==lmn && n<lnmn)){lmn=lf;lnmn=n;} if(lf>lmx || (lf==lmx && n<lnmx)){lmx=lf;lnmx=n;} }
      #pragma omp critical
      { for(int q=0;q<NB;q++) hist[q]+=lh[q];
        c2+=lc2; c15+=lc15; if(lmn<mn || (lmn==mn && lnmn<nmn)){mn=lmn;nmn=lnmn;} if(lmx>mx || (lmx==mx && lnmx<nmx)){mx=lmx;nmx=lnmx;} } }
    printf("%d %llu %llu %llu %llu %llu %.9Lf %llu %.9Lf %llu\n",k,(unsigned long long)lo,(unsigned long long)hi,(unsigned long long)(hi-lo+1),
      (unsigned long long)c2,(unsigned long long)c15,expl(mn),(unsigned long long)nmn,expl(mx),(unsigned long long)nmx); fflush(stdout);
  }
  /* report: first empty bins above the lowest occupied bin, and the longest initial run of occupied bins */
  int first=-1; for(int q=0;q<NB;q++) if(hist[q]){first=q;break;}
  int q=first; while(q<NB && hist[q]) q++;
  printf("# histogram (bins [1+j/1000, 1+(j+1)/1000)): lowest occupied bin j=%d (F in [%.3f,%.3f)); all bins occupied from there up to F < %.3f\n",first,1+first/1000.0,1+(first+1)/1000.0,1+q/1000.0);
  printf("# first empty bins after that:"); int shown=0; for(int r=q;r<NB && shown<40;r++) if(!hist[r]){ printf(" [%.3f,%.3f)",1+r/1000.0,1+(r+1)/1000.0); shown++; } printf("\n");
  FILE*f=fopen("hist420.txt","w"); for(int r=0;r<NB;r++) if(hist[r]) fprintf(f,"%d %llu\n",r,hist[r]); fclose(f);
  return 0; }
