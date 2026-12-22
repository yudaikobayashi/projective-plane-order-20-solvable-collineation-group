// Criterion T: for a free design F (15 blocks C_j at Q_0, points id = x*3+k) and l_0 = Dset, count transversal spreads at l_0
// through the block M_g for each g in {0} u U (U = Z21 \ (Dset u {0})): 15 blocks C_j+t, t in ({0} u U)\{g} all distinct,
// partitioning the points with x != g.  usage: critt raw_all.txt d1 d2 d3 d4 d5 [cap]
#include <stdio.h>
#include <stdlib.h>
typedef unsigned long long u64;
u64 om[400]; int ot[400]; int no; u64 tgt; long long cnt, cap=1000, OFF=0;
int allowed[21];
static void rec2(int *L,int n,u64 cov,unsigned usedt,int dep){
  if(cnt>=cap) return;
  if(dep==15){cnt++;return;}
  int cp[63]={0}, ct[21]={0};
  for(int i=0;i<n;i++){ u64 m=om[L[i]]; while(m){cp[__builtin_ctzll(m)]++; m&=m-1;} ct[ot[L[i]]]++; }
  int best=1<<30,bi=-1,ist=0; u64 rem=tgt&~cov;
  while(rem){ int p=__builtin_ctzll(rem); rem&=rem-1; if(cp[p]<best){best=cp[p];bi=p;ist=0;} }
  for(int t=0;t<21;t++) if(allowed[t]&&!(usedt>>t&1)&&ct[t]<best){best=ct[t];bi=t;ist=1;}
  if(best==0) return;
  int N[400];
  for(int i=0;i<n;i++){ int o=L[i]; if(ist? ot[o]!=bi : !(om[o]>>bi&1)) continue;
    int nn=0; for(int k=0;k<n;k++){ int c=L[k]; if(!(om[c]&om[o])&&ot[c]!=ot[o]) N[nn++]=c; }
    rec2(N,nn,cov|om[o],usedt|1u<<ot[o],dep+1); }
}
static void rec(u64 cov,unsigned usedt){ int L[400]; for(int i=0;i<no;i++)L[i]=i; rec2(L,no,cov,usedt,0); }
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); int inD[21]={0}; for(int i=2;i<7;i++) inD[atoi(argv[i])]=1; if(argc>7) OFF=atoll(argv[7]);
  int pts[60]; long long nF=0, allg=0, g0=0, anyg=0; long long hist[17]={0};
  for(;;){ int ok=1; for(int i=0;i<60;i++) if(fscanf(f,"%d",&pts[i])!=1){ok=0;break;} if(!ok)break; nF++;
    int good=0, has0=0;
    for(int g=0;g<21;g++){ if(inD[g]) continue;
      no=0; tgt=0; for(int t=0;t<21;t++) allowed[t]=(!inD[t]&&t!=g); for(int x=0;x<21;x++) if(x!=g) for(int k=0;k<3;k++) tgt|=1ULL<<(x*3+k);
      for(int j=0;j<15;j++) for(int t=0;t<21;t++){ if(inD[t]||t==g) continue; u64 m=0; int bad=0;
        for(int i=0;i<4;i++){ int p=pts[j*4+i]; int x=(p/3+t)%21; if(x==g) bad=1; m|=1ULL<<(x*3+p%3); }
        if(bad) continue; om[no]=m; ot[no]=t; no++; }
      cnt=0; rec(0,0); if(cnt>0){ good++; if(g==0) has0=1; }
    }
    hist[good]++; if(good==16) {allg++; printf("ALLG F#%lld\n",nF+OFF);} if(has0) g0++; if(good){ printf("F#%lld good %d has0 %d\n",nF+OFF,good,has0); fflush(stdout);} if(good) anyg++;
  }
  printf("F %lld; spreads for all 16 g: %lld; for g=0: %lld; for some g: %lld\nhist of #g with a spread:",nF,allg,g0,anyg);
  for(int i=0;i<=16;i++) printf(" %lld",hist[i]); printf("\n"); return 0; }
