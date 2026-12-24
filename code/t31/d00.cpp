// d00.cpp — type (3,1): the block D_00 (lines through c fixed by U, points of l fixed by U; a_U = 1).
// Pi_s in U wr S4 (s in Z5 = P/U), Pi_0 = 1:  Pi_s = (pi_s ; g[s][e]),  (e,x) -> (pi_s(e), x + g[s][e]).
// Conditions (t = 1,2):
//  row groups (e,e',t): values g[s][e]-g[s-t][e'] over s with pi_s(e)=pi_{s-t}(e')  : distinct;  (e,e,t) contains 0
//  col groups (b,b',t): values g[s][e]-g[s-t][e] over (e,s) with pi_s(e)=b, pi_{s-t}(e)=b' : distinct; (b,b,t) contains 0
// usage: d00 out.txt [mode]   mode 0: all quotient states minimal under S4-conjugation; gauge fixed on s=1
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <windows.h>
using namespace std;
int P[24][4], MUL[24][24], INV[24];
static void initperm(){int p[4]={0,1,2,3},n=0;do{for(int i=0;i<4;i++)P[n][i]=p[i];n++;}while(next_permutation(p,p+4));
 auto idx=[&](int*q){for(int t=0;t<24;t++)if(!memcmp(P[t],q,sizeof(int)*4))return t;return -1;};
 for(int a=0;a<24;a++)for(int b=0;b<24;b++){int q[4];for(int i=0;i<4;i++)q[i]=P[a][P[b][i]];MUL[a][b]=idx(q);}
 for(int a=0;a<24;a++)for(int b=0;b<24;b++)if(MUL[a][b]==0)INV[a]=b;}
struct Term{int grp,va,vb;}; // value g[va]-g[vb]; var index = (s-1)*4+e for s>=1, -1 for s=0
int pi[5]; int g[16]; int fixedv[16];
vector<Term> termsAt[17]; int ngrp; int grpSize[64]; int grpDiag[64];
int mask[64], cnt[64];
long long nsol=0, nodes=0; FILE*fo;
static inline int val(int v){return v<0?0:g[v];}
static void dfs(int i){
  nodes++;
  if(i==16){ for(int q=0;q<ngrp;q++) if(grpDiag[q] && !(mask[q]&1)) return; nsol++;
    fprintf(fo,"%d %d %d %d ",pi[1],pi[2],pi[3],pi[4]); for(int k=0;k<16;k++)fprintf(fo,"%d",g[k]); fprintf(fo,"\n"); return; }
  int lo=0,hi=4; if(fixedv[i]){hi=0;}
  for(int x=lo;x<=hi;x++){ g[i]=x; int nt=termsAt[i].size(); int k; bool ok=true;
    for(k=0;k<nt;k++){ const Term&T=termsAt[i][k]; int d=(val(T.va)-val(T.vb)+10)%5; if(mask[T.grp]&(1<<d)){ok=false;break;} mask[T.grp]|=1<<d; cnt[T.grp]++;
       if(grpDiag[T.grp] && cnt[T.grp]==grpSize[T.grp] && !(mask[T.grp]&1)){ ok=false; k++; break; } }
    if(ok) dfs(i+1);
    // undo k terms
    for(int kk=k-1;kk>=0;kk--){ const Term&T=termsAt[i][kk]; int d=(val(T.va)-val(T.vb)+10)%5; mask[T.grp]&=~(1<<d); cnt[T.grp]--; }
  }
}
int main(int argc,char**argv){ SetPriorityClass(GetCurrentProcess(), IDLE_PRIORITY_CLASS); initperm();
  fo=fopen(argv[1],"w"); int part=-1,nparts=1; if(argc>=4){part=atoi(argv[2]);nparts=atoi(argv[3]);}
  long long nq=0,nqok=0,nqsol=0; pi[0]=0; long long idx=0;
  for(int a=0;a<24;a++)for(int b=0;b<24;b++)for(int c=0;c<24;c++)for(int d=0;d<24;d++){
    pi[1]=a;pi[2]=b;pi[3]=c;pi[4]=d;
    // minimal under conjugation
    bool minimal=true;
    for(int tr=0;tr<2&&minimal;tr++)for(int rr=1;rr<5&&minimal;rr++)for(int c=0;c<5&&minimal;c++)for(int r=0;r<24&&minimal;r++){ int q[5],w[5];
      for(int s=0;s<5;s++){ w[s]=pi[(rr*s)%5]; if(tr)w[s]=INV[w[s]]; }
      for(int s=0;s<5;s++){ int x=MUL[INV[w[c]]][w[(s+c)%5]]; q[s]=MUL[INV[r]][MUL[x][r]]; }
      for(int s=1;s<5;s++){ if(q[s]<pi[s]){minimal=false;break;} if(q[s]>pi[s])break; } }
    if(!minimal)continue; nq++;
    { bool okp=true; int A[4][4]; memset(A,0,sizeof A); for(int s=0;s<5;s++)for(int e=0;e<4;e++)A[e][P[pi[s]][e]]++;
      for(int e=0;e<4&&okp;e++){ int nzr=0,nzc=0,mxr=0,mxc=0; for(int b=0;b<4;b++){ if(A[e][b]){nzr++; mxr=max(mxr,A[e][b]);} if(A[b][e]){nzc++; mxc=max(mxc,A[b][e]);} }
        if(mxr>4||mxc>4) okp=false; if(nzr>3||nzc>3) okp=false; if(nzr==3&&mxr!=2) okp=false; if(nzc==3&&mxc!=2) okp=false; }
      if(!okp) continue; }
    idx++; if(part>=0 && (idx%nparts)!=part) continue;
    // build groups
    for(int i=0;i<=16;i++)termsAt[i].clear(); ngrp=0; bool bad=false;
    auto var=[&](int s,int e){return s==0?-1:(s-1)*4+e;};
    for(int t=1;t<=2&&!bad;t++){
      // row groups
      for(int e=0;e<4&&!bad;e++)for(int e2=0;e2<4;e2++){ int q=ngrp++; grpSize[q]=0; grpDiag[q]=(e==e2);
        for(int s=0;s<5;s++){int s2=(s-t+5)%5; if(P[pi[s]][e]==P[pi[s2]][e2]){ int va=var(s,e),vb=var(s2,e2); termsAt[max(va,vb)+1].push_back({q,va,vb}); grpSize[q]++; } }
        if(grpDiag[q]&&grpSize[q]==0){bad=true;break;} }
      for(int bb=0;bb<4&&!bad;bb++)for(int b2=0;b2<4;b2++){ int q=ngrp++; grpSize[q]=0; grpDiag[q]=(bb==b2);
        for(int s=0;s<5;s++){int s2=(s-t+5)%5; for(int e=0;e<4;e++) if(P[pi[s]][e]==bb&&P[pi[s2]][e]==b2){ int va=var(s,e),vb=var(s2,e); termsAt[max(va,vb)+1].push_back({q,va,vb}); grpSize[q]++; } }
        if(grpDiag[q]&&grpSize[q]==0){bad=true;break;} }
    }
    if(bad)continue; nqok++;
    // terms with both vars at s=0 (index 0 list): value 0
    // gauge on s=1: spanning forest of cycles of pi_1: zero all but one per cycle (cycle length>=2)
    memset(fixedv,0,sizeof fixedv); { int comp[4]={0,1,2,3}; for(int s=1;s<5;s++)for(int e=0;e<4;e++){ int a=comp[e],b=comp[P[pi[s]][e]]; if(a!=b){ fixedv[(s-1)*4+e]=1; for(int z=0;z<4;z++) if(comp[z]==b) comp[z]=a; } } }
    memset(mask,0,sizeof mask); memset(cnt,0,sizeof cnt); memset(g,0,sizeof g);
    bool ok=true; for(auto&T:termsAt[0]){ if(mask[T.grp]&1){ok=false;break;} mask[T.grp]|=1; cnt[T.grp]++; }
    if(!ok)continue;
    // shift lists: termsAt[i+1] are checked when var i assigned
    for(int i=0;i<16;i++) termsAt[i]=termsAt[i+1];
    long long before=nsol; dfs(0); if(nsol>before)nqsol++;
  }
  printf("quotient states (min under conj): %lld, pass quotient test: %lld, with a lift: %lld, lifts (gauge s=1 only): %lld, nodes %lld\n",nq,nqok,nqsol,nsol,nodes);
  fclose(fo); return 0; }
