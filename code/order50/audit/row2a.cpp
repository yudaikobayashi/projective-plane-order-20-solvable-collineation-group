// row2a.cpp (audit_order50) -- third implementation of the row-2 search of model HQ, from notes/order50.md par. 3.1.
// Given row 1 (cells D1_j), find all rows 2 (cells D2_j) with
//  (i)   D1_j + D2_j a transversal of W;  (ii) D2_(b,1) + D2_(b,2) a transversal of W'_b;
//  (iii) the differences inside the cells of row 2 cover H - W exactly once (and avoid W); the differences
//        a^-1 x (a in D1_j, x in D2_j) cover H - W exactly once (and avoid W).
// The W-translation of row 2 is fixed by putting the first variable at the first element of its W-coset.
// Variables = (column j, W-coset not met by D1_j), ordered by |D1_j| descending; plain depth-first search.
// Usage: row2a c1 c2 c3 c4 rows1file [first last]  -> lines "<index> ; row1 | row2"
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
typedef unsigned long long u64;
using namespace std;
int mulT[50][50], invT[50];
int idx(int l,int v,int e){ return ((l%5)+5)%5 + 5*(((v%5)+5)%5) + 25*(((e%2)+2)%2); }
u64 subgroupMask(int c){ u64 m=0; for(int t=0;t<5;t++) for(int e=0;e<2;e++) m|=1ULL<<(c<0? idx(t,0,e): idx(-c*t,t,e)); return m; }
u64 Wm, Wp[4]; int wcos[50], pcos[4][50];
struct Var{ int j, k; }; vector<Var> vars; vector<int> d1[8]; u64 r1[8], cell2[8]; int usedP[4]; u64 usedX, usedS; long long nsol, nodes; int curIdx;
void rec(size_t t){ nodes++;
  if(t==vars.size()){ nsol++; printf("%d ;",curIdx); for(int j=0;j<8;j++) printf(" %llx",r1[j]); printf(" |"); for(int j=0;j<8;j++) printf(" %llx",cell2[j]); printf("\n"); return; }
  int j=vars[t].j, b=j/2;
  for(int x=0;x<50;x++){ if(wcos[x]!=vars[t].k) continue; if(usedP[b]>>pcos[b][x]&1) { if(t==0) break; continue; }
    u64 ax=0; bool ok=true;
    for(size_t q=0;q<d1[j].size();q++){ int g=mulT[invT[d1[j][q]]][x]; u64 m=1ULL<<g; if((Wm&m)||((usedX|ax)&m)){ ok=false; break; } ax|=m; }
    u64 as=0; if(ok){ u64 y=cell2[j]; while(y){ int p=__builtin_ctzll(y); y&=y-1; int g1=mulT[invT[p]][x], g2=mulT[invT[x]][p]; u64 m=(1ULL<<g1)|(1ULL<<g2);
        if(g1==g2||(Wm&m)||((usedS|as)&m)){ ok=false; break; } as|=m; } }
    if(ok){ usedX|=ax; usedS|=as; usedP[b]|=1<<pcos[b][x]; cell2[j]|=1ULL<<x; rec(t+1); cell2[j]&=~(1ULL<<x); usedP[b]&=~(1<<pcos[b][x]); usedS&=~as; usedX&=~ax; }
    if(t==0) break; } }
int main(int argc,char**argv){
  for(int i=0;i<50;i++) for(int j=0;j<50;j++) mulT[i][j]=idx(i%5+j%5,(i/5)%5+(j/5)%5,i/25+j/25);
  for(int i=0;i<50;i++) for(int j=0;j<50;j++) if(mulT[i][j]==0) invT[i]=j;
  Wm=subgroupMask(-1); for(int b=0;b<4;b++) Wp[b]=subgroupMask(atoi(argv[1+b]));
  { int k=0; for(int i=0;i<50;i++) wcos[i]=-1; for(int x=0;x<50;x++) if(wcos[x]<0){ for(int w=0;w<50;w++) if(Wm>>w&1) wcos[mulT[x][w]]=k; k++; }
    for(int b=0;b<4;b++){ k=0; for(int i=0;i<50;i++) pcos[b][i]=-1; for(int x=0;x<50;x++) if(pcos[b][x]<0){ for(int w=0;w<50;w++) if(Wp[b]>>w&1) pcos[b][mulT[x][w]]=k; k++; } } }
  FILE*f=fopen(argv[5],"r"); long first=argc>6?atol(argv[6]):0, last=argc>7?atol(argv[7]):2000000000L; char buf[1024]; int line=-1; long long tot=0,totn=0; int withsol=0,done=0;
  while(fgets(buf,sizeof buf,f)){ char*p=buf; int k=0; for(;k<8;k++){ char*q; r1[k]=strtoull(p,&q,16); if(q==p) break; p=q; } if(k<8) continue; line++; if(line<first||line>=last) continue;
    vars.clear(); for(int j=0;j<8;j++){ d1[j].clear(); int has=0; for(int x=0;x<50;x++) if(r1[j]>>x&1){ d1[j].push_back(x); has|=1<<wcos[x]; } for(int c=0;c<5;c++) if(!(has>>c&1)){ Var v; v.j=j; v.k=c; vars.push_back(v); } }
    stable_sort(vars.begin(),vars.end(),[](const Var&a,const Var&b){ return d1[a.j].size()>d1[b.j].size(); });
    memset(cell2,0,sizeof cell2); memset(usedP,0,sizeof usedP); usedX=usedS=0; nsol=0; nodes=0; curIdx=line; rec(0);
    tot+=nsol; totn+=nodes; done++; if(nsol) withsol++; fprintf(stderr,"R %d %lld %lld\n",line,nsol,nodes); }
  fprintf(stderr,"TOTAL rows %d with a row 2: %d pairs %lld nodes %lld\n",done,withsol,tot,totn); return 0; }
