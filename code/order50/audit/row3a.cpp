// row3a.cpp (audit_order50) -- third implementation of the row-3 search, from notes/order50.md par. 3.1:
// given rows 1, 2 (cells D_(eps,j)), find all rows 3 (cells D_(3,j) subset of H) with
//   (a) sum_j D_(eps,j)^-1 D_(3,j) = H (eps = 1, 2);  (b) D_(3,(b,1)) + D_(3,(b,2)) is a transversal of W'_b;
//   (c) the differences inside the cells of row 3 are pairwise different and none lies in Z.
// Method (different from both programs): the 5 elements of block b are chosen coset by coset of W'_b (block after block),
// with counters for (a); no item-selection heuristic.
// Usage: row3a cfg pairs [real]   (cfg in the format of independent/gen_cfg.py; group table generic, |H| <= 64)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
typedef unsigned long long u64;
using namespace std;
int ng, mulT[64][64], invT[64]; u64 Wm, Zm; vector<u64> Wp; int nb;
vector<vector<vector<int> > > cos_; // per block: cosets of W'_b
u64 r1[16], r2[16], want3[16]; bool haveReal=false, realFound;
int c1[64], c2[64]; u64 usedD; u64 cell[16]; long long nsol, nodes;
vector<int> el1[16], el2[16];
void rec(int b,int k){
  nodes++;
  if(b==nb){ nsol++; if(haveReal){ bool eq=true; for(int j=0;j<2*nb;j++) if(cell[j]!=want3[j]) eq=false; if(eq) realFound=true; } return; }
  if(k==(int)cos_[b].size()){ rec(b+1,0); return; }
  for(size_t q=0;q<cos_[b][k].size();q++){ int h=cos_[b][k][q];
    for(int be=0;be<2;be++){ int j=2*b+be; bool ok=true; int a1=0,a2=0; u64 add=0;
      for(;a1<(int)el1[j].size();a1++){ int g=mulT[invT[el1[j][a1]]][h]; if(c1[g]){ ok=false; break; } c1[g]=1; }
      if(ok) for(;a2<(int)el2[j].size();a2++){ int g=mulT[invT[el2[j][a2]]][h]; if(c2[g]){ ok=false; break; } c2[g]=1; }
      if(ok){ u64 x=cell[j]; while(x){ int y=__builtin_ctzll(x); x&=x-1; int g1=mulT[invT[y]][h], g2=mulT[invT[h]][y];
          u64 m=(1ULL<<g1)|(1ULL<<g2); if((Zm&m)||((usedD|add)&m)||g1==g2){ ok=false; break; } add|=m; } }
      if(ok){ usedD|=add; cell[j]|=1ULL<<h; rec(b,k+1); cell[j]&=~(1ULL<<h); usedD&=~add; }
      for(int t=0;t<a1;t++) c1[mulT[invT[el1[j][t]]][h]]=0;
      for(int t=0;t<a2;t++) c2[mulT[invT[el2[j][t]]][h]]=0; } } }
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); char tok[64];
  while(fscanf(f,"%63s",tok)==1){ string k(tok);
    if(k=="order") fscanf(f,"%d",&ng); else if(k=="n"||k=="blocks"||k=="w3count"||k=="auts"){ int d; fscanf(f,"%d",&d); }
    else if(k=="table"){ for(int i=0;i<ng;i++) for(int j=0;j<ng;j++) fscanf(f,"%d",&mulT[i][j]); }
    else if(k=="W"||k=="Z"||k=="Wp"||k=="W3"){ int c; fscanf(f,"%d",&c); u64 m=0; for(int i=0;i<c;i++){ int x; fscanf(f,"%d",&x); m|=1ULL<<x; }
      if(k=="W") Wm=m; else if(k=="Z") Zm=m; else if(k=="Wp") Wp.push_back(m); }
    else if(k=="aut"){ for(int i=0;i<ng;i++){ int d; fscanf(f,"%d",&d); } } else if(k=="end") break; }
  fclose(f); nb=Wp.size(); for(int i=0;i<ng;i++) for(int j=0;j<ng;j++) if(mulT[i][j]==0) invT[i]=j;
  cos_.resize(nb); for(int b=0;b<nb;b++){ u64 done=0; for(int x=0;x<ng;x++){ if(done>>x&1) continue; vector<int> c; for(int w=0;w<ng;w++) if(Wp[b]>>w&1){ c.push_back(mulT[x][w]); done|=1ULL<<mulT[x][w]; } cos_[b].push_back(c); } }
  vector<vector<u64> > rows; f=fopen(argv[2],"r"); char buf[4096];
  while(fgets(buf,sizeof buf,f)){ char*p=strchr(buf,';'); p=p?p+1:buf; vector<u64> v; for(;;){ while(*p==' '||*p=='|') p++; char*q; u64 x=strtoull(p,&q,16); if(q==p) break; v.push_back(x); p=q; } if(!v.empty()) rows.push_back(v); }
  fclose(f);
  vector<vector<u64> > pairs;
  if(argc>3){ haveReal=true; vector<u64> pr=rows[0]; pr.insert(pr.end(),rows[1].begin(),rows[1].end()); pairs.push_back(pr); for(int j=0;j<2*nb;j++) want3[j]=rows[2][j]; }
  else pairs=rows;
  long long tot=0,totn=0;
  for(size_t i=0;i<pairs.size();i++){ for(int j=0;j<2*nb;j++){ r1[j]=pairs[i][j]; r2[j]=pairs[i][2*nb+j]; el1[j].clear(); el2[j].clear(); for(int x=0;x<ng;x++){ if(r1[j]>>x&1) el1[j].push_back(x); if(r2[j]>>x&1) el2[j].push_back(x); } }
    memset(c1,0,sizeof c1); memset(c2,0,sizeof c2); memset(cell,0,sizeof cell); usedD=0; nsol=0; nodes=0; realFound=false; rec(0,0);
    printf("%d rows3 %lld nodes %lld%s\n",(int)i,nsol,nodes,haveReal?(realFound?" real_found":" real_NOT_found"):""); fflush(stdout); tot+=nsol; totn+=nodes; }
  printf("TOTAL pairs %d rows3 %lld nodes %lld\n",(int)pairs.size(),tot,totn); return 0; }
