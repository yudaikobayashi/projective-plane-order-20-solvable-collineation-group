// row3.cpp -- for every pair of rows over H (rows 1,2 on one orbit of lines through c) search a row 3 on ANOTHER orbit.
// H = Z10 x Z5, element (h, lam) -> index h*5+lam.  Conditions used for row 3 (all independent of its own stabiliser W_3):
//   cross: sum_j D_(eps,j)^{-1} D_(3,j) = H for eps = 1,2: the 100 items (eps, g), g in H, each exactly once;
//          candidate (j, x), x in H, covers (eps, x - d), d in D_(eps,j)  (5 items).
//   (ii) : per block b (columns 2b, 2b+1): U-block (c = -1): the 5 elements have different v = h mod 5;
//          V-block (c >= 0): lam + c*v all different.   (5 elements per block.)
//   self : the differences inside a cell are all different and not in <z>  (necessary for every W_3 containing z).
// Parameters q, u (default 5, 5): H = Z_{2q} x Z_u, z = (q, 0), v = h mod q; n = 4q.  Control: q = u = 2 (PG(2,8)).
// Input : rows1 file (lines "... | c0..c7 | cells") and the SOL file of row2.cpp ("SOL line j:h.lam ...").
// Output: "P <line> <index> nodes <n> rows3 <k>" per pair; "ROW3 ..." lines; final TOTAL.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <sstream>
#include <map>
typedef unsigned long long u64;
using namespace std;
int QQ=5, UU=5, NN=50, DEPTH=20; bool nogauge=false;
int cc[8]; vector<int> D[2][8];
struct Cand{ int j,x; u64 lo,hi; };
vector<Cand> cands; long long nodes,nfound; int pick[20]; int cnt8[8]; u64 usedDiff; int usedB[4][5]; int nblk[4];
vector<int> cellel[8]; FILE* fo; int curline, curidx;
static inline int sub(int x,int d){ int h=((x/UU-d/UU)%(2*QQ)+2*QQ)%(2*QQ), l=((x%UU-d%UU)%UU+UU)%UU; return h*UU+l; }
void rec(u64 lo,u64 hi,int depth){
  nodes++;
  if(depth==DEPTH){ nfound++; fprintf(fo,"ROW3 %d %d",curline,curidx); for(int t=0;t<DEPTH;t++) fprintf(fo," %d:%d.%d",cands[pick[t]].j,cands[pick[t]].x/UU,cands[pick[t]].x%UU); fprintf(fo,"\n"); fflush(fo); return; }
  // item with fewest candidates
  int cnt[128]; memset(cnt,0,sizeof cnt); static int buf[21][512]; int* lst=buf[depth]; int nl=0;
  for(size_t i=0;i<cands.size();i++){ const Cand&c=cands[i]; if((c.lo&lo)||(c.hi&hi)) continue; if(cnt8[c.j]>=QQ) continue; lst[nl++]=(int)i;
    u64 m=c.lo; while(m){ cnt[__builtin_ctzll(m)]++; m&=m-1; } m=c.hi; while(m){ cnt[NN+__builtin_ctzll(m)]++; m&=m-1; } }
  int best=-1; for(int b=0;b<2*NN;b++){ bool cov=b<NN?(lo>>b&1):(hi>>(b-NN)&1); if(cov) continue; if(best<0||cnt[b]<cnt[best]) best=b; }
  if(best<0||cnt[best]==0) return;
  for(int q=0;q<nl;q++){ const Cand&c=cands[lst[q]]; bool has=best<NN?(c.lo>>best&1):(c.hi>>(best-NN)&1); if(!has) continue;
    int b=c.j/2, v=(c.x/UU)%QQ, lam=c.x%UU; int key=cc[c.j]<0? v : (lam+cc[c.j]*v)%UU;
    if(usedB[b][key]||nblk[b]>=QQ) continue;
    u64 add=0; bool ok=true;
    for(size_t t=0;t<cellel[c.j].size()&&ok;t++){ int y=cellel[c.j][t]; int g=sub(c.x,y), gi=sub(y,c.x); if((g/UU)%QQ==0&&g%UU==0){ok=false;break;} u64 b1=1ULL<<g,b2=1ULL<<gi; if((usedDiff|add)&(b1|b2)) ok=false; else add|=b1|b2; }
    if(!ok) continue;
    usedDiff|=add; usedB[b][key]=1; nblk[b]++; cnt8[c.j]++; cellel[c.j].push_back(c.x); pick[depth]=lst[q];
    rec(lo|c.lo,hi|c.hi,depth+1);
    cellel[c.j].pop_back(); cnt8[c.j]--; nblk[b]--; usedB[b][key]=0; usedDiff&=~add; }
}
int main(int argc,char**argv){
  if(argc<4){ fprintf(stderr,"usage: row3 rows1.txt row2.sol out.rows3 [q u [nogauge]]\n"); return 1; }
  if(argc>5){ QQ=atoi(argv[4]); UU=atoi(argv[5]); } NN=2*QQ*UU; DEPTH=4*QQ; if(argc>6) nogauge=true;
  vector<string> lines; { FILE* f=fopen(argv[1],"r"); char buf[4096]; while(fgets(buf,sizeof buf,f)) lines.push_back(buf); fclose(f); }
  FILE* fsol=fopen(argv[2],"r"); fo=fopen(argv[3],"a"); char buf[4096]; long long tot=0,npairs=0,totnodes=0; map<int,int> idx;
  while(fgets(buf,sizeof buf,fsol)){ if(strncmp(buf,"SOL",3)) continue; istringstream is(buf+3); int ln; is>>ln; curline=ln; curidx=idx[ln]++;
    string s=lines[ln-1]; size_t p1=s.find('|'), p2=s.find('|',p1+1);
    { istringstream ic(s.substr(p1+1,p2-p1-1)); for(int j=0;j<8;j++) ic>>cc[j]; }
    for(int j=0;j<8;j++){ D[0][j].clear(); D[1][j].clear(); }
    { string rest=s.substr(p2+1); int j=0; size_t st=0; while(j<8){ size_t e=rest.find(';',st); string cell=rest.substr(st,e==string::npos?string::npos:e-st); istringstream ic(cell); string tok; while(ic>>tok){ int h,l; sscanf(tok.c_str(),"%d.%d",&h,&l); D[0][j].push_back(h*UU+l); } j++; if(e==string::npos) break; st=e+1; } }
    { string tok; while(is>>tok){ int j,h,l; sscanf(tok.c_str(),"%d:%d.%d",&j,&h,&l); D[1][j].push_back(h*UU+l); } }
    // gauge of row 2 (lam-shift, z-shift): keep only the representative whose first element of row 2 has lam = 0 and h < 5
    { int first=-1; for(int j=0;j<8&&first<0;j++) if(!D[1][j].empty()) first=D[1][j][0]; if(!nogauge&&(first%UU!=0||first/UU>=QQ)) continue; }
    cands.clear();
    for(int j=0;j<8;j++) for(int x=0;x<NN;x++){ Cand c; c.j=j; c.x=x; c.lo=c.hi=0; bool good=true;
      for(size_t t=0;t<D[0][j].size();t++){ u64 b=1ULL<<sub(x,D[0][j][t]); if(c.lo&b) good=false; c.lo|=b; }
      for(size_t t=0;t<D[1][j].size();t++){ u64 b=1ULL<<sub(x,D[1][j][t]); if(c.hi&b) good=false; c.hi|=b; }
      if(good) cands.push_back(c); }
    memset(cnt8,0,sizeof cnt8); usedDiff=0; memset(usedB,0,sizeof usedB); memset(nblk,0,sizeof nblk); for(int j=0;j<8;j++) cellel[j].clear(); nodes=0; nfound=0;
    rec(0,0,0);
    printf("P %d %d nodes %lld rows3 %lld\n",curline,curidx,nodes,nfound); fflush(stdout); tot+=nfound; npairs++; totnodes+=nodes; }
  printf("TOTAL pairs %lld rows3 %lld nodes %lld\n",npairs,tot,totnodes); return 0; }
