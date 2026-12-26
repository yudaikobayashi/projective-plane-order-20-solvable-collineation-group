// row1count.cpp (audit_order50) -- own count of the rows 1 of model HQ, from the definition:
// each block (A,B): A + B a transversal of W'_b; all differences inside cells over the whole row are distinct and
// cover H - W exactly.  Counts rows with the identity in A u B for every block (= 50^4 x number of rows up to
// column-pair translation).  Usage: row1count c1 c2 c3 c4   (c = -1: W'_b = U x <z>; c >= 0: V_c x <z>)
#include <cstdio>
#include <cstdlib>
#include <map>
#include <unordered_map>
#include <vector>
typedef unsigned long long u64;
using namespace std;
int idx(int l,int v,int e){ return ((l%5)+5)%5 + 5*(((v%5)+5)%5) + 25*(((e%2)+2)%2); }
int sub_(int x,int y){ return idx(y%5-x%5,(y/5)%5-(x/5)%5,y/25-x/25); } // x^-1 y
u64 Wm; int inW(int g){ return Wm>>g&1; }
map<u64,u64> blockMasks(int c){
  u64 Wp=0; for(int t=0;t<5;t++) for(int e=0;e<2;e++) Wp|=1ULL<<(c<0? idx(t,0,e): idx(-c*t,t,e));
  vector<vector<int> > cos; u64 done=0;
  for(int x=0;x<50;x++){ if(done>>x&1) continue; vector<int> v; for(int w=0;w<50;w++) if(Wp>>w&1){ int y=idx(x%5+w%5,(x/5)%5+(w/5)%5,x/25+w/25); v.push_back(y); done|=1ULL<<y; } cos.push_back(v); }
  map<u64,u64> cnt; vector<int> cell[2];
  struct R{ static void rec(size_t i,vector<vector<int> >&cos,vector<int>*cell,u64 used,map<u64,u64>&cnt){
    if(i==cos.size()){ cnt[used]++; return; }
    for(size_t q=0;q<cos[i].size();q++){ int x=cos[i][q]; if(i==0&&x!=0) continue;
      for(int be=0;be<2;be++){ u64 u=used; bool ok=true;
        for(size_t t=0;t<cell[be].size();t++){ int g1=sub_(cell[be][t],x), g2=sub_(x,cell[be][t]); if(g1==g2||inW(g1)||(u>>g1&1)||(u>>g2&1)){ ok=false; break; } u|=(1ULL<<g1)|(1ULL<<g2); }
        if(ok){ cell[be].push_back(x); rec(i+1,cos,cell,u,cnt); cell[be].pop_back(); } } } } };
  R::rec(0,cos,cell,0,cnt); return cnt; }
int main(int argc,char**argv){
  Wm=0; for(int t=0;t<5;t++) for(int e=0;e<2;e++) Wm|=1ULL<<idx(t,0,e);
  u64 full=((1ULL<<50)-1)&~Wm; map<u64,u64> bm[4];
  for(int b=0;b<4;b++){ bm[b]=blockMasks(atoi(argv[1+b])); u64 s=0; for(auto&p:bm[b]) s+=p.second; fprintf(stderr,"block %d: %llu half-blocks with identity (%llu up to translation), %d distinct difference sets\n",b,s,s/50,(int)bm[b].size()); }
  unordered_map<u64,u64> left; for(auto&p:bm[0]) for(auto&q:bm[1]) if(!(p.first&q.first)) left[p.first|q.first]+=p.second*q.second;
  unsigned __int128 tot=0; for(auto&p:bm[2]) for(auto&q:bm[3]) if(!(p.first&q.first)){ auto it=left.find(full^(p.first|q.first)); if(it!=left.end()) tot+=(unsigned __int128)it->second*p.second*q.second; }
  u64 cls=(u64)(tot/6250000); printf("rows 1 with identity in every block union: %llu%06llu ; up to column-pair translation: %llu (remainder %llu)\n",(u64)(tot/1000000),(u64)(tot%1000000),cls,(u64)(tot%6250000)); return 0; }
