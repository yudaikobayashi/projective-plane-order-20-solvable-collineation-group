// orbits.cpp (audit_order50) -- check of the list of rows 1 and of its reduction by symmetries.
// Input: c1..c4, file of rows 1 (8 hex masks per line), file of representatives.
// (1) every row satisfies the row-1 equations ((ii) and (iii)) from the definition; (2) the rows are pairwise different
// modulo column-pair translation (own normal form) -> their number is the number of classes;
// (3) the orbits under automorphisms / block permutations / beta-swaps are formed by marking; every orbit must contain
// exactly one of the representatives.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <array>
#include <map>
#include <algorithm>
typedef unsigned long long u64;
using namespace std;
int mulT[50][50], invT[50];
int idx(int l,int v,int e){ return ((l%5)+5)%5 + 5*(((v%5)+5)%5) + 25*(((e%2)+2)%2); }
u64 tr(u64 m,int t){ u64 r=0; while(m){ int i=__builtin_ctzll(m); m&=m-1; r|=1ULL<<mulT[t][i]; } return r; }
u64 mp(u64 m,const int*phi){ u64 r=0; while(m){ int i=__builtin_ctzll(m); m&=m-1; r|=1ULL<<phi[i]; } return r; }
u64 subgroupMask(int c){ u64 m=0; for(int t=0;t<5;t++) for(int e=0;e<2;e++) m|=1ULL<<(c<0? idx(t,0,e): idx(-c*t,t,e)); return m; }
int cb[4]; u64 Wm, Wp[4]; vector<int> WpEl[4];
typedef array<u64,8> Row;
bool transversal(u64 m,u64 sub){ if(__builtin_popcountll(m)!=5) return false; u64 cov=0; while(m){ int i=__builtin_ctzll(m); m&=m-1; u64 c=tr(sub,i); if(cov&c) return false; cov|=c; } return true; }
bool valid(const Row&r){ int cnt[50]; memset(cnt,0,sizeof cnt);
  for(int b=0;b<4;b++){ if(r[2*b]&r[2*b+1]) return false; if(!transversal(r[2*b]|r[2*b+1],Wp[b])) return false; }
  for(int j=0;j<8;j++){ u64 x=r[j]; while(x){ int p=__builtin_ctzll(x); x&=x-1; u64 y=r[j]; while(y){ int q=__builtin_ctzll(y); y&=y-1; cnt[mulT[invT[p]][q]]++; } } }
  for(int g=0;g<50;g++){ int want=(Wm>>g&1)?0:1; if(g==0) want=20; if(cnt[g]!=want) return false; } return true; }
Row tcanon(const Row&s){ Row c; for(int b=0;b<4;b++){ u64 A=s[2*b],B=s[2*b+1],bA=~0ULL,bB=~0ULL;
    u64 x=A; while(x){ int p=__builtin_ctzll(x); x&=x-1; u64 tA=tr(A,invT[p]); for(size_t wi=0;wi<WpEl[b].size();wi++){ u64 tB=tr(B,mulT[invT[p]][WpEl[b][wi]]); if(tA<bA||(tA==bA&&tB<bB)){bA=tA;bB=tB;} } }
    u64 y=B; while(y){ int p=__builtin_ctzll(y); y&=y-1; u64 tB=tr(B,invT[p]); for(size_t wi=0;wi<WpEl[b].size();wi++){ u64 tA=tr(A,mulT[invT[p]][WpEl[b][wi]]); if(tA<bA||(tA==bA&&tB<bB)){bA=tA;bB=tB;} } }
    c[2*b]=bA; c[2*b+1]=bB; } return c; }
struct Sym{ int phi[50]; int perm[4]; int swp; };
vector<Row> readRows(const char*fn){ vector<Row> v; FILE*f=fopen(fn,"r"); char buf[1024]; while(fgets(buf,sizeof buf,f)){ Row r; char*p=buf; int k=0; for(;k<8;k++){ char*q; r[k]=strtoull(p,&q,16); if(q==p) break; p=q; } if(k==8) v.push_back(r); } fclose(f); return v; }
int main(int argc,char**argv){
  for(int i=0;i<50;i++) for(int j=0;j<50;j++) mulT[i][j]=idx(i%5+j%5,(i/5)%5+(j/5)%5,i/25+j/25);
  for(int i=0;i<50;i++) for(int j=0;j<50;j++) if(mulT[i][j]==0) invT[i]=j;
  for(int b=0;b<4;b++) cb[b]=atoi(argv[1+b]);
  Wm=subgroupMask(-1); for(int b=0;b<4;b++){ Wp[b]=subgroupMask(cb[b]); for(int i=0;i<50;i++) if(Wp[b]>>i&1) WpEl[b].push_back(i); }
  vector<Sym> syms; int pm[4]={0,1,2,3};
  for(int a=1;a<5;a++) for(int d=1;d<5;d++) for(int b=0;b<5;b++){ int phi[50]; for(int i=0;i<50;i++) phi[i]=idx(a*(i%5)+b*((i/5)%5),d*((i/5)%5),i/25);
    sort(pm,pm+4); do{ bool ok=true; for(int k=0;k<4;k++) if(mp(Wp[k],phi)!=Wp[pm[k]]) ok=false;
      if(ok) for(int s=0;s<16;s++){ Sym S; memcpy(S.phi,phi,sizeof phi); memcpy(S.perm,pm,sizeof pm); S.swp=s; syms.push_back(S); } } while(next_permutation(pm,pm+4)); }
  vector<Row> rows=readRows(argv[5]), reps=readRows(argv[6]);
  long bad=0; map<Row,int> id; for(size_t i=0;i<rows.size();i++){ if(!valid(rows[i])) bad++; Row c=tcanon(rows[i]); id[c]=-1; }
  printf("syms %d rows %d invalid %ld distinct modulo translation %d\n",(int)syms.size(),(int)rows.size(),bad,(int)id.size());
  int norb=0; long outside=0; map<int,long> sizes; vector<int> orbsize;
  for(auto&kv:id){ if(kv.second>=0) continue; int sz=0;
    for(size_t si=0;si<syms.size();si++){ const Sym&S=syms[si]; Row s; for(int b=0;b<4;b++) for(int be=0;be<2;be++) s[2*S.perm[b]+(be^(S.swp>>b&1))]=mp(kv.first[2*b+be],S.phi);
      Row c=tcanon(s); auto it=id.find(c); if(it==id.end()){ outside++; continue; } if(it->second<0){ it->second=norb; sz++; } }
    sizes[sz]++; orbsize.push_back(sz); norb++; }
  printf("orbits %d images outside the list %ld ; orbit sizes:",norb,outside); for(auto&p:sizes) printf(" %d x %ld",p.first,p.second); printf("\n");
  vector<int> hit(norb,0); long notfound=0; for(size_t i=0;i<reps.size();i++){ auto it=id.find(tcanon(reps[i])); if(it==id.end()) notfound++; else hit[it->second]++; }
  long h0=0,h2=0; for(int o=0;o<norb;o++){ if(hit[o]==0) h0++; if(hit[o]>1) h2++; }
  printf("representatives %d not in list %ld ; orbits without representative %ld ; orbits with more than one %ld\n",(int)reps.size(),notfound,h0,h2); return 0; }
