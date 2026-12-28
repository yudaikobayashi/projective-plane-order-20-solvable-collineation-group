// cellcover.cpp -- search for COMPLETE (G,n,1)-difference matrices (n rows) extending (e, id, th),
// branching on "the unique row through a chosen cell".
//
// Fact used (notes/d20.md sec.4): in a normalized n-row difference matrix over G (|G| = n; column e is all e),
// the n entries of every column x != e are pairwise distinct, hence they are all of G. So for every cell
// (x,v), x != e, exactly one row r has r(x) = v. Given rows r_0 = e, r_1 = id, r_2 = th, ..., r_{k-1},
// pick any cell (x0,v0) with v0 not in {r_f(x0)}; the complete matrix must contain exactly one further row ph
// with ph(x0) = v0. If no such ph (orthogonal to all current rows) exists -> no completion.
//
// Row search = exact cover: options (x,v); items: position x, and for every current row f the label
// r_f(x)^-1 v (family f).  (f = 0: value v, f = 1: x^-1 v, f >= 2: adjacency to earlier orthomorphisms.)
//
// modes:
//   cellcover meas   <group> <reps.bin> <i0> <i1> <step>      per-cell cost table for row 4 (statistics)
//   cellcover refute <group> <reps.bin> <i0> <i1> <step>      full search per rep; prints per-rep line
//   cellcover full   <group> <reps.bin> <i0> <i1> <step>      enumerate all of N(th) (no cell), for cross-check
// env: HEUR (0: fixed cell (first), 1: min remaining options, 2: min estimated, see code), NEED (rows wanted, default n)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <string>
#include <chrono>
#include <cmath>
#include <windows.h>
using namespace std;
typedef uint8_t u8; typedef uint32_t u32; typedef uint64_t u64;
static int n; static u8 mul[32][32], inv_[32]; static u32 FULL;
static void readGroup(const char* fn){ FILE* f=fopen(fn,"r"); if(!f){ fprintf(stderr,"no %s\n",fn); exit(2);} if(fscanf(f,"%d",&n)!=1) exit(2);
  for(int a=0;a<n;a++) for(int b=0;b<n;b++){ int v; if(fscanf(f,"%d",&v)!=1) exit(2); mul[a][b]=v; }
  for(int a=0;a<n;a++) for(int b=0;b<n;b++) if(mul[a][b]==0) inv_[a]=b; fclose(f); FULL=(1u<<n)-1; }
static double now(){ return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count(); }

const int MAXF=24;
struct Rows{ int k; u8 r[MAXF][32]; u8 lab[MAXF][32][32]; };   // lab[f][x][v] = r_f(x)^-1 v
static void setLab(Rows& R,int f){ for(int x=0;x<n;x++) for(int v=0;v<n;v++) R.lab[f][x][v]=mul[inv_[R.r[f][x]]][v]; }
struct St{ u32 cand[32]; u32 aX; u32 aL[MAXF]; u32 pos[MAXF][32]; };
static inline void rm(const Rows& R,St& s,int x,int w){ s.cand[x]&=~(1u<<w); u32 bx=~(1u<<x); for(int f=0;f<R.k;f++) s.pos[f][R.lab[f][x][w]]&=bx; }
static void sel(const Rows& R,St& s,int x0,int v0){
  for(u32 m=s.cand[x0];m;m&=m-1) rm(R,s,x0,__builtin_ctz(m));
  for(int f=0;f<R.k;f++){ int L=R.lab[f][x0][v0]; for(u32 m=s.pos[f][L];m;m&=m-1){ int y=__builtin_ctz(m); rm(R,s,y,mul[R.r[f][y]][L]); } s.aL[f]&=~(1u<<L); }
  s.aX&=~(1u<<x0); }
static void init(const Rows& R,St& s){ memset(&s,0,sizeof s); u32 all=FULL&~1u; s.aX=all; for(int f=0;f<R.k;f++) s.aL[f]=all;
  for(int x=1;x<n;x++) for(int v=0;v<n;v++){ bool ok=true; for(int f=0;f<R.k;f++) if(R.lab[f][x][v]==0){ ok=false; break; } if(!ok) continue;
    s.cand[x]|=1u<<v; for(int f=0;f<R.k;f++) s.pos[f][R.lab[f][x][v]]|=1u<<x; } }
static u64 NODES;
// enumerate all completions; callback gets the row
template<class F> static void dfs(const Rows& R,const St& s,u8* ph,F&& cb){
  NODES++;
  if(!s.aX){ cb(ph); return; }
  int bc=99,bt=-1,bi=0;
  for(u32 m=s.aX;m;m&=m-1){ int i=__builtin_ctz(m); int c=__builtin_popcount(s.cand[i]); if(c<bc){ bc=c; bt=-1; bi=i; if(c<=1) goto done; } }
  for(int f=0;f<R.k;f++) for(u32 m=s.aL[f];m;m&=m-1){ int i=__builtin_ctz(m); int c=__builtin_popcount(s.pos[f][i]); if(c<bc){ bc=c; bt=f; bi=i; if(c<=1) goto done; } }
  done:
  if(bc==0) return;
  if(bt<0){ for(u32 m=s.cand[bi];m;m&=m-1){ int v=__builtin_ctz(m); St s2=s; sel(R,s2,bi,v); ph[bi]=v; dfs(R,s2,ph,cb); } }
  else { for(u32 m=s.pos[bt][bi];m;m&=m-1){ int x=__builtin_ctz(m); int v=mul[R.r[bt][x]][bi]; St s2=s; sel(R,s2,x,v); ph[x]=v; dfs(R,s2,ph,cb); } }
}
static int totalOpts(const St& s){ int t=0; for(u32 m=s.aX;m;m&=m-1) t+=__builtin_popcount(s.cand[__builtin_ctz(m)]); return t; }
static double logProd(const St& s){ double t=0; for(u32 m=s.aX;m;m&=m-1){ int c=__builtin_popcount(s.cand[__builtin_ctz(m)]); if(c==0) return -1; t+=log((double)c); } return t; }
static bool anyZero(const Rows& R,const St& s){ for(u32 m=s.aX;m;m&=m-1) if(!s.cand[__builtin_ctz(m)]) return true;
  for(int f=0;f<R.k;f++) for(u32 m=s.aL[f];m;m&=m-1) if(!s.pos[f][__builtin_ctz(m)]) return true; return false; }

static int HEUR=1, NEED=0; static u64 LVLN[MAXF+1], LVLS[MAXF+1]; static int MAXDEPTH; static u64 FOUND;
// choose a cell for the next row: returns false if some uncovered cell has no option at all (refuted)
static bool chooseCell(const Rows& R,const St& s0,int& bx,int& bv){
  double best=1e300; bx=-1;
  for(int x=1;x<n;x++){ u32 used=0; for(int f=0;f<R.k;f++) used|=1u<<R.r[f][x];
    for(int v=0;v<n;v++){ if(used>>v&1) continue; if(!(s0.cand[x]>>v&1)) return false;   // uncovered cell without option
      if(HEUR==0){ bx=x; bv=v; return true; }
      St s=s0; sel(R,s,x,v); double sc;
      if(anyZero(R,s)) sc=-1; else if(HEUR==1) sc=totalOpts(s); else sc=logProd(s);
      if(sc<best){ best=sc; bx=x; bv=v; } } }
  return bx>=0; }
// returns true if a complete set (NEED rows) is found below
static bool extend(Rows& R){
  if(R.k>MAXDEPTH) MAXDEPTH=R.k;
  if(R.k>=NEED){ FOUND++; return true; }
  St s0; init(R,s0); int x0,v0; if(!chooseCell(R,s0,x0,v0)) return false;
  St s=s0; sel(R,s,x0,v0); vector<vector<u8>> sols; u8 ph[32]={0}; ph[x0]=v0; u64 n0=NODES;
  dfs(R,s,ph,[&](const u8* p){ sols.emplace_back(p,p+n); });
  LVLN[R.k]+=NODES-n0; LVLS[R.k]+=sols.size();
  bool any=false; int f=R.k;
  for(auto& p:sols){ memcpy(R.r[f],p.data(),n); R.r[f][0]=0; setLab(R,f); R.k=f+1; if(extend(R)) any=true; R.k=f; if(any&&!getenv("ALL")) break; }
  return any; }

int main(int argc,char** argv){
  SetPriorityClass(GetCurrentProcess(),IDLE_PRIORITY_CLASS);
  if(argc<7){ fprintf(stderr,"usage\n"); return 2; }
  string mode=argv[1]; readGroup(argv[2]); FILE* f=fopen(argv[3],"rb"); if(!f) return 2; long long i0=atoll(argv[4]), i1=atoll(argv[5]), step=atoll(argv[6]);
  HEUR=getenv("HEUR")?atoi(getenv("HEUR")):1; NEED=getenv("NEED")?atoi(getenv("NEED")):n;
  fseek(f,0,SEEK_END); long long nrep=ftell(f)/32; if(i1>nrep) i1=nrep;
  double t0=now(); u64 totN=0; long long cnt=0, nfound=0; int maxd=0;
  for(long long i=i0;i<i1;i+=step){ u8 rec[32]; fseek(f,(long)(i*32),SEEK_SET); if(fread(rec,1,32,f)!=32) break;
    Rows R; R.k=3; for(int x=0;x<n;x++){ R.r[0][x]=0; R.r[1][x]=x; R.r[2][x]=rec[x]; } for(int q=0;q<3;q++) setLab(R,q);
    if(mode=="full"){ St s; init(R,s); u8 ph[32]={0}; NODES=0; u64 M=0; dfs(R,s,ph,[&](const u8*){ M++; }); printf("%lld M=%llu nodes=%llu\n",i,(unsigned long long)M,(unsigned long long)NODES); totN+=NODES; }
    else if(mode=="meas"){ St s0; init(R,s0); vector<u64> cn, cs; vector<double> h1,h2; u64 sumN=0,sumS=0;
      for(int x=1;x<n;x++) for(int v=0;v<n;v++){ if(!(s0.cand[x]>>v&1)) continue; St s=s0; sel(R,s,x,v); u8 ph[32]={0}; NODES=0; u64 M=0; dfs(R,s,ph,[&](const u8*){ M++; });
        cn.push_back(NODES); cs.push_back(M); h1.push_back(totalOpts(s)); h2.push_back(logProd(s)); sumN+=NODES; sumS+=M; }
      size_t K=cn.size(); vector<size_t> id(K); for(size_t j=0;j<K;j++) id[j]=j; size_t a1=min_element(h1.begin(),h1.end())-h1.begin(), a2=min_element(h2.begin(),h2.end())-h2.begin();
      vector<u64> srt=cn; sort(srt.begin(),srt.end());
      printf("%lld cells=%zu M=%llu meanN=%.0f minN=%llu medN=%llu maxN=%llu | heur1: N=%llu S=%llu | heur2: N=%llu S=%llu | minS=%llu\n",i,K,(unsigned long long)(sumS/(n-1)),(double)sumN/K,
        (unsigned long long)srt[0],(unsigned long long)srt[K/2],(unsigned long long)srt[K-1],(unsigned long long)cn[a1],(unsigned long long)cs[a1],(unsigned long long)cn[a2],(unsigned long long)cs[a2],(unsigned long long)*min_element(cs.begin(),cs.end()));
      totN+=sumN; }
    else { NODES=0; MAXDEPTH=0; u64 f0=FOUND; memset(LVLN,0,sizeof LVLN); memset(LVLS,0,sizeof LVLS); bool ok=extend(R);
      printf("%lld %s nodes=%llu maxrows=%d row4: N=%llu S=%llu row5: N=%llu S=%llu row6: S=%llu found=%llu\n",i,ok?"COMPLETE":"refuted",(unsigned long long)NODES,MAXDEPTH,
        (unsigned long long)LVLN[3],(unsigned long long)LVLS[3],(unsigned long long)LVLN[4],(unsigned long long)LVLS[4],(unsigned long long)LVLS[5],(unsigned long long)(FOUND-f0));
      totN+=NODES; if(ok) nfound++; if(MAXDEPTH>maxd) maxd=MAXDEPTH; }
    cnt++; fflush(stdout); }
  printf("# %s: reps=%lld totalNodes=%llu mean=%.0f complete=%lld maxrows=%d time=%.1fs (%.2e nodes/s)\n",mode.c_str(),cnt,(unsigned long long)totN,cnt?(double)totN/cnt:0.0,nfound,maxd,now()-t0,totN/(now()-t0));
  return 0; }
