// orth.cpp -- CPU reference for clique numbers of orthomorphism graphs Orth(G).
//
// Conventions (difference matrix D, rows r_1..r_k : G -> G, columns x in G):
//   D is a (G,k,1)-difference matrix iff for rows i != i', x -> r_i(x)^-1 r_i'(x) is a bijection.
//   Normalized: r_1 = e, r_2 = id, r_i(e) = e.  Rows 3..k are normalized orthomorphisms
//   th (th(e)=e, th bijective, x -> x^-1 th(x) bijective), pairwise adjacent:
//   th ~ ph iff x -> th(x)^-1 ph(x) bijective.   k rows  <=>  (k-2)-clique in Orth(G).
//
// Symmetry W (acts on whole difference matrices, hence on cliques):
//   S3 on rows 1,2,3 : S(th) = th^-1 (swap rows 2,3), R(th)(y) = y th(y^-1) (swap rows 1,2);
//   column translation: th_c(x) = th(x c) th(c)^-1 ;  automorphisms: a o th o a^-1.
//   Listing W = { A_a o Tr_c o s : s in S3, c in G, a in Aut(G) }  (6 n |Aut| maps).
//   Every clique K containing some th' is W-equivalent to a clique containing the canonical
//   representative (lex-min over W) of th'.  Hence  omega(Orth) = max over reps th of 1 + omega(N(th)).
//
// Modes:
//   orth count <group>                         : number of normalized orthomorphisms (plain DFS)
//   orth reps  <group> <out.bin>               : canonical representatives (32-byte records: th[0..n-1], stab u32 at 28)
//   orth nbr   <group> <reps.bin> [start end]  : per rep: M = |N(th)|, E = edges inside N(th), T = triangles inside, omega_th
// Env: NTH (threads, default 2, max 2), PERREP=file (per-rep lines), ORDER (phase-2 position order, 0 natural / 1 MRV)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <vector>
#include <array>
#include <algorithm>
#include <atomic>
#include <thread>
#include <mutex>
#include <string>
#include <chrono>
#include <functional>
#include <set>
#include <windows.h>
using namespace std;
typedef uint8_t u8; typedef uint32_t u32; typedef uint64_t u64;

static int n; static u8 mul[32][32], inv_[32]; static int naut; static vector<array<u8,32>> aut, autinv; static u32 FULL;
static void readGroup(const char* fn){
  FILE* f=fopen(fn,"r"); if(!f){ fprintf(stderr,"no %s\n",fn); exit(2);} fscanf(f,"%d",&n);
  for(int a=0;a<n;a++) for(int b=0;b<n;b++){ int v; fscanf(f,"%d",&v); mul[a][b]=v; }
  for(int a=0;a<n;a++) for(int b=0;b<n;b++) if(mul[a][b]==0) inv_[a]=b;
  fscanf(f,"%d",&naut); aut.resize(naut); autinv.resize(naut);
  for(int k=0;k<naut;k++){ for(int x=0;x<n;x++){ int v; fscanf(f,"%d",&v); aut[k][x]=v; } for(int x=0;x<n;x++) autinv[k][aut[k][x]]=x; }
  fclose(f); FULL=(n==32)?0xFFFFFFFFu:((1u<<n)-1);
}
static double now(){ return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count(); }

// ---------- S3 images ----------
static void imgS(const u8* t,u8* o){ for(int x=0;x<n;x++) o[t[x]]=x; }
static void imgR(const u8* t,u8* o){ for(int y=0;y<n;y++) o[y]=mul[y][t[inv_[y]]]; }
// k = 0..5 : id, S, R, SR, RS, SRS  (applied right to left: SR(t) = S(R(t)))
struct S3img{ u8 t[6][32]; bool have[6]; const u8* th;
  void init(const u8* t0){ th=t0; memcpy(t[0],t0,n); have[0]=true; for(int k=1;k<6;k++) have[k]=false; }
  const u8* get(int k){ if(have[k]) return t[k];
    switch(k){ case 1: imgS(th,t[1]); break; case 2: imgR(th,t[2]); break; case 3: imgS(get(2),t[3]); break;
      case 4: imgR(get(1),t[4]); break; case 5: imgS(get(4),t[5]); break; }
    have[k]=true; return t[k]; } };

// is th lex-min in its W-orbit?  stab = #{w in listing : w(th) = th}
static bool canonical(const u8* th,u32& stab){
  S3img S; S.init(th); stab=0;
  for(int k=0;k<6;k++){ const u8* t=S.get(k);
    for(int c=0;c<n;c++){ u8 ic=inv_[t[c]];
      for(int a=0;a<naut;a++){ const u8* A=aut[a].data(); const u8* Ai=autinv[a].data(); int x=1;
        for(;x<n;x++){ u8 y=A[ mul[ t[ mul[Ai[x]][c] ] ][ic] ]; if(y<th[x]) return false; if(y>th[x]) break; }
        if(x==n) stab++; } } }
  return true;
}
// W-image (k,c,a) of t (full), used for orbit checks in tests
static void wimage(const u8* th,int k,int c,int a,u8* o){ S3img S; S.init(th); const u8* t=S.get(k); u8 ic=inv_[t[c]];
  for(int x=0;x<n;x++) o[x]=aut[a][ mul[ t[ mul[autinv[a][x]][c] ] ][ic] ]; }

// ---------- phase 1: enumerate orthomorphisms ----------
struct P1{ u64 nodes=0, leaves=0, reps=0; double sumorb=0; vector<array<u8,32>> out; bool canon; };
static void dfs1(P1& st,u8* th,int x,u32 uV,u32 uD){
  st.nodes++;
  if(x==n){ st.leaves++; if(st.canon){ u32 sb; if(canonical(th,sb)){ st.reps++; st.sumorb+=6.0*n*naut/sb; array<u8,32> r{}; memcpy(r.data(),th,n); memcpy(r.data()+28,&sb,4); st.out.push_back(r);} } return; }
  const u8* lx=mul[inv_[x]];
  for(u32 m=FULL&~uV;m;m&=m-1){ int v=__builtin_ctz(m); int d=lx[v]; if(uD>>d&1) continue; th[x]=v; dfs1(st,th,x+1,uV|1u<<v,uD|1u<<d); }
}
static int NTH(){ int t=getenv("NTH")?atoi(getenv("NTH")):2; return max(1,min(t,2)); }
static void phase1(bool canon,const char* outfn){
  // tasks = (th(1), th(2)) pairs
  vector<pair<int,int>> tasks; for(int v1=1;v1<n;v1++){ int d1=mul[inv_[1]][v1]; if(d1==0) continue; if(n==2){ tasks.push_back({v1,-1}); continue; }
    for(int v2=1;v2<n;v2++){ if(v2==v1) continue; int d2=mul[inv_[2]][v2]; if(d2==0||d2==d1) continue; tasks.push_back({v1,v2}); } }
  if(getenv("TASKSTEP")){ size_t k=atoi(getenv("TASKSTEP")); vector<pair<int,int>> t2; for(size_t i=0;i<tasks.size();i+=k) t2.push_back(tasks[i]); printf("TASKSTEP %zu: %zu of %zu tasks\n",k,t2.size(),tasks.size()); tasks=t2; }
  atomic<size_t> nt{0}; int T=NTH(); vector<P1> st(T); vector<thread> th; double t0=now();
  for(int i=0;i<T;i++) th.emplace_back([&,i]{ st[i].canon=canon; u8 buf[32]={0};
    for(;;){ size_t k=nt++; if(k>=tasks.size()) break; buf[1]=tasks[k].first; buf[2]=tasks[k].second;
      u32 uV=1u|1u<<buf[1]|1u<<buf[2], uD=1u|1u<<mul[inv_[1]][buf[1]]|1u<<mul[inv_[2]][buf[2]]; dfs1(st[i],buf,3,uV,uD); } });
  for(auto& t:th) t.join();
  P1 tot; for(auto& s:st){ tot.nodes+=s.nodes; tot.leaves+=s.leaves; tot.reps+=s.reps; tot.sumorb+=s.sumorb; tot.out.insert(tot.out.end(),s.out.begin(),s.out.end()); }
  sort(tot.out.begin(),tot.out.end(),[](const array<u8,32>& a,const array<u8,32>& b){ return memcmp(a.data(),b.data(),n)<0; });
  printf("phase1 n=%d |Aut|=%d |W|=%d : nodes(depth>=3)=%llu |Orth|=%llu reps=%llu sum_orbit=%.0f  (%.2fs wall)\n",n,naut,6*n*naut,
    (unsigned long long)tot.nodes,(unsigned long long)tot.leaves,(unsigned long long)tot.reps,tot.sumorb,now()-t0);
  if(outfn){ FILE* f=fopen(outfn,"wb"); for(auto& r:tot.out) fwrite(r.data(),1,32,f); fclose(f); }
}


// ---------- phase 1, exact-cover version (P1X=1): items X, V, D ----------
struct XS1{ u32 cand[32], vpos[32], dpos[32]; u32 aX, aV, aD; };
static inline void x1rm(XS1& s,int x,int w){ u32 bx=1u<<x; s.cand[x]&=~(1u<<w); s.vpos[w]&=~bx; s.dpos[mul[inv_[x]][w]]&=~bx; }
static void x1sel(XS1& s,int x0,int v0){ int d0=mul[inv_[x0]][v0];
  for(u32 m=s.cand[x0];m;m&=m-1) x1rm(s,x0,__builtin_ctz(m));
  for(u32 m=s.vpos[v0];m;m&=m-1) x1rm(s,__builtin_ctz(m),v0);
  for(u32 m=s.dpos[d0];m;m&=m-1){ int y=__builtin_ctz(m); x1rm(s,y,mul[y][d0]); }
  s.aX&=~(1u<<x0); s.aV&=~(1u<<v0); s.aD&=~(1u<<d0); }
static void x1init(XS1& s){ memset(&s,0,sizeof s); u32 all=FULL&~1u; s.aX=s.aV=s.aD=all;
  for(int x=1;x<n;x++) for(int v=1;v<n;v++){ int d=mul[inv_[x]][v]; if(d==0) continue; s.cand[x]|=1u<<v; s.vpos[v]|=1u<<x; s.dpos[d]|=1u<<x; } }
// choose branching item: min live options, ties: group order X,V,D then lowest index. returns count; sets opts and decoder
static inline int x1choose(const XS1& s,int& bt,int& bi,u32& opts){ int bc=99; bt=-1; bi=0;
  for(u32 m=s.aX;m;m&=m-1){ int i=__builtin_ctz(m); int c=__builtin_popcount(s.cand[i]); if(c<bc){bc=c;bt=0;bi=i;} }
  for(u32 m=s.aV;m;m&=m-1){ int i=__builtin_ctz(m); int c=__builtin_popcount(s.vpos[i]); if(c<bc){bc=c;bt=1;bi=i;} }
  for(u32 m=s.aD;m;m&=m-1){ int i=__builtin_ctz(m); int c=__builtin_popcount(s.dpos[i]); if(c<bc){bc=c;bt=2;bi=i;} }
  opts= bt==0? s.cand[bi] : bt==1? s.vpos[bi] : s.dpos[bi]; return bc; }
static inline void x1dec(int bt,int bi,int j,int& x,int& v){ if(bt==0){ x=bi; v=j; } else if(bt==1){ x=j; v=bi; } else { x=j; v=mul[j][bi]; } }
static void dfs1x(P1& st,u8* th,const XS1& s){
  st.nodes++;
  if(!s.aX){ st.leaves++; if(st.canon){ u32 sb; if(canonical(th,sb)){ st.reps++; st.sumorb+=6.0*n*naut/sb; array<u8,32> r{}; memcpy(r.data(),th,n); memcpy(r.data()+28,&sb,4); st.out.push_back(r);} } return; }
  int bt,bi; u32 opts; if(x1choose(s,bt,bi,opts)==0) return;
  for(u32 m=opts;m;m&=m-1){ int x,v; x1dec(bt,bi,__builtin_ctz(m),x,v); XS1 s2=s; x1sel(s2,x,v); th[x]=v; dfs1x(st,th,s2); }
}
// expand the search tree to depth K: returns paths (sequence of (x,v)), counts nodes above depth K
struct Path{ u8 k; u8 x[8], v[8]; };
static u64 expandNodes;
static void x1expand(const XS1& s,int K,Path& p,vector<Path>& out){
  if(p.k==K||!s.aX){ out.push_back(p); return; } expandNodes++;
  int bt,bi; u32 opts; if(x1choose(s,bt,bi,opts)==0) return;
  for(u32 m=opts;m;m&=m-1){ int x,v; x1dec(bt,bi,__builtin_ctz(m),x,v); XS1 s2=s; x1sel(s2,x,v); p.x[p.k]=x; p.v[p.k]=v; p.k++; x1expand(s2,K,p,out); p.k--; }
}
static void phase1x(bool canon,const char* outfn){
  int K=getenv("P1K")?atoi(getenv("P1K")):2; XS1 s0; x1init(s0); vector<Path> tasks; Path p; p.k=0; expandNodes=0; x1expand(s0,K,p,tasks);
  if(getenv("TASKSTEP")){ size_t k=atoi(getenv("TASKSTEP")); vector<Path> t2; for(size_t i=0;i<tasks.size();i+=k) t2.push_back(tasks[i]); printf("TASKSTEP %zu: %zu of %zu tasks\n",k,t2.size(),tasks.size()); tasks=t2; }
  // P1DIR=dir : resumable -- every task writes dir/t<k>.bin (its reps) and then dir/t<k>.done (its counts); finished tasks are skipped on restart
  const char* p1dir=getenv("P1DIR");
  atomic<size_t> nt{0}; int T=NTH(); vector<P1> st(T); vector<thread> thr; double t0=now(); mutex pmu; size_t ndoneT=0;
  for(int i=0;i<T;i++) thr.emplace_back([&,i]{ st[i].canon=canon;
    for(;;){ size_t k=nt++; if(k>=tasks.size()) break;
      string base= p1dir? string(p1dir)+"/t"+to_string(k) : string();
      if(p1dir){ FILE* fd=fopen((base+".done").c_str(),"r"); if(fd){ fclose(fd); continue; } }
      P1 loc; loc.canon=canon; P1& S= p1dir? loc : st[i];
      XS1 s=s0; u8 buf[32]={0}; for(int j=0;j<tasks[k].k;j++){ x1sel(s,tasks[k].x[j],tasks[k].v[j]); buf[tasks[k].x[j]]=tasks[k].v[j]; } dfs1x(S,buf,s);
      if(p1dir){ FILE* fb=fopen((base+".bin").c_str(),"wb"); for(auto& r:loc.out) fwrite(r.data(),1,32,fb); fclose(fb);
        FILE* fd=fopen((base+".tmp").c_str(),"w"); fprintf(fd,"%llu %llu %llu %.0f\n",(unsigned long long)loc.nodes,(unsigned long long)loc.leaves,(unsigned long long)loc.reps,loc.sumorb); fclose(fd);
        rename((base+".tmp").c_str(),(base+".done").c_str());
        lock_guard<mutex> lk(pmu); ndoneT++; if(ndoneT%20==0){ fprintf(stderr,"phase1 tasks done this run %zu (task %zu of %zu), %.0fs\n",ndoneT,k,tasks.size(),now()-t0); } } } });
  for(auto& t:thr) t.join();
  P1 tot; for(auto& s:st){ tot.nodes+=s.nodes; tot.leaves+=s.leaves; tot.reps+=s.reps; tot.sumorb+=s.sumorb; tot.out.insert(tot.out.end(),s.out.begin(),s.out.end()); }
  if(p1dir){ tot=P1(); for(size_t k=0;k<tasks.size();k++){ string base=string(p1dir)+"/t"+to_string(k); FILE* fd=fopen((base+".done").c_str(),"r"); if(!fd){ fprintf(stderr,"task %zu missing\n",k); exit(3);}
      unsigned long long a,b,c; double d; if(fscanf(fd,"%llu %llu %llu %lf",&a,&b,&c,&d)!=4){ fprintf(stderr,"bad %zu\n",k); exit(3);} fclose(fd); tot.nodes+=a; tot.leaves+=b; tot.reps+=c; tot.sumorb+=d;
      FILE* fb=fopen((base+".bin").c_str(),"rb"); array<u8,32> r; while(fread(r.data(),1,32,fb)==32) tot.out.push_back(r); fclose(fb); }
    if(tot.out.size()!=tot.reps){ fprintf(stderr,"rep count mismatch\n"); exit(3);} }
  sort(tot.out.begin(),tot.out.end(),[](const array<u8,32>& a,const array<u8,32>& b){ return memcmp(a.data(),b.data(),n)<0; });
  printf("phase1x n=%d |Aut|=%d |W|=%d K=%d tasks=%zu : nodes(top)=%llu nodes(subtrees)=%llu |Orth|=%llu reps=%llu sum_orbit=%.0f  (%.2fs wall)\n",n,naut,6*n*naut,K,tasks.size(),
    (unsigned long long)expandNodes,(unsigned long long)tot.nodes,(unsigned long long)tot.leaves,(unsigned long long)tot.reps,tot.sumorb,now()-t0);
  if(outfn){ FILE* f=fopen(outfn,"wb"); for(auto& r:tot.out) fwrite(r.data(),1,32,f); fclose(f); }
}

// ---------- phase 2: neighbourhood of a rep ----------
static int ORDER=0;
struct P2{ u64 nodes=0; vector<array<u8,32>> L; };
static void dfs2(P2& st,const u8* th,u8* ph,int x,u32 uV,u32 uD,u32 uT){
  st.nodes++;
  if(x==n){ array<u8,32> r{}; memcpy(r.data(),ph,n); st.L.push_back(r); return; }
  const u8* lx=mul[inv_[x]]; const u8* tx=mul[inv_[th[x]]];
  for(u32 m=FULL&~uV;m;m&=m-1){ int v=__builtin_ctz(m); int d=lx[v], t=tx[v]; if((uD>>d&1)|(uT>>t&1)) continue; ph[x]=v; dfs2(st,th,ph,x+1,uV|1u<<v,uD|1u<<d,uT|1u<<t); }
}
// MRV version: choose unassigned position with fewest candidates
static void dfs2m(P2& st,const u8* th,u8* ph,u32 rem,u32 uV,u32 uD,u32 uT){
  st.nodes++;
  if(!rem){ array<u8,32> r{}; memcpy(r.data(),ph,n); st.L.push_back(r); return; }
  int bx=-1,bc=99; u32 bm=0;
  for(u32 r=rem;r;r&=r-1){ int x=__builtin_ctz(r); const u8* lx=mul[inv_[x]]; const u8* tx=mul[inv_[th[x]]]; u32 cm=0;
    for(u32 m=FULL&~uV;m;m&=m-1){ int v=__builtin_ctz(m); if(!((uD>>lx[v]&1)|(uT>>tx[v]&1))) cm|=1u<<v; }
    int c=__builtin_popcount(cm); if(c<bc){ bc=c; bx=x; bm=cm; if(c==0) return; } }
  const u8* lx=mul[inv_[bx]]; const u8* tx=mul[inv_[th[bx]]];
  for(u32 m=bm;m;m&=m-1){ int v=__builtin_ctz(m); ph[bx]=v; dfs2m(st,th,ph,rem&~(1u<<bx),uV|1u<<v,uD|1u<<lx[v],uT|1u<<tx[v]); }
}

// exact-cover version (ORDER=2): items = positions x, values v, differences d = x^-1 v, t = th(x)^-1 v (all != e);
// state keeps, for every item, the bitmask of its live options; branch on the live item with the fewest options.
struct XS{ u32 cand[32], vpos[32], dpos[32], tpos[32]; u32 aX, aV, aD, aT; };
static inline void xrm(XS& s,const u8* th,int x,int w){ u32 bx=1u<<x; s.cand[x]&=~(1u<<w); s.vpos[w]&=~bx; s.dpos[mul[inv_[x]][w]]&=~bx; s.tpos[mul[inv_[th[x]]][w]]&=~bx; }
static void xsel(XS& s,const u8* th,int x0,int v0){
  int d0=mul[inv_[x0]][v0], t0=mul[inv_[th[x0]]][v0];
  for(u32 m=s.cand[x0];m;m&=m-1) xrm(s,th,x0,__builtin_ctz(m));
  for(u32 m=s.vpos[v0];m;m&=m-1) xrm(s,th,__builtin_ctz(m),v0);
  for(u32 m=s.dpos[d0];m;m&=m-1){ int y=__builtin_ctz(m); xrm(s,th,y,mul[y][d0]); }
  for(u32 m=s.tpos[t0];m;m&=m-1){ int y=__builtin_ctz(m); xrm(s,th,y,mul[th[y]][t0]); }
  s.aX&=~(1u<<x0); s.aV&=~(1u<<v0); s.aD&=~(1u<<d0); s.aT&=~(1u<<t0);
}
static u64 DEPTHH[40]; static int TIEORD[4]={0,1,2,3}; static int TIELE=0;
static void dfs2x(P2& st,const u8* th,u8* ph,const XS& s){
  st.nodes++; DEPTHH[n-1-__builtin_popcount(s.aX)]++;
  if(!s.aX){ array<u8,32> r{}; memcpy(r.data(),ph,n); st.L.push_back(r); return; }
  int bt=-1,bi=0,bc=99;
  for(int gi=0;gi<4;gi++){ int g=TIEORD[gi]; u32 am= g==0?s.aX: g==1?s.aV: g==2?s.aD: s.aT; const u32* arr= g==0?s.cand: g==1?s.vpos: g==2?s.dpos: s.tpos;
    for(u32 m=am;m;m&=m-1){ int i=__builtin_ctz(m); int c=__builtin_popcount(arr[i]); if(c<bc||(TIELE&&c==bc)){bc=c;bt=g;bi=i;} } }
  if(bc==0) return;
  u32 opts= bt==0? s.cand[bi] : bt==1? s.vpos[bi] : bt==2? s.dpos[bi] : s.tpos[bi];
  for(u32 m=opts;m;m&=m-1){ int j=__builtin_ctz(m); int x,v;
    if(bt==0){ x=bi; v=j; } else if(bt==1){ x=j; v=bi; } else if(bt==2){ x=j; v=mul[j][bi]; } else { x=j; v=mul[th[j]][bi]; }
    XS s2=s; xsel(s2,th,x,v); ph[x]=v; dfs2x(st,th,ph,s2); }
}
static void dfs2xStart(P2& st,const u8* th,u8* ph){
  XS s; memset(&s,0,sizeof s); u32 all=FULL&~1u; s.aX=s.aV=s.aD=s.aT=all;
  for(int x=1;x<n;x++) for(int v=1;v<n;v++){ int d=mul[inv_[x]][v], t=mul[inv_[th[x]]][v]; if(d==0||t==0) continue;
    s.cand[x]|=1u<<v; s.vpos[v]|=1u<<x; s.dpos[d]|=1u<<x; s.tpos[t]|=1u<<x; }
  dfs2x(st,th,ph,s);
}
static inline bool adjacent(const u8* a,const u8* b){ u32 s=1; // x=0 gives e
  for(int x=1;x<n;x++){ u32 bit=1u<<mul[inv_[a[x]]][b[x]]; if(s&bit) return false; s|=bit; } return true; }
static thread_local int maxcl;
static void bk(vector<int>& R,vector<int> P,const vector<vector<int>>& adj){
  if((int)R.size()>maxcl) maxcl=R.size();
  for(size_t i=0;i<P.size();i++){ if((int)(R.size()+P.size()-i)<=maxcl) return; vector<int> P2;
    for(size_t j=i+1;j<P.size();j++) if(binary_search(adj[P[i]].begin(),adj[P[i]].end(),P[j])) P2.push_back(P[j]);
    R.push_back(P[i]); bk(R,P2,adj); R.pop_back(); } }
struct RepRes{ u64 nodes; u32 M; u64 E, T; int om; };
static RepRes doRep(const u8* th){
  P2 st; u8 ph[32]={0};
  if(ORDER==2) dfs2xStart(st,th,ph); else if(ORDER==1) dfs2m(st,th,ph,(FULL&~1u),1u,1u,1u); else dfs2(st,th,ph,1,1u,1u,1u);
  RepRes r; r.nodes=st.nodes; r.M=st.L.size(); r.E=0; r.T=0;
  vector<vector<int>> adj(r.M);
  for(u32 i=0;i<r.M;i++) for(u32 j=i+1;j<r.M;j++) if(adjacent(st.L[i].data(),st.L[j].data())){ adj[i].push_back(j); adj[j].push_back(i); r.E++; }
  for(u32 i=0;i<r.M;i++) for(int j:adj[i]) if((u32)j>i) for(int k:adj[j]) if(k>j && binary_search(adj[i].begin(),adj[i].end(),k)) r.T++;
  int cl=r.M?1:0;
  if(r.E){ vector<int> P; for(u32 i=0;i<r.M;i++) if(!adj[i].empty()) P.push_back(i); maxcl=0; vector<int> R; bk(R,P,adj); cl=max(cl,maxcl); }
  r.om=1+cl; return r;
}
static void phase2(const char* repfn,size_t st,size_t en){
  FILE* f=fopen(repfn,"rb"); fseek(f,0,SEEK_END); size_t N=ftell(f)/32; fseek(f,0,SEEK_SET); vector<array<u8,32>> reps(N); fread(reps.data(),32,N,f); fclose(f);
  en=min(en,N); if(st>en) st=en;
  FILE* pr=getenv("PERREP")?fopen(getenv("PERREP"),"w"):nullptr; mutex mu;
  vector<RepRes> res(en-st); atomic<size_t> nt{st}; int T=NTH(); vector<thread> th; double t0=now();
  for(int i=0;i<T;i++) th.emplace_back([&]{ for(;;){ size_t k=nt++; if(k>=en) break;
      // bk uses a global; serialize clique part cheaply by thread-local copy
      RepRes r; { r=doRep(reps[k].data()); } res[k-st]=r; } });
  for(auto& t:th) t.join();
  double sumE=0,sumT=0; u64 nodes=0,Mmax=0,Msum=0; int om=0; int hist[40]={0};
  for(size_t k=st;k<en;k++){ RepRes& r=res[k-st]; u32 sb; memcpy(&sb,reps[k].data()+28,4); double orb=6.0*n*naut/sb;
    sumE+=orb*r.M; sumT+=orb*r.E; nodes+=r.nodes; Mmax=max<u64>(Mmax,r.M); Msum+=r.M; om=max(om,r.om); hist[r.om]++;
    if(pr) fprintf(pr,"%zu %u %u %llu %llu %d %llu\n",k,sb,r.M,(unsigned long long)r.E,(unsigned long long)r.T,r.om,(unsigned long long)r.nodes); }
  if(pr) fclose(pr);
  printf("phase2 reps [%zu,%zu): nodes=%llu Msum=%llu Mmax=%llu  |E(Orth)|=%.0f (if full range) #triangles=%.0f  omega=%d  hist:",st,en,
    (unsigned long long)nodes,(unsigned long long)Msum,(unsigned long long)Mmax,sumE/2,sumT/3,om);
  for(int i=0;i<40;i++) if(hist[i]) printf(" %d:%d",i,hist[i]); printf("  (%.2fs wall)\n",now()-t0);
  if(getenv("DEPTHH")){ for(int i=0;i<n;i++) printf("%d:%llu ",i,(unsigned long long)DEPTHH[i]); printf("\n"); }
}

int main(int argc,char** argv){
  SetPriorityClass(GetCurrentProcess(),IDLE_PRIORITY_CLASS);
  if(argc<3){ fprintf(stderr,"usage: orth count|reps|nbr|orbit <group> ...\n"); return 1; }
  string mode=argv[1]; readGroup(argv[2]); ORDER=getenv("ORDER")?atoi(getenv("ORDER")):0; if(getenv("TIE")){ const char* t=getenv("TIE"); for(int i=0;i<4;i++) TIEORD[i]=t[i]-'0'; } TIELE=getenv("TIELE")?1:0;
  bool P1X=!getenv("P1OLD");
  if(mode=="count"){ if(P1X) phase1x(false,nullptr); else phase1(false,nullptr); }
  else if(mode=="reps"){ if(P1X) phase1x(true,argc>3?argv[3]:nullptr); else phase1(true,argc>3?argv[3]:nullptr); }
  else if(mode=="nbr") phase2(argv[3],argc>4?atoll(argv[4]):0,argc>5?atoll(argv[5]):(size_t)-1);
  else if(mode=="sample"){ // random orthomorphisms (randomized DFS, first leaf; biased) -> reps-format file, stab field = 0
    int K=atoi(argv[3]); unsigned seed=atoi(argv[4]); const char* fo=argv[5]; srand(seed); FILE* f=fopen(fo,"wb");
    for(int s=0;s<K;s++){ u8 buf[32]={0}; bool got=false;
      function<void(int,u32,u32)> rec=[&](int x,u32 uV,u32 uD){ if(got) return; if(x==n){ got=true; return; } int vs[32],m=0; for(int v=0;v<n;v++) vs[m++]=v;
        for(int i=m-1;i>0;i--){ int j=rand()%(i+1); swap(vs[i],vs[j]); }
        for(int i=0;i<m&&!got;i++){ int v=vs[i]; if(uV>>v&1) continue; int d=mul[inv_[x]][v]; if(uD>>d&1) continue; buf[x]=v; rec(x+1,uV|1u<<v,uD|1u<<d);} };
      rec(1,1,1); array<u8,32> r{}; memcpy(r.data(),buf,n); u32 one=6*n*naut; memcpy(r.data()+28,&one,4); fwrite(r.data(),1,32,f); }
    fclose(f); }
  else if(mode=="orbitcheck"){ // brute: all orthomorphisms, BFS orbits under generators S,R,Tr_c,A_a ; check each orbit has exactly one canonical element and |orbit| = |W|/stab
    P1 s; s.canon=false; vector<array<u8,32>> all; { u8 buf[32]={0};
      function<void(int,u32,u32)> rec=[&](int x,u32 uV,u32 uD){ if(x==n){ array<u8,32> r{}; memcpy(r.data(),buf,n); all.push_back(r); return; }
        for(int v=0;v<n;v++){ if(uV>>v&1) continue; int d=mul[inv_[x]][v]; if(uD>>d&1) continue; buf[x]=v; rec(x+1,uV|1u<<v,uD|1u<<d);} }; rec(1,1,1); }
    sort(all.begin(),all.end()); size_t N=all.size(); vector<int> comp(N,-1); int nc=0; bool ok=true; size_t canonCount=0;
    auto find=[&](const u8* t){ array<u8,32> r{}; memcpy(r.data(),t,n); auto it=lower_bound(all.begin(),all.end(),r); if(it==all.end()||*it!=r) return (long)-1; return (long)(it-all.begin()); };
    for(size_t i=0;i<N;i++) if(comp[i]<0){ vector<size_t> q{i}; comp[i]=nc; size_t ncan=0; u32 sbc=0;
      for(size_t h=0;h<q.size();h++){ const u8* t=all[q[h]].data(); u8 o[32];
        // generators
        vector<array<u8,32>> gs; array<u8,32> g{}; imgS(t,g.data()); gs.push_back(g); imgR(t,g.data()); gs.push_back(g);
        for(int c=0;c<n;c++){ wimage(t,0,c,0,g.data()); gs.push_back(g);} for(int a=0;a<naut;a++){ wimage(t,0,0,a,g.data()); gs.push_back(g);}
        for(auto& gg:gs){ long j=find(gg.data()); if(j<0){ ok=false; printf("image not orthomorphism!\n"); continue; } if(comp[j]<0){ comp[j]=nc; q.push_back(j);} }
        u32 sb; if(canonical(t,sb)){ ncan++; sbc=sb; } }
      if(ncan!=1){ ok=false; printf("orbit %d has %zu canonical\n",nc,ncan); }
      else if((double)6*n*naut/sbc!=(double)q.size()){ ok=false; printf("orbit %d size %zu vs |W|/stab %.2f\n",nc,q.size(),6.0*n*naut/sbc); }
      // listing = group: the listed images of one element cover the whole orbit
      { set<array<u8,32>> im; const u8* t0=all[q[0]].data(); for(int k=0;k<6;k++) for(int c=0;c<n;c++) for(int a=0;a<naut;a++){ array<u8,32> o{}; wimage(t0,k,c,a,o.data()); im.insert(o); }
        if(im.size()!=q.size()){ ok=false; printf("orbit %d: listing images %zu vs orbit %zu\n",nc,im.size(),q.size()); } }
      canonCount+=ncan; nc++; }
    printf("orbitcheck n=%d |Orth|=%zu orbits=%d canonical=%zu %s\n",n,N,nc,canonCount,ok?"OK":"FAIL");
  }
  return 0;
}
