// dprod.cpp -- production search: does (e, id, th) extend to a COMPLETE normalized (G,n,1)-difference matrix (n rows)?
// Method = "exact cover of the cells of a column" (notes/d20.md sec.4; cellcover.cpp), rewritten
// independently with a compact state. With STOPAT=1 the branching rule is that of cellcover.exe HEUR=0, so node counts
// and solution counts agree with it line by line; STOPAT=0 (default of 'run') visits fewer nodes, solution counts are the same.
//
// Fact: in a normalized n-row difference matrix (row0 = e, row1 = id, rows >= 2 fix e), for every column x != e
// the n entries are pairwise distinct, hence every cell (x,v) lies on exactly one row. So with rows r_0..r_{k-1}
// fixed, take the first cell (x0,v0) not on any of them: the complete matrix contains exactly one more row ph with
// ph(x0) = v0. Enumerate all such ph (orthogonal to all current rows) and recurse. No ph => no completion.
//
// modes:
//   dprod list   <group> <reps.bin> <i0> <i1> <step>          per-class lines on stdout (same format as cellcover refute)
//   dprod run    <group> <reps.bin> <outdir> <part> <nparts>   resumable production run (class i with i mod nparts = part)
//   dprod column <group> <reps.bin> <class> <x0>             control: all rows through the free cells of column x0 (= |N(th)|)
//   dprod status <outdir>                                     progress / final summary from the logs
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cstdint>
#include <cstddef>
#include <vector>
#include <string>
#include <array>
#include <chrono>
#include <ctime>
#include <windows.h>
using namespace std;
typedef uint8_t u8; typedef uint32_t u32; typedef uint64_t u64;
static const int NMAX=20, MAXF=20;
static int n; static u8 mul[NMAX][NMAX], inv_[NMAX];
static void readGroup(const char* fn){ FILE* f=fopen(fn,"r"); if(!f){ fprintf(stderr,"no %s\n",fn); exit(2);} if(fscanf(f,"%d",&n)!=1||n>NMAX||n<2) { fprintf(stderr,"bad group\n"); exit(2);}
  for(int a=0;a<n;a++) for(int b=0;b<n;b++){ int v; if(fscanf(f,"%d",&v)!=1) exit(2); mul[a][b]=(u8)v; }
  for(int a=0;a<n;a++){ int c=0; for(int b=0;b<n;b++) if(mul[a][b]==0){ inv_[a]=(u8)b; c++; } if(c!=1||mul[0][a]!=a||mul[a][0]!=a){ fprintf(stderr,"group table: identity must be 0\n"); exit(2);} }
  fclose(f); }
static double now(){ return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count(); }

struct Rows{ int k; u8 r[MAXF][NMAX]; u8 lab[MAXF][NMAX][NMAX]; };          // lab[f][x][v] = r_f(x)^-1 v
static void setLab(Rows& R,int f){ for(int x=0;x<n;x++) for(int v=0;v<n;v++) R.lab[f][x][v]=mul[inv_[R.r[f][x]]][v]; }
// state: only the first k families of pos are live; copies use the prefix
struct St{ u32 aX; u32 aL[MAXF]; u32 cand[NMAX]; u32 pos[MAXF][NMAX]; };
static inline size_t stSize(int k){ return offsetof(St,pos)+(size_t)k*NMAX*sizeof(u32); }
static inline void rm(const Rows& R,St& s,int x,int w){ s.cand[x]&=~(1u<<w); u32 bx=~(1u<<x); for(int f=0;f<R.k;f++) s.pos[f][R.lab[f][x][w]]&=bx; }
static void sel(const Rows& R,St& s,int x0,int v0){
  for(u32 m=s.cand[x0];m;m&=m-1) rm(R,s,x0,__builtin_ctz(m));
  for(int f=0;f<R.k;f++){ int L=R.lab[f][x0][v0]; for(u32 m=s.pos[f][L];m;m&=m-1){ int y=__builtin_ctz(m); rm(R,s,y,mul[R.r[f][y]][L]); } s.aL[f]&=~(1u<<L); }
  s.aX&=~(1u<<x0); }
static void init(const Rows& R,St& s){ memset(&s,0,sizeof s); u32 all=((n==32?0u:(1u<<n))-1u)&~1u; s.aX=all; for(int f=0;f<R.k;f++) s.aL[f]=all;
  for(int x=1;x<n;x++) for(int v=0;v<n;v++){ bool ok=true; for(int f=0;f<R.k;f++) if(R.lab[f][x][v]==0){ ok=false; break; } if(!ok) continue;
    s.cand[x]|=1u<<v; for(int f=0;f<R.k;f++) s.pos[f][R.lab[f][x][v]]|=1u<<x; } }
static u64 NODES; static int STOPAT=1;   // branching rule: 1 = same as cellcover HEUR=0; 0 = stop the scan only at an item with no option (fewer nodes)
typedef array<u8,NMAX> Row;
static void dfs(const Rows& R,const St& s,u8* ph,vector<Row>& out){
  NODES++;
  if(!s.aX){ Row q; memcpy(q.data(),ph,NMAX); out.push_back(q); return; }
  int bc=99,bt=-1,bi=0; const int k=R.k;
  for(u32 m=s.aX;m;m&=m-1){ int i=__builtin_ctz(m); int c=__builtin_popcount(s.cand[i]); if(c<bc){ bc=c; bt=-1; bi=i; if(c<=STOPAT) goto done; } }
  for(int f=0;f<k;f++) for(u32 m=s.aL[f];m;m&=m-1){ int i=__builtin_ctz(m); int c=__builtin_popcount(s.pos[f][i]); if(c<bc){ bc=c; bt=f; bi=i; if(c<=STOPAT) goto done; } }
  done:
  if(bc==0) return;
  { St s2; const size_t sz=stSize(k);
    if(bt<0){ for(u32 m=s.cand[bi];m;m&=m-1){ int v=__builtin_ctz(m); memcpy(&s2,&s,sz); sel(R,s2,bi,v); ph[bi]=(u8)v; dfs(R,s2,ph,out); } }
    else { for(u32 m=s.pos[bt][bi];m;m&=m-1){ int x=__builtin_ctz(m); int v=mul[R.r[bt][x]][bi]; memcpy(&s2,&s,sz); sel(R,s2,x,v); ph[x]=(u8)v; dfs(R,s2,ph,out); } } }
}
static u64 LVLN[MAXF+2], LVLS[MAXF+2]; static int MAXDEPTH; static Rows BEST; static bool HAVECOMPLETE;
// independent check of a full set of rows: every pair of rows has all differences distinct
static bool verifyRows(const Rows& R){ for(int i=0;i<R.k;i++) for(int j=i+1;j<R.k;j++){ u32 seen=0; for(int x=0;x<n;x++) seen|=1u<<mul[inv_[R.r[i][x]]][R.r[j][x]]; if(__builtin_popcount(seen)!=n) return false; } return true; }
// first cell (x,v), x != e, not on any current row. false = that cell has no option at all (no completion).
static bool chooseCell(const Rows& R,const St& s0,int& bx,int& bv){
  for(int x=1;x<n;x++){ u32 used=0; for(int f=0;f<R.k;f++) used|=1u<<R.r[f][x];
    for(int v=0;v<n;v++){ if(used>>v&1) continue; if(!(s0.cand[x]>>v&1)) return false; bx=x; bv=v; return true; } }
  return false; }
// true if a complete set (n rows) is found below; stops at the first one
static bool extend(Rows& R){
  if(R.k>MAXDEPTH){ MAXDEPTH=R.k; }
  if(R.k>=n){ if(!verifyRows(R)){ fprintf(stderr,"INTERNAL ERROR: complete set fails verification\n"); exit(3); } BEST=R; HAVECOMPLETE=true; return true; }
  St s0; init(R,s0); int x0,v0; if(!chooseCell(R,s0,x0,v0)) return false;
  St s; memcpy(&s,&s0,sizeof s); sel(R,s,x0,v0); vector<Row> sols; u8 ph[NMAX]={0}; ph[x0]=(u8)v0; u64 n0=NODES;
  dfs(R,s,ph,sols);
  LVLN[R.k]+=NODES-n0; LVLS[R.k]+=sols.size();
  int f=R.k;
  for(auto& p:sols){ memcpy(R.r[f],p.data(),NMAX); R.r[f][0]=0; setLab(R,f); R.k=f+1; bool ok=extend(R); R.k=f; if(ok) return true; }
  return false; }
struct Res{ bool complete; u64 nodes; int maxrows; };
static Res doClass(const u8* rec){
  static Rows R; R.k=3; for(int x=0;x<n;x++){ R.r[0][x]=0; R.r[1][x]=(u8)x; R.r[2][x]=rec[x]; } for(int q=0;q<3;q++) setLab(R,q);
  // sanity of the input: th(e) = e and (e, id, th) is a 3-row difference matrix
  if(rec[0]!=0||!verifyRows(R)){ fprintf(stderr,"INPUT ERROR: representative is not a normalized orthomorphism\n"); exit(3); }
  NODES=0; MAXDEPTH=0; HAVECOMPLETE=false; memset(LVLN,0,sizeof LVLN); memset(LVLS,0,sizeof LVLS);
  bool ok=extend(R); return Res{ok,NODES,MAXDEPTH}; }
static bool readRec(FILE* f,long long i,u8* rec){ if(_fseeki64(f,i*32,SEEK_SET)) return false; return fread(rec,1,32,f)==32; }
static bool exists(const string& p){ return GetFileAttributesA(p.c_str())!=INVALID_FILE_ATTRIBUTES; }

// log line, one per class:  C <class> <S4> <S5> <maxrows> <nodes> <complete 0/1> ok      (LF only)
struct Line{ long long i; unsigned long long s4,s5,nd; int mr,c; };
static bool parseLine(const char* b,Line& L){ char e[8]={0}; int used=0;
  if(b[0]!='C'||sscanf(b,"C %lld %llu %llu %d %llu %d %3s%n",&L.i,&L.s4,&L.s5,&L.mr,&L.nd,&L.c,e,&used)!=7) return false;
  return strcmp(e,"ok")==0&&b[used]=='\n'; }
static int runMode(int argc,char** argv){
  if(argc<7){ fprintf(stderr,"usage: dprod run group reps outdir part nparts\n"); return 2; }
  string out=argv[4]; int part=atoi(argv[5]), nparts=atoi(argv[6]); if(nparts<1||part<0||part>=nparts) return 2;
  string P=to_string(part), logfn=out+"/part"+P+".log", extfn=out+"/ext"+P+".txt", foundfn=out+"/COMPLETE"+P+".txt", stopfn=out+"/STOP", errfn=out+"/err"+P+".txt", lockfn=out+"/part"+P+".lock";
  // one process per part: exclusive lock file, vanishes when the process ends for whatever reason
  HANDLE lk=CreateFileA(lockfn.c_str(),GENERIC_WRITE,0,0,CREATE_ALWAYS,FILE_FLAG_DELETE_ON_CLOSE,0); if(lk==INVALID_HANDLE_VALUE){ fprintf(stderr,"part %d is already running (or outdir missing)\n",part); return 4; }
  if(!freopen(errfn.c_str(),"a",stderr)) return 2; setvbuf(stderr,nullptr,_IONBF,0);
  readGroup(argv[2]); FILE* f=fopen(argv[3],"rb"); if(!f){ fprintf(stderr,"no reps\n"); return 2; }
  _fseeki64(f,0,SEEK_END); long long nrep=_ftelli64(f)/32; vector<char> done(nrep,0); long long ndone=0; bool haveHeader=false, needNL=false; char buf[512];
  if(FILE* g=fopen(logfn.c_str(),"rb")){ while(fgets(buf,sizeof buf,g)){ size_t l=strlen(buf); needNL=!(l&&buf[l-1]=='\n'); long long a; int p,q; Line L;
      if(sscanf(buf,"# nrep=%lld part=%d nparts=%d",&a,&p,&q)==3){ haveHeader=true; if(a!=nrep||p!=part||q!=nparts){ fprintf(stderr,"log was made with other parameters; refusing\n"); return 2; } }
      if(parseLine(buf,L)&&L.i>=0&&L.i<nrep&&L.i%nparts==part&&!done[L.i]){ done[L.i]=1; ndone++; } }
    fclose(g); }
  FILE* lg=fopen(logfn.c_str(),"ab"); if(!lg){ fprintf(stderr,"cannot open log\n"); return 2; }
  if(needNL) fputc('\n',lg);
  if(!haveHeader) fprintf(lg,"# nrep=%lld part=%d nparts=%d n=%d\n",nrep,part,nparts,n);
  fprintf(lg,"# start pid=%lu done_before=%lld stopat=%d time=%lld\n",(unsigned long)GetCurrentProcessId(),ndone,STOPAT,(long long)time(nullptr)); fflush(lg);
  for(long long i=part;i<nrep;i+=nparts){ if(done[i]) continue;
    if(exists(stopfn)){ fprintf(lg,"# stopped by STOP file\n"); fclose(lg); return 0; }
    u8 rec[32]; if(!readRec(f,i,rec)){ fprintf(stderr,"read error\n"); return 2; }
    Res r=doClass(rec);
    if(r.maxrows>=5||r.complete){ FILE* e=fopen(extfn.c_str(),"ab"); if(!e){ fprintf(stderr,"cannot open ext\n"); return 2; }
      fprintf(e,"%lld %s nodes=%llu maxrows=%d S:",i,r.complete?"COMPLETE":"refuted",(unsigned long long)r.nodes,r.maxrows);
      for(int k=3;k<n;k++){ if(!LVLS[k]&&!LVLN[k]) break; fprintf(e," row%d=%llu(N=%llu)",k+1,(unsigned long long)LVLS[k],(unsigned long long)LVLN[k]); } fprintf(e,"\n"); fclose(e); }
    if(r.complete){ FILE* e=fopen(foundfn.c_str(),"ab"); if(!e){ fprintf(stderr,"cannot open COMPLETE\n"); return 2; }
      fprintf(e,"class %lld: complete set of %d rows (verified pairwise)\n",i,n); for(int a=0;a<n;a++){ for(int x=0;x<n;x++) fprintf(e,"%d ",BEST.r[a][x]); fprintf(e,"\n"); } fclose(e); }
    if(fprintf(lg,"C %lld %llu %llu %d %llu %d ok\n",i,(unsigned long long)LVLS[3],(unsigned long long)LVLS[4],r.maxrows,(unsigned long long)r.nodes,r.complete?1:0)<0||fflush(lg)!=0){ fprintf(stderr,"log write failed (disk full?)\n"); return 2; } }
  fprintf(lg,"# part finished\n"); fclose(lg); return 0; }

static int statusMode(int argc,char** argv){
  if(argc<3) return 2; string out=argv[2]; long long nrep=-1,tot=0,dup=0,bad=0,ext=0,comp=0; int nparts=1,maxr=0; vector<char> done; u64 S4=0,S5=0,nodes=0; long long h[NMAX+1]={0}; char buf[512]; string per;
  for(int p=0;p<nparts;p++){ FILE* g=fopen((out+"/part"+to_string(p)+".log").c_str(),"rb"); if(!g){ if(p==0){ fprintf(stderr,"no part0.log\n"); return 2; } per+=" -"; continue; } long long cnt=0;
    while(fgets(buf,sizeof buf,g)){ long long a; int pp,q; Line L;
      if(sscanf(buf,"# nrep=%lld part=%d nparts=%d",&a,&pp,&q)==3){ if(nrep<0){ nrep=a; nparts=q; done.assign(nrep,0); } if(a!=nrep||q!=nparts||pp!=p){ fprintf(stderr,"inconsistent headers\n"); return 2; } continue; }
      if(buf[0]=='#'||buf[0]=='\n') continue;
      if(nrep<0||!parseLine(buf,L)||L.i<0||L.i>=nrep||L.i%nparts!=p){ bad++; continue; }
      if(done[L.i]){ dup++; continue; } done[L.i]=1; cnt++; S4+=L.s4; S5+=L.s5; nodes+=L.nd; if(L.mr>=5) ext++; comp+=L.c; if(L.mr>maxr) maxr=L.mr; if(L.mr>=0&&L.mr<=NMAX) h[L.mr]++; }
    fclose(g); tot+=cnt; per+=" "+to_string(cnt); }
  if(nrep<0) return 2;
  printf("classes %lld / %lld (%.4f%%)  per part:%s\n",tot,nrep,100.0*tot/nrep,per.c_str());
  printf("row4=%llu row5=%llu maxrows=%d (hist",(unsigned long long)S4,(unsigned long long)S5,maxr); for(int i=0;i<=NMAX;i++) if(h[i]) printf(" %d:%lld",i,h[i]);
  printf(")  classes with >=5 rows=%lld  complete=%lld  nodes=%.4e (%.3e/class)  dup=%lld unreadable=%lld\n",ext,comp,(double)nodes,tot?(double)nodes/tot:0.0,dup,bad);
  if(tot==nrep) printf("ALL CLASSES DONE: %s\n",comp?"a complete set was found (see COMPLETE*.txt)":"no class extends to a complete set (contradiction in every class)");
  return 0; }

// control: for class i, sum over ALL uncovered cells (x0,v) of one column of the number of rows through it = |N(th)| (orth.exe's M)
static int columnMode(int argc,char** argv){
  if(argc<6) return 2; readGroup(argv[2]); FILE* f=fopen(argv[3],"rb"); if(!f) return 2; long long i=atoll(argv[4]); int x0=atoi(argv[5]); u8 rec[32]; if(!readRec(f,i,rec)) return 2;
  static Rows R; R.k=3; for(int x=0;x<n;x++){ R.r[0][x]=0; R.r[1][x]=(u8)x; R.r[2][x]=rec[x]; } for(int q=0;q<3;q++) setLab(R,q); St s0; init(R,s0); NODES=0; size_t M=0;
  for(u32 m=s0.cand[x0];m;m&=m-1){ int v=__builtin_ctz(m); St s; memcpy(&s,&s0,sizeof s); sel(R,s,x0,v); vector<Row> o; u8 ph[NMAX]={0}; ph[x0]=(u8)v; dfs(R,s,ph,o); M+=o.size(); }
  printf("class %lld column %d: M=%zu nodes=%llu\n",i,x0,M,(unsigned long long)NODES); return 0; }

int main(int argc,char** argv){
  SetPriorityClass(GetCurrentProcess(),IDLE_PRIORITY_CLASS);
  if(argc<2){ fprintf(stderr,"usage: dprod list|run|status ...\n"); return 2; }
  string mode=argv[1]; STOPAT= mode=="run"?0:1; if(getenv("STOPAT")) STOPAT=atoi(getenv("STOPAT"))?1:0;
  if(mode=="column") return columnMode(argc,argv);
  if(mode=="run") return runMode(argc,argv);
  if(mode=="status") return statusMode(argc,argv);
  if(mode!="list"||argc<7){ fprintf(stderr,"usage\n"); return 2; }
  readGroup(argv[2]); FILE* f=fopen(argv[3],"rb"); if(!f) return 2; long long i0=atoll(argv[4]), i1=atoll(argv[5]), step=atoll(argv[6]);
  _fseeki64(f,0,SEEK_END); long long nrep=_ftelli64(f)/32; if(i1>nrep) i1=nrep;
  double t0=now(); u64 totN=0; long long cnt=0,nfound=0; int maxd=0;
  for(long long i=i0;i<i1;i+=step){ u8 rec[32]; if(!readRec(f,i,rec)) break; Res r=doClass(rec);
    printf("%lld %s nodes=%llu maxrows=%d row4: N=%llu S=%llu row5: N=%llu S=%llu row6: S=%llu found=%llu\n",i,r.complete?"COMPLETE":"refuted",(unsigned long long)r.nodes,r.maxrows,
      (unsigned long long)LVLN[3],(unsigned long long)LVLS[3],(unsigned long long)LVLN[4],(unsigned long long)LVLS[4],(unsigned long long)LVLS[5],(unsigned long long)(r.complete?1:0));
    totN+=r.nodes; if(r.complete) nfound++; if(r.maxrows>maxd) maxd=r.maxrows; cnt++; fflush(stdout); }
  printf("# list: reps=%lld totalNodes=%llu mean=%.0f complete=%lld maxrows=%d time=%.1fs (%.2e nodes/s)\n",cnt,(unsigned long long)totN,cnt?(double)totN/cnt:0.0,nfound,maxd,now()-t0,totN/(now()-t0+1e-9));
  return 0; }
