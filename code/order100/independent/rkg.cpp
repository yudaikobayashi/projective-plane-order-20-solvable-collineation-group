// rkg.cpp — generic version of rk.cpp (independent recheck of LOG §9).
// Model (LOG.md §1): 4x4 array T_ij of subsets of a group Hb (order N), central involution z, Om = <z>, K = Hb/Om (order NK = N/2).
//  structure: T_1j ⊔ T_2j, T_3j ⊔ T_4j, T_i1 ⊔ T_i2, T_i3 ⊔ T_i4 are transversals of Om.
//  rows: sum_j T_ij^-1 T_i'j = n e + lam(Hb - Om) (i=i'), lam(Hb - Om) (partners {1,2},{3,4}), lam Hb (other pair).
//  cols: sum_i T_ij T_ij'^-1 : same.
//  n = 20, lam = 5 for the order-20 plane; control PG(2,4): Hb = <J> = Z4, n = 4, lam = 1.
// Method: K-level quadruples (A,B,C,D) (t_11, t_13, t_31, t_33; the rest are complements), orbits under symmetries,
//  per orbit rep: lifts of each row by meet-in-the-middle, then 4-clique on rows; every 4-clique is fully rechecked.
// usage: rkg.exe groupfile outprefix [mode] [nthreads]
//   modes: full | konly | noCross | naive
#include <bits/stdc++.h>
#include <windows.h>
#include <cassert>
using namespace std;
typedef uint32_t u32; typedef uint64_t u64;

int N, z, nn, lam, NK;
int mul[32][32], inv_[32], pi_[32], sec_[16], kmul[16][16], kinv[16];
u32 KFULL;

void readGroup(const char* fn){
  FILE* f=fopen(fn,"r"); if(!f){fprintf(stderr,"no file\n");exit(1);}
  if(fscanf(f,"%d %d %d %d",&N,&z,&nn,&lam)!=4) exit(1);
  for(int a=0;a<N;a++)for(int b=0;b<N;b++) if(fscanf(f,"%d",&mul[a][b])!=1) exit(1);
  fclose(f);
  NK=N/2; KFULL=(1u<<NK)-1;
  for(int a=0;a<N;a++)for(int b=0;b<N;b++)for(int c=0;c<N;c++) if(mul[mul[a][b]][c]!=mul[a][mul[b][c]]){fprintf(stderr,"nonassoc\n");exit(1);}
  for(int a=0;a<N;a++){ assert(mul[0][a]==a&&mul[a][0]==a); inv_[a]=-1; for(int b=0;b<N;b++) if(mul[a][b]==0) inv_[a]=b; assert(inv_[a]>=0);}
  assert(z!=0 && mul[z][z]==0); for(int a=0;a<N;a++) assert(mul[a][z]==mul[z][a]);
  int cnt=0; for(int a=0;a<N;a++) pi_[a]=-1;
  for(int a=0;a<N;a++) if(pi_[a]<0){ sec_[cnt]=a; pi_[a]=cnt; pi_[mul[a][z]]=cnt; cnt++; }
  assert(cnt==NK);
  for(int k=0;k<NK;k++)for(int l=0;l<NK;l++) kmul[k][l]=pi_[mul[sec_[k]][sec_[l]]];
  for(int k=0;k<NK;k++) kinv[k]=pi_[inv_[sec_[k]]];
  int hist[33]={0}; for(int a=0;a<N;a++){int x=a,o=1; while(x!=0){x=mul[x][a];o++;} hist[o]++;}
  fprintf(stderr,"group N=%d z=%d n=%d lam=%d orders:",N,z,nn,lam); for(int o=1;o<=N;o++) if(hist[o]) fprintf(stderr," %d^%d",o,hist[o]); fprintf(stderr,"\n");
}
vector<vector<int>> auts;
void buildAuts(){
  vector<int> gens; { vector<char> in(N,0); in[0]=1; vector<int> S={0};
    for(int g=1; g<N; g++) if(!in[g]){ gens.push_back(g); bool ch=true; while(ch){ch=false; vector<int> cur=S; for(int x:cur) for(int y:gens){int w=mul[x][y]; if(!in[w]){in[w]=1;S.push_back(w);ch=true;}}} } }
  int ng=gens.size(); vector<int> img(ng,0);
  function<void(int)> rec=[&](int t){
    if(t==ng){ vector<int> f(N,-1); f[0]=0; vector<int> q={0}; bool ok=true;
      for(size_t qi=0;qi<q.size()&&ok;qi++){int x=q[qi]; for(int u=0;u<ng;u++){int w=mul[x][gens[u]]; int fw=mul[f[x]][img[u]]; if(f[w]<0){f[w]=fw;q.push_back(w);} else if(f[w]!=fw){ok=false;break;}}}
      if(!ok) return; set<int> im(f.begin(),f.end()); if((int)im.size()!=N) return;
      for(int a=0;a<N&&ok;a++)for(int b=0;b<N;b++) if(f[mul[a][b]]!=mul[f[a]][f[b]]){ok=false;break;}
      if(ok && f[z]==z) auts.push_back(f); return; }
    for(int v=0;v<N;v++){img[t]=v;rec(t+1);} };
  rec(0); fprintf(stderr,"|Aut fixing z|=%zu\n",auts.size());
}
static inline u32 kcomp(u32 m){return (~m)&KFULL;}
static inline void kadd_sp(int* v,u32 X,u32 Y){ for(int x=0;x<NK;x++) if(X>>x&1) for(int y=0;y<NK;y++) if(Y>>y&1) v[kmul[kinv[x]][y]]++; }
static inline void kadd_ps(int* v,u32 X,u32 Y){ for(int x=0;x<NK;x++) if(X>>x&1) for(int y=0;y<NK;y++) if(Y>>y&1) v[kmul[x][kinv[y]]]++; }
struct Quad{ u32 A,B,C,D; };
void kmat(const Quad& q, u32 t[4][4]){ u32 A=q.A,B=q.B,C=q.C,D=q.D;
  u32 r[4][4]={{A,kcomp(A),B,kcomp(B)},{kcomp(A),A,kcomp(B),B},{C,kcomp(C),D,kcomp(D)},{kcomp(C),C,kcomp(D),D}}; memcpy(t,r,sizeof r); }
static inline int typ(int i,int i2){ return i==i2?0:((i/2)==(i2/2)?1:2); }
// K-level targets: pi(n e + lam(H-Om)) = n e + 2lam K - 2lam e ; pi(lam(H-Om)) = 2lam K - 2lam e ; pi(lam H) = 2 lam K
static inline int ktarget(int ty,int k){ int base=2*lam; if(k==0){ if(ty==0) return nn; if(ty==1) return 0; return base; } return base; }
bool kcheck(const Quad& q){ u32 t[4][4]; kmat(q,t);
  for(int i=0;i<4;i++)for(int i2=i;i2<4;i2++){ int ty=typ(i,i2);
    int v[16]={0}; for(int j=0;j<4;j++) kadd_sp(v,t[i][j],t[i2][j]); for(int k=0;k<NK;k++) if(v[k]!=ktarget(ty,k)) return false;
    int w[16]={0}; for(int j=0;j<4;j++) kadd_ps(w,t[j][i],t[j][i2]); for(int k=0;k<NK;k++) if(w[k]!=ktarget(ty,k)) return false; }
  return true; }
static inline void hadd_sp(int* v,u32 X,u32 Y){ for(int x=0;x<N;x++) if(X>>x&1) for(int y=0;y<N;y++) if(Y>>y&1) v[mul[inv_[x]][y]]++; }
static inline void hadd_ps(int* v,u32 X,u32 Y){ for(int x=0;x<N;x++) if(X>>x&1) for(int y=0;y<N;y++) if(Y>>y&1) v[mul[x][inv_[y]]]++; }
int target[3][32];
void buildTargets(){ for(int ty=0;ty<3;ty++) for(int h=0;h<N;h++){ int inOm=(h==0||h==z); int val;
    if(ty==0) val=(h==0?nn:0)+lam-lam*inOm; else if(ty==1) val=lam-lam*inOm; else val=lam; target[ty][h]=val; } }
typedef array<u32,4> Row;
static inline bool hpair(const Row& a,const Row& b,int ty){ int v[32]={0}; for(int j=0;j<4;j++) hadd_sp(v,a[j],b[j]); for(int h=0;h<N;h++) if(v[h]!=target[ty][h]) return false; return true; }
bool structOK(const Row M[4]){
  auto tv=[&](u32 X,u32 Y){ if(X&Y) return false; u32 U=X|Y; u32 seen=0; for(int h=0;h<N;h++) if(U>>h&1){ if(seen>>pi_[h]&1) return false; seen|=1u<<pi_[h]; } return seen==KFULL; };
  for(int j=0;j<4;j++) if(!tv(M[0][j],M[1][j])||!tv(M[2][j],M[3][j])) return false;
  for(int i=0;i<4;i++) if(!tv(M[i][0],M[i][1])||!tv(M[i][2],M[i][3])) return false;
  return true; }
bool fullcheck(const Row M[4]){ if(!structOK(M)) return false;
  for(int i=0;i<4;i++)for(int i2=0;i2<4;i2++){ int ty=typ(i,i2);
    int v[32]={0}; for(int j=0;j<4;j++) hadd_sp(v,M[i][j],M[i2][j]); for(int h=0;h<N;h++) if(v[h]!=target[ty][h]) return false;
    int w[32]={0}; for(int j=0;j<4;j++) hadd_ps(w,M[j][i],M[j][i2]); for(int h=0;h<N;h++) if(w[h]!=target[ty][h]) return false; }
  return true; }
static inline u32 liftset(u32 s,u32 bits,int& pos){ u32 m=0; for(int k=0;k<NK;k++) if(s>>k&1){ int h=sec_[k]; if(bits>>pos&1) h=mul[h][z]; pos++; m|=1u<<h; } return m; }
static inline string packv(const int* v){ return string((const char*)v, N*sizeof(int)); }
vector<Row> liftRow(const u32 s[4], bool norm){
  vector<Row> out; unordered_map<string,vector<u32>> mp; u32 L=1u<<NK; vector<array<u32,2>> R(L);
  for(u32 b=0;b<L;b++){ int pos=0; u32 X=liftset(s[2],b,pos), Y=liftset(s[3],b,pos); R[b]={X,Y}; int v[32]={0}; hadd_sp(v,X,X); hadd_sp(v,Y,Y); mp[packv(v)].push_back(b); }
  for(u32 b=0;b<L;b++){ if(norm&&(b&1)) continue; int pos=0; u32 X=liftset(s[0],b,pos), Y=liftset(s[1],b,pos);
    int v[32]={0}; hadd_sp(v,X,X); hadd_sp(v,Y,Y); int w[32]={0}; for(int h=0;h<N;h++) w[h]=target[0][h]-v[h];
    auto it=mp.find(packv(w)); if(it==mp.end()) continue; for(u32 c: it->second) out.push_back(Row{X,Y,R[c][0],R[c][1]}); }
  return out; }
vector<Row> liftRowNaive(const u32 s[4], bool norm){ vector<Row> out; u32 L=1u<<NK;
  for(u32 b=0;b<L;b++) for(u32 b2=0;b2<L;b2++){ if(norm&&(b&1)) continue; int pos=0; u32 X=liftset(s[0],b,pos),Y=liftset(s[1],b,pos); int p2=0; u32 Z=liftset(s[2],b2,p2),W=liftset(s[3],b2,p2);
    Row r{X,Y,Z,W}; if(hpair(r,r,0)) out.push_back(r);} return out; }
static inline u32 kleft(int g,u32 m){u32 r=0; for(int k=0;k<NK;k++) if(m>>k&1) r|=1u<<kmul[g][k]; return r;}
static inline u32 kright(u32 m,int a){u32 r=0; for(int k=0;k<NK;k++) if(m>>k&1) r|=1u<<kmul[k][a]; return r;}
vector<vector<int>> kauts;
static inline u32 kaut(const vector<int>& f,u32 m){u32 r=0; for(int k=0;k<NK;k++) if(m>>k&1) r|=1u<<f[k]; return r;}
static inline u64 qkey(const Quad&q){return (u64)q.A|((u64)q.B<<16)|((u64)q.C<<32)|((u64)q.D<<48);}
static inline Quad qdec(u64 k){return Quad{(u32)(k&65535),(u32)(k>>16&65535),(u32)(k>>32&65535),(u32)(k>>48&65535)};}
vector<Quad> gensApply(const Quad& q,const vector<int>& kgens){ vector<Quad> r;
  for(int g: kgens){ r.push_back({kleft(g,q.A),q.B,kleft(g,q.C),q.D}); r.push_back({q.A,kleft(g,q.B),q.C,kleft(g,q.D)});
    r.push_back({kright(q.A,g),kright(q.B,g),q.C,q.D}); r.push_back({q.A,q.B,kright(q.C,g),kright(q.D,g)}); }
  for(auto& f: kauts) r.push_back({kaut(f,q.A),kaut(f,q.B),kaut(f,q.C),kaut(f,q.D)});
  r.push_back({kcomp(q.A),kcomp(q.B),q.C,q.D}); r.push_back({q.A,q.B,kcomp(q.C),kcomp(q.D)});
  r.push_back({kcomp(q.A),q.B,kcomp(q.C),q.D}); r.push_back({q.A,kcomp(q.B),q.C,kcomp(q.D)});
  r.push_back({q.C,q.D,q.A,q.B}); r.push_back({q.B,q.A,q.D,q.C}); return r; }

int main(int argc,char**argv){
  SetPriorityClass(GetCurrentProcess(), IDLE_PRIORITY_CLASS);
  if(argc<3){fprintf(stderr,"usage: rkg groupfile prefix [mode] [threads]\n");return 1;}
  string pre=argv[2], mode=argc>3?argv[3]:"full"; int nth=argc>4?atoi(argv[4]):4; if(nth>4) nth=4;
  readGroup(argv[1]); buildAuts(); buildTargets();
  if(mode=="check"){ FILE* f=fopen(argv[4],"r"); Row M[4]; for(int i=0;i<4;i++)for(int j=0;j<4;j++){ if(fscanf(f,"%u",&M[i][j])!=1) return 3; } fclose(f);
    printf("actual configuration: struct %s, full equations %s\n", structOK(M)?"OK":"FAIL", fullcheck(M)?"OK":"FAIL");
    for(int i=0;i<4;i++){ printf(" row %d sizes",i); for(int j=0;j<4;j++) printf(" %d",__builtin_popcount(M[i][j])); printf("\n"); } return 0; }
  { set<vector<int>> S; for(auto& f: auts){ vector<int> fk(NK); for(int k=0;k<NK;k++) fk[k]=pi_[f[sec_[k]]]; S.insert(fk);} kauts.assign(S.begin(),S.end()); fprintf(stderr,"induced K-auts %zu\n",kauts.size()); }
  vector<int> kgens; { vector<char> in(NK,0); in[0]=1; vector<int> S={0};
    for(int k=1;k<NK;k++) if(!in[k]){ kgens.push_back(k); bool ch=true; while(ch){ch=false; vector<int> cur=S; for(int x:cur)for(int y:kgens){int w=kmul[x][y]; if(!in[w]){in[w]=1;S.push_back(w);ch=true;}}}} }
  vector<pair<u32,u32>> pairs;
  for(u32 A=0;A<=KFULL;A++) for(u32 B=0;B<=KFULL;B++){ u32 t[4]={A,kcomp(A),B,kcomp(B)}; int v[16]={0}; for(int j=0;j<4;j++) kadd_sp(v,t[j],t[j]);
    bool ok=true; for(int k=0;k<NK&&ok;k++) if(v[k]!=ktarget(0,k)) ok=false; if(ok) pairs.push_back({A,B}); }
  fprintf(stderr,"K row pairs (A,B): %zu\n",pairs.size());
  { map<pair<int,int>,long> sz; for(auto&p:pairs) sz[{__builtin_popcount(p.first),__builtin_popcount(p.second)}]++;
    for(auto&e:sz) fprintf(stderr,"  |A|=%d |B|=%d : %ld\n",e.first.first,e.first.second,e.second); }
  vector<u64> quads;
  for(auto& p:pairs) for(auto& q:pairs){ Quad Q{p.first,p.second,q.first,q.second};
      u32 r1[4]={Q.A,kcomp(Q.A),Q.B,kcomp(Q.B)}, r3[4]={Q.C,kcomp(Q.C),Q.D,kcomp(Q.D)}; int v[16]={0}; for(int j=0;j<4;j++) kadd_sp(v,r1[j],r3[j]);
      bool ok=true; for(int k=0;k<NK&&ok;k++) if(v[k]!=ktarget(2,k)) ok=false; if(!ok) continue;
      if(kcheck(Q)) quads.push_back(qkey(Q)); }
  sort(quads.begin(),quads.end());
  fprintf(stderr,"K quads: %zu\n",quads.size());
  unordered_map<u64,int> idx; for(size_t i=0;i<quads.size();i++) idx[quads[i]]=i;
  vector<int> orb(quads.size(),-1); vector<u64> reps; vector<long> orbsz;
  for(size_t i=0;i<quads.size();i++) if(orb[i]<0){ int id=reps.size(); reps.push_back(quads[i]); orb[i]=id; vector<int> st={(int)i}; long c=0;
    while(!st.empty()){ int x=st.back(); st.pop_back(); c++; for(auto& y: gensApply(qdec(quads[x]),kgens)){ auto it=idx.find(qkey(y)); if(it==idx.end()){fprintf(stderr,"closure fail\n");return 2;} if(orb[it->second]<0){orb[it->second]=id; st.push_back(it->second);} } }
    orbsz.push_back(c); }
  fprintf(stderr,"K quad orbits: %zu\n",reps.size());
  { FILE* f=fopen((pre+"_kreps.txt").c_str(),"w"); fprintf(f,"# pairs %zu quads %zu orbits %zu\n",pairs.size(),quads.size(),reps.size());
    for(size_t r=0;r<reps.size();r++){Quad q=qdec(reps[r]); fprintf(f,"%zu %ld %u %u %u %u\n",r,orbsz[r],q.A,q.B,q.C,q.D);} fclose(f); }
  if(mode=="konly") return 0;
  if(mode=="sample"){ mt19937_64 rng(20261223); vector<u64> smp; for(int i=0;i<200;i++) smp.push_back(quads[rng()%quads.size()]); reps=smp; orbsz.assign(reps.size(),0); }
  string donef=pre+"_"+mode+"_done.txt"; set<int> done; { FILE* f=fopen(donef.c_str(),"r"); if(f){ char line[8192]; int r; while(fgets(line,sizeof line,f)) if(sscanf(line,"rep %d",&r)==1) done.insert(r); fclose(f);} }
  fprintf(stderr,"already done %zu of %zu\n",done.size(),reps.size());
  atomic<int> next(0); mutex mx; long long tot=0;
  auto work=[&](){ while(true){ int r=next++; if(r>=(int)reps.size()) break; if(done.count(r)) continue;
      Quad q=qdec(reps[r]); u32 t[4][4]; kmat(q,t); vector<Row> L[4]; for(int i=0;i<4;i++) L[i]=liftRow(t[i],true);
      if(mode=="naive"){ string s; for(int i=0;i<4;i++){ auto nv=liftRowNaive(t[i],true); set<Row> a(L[i].begin(),L[i].end()), b(nv.begin(),nv.end()); char buf[200]; snprintf(buf,200," row%d mitm %zu naive %zu %s",i,a.size(),b.size(),a==b?"SAME":"DIFF"); s+=buf; }
        lock_guard<mutex> lk(mx); FILE* f=fopen(donef.c_str(),"a"); fprintf(f,"rep %d%s\n",r,s.c_str()); fclose(f); continue; }
      if(mode=="pairs"||mode=="sample"){ long long c[4][4]={{0}}; for(int i=0;i<4;i++) for(int i2=i+1;i2<4;i2++){ for(auto&a:L[i]) for(auto&b:L[i2]) if(hpair(a,b,typ(i,i2))) c[i][i2]++; }
        lock_guard<mutex> lk(mx); FILE* f=fopen(donef.c_str(),"a"); fprintf(f,"rep %d compatible lifted row pairs (rows normalized by row flip only):",r);
        for(int i=0;i<4;i++) for(int i2=i+1;i2<4;i2++) fprintf(f," %d-%d:%lld",i+1,i2+1,c[i][i2]); fprintf(f,"\n"); fclose(f); continue; }
      vector<Row> R0; for(auto& a: L[0]){ bool ok=true; for(int j=1;j<4;j++){ int k=__builtin_ctz(t[0][j]); if(!(a[j]>>sec_[k]&1)) ok=false; } if(ok) R0.push_back(a); }
      long long nb12=0,nb34=0,nc13=0,nc14=0,n123=0,n1234=0,sol=0; vector<Row> sols;
      if(mode=="noCross"){ for(auto&a:L[2]) for(auto&b:L[3]) if(hpair(a,b,1)) nb34++; }
      for(auto& a: R0){ vector<const Row*> c1,c2,c3;
        for(auto& b:L[1]) if(hpair(a,b,1)) c1.push_back(&b);
        nb12+=c1.size(); if(mode=="noCross"||c1.empty()) continue;
        for(auto& b:L[2]) if(hpair(a,b,2)) c2.push_back(&b);
        for(auto& b:L[3]) if(hpair(a,b,2)) c3.push_back(&b);
        nc13+=c2.size(); nc14+=c3.size();
        for(auto* b:c1){ vector<const Row*> d2,d3; for(auto* x:c2) if(hpair(*b,*x,2)) d2.push_back(x); if(d2.empty()) continue;
          for(auto* x:c3) if(hpair(*b,*x,2)) d3.push_back(x); n123+=d2.size(); n1234+=d3.size();
          for(auto* x:d2) for(auto* y:d3) if(hpair(*x,*y,1)){ Row M[4]={a,*b,*x,*y}; sol++; if(!fullcheck(M)) fprintf(stderr,"WARN 4-clique fails fullcheck\n");
              if(sols.size()<40){ for(int i=0;i<4;i++) sols.push_back(M[i]); } } } }
      lock_guard<mutex> lk(mx); tot+=sol;
      FILE* f=fopen(donef.c_str(),"a"); fprintf(f,"rep %d orbsz %ld lifts %zu %zu %zu %zu R0 %zu blocks12 %lld blocks34 %lld r3vs1 %lld r4vs1 %lld r3vs12 %lld r4vs12 %lld sol %lld\n",r,orbsz[r],L[0].size(),L[1].size(),L[2].size(),L[3].size(),R0.size(),nb12,nb34,nc13,nc14,n123,n1234,sol);
      for(size_t s=0;s<sols.size();s+=4){ fprintf(f,"  sol"); for(int i=0;i<4;i++) for(int j=0;j<4;j++) fprintf(f," %u",sols[s+i][j]); fprintf(f,"\n"); }
      fclose(f); } };
  vector<thread> th; for(int i=0;i<nth;i++) th.emplace_back(work); for(auto&x:th) x.join();
  fprintf(stderr,"finished; solutions found in this run: %lld\n",tot);
}
