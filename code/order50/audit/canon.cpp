// canon.cpp (audit_order50) -- written from the model in notes/order50.md par. 3.1 only.
// H = Z5 x Z5 x Z2, element (lam, v, e) <-> lam + 5 v + 25 e.  U = {(lam,0,0)}, z = (0,0,1), W = U x <z>,
// V_c = {(-c v, v, 0)}, W'_b = U x <z> (c_b = -1) or V_{c_b} x <z>.
// Input: line 1 = c_1..c_4 ; each further line = 16 hex masks: row 1 (8 cells), row 2 (8 cells).
// For each line: (1) check (i), (ii), (iii) for rows 1, 2 from the definition; (2) print the canonical form (lexicographic
// minimum of (row 1, row 2)) under: column-pair translations (t, t w), w in W'_b; beta-swaps; block permutations and
// automorphisms (lam,v,e)->(a lam + b v, d v, e) preserving the sequence W'_b; W-translation of row 2.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <array>
#include <algorithm>
typedef unsigned long long u64;
using namespace std;
int mulT[50][50], invT[50];
int idx(int l,int v,int e){ return ((l%5)+5)%5 + 5*(((v%5)+5)%5) + 25*(((e%2)+2)%2); }
u64 tr(u64 m,int t){ u64 r=0; while(m){ int i=__builtin_ctzll(m); m&=m-1; r|=1ULL<<mulT[t][i]; } return r; }
u64 mp(u64 m,const int*phi){ u64 r=0; while(m){ int i=__builtin_ctzll(m); m&=m-1; r|=1ULL<<phi[i]; } return r; }
u64 subgroupMask(int c){ u64 m=0; for(int t=0;t<5;t++) for(int e=0;e<2;e++) m|=1ULL<<(c<0? idx(t,0,e): idx(-c*t,t,e)); return m; }
int cb[4]; u64 Wm, Wp[4]; vector<int> WpEl[4];
bool transversal(u64 m,u64 sub){ // m meets every coset of sub exactly once
  if(__builtin_popcountll(m)!=50/__builtin_popcountll(sub)) return false;
  u64 cov=0; u64 x=m; while(x){ int i=__builtin_ctzll(x); x&=x-1; u64 c=tr(sub,i); if(cov&c) return false; cov|=c; } return cov==(1ULL<<50)-1; }
bool verify(const u64*r1,const u64*r2){
  for(int j=0;j<8;j++){ if(r1[j]&r2[j]) return false; if(!transversal(r1[j]|r2[j],Wm)) return false; }
  for(int b=0;b<4;b++){ if(r1[2*b]&r1[2*b+1]) return false; if(r2[2*b]&r2[2*b+1]) return false;
    if(!transversal(r1[2*b]|r1[2*b+1],Wp[b])) return false; if(!transversal(r2[2*b]|r2[2*b+1],Wp[b])) return false; }
  const u64* R[2]={r1,r2};
  for(int a=0;a<2;a++) for(int b=0;b<2;b++){ int cnt[50]; memset(cnt,0,sizeof cnt);
    for(int j=0;j<8;j++){ u64 x=R[a][j]; while(x){ int p=__builtin_ctzll(x); x&=x-1; u64 y=R[b][j]; while(y){ int q=__builtin_ctzll(y); y&=y-1; cnt[mulT[invT[p]][q]]++; } } }
    for(int g=0;g<50;g++){ int want=(Wm>>g&1)?0:1; if(a==b&&g==0) want=20; if(cnt[g]!=want) return false; } }
  return true; }
struct Sym{ int phi[50]; int perm[4]; int swp; };
typedef array<u64,16> Row;
int main(int argc,char**argv){
  for(int i=0;i<50;i++) for(int j=0;j<50;j++) mulT[i][j]=idx(i%5+j%5,(i/5)%5+(j/5)%5,i/25+j/25);
  for(int i=0;i<50;i++) for(int j=0;j<50;j++) if(mulT[i][j]==0) invT[i]=j;
  FILE*f=fopen(argv[1],"r"); if(fscanf(f,"%d %d %d %d",&cb[0],&cb[1],&cb[2],&cb[3])!=4) return 1;
  Wm=subgroupMask(-1); for(int b=0;b<4;b++){ Wp[b]=subgroupMask(cb[b]); for(int i=0;i<50;i++) if(Wp[b]>>i&1) WpEl[b].push_back(i); }
  vector<Sym> syms; int pm[4]={0,1,2,3};
  for(int a=1;a<5;a++) for(int d=1;d<5;d++) for(int b=0;b<5;b++){ int phi[50]; for(int i=0;i<50;i++) phi[i]=idx(a*(i%5)+b*((i/5)%5),d*((i/5)%5),i/25);
    if(mp(Wm,phi)!=Wm) return 3;
    sort(pm,pm+4); do{ bool ok=true; for(int k=0;k<4;k++) if(mp(Wp[k],phi)!=Wp[pm[k]]) ok=false;
      if(ok) for(int s=0;s<16;s++){ Sym S; memcpy(S.phi,phi,sizeof phi); memcpy(S.perm,pm,sizeof pm); S.swp=s; syms.push_back(S); } } while(next_permutation(pm,pm+4)); }
  fprintf(stderr,"syms %d\n",(int)syms.size());
  char buf[2048]; fgets(buf,sizeof buf,f); long n=0,bad=0;
  while(fgets(buf,sizeof buf,f)){ Row r; char*p=buf; int k=0; for(;k<16;k++){ char*q; r[k]=strtoull(p,&q,16); if(q==p) break; p=q; } if(k<16) continue; n++;
    if(!verify(&r[0],&r[8])){ bad++; printf("BAD\n"); continue; }
    Row best; bool have=false;
    for(size_t si=0;si<syms.size();si++){ const Sym&S=syms[si]; Row s;
      for(int b=0;b<4;b++) for(int be=0;be<2;be++){ int nb=S.perm[b], nbe=be^(S.swp>>b&1); s[2*nb+nbe]=mp(r[2*b+be],S.phi); s[8+2*nb+nbe]=mp(r[8+2*b+be],S.phi); }
      // per block: translations (t1 on beta=1, t2 = t1 w on beta=2) giving the minimal row-1 half-block
      vector<pair<int,int> > tie[4]; Row c; bool worse=false, better=!have;
      for(int b=0;b<4&&!worse;b++){ u64 A=s[2*b],B=s[2*b+1]; u64 bA=~0ULL,bB=~0ULL;
        // only translations putting the identity into the union: t = x^-1 (x in A), or t2 = y^-1 (y in B)
        int cand[100][2]; int nc=0;
        { u64 x=A; while(x){ int p=__builtin_ctzll(x); x&=x-1; for(size_t wi=0;wi<WpEl[b].size();wi++){ cand[nc][0]=invT[p]; cand[nc][1]=mulT[invT[p]][WpEl[b][wi]]; nc++; } }
          u64 y=B; while(y){ int p=__builtin_ctzll(y); y&=y-1; for(size_t wi=0;wi<WpEl[b].size();wi++){ cand[nc][1]=invT[p]; cand[nc][0]=mulT[invT[p]][WpEl[b][wi]]; nc++; } } }
        for(int q=0;q<nc;q++){ int t=cand[q][0], t2=cand[q][1]; u64 tA=tr(A,t), tB=tr(B,t2);
          if(tA<bA||(tA==bA&&tB<bB)){ bA=tA;bB=tB; tie[b].clear(); tie[b].push_back(make_pair(t,t2)); } else if(tA==bA&&tB==bB) tie[b].push_back(make_pair(t,t2)); }
        c[2*b]=bA; c[2*b+1]=bB;
        if(!better){ if(bA<best[2*b]||(bA==best[2*b]&&bB<best[2*b+1])) better=true; else if(bA!=best[2*b]||bB!=best[2*b+1]) worse=true; } }
      if(worse) continue;
      // row 2: W-translation w0 (global), per block the best tie translation
      for(int wi=0;wi<50;wi++){ if(!(Wm>>wi&1)) continue; Row d=c;
        for(int b=0;b<4;b++){ u64 bC=~0ULL,bE=~0ULL; for(size_t q=0;q<tie[b].size();q++){ u64 C=tr(s[8+2*b],mulT[tie[b][q].first][wi]), E=tr(s[8+2*b+1],mulT[tie[b][q].second][wi]);
            if(C<bC||(C==bC&&E<bE)){ bC=C;bE=E; } } d[8+2*b]=bC; d[8+2*b+1]=bE; }
        if(!have||d<best){ best=d; have=true; } } }
    for(int k2=0;k2<16;k2++) printf("%llx%c",best[k2],k2==15?'\n':' '); }
  fprintf(stderr,"lines %ld bad %ld\n",n,bad); return 0; }
