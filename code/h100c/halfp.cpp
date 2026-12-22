// half.cpp -- half-array search (rows 1,2) over Q = H/<z>, |Q| = 50.
// Unknown: D_1j, D_2j (j=1..4) subsets of Q, D_1j u D_2j a left transversal of U in Q,
// |D_1j| = 7,6,4,3,  sum_j D_ij^{-1} D_i'j = 20*delta + 2(Q - U)   (i,i' in {1,2}).
// usage: half E alpha beta ua ub   (Q = Z5^2 x| Z2, A = diag(alpha,beta), U = <(ua,ub)>)
//        half C eps                (Q = Z25 x| Z2, x -> eps*x, U = 5Z25)
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <array>
#include <set>
#include <map>
#include <unordered_map>
#include <algorithm>
using namespace std;
typedef unsigned __int128 u128;
struct H128{ size_t operator()(const u128&x)const{ unsigned long long a=(unsigned long long)x,b=(unsigned long long)(x>>64); return a*0x9E3779B97F4A7C15ULL ^ (b+0x7F4A7C15ULL)*0xC2B2AE3D27D4EB4FULL; } };
int N=50, mul[50][50], inv_[50], cosid[50]; bool inU[50];
int slot[50], nslot, cap[64], cap2[64], crossT[50];
vector<array<int,50>> auts;
u128 BIAS, GUARD, TARGET;
static inline bool ok(u128 v){ return ((v+BIAS)&GUARD)==0; }
typedef vector<int> Cell;
u128 cvec(const Cell&D){ u128 v=0; for(size_t i=0;i<D.size();i++)for(size_t j=i+1;j<D.size();j++){ int g=mul[inv_[D[i]]][D[j]]; v+=((u128)1)<<(3*slot[g]); } return v; }
Cell canon(const Cell&D){ Cell best; for(int d:D){ Cell E; for(int x:D)E.push_back(mul[inv_[d]][x]); sort(E.begin(),E.end()); if(best.empty()||E<best)best=E; } return best; }
vector<int> cosets; // coset ids
vector<vector<int>> cosel; // elements of each coset
int cntu[64];
void gen(int k, vector<Cell>&out){ // all partial transversals of size k containing 1 with cap, canonical under left translation
  set<Cell> S; Cell cur; cur.push_back(0);
  int nc=cosets.size(); int c0=-1; for(int i=0;i<nc;i++) if(cosets[i]==cosid[0]) c0=i;
  memset(cntu,0,sizeof cntu);
  // recursive lambda
  struct R{ int k; set<Cell>*S; Cell*cur; int nc,c0;
    void go(int ci){ if((int)cur->size()==k){ S->insert(canon(*cur)); return; }
      if(ci>=nc) return; if(nc-ci < k-(int)cur->size() - 0 && false) return;
      // skip coset ci
      go(ci+1);
      if(ci==c0) return;
      for(int x:cosel[ci]){ // try add
        int added=0; bool good=true; 
        for(int d:*cur){ int s=slot[mul[inv_[d]][x]]; cntu[s]++; added++; if(cntu[s]>cap[s]){good=false; } }
        if(good){ cur->push_back(x); go(ci+1); cur->pop_back(); }
        for(int d:*cur){ int s=slot[mul[inv_[d]][x]]; cntu[s]--; }
      } } } r{ k,&S,&cur,nc,c0};
  r.go(0);
  out.assign(S.begin(),S.end());
}
// row-2 DFS
Cell D1[4], D2[4]; vector<int> freec[4]; int need2[4];
int cross[50], own[64]; long long nsol2=0, nodes=0; FILE*fout;
void dfs2(int j,int ci){
  nodes++;
  if(j==4){ // check exactness
    for(int g=0;g<N;g++) if(!inU[g] && cross[g]!=crossT[g]) return;
    for(int s=0;s<nslot;s++) if(own[s]!=cap2[s]) return;
    nsol2++; fprintf(fout,"SOL"); for(int jj=0;jj<4;jj++){ fprintf(fout," |"); for(int x:D1[jj])fprintf(fout," %d",x); fprintf(fout," /"); for(int x:D2[jj])fprintf(fout," %d",x);} fprintf(fout,"\n"); fflush(fout); return; }
  if(ci==(int)freec[j].size()){ dfs2(j+1,0); return; }
  int c=freec[j][ci];
  for(int x:cosel[c]){
    bool good=true;
    for(int d:D1[j]){ int g=mul[inv_[d]][x]; if(++cross[g]>crossT[g]) good=false; }
    for(int d:D2[j]){ int s=slot[mul[inv_[d]][x]]; if(++own[s]>cap2[s]) good=false; }
    if(good){ D2[j].push_back(x); dfs2(j,ci+1); D2[j].pop_back(); }
    for(int d:D1[j]){ int g=mul[inv_[d]][x]; --cross[g]; }
    for(int d:D2[j]){ int s=slot[mul[inv_[d]][x]]; --own[s]; }
  }
}
int main(int argc,char**argv){
  int U[5]; char type=argv[1][0];
  if(type=='E'){ int al=atoi(argv[2]),be=atoi(argv[3]),ua=atoi(argv[4]),ub=atoi(argv[5]);
    for(int x=0;x<50;x++)for(int y=0;y<50;y++){ int e=x/25,a=(x%25)/5,b=x%5,e2=y/25,a2=(y%25)/5,b2=y%5;
      if(e){a2=a2*al%5;b2=b2*be%5;} mul[x][y]=((e+e2)%2)*25+((a+a2)%5)*5+(b+b2)%5; }
    for(int k=0;k<5;k++)U[k]=(k*ua%5)*5+(k*ub%5);
  } else { int eps=atoi(argv[2]);
    for(int x=0;x<50;x++)for(int y=0;y<50;y++){ int e=x/25,a=x%25,e2=y/25,a2=y%25; if(e)a2=(a2*eps)%25; mul[x][y]=((e+e2)%2)*25+(a+a2)%25; }
    for(int k=0;k<5;k++)U[k]=5*k;
  }
  for(int x=0;x<50;x++)for(int y=0;y<50;y++) if(mul[x][y]==0) inv_[x]=y;
  // assoc check
  for(int x=0;x<50;x++)for(int y=0;y<50;y++)for(int z=0;z<50;z++) if(mul[mul[x][y]][z]!=mul[x][mul[y][z]]){puts("not assoc");return 1;}
  memset(inU,0,sizeof inU); for(int k=0;k<5;k++)inU[U[k]]=true;
  for(int x=0;x<50;x++){ int m=50; for(int k=0;k<5;k++) m=min(m,mul[x][U[k]]); cosid[x]=m; }
  for(int x=0;x<50;x++) if(cosid[x]==x){ cosets.push_back(x); vector<int> el; for(int k=0;k<5;k++)el.push_back(mul[x][U[k]]); sort(el.begin(),el.end()); cosel.push_back(el);} 
  nslot=0; for(int g=0;g<50;g++){ slot[g]=-1; }
  for(int g=0;g<50;g++) if(!inU[g]){ int h=inv_[g]; if(h<g) slot[g]=slot[h]; else { slot[g]=nslot; cap[nslot]=(h==g)?1:2; nslot++; } }
  for(int g=0;g<50;g++) if(inU[g]) slot[g]=63; cap[63]=-100; // never allowed
  printf("group %s, |cosets|=%d, nslot=%d\n",argv[1],(int)cosets.size(),nslot);
  BIAS=0;GUARD=0;TARGET=0; for(int s=0;s<nslot;s++){ BIAS+=((u128)(3-cap[s]))<<(3*s); GUARD+=((u128)4)<<(3*s); TARGET+=((u128)cap[s])<<(3*s);} 
  // automorphisms fixing U (brute force over images of generators)
  { // generators: find small generating set greedily
    vector<int> gens; vector<char> in(50,0); in[0]=1; int sz=1;
    auto closure=[&](vector<int>&gs){ vector<char> s(50,0); s[0]=1; bool ch=true; while(ch){ch=false; for(int x=0;x<50;x++)if(s[x])for(int g:gs){int y=mul[x][g]; if(!s[y]){s[y]=1;ch=true;}}} int c=0; for(int x=0;x<50;x++)c+=s[x]; return c; };
    for(int g=49;g>=1&&sz<50;g--){ vector<int> t=gens; t.push_back(g); int c=closure(t); if(c>sz){gens=t;sz=c;} }
    int ng=gens.size(); vector<int> img(ng); 
    // enumerate images
    long long tot=1; for(int i=0;i<ng;i++)tot*=50;
    for(long long code=0;code<tot;code++){ long long c=code; for(int i=0;i<ng;i++){img[i]=c%50;c/=50;}
      array<int,50> phi; phi.fill(-1); phi[0]=0; vector<int> q; q.push_back(0); bool good=true; size_t h=0;
      while(h<q.size()&&good){ int x=q[h++]; for(int i=0;i<ng;i++){ int y=mul[x][gens[i]], py=mul[phi[x]][img[i]]; if(phi[y]<0){phi[y]=py;q.push_back(y);} else if(phi[y]!=py){good=false;break;} } }
      if(!good) continue; 
      bool bij=true; { char seen[50]={0}; for(int x=0;x<50;x++){ if(phi[x]<0||seen[phi[x]]){bij=false;break;} seen[phi[x]]=1; } } if(!bij)continue;
      bool hom=true; for(int x=0;x<50&&hom;x++)for(int y=0;y<50;y++) if(phi[mul[x][y]]!=mul[phi[x]][phi[y]]){hom=false;break;} if(!hom)continue;
      bool fu=true; for(int k=0;k<5;k++) if(!inU[phi[U[k]]]) fu=false; if(!fu)continue;
      auts.push_back(phi);
    }
    printf("gens=%d |Aut_U|=%d\n",ng,(int)auts.size());
  }

  Cell P1[4],P2[4]; int seed=atoi(getenv("PLANT"));
  { srand(seed); int ks[4]={7,6,4,3};
    for(;;){ int c1[64]={0},c2[64]={0}; memset(crossT,0,sizeof crossT);
      for(int j=0;j<4;j++){ P1[j].clear();P2[j].clear(); vector<int> perm; for(int i=0;i<10;i++)perm.push_back(i); for(int i=9;i>0;i--)swap(perm[i],perm[rand()%(i+1)]);
        for(int i=0;i<10;i++){ int x=cosel[perm[i]][rand()%5]; if(i<ks[j])P1[j].push_back(x); else P2[j].push_back(x);} 
        for(size_t a=0;a<P1[j].size();a++)for(size_t b=a+1;b<P1[j].size();b++)c1[slot[mul[inv_[P1[j][a]]][P1[j][b]]]]++;
        for(size_t a=0;a<P2[j].size();a++)for(size_t b=a+1;b<P2[j].size();b++)c2[slot[mul[inv_[P2[j][a]]][P2[j][b]]]]++;
        for(int a:P1[j])for(int b:P2[j])crossT[mul[inv_[a]][b]]++; }
      bool good=true; for(int s=0;s<nslot;s++) if(c1[s]>3) good=false; if(!good)continue;
      for(int s=0;s<nslot;s++){cap[s]=c1[s];cap2[s]=c2[s];} break; }
    BIAS=0;GUARD=0;TARGET=0; for(int s=0;s<nslot;s++){ BIAS+=((u128)(3-cap[s]))<<(3*s); GUARD+=((u128)4)<<(3*s); TARGET+=((u128)cap[s])<<(3*s);} 
    printf("PLANTED seed %d\n",seed); }
  vector<Cell> C7,C6,C4,C3; gen(7,C7); gen(6,C6); gen(4,C4); gen(3,C3);
  printf("classes: size7 %d, size6 %d, size4 %d, size3 %d\n",(int)C7.size(),(int)C6.size(),(int)C4.size(),(int)C3.size()); fflush(stdout);
  unordered_map<u128,vector<int>,H128> T7; T7.reserve(C7.size()*2);
  for(size_t i=0;i<C7.size();i++) T7[cvec(C7[i])].push_back(i);
  vector<u128> v6(C6.size()), v4(C4.size()); for(size_t i=0;i<C6.size();i++)v6[i]=cvec(C6[i]); for(size_t i=0;i<C4.size();i++)v4[i]=cvec(C4[i]);
  // reps of C3 under Aut_U
  vector<int> rep3; { set<Cell> seen; for(size_t i=0;i<C3.size();i++){ if(seen.count(C3[i]))continue; rep3.push_back(i); for(auto&phi:auts){ Cell E; for(int x:C3[i])E.push_back(phi[x]); seen.insert(canon(E)); } } }
  { rep3.clear(); Cell c=canon(P1[3]); for(size_t i=0;i<C3.size();i++) if(C3[i]==c) rep3.push_back(i); printf("planted class index found: %d\n",(int)rep3.size()); }
  char fn[200]; sprintf(fn,"half_%s.sol",argv[argc-1]); // last arg = tag
  fout=fopen(fn,"w");
  long long nrow1=0, lookups=0;
  for(int i3:rep3){ u128 a=cvec(C3[i3]);
    for(size_t i4=0;i4<C4.size();i4++){ u128 b=a+v4[i4]; if(!ok(b))continue;
      for(size_t i6=0;i6<C6.size();i6++){ u128 c=b+v6[i6]; if(!ok(c))continue; lookups++;
        auto it=T7.find(TARGET-c); if(it==T7.end())continue;
        for(int i7:it->second){ nrow1++;
          D1[0]=C7[i7]; D1[1]=C6[i6]; D1[2]=C4[i4]; D1[3]=C3[i3];
          fprintf(fout,"ROW1"); for(int jj=0;jj<4;jj++){ fprintf(fout," |"); for(int x:D1[jj])fprintf(fout," %d",x);} fprintf(fout,"\n");
          // row 2
          memset(cross,0,sizeof cross); memset(own,0,sizeof own);
          for(int j=0;j<4;j++){ D2[j].clear(); freec[j].clear(); set<int> used; for(int x:D1[j])used.insert(cosid[x]); for(size_t ci=0;ci<cosets.size();ci++) if(!used.count(cosets[ci])) freec[j].push_back(ci); }
          dfs2(0,0);
        } } }
    printf("rep3 %d done: row1 so far %lld, lookups %lld, half-arrays %lld, dfs nodes %lld\n",i3,nrow1,lookups,nsol2,nodes); fflush(stdout);
  }
  printf("RESULT %s: row-1 solutions (size-3 cell up to Aut_U, cells up to left translation) %lld; half-arrays %lld\n",fn,nrow1,nsol2);
  fclose(fout); return 0;
}
