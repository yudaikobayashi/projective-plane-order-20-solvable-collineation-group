// Exhaustive search for one line orbit (D_1, D_2). Written independently from the specification (notes/order200.md §2).
// Group G (order g), N_1, N_2 (order k), map to the quotient q: G -> {0..Q-1}, E_1, E_2 (counts on the quotient).
// Find: D_i a set of representatives of the left cosets of N_i (g/k elements), with image counts E_i under q, 1 ∈ D_1.
//   differences d^{-1}x (d≠x) within a sheet are all distinct and not in N_i (an involution is not allowed either: a = a^{-1} gives coefficient 2), 
//   differences d^{-1}x across the sheets (d∈D_1, x∈D_2) are all distinct.
// Input file: g k / multiplication table g*g / N_1 / N_2 / Q / q[g] / E_1[Q] / E_2[Q]
// Arguments: file [limit]   Output: "solutions S nodes N" and the first solution
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <cstdint>
using namespace std;
const int MG = 256;
int g, k, Q, e_; vector<int> mul, inv_, qm; vector<int> Nset[2]; int Ecap[2][MG];
int ncos[2]; int cosOf[2][MG]; vector<int> cosEl[2][MG];
struct BS { uint64_t w[4]; void clr(){memset(w,0,sizeof w);} void set(int i){w[i>>6]|=1ULL<<(i&63);} bool get(int i)const{return w[i>>6]>>(i&63)&1;} };
struct St {
  int nD[2]; int D[2][32];
  unsigned char cnt[2][MG];
  int nds[2]; unsigned char ds[2][MG];   // list of dsame
  int ndc; unsigned char dc[MG];         // list of dcross
  BS forb[2];
  unsigned char dsame[2][MG];   // differences within a sheet used so far (includes N_i\{1})
  unsigned char dcross[MG];     // differences across sheets used so far, d^{-1}x
  unsigned char filled[2][MG];  // cosets already filled
};
long long nodes = 0, sols = 0, limit_ = 0; int printed = 0;
static inline int M(int a,int b){return mul[a*g+b];}
// add x to sheet i; false on a contradiction.
bool add(St& s, int i, int x){
  // new differences within the sheet
  int na=0; int A[64];
  unsigned char tmp[MG]; memset(tmp,0,g);
  for(int t=0;t<s.nD[i];t++){ int d=s.D[i][t]; int a=M(inv_[d],x), b=inv_[a];
    if(a==b) return false;
    if(s.dsame[i][a]||s.dsame[i][b]||tmp[a]||tmp[b]) return false;
    tmp[a]=tmp[b]=1; A[na++]=a; A[na++]=b; }
  int nb=0; int B[32]; unsigned char tmc[MG]; memset(tmc,0,g);
  int o=1-i;
  for(int t=0;t<s.nD[o];t++){ int z=s.D[o][t]; int c = (i==1)? M(inv_[z],x) : M(inv_[x],z);
    if(s.dcross[c]||tmc[c]) return false; tmc[c]=1; B[nb++]=c; }
  if(s.cnt[i][qm[x]]>=Ecap[i][qm[x]]) return false;
  if(s.filled[i][cosOf[i][x]]) return false;
  // update (forb: add only the changes)
  int ndc_old = s.ndc;
  for(int t=0;t<na;t++){ s.dsame[i][A[t]]=1; s.ds[i][s.nds[i]++]=A[t]; }
  for(int t=0;t<nb;t++){ s.dcross[B[t]]=1; s.dc[s.ndc++]=B[t]; }
  for(int t=0;t<s.nD[i];t++){ int d=s.D[i][t]; for(int u=0;u<na;u++) s.forb[i].set(M(d,A[u])); }
  s.D[i][s.nD[i]++]=x; s.cnt[i][qm[x]]++; s.filled[i][cosOf[i][x]]=1;
  s.forb[i].set(x); for(int u=0;u<s.nds[i];u++) s.forb[i].set(M(x,s.ds[i][u]));
  // forb[1] = { d c : d in D_1, c in dcross },  forb[0] = { z c^{-1} : z in D_2, c in dcross }
  for(int t=0;t<s.nD[0];t++){int d=s.D[0][t]; for(int u=0;u<nb;u++) s.forb[1].set(M(d,B[u]));}
  for(int t=0;t<s.nD[1];t++){int z=s.D[1][t]; for(int u=0;u<nb;u++) s.forb[0].set(M(z,inv_[B[u]]));}
  if(i==0){ for(int u=0;u<ndc_old;u++) s.forb[1].set(M(x,s.dc[u])); }
  else    { for(int u=0;u<ndc_old;u++) s.forb[0].set(M(x,inv_[s.dc[u]])); }
  return true;
}
void dfs(const St& s){
  // the (sheet, coset) with the fewest candidates
  int bi=-1,bc=-1,best=1<<30;
  for(int i=0;i<2;i++) for(int c=0;c<ncos[i];c++) if(!s.filled[i][c]){
    int m=0; for(int y:cosEl[i][c]) if(!s.forb[i].get(y) && s.cnt[i][qm[y]]<Ecap[i][qm[y]]) m++;
    if(m<best){best=m;bi=i;bc=c; if(m==0) break;}
    }
  if(bi<0){ sols++; if(!printed){printed=1; printf("first:"); for(int i=0;i<2;i++){for(int t=0;t<s.nD[i];t++)printf(" %d",s.D[i][t]); printf(" |");} printf("\n");} return; }
  nodes++;
  if(best==0) return;
  for(int y:cosEl[bi][bc]) if(!s.forb[bi].get(y) && s.cnt[bi][qm[y]]<Ecap[bi][qm[y]]){
    St t=s; if(!add(t,bi,y)) continue; dfs(t); if(limit_&&sols>=limit_) return; }
}
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); limit_=argc>2?atoll(argv[2]):0;
  if(fscanf(f,"%d %d",&g,&k)!=2) return 2; mul.resize(g*g); for(auto&x:mul) fscanf(f,"%d",&x);
  e_=-1; for(int a=0;a<g;a++){bool ok=true; for(int b=0;b<g;b++) if(M(a,b)!=b){ok=false;break;} if(ok)e_=a;}
  inv_.assign(g,-1); for(int a=0;a<g;a++) for(int b=0;b<g;b++) if(M(a,b)==e_) inv_[a]=b;
  St s; memset(&s,0,sizeof s);
  for(int i=0;i<2;i++){ Nset[i].resize(k); for(auto&x:Nset[i]) fscanf(f,"%d",&x);
    for(int x:Nset[i]) if(x!=e_){ s.dsame[i][x]=1; s.ds[i][s.nds[i]++]=x; }
    for(int a=0;a<g;a++) cosOf[i][a]=-1; ncos[i]=0;
    for(int a=0;a<g;a++) if(cosOf[i][a]<0){ for(int x:Nset[i]){int y=M(a,x); if(cosOf[i][y]>=0){printf("bad coset\n");return 3;} cosOf[i][y]=ncos[i]; cosEl[i][ncos[i]].push_back(y);} ncos[i]++; }
  }
  fscanf(f,"%d",&Q); qm.resize(g); for(auto&x:qm) fscanf(f,"%d",&x);
  for(int i=0;i<2;i++) for(int t=0;t<Q;t++) fscanf(f,"%d",&Ecap[i][t]);
  int tot[2]={0,0}; for(int i=0;i<2;i++) for(int t=0;t<Q;t++) tot[i]+=Ecap[i][t];
  if(tot[0]!=ncos[0]||tot[1]!=ncos[1]){printf("E sum mismatch %d %d %d %d\n",tot[0],tot[1],ncos[0],ncos[1]);return 4;}
  if(!add(s,0,e_)){ printf("solutions 0 nodes 0 (1 not allowed)\n"); return 0; }
  dfs(s);
  printf("solutions %lld%s nodes %lld\n",sols,(limit_&&sols>=limit_)?"+":"",nodes);
}
