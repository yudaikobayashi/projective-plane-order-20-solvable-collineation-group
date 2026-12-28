// brute.cpp -- independent brute force for small groups (no symmetry at all).
// All normalized orthomorphisms (th(e)=e, th bijective, x -> x^-1 th(x) bijective), full graph Orth(G)
// (th ~ ph iff x -> th(x)^-1 ph(x) bijective), |Orth|, |E|, #triangles, clique number.
#include <cstdio>
#include <vector>
#include <algorithm>
#include <windows.h>
using namespace std;
int n; int T[32][32], I[32];
vector<vector<int>> O; vector<int> cur; vector<char> usedv, usedd;
void rec(int x){
  if(x==n){ O.push_back(cur); return; }
  for(int v=0;v<n;v++){ if(usedv[v]) continue; int d=T[I[x]][v]; if(usedd[d]) continue;
    usedv[v]=1; usedd[d]=1; cur[x]=v; rec(x+1); usedv[v]=0; usedd[d]=0; }
}
vector<vector<int>> adj; int best=0;
void bk(vector<int> R, vector<int> P){ // plain recursion, P = candidates (all adjacent to R)
  if((int)R.size()>best) best=R.size();
  for(size_t i=0;i<P.size();i++){ if((int)(R.size()+P.size()-i)<=best) return;
    vector<int> P2; for(size_t j=i+1;j<P.size();j++) if(binary_search(adj[P[i]].begin(),adj[P[i]].end(),P[j])) P2.push_back(P[j]);
    R.push_back(P[i]); bk(R,P2); R.pop_back(); }
}
int main(int argc,char**argv){
  SetPriorityClass(GetCurrentProcess(),IDLE_PRIORITY_CLASS);
  FILE* f=fopen(argv[1],"r"); fscanf(f,"%d",&n); for(int a=0;a<n;a++) for(int b=0;b<n;b++) fscanf(f,"%d",&T[a][b]); fclose(f);
  for(int a=0;a<n;a++) for(int b=0;b<n;b++) if(T[a][b]==0) I[a]=b;
  cur.assign(n,0); usedv.assign(n,0); usedd.assign(n,0); usedv[0]=usedd[0]=1; rec(1);
  size_t N=O.size(); adj.assign(N,{}); long long E=0;
  for(size_t i=0;i<N;i++) for(size_t j=i+1;j<N;j++){ vector<char> s(n,0); bool ok=true;
    for(int x=0;x<n&&ok;x++){ int d=T[I[O[i][x]]][O[j][x]]; if(s[d]) ok=false; s[d]=1; }
    if(ok){ adj[i].push_back(j); adj[j].push_back(i); E++; } }
  for(auto& a:adj) sort(a.begin(),a.end());
  long long tri=0; for(size_t i=0;i<N;i++) for(int j:adj[i]) if((size_t)j>i) for(int k:adj[j]) if(k>j && binary_search(adj[i].begin(),adj[i].end(),k)) tri++;
  vector<int> all(N); for(size_t i=0;i<N;i++) all[i]=i; if(N) bk({},all);
  printf("brute %s: |Orth|=%zu |E|=%lld triangles=%lld omega=%d\n",argv[1],N,E,tri,best);
}
