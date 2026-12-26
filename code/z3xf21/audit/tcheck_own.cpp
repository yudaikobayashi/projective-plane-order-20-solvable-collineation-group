// audit: own check of condition T(g) for all solutions F (raw_own.txt: 15 blocks x 4 point ids x*3+k), D' = D and D' = -D.
// T(g), g in {0} u U, U = Z21 \ (D' u {0}): choose for every t in ({0} u U)\{g} a block C_{j_t} such that the translates
// C_{j_t}+t are pairwise disjoint and avoid column g (then they partition the 60 free points with x != g).
// Algorithm (different from critt.c): exact cover, depth-first, branching on the uncovered point with the fewest tangents left.
#include <bits/stdc++.h>
using namespace std; typedef unsigned long long u64;
int main(int argc,char**argv){
  FILE*f=fopen(argv[1],"r"); int Dsets[2][5]={{3,6,7,12,14},{18,15,14,9,7}};
  long long nF=0, cntAny[2]={0,0}, cntG0[2]={0,0}, cntU[2]={0,0}; int pts[60];
  for(;;){ bool ok=true; for(int i=0;i<60;i++) if(fscanf(f,"%d",&pts[i])!=1){ok=false;break;} if(!ok)break; nF++;
    u64 tr[15][21]; int xs[15][21][4];
    for(int j=0;j<15;j++)for(int t=0;t<21;t++){ u64 m=0; for(int i=0;i<4;i++){int p=pts[j*4+i]; int x=(p/3+t)%21; xs[j][t][i]=x; m|=1ULL<<(x*3+p%3);} tr[j][t]=m; }
    for(int w=0;w<2;w++){ bool inD[21]={0}; for(int i=0;i<5;i++) inD[Dsets[w][i]]=true;
      bool any=false, g0=false, anyU=false;
      for(int g=0;g<21;g++){ if(inD[g]) continue;
        // exact cover: items = 15 values of t and the 60 points with x != g; option (j,t) = translate C_j + t avoiding column g.
        // branch on the item (a value t, or a point) with the fewest remaining options.
        u64 colg=7ULL<<(3*g); u64 allpts=0; for(int x=0;x<21;x++) if(x!=g) allpts|=7ULL<<(3*x);
        vector<pair<u64,int>> opts; unsigned tmask=0;
        for(int t=0;t<21;t++){ if(inD[t]||t==g) continue; tmask|=1u<<t; for(int j=0;j<15;j++) if(!(tr[j][t]&colg)) opts.push_back({tr[j][t],t}); }
        function<bool(const vector<pair<u64,int>>&,u64,unsigned)> rec2=[&](const vector<pair<u64,int>>&O,u64 cov,unsigned ut)->bool{
          if(ut==tmask) return cov==allpts;
          int cp[64]={0}, ct[21]={0};
          for(auto&o:O){ u64 m=o.first; while(m){cp[__builtin_ctzll(m)]++; m&=m-1;} ct[o.second]++; }
          int best=1<<30, bi=-1; bool ist=false;
          for(int t=0;t<21;t++) if((tmask>>t&1)&&!(ut>>t&1)&&ct[t]<best){best=ct[t];bi=t;ist=true;}
          u64 rem=allpts&~cov; while(rem){int p=__builtin_ctzll(rem); rem&=rem-1; if(cp[p]<best){best=cp[p];bi=p;ist=false;}}
          if(best==0) return false;
          for(auto&o:O){ if(ist? o.second!=bi : !(o.first>>bi&1)) continue;
            vector<pair<u64,int>> N; for(auto&c:O) if(!(c.first&o.first)&&c.second!=o.second) N.push_back(c);
            if(rec2(N,cov|o.first,ut|1u<<o.second)) return true; }
          return false; };
        auto rec=[&](int,u64){ return rec2(opts,0,0); };
        if(rec(0,0)){ any=true; if(g==0) g0=true; else anyU=true; }
      }
      cntAny[w]+=any; cntG0[w]+=g0; cntU[w]+=anyU;
    }
  }
  for(int w=0;w<2;w++) printf("D'=%s: F %lld; T(g) holds for some g in U: %lld; T(0) holds: %lld; any g: %lld\n", w?"-D":"D", nF, cntU[w], cntG0[w], cntAny[w]);
}
