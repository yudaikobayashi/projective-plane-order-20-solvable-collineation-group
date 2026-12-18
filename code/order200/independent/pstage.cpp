// The P-orbit stage for |G|=200, counted independently from the specification (the images in S of the four equations, notes/order200.md §2-3).
// Builds the multiplication table of S (order 8) internally. W1,W2,V1,V2 run over all subgroups of order 4 containing all involutions (for Q8: 3^4 = 81 combinations).
// E_ij in N[S], coefficients 0..5, sum 10.
//  rows:    E_i1^{-1}E_i1 + E_i2^{-1}E_i2 = 20 + 25S - 5W_i ;  E_11^{-1}E_21 + E_12^{-1}E_22 = 25S
//  columns: E_1j E_1j^{-1} + E_2j E_2j^{-1} = 20 + 25S - 5V_j ;  E_11 E_12^{-1} + E_21 E_22^{-1} = 25S
//  (X^{-1}Y)(g) = sum_x X(x) Y(xg) ;  (X Y^{-1})(g) = sum_y X(gy) Y(y)
#include <cstdio>
#include <cstring>
#include <vector>
#include <map>
#include <array>
#include <set>
#include <string>
using namespace std;
typedef array<int,8> V8;
int M[8][8], e0, inv8[8];
void build(const string& nm){
  if(nm=="Z8"){ for(int a=0;a<8;a++)for(int b=0;b<8;b++)M[a][b]=(a+b)%8; }
  else if(nm=="Z4xZ2"){ for(int x=0;x<8;x++)for(int y=0;y<8;y++){int a=x/2,b=x%2,c=y/2,d=y%2; M[x][y]=2*((a+c)%4)+((b+d)%2);} }
  else { // Q8: 0..7 = 1,i,j,k,-1,-i,-j,-k  (quaternion units)
    int t[4][4][2]={ // [p][q] -> (unit, sign) for p,q in {1,i,j,k}
      {{0,0},{1,0},{2,0},{3,0}},
      {{1,0},{0,1},{3,0},{2,1}},
      {{2,0},{3,1},{0,1},{1,0}},
      {{3,0},{2,0},{1,1},{0,1}}};
    for(int x=0;x<8;x++)for(int y=0;y<8;y++){int p=x%4,sp=x/4,q=y%4,sq=y/4; int u=t[p][q][0], s=(t[p][q][1]+sp+sq)%2; M[x][y]=u+4*s;}
  }
  for(int i=0;i<8;i++){bool ok=true;for(int j=0;j<8;j++)if(M[i][j]!=j)ok=false; if(ok)e0=i;}
  for(int i=0;i<8;i++)for(int j=0;j<8;j++)if(M[i][j]==e0)inv8[i]=j;
  // associativity
  for(int a=0;a<8;a++)for(int b=0;b<8;b++)for(int c=0;c<8;c++) if(M[M[a][b]][c]!=M[a][M[b][c]]){printf("not assoc\n");exit(1);}
}
V8 Rm(const V8&X,const V8&Y){V8 r{};for(int g=0;g<8;g++){int s=0;for(int x=0;x<8;x++)s+=X[x]*Y[M[x][g]];r[g]=s;}return r;}
V8 Lm(const V8&X,const V8&Y){V8 r{};for(int g=0;g<8;g++){int s=0;for(int y=0;y<8;y++)s+=X[M[g][y]]*Y[y];r[g]=s;}return r;}
int main(int argc,char**argv){
  string nm=argv[1]; const char* dump = argc>2? argv[2]:nullptr; build(nm);
  vector<int> invs; for(int h=0;h<8;h++) if(h!=e0 && M[h][h]==e0) invs.push_back(h);
  set<vector<int>> subs;
  for(int a=0;a<8;a++)for(int b=0;b<8;b++){ vector<char> in(8,0); in[e0]=1; bool ch=true; in[a]=in[b]=1;
    while(ch){ch=false;for(int x=0;x<8;x++)if(in[x])for(int y=0;y<8;y++)if(in[y]&&!in[M[x][y]]){in[M[x][y]]=1;ch=true;}}
    vector<int> H; for(int x=0;x<8;x++)if(in[x])H.push_back(x); if(H.size()==4){ bool ok=true; for(int t:invs){bool f=false;for(int h:H)if(h==t)f=true; if(!f)ok=false;} if(ok) subs.insert(H);} }
  vector<vector<int>> S(subs.begin(),subs.end());
  printf("%s: subgroups of order 4 containing all involutions: %zu\n", nm.c_str(), S.size());
  vector<V8> C; V8 c{}; 
  for(int a0=0;a0<6;a0++)for(int a1=0;a1<6;a1++)for(int a2=0;a2<6;a2++)for(int a3=0;a3<6;a3++)for(int a4=0;a4<6;a4++)for(int a5=0;a5<6;a5++)for(int a6=0;a6<6;a6++){int a7=10-a0-a1-a2-a3-a4-a5-a6; if(a7<0||a7>5)continue; C.push_back({a0,a1,a2,a3,a4,a5,a6,a7});}
  int n=C.size(); vector<V8> RR(n),LL(n); map<V8,vector<int>> byR,byL;
  for(int t=0;t<n;t++){RR[t]=Rm(C[t],C[t]);LL[t]=Lm(C[t],C[t]);byR[RR[t]].push_back(t);byL[LL[t]].push_back(t);}
  auto T=[&](const vector<int>&H){V8 r; for(int g=0;g<8;g++){r[g]=25+(g==e0?20:0); for(int h:H) if(h==g) r[g]-=5;} return r;};
  FILE* fd = dump? fopen(dump,"w"):nullptr; long long total=0;
  for(size_t w1=0;w1<S.size();w1++)for(size_t w2=0;w2<S.size();w2++)for(size_t v1=0;v1<S.size();v1++)for(size_t v2=0;v2<S.size();v2++){
    V8 TW1=T(S[w1]),TW2=T(S[w2]),TV1=T(S[v1]),TV2=T(S[v2]); long long cnt=0;
    for(int a=0;a<n;a++){
      V8 k12; for(int g=0;g<8;g++)k12[g]=TW1[g]-RR[a][g]; auto it12=byR.find(k12); if(it12==byR.end())continue;
      V8 k21; for(int g=0;g<8;g++)k21[g]=TV1[g]-LL[a][g]; auto it21=byL.find(k21); if(it21==byL.end())continue;
      for(int b:it12->second){ // E12
        V8 k22L; for(int g=0;g<8;g++)k22L[g]=TV2[g]-LL[b][g];
        V8 cc1=Lm(C[a],C[b]);
        for(int d:it21->second){ // E21
          V8 k22R; for(int g=0;g<8;g++)k22R[g]=TW2[g]-RR[d][g]; auto it22=byR.find(k22R); if(it22==byR.end())continue;
          V8 cr1=Rm(C[a],C[d]);
          for(int f:it22->second){ if(LL[f]!=k22L) continue; V8 cr2=Rm(C[b],C[f]), cc2=Lm(C[d],C[f]); bool ok=true;
            for(int g=0;g<8&&ok;g++) if(cr1[g]+cr2[g]!=25||cc1[g]+cc2[g]!=25) ok=false;
            if(!ok)continue; cnt++;
            if(fd){ for(int t: {a,b,d,f}) for(int g=0;g<8;g++) fprintf(fd,"%d ",C[t][g]); fprintf(fd,"\n"); }
          }
        }
      }
    }
    auto str=[&](const vector<int>&H){string s="{";for(int h:H)s+=to_string(h)+",";return s+"}";};
    printf("W1=%s W2=%s V1=%s V2=%s : %lld\n",str(S[w1]).c_str(),str(S[w2]).c_str(),str(S[v1]).c_str(),str(S[v2]).c_str(),cnt); fflush(stdout); total+=cnt;
  }
  printf("%s total %lld\n",nm.c_str(),total); if(fd)fclose(fd);
}
