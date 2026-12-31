// repcheck.cpp -- independent check of Z.reps, using the operations on 3-row difference matrices directly
// (any permutation of the 3 rows; left-multiply columns so row 0 = e; right-multiply rows so a chosen column c = e; relabel columns by row 1; Aut).
// (version for Z2^2 x Z5) Checks: the group is Z2^2 x Z5; every record is a normalized orthomorphism; records strictly increasing;
// every record is lex-min among its 6*20*|Aut| images; sum of |W|/stab. If the sum equals |Orth(G)|, the records are one per orbit and miss none.
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <array>
#include <cstdint>
#include <windows.h>
using namespace std; typedef uint8_t u8;
int n; u8 M[20][20], I[20];
int main(int c_,char** v_){ SetPriorityClass(GetCurrentProcess(),IDLE_PRIORITY_CLASS); if(c_<3) return 2;
  FILE* f=fopen(v_[1],"r"); if(fscanf(f,"%d",&n)!=1||n!=20) return 2; for(auto& r:M) for(auto& x:r){ int t; if(fscanf(f,"%d",&t)!=1) return 2; x=t; } fclose(f);
  for(int a=0;a<20;a++) for(int b=0;b<20;b++){ if(M[a][b]==0) I[a]=b; for(int c=0;c<20;c++) if(M[M[a][b]][c]!=M[a][M[b][c]]){ puts("not associative"); return 1; } }
  auto ord=[&](int a){ int k=1,x=a; while(x){ x=M[x][a]; k++; } return k; };
  int c2=0,c5=0,c10=0; for(int a=0;a<20;a++){ for(int b=0;b<20;b++) if(M[a][b]!=M[b][a]){ puts("not abelian"); return 1; } int o=ord(a); c2+=o==2; c5+=o==5; c10+=o==10; }
  if(c2!=3||c5!=4||c10!=12){ puts("not Z2^2 x Z5"); return 1; }
  // every element is u*w, u in {0,p,q,pq}, w = r^i (r of order 5). automorphisms: (p,q) -> ordered pair of different involutions, r -> element of order 5
  int p=-1,q=-1,r=-1; for(int a=1;a<20;a++){ if(ord(a)==2){ if(p<0) p=a; else if(q<0) q=a; } if(ord(a)==5&&r<0) r=a; }
  vector<array<u8,20>> A, Ai;
  for(int p2=1;p2<20;p2++) for(int q2=1;q2<20;q2++) for(int r2=1;r2<20;r2++){ if(ord(p2)!=2||ord(q2)!=2||p2==q2||ord(r2)!=5) continue; array<u8,20> a{},b{};
    for(int e=0;e<2;e++) for(int g=0;g<2;g++){ int x=M[e?p:0][g?q:0], y=M[e?p2:0][g?q2:0]; for(int i=0;i<5;i++){ a[x]=y; x=M[x][r]; y=M[y][r2]; } }
    for(int x=0;x<20;x++) b[a[x]]=x; for(int x=0;x<20;x++) for(int y=0;y<20;y++) if(a[M[x][y]]!=M[a[x]][a[y]]||b[a[x]]!=x){ puts("bad aut"); return 1; } A.push_back(a); Ai.push_back(b); }
  const int W=120*(int)A.size(); printf("group ok: Z2^2 x Z5, |Aut|=%zu |W|=%d\n",A.size(),W);
  f=fopen(v_[2],"rb"); u8 rec[32],prev[20]={0}; long long cnt=0,sum=0; int P[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
  while(fread(rec,1,32,f)==32){ u8 R[3][20]; for(int x=0;x<20;x++){ R[0][x]=0; R[1][x]=x; R[2][x]=rec[x]; }
    uint32_t s1=0,s2=0; for(int x=0;x<20;x++){ if(rec[x]>=20) return 1; s1|=1u<<rec[x]; s2|=1u<<M[I[x]][rec[x]]; } if(rec[0]||s1!=0xFFFFF||s2!=0xFFFFF){ printf("record %lld not an orthomorphism\n",cnt); return 1; }
    if(cnt&&memcmp(prev,rec,20)>=0){ printf("record %lld not increasing\n",cnt); return 1; } memcpy(prev,rec,20);
    int stab=0; for(auto& p:P){ u8 b1[20],b2[20]; for(int x=0;x<20;x++){ u8 q=I[R[p[0]][x]]; b1[x]=M[q][R[p[1]][x]]; b2[x]=M[q][R[p[2]][x]]; }
      for(int c=0;c<20;c++){ u8 t[20]; u8 e1=I[b1[c]], e2=I[b2[c]]; for(int x=0;x<20;x++) t[M[b1[x]][e1]]=M[b2[x]][e2];
        for(size_t a=0;a<A.size();a++){ int z=1; for(;z<20;z++){ u8 y=A[a][t[Ai[a][z]]]; if(y!=rec[z]){ if(y<rec[z]){ printf("record %lld not lex-min\n",cnt); return 1; } break; } } if(z==20) stab++; } } }
    uint32_t st; memcpy(&st,rec+28,4); if((int)st!=stab||W%stab){ printf("record %lld stab %d vs file %u\n",cnt,stab,st); return 1; } sum+=W/stab; cnt++; }
  printf("records=%lld all orthomorphisms, strictly increasing, lex-min; sum of orbit sizes=%lld (expected |Orth(Z2^2xZ5)|=34864619520) %s\n",cnt,sum,sum==34864619520LL?"OK":"MISMATCH"); return 0; }
