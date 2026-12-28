// repcheck.cpp -- independent check of d20.reps, using the operations on 3-row difference matrices directly
// (any permutation of the 3 rows; left-multiply columns so row 0 = e; right-multiply rows so a chosen column c = e; relabel columns by row 1; Aut).
// Checks: the group is dihedral of order 20; every record is a normalized orthomorphism; records strictly increasing;
// every record is lex-min among its 6*20*|Aut| images; sum of |W|/stab. If the sum equals |Orth(D20)|, the records are one per orbit and miss none.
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
  int r=-1,s=-1; for(int a=1;a<20&&r<0;a++) if(ord(a)==10) r=a; vector<int> pw{0}; for(int i=1;i<10;i++) pw.push_back(M[pw.back()][r]);
  for(int a=1;a<20&&s<0;a++){ bool in=false; for(int p:pw) in|=p==a; if(!in&&ord(a)==2&&M[M[a][r]][a]==I[r]) s=a; } if(r<0||s<0){ puts("not dihedral"); return 1; }
  vector<array<u8,20>> A, Ai; // automorphisms r^i s^j -> r^(ui) (r^t s)^j
  for(int u:{1,3,7,9}) for(int t=0;t<10;t++){ array<u8,20> a{},b{}; for(int i=0;i<10;i++){ a[pw[i]]=pw[u*i%10]; a[M[pw[i]][s]]=M[pw[(u*i+t)%10]][s]; } for(int x=0;x<20;x++) b[a[x]]=x;
    for(int x=0;x<20;x++) for(int y=0;y<20;y++) if(a[M[x][y]]!=M[a[x]][a[y]]){ puts("bad aut"); return 1; } A.push_back(a); Ai.push_back(b); }
  printf("group ok: dihedral of order 20, |Aut|=%zu\n",A.size());
  f=fopen(v_[2],"rb"); u8 rec[32],prev[20]={0}; long long cnt=0,sum=0; int P[6][3]={{0,1,2},{0,2,1},{1,0,2},{1,2,0},{2,0,1},{2,1,0}};
  while(fread(rec,1,32,f)==32){ u8 R[3][20]; for(int x=0;x<20;x++){ R[0][x]=0; R[1][x]=x; R[2][x]=rec[x]; }
    uint32_t s1=0,s2=0; for(int x=0;x<20;x++){ if(rec[x]>=20) return 1; s1|=1u<<rec[x]; s2|=1u<<M[I[x]][rec[x]]; } if(rec[0]||s1!=0xFFFFF||s2!=0xFFFFF){ printf("record %lld not an orthomorphism\n",cnt); return 1; }
    if(cnt&&memcmp(prev,rec,20)>=0){ printf("record %lld not increasing\n",cnt); return 1; } memcpy(prev,rec,20);
    int stab=0; for(auto& p:P){ u8 b1[20],b2[20]; for(int x=0;x<20;x++){ u8 q=I[R[p[0]][x]]; b1[x]=M[q][R[p[1]][x]]; b2[x]=M[q][R[p[2]][x]]; }
      for(int c=0;c<20;c++){ u8 t[20]; u8 e1=I[b1[c]], e2=I[b2[c]]; for(int x=0;x<20;x++) t[M[b1[x]][e1]]=M[b2[x]][e2];
        for(size_t a=0;a<A.size();a++){ int z=1; for(;z<20;z++){ u8 y=A[a][t[Ai[a][z]]]; if(y!=rec[z]){ if(y<rec[z]){ printf("record %lld not lex-min\n",cnt); return 1; } break; } } if(z==20) stab++; } } }
    uint32_t st; memcpy(&st,rec+28,4); if((int)st!=stab||4800%stab){ printf("record %lld stab %d vs file %u\n",cnt,stab,st); return 1; } sum+=4800/stab; cnt++; }
  printf("records=%lld all orthomorphisms, strictly increasing, lex-min; sum of orbit sizes=%lld (expected |Orth(D20)|=7043328000) %s\n",cnt,sum,sum==7043328000LL?"OK":"MISMATCH"); return 0; }
