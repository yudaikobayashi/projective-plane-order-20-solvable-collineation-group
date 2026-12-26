// audit: cross-check of the 320 classes of Program 1 (orbb_u.txt) and Program 2 (b_m9_v2.txt.perm)
// canonical forms under G1 = <perms, swapR*neg, swapC*neg>, G2 = <perms, swapR, swapC>, Gfull = <perms, swapR, swapC, neg>
#include <bits/stdc++.h>
using namespace std;
const int n=10; typedef array<unsigned char,100> Enc;
struct Rec{int S[n][n],D[n][n];};
static void canon(const Rec&r, Enc out[2][2][2]){
  for(int sr=0;sr<2;sr++)for(int sc=0;sc<2;sc++)for(int sg=0;sg<2;sg++){
    int M[n][n];
    for(int i=0;i<n;i++)for(int j=0;j<n;j++){int ii=(sr&&i<2)?1-i:i,jj=(sc&&j<2)?1-j:j; M[i][j]=r.S[ii][jj]*16+((sg?-1:1)*r.D[ii][jj]+8);}
    Enc best; best.fill(255); int p[8]={2,3,4,5,6,7,8,9};
    do{ array<unsigned char,10> cols[n];
      for(int j=0;j<n;j++){cols[j][0]=M[0][j];cols[j][1]=M[1][j];for(int k=0;k<8;k++)cols[j][2+k]=M[p[k]][j];}
      sort(cols+2,cols+n); Enc e; for(int j=0;j<n;j++)for(int i=0;i<n;i++)e[j*10+i]=cols[j][i];
      if(e<best)best=e;
    }while(next_permutation(p,p+8));
    out[sr][sc][sg]=best;
  }
}
int main(int argc,char**argv){
  vector<Rec> P1,P2; char line[5000];
  FILE*f=fopen(argv[1],"r");
  while(fgets(line,sizeof line,f)){ if(line[0]!='S')continue; Rec r; for(int i=0;i<n;i++){fgets(line,sizeof line,f);char*p=line;for(int j=0;j<n;j++)r.S[i][j]=strtol(p,&p,10);while(*p==' '||*p=='|')p++;for(int j=0;j<n;j++)r.D[i][j]=strtol(p,&p,10);} P1.push_back(r);} fclose(f);
  f=fopen(argv[2],"r");
  while(fgets(line,sizeof line,f)){ Rec r; char*p=line; int ok=1; for(int k=0;k<200;k++){ while(*p==','||*p==' ')p++; char*q; long v=strtol(p,&q,10); if(q==p){ok=0;break;} p=q; if(k<100)r.S[k/10][k%10]=v; else r.D[(k-100)/10][(k-100)%10]=v;} if(ok)P2.push_back(r);} fclose(f);
  printf("P1 %zu P2 %zu\n",P1.size(),P2.size());
  set<Enc> g1[2],g2[2],gf[2];
  for(int w=0;w<2;w++){ auto&V=w?P2:P1; for(auto&r:V){ Enc c[2][2][2]; canon(r,c);
     Enc a; a.fill(255); for(int sr=0;sr<2;sr++)for(int sc=0;sc<2;sc++) a=min(a,c[sr][sc][sr^sc]); g1[w].insert(a);
     a.fill(255); for(int sr=0;sr<2;sr++)for(int sc=0;sc<2;sc++) a=min(a,c[sr][sc][0]); g2[w].insert(a);
     a.fill(255); for(int sr=0;sr<2;sr++)for(int sc=0;sc<2;sc++)for(int sg=0;sg<2;sg++) a=min(a,c[sr][sc][sg]); gf[w].insert(a);
  } }
  for(int w=0;w<2;w++) printf("P%d: classes under G1 %zu, under G2 %zu, under Gfull %zu\n",w+1,g1[w].size(),g2[w].size(),gf[w].size());
  printf("G1 sets equal: %d, G2 sets equal: %d, Gfull sets equal: %d\n",(int)(g1[0]==g1[1]),(int)(g2[0]==g2[1]),(int)(gf[0]==gf[1]));
}
