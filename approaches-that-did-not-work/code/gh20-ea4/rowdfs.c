// Randomised depth-first search for rows of a GH(n; EA(4)) (entries 0..3, XOR). Row 0 = 0, column 0 = 0.
// A new row v must satisfy: for every earlier row r (including row 0) and every c, #{j : v_j ^ r_j = c} = n/4.
// usage: rowdfs n seed seconds branch outfile      (prints the largest number of rows reached)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 28
static int n,m,B; static unsigned char R[N][N]; static int best=0; static time_t t0; static double secs; static char*outf;
static unsigned long long s[2];
static inline unsigned long long rnd(void){unsigned long long a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return s[1]+b;}
static int k; static int cnt[N][4]; static unsigned char v[N]; static long long nodes,cap; static int found; static unsigned char cand[64][N]; static int want;
static int colorder[N];
static void col(int t){ // assign column colorder[t]
  if(found>=want||nodes>cap)return; nodes++;
  if(t==n){memcpy(cand[found++],v,n);return;}
  int j=colorder[t]; int perm[4]={0,1,2,3}; for(int a=3;a>0;a--){int b=rnd()%(a+1);int x=perm[a];perm[a]=perm[b];perm[b]=x;}
  for(int a=0;a<4;a++){int w=perm[a]; if(j==0&&w!=0)continue; int ok=1;
    for(int l=0;l<k;l++) if(cnt[l][w^R[l][j]]>=m){ok=0;break;}
    if(!ok)continue;
    for(int l=0;l<k;l++)cnt[l][w^R[l][j]]++; v[j]=w; col(t+1);
    for(int l=0;l<k;l++)cnt[l][w^R[l][j]]--; if(found>=want||nodes>cap)return; }
}
static int rec(int kk){
  if(kk>best){best=kk;printf("rows %d  t=%.0f\n",best,difftime(time(0),t0));fflush(stdout);
    FILE*f=fopen(outf,"w");for(int i=0;i<kk;i++){for(int j=0;j<n;j++)fprintf(f,"%d ",R[i][j]);fprintf(f,"\n");}fclose(f);}
  if(kk==n)return 1; if(difftime(time(0),t0)>secs)return 0;
  k=kk; memset(cnt,0,sizeof cnt); nodes=0; cap=3000000; found=0; want=B;
  for(int j=0;j<n;j++)colorder[j]=j; for(int j=n-1;j>1;j--){int b=1+rnd()%j;int x=colorder[j];colorder[j]=colorder[b];colorder[b]=x;}
  col(0); int f=found; unsigned char loc[64][N]; memcpy(loc,cand,sizeof(cand));
  for(int a=0;a<f;a++){memcpy(R[kk],loc[a],n); if(rec(kk+1))return 1; if(difftime(time(0),t0)>secs)return 0;}
  return 0; }
int main(int argc,char**argv){ n=atoi(argv[1]);m=n/4;s[0]=atoll(argv[2])*2654435761ULL+1;s[1]=88172645463325252ULL^s[0];for(int i=0;i<20;i++)rnd();
  secs=atof(argv[3]);B=atoi(argv[4]);outf=argv[5];t0=time(0);
  while(difftime(time(0),t0)<secs){ memset(R,0,sizeof R); for(int j=0;j<n;j++)R[1][j]=j/m; if(rec(2)){printf("FOUND %d rows\n",n);return 0;} }
  printf("best rows %d\n",best);return 1; }
