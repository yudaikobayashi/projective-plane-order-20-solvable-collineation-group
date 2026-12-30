// Simulated annealing for a GH(n; EA(4)): n x n matrix over {0,1,2,3} (XOR), row 0 and column 0 zero,
// every row balanced, cost = sum over pairs of rows i<l and v of (count of v in row_i XOR row_l  -  n/4)^2.
// usage: sa n seed seconds T0 T1 outfile
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#define N 28
static int n,m; static unsigned char M[N][N]; static int cnt[N][N][4];
static unsigned long long s[2];
static inline unsigned long long rnd(void){unsigned long long a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return s[1]+b;}
static inline double urand(void){return (rnd()>>11)*(1.0/9007199254740992.0);}
static long long cost(void){long long c=0;for(int i=0;i<n;i++)for(int l=i+1;l<n;l++)for(int v=0;v<4;v++){int d=cnt[i][l][v]-m;c+=d*d;}return c;}
static void recount(void){for(int i=0;i<n;i++)for(int l=0;l<n;l++){for(int v=0;v<4;v++)cnt[i][l][v]=0;for(int j=0;j<n;j++)cnt[i][l][M[i][j]^M[l][j]]++;}}
int main(int argc,char**argv){
  n=atoi(argv[1]);m=n/4;s[0]=atoll(argv[2])*2654435761ULL+1;s[1]=88172645463325252ULL^s[0];
  double secs=atof(argv[3]),T0=atof(argv[4]),T1=atof(argv[5]);
  for(int k=0;k<20;k++)rnd();
  long long best=1LL<<60; time_t t0=time(0); int restart=0;
  while(difftime(time(0),t0)<secs){
    restart++;
    for(int i=0;i<n;i++){for(int j=0;j<n;j++)M[i][j]=(i==0)?0:(j%4==0?0:j%4);  // balanced: positions 0 mod 4 are 0
      if(i){ for(int j=n-1;j>1;j--){int k=1+rnd()%j; unsigned char t=M[i][j];M[i][j]=M[i][k];M[i][k]=t;} } }
    recount(); long long c=cost(); double per=secs/4.0; time_t r0=time(0); long long it=0; double T=T0;
    while(c>0){
      if((it++&0xfffff)==0){double el=difftime(time(0),r0); if(el>per||difftime(time(0),t0)>=secs)break; T=T0*pow(T1/T0,el/per);}
      int i=1+rnd()%(n-1), j=1+rnd()%(n-1), k=1+rnd()%(n-1);
      unsigned char u=M[i][j], w=M[i][k]; if(u==w)continue;
      int d=0;
      for(int l=0;l<n;l++){ if(l==i)continue; int a=u^M[l][j],b=w^M[l][j],e=w^M[l][k],f=u^M[l][k];
        // column j: a -> b ; column k: e -> f
        int *q=cnt[i][l]; int x;
        x=q[a]-m; d-=x*x; q[a]--; x=q[a]-m; d+=x*x;
        x=q[b]-m; d-=x*x; q[b]++; x=q[b]-m; d+=x*x;
        x=q[e]-m; d-=x*x; q[e]--; x=q[e]-m; d+=x*x;
        x=q[f]-m; d-=x*x; q[f]++; x=q[f]-m; d+=x*x; }
      if(d<=0||urand()<exp(-d/T)){ M[i][j]=w;M[i][k]=u; for(int l=0;l<n;l++)if(l!=i)for(int v=0;v<4;v++)cnt[l][i][v]=cnt[i][l][v]; c+=d; if(c<best){best=c;} }
      else { for(int l=0;l<n;l++){ if(l==i)continue; int a=u^M[l][j],b=w^M[l][j],e=w^M[l][k],f=u^M[l][k]; int*q=cnt[i][l]; q[a]++;q[b]--;q[e]++;q[f]--; } }
    }
    printf("restart %d final cost %lld best %lld iters %lld\n",restart,c,best,it); fflush(stdout);
    if(c==0){ recount(); if(cost()==0){ FILE*f=fopen(argv[6],"w"); for(int i=0;i<n;i++){for(int j=0;j<n;j++)fprintf(f,"%d ",M[i][j]);fprintf(f,"\n");} fclose(f); printf("FOUND, written to %s\n",argv[6]); return 0; } }
  }
  printf("not found; best cost %lld\n",best); return 1; }
