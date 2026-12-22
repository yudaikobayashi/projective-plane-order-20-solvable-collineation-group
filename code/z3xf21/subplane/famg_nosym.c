// Problem F, list-filter exact cover with MRV. usage: famg out PM PR [lo hi]. Same options/order/symmetry rule as famd/fame.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned long long u64;
int orep[20][3], porb[63], dorb[189];
#define MAXO 90000
int bo[MAXO][4], br[MAXO][4], minnorm[MAXO], nopt=0; u64 DM[MAXO]; unsigned PMk[MAXO];
int *keymap; long long nsol=0,nodes=0; int sel[5]; FILE*fo; int PM=1,PR=0,lo=0,hi=1<<30;
int *lists[6];
void rec(int dep,int *Lst,int n,unsigned pm,u64 dm){
  nodes++;
  if(dep==5){ nsol++; for(int i=0;i<5;i++){int b=sel[i]; for(int j=0;j<4;j++){int p=orep[bo[b][j]][br[b][j]]; fprintf(fo,"%d.%d ",p/3,p%3);} fprintf(fo,"| ");} fprintf(fo,"\n"); return; }
  if(n<5-dep) return;
  int cp[20]={0}, cd[60]={0};
  for(int i=0;i<n;i++){ int b=Lst[i]; cp[bo[b][0]]++;cp[bo[b][1]]++;cp[bo[b][2]]++;cp[bo[b][3]]++; u64 m=DM[b]; while(m){ cd[__builtin_ctzll(m)]++; m&=m-1; } }
  int best=1<<30, bi=-1, isd=0;
  for(int o=0;o<20;o++) if(!(pm>>o&1)){ if(cp[o]<best){best=cp[o];bi=o;isd=0;} }
  for(int d=0;d<60;d++) if(!(dm>>d&1)){ if(cd[d]<best){best=cd[d];bi=d;isd=1;} }
  if(best==0) return;
  int *N=lists[dep+1];
  for(int i=0;i<n;i++){ int b=Lst[i]; if(isd? !(DM[b]>>bi&1) : !(PMk[b]>>bi&1)) continue;
    int nn=0; u64 d2=DM[b]; unsigned p2=PMk[b];
    for(int k=0;k<n;k++){ int c=Lst[k]; if(!(DM[c]&d2) && !(PMk[c]&p2)) N[nn++]=c; }
    sel[dep]=b; rec(dep+1,N,nn,pm|p2,dm|d2); }
}
int main(int argc,char**argv){
  int no=0; memset(porb,-1,sizeof porb);
  for(int x=1;x<21;x++)for(int k=0;k<3;k++){int p=x*3+k; if(porb[p]>=0)continue; int q=p; for(int r=0;r<3;r++){porb[q]=no;orep[no][r]=q; int qx=q/3,qk=q%3; q=((4*qx)%21)*3+(qk+1)%3;} no++;}
  int nd=0; memset(dorb,-1,sizeof dorb);
  for(int d=1;d<21;d++)for(int k=0;k<3;k++)for(int l=0;l<3;l++){int id=d*9+k*3+l; if(dorb[id]>=0)continue; int dd=d,kk=k,ll=l; for(int r=0;r<3;r++){dorb[dd*9+kk*3+ll]=nd; dd=dd*4%21;kk=(kk+1)%3;ll=(ll+1)%3;} nd++;}
  for(int a=0;a<20;a++)for(int b=a+1;b<20;b++)for(int c=b+1;c<20;c++)for(int d=c+1;d<20;d++)
   for(int rr=0;rr<27;rr++){ int o[4]={a,b,c,d}, r[4]={0,rr%3,rr/3%3,rr/9};
     int p[4]; for(int j=0;j<4;j++)p[j]=orep[o[j]][r[j]];
     u64 dm=0; int ok=1;
     for(int i=0;i<4&&ok;i++)for(int j=0;j<4;j++){ if(i==j)continue; int d0=(p[j]/3-p[i]/3+21)%21; if(d0==0){ok=0;break;} int id=dorb[d0*9+(p[i]%3)*3+p[j]%3]; if(dm>>id&1){ok=0;break;} dm|=1ULL<<id; }
     if(!ok)continue; for(int j=0;j<4;j++){bo[nopt][j]=o[j];br[nopt][j]=r[j];} DM[nopt]=dm; PMk[nopt]=(1u<<a)|(1u<<b)|(1u<<c)|(1u<<d); nopt++; }
  fprintf(stderr,"options %d\n",nopt);
  keymap=malloc(sizeof(int)*160000*27); memset(keymap,-1,sizeof(int)*160000*27);
  for(int b=0;b<nopt;b++){ int k=((bo[b][0]*20+bo[b][1])*20+bo[b][2])*20+bo[b][3]; keymap[k*27+br[b][1]+3*br[b][2]+9*br[b][3]]=b; }
  int nfirst=0; for(int b=0;b<nopt;b++) if(bo[b][0]==0) nfirst++;
  for(int b=0;b<nopt;b++){ int mn=1<<30;
    for(int j=0;j<4;j++){ int p=orep[bo[b][j]][br[b][j]], y=p/3,k=p%3; if(y%3==0||y%7==0) continue;
      int u=1; while(u*y%21!=1) u++; for(int t=0;t<k;t++) u=u*4%21;
      int o[4],r[4]; for(int i=0;i<4;i++){ int q=orep[bo[b][i]][br[b][i]]; int q2=((q/3)*u%21)*3+q%3; o[i]=porb[q2]; int rot=0; while(orep[o[i]][rot]!=q2) rot++; r[i]=rot; }
      for(int i=0;i<4;i++)for(int i2=i+1;i2<4;i2++) if(o[i2]<o[i]){int t=o[i];o[i]=o[i2];o[i2]=t;t=r[i];r[i]=r[i2];r[i2]=t;}
      if(o[0]!=0){fprintf(stderr,"norm bug\n");exit(1);}
      int r0=r[0]; for(int i=0;i<4;i++) r[i]=(r[i]-r0+3)%3;
      int id=keymap[(((o[0]*20+o[1])*20+o[2])*20+o[3])*27+r[1]+3*r[2]+9*r[3]]; if(id<0){fprintf(stderr,"norm missing\n");exit(1);}
      if(id<mn) mn=id; }
    minnorm[b]=mn; }
  if(getenv("NOSYM")) for(int b=0;b<nopt;b++) minnorm[b]=1<<30;
  fo=fopen(argv[1],"a"); if(argc>3){PM=atoi(argv[2]);PR=atoi(argv[3]);} if(argc>5){lo=atoi(argv[4]);hi=atoi(argv[5]);}
  for(int d=0;d<6;d++) lists[d]=malloc(sizeof(int)*nopt);
  for(int idx=0;idx<nfirst;idx++){
    if(idx<lo||idx>=hi||idx%PM!=PR) continue;
    if(minnorm[idx]>=idx){ int n=0; for(int c=0;c<nopt;c++) if(minnorm[c]>=idx && !(DM[c]&DM[idx]) && !(PMk[c]&PMk[idx])) lists[1][n++]=c;
      sel[0]=idx; rec(1,lists[1],n,PMk[idx],DM[idx]); if(idx%20==PR) fprintf(stderr,"L0 %d sols %lld nodes %lld\n",idx,nsol,nodes); }
    fprintf(fo,"DONE %d\n",idx); fflush(fo);
  }
  fprintf(fo,"END sols %lld nodes %lld nfirst %d\n",nsol,nodes,nfirst); fclose(fo); return 0; }
