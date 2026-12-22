// Problem F via DLX with MRV. usage: famd out PM PR [lo hi]   (first-level options i with i%PM==PR, lo<=i<hi)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int orep[20][3], porb[63], dorb[189];
#define NI 80
#define MAXO 90000
int L[NI+1+MAXO*16], R_[NI+1+MAXO*16], U[NI+1+MAXO*16], Dn[NI+1+MAXO*16], Cc[NI+1+MAXO*16], Sz[NI+1], optof[NI+1+MAXO*16];
int *keymap; int minnorm[MAXO]; int cur0;
int nn; int bo[MAXO][4], br[MAXO][4]; int nopt=0;
long long nsol=0, nodes=0; int sel[5]; FILE*fo; int PM=1,PR=0,lo=0,hi=1<<30;
static void cover(int c){ L[R_[c]]=L[c]; R_[L[c]]=R_[c]; for(int i=Dn[c];i!=c;i=Dn[i]) for(int j=R_[i];j!=i;j=R_[j]){ U[Dn[j]]=U[j]; Dn[U[j]]=Dn[j]; Sz[Cc[j]]--; } }
static void uncover(int c){ for(int i=U[c];i!=c;i=U[i]) for(int j=L[i];j!=i;j=L[j]){ Sz[Cc[j]]++; U[Dn[j]]=j; Dn[U[j]]=j; } L[R_[c]]=c; R_[L[c]]=c; }
void rec(int dep){
  nodes++;
  if(R_[0]==0){ nsol++; for(int i=0;i<5;i++){int b=sel[i]; for(int j=0;j<4;j++){int p=orep[bo[b][j]][br[b][j]]; fprintf(fo,"%d.%d ",p/3,p%3);} fprintf(fo,"| ");} fprintf(fo,"\n"); return; }
  int c=R_[0], s=Sz[c];
  if(dep==0) c=1; else { for(int j=R_[0];j!=0;j=R_[j]) if(Sz[j]<s){s=Sz[j];c=j;} if(s==0) return; }
  cover(c); int idx=0;
  for(int r=Dn[c];r!=c;r=Dn[r],idx++){
    if(dep==0){ if(idx%PM!=PR||idx<lo||idx>=hi) continue; if(minnorm[optof[r]]<idx){fprintf(fo,"DONE %d\n",idx);continue;} cur0=idx; }
    else if(minnorm[optof[r]]<cur0) continue;
    sel[dep]=optof[r];
    for(int j=R_[r];j!=r;j=R_[j]) cover(Cc[j]);
    rec(dep+1);
    for(int j=L[r];j!=r;j=L[j]) uncover(Cc[j]);
    if(dep==0){ fprintf(fo,"DONE %d\n",idx); fflush(fo); fprintf(stderr,"L0 %d sols %lld nodes %lld\n",idx,nsol,nodes); }
  }
  uncover(c);
}
int main(int argc,char**argv){
  int no=0; memset(porb,-1,sizeof porb);
  for(int x=1;x<21;x++)for(int k=0;k<3;k++){int p=x*3+k; if(porb[p]>=0)continue; int q=p; for(int r=0;r<3;r++){porb[q]=no;orep[no][r]=q; int qx=q/3,qk=q%3; q=((4*qx)%21)*3+(qk+1)%3;} no++;}
  int nd=0; memset(dorb,-1,sizeof dorb);
  for(int d=1;d<21;d++)for(int k=0;k<3;k++)for(int l=0;l<3;l++){int id=d*9+k*3+l; if(dorb[id]>=0)continue; int dd=d,kk=k,ll=l; for(int r=0;r<3;r++){dorb[dd*9+kk*3+ll]=nd; dd=dd*4%21;kk=(kk+1)%3;ll=(ll+1)%3;} nd++;}
  for(int i=0;i<=NI;i++){L[i]=i-1;R_[i]=i+1;U[i]=Dn[i]=i;Sz[i]=0;Cc[i]=i;} L[0]=NI;R_[NI]=0; nn=NI+1;
  for(int a=0;a<20;a++)for(int b=a+1;b<20;b++)for(int c=b+1;c<20;c++)for(int d=c+1;d<20;d++)
   for(int rr=0;rr<27;rr++){ int o[4]={a,b,c,d}, r[4]={0,rr%3,rr/3%3,rr/9};
     int p[4]; for(int j=0;j<4;j++)p[j]=orep[o[j]][r[j]];
     int items[16],ni=0; unsigned long long dm=0; int ok=1;
     for(int j=0;j<4;j++)items[ni++]=1+o[j];
     for(int i=0;i<4&&ok;i++)for(int j=0;j<4;j++){ if(i==j)continue; int d0=(p[j]/3-p[i]/3+21)%21; if(d0==0){ok=0;break;} int id=dorb[d0*9+(p[i]%3)*3+p[j]%3]; if(dm>>id&1){ok=0;break;} dm|=1ULL<<id; items[ni++]=21+id; }
     if(!ok)continue; for(int j=0;j<4;j++){bo[nopt][j]=o[j];br[nopt][j]=r[j];}
     int first=nn; for(int j=0;j<16;j++){ int c2=items[j]; Cc[nn]=c2; optof[nn]=nopt; U[nn]=U[c2]; Dn[nn]=c2; Dn[U[c2]]=nn; U[c2]=nn; Sz[c2]++; L[nn]=nn-1; R_[nn]=nn+1; nn++; }
     L[first]=nn-1; R_[nn-1]=first; nopt++; }
  fprintf(stderr,"options %d\n",nopt);
  keymap=malloc(sizeof(int)*160000*27); memset(keymap,-1,sizeof(int)*160000*27);
  for(int b=0;b<nopt;b++){ int k=((bo[b][0]*20+bo[b][1])*20+bo[b][2])*20+bo[b][3]; keymap[k*27+br[b][1]+3*br[b][2]+9*br[b][3]]=b; }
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
  fo=fopen(argv[1],"a"); if(argc>3){PM=atoi(argv[2]);PR=atoi(argv[3]);} if(argc>5){lo=atoi(argv[4]);hi=atoi(argv[5]);}
  { int *ord=malloc(sizeof(int)*nopt); int *dead=calloc(nopt,sizeof(int));
    for(int idx=0;idx<16751;idx++){
      if(idx<lo||idx>=hi) continue;
      // delete options with minnorm<idx (not yet deleted)
      for(int b=0;b<nopt;b++) if(!dead[b]&&minnorm[b]<idx){ dead[b]=1; int n0=NI+1+16*b; for(int j=n0;j<n0+16;j++){ U[Dn[j]]=U[j]; Dn[U[j]]=Dn[j]; Sz[Cc[j]]--; } }
      if(idx%PM!=PR) continue;
      if(minnorm[idx]<idx){ fprintf(fo,"DONE %d\n",idx); continue; }
      int r=NI+1+16*idx; cur0=idx; sel[0]=idx;
      cover(1); for(int j=R_[r];j!=r;j=R_[j]) cover(Cc[j]);
      rec(1);
      for(int j=L[r];j!=r;j=L[j]) uncover(Cc[j]); uncover(1);
      fprintf(fo,"DONE %d\n",idx); fflush(fo); fprintf(stderr,"L0 %d sols %lld nodes %lld\n",idx,nsol,nodes);
    } }
  fprintf(fo,"END sols %lld nodes %lld\n",nsol,nodes); fclose(fo); return 0; }
