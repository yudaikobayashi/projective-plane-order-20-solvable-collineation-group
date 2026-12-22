// Problem F: psi-invariant partitions of (Z21\0)xZ3 into 4-sets with all mixed differences distinct.
// point (x,k), psi:(x,k)->(4x,k+1). diff of ordered pair ((x,k),(y,l)) = (y-x,k,l).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int porb[63], prot[63]; int orep[20][3]; // orbit o, rotation r -> point id x*3+k
int dorb[21*9]; // diff id d*9+k*3+l -> orbit
int PM=1,PR=0; int nblk; typedef struct { int o[4], r[4]; unsigned pm; unsigned long long dm; } Blk; Blk *B;
int *byfirst[20], nby[20];
long long nsol=0; int sel[5]; FILE *fo;
void rec(int dep, unsigned pm, unsigned long long dm){
  if(dep==5){ nsol++; if(fo){ for(int i=0;i<5;i++){Blk*b=&B[sel[i]]; for(int j=0;j<4;j++){int p=orep[b->o[j]][b->r[j]]; fprintf(fo,"%d.%d ",p/3,p%3);} fprintf(fo,"| ");} fprintf(fo,"\n");} return; }
  int o=0; while(pm>>o&1) o++;
  for(int i=0;i<nby[o];i++){ if(dep==0){ if(i%PM!=PR) continue; if(i%100<PM){fprintf(stderr,"L0 %d/%d sols %lld\n",i,nby[o],nsol);fflush(fo);} } Blk*b=&B[byfirst[o][i]]; if((b->pm&pm)||(b->dm&dm)) continue; sel[dep]=byfirst[o][i]; rec(dep+1,pm|b->pm,dm|b->dm); }
}
int main(int argc,char**argv){
  int no=0; memset(porb,-1,sizeof porb);
  for(int x=1;x<21;x++)for(int k=0;k<3;k++){int p=x*3+k; if(porb[p]>=0)continue; int q=p; for(int r=0;r<3;r++){porb[q]=no;prot[q]=r;orep[no][r]=q; int qx=q/3,qk=q%3; q=((4*qx)%21)*3+(qk+1)%3;} no++;}
  int nd=0; memset(dorb,-1,sizeof dorb);
  for(int d=1;d<21;d++)for(int k=0;k<3;k++)for(int l=0;l<3;l++){int id=d*9+k*3+l; if(dorb[id]>=0)continue; int dd=d,kk=k,ll=l; for(int r=0;r<3;r++){dorb[dd*9+kk*3+ll]=nd; dd=dd*4%21;kk=(kk+1)%3;ll=(ll+1)%3;} nd++;}
  fprintf(stderr,"point orbits %d diff orbits %d\n",no,nd);
  B=malloc(sizeof(Blk)*200000); nblk=0;
  for(int a=0;a<20;a++)for(int b=a+1;b<20;b++)for(int c=b+1;c<20;c++)for(int d=c+1;d<20;d++)
   for(int rr=0;rr<27;rr++){ Blk t; t.o[0]=a;t.o[1]=b;t.o[2]=c;t.o[3]=d; t.r[0]=0;t.r[1]=rr%3;t.r[2]=rr/3%3;t.r[3]=rr/9;
     int p[4]; for(int j=0;j<4;j++)p[j]=orep[t.o[j]][t.r[j]];
     unsigned long long dm=0; int ok=1;
     for(int i=0;i<4&&ok;i++)for(int j=0;j<4;j++){ if(i==j)continue; int d0=(p[j]/3-p[i]/3+21)%21; if(d0==0){ok=0;break;} int id=dorb[d0*9+(p[i]%3)*3+p[j]%3]; if(dm>>id&1){ok=0;break;} dm|=1ULL<<id; }
     if(!ok)continue; t.dm=dm; t.pm=(1u<<a)|(1u<<b)|(1u<<c)|(1u<<d); B[nblk++]=t; }
  fprintf(stderr,"base blocks %d\n",nblk);
  for(int o=0;o<20;o++){byfirst[o]=malloc(sizeof(int)*nblk);nby[o]=0;}
  for(int i=0;i<nblk;i++)byfirst[B[i].o[0]][nby[B[i].o[0]]++]=i;
  fo=argc>1?fopen(argv[1],"w"):NULL; if(argc>3){PM=atoi(argv[2]);PR=atoi(argv[3]);}
  rec(0,0,0); printf("solutions %lld\n",nsol); return 0; }
