// row2.cpp -- for every row 1 over H (file rows1_a*.txt) search all rows 2 over H = Z10 x Z5 (element (h, lam)):
//  variables (j, v): v in Z5 not among the residues mod 5 of the cell j of row 1; value (e, lam): h' = crt(v,e), lam.
//  cross: the 40 elements (g, d), g in Z10 - {0,5}, d in Z5, each exactly once as (h'-h, lam'-lam), (h,lam) in cell j of row 1.
//  self : the ordered differences inside the cells of row 2 are all different (each element of H - W at most once).
//  V-block (c >= 0): lam' + c*v' all different on the two cells of the block.
// Output: per input line "R <line> <nodes> <solutions>", solutions as "SOL <line> ...", final "TOTAL lines L solutions S".
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <iostream>
#include <sstream>
typedef unsigned long long u64;
using namespace std;
struct Opt { u64 m; int var, h, lam; };
int nv; vector<Opt> opts; int varcol[20], varv[20]; int asg[20]; // option index or -1
int QQ=5, UU=5, NIT=40; int cc[8]; int item[20][8];
u64 usedS; int usedV[4][5];
long long nodes, nsol; int lineNo; FILE* fs;
static inline int sidx(int g,int d){ return g*UU+d; }
void rec(u64 cov,int nass){
  nodes++;
  if(nass==nv){ if(cov==((1ULL<<NIT)-1)){ nsol++; fprintf(fs,"SOL %d",lineNo); for(int t=0;t<nv;t++) fprintf(fs," %d:%d.%d",varcol[t],opts[asg[t]].h,opts[asg[t]].lam); fprintf(fs,"\n"); fflush(fs);} return; }
  int cnt[64]; memset(cnt,0,sizeof cnt);
  static int stackbuf[21][200]; int* lst=stackbuf[nass]; int nl=0;
  for(size_t i=0;i<opts.size();i++){ const Opt&o=opts[i]; if(asg[o.var]>=0||(o.m&cov)) continue; lst[nl++]=(int)i; u64 m=o.m; while(m){ int b=__builtin_ctzll(m); m&=m-1; cnt[b]++; } }
  int best=-1; for(int b=0;b<NIT;b++) if(!(cov>>b&1)){ if(best<0||cnt[b]<cnt[best]) best=b; }
  int fv=-1; if(best<0){ for(int t=0;t<nv;t++) if(asg[t]<0){ fv=t; break; } }   // all items covered: remaining variables cover nothing (empty cells of row 1; not for n = 20)
  else if(cnt[best]==0) return;
  for(int q=0;q<nl;q++){ const Opt&o=opts[lst[q]]; if(best>=0){ if(!(o.m>>best&1)) continue; } else if(o.var!=fv) continue;
    int j=varcol[o.var]; u64 add=0; bool ok=true;
    for(int t=0;t<nv&&ok;t++){ if(asg[t]<0||varcol[t]!=j) continue; const Opt&p=opts[asg[t]];
      int g=((o.h-p.h)%(2*QQ)+2*QQ)%(2*QQ), d=((o.lam-p.lam)%UU+UU)%UU; u64 b1=1ULL<<sidx(g,d), b2=1ULL<<sidx((2*QQ-g)%(2*QQ),(UU-d)%UU);
      if((usedS|add)&(b1|b2)) ok=false; else add|=b1|b2; }
    int vb=-1,vk=-1;
    if(ok&&cc[j]>=0){ vb=j/2; vk=(o.lam+cc[j]*varv[o.var])%UU; if(usedV[vb][vk]) ok=false; }
    if(!ok) continue;
    usedS|=add; if(vb>=0) usedV[vb][vk]=1; asg[o.var]=lst[q];
    rec(cov|o.m,nass+1);
    asg[o.var]=-1; usedS&=~add; if(vb>=0) usedV[vb][vk]=0; }
}
int main(int argc,char**argv){
  if(argc<3){ fprintf(stderr,"usage: row2 rows1.txt out.sol [first last [q u]]\n"); return 1; }
  if(argc>6){ QQ=atoi(argv[5]); UU=atoi(argv[6]); }
  FILE* f=fopen(argv[1],"r"); fs=fopen(argv[2],"a"); long long first=argc>3?atoll(argv[3]):0, last=argc>4?atoll(argv[4]):(1LL<<60);
  int k=0; for(int g=0;g<2*QQ;g++) for(int d=0;d<UU;d++) item[g][d]=(g%QQ==0)?-1:k++; NIT=k;
  char buf[4096]; lineNo=0; long long tot=0,totnodes=0; long nlines=0;
  while(fgets(buf,sizeof buf,f)){ lineNo++; if(lineNo-1<first||lineNo-1>=last) continue; nlines++;
    string s(buf); size_t p1=s.find('|'), p2=s.find('|',p1+1);
    { istringstream is(s.substr(p1+1,p2-p1-1)); for(int j=0;j<8;j++) is>>cc[j]; }
    vector<vector<pair<int,int> > > row(8); { string rest=s.substr(p2+1); int j=0; size_t st=0; while(j<8){ size_t e=rest.find(';',st); string cell=rest.substr(st,e==string::npos?string::npos:e-st); istringstream is(cell); string tok; while(is>>tok){ int h,l; sscanf(tok.c_str(),"%d.%d",&h,&l); row[j].push_back(make_pair(h,l)); } j++; if(e==string::npos) break; st=e+1; } }
    opts.clear(); nv=0;
    for(int j=0;j<8;j++){ bool has[8]={0,0,0,0,0,0,0,0}; for(size_t t=0;t<row[j].size();t++) has[row[j][t].first%QQ]=true;
      for(int v=0;v<QQ;v++){ if(has[v]) continue; varcol[nv]=j; varv[nv]=v;
        for(int e=0;e<2;e++){ int h2=v+e*QQ;
          for(int lam=0;lam<UU;lam++){ Opt o; o.m=0; o.var=nv; o.h=h2; o.lam=lam; bool good=true;
            for(size_t t=0;t<row[j].size();t++){ int g=((h2-row[j][t].first)%(2*QQ)+2*QQ)%(2*QQ), d=((lam-row[j][t].second)%UU+UU)%UU; int it=item[g][d]; if(it<0||(o.m>>it&1)){good=false;break;} o.m|=1ULL<<it; }
            if(good) opts.push_back(o); } }
        nv++; } }
    if(nv!=4*QQ){ fprintf(stderr,"line %d: nv=%d\n",lineNo,nv); return 2; }
    for(int t=0;t<nv;t++) asg[t]=-1; usedS=0; memset(usedV,0,sizeof usedV); nodes=0; nsol=0;
    rec(0,0);
    printf("R %d %lld %lld\n",lineNo,nodes,nsol); if(nlines%200==0) fflush(stdout); tot+=nsol; totnodes+=nodes; }
  printf("TOTAL lines %ld solutions %lld nodes %lld\n",nlines,tot,totnodes); return 0; }
