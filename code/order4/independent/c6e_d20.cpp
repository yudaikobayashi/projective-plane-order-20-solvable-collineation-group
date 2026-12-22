// Second, independent enumeration for notes/order4.md §6 (block-by-block instead of element-by-element):
// blocks are built in order; each new block contains the smallest unassigned element.
// Counts the partitions of D20 into 5 parts with sum_j D_j^{-1}D_j = 16 + 4Q.
#include <bits/stdc++.h>
#ifdef _WIN32
#include <windows.h>
#endif
using namespace std;
const int N=20; int mul[N][N], inv_[N];
int el(int a,int b){return ((a%10+10)%10)+10*b;}
int cnt[N]; int lab[N]; long long found=0; vector<array<int,N>> parts;
vector<int> cur;
// allowed size multisets (only solutions of sum=20, sum of squares=96 with 5 positive parts)
int TYPES[3][5]={{6,6,4,2,2},{7,5,3,3,2},{6,5,5,3,1}}; int closedCnt[8];
bool sizeOK(int extra){ // closed sizes + optional extra block size must embed in a type
  for(int t=0;t<3;t++){ int need[8]={0}; for(int i=0;i<5;i++) need[TYPES[t][i]]++; bool ok=true; for(int s=1;s<8;s++){ int have=closedCnt[s]+(s==extra); if(have>need[s]) ok=false;} if(ok) return true; } return false; }
bool partialOK(int s){ // a block currently of size s can still grow to an allowed remaining size
  for(int t=0;t<3;t++){ int need[8]={0}; for(int i=0;i<5;i++) need[TYPES[t][i]]++; bool ok=true; for(int z=1;z<8;z++) if(closedCnt[z]>need[z]) ok=false; if(!ok) continue; for(int z=s;z<8;z++) if(need[z]>closedCnt[z]) return true; } return false; }
void blocks(int nb,int used,int sq);
// lower-bound prune: after closing cur, pairs (x,xg) with both ends unassigned are the only ones left
int AUT[40][20]; int nAut=0; int maxB=0;
bool autCanon(const vector<int>&c){ unsigned m0=0; for(int x:c) m0|=1u<<x; for(int t=0;t<nAut;t++){ unsigned m=0; for(int x:c) m|=1u<<AUT[t][x]; if(m<m0) return false; } return true; }
bool lowerOK(int used,const vector<int>&c){ int u=used; for(int x:c) u|=1<<x; int Rm=((1<<N)-1)&~u; for(int g=1;g<N;g++){ int a=0; for(int x=0;x<N;x++) if((Rm>>x&1)&&(Rm>>mul[x][g]&1)) a++; if(cnt[g]+a<4) return false; } return true; }
void grow(int nb,int used,int sq,int start){
    // current block = cur (nonempty), may close it or add element > start
    // close
    { int s=cur.size(); int nsq=sq+s*s; bool top=(nb==0); if(nsq<=96 && sizeOK(s) && lowerOK(used,cur) && (!top || ((s==6||s==7) && autCanon(cur))) && (top || s<=maxB)){ if(top) maxB=s; closedCnt[s]++; int u2=used; for(int x:cur){u2|=1<<x; lab[x]=nb;} vector<int> save=cur; blocks(nb+1,u2,nsq); cur=save; closedCnt[s]--; } }
    for(int x=start+1;x<N;x++){ if(used>>x&1) continue;
        int s=cur.size()+1; if(sq+s*s>96 || !partialOK(s) || (nb==0 && s>7) || (nb>0 && s>maxB)) break;
        bool ok=true; vector<int> t;
        for(int y:cur){ int g=mul[inv_[x]][y],h=mul[inv_[y]][x]; cnt[g]++;cnt[h]++; t.push_back(g);t.push_back(h); if(cnt[g]>4||cnt[h]>4) ok=false; }
        if(ok){ cur.push_back(x); grow(nb,used,sq,x); cur.pop_back(); }
        for(int g:t) cnt[g]--;
    }
}
void blocks(int nb,int used,int sq){
    if(used==(1<<N)-1){ if(nb!=5) return; for(int g=1;g<N;g++) if(cnt[g]!=4) return; found++; array<int,N> a; for(int i=0;i<N;i++)a[i]=lab[i]; parts.push_back(a); return; }
    if(nb==5) return;
    int x=__builtin_ctz(~used);
    cur.assign(1,x); grow(nb,used,sq,x);
}
int main(){
#ifdef _WIN32
    SetPriorityClass(GetCurrentProcess(), IDLE_PRIORITY_CLASS);
#endif
    for(int a=0;a<10;a++)for(int b=0;b<2;b++)for(int c=0;c<10;c++)for(int d=0;d<2;d++){ int s=(b==0)?c:-c; mul[el(a,b)][el(c,d)]=el(a+s,(b+d)%2);}
    for(int x=0;x<N;x++) for(int y=0;y<N;y++) if(mul[x][y]==0) inv_[x]=y;
    for(int u=1;u<10;u++){ if(std::gcd(u,10)!=1) continue; for(int v=0;v<10;v++){ for(int a=0;a<10;a++){ AUT[nAut][el(a,0)]=el(u*a,0); AUT[nAut][el(a,1)]=el(u*a+v,1);} nAut++; } }
    // verify automorphisms
    for(int t=0;t<nAut;t++) for(int x=0;x<N;x++) for(int y=0;y<N;y++) if(AUT[t][mul[x][y]]!=mul[AUT[t][x]][AUT[t][y]]){puts("bad aut");return 1;}
    printf("|Aut| %d\n",nAut);
    blocks(0,0,0);
    printf("reduced enumeration (identity in a largest block, Aut-canonical): %lld partitions\n",found);
    FILE*f=fopen("d20_partitions_reduced.txt","w"); for(auto&p:parts){for(int i=0;i<N;i++)fprintf(f,"%d ",p[i]);fprintf(f,"\n");} fclose(f);
}
