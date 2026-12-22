// Order 80, a = 0, quotient by Omega.  Q = H/Omega of order 20 (Z2xZ10 or D20).
// Row object: unordered partition {D_1..D_5} of Q with  sum_j D_j^{-1} D_j = 16 + 4 Q
// (every g != 1 is d^{-1} d' for exactly 4 ordered pairs d, d' in a common part).
// Output: one line per partition, 5 bitmasks (parts in order of smallest element).
#include <cstdio>
#include <cstdlib>
#include <cstring>
int N=20, MT[20][20], INV[20];
int part[20], psize[5], cnt[20], members[5][20];
long long nodes=0, found=0; FILE* out;
void rec(int q,int np,int pairs){
    nodes++;
    if(q==N){ if(np!=5) return; for(int g=1;g<N;g++) if(cnt[g]!=4) return;
        unsigned m[5]={0,0,0,0,0}; for(int i=0;i<N;i++) m[part[i]]|=1u<<i;
        fprintf(out,"%u %u %u %u %u\n",m[0],m[1],m[2],m[3],m[4]); found++; return; }
    // remaining elements N-q ; each new element in a part of size s adds 2s ordered pairs; need total 76
    int lim = np<5 ? np+1 : 5;
    if (5-np > N-q) return;                 // not enough elements left to open the remaining parts
    for(int p=0;p<lim;p++){
        int s=psize[p]; if(s>=7) continue;
        bool ok=true; int k=0;
        for(;k<s;k++){ int d=members[p][k]; int a=MT[INV[d]][q], b=MT[INV[q]][d];
            cnt[a]++; cnt[b]++; if(cnt[a]>4||cnt[b]>4){ ok=false; k++; break; } }
        if(ok){ members[p][s]=q; psize[p]++; part[q]=p; rec(q+1, p==np?np+1:np, pairs+2*s); psize[p]--; }
        for(int kk=0;kk<k;kk++){ int d=members[p][kk]; cnt[MT[INV[d]][q]]--; cnt[MT[INV[q]][d]]--; }
    }
}
int main(int argc,char**argv){
    int dih = argc>1 && !strcmp(argv[1],"D20");
    for(int i=0;i<N;i++) for(int j=0;j<N;j++){ int e=i/10,k=i%10,f=j/10,m=j%10;
        // element = r^k s^e ; Z2xZ10: commutative ; D20: s r s = r^-1
        int kk = dih ? (k + (e? 10-m : m))%10 : (k+m)%10; MT[i][j]=((e+f)%2)*10+kk; }
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) if(MT[i][j]==0) INV[i]=j;
    for(int i=0;i<N;i++) for(int j=0;j<N;j++) for(int k=0;k<N;k++) if(MT[MT[i][j]][k]!=MT[i][MT[j][k]]){ printf("not a group\n"); return 1; }
    out=fopen(argv[2],"w"); rec(0,0,0); fclose(out);
    printf("%s nodes %lld partitions %lld\n",argv[1],nodes,found); return 0;
}
