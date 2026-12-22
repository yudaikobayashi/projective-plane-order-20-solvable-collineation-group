// Independent re-check: for each row-1 representative, enumerate ALL rows (ordered k-tuples of
// cells) that satisfy the self equation and are compatible with row 1 (meet in the middle),
// reduce by right shifts, build the compatibility graph and compute its maximum clique.
// usage: rowsearch in.txt h   (h = number of columns in the stored half)
#include <bits/stdc++.h>
#ifdef _WIN32
#include <windows.h>
#endif
using namespace std;
typedef unsigned long long u64;
struct V { u64 w[4]; bool operator==(const V&o)const{return w[0]==o.w[0]&&w[1]==o.w[1]&&w[2]==o.w[2]&&w[3]==o.w[3];} };
struct VH { size_t operator()(const V&v)const{ u64 h=v.w[0]*0x9E3779B97F4A7C15ULL; h^=v.w[1]+0x632BE59BD9B4E019ULL+(h<<6)+(h>>2); h^=v.w[2]*0xC2B2AE3D27D4EB4FULL+(h<<7); h^=v.w[3]+(h>>3); return h;} };
static inline V add(const V&a,const V&b){V r; for(int i=0;i<4;i++) r.w[i]=a.w[i]+b.w[i]; return r;}
static inline bool le5(const V&a){ for(int i=0;i<4;i++) if((a.w[i]+0x7A7A7A7A7A7A7A7AULL)&0x8080808080808080ULL) return false; return true;}
static inline V sub(const V&a,const V&b){V r; for(int i=0;i<4;i++) r.w[i]=a.w[i]-b.w[i]; return r;}
static inline void setb(V&v,int pos,int val){ v.w[pos/8]|=((u64)val)<<(8*(pos%8)); }
int N,C,K; vector<vector<int>> tab; vector<int> inv_; vector<vector<int>> cells;
int main(int argc,char**argv){
#ifdef _WIN32
    SetPriorityClass(GetCurrentProcess(), IDLE_PRIORITY_CLASS);
#endif
    ifstream in(argv[1]); int h=atoi(argv[2]);
    in>>N>>C>>K; tab.assign(N,vector<int>(N)); for(auto&r:tab)for(auto&x:r)in>>x; inv_.resize(N); for(auto&x:inv_)in>>x;
    cells.resize(C); for(auto&c:cells){int s;in>>s;c.resize(s);for(auto&x:c)in>>x;}
    int S; in>>S; vector<int> spos(S); for(auto&x:spos)in>>x; vector<int> stg(S); for(auto&x:stg)in>>x;
    vector<int> ctg(N); for(auto&x:ctg)in>>x;
    int R1; in>>R1; vector<vector<int>> row1(R1,vector<int>(K)); for(auto&r:row1)for(auto&x:r)in>>x;
    if(S+N>32){fprintf(stderr,"too many fields\n");return 1;}
    // pair product coefficient vectors c^{-1}c'
    vector<vector<int>> P((size_t)C*C);
    auto prodv=[&](int a,int b){ vector<int> v(N,0); for(int x:cells[a]) for(int y:cells[b]) v[tab[inv_[x]][y]]++; return v; };
    // right shift table
    map<vector<int>,int> cid; for(int i=0;i<C;i++){auto c=cells[i]; sort(c.begin(),c.end()); cid[c]=i;}
    vector<vector<int>> rsh(C,vector<int>(N));
    for(int i=0;i<C;i++) for(int a=0;a<N;a++){ vector<int> c; for(int x:cells[i]) c.push_back(tab[x][a]); sort(c.begin(),c.end()); rsh[i][a]=cid.at(c);}
    // packed N-byte vectors for pair checks (3 words)
    vector<array<u64,3>> PV((size_t)C*C);
    for(int a=0;a<C;a++) for(int b=0;b<C;b++){ auto v=prodv(a,b); array<u64,3> w={0,0,0}; for(int g=0;g<N;g++) w[g/8]|=((u64)v[g])<<(8*(g%8)); PV[(size_t)a*C+b]=w; }
    array<u64,3> CT={0,0,0}; for(int g=0;g<N;g++) CT[g/8]|=((u64)ctg[g])<<(8*(g%8));
    // self vectors
    vector<V> SV(C); for(int c=0;c<C;c++){ V v={{0,0,0,0}}; auto p=prodv(c,c); for(int i=0;i<S;i++) setb(v,i,p[spos[i]]); SV[c]=v; }
    V target={{0,0,0,0}}; for(int i=0;i<S;i++) setb(target,i,stg[i]); for(int g=0;g<N;g++) setb(target,S+g,ctg[g]);
    long long totalClasses=0; int globalMax=0;
    for(int r=0;r<R1;r++){
        auto t0=chrono::steady_clock::now();
        // per column combined vectors
        vector<vector<V>> CV(K,vector<V>(C));
        for(int j=0;j<K;j++) for(int c=0;c<C;c++){ V v=SV[c]; auto p=prodv(row1[r][j],c); for(int g=0;g<N;g++) setb(v,S+g,p[g]); CV[j][c]=v; }
        unordered_map<V,vector<int>,VH> L; // key: partial over first h columns; value: encoded combos
        vector<int> idx(h,0);
        // enumerate first h columns
        function<void(int,V,long long)> recL=[&](int j,V v,long long code){
            if(j==h){ L[v].push_back((int)code); return; }
            for(int c=0;c<C;c++){ V w=add(v,CV[j][c]); if(le5(w)) recL(j+1,w,code*C+c); }
        };
        recL(0,V{{0,0,0,0}},0);
        vector<vector<int>> rows;
        vector<int> cur(K);
        function<void(int,V)> recR=[&](int j,V v){
            if(j==K){ V key=sub(target,v); auto it=L.find(key); if(it!=L.end()){ for(int code:it->second){ long long cc=code; for(int q=h-1;q>=0;q--){cur[q]=cc%C; cc/=C;} rows.push_back(cur);} } return; }
            for(int c=0;c<C;c++){ V w=add(v,CV[j][c]); if(le5(w)){cur[j]=c; recR(j+1,w);} }
        };
        recR(h,V{{0,0,0,0}});
        // verify each row directly
        for(auto&row:rows){
            vector<int> s(N,0),x(N,0);
            for(int j=0;j<K;j++){ auto a=prodv(row[j],row[j]); auto b=prodv(row1[r][j],row[j]); for(int g=0;g<N;g++){s[g]+=a[g];x[g]+=b[g];} }
            for(int i=0;i<S;i++) if(s[spos[i]]!=stg[i]){fprintf(stderr,"BAD self\n");return 2;}
            for(int g=0;g<N;g++) if(x[g]!=ctg[g]){fprintf(stderr,"BAD cross\n");return 2;}
        }
        // classes under right shift
        set<vector<int>> cls;
        for(auto&row:rows){ vector<int> best; for(int a=0;a<N;a++){ vector<int> t(K); for(int j=0;j<K;j++) t[j]=rsh[row[j]][a]; if(best.empty()||t<best) best=t; } cls.insert(best); }
        vector<vector<int>> vs(cls.begin(),cls.end()); int nv=vs.size();
        // graph
        vector<vector<int>> adj(nv); long long ne=0;
        for(int a=0;a<nv;a++) for(int b=a+1;b<nv;b++){
            u64 w0=0,w1=0,w2=0;
            for(int j=0;j<K;j++){ auto&p=PV[(size_t)vs[a][j]*C+vs[b][j]]; w0+=p[0]; w1+=p[1]; w2+=p[2]; }
            if(w0==CT[0]&&w1==CT[1]&&w2==CT[2]){ adj[a].push_back(b); adj[b].push_back(a); ne++; }
        }
        // max clique (graphs are tiny/sparse): simple recursive search
        int best=nv>0?1:0; long long tri=0;
        vector<unordered_set<int>> as(nv); for(int a=0;a<nv;a++) as[a]=unordered_set<int>(adj[a].begin(),adj[a].end());
        if(ne>0) best=2;
        function<void(vector<int>&,vector<int>&)> ext=[&](vector<int>&cl,vector<int>&cand){
            if((int)cl.size()>best) best=cl.size();
            for(size_t i=0;i<cand.size();i++){
                int v=cand[i]; vector<int> nc; for(size_t k2=i+1;k2<cand.size();k2++) if(as[v].count(cand[k2])) nc.push_back(cand[k2]);
                if(cl.size()+1+nc.size()<= (size_t)best) continue;
                cl.push_back(v); ext(cl,nc); cl.pop_back();
            }
        };
        for(int a=0;a<nv;a++){ vector<int> cl={a}; vector<int> cand; for(int b:adj[a]) if(b>a) cand.push_back(b); ext(cl,cand); }
        for(int a=0;a<nv;a++) for(int b:adj[a]) if(b>a) for(int c:adj[b]) if(c>b && as[a].count(c)) tri++;
        double sec=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
        printf("row1 #%d: compatible rows %zu, right-shift classes %d, edges %lld, triangles %lld, max clique %d => max rows incl. row1 = %d  (%.1fs)\n",
               r,rows.size(),nv,ne,tri,best,best+1,sec); fflush(stdout);
        totalClasses+=nv; globalMax=max(globalMax,best+1);
    }
    printf("TOTAL: classes %lld, overall max pairwise-compatible rows = %d\n",totalClasses,globalMax);
}
