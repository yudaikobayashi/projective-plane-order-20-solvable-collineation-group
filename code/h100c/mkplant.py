s=open('half.cpp').read()
def rep(a,b,cnt=1):
    global s
    assert s.count(a)>=1,a
    s=s.replace(a,b)
rep("int slot[50], nslot, cap[64];","int slot[50], nslot, cap[64], cap2[64], crossT[50];")
rep("for(int g=0;g<N;g++) if(!inU[g] && cross[g]!=2) return;","for(int g=0;g<N;g++) if(!inU[g] && cross[g]!=crossT[g]) return;")
rep("for(int s=0;s<nslot;s++) if(own[s]!=cap[s]) return;","for(int s=0;s<nslot;s++) if(own[s]!=cap2[s]) return;")
rep("if(++cross[g]>2) good=false;","if(++cross[g]>crossT[g]) good=false;")
rep("if(++own[s]>cap[s]) good=false;","if(++own[s]>cap2[s]) good=false;")
plant=r'''
  Cell P1[4],P2[4]; int seed=atoi(getenv("PLANT"));
  { srand(seed); int ks[4]={7,6,4,3};
    for(;;){ int c1[64]={0},c2[64]={0}; memset(crossT,0,sizeof crossT);
      for(int j=0;j<4;j++){ P1[j].clear();P2[j].clear(); vector<int> perm; for(int i=0;i<10;i++)perm.push_back(i); for(int i=9;i>0;i--)swap(perm[i],perm[rand()%(i+1)]);
        for(int i=0;i<10;i++){ int x=cosel[perm[i]][rand()%5]; if(i<ks[j])P1[j].push_back(x); else P2[j].push_back(x);} 
        for(size_t a=0;a<P1[j].size();a++)for(size_t b=a+1;b<P1[j].size();b++)c1[slot[mul[inv_[P1[j][a]]][P1[j][b]]]]++;
        for(size_t a=0;a<P2[j].size();a++)for(size_t b=a+1;b<P2[j].size();b++)c2[slot[mul[inv_[P2[j][a]]][P2[j][b]]]]++;
        for(int a:P1[j])for(int b:P2[j])crossT[mul[inv_[a]][b]]++; }
      bool good=true; for(int s=0;s<nslot;s++) if(c1[s]>3) good=false; if(!good)continue;
      for(int s=0;s<nslot;s++){cap[s]=c1[s];cap2[s]=c2[s];} break; }
    BIAS=0;GUARD=0;TARGET=0; for(int s=0;s<nslot;s++){ BIAS+=((u128)(3-cap[s]))<<(3*s); GUARD+=((u128)4)<<(3*s); TARGET+=((u128)cap[s])<<(3*s);} 
    printf("PLANTED seed %d\n",seed); }
'''
rep("  vector<Cell> C7,C6,C4,C3; gen(7,C7);", plant+"  vector<Cell> C7,C6,C4,C3; gen(7,C7);")
rep("  printf(\"size3 reps under Aut_U: %d\\n\",(int)rep3.size()); fflush(stdout);",
    "  { rep3.clear(); Cell c=canon(P1[3]); for(size_t i=0;i<C3.size();i++) if(C3[i]==c) rep3.push_back(i); printf(\"planted class index found: %d\\n\",(int)rep3.size()); }")
open('halfp.cpp','w').write(s)
