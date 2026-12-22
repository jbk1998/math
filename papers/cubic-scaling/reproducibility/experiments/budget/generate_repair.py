from pathlib import Path
x=Path("budget.cpp").read_text()
x=x[:x.index('  struct point ')]
x=x.replace('if(argc!=4)return 1;', 'if(argc!=7)return 1;').replace('end=atoi(argv[3])','end=begin+1')
x+='''
  int m=atoi(argv[3]); I cap=atoll(argv[4]);
  vector<int> inv(n);
  for(int i=0;i<n;i++)inv[base[i]]=i;
  I last=0;
  for(int round=0;round<2;round++){
   I u=atoll(argv[5+round]);
   for(int i=0;i<n;i++)e[bidx[i]].c+=u-last; last=u;
   I value=solve(u);int x=0;
   for(int i=0;i<n;i++)x+=matched[i]!=base[i];
   I r=value-best-(n-x)*u;
   I allowance=cap-r-I(m-x)*u;
   if(allowance<0)continue;
   struct arc{int to,delta; I cost;};
   vector<vector<arc>> graph(n);
   for(int i=0;i<n;i++){
    for(int k=start[i];k<start[i+1];k++){
     auto [t,c]=e[k]; int j=owner[t];
     if(i==j)continue;
     I cost=c+price[t]-price[matched[i]]-val[i];
     assert(cost>=0);
     if(cost<=allowance)graph[i].push_back({j,(t!=base[i])-(matched[i]!=base[i]),cost});
    }
   }
   vector<I> d(n,INF); vector<int> par(n,-1),change(n),touched;
   vector<int> sources(n);iota(sources.begin(),sources.end(),0);
   stable_sort(sources.begin(),sources.end(),[&](int i,int j){return (matched[i]!=base[i])>(matched[j]!=base[j]);});
   for(int src:sources){
    if(graph[src].empty())continue;
    priority_queue<pair<I,int>,vector<pair<I,int>>,greater<pair<I,int>>> pq;
    d[src]=0;change[src]=0;par[src]=-1;pq.emplace(0,src);touched.push_back(src);
    while(!pq.empty()){
     auto [w,a]=pq.top();pq.pop();
     if(w!=d[a])continue;
     for(auto [j,delta,c]:graph[a]){
      I nw=w+c; if(nw>allowance)continue;
      int ch=change[a]+delta;
      if(j==src){
       if(x+ch<m || r+u*ch+nw>cap)continue;
       vector<int> alt=matched;alt[a]=matched[src];int len=1;
       for(int z=a;z!=src;z=par[z]){assert(par[z]>=0);alt[par[z]]=matched[z];len++;assert(len<=n);}
       vector<int> used(n);I tot=0;int num=0;
       for(int i=0;i<n;i++){
        assert(!used[alt[i]]++);bool ok=false;
        for(int k=start[i];k<start[i+1];k++)if(e[k].j==alt[i]){ok=true;tot+=e[k].c-u*(alt[i]==base[i]);}
        assert(ok);num+=alt[i]!=base[i];
       }
       assert(num==x+ch && num>=m && tot-best==r+u*ch+nw && tot-best<=cap);
       cout<<seed<<','<<m<<','<<num<<','<<tot-best<<','<<u<<','<<x<<','<<len;
       for(int i=0;i<n;i++)if(alt[i]!=base[i])cout<<','<<i<<','<<inv[alt[i]];
       cout<<'\\n';
       return 0;
      }
      if(nw<d[j]){
       if(d[j]==INF)touched.push_back(j);
       d[j]=nw; change[j]=ch; par[j]=a;pq.emplace(nw,j);
      }
     }
    }
    for(int v:touched)d[v]=INF;
    touched.clear();
   }
  }
  cout<<seed<<','<<m<<",0,0,0,0,0\\n";
 }catch(Unknown&){cout<<seed<<','<<argv[3]<<",0,0,0,0,0\\n";}
 }
}
'''
Path("repair.cpp").write_text(x)
