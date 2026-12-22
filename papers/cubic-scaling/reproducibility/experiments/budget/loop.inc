  struct Edge2 {int dst,change; I reduced;};
  struct Cycle {int change;I reduced;vector<int> pos;};
  for(int task=0;task<2;task++){
   int m=500*(1+task);I u=job[seed][task*3],L=job[seed][task*3+1],U0=job[seed][task*3+2],U1=U0;
   for(int i=0;i<n;i++)e[bidx[i]].c+=u-last;
   last=u;
   I valpen=solve(u);int x=0;
   for(int i=0;i<n;i++)x+=matched[i]!=base[i];
   I r=valpen-best-(n-x)*u;
   assert(L==r+I(m-x)*u && L<=U1);
   I low=*min_element(price.begin(),price.end()),clear=INF;
   for(int i=0;i<n;i++)clear=min(clear,CUT+low-price[matched[i]]-val[i]);
   I lowbound=L;
   vector<int> witness;
   int numCycles=0; long long effort=0;
   const I maxallow=min({U1-L,clear-1,S/2});
   vector<vector<Edge2>> graph(n);
   for(int i=0;i<n;i++){
     for(int k=start[i];k<start[i+1];k++){
      auto [t,c]=e[k];int j=owner[t];
      if(i==j)continue;
      I red=c+price[t]-price[matched[i]]-val[i];
      assert(red>=0);
      if(red<=maxallow)graph[i].push_back({j,(t!=base[i])-(matched[i]!=base[i]),red});
     }
     sort(graph[i].begin(),graph[i].end(),[](Edge2 a, Edge2 b){return a.reduced<b.reduced;});
   }
   struct TooMany{};
   I prev=-1;
   vector<int> ord(n),rank(n);iota(ord.begin(),ord.end(),0);
   // Put changed or highly branching vertices first. This only selects the start for each cycle.
   sort(ord.begin(),ord.end(),[&](int i,int j){
      int a=graph[i].size()+2*(matched[i]!=base[i]),b=graph[j].size()+2*(matched[j]!=base[j]);
      return a!=b?a>b:i<j;
   });
   for(int i=0;i<n;i++)rank[ord[i]]=i;
   for(int step=0;step<6 && lowbound<U1;step++){
    I allow=min({S*(1LL<<step)/50, maxallow, U1-L});
    if(allow<=prev)break;
    prev=allow;
    vector<int> state(n),st,component(n,-1),depth(n);int tick=0,idx=0;
    auto tarjan=[&](auto&& self,int i)->void{
     depth[i]=state[i]=++tick;st.push_back(i);
     for(auto [j,delta,c]:graph[i]){
      if(c>allow)break;
      if(!state[j]){self(self,j);depth[i]=min(depth[i],depth[j]);}
      else if(component[j]==-1)depth[i]=min(depth[i],state[j]);
     }
     if(depth[i]==state[i]){
      for(;;){int j=st.back();st.pop_back();component[j]=idx;if(j==i)break;}
      idx++;
     }
    };
    for(int i=0;i<n;i++)if(!state[i])tarjan(tarjan,i);
    vector<int> lens(idx);
    for(int i:component)lens[i]++;
    vector<char> busy(n,0);
    vector<int> path;
    vector<Cycle> sets;
    bool done=true;
    int scans=0;
    auto record=[&](int delta,I cost,const vector<int>& chosen){
      if(x+delta<m || r+cost+delta*u>=U1)return;
      vector<int> alt=matched;
      for(int h:chosen){
       auto &P=sets[h].pos;
       for(int k=0;k<int(P.size());k++)alt[P[k]]=matched[P[(k+1)%P.size()]];
      }
      vector<char> used(n);
      I tot=0;int count=0;
      for(int i=0;i<n;i++){
       assert(!used[alt[i]]++);bool ok=false;
       for(int k=start[i];k<start[i+1];k++)if(e[k].j==alt[i]){
        ok=true;tot+=e[k].c-u*(alt[i]==base[i]);break;
       }
       assert(ok);count+=alt[i]!=base[i];
      }
      assert(count==x+delta && count>=m && tot-best==r+cost+delta*u && tot-best>=lowbound);
      U1=tot-best;witness=move(alt);
    };
    try{
     for(int src:ord)if(lens[component[src]]>1){
      auto dfs=[&](auto&& self,int i,I acc,int change)->void{
       if(++scans>500000)throw TooMany();
       busy[i]=1;path.push_back(i);
       for(auto [j,d,c]:graph[i]){
        if(acc+c>allow)break;
        if(rank[j]<rank[src]||component[j]!=component[src])continue;
        if(j==src){
         sets.push_back({change+d,acc+c,path});
         record(change+d,acc+c,{int(sets.size())-1});
         if(sets.size()>3000)throw TooMany();
        }else if(!busy[j])self(self,j,acc+c,change+d);
       }
       busy[i]=0;path.pop_back();
      };
      dfs(dfs,src,0,0);
     }
    }catch(TooMany&){done=false;}
    effort+=scans;numCycles+=sets.size();
    fill(busy.begin(),busy.end(),0);
    sort(sets.begin(),sets.end(),[](const Cycle&a,const Cycle&b){return a.reduced<b.reduced;});
    scans=0;
    vector<int> chosen;
    auto pack=[&](auto&& self,int offset,I acc,int delta)->void{
      record(delta,acc,chosen);
      for(int h=offset;h<int(sets.size());h++){
       auto &z=sets[h];
       if(acc+z.reduced>allow || L+acc+z.reduced>=U1)break;
       if(++scans>150000)throw TooMany();
       bool ok=true;for(int i:z.pos)if(busy[i]){ok=false;break;}
       if(!ok)continue;
       for(int i:z.pos)busy[i]=1;
       chosen.push_back(h);self(self,h+1,acc+z.reduced,delta+z.change);chosen.pop_back();
       for(int i:z.pos)busy[i]=0;
      }
    };
    try{pack(pack,0,0,0);}catch(TooMany&){done=false;}
    effort+=scans;
    if(done)lowbound=min(U1,L+allow+1);
    if(!done)break;
   }
   assert(lowbound<=U1 && U1<=U0 && L<=lowbound);
   cout<<seed<<','<<m<<','<<L<<','<<U0<<','<<lowbound<<','<<U1<<','<<numCycles<<','<<effort<<','<<clear<<','<<x<<','<<u;
   if(!witness.empty())for(int i=0;i<n;i++)if(witness[i]!=base[i])cout<<','<<i<<','<<inv[witness[i]];
   cout<<'\n';cout.flush();
  }
 }catch(Unknown&){cerr<<"unexpected failure "<<seed<<endl;return 1;}
 }
}
