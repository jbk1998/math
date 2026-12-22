  I best=solve(0);base=matched;
  vector<int> location(n);
  for(int i=0;i<n;i++)for(int k=start[i];k<start[i+1];k++)if(e[k].j==base[i])location[i]=k;
  I previous=0;
  for(int attempt=0;attempt<3;attempt++){
   int m=attempt*500;
   I u=!attempt ? 2 : targets[seed][2*attempt-2];
   I target=!attempt? 0 : targets[seed][2*attempt-1];
   for(int i=0;i<n;i++)e[location[i]].c+=u-previous;
   previous=u;
   solve(u); // use only the proposed matching and column prices
   // Rebuild the dual certificate, ignoring the proposal's own checks.
   vector<int> inverse(n,-1);
   vector<I> row(n);
   I check=0;
   int moves=0;
   for(int i=0;i<n;i++){
    int j=matched[i];assert(j>=0 && j<n && inverse[j]==-1);inverse[j]=i;
    I a=-1;
    for(int t=start[i];t<start[i+1];t++)if(e[t].j==j)a=e[t].c;
    assert(a>=0);check+=a;row[i]=a+price[j];moves+=j!=base[i];
   }
   assert(check==accumulate(row.begin(),row.end(),0LL)-accumulate(price.begin(),price.end(),0LL));
   if(!attempt)assert(!moves && check==best+n*u);
   I R0=check-best-(n-moves)*u;
   I room=target-R0+(moves-m)*u;
   if(!attempt)room=0;
   assert(room>=0);
   struct Arc{int from,shift;I cost;};
   vector<vector<Arc>> entering(n);
   vector<vector<int>> outward(n);
   I mp=*min_element(price.begin(),price.end());
   for(int i=0;i<n;i++){
    assert(CUT+mp>row[i]+room);
    for(int k=start[i];k<start[i+1];k++){
     int j=e[k].j;
     I c=e[k].c+price[j]-row[i];
     assert(c>=0);
     int z=inverse[j];
     if(z==i || c>room)continue;
     entering[z].push_back({i,(base[i]==matched[i])-(base[i]==j),c});
     outward[i].push_back(z);
    }
   }
   if(!attempt)continue;
   // Repeatedly eliminate vertices with no incoming or no outgoing arc.
   vector<int> in(n),out(n),queue;
   for(int i=0;i<n;i++){
    in[i]=entering[i].size();out[i]=outward[i].size();
    if(!in[i] || !out[i])queue.push_back(i);
   }
   for(int p=0;p<int(queue.size());p++){
    int i=queue[p];
    for(auto a:entering[i])if(--out[a.from]==0 && in[a.from])queue.push_back(a.from);
    for(int j:outward[i])if(--in[j]==0 && out[j])queue.push_back(j);
   }
   struct Loop{int delta; I cost; vector<int> path;};
   vector<Loop> cycles;
   vector<char> seen(n,0);
   vector<int> path;
   // Reverse traversal from the maximum row label. No resource cuts.
   for(int root=0;root<n;root++)if(in[root]&&out[root]){
    auto visit=[&](auto&& self,int i,int change,I cost)->void{
     seen[i]=1;path.push_back(i);
     for(auto a:entering[i]){
      int j=a.from;
      if(j>root || !in[j] || !out[j] || cost+a.cost>room)continue;
      if(j==root)cycles.push_back({change+a.shift,cost+a.cost,path});
      else if(!seen[j])self(self,j,change+a.shift,cost+a.cost);
     }
     path.pop_back();seen[i]=0;
    };
    visit(visit,root,0,0);
   }
   // All disjoint packs within the price cap. Recover a witness as well as a lower bound.
   I answer=INF;vector<int> chosen,solution;
   auto combine=[&](auto&& self,int h,int count,I sum)->void{
    if(count>=m && sum+R0+u*(count-moves)<answer){
     answer=sum+R0+u*(count-moves);solution=chosen;
    }
    while(h>0){
     auto&cy=cycles[--h];
     if(sum+cy.cost>room)continue;
     if(any_of(cy.path.begin(),cy.path.end(),[&](int v){return seen[v]!=0;}))continue;
     chosen.push_back(h);for(int v:cy.path)seen[v]=1;
     self(self,h,count+cy.delta,sum+cy.cost);
     chosen.pop_back();for(int v:cy.path)seen[v]=0;
    }
   };
   combine(combine,cycles.size(),moves,0);
   assert(answer==target);
   vector<int> alt=matched;
   for(int h:solution){
    auto &path=cycles[h].path;
    int last=path.back();
    for(int v:path){alt[v]=matched[last];last=v;}
   }
   I amount=0;int hits=0;
   fill(seen.begin(),seen.end(),0);
   for(int i=0;i<n;i++){
    assert(!seen[alt[i]]++);hits+=alt[i]!=base[i];
    auto edge=find_if(e.begin()+start[i],e.begin()+start[i+1],[&](Edge a){return a.j==alt[i];});
    assert(edge!=e.begin()+start[i+1]);amount+=edge->c-u*(alt[i]==base[i]);
   }
   assert(hits>=m && amount-best==target);
   cout<<seed<<','<<m<<','<<answer<<','<<hits<<','<<cycles.size()<<','<<solution.size()<<'\n';cout.flush();
  }
 }catch(Unknown&){return 4;}
 }
}
