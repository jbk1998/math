// Finite assignment budget pilot. Price auction adapted from the draft's coefficient study.
// No floating-point arithmetic in the sampling, optimization or dual checks.
#include <bits/stdc++.h>
#include <openssl/evp.h>
using namespace std;
using I=long long; using U=uint64_t; using Wide=__uint128_t;
constexpr I S=1LL<<37, INF=1LL<<60;
struct Edge{int j;I c;};
constexpr int nRows=10000;
struct Unknown{};
int main(int argc,char**argv){
 if(argc!=4)return 1;
 int n=nRows,begin=atoi(argv[2]),end=atoi(argv[3]);
 const I CUT=n*S/256;
 U table[nRows]; ifstream tab("thresholds.bin",ios::binary);tab.read((char*)table,sizeof(table));assert(tab);
 string hex;ifstream input(argv[1]);input>>hex;assert(hex.size()==64);
 unsigned char header[36];
 for(int t=0;t<32;t++)header[t]=stoi(hex.substr(2*t,2),nullptr,16);
 for(int seed=begin;seed<end;seed++){
 try {
  for(int k=0;k<4;k++)header[32+k]=seed>>(k*8);
  vector<U> words(1<<20);size_t cursor=0;
  auto* cxt=EVP_MD_CTX_new();
  assert(EVP_DigestInit_ex(cxt,EVP_shake256(),nullptr)==1);
  assert(EVP_DigestUpdate(cxt,header,36)==1);
  assert(EVP_DigestFinalXOF(cxt,(unsigned char*)words.data(),words.size()*8)==1);
  EVP_MD_CTX_free(cxt);
  auto draw=[&](){if(cursor>=words.size())throw Unknown();return words[cursor++];};
  vector<int> start(n+1);vector<Edge> e;
  e.reserve(41*n);
  for(int i=0;i<n;i++){
   for(int j=-1;;){
    U u=draw();
    int g=lower_bound(table,table+n,u,greater<U>())-table;
    if(g<n && table[g]==u)throw Unknown();
    j+=1+g;
    if(j>=n)break;
    U z=draw()&((1ULL<<56)-1);
    U a=z,L=0;
    for(U k=1;k<=8;k++){L+=a/k; a=(Wide(a)*z)>>64;}
    I cost=(Wide(L)*n*S)>>64;
    e.push_back({j,cost});
   }
   start[i+1]=e.size();
   if(start[i+1]-start[i]<2)throw Unknown();
  }
#ifdef DUMP
  for(int i=0;i<n;i++)for(int k=start[i];k<start[i+1];k++){
   long long rec[3]={i,e[k].j,e[k].c};fwrite(rec,8,3,stderr);}
#endif
  vector<int> base(n,-1),matched(n,-1),owner(n,-1);
  vector<I> price(n),val(n);
  auto solve=[&](I s){
   vector<int> q(n);
   constexpr I Q=16384; assert(n<Q); // n*epsilon<Q forces exact integer optimality
   for(auto &v:price)v*=Q;
   for(I eps=(s==0? S*8 : max(1LL,s))*Q;;eps=max(1LL,eps/6)){
    fill(owner.begin(),owner.end(),-1);q.resize(n);iota(q.begin(),q.end(),0);
    while(!q.empty()){
     int i=q.back();q.pop_back();
     I a=INF,b=INF;int j=-1;
     for(int k=start[i];k<start[i+1];k++){
      auto [t,c]=e[k];I v=price[t]+c*Q;
      if(v<a){b=a;a=v;j=t;}else if(v<b)b=v;
     }
     price[j]+=b-a+eps;
     if(owner[j]!=-1)q.push_back(owner[j]);
     matched[i]=j;owner[j]=i;
    }
    I m=*min_element(price.begin(),price.end());
    for(auto &v:price)v-=m;
    if(eps==1)break;
   }
   for(auto &v:price)v/=Q;
   I sum=0;
   for(int i=0;i<n;i++){
    assert(owner[matched[i]]==i);
    for(int k=start[i];k<start[i+1];k++)if(e[k].j==matched[i]){val[i]=e[k].c;sum+=val[i];}
   }
   // repair prices: price[matched] <= price[t]+cost[i,t]-cost[i,matched].
   bool changed=true;
   for(int step=0;changed;step++){
    assert(step<=n);changed=false;
    for(int i=0;i<n;i++){
     auto &v=price[matched[i]];
     I m=v+val[i];
     for(int k=start[i];k<start[i+1];k++)m=min(m,price[e[k].j]+e[k].c);
     if(m<v+val[i]){v=m-val[i];changed=true;}
    }
   }
   I low=*min_element(price.begin(),price.end());
   for(int i=0;i<n;i++)if(val[i]+price[matched[i]]>=CUT+low)throw Unknown();
   return sum;
  };
  I best=solve(0);base=matched;
  vector<int> bidx(n);
  for(int i=0;i<n;i++)for(int k=start[i];k<start[i+1];k++)if(e[k].j==base[i])bidx[i]=k;
  struct point {int x; I r;};
  I upper[2]={INF,INF};
  vector<int> inv(n);
  for(int i=0;i<n;i++)inv[base[i]]=i;
  auto subsets=[&](I u,int count,I r){
   vector<char> seen(n);vector<I> dp(count+1,INF);dp[0]=0;
   int total=0;
   for(int i=0;i<n;i++)if(!seen[i] && matched[i]!=base[i]){
    int j=i,k=0; I cost=0;
    do{
     assert(!seen[j]);seen[j]=1;k++;
     cost+=val[j]-(e[bidx[j]].c-u); j=inv[matched[j]];
    }while(j!=i);
    assert(k>=2 && cost>0);
    for(int z=total;z>=0;z--)if(dp[z]!=INF)dp[z+k]=min(dp[z+k],dp[z]+cost);
    total+=k;
   }
   assert(total==count && dp[count]==r);
   for(int z=500;z<=count;z++){
    upper[0]=min(upper[0],dp[z]);if(z>=1000)upper[1]=min(upper[1],dp[z]);
   }
  };
  I last=0;
  map<I,point> cache;
  cache[0]={0,0};
  auto test=[&](I u){
   if(cache.count(u)) return cache[u];
   for(int i=0;i<n;i++)e[bidx[i]].c+=u-last;
   last=u;
   I value=solve(u); int x=0; for(int i=0;i<n;i++)x+=base[i]!=matched[i];
   I r=value-best-(n-x)*u;
   assert(r>=0 && x*u>=r);
   for(auto [t,b]:cache)assert(b.r-u*b.x >= r-u*x && r-t*x>=b.r-t*b.x);
   if(x>=500)subsets(u,x,r);
   return cache[u]={x,r};
  };
  if(test(2).x!=0) throw Unknown(); // protect original optimum under rounding
  for(int m : {n/20,n/10}){
   
   I st=m==500?549238255LL:2196953021LL;
   I lo=0, hi=st;
   for(int j=0;test(hi).x<m;j++){lo=hi;hi*=2;assert(j<15);}
   for(int j=0;j<14;j++){
    auto a=cache.at(lo),b=cache.at(hi);if(b.x==m || hi<=lo+1) break;
    I u=(b.r-a.r+(b.x-a.x)/2)/(b.x-a.x);
    u=clamp(u,lo+1,hi-1);
    auto y=test(u);
    if(y.x>=m)hi=u;else lo=u;
    if(y.x==a.x || y.x==b.x)break;
   }
  }
  assert(upper[0]<INF && upper[1]<INF);
  for(auto [s,a]:cache)cout<<seed<<','<<s<<','<<a.x<<','<<a.r<<','<<best<<','<<upper[0]<<','<<upper[1]<<'\n';
  cout.flush();
 }catch(Unknown&){cout<<seed<<",-1,0,0,0,0,0\n";cout.flush();}
 }
}
