#include "repair.hpp"
#include <chrono>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <random>
using Clock=chrono::steady_clock;

string decimal(Z x){
    if(x<0)return "-"+decimal(-x);
    if(x<10)return string(1,char('0'+x));
    return decimal(x/10)+char('0'+x%10);
}
void vector_json(const Vec& p){
    cout<<"[";
    for(int i=0;i<int(p.size());++i)cout<<(i?",":"")<<p[i];
    cout<<"]";
}
void check(){
    int n,k;
    while(cin>>n>>k){
        assert(n>=2 && n<=64 && 1<=k && k<=n);
        Vec ban(k);
        for(int& i:ban){cin>>i;assert(i>=0 && i<n);}
        Graph g(n);
        for(auto& row:g)for(int j=0;j<n;++j){
            long long w;cin>>w;assert(cin);row.push_back({w,j});
        }
        Search a(move(g),ban,INF,1000000);
        a.run({6*k,n*n});
        cout<<"{\"orig\":";vector_json(a.ref);
        cout<<",\"ordinary\":";vector_json(a.ordinary.p);
        cout<<",\"plan\":";vector_json(a.inc.p);
        cout<<",\"lower\":"<<a.lower<<",\"d0\":"<<decimal(a.d0)
            <<",\"d\":"<<decimal(a.inc.bill-a.base)<<"}\n";
    }
}
// Preserve generated binary64 cell values exactly. Penalty added as integer.
constexpr int shift=82;
constexpr Z unit=Z(1)<<shift;
void experiment(int n,int k,int id,int group,bool verbose,bool probe){
    auto start=Clock::now();
    assert(n>=64 && n<=16384 && k>0 && k<=n && (group==0||group==1));
    uint64_t seed=73154350991ULL+1000003ULL*n+id;
    mt19937_64 rng(seed), types(seed+1000000000000ULL);
    exponential_distribution<double> wait(1.);
    uniform_int_distribution<int> label(0,n-1);
    Vec rank(n),seen(n,-1),a(n),b(n),bans;
    for(int& i:a)i=types()&1;
    for(int& i:b)i=types()&1;
    Graph g(n);
    for(int i=0;i<n;++i){
        for(double x=wait(rng);x<45;x+=wait(rng)){
            int j=label(rng);if(seen[j]==i)continue;
            seen[j]=i;
            double y=ldexp(x,shift);
            assert(y==trunc(y));
            g[i].push_back({Z(y)+4*unit*group*(a[i]!=b[j]),j});
        }
    }
    iota(rank.begin(),rank.end(),0);shuffle(rank.begin(),rank.end(),rng);
    for(int i=0;i<n;++i)if(rank[i]<k)bans.push_back(i);
    Search s(move(g),bans,45*unit,n<=256?2000:n<=1024?400:40,verbose);
    assert(s.d0>0);
    s.probe=probe;
    s.run({6*k*unit,n});
    auto seconds=chrono::duration<double>(Clock::now()-start).count();
    int cross=0;
    for(int i=0;i<n;++i)cross+=a[i]!=b[s.ref[i]];
    cout<<setprecision(10)<<"{\"n\":"<<n<<",\"k\":"<<k<<",\"id\":"<<id
        <<",\"group\":"<<group<<",\"cross\":"<<cross
        <<",\"base\":"<<decimal(s.base)<<",\"d0\":"<<decimal(s.d0)
        <<",\"r0\":"<<s.ordinary.r;
    auto print=[&](string name,const Plan& p){
        cout<<",\""<<name<<"\":["<<p.r<<","<<decimal(p.bill-s.base)<<"]";
    };
    print("pilot",s.pilot); print("five",s.five);print("quarter",s.quarter);
    print("avg",s.avg); print("inc",s.inc);
    cout<<",\"support\":"<<s.supported<<",\"hull\":"<<s.hull
        <<",\"mixed\":"<<s.mixed<<",\"jump\":"<<s.jump<<",\"lb\":"<<s.lower
        <<",\"root\":"<<s.rootcalls<<",\"solves\":"<<s.calls
        <<",\"branches\":"<<s.branches<<",\"open\":"<<s.open
        <<",\"sec\":"<<seconds;
    if(probe)cout<<",\"returns\":"<<s.returns;
    if(verbose || probe){
        cout<<",\"orig\":";vector_json(s.ref);
        cout<<",\"ordinary\":";vector_json(s.ordinary.p);
        cout<<",\"plan\":";vector_json(s.inc.p);
        cout<<",\"bans\":";vector_json(bans);
    }
    if(verbose){
        cout<<",\"supporting\":";vector_json(s.supporting);
        cout<<",\"opposite\":";vector_json(s.opposite);
        cout<<",\"exchanged\":";vector_json(s.exchanged);
        cout<<",\"automatic\":";vector_json(s.avg.p);
        cout<<",\"proofs\":[";
        bool comma=false;
        auto dual=[&](const Search::Proof& w){
            const auto& [f,v]=w;
            cout<<"["<<decimal(f.num)<<","<<f.den<<",[";
            for(int i=0;i<int(v.size());++i)cout<<(i?",":"")<<decimal(v[i]);
            cout<<"]]";
        };
        for(const auto& w:s.proofs){
            if(comma)cout<<",";
            comma=true;dual(w);
        }
        cout<<"],\"tree\":[";
        comma=false;
        if(s.lower>s.hull)for(const auto& t:s.tree){
            if(comma)cout<<",";
            comma=true;
            cout<<"[";vector_json(t.path);cout<<",";vector_json(t.hall);
            cout<<",";dual(t.dual);cout<<"]";
        }
        cout<<"]";
        cout<<",\"edges\":[";
        bool first=true;
        for(int i=0;i<n;++i)for(auto [w,j]:s.g[i]){
            cout<<(first?"":",")<<"["<<i<<","<<j<<","<<decimal(w)<<"]";
            first=false;
        }
        cout<<"]";
    }
    cout<<"}\n";
}
int main(int argc,char** argv){
    if(argc==2 && string(argv[1])=="check"){check();return 0;}
    assert(argc==5 || (argc==6 && (string(argv[5])=="show" || string(argv[5])=="probe")));
    experiment(stoi(argv[1]),stoi(argv[2]),stoi(argv[3]),stoi(argv[4]),
               argc==6 && string(argv[5])=="show",argc==6 && string(argv[5])=="probe");
}
