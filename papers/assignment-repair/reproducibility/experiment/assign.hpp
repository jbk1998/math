// Exact sparse shortest augmenting paths. All costs in common integer ticks.
#pragma once
#ifdef NDEBUG
#error Enable assertions
#endif
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <limits>
#include <queue>
#include <vector>
using namespace std;
using Z = __int128_t;
using Vec = vector<int>;
constexpr Z INF = Z(1)<<125;
struct Edge { Z cost; int j; };
using Graph = vector<vector<Edge>>;
struct Fee { Z num; int den; };
struct Plan { Vec p; Z bill=0; int r=0; };
struct Witness : Plan {
    Fee f{};
    vector<Z> u,v;
    Vec hall; // on failure only: these rows have too few legal neighbors
    Z value() const {return f.den*bill+f.num*r;}
    Z slack(int i, Edge e, const Vec& ref) const {
        return e.cost*f.den+(ref[i]!=e.j ? f.num:0)-u[i]-v[e.j];
    }
};
// Rule: -1 unrestricted, 0 must move, 1 must stay.
bool allowed(int rule,int j,int orig){ return rule<0 || rule==(j==orig); }
Plan price(const Graph& g,const Vec& orig,const Vec& rule,const Vec& p){
    int n=g.size();
    assert(int(p.size())==n);
    Plan out{p}; Vec used(n);
    for(int i=0;i<n;++i){
        int j=p[i];
        assert(0<=j && j<n && !used[j] && allowed(rule[i],j,orig[i]));
        used[j]=1;
        auto it=find_if(g[i].begin(),g[i].end(),[&](Edge e){return e.j==j;});
        assert(it!=g[i].end());
        out.bill+=it->cost;
        out.r+=(j!=orig[i]);
    }
    return out;
}
// No warm potentials needed. A greedy tight matching under row minima
// leaves only its unmatched rows to augment. Checked separately at the end.
Witness solve(const Graph& g,const Vec& orig,const Vec& rule,Fee f,Z omitted){
    int n=g.size();
    assert(f.den>0 && f.num>=0);
    Witness z;
    z.f=f; z.p.assign(n,-1);
    z.u.resize(n); z.v.resize(n);
    Vec owner(n,-1),pred(n,-1),touched,settled;
    vector<Z> dist(n,INF);
    for(int i=0;i<n;++i){
        Z best=INF; int h=-1;
        for(auto [w,j]:g[i]){
            if(f.den*w>best)break;
            if(!allowed(rule[i],j,orig[i]))continue;
            Z val=w*f.den+(j==orig[i]?0:f.num);
            if(val<best || (val==best && owner[j]<0))best=val,h=j;
        }
        if(h<0){Witness fail;fail.hall.push_back(i);return fail;}
        z.u[i]=best;
        if(owner[h]<0)owner[h]=i,z.p[i]=h;
    }
    using Item=pair<Z,int>;
    vector<Item> heap;
    for(int root=0;root<n;++root)if(z.p[root]<0){
        int i=root,end=-1;
        Z level=0,best=INF;
        while(true){
            Z offset=level-z.u[i];
            for(auto [w,j]:g[i]){
                Z d=offset+f.den*w;
                if(d>=best)break; // v<=0, fees>=0, sorted rows
                if(!allowed(rule[i],j,orig[i]) || z.p[i]==j)continue;
                d+=(j==orig[i]?0:f.num)-z.v[j];
                assert(d>=level);
                if(d>=best || d>=dist[j])continue;
                if(dist[j]==INF)touched.push_back(j);
                dist[j]=d; pred[j]=i;
                if(owner[j]<0){best=d;end=j;continue;}
                heap.emplace_back(d,j);
                push_heap(heap.begin(),heap.end(),greater<Item>{});
            }
            while(!heap.empty() && heap[0].first!=dist[heap[0].second]){
                pop_heap(heap.begin(),heap.end(),greater<Item>{});heap.pop_back();
            }
            if(heap.empty() || heap[0].first>=best)break;
            auto [val,j]=heap.front();
            pop_heap(heap.begin(),heap.end(),greater<Item>{});heap.pop_back();
            level=val; i=owner[j];
            settled.push_back(j);
        }
        if(end<0){
            Witness fail;
            fail.hall.push_back(root);
            for(int j:settled)fail.hall.push_back(owner[j]);
            return fail;
        }
        z.u[root]+=best;
        for(int j:settled){
            z.v[j]-=best-dist[j];
            z.u[owner[j]]+=best-dist[j];
        }
        while(end>=0){
            int row=pred[end];
            owner[end]=row;
            swap(z.p[row],end);
        }
        for(int j:touched)dist[j]=INF;
        touched.clear();settled.clear();heap.clear();
    }
    auto a=price(g,orig,rule,z.p);
    z.bill=a.bill; z.r=a.r;
    Z dual=0,vmax=*max_element(z.v.begin(),z.v.end());
    assert(vmax<=0);
    for(int i=0;i<n;++i){
        dual+=z.u[i]+z.v[z.p[i]];
        for(auto e:g[i])if(allowed(rule[i],e.j,orig[i])){
            Z r=z.slack(i,e,orig);
            assert(r>=0 && (e.j!=z.p[i] || !r));
        }
        // Omitted cells include no original match after alignment.
        if(omitted!=INF)assert(z.u[i]+vmax<=omitted*f.den+f.num);
    }
    assert(dual==z.value());
    return z;
}
