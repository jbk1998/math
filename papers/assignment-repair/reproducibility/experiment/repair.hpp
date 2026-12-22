#pragma once
#include "assign.hpp"
#include <numeric>
#include <string>

// Exact certificate in row units, using integer budget floor.
int ceiling(const Witness& w,Z budget,int floor){
    if(!w.f.num)return floor;
    Z a=w.value()-budget*w.f.den;
    if(a<=0)return floor;
    return int(max(Z(floor),min(Z(w.p.size()+1),1+(a-1)/w.f.num)));
}

// Compare A to B by alternating cycles. Cycles need not be supported.
// At each possible change count keep just the cheapest subset.
Plan combine(const Graph& g,const Vec& ref,const Vec& rule,const Plan& a,
             const Plan& b,Z budget){
    int n=g.size(); Vec inv(n),seen(n);
    for(int i=0;i<n;++i)inv[a.p[i]]=i;
    vector<Vec> cycles;
    vector<Z> cost(n+1,INF); cost[a.r]=a.bill;
    vector<Vec> prev;
    for(int i=0;i<n;++i)if(!seen[i] && a.p[i]!=b.p[i]){
        Z delta=0; int dr=0;
        Vec rows;
        for(int v=i;!seen[v];v=inv[b.p[v]]){
            rows.push_back(v);seen[v]=1;
            dr+=(b.p[v]!=ref[v])-(a.p[v]!=ref[v]);
            for(auto [w,j]:g[v])delta+=w*((j==b.p[v])-(j==a.p[v]));
        }
        Vec from(n+1);iota(from.begin(),from.end(),0);
        auto next=cost;
        for(int r=0;r<=n;++r)if(cost[r]<INF){
            assert(0<=r+dr && r+dr<=n);
            if(cost[r]+delta<next[r+dr]){
                next[r+dr]=cost[r]+delta;
                from[r+dr]=r;
                // encode even a zero-change, negative-cost switch
                if(!dr)from[r]=-1;
            }
        }
        cycles.push_back(move(rows));prev.push_back(move(from));cost.swap(next);
    }
    int r=0;while(r<=n && cost[r]>budget)++r;
    assert(r<=n); int best=r;
    Vec p=a.p;
    for(int j=int(cycles.size())-1;j>=0;--j){
        int before=prev[j][r];
        if(before!=r)for(int v:cycles[j])p[v]=b.p[v];
        if(before>=0)r=before;
    }
    auto ans=price(g,ref,rule,p);
    assert(ans.bill==cost[best] && ans.r==best);
    return ans;
}

struct Search {
    Graph g;
    Z omitted=INF,base=0,d0=0,budget=0;
    int n,k,minr,limit,calls=0,rootcalls=0,nodes=0,open=0;
    Vec ref,rule;
    Vec supporting,opposite,exchanged;
    Plan ordinary,inc,avg,quarter,five,pilot;
    int hull=0,supported=0,mixed=0,jump=0,lower=0,branches=0;
    vector<Plan> trials;
    // Optional export for a standalone verifier. Only the column potentials
    // are needed: it can recompute each row minimum from the sparse input.
    struct Proof { Fee f{}; vector<Z> v; };
    vector<Proof> proofs;
    struct Node { Vec path,hall; Proof dual; };
    vector<Node> tree;
    Vec path;
    bool exporting=false,probe=false;
    int returns=0;
    Search(Graph a,Vec bans,Z omit,int maxextra,bool export_duals=false):
        g(move(a)),omitted(omit),n(g.size()),k(bans.size()),minr(max(2,k)),
        limit(maxextra),ref(n,-1),rule(n,-1){
        for(auto& row:g)sort(row.begin(),row.end(),[](Edge a,Edge b){
            return a.cost!=b.cost?a.cost<b.cost:a.j<b.j;
        });
        exporting=export_duals;
        auto x=call(g,{0,1},omit);assert(!x.p.empty());
        base=x.bill;ref=x.p;
        for(int i:bans){
            assert(0<=i && i<n && rule[i]<0);
            rule[i]=0;
        }
        auto y=call(g,{1,n+1},omit);assert(!y.p.empty());
        ordinary=inc=y;d0=y.bill-base;assert(d0>=0 && y.r>=minr);
        budget=base+d0+d0/20;
    }
    Witness call(const Graph& a,Fee f,Z omit){
        ++calls;
        auto result=solve(a,ref,rule,f,omit);
        if(exporting){
            if(path.empty())proofs.push_back({f,result.v});
            else tree.push_back({path,result.hall,{f,result.v}});
        }
        return result;
    }
    void improve(const Plan& a){
        if(a.bill<=budget && (a.r<inc.r || (a.r==inc.r && a.bill<inc.bill)))inc=a;
    }

    // Post-grid witness search only. Rotate a single least-slack cycle
    // through each moved row of either tight endpoint, with no new dual claim.
    void probe_cycles(const Plan& x,const Witness& w,int target){
        if(inc.r<=target)return;
        Z cap=budget*w.f.den+w.f.num*target-w.value();
        if(cap<0)return;
        Vec owner(n),prev(n);
        for(int i=0;i<n;++i)owner[x.p[i]]=i;
        Graph arcs(n);
        for(int i=0;i<n;++i)for(auto e:g[i]){
            if(e.j==x.p[i] || !allowed(rule[i],e.j,ref[i]))continue;
            Z slack=w.slack(i,e,ref);
            if(slack<=cap)arcs[i].push_back({slack,owner[e.j]});
        }
        using Item=pair<Z,int>;
        vector<Z> dist(n);
        for(int s=0;s<n && inc.r>target;++s)if(x.p[s]!=ref[s]){
            ++returns;
            fill(dist.begin(),dist.end(),INF);
            priority_queue<Item,vector<Item>,greater<Item>> q;
            q.emplace(0,s);
            while(!q.empty()){
                auto [d,i]=q.top();q.pop();
                if(i==s && dist[s]!=INF)break;
                if(d>dist[i])continue;
                for(auto [cost,j]:arcs[i])if(d+cost<dist[j] && d+cost<=cap){
                    dist[j]=d+cost;prev[j]=i;q.emplace(dist[j],j);
                }
            }
            if(dist[s]==INF)continue;
            Vec candidate=x.p;
            int r=x.r, j=s;
            do{
                int i=prev[j];
                candidate[i]=x.p[j];
                r+=(candidate[i]!=ref[i])-(x.p[i]!=ref[i]);
                j=i;
            }while(j!=s);
            if(r>=inc.r || w.value()+dist[s]>budget*w.f.den+w.f.num*r)continue;
            auto y=price(g,ref,rule,candidate);
            assert(y.r==r && y.bill*w.f.den+w.f.num*r==w.value()+dist[s]);
            improve(y);
        }
    }

    // Exact branch disjunction on one original edge. Root priced endpoints
    // are supplied; child endpoints come from the reduced graph only.
    int visit(const Graph& a,int lb,bool root,Witness lo={},Witness hi={}){
        ++nodes;
        if(!root){
            if(calls-rootcalls>=limit){++open;return lb;}
            lo=call(a,{0,1},INF);
            if(lo.p.empty() || lo.bill>budget)return n+1;
            improve(lo);
            if(lb>=inc.r)return lb;
            if(calls-rootcalls>=limit){++open;return lb;}
            // A fee larger than the remaining headroom. A feasible winner
            // at this fee has minimum count among affordable assignments.
            hi=call(a,{budget-lo.bill+1,1},INF);
            assert(!hi.p.empty());
            improve(hi);lb=ceiling(hi,budget,lb);
            if(lb>=inc.r)return lb;
        }
        assert(lo.bill<=budget && hi.bill>budget && lo.r>hi.r);
        Witness tie;
        for(;;){
            if(!root && calls-rootcalls>=limit){++open;return lb;}
            Fee f{hi.bill-lo.bill,lo.r-hi.r};
            auto w=call(a,f,root?omitted:INF);
            assert(!w.p.empty() && w.value()<=lo.bill*f.den+f.num*lo.r);
            lb=ceiling(w,budget,lb);
            if(root)trials.push_back(w);
            improve(w);
            if(w.value()==lo.bill*f.den+f.num*lo.r){
                tie=move(w);break;
            }
            assert(hi.r<w.r && w.r<lo.r);
            if(w.bill<=budget)lo=move(w);else hi=move(w);
            if(!root && lb>=inc.r)return lb;
        }
        if(root){hull=lb;supported=lo.r;jump=lo.r-hi.r;}
        if(root && exporting){supporting=lo.p;opposite=hi.p;}
        improve(combine(a,ref,rule,lo,hi,budget));
        if(root){
            for(const auto& x:trials){
                if(lb>=inc.r)break;
                improve(combine(a,ref,rule,inc,x,budget));
                if(x.bill<=budget)improve(combine(a,ref,rule,x,hi,budget));
            }
            mixed=inc.r;
            if(exporting)exchanged=inc.p;
            if(probe){
                probe_cycles(lo,tie,3*ordinary.r/4);
                probe_cycles(hi,tie,3*ordinary.r/4);
                if(4*inc.r<=3*ordinary.r)return lb;
            }
            if(n>1024 && (inc.r-lb)*200<=ordinary.r &&
               (4*inc.r<=3*ordinary.r || 4*lb>3*ordinary.r))return lb;
        }
        if(lb>=inc.r)return lb;
        int h;
        // lo moves MORE: at least one row is moved by lo but kept by hi.
        h=0;while(h<n && (lo.p[h]==ref[h] || hi.p[h]!=ref[h]))++h;
        assert(h<n && rule[h]<0);
        Graph core;
        if(root){
            rootcalls=calls;
            // Any strict improvement spends at most 'delta' in total slack.
            // Keep the tight endpoints as well. Omitted arcs must be excluded
            // by this stronger test, not just ordinary dual feasibility.
            Z delta=budget*tie.f.den+tie.f.num*(inc.r-1)-tie.value();
            assert(delta>=0);
            Z vmax=*max_element(tie.v.begin(),tie.v.end());
            core.resize(n);
            for(int i=0;i<n;++i){
                if(omitted!=INF && omitted*tie.f.den+tie.f.num-tie.u[i]-vmax<=delta){
                    ++open;return lb;
                }
                for(auto e:a[i])if(allowed(rule[i],e.j,ref[i]) &&
                                     tie.slack(i,e,ref)<=delta)core[i].push_back(e);
            }
        }
        const Graph& sub=root?core:a;
        ++branches;
        if(exporting)path.push_back(h+1);
        rule[h]=1; int left=visit(sub,lb,false);
        if(exporting)path.back()=-(h+1);
        rule[h]=0; int right=lb<inc.r?visit(sub,lb,false):lb;
        if(exporting)path.pop_back();
        rule[h]=-1;
        return min({left,right,inc.r});
    }
    void run(Fee original){
        if(!d0){lower=hull=supported=mixed=ordinary.r;rootcalls=calls;return;}
        Witness lo=ordinary_as_raw(),hi;
        int lb=minr;
        auto tryfee=[&](Fee f){
            auto w=call(g,f,omitted);
            assert(!w.p.empty());
            lb=ceiling(w,budget,lb);improve(w);trials.push_back(w);
            auto before=[](Fee x,Fee y){return x.num*y.den<y.num*x.den;};
            if(w.bill<=budget){
                if(before(lo.f,f))lo=w;
            }else if(hi.p.empty() || before(f,hi.f))hi=w;
            return Plan(w);
        };
        five=tryfee({d0,20*ordinary.r});quarter=tryfee({d0,4*ordinary.r});
        avg=tryfee({d0,ordinary.r});pilot=tryfee(original);
        if(hi.p.empty() && lb<inc.r)tryfee({budget-ordinary.bill+1,1});
        assert(five.bill<=budget);
        if(hi.p.empty() || lo.r==minr){
            assert(lb==inc.r);lower=hull=supported=mixed=inc.r;
        }else lower=min(inc.r,visit(g,lb,true,lo,hi));
        if(!rootcalls)rootcalls=calls;
        auto check=price(g,ref,rule,inc.p);
        assert(check.bill==inc.bill && check.r==inc.r && inc.bill<=budget &&
               minr<=lower && lower<=inc.r && inc.r<=ordinary.r);
    }
    Witness ordinary_as_raw() const {
        Witness x; static_cast<Plan&>(x)=ordinary; x.f={0,1};return x;
    }
};
