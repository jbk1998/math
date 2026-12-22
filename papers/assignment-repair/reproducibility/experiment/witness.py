"""Independent big-integer check of 'show' output, optionally a 'probe' repair.

No shortest paths, floating point or C++ calls. Trust the stated input edges
and the omitted-cell floor. Independently reconstructs a strict-improvement
graph, then checks coverage by branch duals and Hall obstructions.
"""
import json
import sys


def prove_tree(graph, ref, total, target, price, tree, floor):
    # Exclude all plans with bill <= total and count <= target. This filter
    # may be tighter than the search used. The search need not be trusted.
    num, den, v = price
    vmax = max(v)
    slacks, margins = [], []
    allowance = den*total + num*target - sum(v)
    for i,row in enumerate(graph):
        costs = {j:den*w+num*(j!=ref[i])-v[j] for j,w in row.items()}
        u = min(costs.values())
        slacks.append({j:t-u for j,t in costs.items()})
        margins.append(den*floor+num-u-vmax)
        allowance -= u
    assert min(margins)>allowance
    core = [[(j,row[j]) for j,t in slacks[i].items() if t<=allowance]
            for i,row in enumerate(graph)]
    closed = set()
    for path, hall, (p,q,columns) in tree:
        key = tuple(path)
        if key in closed:
            continue
        rules = {abs(x)-1:x>0 for x in path}
        assert len(rules)==len(path) and all(0<=i<len(ref) for i in rules)

        def allowed(i):
            return ((j,w) for j,w in core[i] if i not in rules or rules[i]==(j==ref[i]))

        if hall:
            assert all(0<=i<len(ref) for i in hall)
            assert len({j for i in hall for j,w in allowed(i)}) < len(set(hall))
            closed.add(key)
            continue
        assert p>=0 and q>0 and len(columns)==len(ref)
        z = sum(columns)
        for i in range(len(ref)):
            value = min((q*w+p*(j!=ref[i])-columns[j] for j,w in allowed(i)), default=None)
            if value is None:
                closed.add(key)
                break
            z += value
        if z > q*total+p*target:
            closed.add(key)
    # Two certified opposite branches certify their parent. Ignore order
    # and any claimed solve/pruning status in the research implementation.
    for depth in range(max(map(len,closed),default=0),0,-1):
        closed.update({key[:-1] for key in closed if len(key)==depth
                       and (*key[:-1],-key[-1]) in closed})
    assert () in closed


def verify(data, extra=None):
    n, k, ref, bans = (data[x] for x in ("n", "k", "orig", "bans"))
    assert len(set(bans)) == len(bans) == k and set(bans) <= set(range(n))
    graph = [{} for _ in range(n)]
    floor = 45 << 82
    for i, j, w in data["edges"]:
        assert 0 <= i < n and 0 <= j < n and j not in graph[i] and 0 <= w < 49 << 82
        graph[i][j] = w

    def bill(p):
        assert sorted(p) == list(range(n))
        return sum(row[j] for row,j in zip(graph,p))

    def pair(p):
        return [sum(i!=j for i,j in zip(ref,p)), bill(p)-base]

    base, q, r0 = (data[x] for x in ("base","d0","r0"))
    assert bill(ref) == base and q > 0
    cap = q+q//20
    lower = max(2,k)
    assert len(data["proofs"]) == data["root"] >= 2
    for t, (num,den,v) in enumerate(data["proofs"]):
        assert len(v) == n and den > 0 and num >= 0
        vmax = max(v)
        dual = sum(v)
        for i,row in enumerate(graph):
            u = min(den*w+(num if j!=ref[i] else 0)-v[j] for j,w in row.items())
            assert u+vmax <= den*floor+num
            dual += u
        if not t:
            assert (num,den) == (0,1) and dual == base
            for i in bans:
                del graph[i][ref[i]]
            assert pair(data["ordinary"]) == [r0,q]
        elif t==1:
            assert (num,den) == (1,n+1)
            assert dual == den*(base+q)+r0
        else:
            assert num>0
            lower = max(lower, -((den*(base+cap)-dual)//num))
    assert lower == data["hull"]
    if data["lb"]>lower:
        prove_tree(graph,ref,base+cap,data["lb"]-1,data["proofs"][-1],data["tree"],floor)
        lower = data["lb"]
    if extra and "changes" in extra:
        plan = ref.copy()
        for i,j in extra["changes"]:
            assert 0<=i<n and plan[i]==ref[i] and j!=ref[i]
            plan[i] = j
        extra = dict(extra,orig=ref,ordinary=data["ordinary"],plan=plan)
    for d in [data]+([extra] if extra else []):
        for key in ("id","group","orig","ordinary","bans","hull","n","k","base","d0","r0"):
            assert data[key] == d[key]
        r,b = pair(d["plan"])
        assert lower == d["lb"]
        assert [r,b] == d["inc"] and lower <= r <= r0 and q <= b <= cap
        verdict = "yes" if 4*r<=3*r0 else "no" if 4*lower>3*r0 else "unresolved"
        print("id", d["id"], "group", d["group"], "R0", r0, "D0", q, "R interval", lower, r,
              "D", b, "denominator", n<<82, "quarter", verdict)
