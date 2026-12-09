#include "PlasmidInjector.hpp"

#include <algorithm>
#include <cfloat>
#include <limits>

#include "Operators.hpp"
#include "Profile.hpp"


Cromosome PlasmidInjector::fillWithAddPoint(Cromosome cur, Context& ctx) const
{
    while(true)
    {
        Cromosome nxt = op::addPoint(cur, 1, cur.path.size(), ctx);

        if(!better(nxt, cur))
            return cur;

        cur = std::move(nxt);
    }
}

struct InsertionChoice 
{
    std::size_t at{1};
    double bestDelta{DBL_MAX};
    bool rev{false};
};

InsertionChoice findBestSplicePos(const std::size_t* p, std::size_t len,
                                  const Plasmid& plasmid,
                                  const OrienteeringProblem& inst) {
    InsertionChoice best;
    const std::size_t pl    = plasmid.seg.size();
    const std::size_t front = plasmid.seg.front();
    const std::size_t back  = plasmid.seg.back();

    for (std::size_t k{1}; k <= len; ++k) 
    {
        const std::size_t A  = p[k - 1];
        const std::size_t B  = (k == len) ? inst.endNode : p[k];
        const double AB      = inst.paths(A, B);
        const double fw      = inst.paths(A, front) + inst.paths(back, B) - AB;
        const double bw      = inst.paths(A, back)  + inst.paths(front, B) - AB;

        if(fw < best.bestDelta) 
        {
            best.bestDelta = fw;
            best.at        = k;
            best.rev       = false;
        }
        if(bw < best.bestDelta) 
        {
            best.bestDelta = bw;
            best.at        = k;
            best.rev       = true;
        }
    }
    return best;
}
void splicePlasmid(std::size_t* p, std::size_t& len, double& score, const Plasmid& plasmid, const InsertionChoice& choice, const OrienteeringProblem& inst) 
{
    const std::size_t pl = plasmid.seg.size();

    std::copy_backward(p + choice.at, p + len, p + len + pl);

    for(std::size_t k{0}; k < pl; ++k) 
    {
        const std::size_t v = choice.rev ? plasmid.seg[pl - 1 - k] : plasmid.seg[k];
        p[choice.at + k] = v;
        score += inst.profits[v];
    }

    len += pl;
}
bool trimToBudget(std::size_t* p, std::size_t& len, double& score, double& nd, Context& ctx) 
{
    const OrienteeringProblem& inst = ctx.inst;
    const Params& par = ctx.par;
    constexpr double INF{DBL_MAX};

    std::size_t* ep = ctx.sc.eprev.data();
    std::size_t* en = ctx.sc.enext.data();

    for (std::size_t k{0}; k < len; ++k) 
    {
        const std::size_t v = p[k];
        ep[v] = (k == 0) ? NONE : p[k - 1];
        en[v] = (k + 1 == len) ? inst.endNode : p[k + 1];
    }

    auto saving = [&](std::size_t v) 
    {
        const std::size_t A = ep[v];
        const std::size_t B = en[v];
        return inst.paths(A, v) + inst.paths(v, B) - inst.paths(A, B);
    };

    auto key = [&](std::size_t v) 
    {
        const double s = saving(v);
        return (s > par.eps) ? (inst.profits[v] / s) : INF;
    };

    std::size_t* cand = ctx.sc.list.data();
    std::size_t cn{0};
    
    for (std::size_t k{1}; k < len; ++k)
        if (!ctx.marked(p[k])) 
        {
            cand[cn++] = p[k];
            ctx.sc.add[p[k]] = key(p[k]);
        }
    

    std::size_t removed{0};
    while(nd > inst.TMax + par.eps) 
    {
        std::size_t bi{NONE};
        double bk{INF};

        for(std::size_t c{0}; c < cn; ++c) 
        {
            const double kv = ctx.sc.add[cand[c]];
            if(kv < bk) 
            {
                bk = kv;
                bi = c;
            }
        }
        if (bi == NONE) 
            return false;
        
        const std::size_t v = cand[bi];
        const std::size_t A = ep[v];
        const std::size_t B = en[v];

        nd    -= saving(v);
        score -= inst.profits[v];

        en[A] = B;
        if(B != inst.endNode) 
            ep[B] = A;
        
        cand[bi] = cand[--cn];
        ++removed;

        if(!ctx.marked(A))
            ctx.sc.add[A] = key(A);
        
        if(B != inst.endNode && !ctx.marked(B))
            ctx.sc.add[B] = key(B);
        
    }

    const std::size_t newLen = len - removed;
    std::size_t curV = p[0];

    for(std::size_t k{0}; k < newLen; ++k) 
    {
        p[k] = curV;
        curV = en[curV];
    }

    len = newLen;
    return true;
}

Cromosome PlasmidInjector::inject(const Cromosome& ind, const Plasmid& plasmid, Context& ctx) const 
{
    PROF_PROFILE(prof::INJECT_TOTAL);

    const OrienteeringProblem& inst = ctx.inst;
    const std::size_t n  = ind.path.size();
    const std::size_t pl = plasmid.seg.size();

    if(pl == 0 || n == 0 || n + pl > inst.cityQnt + 1) 
        return ind;
    
    ctx.newStamp();

    for(std::size_t x : plasmid.seg) 
    {
        if(x == inst.startNode || x == inst.endNode) 
            return ind;
        
        ctx.mark(x);
    }
    
    ctx.mark(inst.startNode);

    std::size_t* p = ctx.sc.path.data();
    std::size_t len{0};
    double score{ind.score};

    p[len++] = ind.path[0];
    
    for (std::size_t i{1}; i < n; ++i) 
    {
        if(!ctx.marked(ind.path[i])) 
            p[len++] = ind.path[i];

        else 
            score -= inst.profits[ind.path[i]];
        
    }

    if ((n - len) == pl || len + pl > inst.cityQnt) {
        return ind;
    }

    const InsertionChoice choice = findBestSplicePos(p, len, plasmid, inst);
    splicePlasmid(p, len, score, plasmid, choice, inst);

    double nd = inst.calcDist(p, len);

    if(nd > inst.TMax + ctx.par.eps) 
        if(!trimToBudget(p, len, score, nd, ctx)) 
            return ind;
        
    
    Cromosome mut;
    commit(mut, p, len, score, nd);
    if (mut.dist > inst.TMax + ctx.par.eps) 
        return ind;
    

    return fillWithAddPoint(std::move(mut), ctx);
}
