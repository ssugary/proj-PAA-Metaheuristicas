#include "Operators.hpp"

#include <algorithm>
#include <cmath>

#include "Profile.hpp"

Cromosome op::opt2(const Cromosome& ind, std::size_t I, std::size_t J, Context& ctx)
{
    PROF_PROFILE(prof::OPT2_TOTAL);

    const OrienteeringProblem& inst = ctx.inst;
    const Params& par = ctx.par;

    if(ind.path.size() < 3 || I < 1 || J <= I)
        return ind;

    ctx.loadPathIndexed(ind);

    std::size_t* p   = ctx.sc.path.data();
    std::size_t* pos = ctx.sc.pos.data();

    const std::size_t n = ind.path.size();

    bool improved{true};
    bool changed{false};
    double moved{0.};

    while(improved)
    {
        improved = false;

        std::size_t bestI{0}, bestJ{0};
        double bestDelta{-par.opt2MinDelta};

        for(std::size_t i{I}; i + 1 < J; ++i)
        {
            const std::size_t A = p[i - 1];
            const std::size_t B = p[i];

            const double* rowA = inst.paths.row(A);
            const double* rowB = inst.paths.row(B);
            const double dAB = rowA[B];

            for(std::size_t j{i + 1}; j <= J; ++j)
            {
                const std::size_t C = p[j - 1];
                const std::size_t D = (j == n) ? inst.endNode : p[j];

                const double delta = rowA[C] + rowB[D] - dAB - inst.paths.row(C)[D];

                if(delta < bestDelta)
                {
                    bestDelta = delta;
                    bestI = i;
                    bestJ = j;
                }
            }
        }

        if(bestJ != 0)
        {
            std::reverse(p + bestI, p + bestJ);

            for(std::size_t k{bestI}; k < bestJ; ++k)
                pos[p[k]] = k;

            moved += bestDelta;
            improved = true;
            changed = true;
        }
    }

    if(!changed)
        return ind;

    Cromosome res = ind;
    commit(res, p, n, ind.score, ind.dist + moved);

    return res;
}

Cromosome op::opt4(const Cromosome& ind, std::size_t I, std::size_t J, Context& ctx)
{
    const OrienteeringProblem& inst = ctx.inst;
    const Params& par = ctx.par;

    const std::size_t n = ind.path.size();

    if(I < 1 || J <= I || J - I < 3 || inst.neighbors.empty())
        return ind;

    const std::size_t segN = J - I;
    const std::size_t a = ind.path[I - 1];
    const std::size_t b = (J == n) ? inst.endNode : ind.path[J];

    std::vector<std::size_t> sub(ind.path.begin() + (I - 1), ind.path.begin() + J);

    ctx.lk.setEnds(a, b);
    ctx.lk.run(sub);
    ctx.lk.setEnds(inst.startNode, inst.endNode);

    const auto& cyc = ctx.lk.cycle();
    const std::size_t m = cyc.size();
    const bool closed = (a == b);

    if(m != (closed ? segN + 1 : segN + 2))
        return ind;

    std::size_t s{0};

    while(s < m && cyc[s] != a)
        ++s;

    if(s == m)
        return ind;

    const bool backward = !closed && cyc[(s + 1) % m] == b;

    double oldC{0.};

    for(std::size_t k{1}; k < sub.size(); ++k)
        oldC += inst.paths(sub[k - 1], sub[k]);

    oldC += inst.paths(sub.back(), b);

    std::size_t* out = ctx.sc.list.data();
    std::copy(ind.path.begin(), ind.path.begin() + I, out);

    for(std::size_t k{1}; k <= segN; ++k)
        out[I + k - 1] = backward ? cyc[(s + m - k) % m] : cyc[(s + k) % m];

    std::copy(ind.path.begin() + J, ind.path.end(), out + J);

    double newC{0.};

    for(std::size_t k{I}; k < J; ++k)
        newC += inst.paths(out[k - 1], out[k]);

    newC += inst.paths(out[J - 1], b);

    if(newC >= oldC - par.eps)
        return ind;

    Cromosome res = ind;
    commit(res, out, n, ind.score, ind.dist - oldC + newC);

    return res;
}

Cromosome op::swap(const Cromosome& ind, std::size_t I, std::size_t J, Context& ctx)
{
    const OrienteeringProblem& inst = ctx.inst;

    const std::size_t n = ind.path.size();

    if(J <= I || J - I < 3)
        return ind;

    const std::size_t lo = std::max<std::size_t>(I, 1);

    if(J <= lo + 1)
        return ind;

    const std::size_t i1 = ctx.randomEngine.randInt(lo, J - 1);
    const std::size_t i2 = ctx.randomEngine.randInt(lo, J - 1);

    if(i1 == i2)
        return ind;

    ctx.loadPath(ind);

    std::size_t* p = ctx.sc.path.data();

    std::size_t es[4];
    int ec{0};

    for(std::size_t i : {i1, i2})
    {
        const std::size_t ks[2] = {(i == 0) ? NONE : i - 1, i};

        for(std::size_t k : ks)
        {
            if(k == NONE)
                continue;

            bool dup{false};

            for(int t{0}; t < ec; ++t)
                if(es[t] == k)
                    dup = true;

            if(!dup)
                es[ec++] = k;
        }
    }

    auto edgeAt = [&](std::size_t k)
    {
        return inst.paths(p[k], (k + 1 == n) ? inst.endNode : p[k + 1]);
    };

    double before{0.};

    for(int t{0}; t < ec; ++t)
        before += edgeAt(es[t]);

    std::swap(p[i1], p[i2]);

    double after{0.};

    for(int t{0}; t < ec; ++t)
        after += edgeAt(es[t]);

    Cromosome res = ind;
    commit(res, p, n, ind.score, ind.dist - before + after);

    return res;
}

Cromosome op::omitPoint(const Cromosome& ind, std::size_t I, std::size_t J, Context& ctx)
{
    const OrienteeringProblem& inst = ctx.inst;

    const std::size_t n = ind.path.size();

    if(J <= I || I < 1 || J - I <= 2)
        return ind;

    ctx.loadPath(ind);

    std::size_t* p = ctx.sc.path.data();
    const std::size_t rm = ctx.randomEngine.randInt(I, J - 1);

    const std::size_t prev = p[rm - 1];
    const std::size_t cur  = p[rm];
    const std::size_t next = (rm + 1 == n) ? inst.endNode : p[rm + 1];

    const double dist = ind.dist - inst.paths(prev, cur) - inst.paths(cur, next) + inst.paths(prev, next);

    std::copy(p + rm + 1, p + n, p + rm);

    Cromosome res = ind;
    commit(res, p, n - 1, ind.score - inst.profits[cur], dist);

    return res;
}

Cromosome op::replacePoint(const Cromosome& ind, std::size_t I, std::size_t J, Context& ctx)
{
    PROF_PROFILE(prof::REPLACE_TOTAL);

    const OrienteeringProblem& inst = ctx.inst;
    const Params& par = ctx.par;

    if(J <= I || I < 1 || J - I < 2)
        return ind;

    ctx.loadPathIndexed(ind);
    ctx.mark(inst.endNode);

    std::size_t* p = ctx.sc.path.data();
    const std::size_t n = ind.path.size();

    double bestScore = ind.fitness;
    double bestDist  = ind.dist;
    std::size_t bestI{NONE}, bestC{NONE};

    std::size_t* cand = ctx.sc.list.data();
    std::size_t candN{0};

    for(std::size_t c{0}; c < inst.cityQnt; ++c)
        if(!ctx.marked(c))
            cand[candN++] = c;

    if(candN == 0)
        return ind;

    double maxPath{0.};

    for(std::size_t i{I}; i < J; ++i)
        if(inst.profits[p[i]] > maxPath)
            maxPath = inst.profits[p[i]];

    double minCand{1e300};

    for(std::size_t k{0}; k < candN; ++k)
        if(inst.profits[cand[k]] < minCand)
            minCand = inst.profits[cand[k]];

    const bool filterProfit = (minCand < maxPath - par.eps);

    for(std::size_t k{0}; k < candN; ++k)
    {
        const std::size_t c = cand[k];
        const double* rowC = inst.paths.row(c);

        for(std::size_t i{I}; i < J; ++i)
        {
            const std::size_t cur = p[i];

            if(filterProfit && inst.profits[c] < inst.profits[cur] - par.eps)
                continue;

            const std::size_t prev = p[i - 1];
            const std::size_t next = (i + 1 == n) ? inst.endNode : p[i + 1];

            const double d = ind.dist - inst.paths(prev, cur) - inst.paths(cur, next)
                           + rowC[prev] + rowC[next];

            if(d > inst.TMax + par.eps)
                continue;

            const double s = ind.score - inst.profits[cur] + inst.profits[c];

            if(s > bestScore + par.eps || (std::fabs(s - bestScore) <= par.eps && d < bestDist - par.eps))
            {
                bestScore = s;
                bestDist  = d;
                bestI     = i;
                bestC     = c;
            }
        }
    }

    if(bestC == NONE)
        return ind;

    p[bestI] = bestC;

    Cromosome res = ind;
    commit(res, p, n, bestScore, bestDist);

    return res;
}

Cromosome op::addPoint(const Cromosome& ind, std::size_t I, std::size_t J, Context& ctx)
{
    const OrienteeringProblem& inst = ctx.inst;
    const Params& par = ctx.par;

    if(J <= I || I < 1)
        return ind;

    ctx.loadPathIndexed(ind);
    ctx.mark(inst.endNode);

    std::size_t* p = ctx.sc.path.data();
    const std::size_t n = ind.path.size();

    double bestRatio{-1.};
    double bestAdd{0.};
    std::size_t bestC{NONE}, bestPos{NONE};

    for(std::size_t c{0}; c < inst.cityQnt; ++c)
    {
        if(ctx.marked(c))
            continue;

        const double* rowC = inst.paths.row(c);

        for(std::size_t q{I}; q <= J; ++q)
        {
            const std::size_t u = p[q - 1];
            const std::size_t v = (q == n) ? inst.endNode : p[q];

            const double a = rowC[u] + rowC[v] - inst.paths(u, v);

            if(ind.dist + a > inst.TMax + par.eps)
                continue;

            const double r = inst.profits[c] / ((a <= par.insertionEps) ? par.insertionEps : a);

            if(r > bestRatio)
            {
                bestRatio = r;
                bestAdd   = a;
                bestC     = c;
                bestPos   = q;
            }
        }
    }

    if(bestC == NONE)
        return ind;

    std::copy_backward(p + bestPos, p + n, p + n + 1);
    p[bestPos] = bestC;

    Cromosome res = ind;
    commit(res, p, n + 1, ind.score + inst.profits[bestC], ind.dist + bestAdd);

    return res;
}
