#include "Heuristics.hpp"

#include <algorithm>
#include <cstdint>
#include <utility>

#include "Context.hpp"
#include "Operators.hpp"
#include "Profile.hpp"

namespace
{
    std::uint64_t hashPath(const std::size_t* p, std::size_t len)
    {
        std::uint64_t h{1469598103934665603ull};

        for(std::size_t i{0}; i < len; ++i)
        {
            h ^= static_cast<std::uint64_t>(p[i]);
            h *= 1099511628211ull;
        }

        return h;
    }

    std::uint64_t hashPath(const std::vector<std::size_t>& p)
    {
        return hashPath(p.data(), p.size());
    }

    const op::Ruin& getRuinOp(std::size_t idx)
    {
        static const op::RandomRuin        rRandom;
        static const op::LowestProfitRuin  rLowest;
        static const op::LargestSavingRuin rSaving;
        static const op::SequenceRuin      rSeq;
        static const op::ShawRuin          rShaw;

        static const op::Ruin* const ops[] = { &rRandom, &rLowest, &rSaving, &rSeq, &rShaw };
        return *ops[idx];
    }

    const op::Recreate& getRecreateOp(std::size_t idx)
    {
        static const op::RandomRecreate       cRandom;
        static const op::ProfitRecreate       cProfit;
        static const op::BestPositionRecreate cBestPos;
        static const op::GreedyRecreate       cGreedy;

        static const op::Recreate* const ops[] = { &cRandom, &cProfit, &cBestPos, &cGreedy };
        return *ops[idx];
    }
}

Cromosome op::generateRandom(Context& ctx)
{
    const OrienteeringProblem& inst = ctx.inst;

    Cromosome ind;
    ind.path.reserve(inst.cityQnt);
    ind.path.push_back(inst.startNode);

    std::size_t* avail = ctx.sc.list.data();
    std::size_t cnt{0};

    for(std::size_t i{0}; i < inst.cityQnt; ++i)
        if(i != inst.startNode && i != inst.endNode)
            avail[cnt++] = i;

    for(std::size_t i{cnt}; i > 1; --i)
    {
        const std::size_t j = ctx.randomEngine.randInt(0, i - 1);
        std::swap(avail[i - 1], avail[j]);
    }

    std::size_t cur = inst.startNode;
    double curDist{0.};
    double curScore{inst.profits[inst.startNode]};

    for(std::size_t k{0}; k < cnt; ++k)
    {
        const std::size_t nx = avail[k];
        const double dn = inst.paths(cur, nx);
        const double de = inst.paths(nx, inst.endNode);

        if(curDist + dn + de <= inst.TMax)
        {
            ind.path.push_back(nx);
            curDist += dn;
            curScore += inst.profits[nx];
            cur = nx;
        }
    }

    ind.score   = curScore + ((inst.endNode != inst.startNode) ? inst.profits[inst.endNode] : 0.);
    ind.dist    = curDist + inst.paths(cur, inst.endNode);
    ind.fitness = ind.score;

    return ind;
}

Cromosome op::generateRCL(Context& ctx)
{
    const OrienteeringProblem& inst = ctx.inst;
    const Params& par = ctx.par;

    Cromosome ind;
    ind.path.reserve(inst.cityQnt);
    ind.path.push_back(inst.startNode);

    ctx.newStamp();
    ctx.mark(inst.startNode);
    ctx.mark(inst.endNode);

    std::size_t cur = inst.startNode;
    double curDist{0.};
    double curScore{inst.profits[inst.startNode]};

    while(true)
    {
        std::size_t top[3]{NONE};
        double topR[3]{0.};
        int cnt{0};

        const int R = static_cast<int>(std::min<std::size_t>(par.rclSize, 3));

        const double* rowCur = inst.paths.row(cur);

        for(std::size_t i{0}; i < inst.cityQnt; ++i)
        {
            if(ctx.marked(i))
                continue;

            const double dn = rowCur[i];

            if(curDist + dn + inst.paths.row(i)[inst.endNode] > inst.TMax)
                continue;

            const double r = inst.profits[i] / ((dn <= par.rclEps) ? par.rclMinDist : dn);

            int at{0};

            while(at < cnt && topR[at] >= r)
                ++at;

            if(at >= R)
                continue;

            const int last = (cnt < R) ? cnt : R - 1;

            for(int m{last}; m > at; --m)
            {
                topR[m] = topR[m - 1];
                top[m]  = top[m - 1];
            }

            topR[at] = r;
            top[at]  = i;

            if(cnt < R)
                ++cnt;
        }

        if(cnt == 0)
            break;

        const std::size_t chosen = top[ctx.randomEngine.randInt(0, static_cast<std::size_t>(cnt - 1))];

        ind.path.push_back(chosen);
        curDist += inst.paths(cur, chosen);
        curScore += inst.profits[chosen];
        cur = chosen;
        ctx.mark(chosen);
    }

    ind.score   = curScore + ((inst.endNode != inst.startNode) ? inst.profits[inst.endNode] : 0.0);
    ind.dist    = curDist + inst.paths(cur, inst.endNode);
    ind.fitness = ind.score;

    return ind;
}

Cromosome op::generateGRASP(Context& ctx)
{
    return grasp(generateRCL(ctx), ctx.par.graspPartidas, ctx.par.graspVNS, ctx);
}


Cromosome op::recreate(const Cromosome& ind, Context& ctx, std::size_t* used)
{
    PROF_PROFILE(prof::RECREATE_TOTAL);

    const OrienteeringProblem& inst = ctx.inst;

    const std::size_t n = ind.path.size();

    if(n == 0)
        return ind;

    ctx.loadPathIndexed(ind);
    ctx.mark(inst.endNode);

    std::size_t* p = ctx.sc.path.data();
    std::size_t len = n;

    std::size_t* cand = ctx.sc.list.data();
    std::size_t candN{0};

    for(std::size_t c{0}; c < inst.cityQnt; ++c)
        if(!ctx.marked(c))
            cand[candN++] = c;

    if(candN == 0)
        return ind;

    double curDist{0.};
    double curScore{ind.score};

    for(std::size_t i{1}; i < len; ++i)
        curDist += inst.paths(p[i - 1], p[i]);

    curDist += inst.paths(p[len - 1], inst.endNode);

    double* add = ctx.sc.add.data();
    std::size_t* eprev = ctx.sc.eprev.data();
    std::size_t* enext = ctx.sc.enext.data();

    for(std::size_t k{0}; k < candN; ++k)
    {
        const std::size_t c = cand[k];
        const double* rowC = inst.paths.row(c);

        double best{1e300};
        std::size_t bp{NONE}, bn{NONE};

        for(std::size_t q{0}; q < len; ++q)
        {
            const std::size_t u = p[q];
            const std::size_t v = (q + 1 == len) ? inst.endNode : p[q + 1];
            const double a = rowC[u] + rowC[v] - inst.paths(u, v);

            if(a < best)
            {
                best = a;
                bp = u;
                bn = v;
            }
        }

        add[k]   = best;
        eprev[k] = bp;
        enext[k] = bn;
    }

    const std::size_t mode = ctx.recreates.select(ctx.randomEngine);
    if(used)
        *used = mode;

    const Recreate& strategy = getRecreateOp(mode);

    while(true)
    {
        const std::size_t bestK = strategy.pickCandidate(cand, candN, add, curDist, ctx);

        if(bestK == NONE)
            break;

        const std::size_t X = cand[bestK];

        double bestA{0.};
        const std::size_t ip = strategy.pickPosition(p, len, X, curDist, bestA, ctx);

        const std::size_t U = p[ip - 1];
        const std::size_t V = (ip == len) ? inst.endNode : p[ip];

        std::copy_backward(p + ip, p + len, p + len + 1);
        p[ip] = X;
        ++len;

        for(std::size_t k{ip}; k < len; ++k)
            ctx.sc.pos[p[k]] = k;

        ctx.mark(X);
        curDist += bestA;
        curScore += inst.profits[X];

        for(std::size_t k{0}; k < candN; ++k)
        {
            const std::size_t c = cand[k];

            if(ctx.marked(c))
                continue;

            if(eprev[k] == U && enext[k] == V)
            {
                const double* rowC = inst.paths.row(c);

                double best{1e300};
                std::size_t bp{NONE}, bn{NONE};

                for(std::size_t q{0}; q < len; ++q)
                {
                    const std::size_t u2 = p[q];
                    const std::size_t v2 = (q + 1 == len) ? inst.endNode : p[q + 1];
                    const double a = rowC[u2] + rowC[v2] - inst.paths(u2, v2);

                    if(a < best)
                    {
                        best = a;
                        bp = u2;
                        bn = v2;
                    }
                }

                add[k]   = best;
                eprev[k] = bp;
                enext[k] = bn;
            }
            else
            {
                const double* rowC = inst.paths.row(c);

                double a = rowC[U] + rowC[X] - inst.paths(U, X);

                if(a < add[k])
                {
                    add[k]   = a;
                    eprev[k] = U;
                    enext[k] = X;
                }

                a = rowC[X] + rowC[V] - inst.paths(X, V);

                if(a < add[k])
                {
                    add[k]   = a;
                    eprev[k] = X;
                    enext[k] = V;
                }
            }
        }
    }

    ctx.sc.fullValid = true;
    ctx.sc.fullLen   = len;
    ctx.sc.fullHash  = hashPath(p, len);

    Cromosome res = ind;
    commit(res, p, len, curScore, curDist);

    return res;
}

Cromosome op::VND(const Cromosome& c, Context& ctx)
{
    PROF_PROFILE(prof::VND_TOTAL);

    const Params& par = ctx.par;

    const std::uint64_t h = hashPath(c.path);

    if(ctx.sc.vndValid && ctx.sc.vndLen == c.path.size() && ctx.sc.vndHash == h)
        return c;

    Cromosome curr = c;

    for(int k{0}; k < par.vndVizinhancas; ++k)
    {
        const std::size_t n = curr.path.size();

        Cromosome t = (k == 0) ? addPoint(curr, 1, n, ctx)    :
                                 replacePoint(curr, 1, n, ctx);

        t = opt4(t, 1, t.path.size(), ctx);

        if(ctx.inst.feasible(t) && better(t, curr))
        {
            curr = std::move(t);
            k = -1;
        }
    }

    ctx.sc.vndValid = true;
    ctx.sc.vndLen   = curr.path.size();
    ctx.sc.vndHash  = hashPath(curr.path);

    return curr;
}

Cromosome op::shaking(const Cromosome& c, int k, Context& ctx, RRInfo* used)
{
    const double I = std::clamp(ctx.par.shakingBase + k * ctx.par.shakingStep, ctx.par.shakingBase, ctx.par.ruinMaxNodes);

    std::size_t rIdx{0};
    std::size_t cIdx{0};

    Cromosome res = recreate(ruin(c, I, ctx, &rIdx), ctx, &cIdx);

    if(used)
        *used = { rIdx, cIdx };

    return res;
}

Cromosome op::VNS(const Cromosome& c, int max, Context& ctx)
{
    PROF_PROFILE(prof::VNS_TOTAL);

    Cromosome curr = VND(c, ctx);

    int noImp{0};

    while(noImp < max)
    {
        int k{0};
        bool ok{false};

        while(k < ctx.par.vnsPerturbacoes)
        {
            RRInfo info;
            Cromosome lok = VND(shaking(curr, k, ctx, &info), ctx);

            if(ctx.inst.feasible(lok) && better(lok, curr))
            {
                ctx.reward(info, 1.);
                curr = std::move(lok);
                k = 0;
                ok = true;
            }
            else
            {
                ctx.reward(info, 0.);
                ++k;
            }
        }

        if(ok)
            noImp = 0;
        else
            ++noImp;
    }

    return curr;
}

Cromosome op::grasp(const Cromosome& c, int maxIt, int maxVNS, Context& ctx)
{
    Cromosome best = VNS(c, maxVNS, ctx);

    int noImp{0};
    for(int i{1}; i < maxIt && noImp < std::max(2, maxIt / 3); ++i)
    {
        Cromosome local = VNS(generateRCL(ctx), maxVNS, ctx);

        if(better(local, best))
        {
            best = std::move(local);
            noImp = 0;
        }
        else
            ++noImp;
    }

    return best;
}

Cromosome op::ruin(const Cromosome& ind, double chance, Context& ctx, std::size_t* usedRuin)
{
    PROF_PROFILE(prof::RUIN_TOTAL);

    const OrienteeringProblem& inst = ctx.inst;
    const Params& par = ctx.par;

    const std::size_t n = ind.path.size();

    if(n <= 2)
        return ind;

    const std::size_t m = n - 1;
    const std::size_t maxRem = std::min(std::size_t(ind.path.size() * par.ruinMaxNodes), m);
    const std::size_t numToRemove = std::clamp<std::size_t>(
        static_cast<std::size_t>(n * chance), std::size_t(1), maxRem);

    std::size_t* idx = ctx.sc.list.data();

    for(std::size_t i{1}; i < n; ++i)
        idx[i - 1] = i;

    const std::size_t mode = ctx.ruins.select(ctx.randomEngine);
    if(usedRuin)
        *usedRuin = mode;

    getRuinOp(mode).select(ind, numToRemove, idx, m, ctx);

    ctx.newStamp();

    double score{ind.score};

    for(std::size_t i{0}; i < numToRemove; ++i)
    {
        ctx.mark(idx[i]);
        score -= inst.profits[ind.path[idx[i]]];
    }

    std::size_t* p = ctx.sc.path.data();
    std::size_t len{0};
    double nd{0.};

    p[len++] = ind.path[0];

    for(std::size_t i{1}; i < n; ++i)
        if(!ctx.marked(i))
        {
            nd += inst.paths(p[len - 1], ind.path[i]);
            p[len++] = ind.path[i];
        }

    nd += inst.paths(p[len - 1], inst.endNode);

    Cromosome res = ind;
    commit(res, p, len, score, nd);

    return res;
}

std::size_t op::Recreate::pickPosition(const std::size_t* p, std::size_t len, std::size_t X, double, double& bestA, Context& ctx) const
{
    const OrienteeringProblem& inst = ctx.inst;
    const double* rowX = inst.paths.row(X);

    double best{1e300};
    std::size_t ip{0};

    for(std::size_t q{0}; q < len; ++q)
    {
        const std::size_t u = p[q];
        const std::size_t v = (q + 1 == len) ? inst.endNode : p[q + 1];
        const double a = rowX[u] + rowX[v] - inst.paths(u, v);

        if(a < best)
        {
            best = a;
            ip = q + 1;
        }
    }

    bestA = best;
    return ip;
}


std::size_t op::ScoredRecreate::pickCandidate(const std::size_t* cand, std::size_t candN, const double* add, double curDist, Context& ctx) const
{
    std::size_t bestK{NONE};
    double bestKey{-1e300};

    const double lim = ctx.inst.TMax + ctx.par.eps;
    const double* profits = ctx.inst.profits.data();

    for(std::size_t k{0}; k < candN; ++k)
    {
        const std::size_t c = cand[k];

        if(ctx.marked(c) || curDist + add[k] > lim)
            continue;

        double key;

            key = score(profits[c], add[k], ctx);

        if(key > bestKey)
        {
            bestKey = key;
            bestK = k;
        }
    }

    return bestK;
}

std::size_t op::RandomRecreate::pickCandidate(const std::size_t* cand, std::size_t candN, const double* add, double curDist, Context& ctx) const
{
    std::size_t pick{NONE};
    std::size_t seen{0};

    for(std::size_t k{0}; k < candN; ++k)
    {
        if(ctx.marked(cand[k]) || curDist + add[k] > ctx.inst.TMax + ctx.par.eps)
            continue;

        if(ctx.randomEngine.randInt(0, seen++) == 0)
            pick = k;
    }

    return pick;
}

std::size_t op::RandomRecreate::pickPosition(const std::size_t* p, std::size_t len, std::size_t X, double curDist, double& bestA, Context& ctx) const
{
    const OrienteeringProblem& inst = ctx.inst;
    const double* rowX = inst.paths.row(X);

    std::size_t ip{0};
    std::size_t seen{0};

    for(std::size_t q{0}; q < len; ++q)
    {
        const std::size_t u = p[q];
        const std::size_t v = (q + 1 == len) ? inst.endNode : p[q + 1];
        const double a = rowX[u] + rowX[v] - inst.paths(u, v);

        if(curDist + a > inst.TMax + ctx.par.eps)
            continue;

        if(ctx.randomEngine.randInt(0, seen++) == 0)
        {
            bestA = a;
            ip = q + 1;
        }
    }

    return ip;
}



void op::RandomRuin::select(const Cromosome&, std::size_t k, std::size_t* idx, std::size_t m, Context& ctx) const
{
    for(std::size_t i{0}; i < k; ++i)
        std::swap(idx[i], idx[i + ctx.randomEngine.randInt(0, m - 1 - i)]);
}



void op::SequenceRuin::select(const Cromosome&, std::size_t k, std::size_t* idx, std::size_t m, Context& ctx) const
{
    const std::size_t st = ctx.randomEngine.randInt(0, m - k);

    for(std::size_t i{0}; i < k; ++i)
        idx[i] = 1 + st + i;
}

void op::ShawRuin::select(const Cromosome& ind, std::size_t k, std::size_t* idx, std::size_t m, Context& ctx) const
{
    const std::size_t center = ctx.randomEngine.randInt(1, m);
    const double* row = ctx.inst.paths.row(ind.path[center]);
    const auto& path = ind.path;

    std::partial_sort(idx, idx + k, idx + m,
        [&](std::size_t a, std::size_t b) { return row[path[a]] < row[path[b]]; });
}

void op::WeightedRuin::select(const Cromosome& ind, std::size_t k, std::size_t* idx, std::size_t m, Context& ctx) const
{
    double* wt = ctx.sc.add.data();

    for(std::size_t pos{1}; pos <= m; ++pos)
        wt[pos] = weight(pos, ind, ctx);

    for(std::size_t i{0}; i < k; ++i)
    {
        double total{0.};

        for(std::size_t j{i}; j < m; ++j)
            total += wt[idx[j]];

        double r = ctx.randomEngine.randDouble(0., total);
        std::size_t pick = m - 1;

        for(std::size_t j{i}; j < m; ++j)
        {
            r -= wt[idx[j]];

            if(r <= 0.)
            {
                pick = j;
                break;
            }
        }

        std::swap(idx[i], idx[pick]);
    }
}

double op::LowestProfitRuin::weight(std::size_t pos, const Cromosome& ind, const Context& ctx) const 
{
    return 1. / std::max(ctx.inst.profits[ind.path[pos]], ctx.par.insertionEps);
}

double op::LargestSavingRuin::weight(std::size_t pos, const Cromosome& ind, const Context& ctx) const
{
    const OrienteeringProblem& inst = ctx.inst;
    const std::size_t n = ind.path.size();

    const std::size_t prev = ind.path[pos - 1];
    const std::size_t cur  = ind.path[pos];
    const std::size_t next = (pos + 1 == n) ? inst.endNode : ind.path[pos + 1];

    return std::max(inst.paths(prev, cur) + inst.paths(cur, next) - inst.paths(prev, next),ctx.par.insertionEps);
}