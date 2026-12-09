#include "Context.hpp"

#include <algorithm>
#include <cassert>
#include <cfloat>
#include <cmath>


Context::Context(const OrienteeringProblem& inst, const Params& par, unsigned seed)
:
    inst(inst),
    par(par),
    randomEngine(seed),
    ruins(5, par.alnsLambda, par.alnsMinWeight),
    recreates(4, par.alnsLambda, par.alnsMinWeight),
    plasmidPools(4, par.plasmidLambda, par.plasmidMinWeight)
{

    this->par.plasmidFim = 1 - this->par.plasmidIni;
    const std::size_t n = inst.cityQnt;

    sc.path.assign(n + 1, 0);
    sc.pos.assign(n, NONE);
    sc.list.assign(n + 1, 0);
    sc.add.assign(n + 1, 0.);
    sc.eprev.assign(n + 1, NONE);
    sc.enext.assign(n + 1, NONE);
    sc.stamp.assign(n + 1, 0);
    sc.kbuf.assign(2 * par.neighK + 4, 0);

    lk.configure(par.lkMaxDepth, par.lkBreadth1, par.lkBreadth2, par.lkBreadth3,
                 par.lkBreadth4, par.lkEps);
    lk.init(inst.paths, inst.neighbors, inst.startNode, inst.endNode);
}

void Context::reward(const RRInfo& info, double score)
{
    ruins.update(info.ruin, score);
    recreates.update(info.recreate, score);
}

void Context::newStamp()
{
    if(++sc.gen == 0)
    {
        std::fill(sc.stamp.begin(), sc.stamp.end(), 0u);
        sc.gen = 1;
    }
}

void Context::loadPath(const Cromosome& ind)
{
    std::copy(ind.path.begin(), ind.path.end(), sc.path.begin());
}

void Context::loadPathIndexed(const Cromosome& ind)
{
    assert(ind.path.size() <= sc.path.size());
    
    std::copy(ind.path.begin(), ind.path.end(), sc.path.begin());
    newStamp();

    for(std::size_t i{0}; i < ind.path.size(); ++i)
    {
        sc.pos[ind.path[i]] = i;
        mark(ind.path[i]);
    }
}


void OrienteeringProblem::buildNeighbors(std::size_t k)
{
    neighbors.assign(cityQnt, std::vector<std::size_t>{});

    if(cityQnt > 1)
    {
        const std::size_t K = std::min<std::size_t>(cityQnt - 1, k);

        std::vector<std::size_t> idx;
        idx.reserve(cityQnt);

        for(std::size_t i{0}; i < cityQnt; ++i)
        {
            const double* rowSrc = paths.row(i);

            idx.clear();

            for(std::size_t j{0}; j < cityQnt; ++j)
                if(j != i)
                    idx.push_back(j);

            std::partial_sort(idx.begin(), idx.begin() + K, idx.end(),
                              [rowSrc](std::size_t a, std::size_t b) { return rowSrc[a] < rowSrc[b]; });

            neighbors[i].assign(idx.begin(), idx.begin() + K);
        }
    }
}

void OrienteeringProblem::calcScore(Cromosome& ind) const
{
    if(ind.path.empty())
    {
        ind.score = ind.dist = ind.fitness = 0.;
        return;
    }

    ind.score = profits[ind.path[0]];
    ind.dist  = 0.;

    std::size_t prev = ind.path[0];

    for(std::size_t i{1}; i < ind.path.size(); ++i)
    {
        ind.dist  += paths.row(prev)[ind.path[i]];
        ind.score += profits[ind.path[i]];
        prev = ind.path[i];
    }

    ind.dist  += paths.row(prev)[endNode];

    if(endNode != startNode)
        ind.score += profits[endNode];

    ind.fitness = ind.score;
}
double OrienteeringProblem::calcDist(const std::size_t* route, std::size_t len) const 
{
    if (!route || len == 0) 
        return 0.;
    
    double dist{0.};

    for (std::size_t i{0}; i + 1 < len; ++i) 
        dist += paths(route[i], route[i + 1]);
    
    dist += paths(route[len - 1], endNode);
    
    return dist;
}

std::size_t AdaptativeSelector::select(const rng::Random& random) const
{
    double total{0.};

    for(const double x : w)
        total += x;

    double r = random.randDouble(0., total);

    for(std::size_t i{0}; i < w.size(); ++i)
    {
        r -= w[i];

        if(r <= 0.)
            return i;
    }

    return w.size() - 1;
}

void AdaptativeSelector::update(std::size_t i, double rho)
{
    pi[i] += rho;
    ++u[i];

    segPi[i] += rho;
    ++segU[i];
    ++segCalls;

    if(segCalls >= segSize)
    {
        double segTotalRho{0.};
        for(auto r : segPi)
            segTotalRho += r;

        if(segTotalRho > 0.)
        {
            for(std::size_t k{0}; k < w.size(); ++k)
                if(segU[k] > 0)
                    w[k] = std::max(minw, (1. - lambda) * w[k] + lambda * std::min(1., segPi[k] / segU[k]));
                
        }

        std::fill(segPi.begin(), segPi.end(), 0.);
        std::fill(segU.begin(), segU.end(), 0);
        segCalls = 0;
    }
}


