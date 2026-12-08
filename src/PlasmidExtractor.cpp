#include "PlasmidExtractor.hpp"

#include <algorithm>
#include <limits>


namespace
{
    struct Measure
    {
        double profit{0.};
        double dist{0.};
    };

    Measure measure(const Cromosome& from, const PlasmidCandidate& cand, const OrienteeringProblem& inst)
    {
        const std::size_t* b = from.path.data() + cand.start;

        Measure m;
        m.profit = inst.profits[b[0]];

        for(std::size_t k{1}; k < cand.len; ++k)
        {
            m.profit += inst.profits[b[k]];
            m.dist   += inst.paths(b[k - 1], b[k]);
        }

        return m;
    }
}


std::size_t BestRatioExtractor::pick(const std::vector<PlasmidCandidate>& candidates,
                                     const Cromosome& from,
                                     Context& ctx) const
{
    std::size_t best{NONE};
    double bestValue{-std::numeric_limits<double>::infinity()};

    for(std::size_t i{0}; i < candidates.size(); ++i)
    {
        const Measure m = measure(from, candidates[i], ctx.inst);
        const double value = m.profit / std::max(m.dist, ctx.par.insertionEps);

        if(value > bestValue)
        {
            bestValue = value;
            best = i;
        }
    }

    return best;
}


std::size_t ShortestExtractor::pick(const std::vector<PlasmidCandidate>& candidates,
                                    const Cromosome& from,
                                    Context& ctx) const
{
    std::size_t best{NONE};
    double bestValue{std::numeric_limits<double>::infinity()};

    for(std::size_t i{0}; i < candidates.size(); ++i)
    {
        const Measure m = measure(from, candidates[i], ctx.inst);
        const double edges = (candidates[i].len > 1) ? static_cast<double>(candidates[i].len - 1) : 1.;
        const double value = m.dist / edges;

        if(value < bestValue)
        {
            bestValue = value;
            best = i;
        }
    }

    return best;
}


std::size_t HighestProfitExtractor::pick(const std::vector<PlasmidCandidate>& candidates,
                                         const Cromosome& from,
                                         Context& ctx) const
{
    std::size_t best{NONE};
    double bestValue{-std::numeric_limits<double>::infinity()};

    for(std::size_t i{0}; i < candidates.size(); ++i)
    {
        const Measure m = measure(from, candidates[i], ctx.inst);
        const double value = m.profit / static_cast<double>(std::max<std::size_t>(1, candidates[i].len));

        if(value > bestValue)
        {
            bestValue = value;
            best = i;
        }
    }

    return best;
}

std::size_t RandomExtractor::pick(const std::vector<PlasmidCandidate>& candidates,
                                  const Cromosome&,
                                  Context& ctx) const
{
    if(candidates.empty())
        return NONE;

    return ctx.randomEngine.randInt(0, candidates.size() - 1);
}
