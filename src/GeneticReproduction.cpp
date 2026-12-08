#include "GeneticReproduction.hpp"
#include "Context.hpp"
#include "Cromosome.hpp"
#include "Heuristics.hpp"

#include <algorithm>
#include <cstddef>

Cromosome RandomSelector::select(const Population& p, Context&)
{
    if(p.pop.empty())
        return Cromosome{};

    return p.pop[r.randInt(0, p.pop.size() - 1)];
}

Cromosome ElitistSelector::select(const Population& p, Context&)
{
    if(p.pop.empty())
        return Cromosome{};

    const std::size_t elite = std::min<std::size_t>(
        p.pop.size(), static_cast<std::size_t>(std::max(1, 3)));

    return p.pop[r.randInt(0, elite - 1)];
}

Cromosome Reproduction::run(const Cromosome& m1, const Cromosome& m2, Context& ctx)
{
    Cromosome child = rep(m1, m2, ctx);

    op.calcScore(child);

    int guard{0};

    while(child.dist > op.TMax)
        child = op::recreate(op::ruin(child, r.randDouble(0.01, ++guard/32.), ctx), ctx);

    
    return op::recreate(child, ctx);
}

Cromosome x1Reproduction::rep(const Cromosome& m1, const Cromosome& m2, Context& ctx)
{
    const std::size_t n1 = m1.path.size();
    const std::size_t n2 = m2.path.size();

    if(n1 <= 3 || n2 <= 1)
        return m1;

    const OrienteeringProblem& inst = ctx.inst;

    const std::size_t I = r.randInt(1, n1 - 2);
    const std::size_t J = r.randInt(I + 1, n1 - 1);

    std::size_t* out = ctx.sc.list.data();
    const std::size_t cap = ctx.sc.list.size();

    ctx.newStamp();
    ctx.mark(inst.startNode);
    ctx.mark(inst.endNode);

    std::size_t len{0};

    for(std::size_t i{0}; i < I && len < cap; ++i)
    {
        out[len++] = m1.path[i];
        ctx.mark(m1.path[i]);
    }

    for(std::size_t i{I}; i < J && len < cap; ++i)
    {
        out[len++] = m1.path[i];
        ctx.mark(m1.path[i]);
    }

    std::size_t scanned{0};

    while(len < n1 && len < cap && scanned < n2)
    {
        const std::size_t idx = (J + scanned) % n2;
        ++scanned;

        const std::size_t v = m2.path[idx];

        if(v == inst.endNode || ctx.marked(v))
            continue;

        out[len++] = v;
        ctx.mark(v);
    }

    for(std::size_t i{J}; i < n1 && len < cap; ++i)
    {
        if(ctx.marked(m1.path[i]))
            continue;

        out[len++] = m1.path[i];
        ctx.mark(m1.path[i]);
    }

    Cromosome child;
    child.path.assign(out, out + len);

    return child;
}
