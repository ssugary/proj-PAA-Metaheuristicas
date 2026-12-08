#include "Transposon.hpp"

Cromosome RandomTransposon::attack(const Cromosome& c) const
{
    const std::size_t n = c.path.size();

    std::size_t I = 1;
    std::size_t J = n;

    const std::size_t minLen = ctx.par.transposonLenMin;
    if(n > minLen)
    {
        const std::size_t maxLen = std::clamp<std::size_t>(static_cast<std::size_t>((n - 1) * ctx.par.transposonLenMaxRatio), minLen, n - 1);
        const std::size_t len = ctx.randomEngine.randInt(minLen, maxLen);

        I = ctx.randomEngine.randInt(1, n - len);
        J = I + len;
    }

    return transp(c, I, J, ctx);
}
