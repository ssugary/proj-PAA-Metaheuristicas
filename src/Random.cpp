#include "Random.hpp"

namespace rng 
{
    std::size_t Random::randInt(std::size_t lo, std::size_t hi) const
    {
        if(hi < lo)
            hi = lo;

        return std::uniform_int_distribution<std::size_t>(lo, hi)(engine);
    }

    double Random::randDouble(double lo, double hi) const
    {
        if(hi < lo)
            hi = lo;

        return std::uniform_real_distribution<double>(lo, hi)(engine);
    }

    bool Random::chance(double p) const
    {
        return std::uniform_real_distribution<double>(0.0, 1.0)(engine) < p;
    }

    double Random::plasmidRate(int gen, double plasmidIni, double plasmidEnd) const
    {
        int period{200};
        
        return plasmidIni + (plasmidEnd - plasmidIni) * (1. - std::abs(static_cast<double>(((gen % period) + period) % period) / (period * 0.5) - 1.));
    }

}