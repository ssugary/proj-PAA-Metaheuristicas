#ifndef CROMOSOME_HPP
#define CROMOSOME_HPP

#include <cmath>
#include <cstddef>
#include <vector>

inline constexpr std::size_t NONE{static_cast<std::size_t>(-1)};

struct Cromosome
{
    std::vector<std::size_t> path;

    double score{0.};
    double dist{0.};
    double fitness{0.};
};

inline void commit(Cromosome& c, const std::size_t* p, std::size_t len, double score, double dist)
{
    c.path.assign(p, p + len);
    c.score = score;
    c.dist = dist;
    c.fitness = score;
}

inline bool better(const Cromosome& a, const Cromosome& b)
{
    if(std::fabs(a.fitness - b.fitness) > 0.)
        return a.fitness > b.fitness;

    return a.dist < b.dist;
}

#endif //< CROMOSOME_HPP
