#ifndef RANDOM_HPP
#define RANDOM_HPP

#include <cstddef>
#include <random>

namespace rng
{
    class Random 
    {
        private:
        
            mutable std::mt19937 engine;

        public:

            Random() 
            : engine(std::random_device{}()) {};

            Random(unsigned seed) 
            : engine(seed) {};

            std::size_t randInt(std::size_t lo, std::size_t hi) const;
            double randDouble(double lo, double hi) const;

            bool chance(double p) const;

            double plasmidRate(int, double, double) const;
    };
}
    

#endif //< RANDOM_HPP