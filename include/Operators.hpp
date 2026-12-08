#ifndef OPERATORS_HPP
#define OPERATORS_HPP

#include <cstddef>
#include <vector>

#include "Context.hpp"
#include "Cromosome.hpp"
#include "Random.hpp"

namespace op
{
    Cromosome opt2        (const Cromosome&, std::size_t I, std::size_t J, Context&);
    Cromosome opt4        (const Cromosome&, std::size_t I, std::size_t J, Context&);
    Cromosome orOpt       (const Cromosome&, std::size_t I, std::size_t J, Context&);
    Cromosome swap        (const Cromosome&, std::size_t I, std::size_t J, Context&);
    Cromosome omitPoint   (const Cromosome&, std::size_t I, std::size_t J, Context&);
    Cromosome replacePoint(const Cromosome&, std::size_t I, std::size_t J, Context&);
    Cromosome addPoint    (const Cromosome&, std::size_t I, std::size_t J, Context&);

}


#endif //< OPERATORS_HPP
