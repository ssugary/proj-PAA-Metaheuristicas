#ifndef PLASMIDEXTRACTOR_HPP
#define PLASMIDEXTRACTOR_HPP

#include <cstddef>
#include <vector>

#include "Context.hpp"
#include "Cromosome.hpp"


struct PlasmidCandidate
{
    std::size_t start{0};
    std::size_t len{0};
};


class PlasmidExtractor
{
    public:

        virtual ~PlasmidExtractor() = default;

        virtual std::size_t pick(const std::vector<PlasmidCandidate>& candidates,
                                 const Cromosome& from,
                                 Context& ctx) const = 0;
};


class BestRatioExtractor : public PlasmidExtractor
{
    public:

        std::size_t pick(const std::vector<PlasmidCandidate>&,
                         const Cromosome&,
                         Context&) const override;
};


class ShortestExtractor : public PlasmidExtractor
{
    public:

        std::size_t pick(const std::vector<PlasmidCandidate>&,
                         const Cromosome&,
                         Context&) const override;
};


class HighestProfitExtractor : public PlasmidExtractor
{
    public:

        std::size_t pick(const std::vector<PlasmidCandidate>&,
                         const Cromosome&,
                         Context&) const override;
};


class RandomExtractor : public PlasmidExtractor
{
    public:

        std::size_t pick(const std::vector<PlasmidCandidate>&,
                         const Cromosome&,
                         Context&) const override;
};


#endif //< PLASMIDEXTRACTOR_HPP
