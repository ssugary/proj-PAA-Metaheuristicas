#ifndef POPULATION_HPP
#define POPULATION_HPP

#include <cstddef>
#include <functional>
#include <memory>
#include <vector>

#include "Context.hpp"
#include "Cromosome.hpp"
#include "PlasmidExtractor.hpp"
#include "PlasmidInjector.hpp"
#include "Plasmids.hpp"
#include "Transposon.hpp"
#include "Heuristics.hpp"


class Population
{
    public:

        std::vector<Cromosome> pop;

        std::vector<Plasmid> ratioPlasmids;
        std::vector<Plasmid> shortestPlasmids;
        std::vector<Plasmid> highestProfitPlasmids;
        std::vector<Plasmid> randomPlasmids;

        std::vector<std::unique_ptr<PlasmidExtractor>> extractors;
        std::vector<std::unique_ptr<Transposon>> transposons;
        

        Population(const std::vector<std::function<TransposonAttack>>&, Context&);

        std::size_t getBestIndividual() const;
        std::size_t getWorstIndividual() const;

        void extractPlasmids(Context&);

        Plasmid* pickPlasmid(Context&, const RouteClass&, std::size_t* =nullptr);
};


#endif //< POPULATION_HPP
