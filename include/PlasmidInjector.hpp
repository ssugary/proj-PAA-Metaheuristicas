#ifndef PLASMIDINJECTOR_HPP
#define PLASMIDINJECTOR_HPP

#include "Context.hpp"
#include "Cromosome.hpp"
#include "Plasmids.hpp"

enum class RouteClass 
{ 
    ELITE = 0, 
    GOOD,
    AVERAGE,
    OK, 
    BAD 
};

RouteClass classifyRoute(const Cromosome&, double);

class PlasmidInjector
{
    private:
        Cromosome fillWithAddPoint(Cromosome cur, Context& ctx) const;
    public:

        Cromosome inject(const Cromosome& ind, const Plasmid& plasmid, Context& ctx) const;
};


#endif //< PLASMIDINJECTOR_HPP
