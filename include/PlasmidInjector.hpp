#ifndef PLASMIDINJECTOR_HPP
#define PLASMIDINJECTOR_HPP

#include "Context.hpp"
#include "Cromosome.hpp"
#include "Plasmids.hpp"


class PlasmidInjector
{
    private:
        Cromosome fillWithAddPoint(Cromosome cur, Context& ctx) const;
    public:

        Cromosome inject(const Cromosome& ind, const Plasmid& plasmid, Context& ctx) const;
};


#endif //< PLASMIDINJECTOR_HPP
