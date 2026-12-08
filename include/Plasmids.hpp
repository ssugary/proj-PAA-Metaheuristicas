#ifndef PLASMIDS_HPP
#define PLASMIDS_HPP

#include <cstddef>
#include <vector>


struct Plasmid
{
    std::vector<std::size_t> seg;
    int uses{0};
    int wins{0};
    int staleGens{0};
    
    double weight(double prior, double priorUses) const
    {
        return (wins + prior) / (uses + priorUses);
    }
};


#endif //< PLASMIDS_HPP
