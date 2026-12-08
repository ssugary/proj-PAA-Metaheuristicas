#include "Population.hpp"
#include "PlasmidInjector.hpp"

#include <algorithm>
#include <iterator>
#include <utility>

Population::Population(const std::vector<std::function<TransposonAttack>>& trans, Context& ctx)
{
    extractors.push_back(std::make_unique<BestRatioExtractor>());
    extractors.push_back(std::make_unique<ShortestExtractor>());
    extractors.push_back(std::make_unique<HighestProfitExtractor>());
    extractors.push_back(std::make_unique<RandomExtractor>());

    for(const auto& f : trans)
        transposons.push_back(std::make_unique<RandomTransposon>(f, ctx));
}

std::size_t Population::getBestIndividual() const
{
    if(pop.empty())
        return 0;

    std::size_t bestIdx{0};

    for(std::size_t i{1}; i < pop.size(); ++i)
        if(better(pop[i], pop[bestIdx]))
            bestIdx = i;

    return bestIdx;
}

std::size_t Population::getWorstIndividual() const
{
    if(pop.empty())
        return 0;

    std::size_t worstIdx{0};

    for(std::size_t i{1}; i < pop.size(); ++i)
        if(better(pop[worstIdx], pop[i]))
            worstIdx = i;

    return worstIdx;
}

void Population::extractPlasmids(Context& ctx)
{
    const Params& par = ctx.par;
    const std::size_t P = pop.size();

    std::vector<Plasmid>* pools[] = {&ratioPlasmids, &shortestPlasmids, &highestProfitPlasmids, &randomPlasmids};

    for(auto* pool : pools)
        std::erase_if(*pool, [&](const Plasmid& p) 
        { 
            return p.uses >= par.plasmidMaxUsos && p.wins == 0; 
        });

    if(P == 0 || extractors.empty()) 
        return;

    const std::size_t eliteSize = std::max<std::size_t>(3, static_cast<std::size_t>(P * par.plasmidDonorRatio));
    const std::size_t topN = std::min<std::size_t>(eliteSize, P);

    std::vector<std::size_t> indices(P);
    std::iota(indices.begin(), indices.end(), 0);
    
    std::partial_sort(indices.begin(), indices.begin() + topN, indices.end(),
        [this](std::size_t a, std::size_t b) {
            return better(pop[a], pop[b]);
        });

    std::vector<std::size_t> donors;
    donors.reserve(topN + 3);

    for(std::size_t i{0}; i < topN; ++i) 
        donors.push_back(indices[i]);

    auto exists = [&pools](const std::size_t* b, std::size_t len) 
    {
        const std::size_t b_front = b[0];
        const std::size_t b_back = b[len - 1];

        for (auto* pool : pools) 
        {
            
            for (const auto& pl : *pool) 
            {
                if(pl.seg.size() != len)
                    continue;
                
                bool matchDirect = (b_front == pl.seg.front() && b_back == pl.seg.back());
                bool matchReverse = (b_front == pl.seg.back() && b_back == pl.seg.front());
                
                if(!matchDirect && !matchReverse) 
                    continue;

                if((matchDirect && std::equal(b, b + len, pl.seg.begin())) || 
                    (matchReverse && std::equal(b, b + len, pl.seg.rbegin()))) 
                        return true;
            }
        }
        return false;
    };

    std::vector<PlasmidCandidate> cands;
    cands.reserve(50);

    for(std::size_t t{0}; t < donors.size(); ++t)
    {
        const std::size_t idx = indices[t];
        const auto& p = pop[idx].path;
        
        const std::size_t maxLen = std::min<std::size_t>( p.size() > 2 ? p.size() - 2 : 0, std::max(par.plasmidLenMin, static_cast<std::size_t>(p.size() * par.plasmidLenMaxRatio)));

        if(maxLen < par.plasmidLenMin) 
            continue;

        const int takes = (t == 0) ? par.plasmidTop1 : ((t == 1) ? par.plasmidTop2 : par.plasmidTop3);

        for(int e{0}; e < takes; ++e)
        {
            cands.clear();
            
            const int candQnt = std::max<int>(10, static_cast<int>(p.size() * par.plasmidCandRatio));

            for(int c{0}; c < candQnt; ++c) 
            {
                std::size_t len = ctx.randomEngine.randInt(par.plasmidLenMin, maxLen);
                std::size_t st  = ctx.randomEngine.randInt(1, p.size() - len);

                if (!exists(p.data() + st, len)) 
                    cands.push_back({st, len});
            }

            if(cands.empty()) 
                continue;

            const std::size_t slotQnt = std::min(extractors.size(), std::size(pools));

            for(std::size_t x{0}; x < slotQnt; ++x) 
            {
                if(!extractors[x] || pools[x]->size() >= par.plasmidMax) 
                    continue;
                
                std::size_t c_idx = extractors[x]->pick(cands, pop[idx], ctx);
            
                if (c_idx != NONE && c_idx < cands.size()) 
                {
                    auto startIt = p.begin() + cands[c_idx].start;
                    pools[x]->push_back({std::vector<std::size_t>(startIt, startIt + cands[c_idx].len)});
                }
            }
        }
    }
}

Plasmid* Population::pickPlasmid(Context& ctx, const RouteClass& r, std::size_t* poolUsed)
{
    const Params& par = ctx.par;

    std::vector<Plasmid>* pools[] =
    {
        &ratioPlasmids,
        &shortestPlasmids,
        &highestProfitPlasmids,
        &randomPlasmids
    };

    std::vector<double> poolWeights = ctx.plasmidPools[static_cast<std::size_t>(r)].w;

    double totalPoolWeight{0.};

    for(std::size_t i{0}; i < 4; ++i)
        if(!pools[i]->empty())
            totalPoolWeight += poolWeights[i];

    if(totalPoolWeight <= 0.)
        return nullptr;

    double rPool = ctx.randomEngine.randDouble(0., totalPoolWeight);
    std::size_t chosenPoolIndex{NONE};

    for(std::size_t i{0}; i < 4; ++i)
    {
        if(pools[i]->empty())
            continue;

        chosenPoolIndex = i;
        rPool -= poolWeights[i];

        if(rPool <= 0.)
            break;
    }

    if(poolUsed)
        *poolUsed = chosenPoolIndex;

    std::vector<Plasmid>* chosenPool = pools[chosenPoolIndex];

    double totalPlasmidWeight{0.};

    for(const Plasmid& pl : *chosenPool)
        totalPlasmidWeight += pl.weight(par.plasmidPeso, par.plasmidPesoUsos);
    

    if(totalPlasmidWeight <= 0.)
        return nullptr;

    double rPlasmid = ctx.randomEngine.randDouble(0., totalPlasmidWeight);

    for(Plasmid& pl : *chosenPool)
    {
        rPlasmid -= pl.weight(par.plasmidPeso, par.plasmidPesoUsos);

        if(rPlasmid <= 0.)
            return &pl;
    }


    return &chosenPool->back();
}