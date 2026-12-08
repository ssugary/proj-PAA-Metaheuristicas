#include "EvolutionarySolver.hpp"

#include <chrono>
#include <iostream>
#include <utility>

#include "Cromosome.hpp"
#include "Heuristics.hpp"
#include "Operators.hpp"
#include "Profile.hpp"

void EvolutionarySolver::generatePop(Population& pop, Context& ctx)
{
    PROF_PROFILE(prof::GEN_POP);

    if(par.popIni <= 0)
        return;

    const std::size_t popNonGrasp = static_cast<std::size_t>((1.0 - par.initGraspRatio) * par.popIni);

    if(pop.pop.empty())
    {
        std::size_t i{0};

        for(; i + 1 < par.popIni && i < popNonGrasp; i += 2)
        {
            pop.pop.push_back(op::VND(op::generateRCL(ctx), ctx));
            pop.pop.push_back(op::generateRandom(ctx));
        }

        for(; i < par.popIni; ++i)
            pop.pop.push_back(op::grasp(op::generateRCL(ctx), par.graspPartidas, par.graspVNS, ctx));
    }
}

void GeneticSolver::evolve(Population& pop, Context& ctx, int genQnt)
{
    if(genQnt <= 0 || par.popIni <= 0)
        return;

    this->generatePop(pop, ctx);

    int imp{0};
    for(int g{0}; g < genQnt && imp < 10; ++g)
    {
        std::sort(pop.pop.begin(), pop.pop.end(), [&](const Cromosome& a, const Cromosome& b) 
        {
            return a.score > b.score;
        });

        pop.pop.resize(ctx.par.popIni);
        std::vector<Cromosome> childs;
        for(auto& ind : pop.pop)
        {

            if(ctx.randomEngine.chance(ctx.par.repChance))
                childs.push_back(reps[0]->run(ind, repSels[0]->select(pop, ctx), ctx));

            if(ctx.randomEngine.chance(ctx.par.mutChance))
            {
                Cromosome mut;

                if(ctx.randomEngine.chance(0.5))
                    mut = op::swap(ind, 0, ind.path.size(), ctx);
                else    
                    mut = op::recreate(op::ruin(ind, 0.5, ctx), ctx);

                if(inst.feasible(mut))
                    ind = std::move(mut);
            }
            
        }
        
        pop.pop.reserve(pop.pop.size() + childs.size());
        pop.pop.insert(pop.pop.end(), childs.begin(), childs.end());
    }   
    
}


void TransgeneticSolver::evolve(Population& pop, Context& ctx, int genQnt)
{
    if(genQnt <= 0 || par.popIni <= 0)
        return;

    using Clock = std::chrono::steady_clock;
    const auto tStart = Clock::now();
    double ttbMs{0.};

    this->generatePop(pop, ctx);

    Cromosome lastElite = pop.pop[pop.getBestIndividual()];
    int imp{0};
    auto elapsedMs = [&]() 
    {
        return std::chrono::duration<double, std::milli>(Clock::now() - tStart).count();
    };
    
    ttbMs = elapsedMs();
    int gg{0};

    for(int g{0}; g < genQnt && imp < par.maxStagnation; ++g, ++gg)
    {
        {
            PROF_PROFILE(prof::EXTRACT);
            pop.extractPlasmids(ctx);
        }

        for(auto& ind : pop.pop)
        {
            Cromosome mut;
            Plasmid* plasmid{nullptr};
            std::size_t poolUsed{NONE};
            RouteClass rClass{RouteClass::BAD};

            if(ctx.randomEngine.chance(ctx.randomEngine.plasmidRate(g, par.plasmidIni, par.plasmidFim)))
            {
                PROF_PROFILE(prof::PICK_PLASMID);

                rClass = classifyRoute(ind, lastElite.fitness);

                plasmid = pop.pickPlasmid(ctx, rClass, &poolUsed);

                if(plasmid == nullptr)
                    continue;

                ++plasmid->uses;
                mut = injector.inject(ind, *plasmid, ctx);

            }
            else
            {
                PROF_PROFILE(prof::MUT_TRANSPOSON);

                if(pop.transposons.empty())
                    continue;

                const std::size_t which = ctx.randomEngine.randInt(0, pop.transposons.size() - 1);

                mut = pop.transposons[which]->attack(ind);
            }

            const bool improved = [&]
            {
                PROF_PROFILE(prof::ACCEPT);
                return inst.feasible(mut) && better(mut, ind);
            }();

            if(plasmid != nullptr)
            {
                double rho{0.};

                if(improved)
                {
                    ++plasmid->wins;
                    plasmid->staleGens = 0;
                    rho = better(mut, lastElite) ? par.plasmidRho1 : par.plasmidRho2;
                }

                if(poolUsed != NONE)
                    ctx.plasmidPools[static_cast<std::size_t>(rClass)].update(poolUsed, rho);
            }

            if(improved)
                ind = std::move(mut);        
            
            if(ctx.randomEngine.chance(0.01) && ind.path.size() > 4)
            {
                const std::size_t I = ctx.randomEngine.randInt(1, ind.path.size() - 2);
                const std::size_t J = ctx.randomEngine.randInt(I + 1, ind.path.size());
                Cromosome c = op::VND(op::omitPoint(ind, I, J, ctx), ctx);

                if(inst.feasible(c) && better(c, ind))
                    ind = std::move(c);
            }
            
        }

        std::size_t bestIdx = pop.getBestIndividual();
        imp++;
        if(better(pop.pop[bestIdx], lastElite))
        {
            PROF_PROFILE(prof::ELITE_GRASP);

            imp = 0;
            Cromosome lkOptimized = op::grasp(op::opt4(pop.pop[bestIdx], 1, pop.pop[bestIdx].path.size(), ctx), par.eliteGraspPartidas ,par.eliteGraspVNS, ctx);

            if(better(lkOptimized, pop.pop[bestIdx]))
                pop.pop[bestIdx] = std::move(lkOptimized);

            lastElite = pop.pop[bestIdx];
            ttbMs = elapsedMs();
        }

    }
    std::fprintf(stderr, "[ttb] %.3f %.3f\n", elapsedMs(), ttbMs);
}

void MemeticSolver::evolve(Population& pop, Context& ctx, int genQnt)
{
    if(genQnt <= 0 || par.popIni <= 0)
        return;

    this->generatePop(pop, ctx);

    int imp{0};

    for(int g{0}; g < genQnt && imp < 10; ++g)
    {
        std::sort(pop.pop.begin(), pop.pop.end(), [&](const Cromosome& a, const Cromosome& b) 
        {
            return a.score > b.score;
        });

        pop.pop.resize(ctx.par.popIni);
        std::vector<Cromosome> childs;
        int i{0};
        for(auto& ind : pop.pop)
        {

            if(ctx.randomEngine.chance(ctx.par.repChance))
                childs.push_back(reps[0]->run(ind, repSels[0]->select(pop, ctx), ctx));

            if(ctx.randomEngine.chance(ctx.par.mutChance))
            {
                Cromosome mut;
                if(ctx.randomEngine.chance(0.5))
                    mut = op::swap(ind, 0, ind.path.size(), ctx);
                else    
                    mut = op::recreate(op::ruin(ind, 0.5, ctx), ctx);
                
                if(inst.feasible(mut))
                    ind = std::move(mut);
            }

            if(i++ <= par.memeticLSK && ctx.randomEngine.chance(par.memeticLSChance))
                ind = op::opt2(ind, 1, ind.path.size(), ctx);
            
            
        }
        
        pop.pop.reserve(pop.pop.size() + childs.size());
        pop.pop.insert(pop.pop.end(), childs.begin(), childs.end());
    }   
    
}