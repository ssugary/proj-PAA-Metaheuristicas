#ifndef EVOLUTIONARYSOLVER_HPP
#define EVOLUTIONARYSOLVER_HPP

#include "Context.hpp"
#include "GeneticReproduction.hpp"
#include "Params.hpp"
#include "PlasmidInjector.hpp"
#include "Population.hpp"

class EvolutionarySolver
{
    protected:

        const OrienteeringProblem& inst;
        Params par;

        virtual void generatePop(Population&, Context&);

    public:

        EvolutionarySolver(const OrienteeringProblem& inst, Params par)
        : inst(inst), par(par) {}

        virtual void evolve(Population&, Context&, int) = 0;
};

class GeneticSolver : public EvolutionarySolver
{

    protected:

        std::vector<std::unique_ptr<Reproduction>> reps;
        std::vector<std::unique_ptr<ReproductionSelector>> repSels;

    public:


        GeneticSolver(const OrienteeringProblem& inst, Params par, Context& ctx)
        : EvolutionarySolver(inst, par) 
        {
            reps.push_back(std::make_unique<x1Reproduction>(inst, ctx.randomEngine));

            repSels.push_back(std::make_unique<RandomSelector>(ctx.randomEngine));
            repSels.push_back(std::make_unique<ElitistSelector>(ctx.randomEngine));
        };

        virtual void evolve(Population&, Context&, int) override;
};

class MemeticSolver : public GeneticSolver
{
    public:

        MemeticSolver(const OrienteeringProblem& inst, Params par, Context& ctx)
        : GeneticSolver(inst, par, ctx) 
        {};

        void evolve(Population&, Context&, int) override;
};


class TransgeneticSolver : public EvolutionarySolver
{
    private:

        PlasmidInjector injector;

    public:

        TransgeneticSolver(const OrienteeringProblem& inst, Params par, Context&)
        : EvolutionarySolver(inst, par) {}

        void evolve(Population&, Context&, int) override;
};

#endif //< EVOLUTIONARYSOLVER_HPP
