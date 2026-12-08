#ifndef GENETIC_REPRODUCTION_HPP
#define GENETIC_REPRODUCTION_HPP

#include "Context.hpp"
#include "Cromosome.hpp"
#include "Population.hpp"
#include "Random.hpp"

class ReproductionSelector 
{
    public:

        virtual ~ReproductionSelector() = default;
        virtual Cromosome select(const Population&, Context&) = 0;
};

class RandomSelector : public ReproductionSelector
{
    protected:

        rng::Random& r;
    
    public:

        RandomSelector(rng::Random& r)
        : r(r) {};

        Cromosome select(const Population&, Context& ctx) override;

};

class ElitistSelector : public ReproductionSelector
{
    protected:

        rng::Random& r;
    
    public:

        ElitistSelector(rng::Random& r)
        : r(r) {};

        Cromosome select(const Population&, Context& ctx) override;

};

class Reproduction
{
    protected:
        const OrienteeringProblem& op;
        rng::Random& r;

        virtual Cromosome rep(const Cromosome&, const Cromosome&, Context&) = 0;
    public:
        Reproduction(const OrienteeringProblem& op, rng::Random& r)
        : op(op), r(r) {};

        virtual ~Reproduction() = default;

        virtual Cromosome run(const Cromosome&, const Cromosome&, Context&);
};

class x1Reproduction : public Reproduction
{
    private:

        Cromosome rep(const Cromosome&, const Cromosome&, Context&) override;

    public:

        x1Reproduction(const OrienteeringProblem& op, rng::Random& r)
        : Reproduction(op, r) {};

};






#endif //< GENETIC_REPRODUTION_HPP