#ifndef HEURISTICS_HPP
#define HEURISTICS_HPP

#include "Context.hpp"
#include "Cromosome.hpp"

namespace op
{
    Cromosome generateRandom(Context&);
    Cromosome generateRCL(Context&);
    Cromosome generateGRASP(Context&);

    Cromosome ruin    (const Cromosome&, double chance, Context&, std::size_t* = nullptr);
    Cromosome recreate(const Cromosome&, Context&, std::size_t* = nullptr);

    Cromosome VND(const Cromosome&, Context&);
    Cromosome VNS(const Cromosome&, int max, Context&);
    Cromosome shaking(const Cromosome&, int k, Context&, RRInfo* = nullptr);
    Cromosome grasp(const Cromosome&, int maxIt, int maxVNS, Context&);


    class Recreate 
    {
        public:

            virtual ~Recreate() = default;
            
            virtual std::size_t pickCandidate(const std::size_t*, std::size_t, const double*, double, Context&) const = 0;
            virtual std::size_t pickPosition(const std::size_t*, std::size_t, std::size_t, double, double&, Context&) const;
    };

    class ScoredRecreate : public Recreate
    {
        public:
            enum Kind { GREEDY = 0, PROFIT, BESTPOS };

            std::size_t pickCandidate(const std::size_t*, std::size_t, const double*, double, Context&) const override;

        protected:

            explicit ScoredRecreate(Kind k) : kind(k) {}

            Kind kind{GREEDY};

            virtual double score(double, double, const Context&) const = 0;
    };

    class GreedyRecreate : public ScoredRecreate
    {
        public:

            GreedyRecreate() : ScoredRecreate(GREEDY) {}

        protected:

            double score(double profit, double a, const Context& ctx) const override
            {
                return profit / ((a <= ctx.par.insertionEps) ? ctx.par.insertionEps : a);
            }
    };

    class ProfitRecreate : public ScoredRecreate
    {
        public:

            ProfitRecreate() : ScoredRecreate(PROFIT) {}

        protected:

            double score(double profit, double a, const Context&) const override 
            { 
                return profit * 1e6 - a; 
            }
    };

    class BestPositionRecreate : public ScoredRecreate
    {
        public:

            BestPositionRecreate() : ScoredRecreate(BESTPOS) {}

        protected:

            double score(double, double a, const Context&) const override 
            { 
                return -a; 
            }
    };

    class RandomRecreate : public Recreate
    {
    public:
    
        std::size_t pickCandidate(const std::size_t*, std::size_t, const double*, double, Context&) const override;

        std::size_t pickPosition(const std::size_t*, std::size_t, std::size_t, double, double&, Context&) const override;
    };

    class Ruin 
    {
        public:

            virtual ~Ruin() = default;
            virtual void select(const Cromosome&, std::size_t, std::size_t*, std::size_t, Context&) const = 0;

    };
    class RandomRuin : public Ruin
    {
        public:

            void select(const Cromosome&, std::size_t, std::size_t*, std::size_t, Context&) const override;
    };

    class SequenceRuin : public Ruin
    {
        public:

            void select(const Cromosome&, std::size_t, std::size_t*, std::size_t, Context&) const override;
    };

    class ShawRuin : public Ruin
    {
        public:

            void select(const Cromosome&, std::size_t, std::size_t*, std::size_t, Context&) const override;
    };

    class WeightedRuin : public Ruin
    {
        public:

            void select(const Cromosome&, std::size_t, std::size_t*, std::size_t, Context&) const override;

        protected:
        
            virtual double weight(std::size_t, const Cromosome&, const Context&) const = 0;
    };

    class LowestProfitRuin : public WeightedRuin
    {
        double weight(std::size_t, const Cromosome&, const Context&) const override;
    };

    class LargestSavingRuin : public WeightedRuin
    {
        double weight(std::size_t, const Cromosome&, const Context&) const override;
    };
}


#endif //< HEURISTICS_HPP
