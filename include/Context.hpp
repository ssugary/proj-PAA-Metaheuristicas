#ifndef CONTEXT_HPP
#define CONTEXT_HPP

#include <cstdint>
#include <random>
#include <vector>

#include "Cromosome.hpp"
#include "DistanceMatrix.hpp"
#include "LKSearch.hpp"
#include "Params.hpp"
#include "Random.hpp"


struct RRInfo 
{
    std::size_t ruin{0};
    std::size_t recreate{0};
};

class AdaptativeSelector 
{
    public:

        std::vector<double> w;
        std::vector<double> pi;
        std::vector<std::size_t> u;

        std::vector<double> segPi;
        std::vector<std::size_t> segU;
        std::size_t segCalls{0};
        std::size_t segSize{40};

        double lambda{0.2};
        double minw{0.01};

        AdaptativeSelector(std::size_t n, double lambda, double minw)
        : lambda(lambda), minw(minw)
        {
            w.assign(n, 1.);
            pi.assign(n, 0.);
            u.assign(n, 0);
            segPi.assign(n, 0.);
            segU.assign(n, 0);
        }

        std::size_t select(const rng::Random&) const;
        void update(std::size_t, double);

        void dump(const char* label, const char* const* names = nullptr) const
        {
            double sumW{0.};
            std::size_t sumU{0};
            for(std::size_t i{0}; i < w.size(); ++i)
            {
                sumW += w[i];
                sumU += u[i];
            }

            std::fprintf(stderr, "[adapt:%s] total_uses=%zu\n", label, sumU);
            for(std::size_t i{0}; i < w.size(); ++i)
            {
                const double prob = (sumW > 0.) ? (100.0 * w[i] / sumW) : 0.;
                const double usePct = (sumU > 0) ? (100.0 * u[i] / sumU) : 0.;
                const double avgRho = (u[i] > 0) ? (pi[i] / u[i]) : 0.;
                const char* opName = names ? names[i] : "";

                std::fprintf(stderr, "  #%zu %-10s | w=%.4f | prob=%5.1f%% | usado=%5.1f%% (%zu) | avgRho=%.4f\n",
                            i, opName, w[i], prob, usePct, u[i], avgRho);
            }
        }
};


struct OrienteeringProblem
{
    DistanceMatrix paths;
    std::vector<double> profits;
    std::vector<std::vector<std::size_t>> neighbors; //< k-neighbor precalculado pro lk

    std::size_t startNode{0};
    std::size_t endNode{0};
    std::size_t cityQnt{0};

    double TMax{0.};

    void buildNeighbors(std::size_t k);
    void calcScore(Cromosome& ind) const;
    double calcDist(const std::size_t*, std::size_t) const;
    bool feasible(const Cromosome& ind) const
    {
        return ind.dist <= TMax + 1e-9;
    }
};


struct Scratch
{
    std::vector<std::size_t> path;
    std::vector<std::size_t> pos;
    std::vector<std::size_t> list;
    std::vector<double> add;
    std::vector<std::size_t> eprev;
    std::vector<std::size_t> enext;
    std::vector<std::uint32_t> stamp;
    std::vector<std::size_t> kbuf;
    std::uint32_t gen{0};

    std::uint64_t fullHash{0};
    std::uint64_t vndHash{0};
    std::size_t vndLen{0};
    bool vndValid{false};
    std::size_t fullLen{0};
    bool fullValid{false};
};


class Context
{
    public:

        const OrienteeringProblem& inst;
        Params par;

        Scratch sc;
        rng::Random randomEngine;
        LKSearch lk;

        AdaptativeSelector ruins;
        AdaptativeSelector recreates;
        AdaptativeSelector plasmidPools;

        Context(const OrienteeringProblem& inst,
                const Params& par,
                unsigned seed = std::random_device{}());

        void reward(const RRInfo&, double );
        void newStamp();

        bool marked(std::size_t i) const { return sc.stamp[i] == sc.gen; }
        void mark(std::size_t i) { sc.stamp[i] = sc.gen; }

        void loadPath(const Cromosome& ind);
        void loadPathIndexed(const Cromosome& ind);
};


#endif //< CONTEXT_HPP
