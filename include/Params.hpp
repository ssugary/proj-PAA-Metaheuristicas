#ifndef PARAMS_HPP
#define PARAMS_HPP

#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <cstdlib>
#include <string>

struct Params
{
    std::size_t popIni{20};
    int         gens{500};
    int         maxStagnation{60};
    double      initGraspRatio{0.20};
    double      timeLimitMs{30000.};
    unsigned    seed{0};

    int         vndVizinhancas{2};
    int         vnsPerturbacoes{4};
    int         graspPartidas{2};
    int         graspVNS{2};
    int         eliteGraspPartidas{1};
    int         eliteGraspVNS{4};

    double      ruinMaxNodes{0.4};
    double      shakingBase{0.1};
    double      shakingStep{0.07};
    double      alnsLambda{0.2};
    double      alnsMinWeight{0.01}; 

    double      plasmidIni{0.3};
    double      plasmidFim{0.7};
    std::size_t plasmidMax{12};
    std::size_t plasmidLenMin{3};
    double      plasmidLenMaxRatio{0.3};
    double      plasmidDonorRatio{0.3};
    double      plasmidCandRatio{0.3};
    int         plasmidTop1{2};
    int         plasmidTop2{2};
    int         plasmidTop3{1};
    int         plasmidMaxUsos{10};
    double      plasmidPeso{0.5147};
    double      plasmidPesoUsos{4.8698};
    double      plasmidLambda{0.2};
    double      plasmidMinWeight{0.05};
    double      plasmidRho1{10.};
    double      plasmidRho2{5.};

    std::size_t transposonLenMin{4};
    double      transposonLenMaxRatio{0.4};

    std::size_t rclSize{3};
    double      eps{1e-9};
    double      rclEps{1e-8};
    double      rclMinDist{1e-4};
    double      insertionEps{1e-4};
    double      opt2MinDelta{1e-8};
    double      orOptMinDelta{1e-9};

    std::size_t neighK{20};
    int         lkMaxDepth{5};
    int         lkBreadth1{4};
    int         lkBreadth2{3};
    int         lkBreadth3{2};
    int         lkBreadth4{1};
    double      lkEps{1e-7};

    double      repChance{0.8};
    double      mutChance{0.05};
    double      memeticLSChance{0.05};
    int         memeticLSK{30};

    static bool toNum(const std::string& s, double& out)
    {
        if(s.empty()) return false;
        char* end{nullptr};
        out = std::strtod(s.c_str(), &end);
        return end != s.c_str() && end != nullptr && *end == '\0';
    }

    bool set(const std::string& n, const std::string& v)
    {
        double d{0.};
        if(!toNum(v, d)) return false;

        if     (n == "popIni")                popIni = static_cast<std::size_t>(d);
        else if(n == "gens")                  gens = static_cast<int>(d);
        else if(n == "maxStagnation")         maxStagnation = std::max(1, static_cast<int>(d));
        else if(n == "initGraspRatio")        initGraspRatio = std::clamp(d, 0., 1.);
        else if(n == "seed")                  seed = static_cast<unsigned>(d);
        else if(n == "timeLimitMs")           timeLimitMs = d;
        else if(n == "vndVizinhancas")        vndVizinhancas = std::max(1, static_cast<int>(d));
        else if(n == "vnsPerturbacoes")       vnsPerturbacoes = std::max(1, static_cast<int>(d));
        else if(n == "graspPartidas")         graspPartidas = std::max(1, static_cast<int>(d));
        else if(n == "graspVNS")              graspVNS = std::max(1, static_cast<int>(d));
        else if(n == "eliteGraspPartidas")    eliteGraspPartidas = std::max(1, static_cast<int>(d));
        else if(n == "eliteGraspVNS")         eliteGraspVNS = std::max(1, static_cast<int>(d));
        else if(n == "ruinMaxNodes")          ruinMaxNodes = std::max<double>(0.1, d);
        else if(n == "shakingBase")           shakingBase = std::clamp(d, 0.05, 0.8);
        else if(n == "shakingStep")           shakingStep = std::clamp(d, 0.01, 0.5);
        else if(n == "alnsLambda")            alnsLambda = std::clamp(d, 0., 1.);
        else if(n == "alnsMinWeight")         alnsMinWeight = d;
        else if(n == "plasmidIni")            plasmidIni = std::clamp(d, 0., 1.);
        else if(n == "plasmidFim")            plasmidFim = std::clamp(d, 0., 1.);
        else if(n == "plasmidMax")            plasmidMax = std::max<std::size_t>(1, static_cast<std::size_t>(d));
        else if(n == "plasmidLenMin")         plasmidLenMin = std::max<std::size_t>(1, static_cast<std::size_t>(d));
        else if(n == "plasmidLenMaxRatio")    plasmidLenMaxRatio = std::clamp(d, 0.05, 0.8);
        else if(n == "plasmidDonorRatio")     plasmidDonorRatio = std::clamp(d, 0.05, 1.);
        else if(n == "plasmidCandRatio")      plasmidCandRatio = std::clamp(d, 0.05, 1.);
        else if(n == "plasmidTop1")           plasmidTop1 = std::max(0, static_cast<int>(d));
        else if(n == "plasmidTop2")           plasmidTop2 = std::max(0, static_cast<int>(d));
        else if(n == "plasmidTop3")           plasmidTop3 = std::max(0, static_cast<int>(d));
        else if(n == "plasmidMaxUsos")        plasmidMaxUsos = std::max(1, static_cast<int>(d));
        else if(n == "plasmidPeso")           plasmidPeso = d;
        else if(n == "plasmidPesoUsos")       plasmidPesoUsos = d;
        else if(n == "plasmidLambda")         plasmidLambda = std::clamp(d, 0., 1.);
        else if(n == "plasmidMinWeight")      plasmidMinWeight = d;
        else if(n == "plasmidRho1")           plasmidRho1 = d;
        else if(n == "plasmidRho2")           plasmidRho2 = d;
        else if(n == "transposonLenMin")      transposonLenMin = std::max<std::size_t>(2, static_cast<std::size_t>(d));
        else if(n == "transposonLenMaxRatio") transposonLenMaxRatio = std::clamp(d, 0.1, 1.);
        else if(n == "rclSize")               rclSize = std::clamp<std::size_t>(static_cast<std::size_t>(d), 1, 3);
        else if(n == "eps")                   eps = d;
        else if(n == "rclEps")                rclEps = d;
        else if(n == "rclMinDist")            rclMinDist = d;
        else if(n == "insertionEps")          insertionEps = d;
        else if(n == "opt2MinDelta")          opt2MinDelta = d;
        else if(n == "orOptMinDelta")         orOptMinDelta = d;
        else if(n == "neighK")                neighK = std::max<std::size_t>(2, static_cast<std::size_t>(d));
        else if(n == "lkMaxDepth")            lkMaxDepth = static_cast<int>(d);
        else if(n == "lkBreadth1")            lkBreadth1 = static_cast<int>(d);
        else if(n == "lkBreadth2")            lkBreadth2 = static_cast<int>(d);
        else if(n == "lkBreadth3")            lkBreadth3 = static_cast<int>(d);
        else if(n == "lkBreadth4")            lkBreadth4 = static_cast<int>(d);
        else if(n == "lkEps")                 lkEps = d;
        else if(n == "repChance")             repChance = d;
        else if(n == "mutChance")             mutChance = d;
        else if(n == "memeticLSChance")       memeticLSChance = d;
        else if(n == "memeticLSK")            memeticLSK = static_cast<int>(d);
        else
            return false;

        return true;
    }

    bool apply(int argc, char* argv[])
    {
        for(int i{1}; i < argc; ++i)
        {
            std::string a{argv[i]};
            if(a.rfind("--", 0) != 0) continue;

            std::string name = a.substr(2);
            std::string val;
            const std::size_t eq = name.find('=');

            if(eq != std::string::npos)
            {
                val = name.substr(eq + 1);
                name = name.substr(0, eq);
            }
            else if(i + 1 < argc)
            {
                val = argv[++i];
            }
            else
            {
                std::fprintf(stderr, "[params] faltou valor para --%s\n", name.c_str());
                return false;
            }

            if(!set(name, val))
            {
                std::fprintf(stderr, "[params] parametro desconhecido: --%s\n", name.c_str());
                return false;
            }
        }

        
        return true;
    }

    void print() const
    {
        std::fprintf(stderr,
            "[params] popIni=%zu gens=%d stag=%d initGrasp=%.2f seed=%u\n"
            "[params] vnd=%d vnsPert=%d grasp=%d/%d eliteGrasp=%d/%d ruinMax=%f shake=%.2f+%.2f\n"
            "[params] plasmid=%.2f->%.2f max=%zu len=%zu..%.2f donor=%.2f cand=%.2f top=%d/%d/%d usos=%d\n"
            "[params] transpLen=%zu..%.2f rcl=%zu neighK=%zu\n",
            popIni, gens, maxStagnation, initGraspRatio, seed,
            vndVizinhancas, vnsPerturbacoes, graspPartidas, graspVNS,
            eliteGraspPartidas, eliteGraspVNS, ruinMaxNodes, shakingBase, shakingStep,
            plasmidIni, plasmidFim, plasmidMax, plasmidLenMin, plasmidLenMaxRatio,
            plasmidDonorRatio, plasmidCandRatio, plasmidTop1, plasmidTop2, plasmidTop3,
            plasmidMaxUsos,
            transposonLenMin, transposonLenMaxRatio, rclSize, neighK);
    }
};

#endif //< PARAMS_HPP