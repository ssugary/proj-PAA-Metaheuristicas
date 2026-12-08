#ifndef PROFILE_HPP
#define PROFILE_HPP

// Instrumentacao opt-in (compilar com -DTGA_PROFILE).
// Fora desse modo nao existe nenhum custo: os macros expandem para nada.

#include <array>
#include <chrono>
#include <cstdio>

namespace prof
{
    enum Slot : int
    {
        GEN_POP = 0,
        EXTRACT,
        MUT_PLASMID,
        MUT_TRANSPOSON,
        ACCEPT,
        ELITE_GRASP,
        VNS_TOTAL,
        VND_TOTAL,
        RUIN_TOTAL,
        RECREATE_TOTAL,
        OPT2_TOTAL,
        OROPT_TOTAL,
        REPLACE_TOTAL,
        INJECT_TOTAL,
        PICK_PLASMID,
        SLOT_N
    };

    inline const char* names[SLOT_N] =
    {
        "generatePop", "extractPlasmids", "mut_plasmid", "mut_transposon",
        "accept/compare", "eliteGrasp", "VNS(total)", "VND(total)",
        "ruin", "recreate", "opt2", "orOpt", "replacePoint",
        "inject", "pickPlasmid"
    };

    inline std::array<double, SLOT_N>& acc()
    {
        static std::array<double, SLOT_N> a{};
        return a;
    }

    inline double now()
    {
        using Clock = std::chrono::steady_clock;
        return std::chrono::duration<double, std::milli>(Clock::now().time_since_epoch()).count();
    }

    struct Scope
    {
        int slot;
        double t0;

        explicit Scope(int s) : slot(s), t0(now()) {}
        ~Scope() { acc()[static_cast<std::size_t>(slot)] += now() - t0; }
    };

    inline void dump(double wallMs)
    {
        const auto& a = acc();
        double top = a[GEN_POP] + a[EXTRACT] + a[MUT_PLASMID] + a[MUT_TRANSPOSON]
                   + a[ACCEPT] + a[ELITE_GRASP];

        std::fprintf(stderr, "[prof] wall=%.2f ms | soma_fases=%.2f ms\n", wallMs, top);

        for(int i{0}; i < SLOT_N; ++i)
            std::fprintf(stderr, "[prof] %-18s %10.2f ms  %6.2f%%%s\n",
                         names[i], a[i],
                         wallMs > 0. ? 100. * a[i] / wallMs : 0.,
                         (i == static_cast<int>(ELITE_GRASP)) ? " (inclui VNS/VND abaixo)" : "");
    }
}

#ifdef TGA_PROFILE
#define PROF_PROFILE(slot) prof::Scope _prof_scope_##__LINE__{slot}
#define PROF_DUMP(wallMs) prof::dump(wallMs)
#else
#define PROF_PROFILE(slot)
#define PROF_DUMP(wallMs)
#endif

#endif //< PROFILE_HPP
