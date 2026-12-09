#include <algorithm>
#include <chrono>
#include <cmath>
#include <filesystem>
#include <format>
#include <fstream>
#include <functional>
#include <iostream>
#include <numeric>
#include <random>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

#include "Context.hpp"
#include "Cromosome.hpp"
#include "EvolutionarySolver.hpp"
#include "Heuristics.hpp"
#include "Operators.hpp"
#include "Parser.hpp"
#include "Population.hpp"
#include "Profile.hpp"

#include <atomic>
#include <omp.h>

namespace
{
    using Attacks = std::vector<std::function<TransposonAttack>>;
    using Runner  = std::function<std::vector<Cromosome>(OrienteeringProblem&, Params&, Context&)>;

    struct Algoritmo
    {
        std::string nome;
        Runner run;
        Params par;
    };

    struct Execucao
    {
        unsigned seed{0};
        double score{0.};
        double dist{0.};
        double ms{0.};
        bool viavel{false};
    };

    struct Resumo
    {
        double pior{0.};
        double mediana{0.};
        double media{0.};
        double melhor{0.};
        double scoreDesvio{0.};
        double tempoMedio{0.};
        double tempoDesvio{0.};
        int inviaveis{0};
    };

    void ajusteTransgenetico(Params&) {}

    template<class Solver>
    std::vector<Cromosome> runEvolutivo(OrienteeringProblem& inst, Params& par, Context& ctx,
                                        const Attacks& attacks, bool soProfitRatio)
    {
        Population pop(attacks, ctx);

        if(soProfitRatio)
            pop.extractors.resize(1);

        Solver solver(inst, par, ctx);
        solver.evolve(pop, ctx, par.gens);

        return std::move(pop.pop);
    }

std::vector<Execucao> executar(const Algoritmo& alg, OrienteeringProblem& inst,
                               unsigned seedBase, int runs, bool,
                               const std::string& caminhoSaida)
    {
        std::vector<Execucao> execs(runs);
        std::atomic<int> concluidas{0};

        #pragma omp parallel for schedule(dynamic)
        for(int r{0}; r < runs; ++r)
        {
            const unsigned seed = seedBase + static_cast<unsigned>(r);

            Params runPar = alg.par;
            runPar.seed = seed;
            Context ctx(inst, runPar, seed);

            const auto t0 = std::chrono::steady_clock::now();
            std::vector<Cromosome> finais = alg.run(inst, runPar, ctx);
            const auto t1 = std::chrono::steady_clock::now();

            Execucao e;
            e.seed = seed;
            e.ms   = std::chrono::duration<double, std::milli>(t1 - t0).count();

            Cromosome best;
            for(auto& c : finais)
            {
                inst.calcScore(c);
                if(c.path.empty() || !inst.feasible(c))
                    continue;

                if(!e.viavel || better(c, best))
                {
                    best = c;
                    e.viavel = true;
                }
            }

            if(e.viavel)
            {
                e.score = best.score;
                e.dist  = best.dist;

                if(!caminhoSaida.empty())
                {
                    std::ofstream pf(caminhoSaida + ".seed" + std::to_string(seed));
                    pf << "seed " << seed << " score " << best.score
                    << " dist " << best.dist << "\n";
                    for(const std::size_t x : best.path)
                        pf << x << '\n';
                }
            }

            execs[r] = e;

            const int done = ++concluidas;
            #pragma omp critical
            {
                std::cerr << std::format("\r{:<14} {:>3}/{}", alg.nome, done, runs) << std::flush;
            }
        }

        std::cerr << '\n';
        return execs;
    }
    double mediana(std::vector<double> v)
    {
        std::sort(v.begin(), v.end());
        const std::size_t m = v.size() / 2;
        return (v.size() % 2 == 1) ? v[m] : (v[m - 1] + v[m]) / 2.;
    }

    double media(const std::vector<double>& v)
    {
        if(v.empty())
            return 0.;
        return std::accumulate(v.begin(), v.end(), 0.) / static_cast<double>(v.size());
    }

    double desvioPadrao(const std::vector<double>& v)
    {
        if(v.size() < 2)
            return 0.;

        const double mu = media(v);
        double soma{0.};

        for(const double x : v)
            soma += (x - mu) * (x - mu);

        return std::sqrt(soma / static_cast<double>(v.size() - 1));
    }

    Resumo resumir(const std::vector<Execucao>& execs)
    {
        std::vector<double> scores, tempos;
        Resumo res;

        for(const auto& e : execs)
        {
            tempos.push_back(e.ms);

            if(e.viavel)
                scores.push_back(e.score);
            else
                ++res.inviaveis;
        }

        if(!scores.empty())
        {
            res.pior        = *std::min_element(scores.begin(), scores.end());
            res.mediana     = mediana(scores);
            res.media       = media(scores);
            res.melhor      = *std::max_element(scores.begin(), scores.end());
            res.scoreDesvio = desvioPadrao(scores);
        }

        res.tempoMedio  = media(tempos);
        res.tempoDesvio = desvioPadrao(tempos);

        return res;
    }

    std::string montarTabela(const std::vector<Algoritmo>& algs, const std::vector<Resumo>& res,
                             std::size_t idxRef, double bks)
    {
        std::string out = std::format(
            "{:<14} | {:>8} | {:>8} | {:>8} | {:>8} | {:>9} | {:>9} | {:>12} | {:>12} | {:>5}\n",
            "Algoritmo", "Pior", "Mediana", "Media", "Melhor", "Gap lit.", "Gap TG",
            "T medio ms", "DP tempo ms", "Inv.");

        out += std::string(110, '-') + '\n';

        const double ref = res[idxRef].mediana;

        for(std::size_t i{0}; i < algs.size(); ++i)
        {
            const Resumo& r = res[i];

            const std::string gapLit = (bks > 0.)
                ? std::format("{:.2f}%", 100. * (bks - r.mediana) / bks)
                : "-";

            const std::string gapTG = (ref > 0.)
                ? std::format("{:+.2f}%", 100. * (r.mediana - ref) / ref)
                : "-";

            out += std::format(
                "{:<14} | {:>8.1f} | {:>8.1f} | {:>8.1f} | {:>8.1f} | {:>9} | {:>9} | {:>12.3f} | {:>12.3f} | {:>5}\n",
                algs[i].nome, r.pior, r.mediana, r.media, r.melhor, gapLit, gapTG,
                r.tempoMedio, r.tempoDesvio, r.inviaveis);
        }

        return out;
    }
}

int main(int argc, char* argv[])
{
    double bksGlobal{0.};
    int runs{30};
    bool verificar{false};
    std::string caminhoSaida;
    std::string listaArquivo;
    std::string saidaFlag;
    std::vector<std::string> apenas;

    std::vector<char*> args;
    std::vector<std::string> posicionais;

    for(int i{0}; i < argc; ++i)
    {
        const std::string_view a{argv[i]};

        if(i == 0)
        {
            args.push_back(argv[i]);
            continue;
        }

        if(a.starts_with("--bks="))
            bksGlobal = std::stod(std::string(a.substr(6)));
        else if(a.starts_with("--runs="))
            runs = std::max(1, std::stoi(std::string(a.substr(7))));
        else if(a == "--verify")
            verificar = true;
        else if(a.starts_with("--path="))
            caminhoSaida = std::string(a.substr(7));
        else if(a.starts_with("--list="))
            listaArquivo = std::string(a.substr(7));
        else if(a.starts_with("--out="))
            saidaFlag = std::string(a.substr(6));
        else if(a.starts_with("--only="))
        {
            std::string lista{std::string(a.substr(7))};
            std::size_t ini{0};

            while(ini <= lista.size())
            {
                const std::size_t fim = lista.find(',', ini);
                apenas.emplace_back(lista.substr(ini, fim - ini));

                if(fim == std::string::npos)
                    break;

                ini = fim + 1;
            }
        }
        else
        {
            if(!a.starts_with("-"))
                posicionais.emplace_back(a);
            args.push_back(argv[i]);
        }
    }

    const int nargs = static_cast<int>(args.size());
    args.push_back(nullptr);

    Params parBase;
    parBase.apply(nargs, args.data());

    // Define a seedBase UMA única vez para que todas as instâncias rodem as mesmas 30 seeds
    const unsigned seedBase = (parBase.seed != 0) ? parBase.seed : std::random_device{}();

    // Determina modo lote (.txt de caminhos) ou instância única
    std::vector<BatchItem> itens;
    bool modoLote{false};

    if(!listaArquivo.empty())
    {
        modoLote = true;
        itens = Parser::parseInstanceList(listaArquivo);
    }
    else if(!posicionais.empty() && Parser::isInstanceListFile(posicionais[0]))
    {
        modoLote = true;
        itens = Parser::parseInstanceList(posicionais[0]);
    }
    else
    {
        const std::string arquivoUnico = !posicionais.empty()
            ? posicionais[0]
            : "tests/Tsiligirides1/tsiligirides_problem_1_budget_85.txt";
        itens.push_back({arquivoUnico, bksGlobal});
    }

    if(itens.empty())
    {
        std::cerr << "[erro] nenhuma instancia encontrada na lista\n";
        return 1;
    }

    std::string saida = "resultados.txt";
    if(!saidaFlag.empty())
        saida = saidaFlag;
    else if(posicionais.size() >= 2)
        saida = posicionais[1];
    else if(!listaArquivo.empty() && !posicionais.empty())
        saida = posicionais[0];

    const Attacks attacks
    {
        op::replacePoint,
        op::addPoint,
        op::opt4,
        [](const Cromosome& ind, std::size_t, std::size_t, Context& c)
        {
            return op::recreate(op::ruin(ind, 0.15, c), c);
        }
    };

    std::ofstream csvRuns(saida + ".runs.csv");
    csvRuns << "instancia,n,tmax,bks,algoritmo,execucao,seed,score,dist,tempo_ms,viavel\n";

    std::ofstream csvSummary(saida + ".summary.csv");
    csvSummary << "instancia,n,tmax,bks,algoritmo,pior,mediana,media,melhor,dp_score,"
               << "gap_melhor_pct,gap_media_pct,gap_mediana_pct,tempo_medio_ms,dp_tempo_ms,inviaveis\n";

    std::ofstream ofs(saida);

    if(!ofs || !csvRuns || !csvSummary)
    {
        std::cerr << "Erro ao criar os arquivos de saida\n";
        return 1;
    }

    std::cerr << "[batch] instancias=" << itens.size()
              << " | runs=" << runs
              << " | seedBase=" << seedBase << '\n';

    const std::size_t totalItens = itens.size();
    for(std::size_t itemIdx{0}; itemIdx < totalItens; ++itemIdx)
    {
        const auto& item = itens[itemIdx];
        const double bks = (item.bks > 0.) ? item.bks : bksGlobal;
        const std::string nomeInst = std::filesystem::path(item.path).stem().string();

        OrienteeringProblem inst;
        try
        {
            inst = Parser::parseFile(item.path);
        }
        catch(const std::exception& e)
        {
            std::cerr << "[erro] pulando '" << item.path << "': " << e.what() << '\n';
            continue;
        }

        inst.buildNeighbors(parBase.neighK);

        auto preset = [&](void (*ajuste)(Params&))
        {
            Params p;

            if(ajuste)
                ajuste(p);

            p.apply(nargs, args.data());

            if(inst.cityQnt <= 102)
            {
                p.popIni = inst.cityQnt;
                p.plasmidMax = 50;
            }
            else if(inst.cityQnt <= 500)
            {
                p.popIni = 100 + (inst.cityQnt / 5.);
                p.plasmidMax = 70;
            }
            else
            {
                p.popIni = 100 + (inst.cityQnt / 5.);
                p.plasmidMax = 100;
            }

            return p;
        };

        const std::vector<Algoritmo> algs
        {
            {"Transgenetico", [&attacks](OrienteeringProblem& in, Params& p, Context& ctx)
                {
                    return runEvolutivo<TransgeneticSolver>(in, p, ctx, attacks, false);
                },
                preset(ajusteTransgenetico)
            }
        };

        std::vector<Algoritmo> selecionados;
        for(const auto& alg : algs)
        {
            if(!apenas.empty() && std::find(apenas.begin(), apenas.end(), alg.nome) == apenas.end())
                continue;

            selecionados.push_back(alg);
            std::cerr << "[" << (itemIdx + 1) << "/" << totalItens << " " << nomeInst << "] "
                      << "[preset] " << alg.nome << ": pop=" << alg.par.popIni
                      << " gens=" << alg.par.gens << " grasp=" << alg.par.graspPartidas
                      << '/' << alg.par.graspVNS << " vnsPert=" << alg.par.vnsPerturbacoes
                      << " rcl=" << alg.par.rclSize << " ruinMax=" << alg.par.ruinMaxNodes
                      << '\n';
        }

        if(selecionados.empty())
        {
            std::cerr << "[erro] nenhum algoritmo corresponde a --only\n";
            return 1;
        }

        std::size_t idxTG = selecionados.size() - 1;
        for(std::size_t i{0}; i < selecionados.size(); ++i)
            if(selecionados[i].nome == "Transgenetico")
                idxTG = i;

        std::vector<Resumo> resumos;
        for(const auto& alg : selecionados)
        {
            std::string pathAlg;
            if(!caminhoSaida.empty())
            {
                pathAlg = modoLote
                    ? (caminhoSaida + "_" + nomeInst + "_" + alg.nome + ".path")
                    : caminhoSaida;
            }

            const auto execs = executar(alg, inst, seedBase, runs, verificar, pathAlg);

            for(std::size_t r{0}; r < execs.size(); ++r)
            {
                const Execucao& e = execs[r];
                csvRuns << std::format("{},{},{},{},{},{},{},{},{},{:.3f},{}\n",
                                       nomeInst, inst.cityQnt, inst.TMax, bks,
                                       alg.nome, r + 1, e.seed, e.score, e.dist, e.ms,
                                       e.viavel ? 1 : 0);
            }
            csvRuns.flush();

            const Resumo res = resumir(execs);
            resumos.push_back(res);

            const std::string gapBest = (bks > 0.) ? std::format("{:.4f}", 100. * (bks - res.melhor) / bks) : "";
            const std::string gapAvg  = (bks > 0.) ? std::format("{:.4f}", 100. * (bks - res.media) / bks) : "";
            const std::string gapMed  = (bks > 0.) ? std::format("{:.4f}", 100. * (bks - res.mediana) / bks) : "";

            csvSummary << std::format("{},{},{},{},{},{:.4f},{:.4f},{:.4f},{:.4f},{:.4f},{},{},{},{:.3f},{:.3f},{}\n",
                                      nomeInst, inst.cityQnt, inst.TMax, bks, alg.nome,
                                      res.pior, res.mediana, res.media, res.melhor, res.scoreDesvio,
                                      gapBest, gapAvg, gapMed,
                                      res.tempoMedio, res.tempoDesvio, res.inviaveis);
            csvSummary.flush();
        }

        const std::string tabela =
            std::format("Instancia: {} | N: {} | Execucoes: {} | seed base: {} | TMax: {} | BKS: {}\n\n",
                        nomeInst, inst.cityQnt, runs, seedBase, inst.TMax,
                        bks > 0. ? std::format("{}", bks) : "-")
            + montarTabela(selecionados, resumos, idxTG, bks)
            + "\n";

        ofs << tabela;
        ofs.flush();

        if(!modoLote)
        {
            std::printf("RESULT %.6f %.6f %.6f %.2f %.2f %u\n",
                        resumos[0].melhor, resumos[0].media, resumos[0].mediana,
                        resumos[0].pior, resumos[0].tempoMedio, seedBase);
        }
        else
        {
            std::printf("RESULT %s %.6f %.6f %.6f %.2f %.2f %u\n",
                        nomeInst.c_str(),
                        resumos[0].melhor, resumos[0].media, resumos[0].mediana,
                        resumos[0].pior, resumos[0].tempoMedio, seedBase);
            std::fflush(stdout);
        }
    }

    if(!ofs || !csvRuns || !csvSummary)
    {
        std::cerr << "Erro ao gravar os arquivos de saida\n";
        return 1;
    }

    return 0;
}