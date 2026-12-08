#ifndef LIN_KERNIGHAN_SEARCH_HPP
#define LIN_KERNIGHAN_SEARCH_HPP

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "DistanceMatrix.hpp"

/*
 * não gosto de comentar nos meus códigos (sou disléxico, os comentários me deixam tonto quando tento ler o meu código), 
 * mas como esse é complexo, fiz isso para deixar mais fácil de entender.
 */

/**
  * @brief Busca local baseada na heurística de Lin-Kernigh para otimização de ciclos ou caminhos com extremidades fixas.
  * @details utiliza uma variação de Busca em Profundidade para encontrar os caminhos.
  */
class LKSearch
{
    private:

        static constexpr std::size_t NONE{SIZE_MAX};
        double eps{1e-7}; 

        int maxDepth{4}; //< Profundidade máxima da recursão

        int breadth[4]{5, 3, 2, 1}; //< larguras  /*TODO: usar um array dinâmico ou aumentar o tamanho para permitir 5-opt*/

        const DistanceMatrix* d{nullptr}; //< distancias da instância
        const std::vector<std::vector<std::size_t>>* neigh{nullptr};  //< k-neighbors mais proximos

        std::size_t startNode{0};
        std::size_t endNode{0};
        std::size_t cityQnt{0};

        std::size_t m{0};              //< tamano de tour
        std::vector<std::size_t> tour; //< tour circular de tamanho m

        std::vector<std::size_t> pos;  //< posições de cada vértice em tour
        std::vector<std::size_t> touched; //< vértices afetados por cada melhoria

        std::vector<std::size_t> queue; //< fila de vértices q as arestas serão testadas como partida
        std::vector<bool> inQueue; //< vetor que diz se o vértice está em queue

        /**
          * @brief Retorna o sucessor de x no ciclo circular
          * @param x vértice predecessor
          * @return vértice na frente de x
          */
        std::size_t succ(std::size_t x) const
        {
            const std::size_t p = pos[x] + 1;
            return tour[p == m ? 0 : p];
        }

        /**
          * @brief Retorna o sucessor de x no ciclo circular
          * @param x vértice sucessor
          * @return vértice atrás de x 
          */
        std::size_t pred(std::size_t x) const
        {
            const std::size_t p = pos[x];
            return tour[p == 0 ? m - 1 : p - 1];
        }

        /**
          * @brief Avança um passo a partir de x
          * @param x vértice anterior
          * @param fwd orientação do passo
          *
          * @details se fwd for true, o passo é para frente, se for false, é para trás
          *
          * @return vértice da frente
          */
        std::size_t next(std::size_t x, bool fwd) const
        {
            return fwd ? succ(x) : pred(x);
        }

        /**
          * @brief Retorna um passo a partir de x.
          * @param x vértice anterior.
          * @param fwd orientação do passo.
          *
          * @details se fwd for true, o passo é para trás, se for false, é para frente.
          *
          * @return vértice da frente.
          */
        std::size_t prev(std::size_t x, bool fwd) const
        {
            return fwd ? pred(x) : succ(x);
        }

        /**
          * @brief Verifica se uma aresta é a ligação entre as extremidades fixas.
          * @param a, b vértices da aresta.
          * @return true se o problema for um caminho aberto e a aresta conectar startNode e endNode.
          */
        bool isFixed(std::size_t a, std::size_t b) const
        {
            return startNode != endNode && ((a == startNode && b == endNode) || (a == endNode && b == startNode));
        }

        /**
          * @brief Inverte o segmento circular do tour entre dois índices, atualizando o vetor de posições
          * @param i, j índices do range do segmento.
          * @details o range é fechado em i e j.
          */
        void reverseRange(std::size_t i, std::size_t j);


        /**
          * @brief Recursão de Lin-Kernighan que encadeia as trocas até conseguir um ganho.
          * @param depth profundidade da busca
          * @param t1, t2 vertices das 2-opt sucessivas
          * @param curGain ganho parcial das trocas
          */
        bool LK(int depth, std::size_t t1, std::size_t t2, double curGain);

    public:

        /**
          * @brief Configura os parâmetros.
          */
        void configure(int depth, int b1, int b2, int b3, int b4, double gainEps)
        {
            maxDepth   = std::clamp(depth, 1, 4); //< Profundidade da busca
            breadth[0] = std::max(1, b1);                //< Largura do nível 0
            breadth[1] = std::max(1, b2);                //< Largura do nível 1
            breadth[2] = std::max(1, b3);                //< Largura do nível 2
            breadth[3] = std::max(1, b4);                //< Largura do nível 3
            eps        = gainEps;
        }

        /**
          * @brief Inicializa o solver.
          */
        void init(const DistanceMatrix& dist,
                  const std::vector<std::vector<std::size_t>>& neighbors,
                  std::size_t start,
                  std::size_t end);

        /**
          * @brief Executa a busca local Lin-Kernighan sobre um caminho.
          * @param path Sequência de vértices. 
          *
          * @details se startNode != endNode, não deve incluir endNode no final.
          */
        void run(const std::vector<std::size_t>& path);


        /**
          * @brief Getter do ciclo otimizado interno.
          *
          * @details inclui endNode se startNode != endNode.
          */
        const std::vector<std::size_t>& cycle() const
        {
            return tour;
        }

        /**
          * @brief Setter dos nós de início e fim do caminho.
          * @param s, e, nós de início e fim respectivamente.
          */
        void setEnds(const std::size_t s, const std::size_t e) 
        { 
            startNode = s; 
            endNode = e; 
        }

};


/*
 * A ideia dessa busca é trabalhar com um ciclo ao invés de uma lista linear, assim eu consigo fazer os swaps de forma mais fácil. A recursão permite eu transicionar para k-opts além do 2.
 * o calculo principal está no ganho acumulado de distância, eu basicamente quebro uma aresta e recombino ela (2-opt) e junto o ganho ao remover arestas velhas.
 * ex para os vertices v1, v2, v3, v4 (aqui eu assumo v4 = prev(v3, fwd)):
 *  ganhoParcial = ganhoAtual + dm(v1, v2)
 *  custoDaNova    = ganhoParcial - dm(v2, v3)
 *  
 * com isso agora eu quebro (v1, v2) e (v3, v4) e adiciono (v2, v3) e (v4, v1)
 *
 * ganho = custoDaNova + dm(v3, v4) - dm(v4, v1)
 * 
 * Se melhorar, (ganho > eps), então ela registra v3 e v4 em touched, aplica reverseRange e retorna true.
 * Se não melhorar, (ganho <= eps) ela vê se consegue descer para a proxima profundidade (como ele começa do 2-opt, vai para o 3-opt) e faz uma chamada recursiva para v1 e v4.
 *   Antes da recursão eu registro v3 e v4 em touched temporariamente e aplico temporariamente o reverseRange (se a recursão falhas, ela desfaz isso tudo).]
 * Daí ela faz apenas uma busca em profundidade nos candidatos e retorna assim que encontrar a primeira melhoria.
 */

#endif //< LIN_KERNIGHAN_SEARCH_HPP
