#include "LKSearch.hpp"

#include <utility>

void LKSearch::init(const DistanceMatrix& dist,
                    const std::vector<std::vector<std::size_t>>& neighbors,
                    std::size_t start,
                    std::size_t end)
{
    d        = &dist;
    neigh    = &neighbors;
    startNode = start;
    endNode   = end;
    cityQnt     = dist.size();
}

void LKSearch::reverseRange(std::size_t i, std::size_t j)
{
    if(i == j)
        return;

    std::size_t len = (j + m - i) % m + 1;

    if(2 * len > m)
    {
        const std::size_t ni = (j + 1 == m) ? 0 : j + 1;
        const std::size_t nj = (i == 0) ? m - 1 : i - 1;
        i = ni;
        j = nj;
        len = m - len;
    }

    for(std::size_t s{0}; s < len / 2; ++s)
    {
        std::swap(tour[i], tour[j]);
        pos[tour[i]] = i;
        pos[tour[j]] = j;

        i = (i + 1 == m) ? 0 : i + 1;
        j = (j == 0) ? m - 1 : j - 1;
    }
}

void LKSearch::run(const std::vector<std::size_t>& path)
{
    if(d == nullptr || neigh == nullptr)
        return;

    tour.assign(path.begin(), path.end());

    if(startNode != endNode)
        tour.push_back(endNode);

    m = tour.size();

    if(m < 4)
        return;

    pos.assign(cityQnt, NONE);

    for(std::size_t i{0}; i < m; ++i)
        pos[tour[i]] = i;

    inQueue.assign(cityQnt, 0);

    for(std::size_t x : tour)
        inQueue[x] = 1;

    queue.assign(tour.begin(), tour.end());

    std::size_t head{0};

    while(head < queue.size())
    {
        const std::size_t t1 = queue[head++];
        inQueue[t1] = 0;

        for(int dir{0}; dir < 2; ++dir)
        {
            const std::size_t t2 = (dir == 0) ? succ(t1) : pred(t1);

            if(isFixed(t1, t2))
                continue;

            touched.clear();
            touched.push_back(t1);
            touched.push_back(t2);

            if(LK(0, t1, t2, 0.))
            {
                for(std::size_t x : touched)
                    if(!inQueue[x])
                    {
                        inQueue[x] = 1;
                        queue.push_back(x);
                    }

                break;
            }
        }
    }
}

bool LKSearch::LK(int depth, std::size_t t1, std::size_t t2, double curGain)
{
    const DistanceMatrix& dm = *d;

    const bool fwd = (succ(t1) == t2);
    const double G = curGain + dm(t1, t2);

    int tried{0};

    for(std::size_t t3 : (*neigh)[t2])
    {
        const double g = G - dm(t2, t3);

        if(g <= eps)
            break;

        if(pos[t3] == NONE || t3 == t1 || t3 == next(t2, fwd))
            continue;

        const std::size_t t4 = prev(t3, fwd);

        if(isFixed(t3, t4))
            continue;

        if(++tried > breadth[depth])
            break;

        const double newGain = g + dm(t3, t4) - dm(t4, t1);

        const std::size_t i = fwd ? pos[t2] : pos[t4];
        const std::size_t j = fwd ? pos[t4] : pos[t2];

        if(newGain > eps)
        {
            reverseRange(i, j);
            touched.push_back(t3);
            touched.push_back(t4);
            return true;
        }

        if(depth + 1 >= maxDepth)
            continue;

        reverseRange(i, j);
        touched.push_back(t3);
        touched.push_back(t4);

        if(LK(depth + 1, t1, t4, newGain))
            return true;

        touched.pop_back();
        touched.pop_back();
        reverseRange(i, j);
    }

    return false;
}
