#ifndef TRANSPOSON_HPP
#define TRANSPOSON_HPP

#include <cstddef>
#include <functional>
#include <utility>

#include "Context.hpp"
#include "Cromosome.hpp"

using TransposonAttack = Cromosome(const Cromosome&, std::size_t, std::size_t, Context&);

class Transposon
{
    protected:

        std::function<TransposonAttack> transp;

    public:

        explicit Transposon(std::function<TransposonAttack> transp)
        : transp(std::move(transp)) {}

        virtual ~Transposon() = default;

        virtual Cromosome attack(const Cromosome&) const = 0;
};


class RandomTransposon : public Transposon
{
    private:

        Context& ctx;

    public:

        RandomTransposon(std::function<TransposonAttack> transp, Context& ctx)
        : Transposon(std::move(transp)), ctx(ctx) {}

        Cromosome attack(const Cromosome&) const override;
};

#endif //< TRANSPOSON_HPP
