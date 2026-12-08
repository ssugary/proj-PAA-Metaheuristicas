#ifndef DISTANCE_MATRIX_HPP
#define DISTANCE_MATRIX_HPP

#include <cstddef>
#include <vector>

class DistanceMatrix
{
    private:

        std::size_t n_{0};
        std::vector<double> dat;

    public:

        DistanceMatrix() = default;

        explicit DistanceMatrix(std::size_t n)
            : n_(n), dat(n * n, 0.)
        {}

        void resize(std::size_t n)
        {
            n_ = n;
            dat.assign(n * n, 0.);
        }

        std::size_t size() const
        {
            return n_;
        }

        bool empty() const
        {
            return n_ == 0;
        }

        double& operator()(std::size_t i, std::size_t j)
        {
            return dat[i * n_ + j];
        }

        double operator()(std::size_t i, std::size_t j) const
        {
            return dat[i * n_ + j];
        }

        const double* row(std::size_t i) const
        {
            return dat.data() + i * n_;
        }

        double* row(std::size_t i)
        {
            return dat.data() + i * n_;
        }

        const double* data() const
        {
            return dat.data();
        }
};

#endif //< DISTANCE_MATRIX_HPP
