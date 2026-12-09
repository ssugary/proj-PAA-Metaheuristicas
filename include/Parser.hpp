#ifndef PARSER_HPP
#define PARSER_HPP

#include "Context.hpp"
#include <string>
#include <unordered_map>
#include <vector>

struct Result
{
    Cromosome ind;
    double time;
};

struct BatchItem
{
    std::string path;
    double bks{0.0};
};

class Parser
{
    private:
        static std::string output;
    public:
        static OrienteeringProblem parse(int argc, char* argv[]);
        static OrienteeringProblem parseFile(const std::string& filename);
        static bool isInstanceListFile(const std::string& filename);
        static std::vector<BatchItem> parseInstanceList(const std::string& listFilename);

        static void exportResults(const std::vector<std::vector<Result>>& res, const std::vector<double>& averageTimes, const std::unordered_map<int, std::string>& names);
        static void printResults (const std::vector<std::vector<Result>>& res, const std::vector<double>& averageTimes, const std::unordered_map<int, std::string>& names);
};

namespace calc
{
    double relativeFitness(double indFit, double graspFit);
    double relativeTime(double indTime, double targetTime);
    std::string formatRelativeTime(double indTime, double targetTime);
    std::string formatRelativeFitness(double indFit, double graspFit);
};

#endif //< PARSER_HPP