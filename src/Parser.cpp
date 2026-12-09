#include "Parser.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <format>
#include <fstream>
#include <iostream>
#include <numbers>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

std::string Parser::output;

namespace
{

std::string trim(const std::string& s)
{
    const auto first = s.find_first_not_of(" \t\r\n");
    if (first == std::string::npos)
        return "";
    const auto last = s.find_last_not_of(" \t\r\n");
    return s.substr(first, last - first + 1);
}

std::string parseHeaderValue(const std::string& line)
{
    auto pos = line.find(':');
    if (pos == std::string::npos)
        throw std::runtime_error("Invalid header format: " + line);
    return trim(line.substr(pos + 1));
}

bool tryParseDoubleFull(const std::string& s, double& out)
{
    const std::string t = trim(s);
    if (t.empty())
        return false;

    try
    {
        std::size_t idx = 0;
        const double val = std::stod(t, &idx);
        if (idx != t.size())
            return false;
        out = val;
        return true;
    }
    catch (...)
    {
        return false;
    }
}

bool isOPLibHeaderLine(const std::string& line)
{
    if (line.find(':') != std::string::npos)
        return true;

    static const std::vector<std::string> prefixes{
        "NAME", "TYPE", "COMMENT", "DIMENSION", "COST_LIMIT",
        "TIME_LIMIT", "EDGE_WEIGHT_TYPE", "NODE_COORD_SECTION"
    };

    for (const auto& p : prefixes)
    {
        if (line.starts_with(p))
            return true;
    }
    return false;
}

bool isKuLeuvenHeaderLine(const std::string& line)
{
    std::istringstream iss(line);
    double first{0.0};
    if (!(iss >> first))
        return false;

    std::string extra;
    if (!(iss >> extra))
        return true; // apenas TMax

    double second{0.0};
    if (!tryParseDoubleFull(extra, second))
        return false;

    return !(iss >> extra); // exatamente "TMax P"
}

bool isOPLibContent(const std::string& filename)
{
    std::ifstream ifs(filename);
    if (!ifs.is_open())
        return false;

    std::string line;
    while (std::getline(ifs, line))
    {
        line = trim(line);
        if (line.empty())
            continue;
        return isOPLibHeaderLine(line);
    }
    return false;
}

double geoToRad(double coord)
{
    const double deg = std::trunc(coord);
    const double min = coord - deg;
    return std::numbers::pi * (deg + 5.0 * min / 3.0) / 180.0;
}

double computeCoordDistance(const std::string& type,
                            double x1, double y1, double z1,
                            double x2, double y2, double z2)
{
    const double dx = x1 - x2;
    const double dy = y1 - y2;
    const double dz = z1 - z2;

    if (type == "EUC_2D")
        return std::round(std::sqrt(dx * dx + dy * dy));

    if (type == "EUC_3D")
        return std::round(std::sqrt(dx * dx + dy * dy + dz * dz));

    if (type == "CEIL_2D")
        return std::ceil(std::sqrt(dx * dx + dy * dy));

    if (type == "MAN_2D")
        return std::abs(dx) + std::abs(dy);

    if (type == "MAN_3D")
        return std::abs(dx) + std::abs(dy) + std::abs(dz);

    if (type == "MAX_2D")
        return std::max(static_cast<int>(std::abs(dx) + 0.5),
                        static_cast<int>(std::abs(dy) + 0.5));

    if (type == "MAX_3D")
        return std::max({static_cast<int>(std::abs(dx) + 0.5),
                         static_cast<int>(std::abs(dy) + 0.5),
                         static_cast<int>(std::abs(dz) + 0.5)});

    if (type == "ATT")
    {
        const double r = std::sqrt((dx * dx + dy * dy) / 10.0);
        const int t = static_cast<int>(r + 0.5);
        return (t < r) ? (t + 1) : t;
    }

    if (type == "GEO")
    {
        constexpr double RRR = 6378.388;
        const double lat1 = geoToRad(x1);
        const double lon1 = geoToRad(y1);
        const double lat2 = geoToRad(x2);
        const double lon2 = geoToRad(y2);

        const double q1 = std::cos(lon1 - lon2);
        const double q2 = std::cos(lat1 - lat2);
        const double q3 = std::cos(lat1 + lat2);

        return static_cast<int>(RRR * std::acos(0.5 * ((1.0 + q1) * q2 - (1.0 - q1) * q3)) + 1.0);
    }

    throw std::runtime_error("Unsupported EDGE_WEIGHT_TYPE: " + type);
}

void fillExplicitMatrix(DistanceMatrix& paths,
                        std::size_t n,
                        const std::string& format,
                        const std::vector<double>& weights)
{
    std::size_t idx = 0;
    auto nextVal = [&]() -> double
    {
        if (idx >= weights.size())
            throw std::runtime_error("Insufficient data in EDGE_WEIGHT_SECTION for format " + format);
        return weights[idx++];
    };

    for (std::size_t i{0}; i < n; ++i)
        paths(i, i) = 0.0;

    if (format == "FULL_MATRIX")
    {
        for (std::size_t i{0}; i < n; ++i)
            for (std::size_t j{0}; j < n; ++j)
                paths(i, j) = nextVal();
    }
    else if (format == "UPPER_ROW")
    {
        for (std::size_t i{0}; i < n; ++i)
            for (std::size_t j = i + 1; j < n; ++j)
                paths(i, j) = paths(j, i) = nextVal();
    }
    else if (format == "LOWER_ROW")
    {
        for (std::size_t i{0}; i < n; ++i)
            for (std::size_t j{0}; j < i; ++j)
                paths(i, j) = paths(j, i) = nextVal();
    }
    else if (format == "UPPER_DIAG_ROW")
    {
        for (std::size_t i{0}; i < n; ++i)
            for (std::size_t j = i; j < n; ++j)
                paths(i, j) = paths(j, i) = nextVal();
    }
    else if (format == "LOWER_DIAG_ROW")
    {
        for (std::size_t i{0}; i < n; ++i)
            for (std::size_t j{0}; j <= i; ++j)
                paths(i, j) = paths(j, i) = nextVal();
    }
    else if (format == "UPPER_COL")
    {
        for (std::size_t j{0}; j < n; ++j)
            for (std::size_t i{0}; i < j; ++i)
                paths(i, j) = paths(j, i) = nextVal();
    }
    else if (format == "LOWER_COL")
    {
        for (std::size_t j{0}; j < n; ++j)
            for (std::size_t i = j + 1; i < n; ++i)
                paths(i, j) = paths(j, i) = nextVal();
    }
    else if (format == "UPPER_DIAG_COL")
    {
        for (std::size_t j{0}; j < n; ++j)
            for (std::size_t i{0}; i <= j; ++i)
                paths(i, j) = paths(j, i) = nextVal();
    }
    else if (format == "LOWER_DIAG_COL")
    {
        for (std::size_t j{0}; j < n; ++j)
            for (std::size_t i = j; i < n; ++i)
                paths(i, j) = paths(j, i) = nextVal();
    }
    else
    {
        throw std::runtime_error("Unsupported EDGE_WEIGHT_FORMAT: " + format);
    }

    if (idx != weights.size())
        throw std::runtime_error("Extra data in EDGE_WEIGHT_SECTION for format " + format);
}

OrienteeringProblem parseOPLib(const std::string& filename)
{
    std::ifstream ifs(filename);

    if (!ifs.is_open())
        throw std::runtime_error("Error reading file: " + filename);

    std::size_t dimension = 0;
    double budget = 0.0;
    int depot = -1;

    std::string edgeWeightType = "EUC_2D";
    std::string edgeWeightFormat = "FUNCTION";

    std::string section;
    std::string line;

    std::vector<double> x, y, z, profits, explicitWeights;
    std::vector<bool> hasCoordinates, hasProfit;

    while (std::getline(ifs, line))
    {
        line = trim(line);
        if (line.empty())
            continue;

        if (line.find("EOF") == 0)
            break;

        if (line.find("DIMENSION") == 0)
        {
            dimension = std::stoul(parseHeaderValue(line));
            if (dimension == 0)
                throw std::runtime_error("Invalid DIMENSION");

            x.resize(dimension, 0.0);
            y.resize(dimension, 0.0);
            z.resize(dimension, 0.0);
            profits.resize(dimension, 0.0);

            hasCoordinates.resize(dimension, false);
            hasProfit.resize(dimension, false);
            continue;
        }

        if (line.find("COST_LIMIT") == 0 || line.find("TIME_LIMIT") == 0)
        {
            budget = std::stod(parseHeaderValue(line));
            continue;
        }

        if (line.find("EDGE_WEIGHT_TYPE") == 0)
        {
            edgeWeightType = parseHeaderValue(line);
            continue;
        }

        if (line.find("EDGE_WEIGHT_FORMAT") == 0)
        {
            edgeWeightFormat = parseHeaderValue(line);
            continue;
        }

        if (line.find("EDGE_WEIGHT_SECTION") == 0)
        {
            section = "WEIGHT";
            continue;
        }

        if (line.find("NODE_COORD_SECTION") == 0)
        {
            section = "COORD";
            continue;
        }

        if (line.find("NODE_SCORE_SECTION") == 0)
        {
            section = "SCORE";
            continue;
        }

        if (line.find("DEPOT_SECTION") == 0)
        {
            section = "DEPOT";
            continue;
        }

        if (line.find("DISPLAY_DATA_SECTION") == 0)
        {
            section = "DISPLAY";
            continue;
        }

        if (line.find(':') != std::string::npos)
            continue;

        std::stringstream ss(line);

        if (section == "WEIGHT")
        {
            double w;
            while (ss >> w)
                explicitWeights.push_back(w);
        }
        else if (section == "COORD")
        {
            int id;
            double px, py, pz = 0.0;

            if (ss >> id >> px >> py)
            {
                if (id < 1 || id > static_cast<int>(dimension))
                    throw std::runtime_error("Invalid coordinate node ID");

                if (edgeWeightType == "EUC_3D" || edgeWeightType == "MAN_3D" || edgeWeightType == "MAX_3D")
                {
                    if (!(ss >> pz))
                        throw std::runtime_error("Missing Z coordinate for 3D instance");
                }

                const std::size_t index = id - 1;
                x[index] = px;
                y[index] = py;
                z[index] = pz;
                hasCoordinates[index] = true;
            }
        }
        else if (section == "SCORE")
        {
            int id;
            double profit;

            if (ss >> id >> profit)
            {
                if (id < 1 || id > static_cast<int>(dimension))
                    throw std::runtime_error("Invalid score node ID");

                const std::size_t index = id - 1;
                profits[index] = profit;
                hasProfit[index] = true;
            }
        }
        else if (section == "DEPOT")
        {
            int id;
            if (ss >> id)
            {
                if (id == -1)
                {
                    section.clear();
                    continue;
                }

                if (id < 1 || id > static_cast<int>(dimension))
                    throw std::runtime_error("Invalid depot ID");

                depot = id - 1;
            }
        }
    }

    if (dimension == 0)
        throw std::runtime_error("Missing DIMENSION");

    if (budget <= 0.0)
        throw std::runtime_error("Invalid COST_LIMIT");

    if (depot < 0 || depot >= static_cast<int>(dimension))
        throw std::runtime_error("Invalid or missing depot");

    for (std::size_t i{0}; i < dimension; ++i)
    {
        if (!hasProfit[i])
            throw std::runtime_error("Missing profit for node " + std::to_string(i + 1));
    }

    OrienteeringProblem inst;
    inst.cityQnt = dimension;
    inst.paths.resize(dimension);

    if (edgeWeightType == "EXPLICIT")
    {
        fillExplicitMatrix(inst.paths, dimension, edgeWeightFormat, explicitWeights);
    }
    else
    {
        for (std::size_t i{0}; i < dimension; ++i)
            if (!hasCoordinates[i])
                throw std::runtime_error("Missing coordinates for node " + std::to_string(i + 1));

        for (std::size_t i{0}; i < dimension; ++i)
        {
            inst.paths(i, i) = 0.0;
            for (std::size_t j = i + 1; j < dimension; ++j)
            {
                const double d = computeCoordDistance(edgeWeightType,
                                                      x[i], y[i], z[i],
                                                      x[j], y[j], z[j]);
                inst.paths(i, j) = d;
                inst.paths(j, i) = d;
            }
        }
    }

    std::cerr << "[load] OPLib (" << edgeWeightType << ") | N=" << dimension
              << " | TMax=" << budget << " | depot=" << depot
              << " | " << filename << '\n';

    inst.profits   = std::move(profits);
    inst.TMax      = budget;
    inst.startNode = static_cast<std::size_t>(depot);
    inst.endNode   = inst.startNode;

    return inst;
}

OrienteeringProblem parseKuLeuven(const std::string& filename)
{
    std::ifstream ifs{filename};

    if (!ifs.is_open())
        throw std::runtime_error("Error reading the file: " + filename);

    std::string line;

    while (std::getline(ifs, line))
    {
        line = trim(line);
        if (!line.empty())
            break;
    }

    if (line.empty())
        throw std::runtime_error("Error: Empty file: " + filename);

    std::stringstream ss{line};
    std::string tmax;
    ss >> tmax;

    std::vector<std::tuple<double, double, double>> vertices;

    while (std::getline(ifs, line))
    {
        std::stringstream ssl{line};
        std::string x, y, point;

        if (ssl >> x >> y >> point)
        {
            vertices.emplace_back(std::stod(x), std::stod(y), std::stod(point));
        }
    }

    // Convenção Tsiligirides/Chao: linha 0 = início, linha 1 = destino
    if (vertices.size() > 1)
        std::swap(vertices[1], vertices.back());

    const std::size_t N = vertices.size();
    if (N < 2)
        throw std::runtime_error("Instance must have at least 2 vertices: " + filename);

    std::vector<double> profits(N);
    OrienteeringProblem inst;

    inst.cityQnt = N;
    inst.paths.resize(N);

    for (std::size_t i{0}; i < N; ++i)
        profits[i] = std::get<2>(vertices[i]);

    for (std::size_t i{0}; i < N; ++i)
    {
        for (std::size_t j{0}; j < N; ++j)
        {
            const double dx = std::get<0>(vertices[i]) - std::get<0>(vertices[j]);
            const double dy = std::get<1>(vertices[i]) - std::get<1>(vertices[j]);
            inst.paths(i, j) = std::sqrt(dx * dx + dy * dy);
        }
    }

    inst.profits   = std::move(profits);
    inst.TMax      = std::stod(tmax);
    inst.startNode = 0;
    inst.endNode   = N - 1;

    std::cerr << "[load] KU Leuven | N=" << N
              << " | TMax=" << inst.TMax
              << " | " << filename << '\n';

    return inst;
}

} // namespace

OrienteeringProblem Parser::parseFile(const std::string& filename)
{
    std::string ext = std::filesystem::path(filename).extension().string();
    std::transform(ext.begin(), ext.end(), ext.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });

    if (ext == ".oplib" || ext == ".op" || isOPLibContent(filename))
        return parseOPLib(filename);

    return parseKuLeuven(filename);
}

bool Parser::isInstanceListFile(const std::string& filename)
{
    std::string ext = std::filesystem::path(filename).extension().string();
    std::transform(ext.begin(), ext.end(), ext.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });

    if (ext == ".oplib" || ext == ".op")
        return false;

    std::ifstream ifs(filename);
    if (!ifs.is_open())
        return false;

    std::string line;
    while (std::getline(ifs, line))
    {
        line = trim(line);
        if (line.empty() || line[0] == '#')
            continue;

        // Se parece cabeçalho OPLib ou KU Leuven ("TMax P"), é uma instância única
        if (isOPLibHeaderLine(line) || isKuLeuvenHeaderLine(line))
            return false;

        return true;
    }

    return false;
}

std::vector<BatchItem> Parser::parseInstanceList(const std::string& listFilename)
{
    std::ifstream ifs(listFilename);
    if (!ifs.is_open())
        throw std::runtime_error("Error reading instance list: " + listFilename);

    const std::filesystem::path listDir = std::filesystem::path(listFilename).parent_path();
    std::vector<BatchItem> items;
    std::string line;

    while (std::getline(ifs, line))
    {
        line = trim(line);
        if (line.empty() || line[0] == '#' || line.starts_with("//"))
            continue;

        BatchItem item;
        std::string rawPath;

        // Caso 1: caminho entre aspas, opcionalmente seguido do BKS: "dir/arq.txt" 132
        if (line.front() == '"')
        {
            const auto closeQuote = line.find('"', 1);
            if (closeQuote != std::string::npos)
            {
                rawPath = line.substr(1, closeQuote - 1);
                std::string rest = trim(line.substr(closeQuote + 1));
                if (!rest.empty() && (rest.front() == ',' || rest.front() == ';'))
                    rest = trim(rest.substr(1));

                double parsedBks{0.0};
                if (tryParseDoubleFull(rest, parsedBks))
                    item.bks = parsedBks;
            }
            else
            {
                rawPath = line;
            }
        }
        else
        {
            // Caso 2: a linha inteira já é um caminho existente
            if (std::filesystem::exists(line) || (!listDir.empty() && std::filesystem::exists(listDir / line)))
            {
                rawPath = line;
            }
            else
            {
                // Caso 3: caminho seguido de BKS separado por espaço, vírgula ou ponto-e-vírgula
                const auto sep = line.find_last_of(" \t,;");
                double parsedBks{0.0};
                if (sep != std::string::npos && tryParseDoubleFull(line.substr(sep + 1), parsedBks))
                {
                    rawPath = trim(line.substr(0, sep));
                    item.bks = parsedBks;
                }
                else
                {
                    rawPath = line;
                }
            }
        }

        if (!std::filesystem::exists(rawPath) && !listDir.empty() && std::filesystem::exists(listDir / rawPath))
            item.path = (listDir / rawPath).string();
        else
            item.path = rawPath;

        items.push_back(std::move(item));
    }

    return items;
}

OrienteeringProblem Parser::parse(int argc, char* argv[])
{
    std::string filename;

    if (argc < 2)
        filename = "tests/Tsiligirides1/tsiligirides_problem_1_budget_85.txt";
    else
        filename = std::string(argv[1]);

    if (argc < 3)
        output = "teste.txt";
    else
        output = std::string(argv[2]);

    return parseFile(filename);
}

void Parser::exportResults(
    const std::vector<std::vector<Result>>& res,
    const std::vector<double>& averageTimes,
    const std::unordered_map<int, std::string>& names)
{
    std::ofstream ofs(output);

    ofs << std::format(
        "{:<38} | {:<8} | {:<8} | {:<9} | {:<11} | {:<10} | {:<11} \n",
        "Algorithm",
        "Median",
        "Max",
        "Delta Fit",
        "Average Time",
        "Overhead",
        "Distance"
    );

    Result graspMedian = res[1][res[1].size() / 2];

    for (std::size_t i{0}; i < names.size(); ++i)
    {
        Result median = res[i][res[i].size() / 2];

        ofs << std::format(
            "{:<38} | {:<8.1f} | {:<8.1f} | {:<9} | {:<8.3f}ms | {:<10} | {:<11} \n",
            names.at(i),
            median.ind.fitness,
            res[i].back().ind.fitness,
            calc::formatRelativeFitness(
                median.ind.fitness,
                graspMedian.ind.fitness
            ),
            averageTimes[i],
            calc::formatRelativeTime(averageTimes[i], averageTimes[2]),
            median.ind.dist
        );
    }

    ofs.close();
}

void Parser::printResults(
    const std::vector<std::vector<Result>>& res,
    const std::vector<double>& averageTimes,
    const std::unordered_map<int, std::string>& names)
{
    std::cout << std::format(
        "{:<38} | {:<8} | {:<8} | {:<9} | {:<11} | {:<10} | {:<11} \n",
        "Algorithm",
        "Median",
        "Max",
        "Delta Fit",
        "Average Time",
        "Overhead",
        "Distance"
    );

    std::cout << std::string(98, '-') << '\n';

    Result graspMedian = res[1][res[1].size() / 2];

    for (std::size_t i{0}; i < res.size(); ++i)
    {
        auto& v = res[i];
        Result median = v[v.size() / 2];

        std::cout << std::format(
            "{:<38} | {:<8.1f} | {:<8.1f} | {:<9} | {:<8.3f}ms | {:<10} | {:<11} \n",
            names.at(i),
            median.ind.fitness,
            res[i].back().ind.fitness,
            calc::formatRelativeFitness(
                median.ind.fitness,
                graspMedian.ind.fitness
            ),
            averageTimes[i],
            calc::formatRelativeTime(averageTimes[i], averageTimes[2]),
            median.ind.dist
        );
    }
}

namespace calc
{

    double relativeTime(double indTime, double targetTime)
    {
        if (indTime <= 1e-3)
            return 0.0;

        if (targetTime <= 1e-8)
            return 1.0;

        return indTime / targetTime;
    }

    double relativeFitness(double indFit, double graspFit)
    {
        if (graspFit <= 1e-8 || indFit <= 1e-8)
            return 0.0;

        return ((indFit - graspFit) / graspFit) * 100.0;
    }

    std::string formatRelativeTime(double indTime, double targetTime)
    {
        return std::format("{:.2f}x", calc::relativeTime(indTime, targetTime));
    }

    std::string formatRelativeFitness(double indFit, double graspFit)
    {
        return std::format("{:+0.2f}%", calc::relativeFitness(indFit, graspFit));
    }

}