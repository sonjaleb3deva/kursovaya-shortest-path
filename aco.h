#pragma once

#include "graph.h"
#include "dijkstra.h"
#include <random>

struct ACOParams {
    int num_ants = 20;
    int max_iter = 100;
    double alpha = 1.0;       // влияние феромона
    double beta = 3.0;        // влияние эвристики
    double evaporation = 0.3; // коэффициент испарения
    double Q = 100.0;         // интенсивность отложения феромона
};

// Муравьиный алгоритм поиска пути в графе.
PathResult aco(
    const Graph& g,
    int src,
    int dst,
    const ACOParams& params,
    std::mt19937& rng
);