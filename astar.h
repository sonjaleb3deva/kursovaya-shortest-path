#pragma once

#include "graph.h"
#include "dijkstra.h"
#include <functional>

using Heuristic = std::function<Weight(int)>;

// Алгоритм A*
PathResult a_star(
    const Graph& g,
    int src,
    int dst,
    const Heuristic& heuristic
);

// Евклидова эвристика для A*
Heuristic euclidean_heuristic(
    const Graph& g,
    int dst
);