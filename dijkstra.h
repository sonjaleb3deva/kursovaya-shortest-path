#pragma once

#include "graph.h"
#include <vector>
#include <tuple>
#include <optional>

struct PathResult {
    bool found = false;
    std::vector<int> path;
    Weight cost = INF_PATH;
};

PathResult dijkstra(const Graph& g, int src, int dst);