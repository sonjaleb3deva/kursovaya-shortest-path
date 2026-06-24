#pragma once

#include "graph.h"
#include "dijkstra.h"

#include <iostream>
#include <string>

namespace validate {

    inline void check_all(
        const PathResult& result,
        const Graph& g,
        int src,
        int dst,
        const PathResult& optimum,
        const std::string& algo_name,
        bool require_optimal)
    {
        if (!result.found) {
            if (optimum.found) {
                std::cerr << "[ERROR] " << algo_name
                    << ": path not found\n";
            }
            return;
        }

        if (!result.path.empty()) {
            if (result.path.front() != src) {
                std::cerr << "[ERROR] " << algo_name
                    << ": invalid start vertex\n";
            }

            if (result.path.back() != dst) {
                std::cerr << "[ERROR] " << algo_name
                    << ": invalid destination vertex\n";
            }
        }

        for (int vertex : result.path) {
            if (g.is_deleted(vertex)) {
                std::cerr << "[ERROR] " << algo_name
                    << ": deleted vertex in path\n";
            }
        }

        for (size_t i = 0; i + 1 < result.path.size(); ++i) {
            if (!g.has_edge(result.path[i], result.path[i + 1])) {
                std::cerr << "[ERROR] " << algo_name
                    << ": invalid edge in path\n";
            }
        }

        Weight calculated_cost = 0;

        for (size_t i = 0; i + 1 < result.path.size(); ++i) {
            int u = result.path[i];
            int v = result.path[i + 1];

            for (const auto& edge : g.adj[u]) {
                if (edge.first == v) {
                    calculated_cost += edge.second;
                    break;
                }
            }
        }

        if (calculated_cost != result.cost) {
            std::cerr << "[ERROR] " << algo_name
                << ": incorrect path cost\n";
        }

        if (require_optimal &&
            optimum.found &&
            result.cost != optimum.cost)
        {
            std::cerr << "[ERROR] " << algo_name
                << ": non-optimal path found\n";
        }
    }

}