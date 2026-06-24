#include "aco.h"
#include <vector>
#include <map>
#include <cmath>
#include <algorithm>
#include <limits>

namespace {
    // Феромоны хранятся по рёбрам с канонической парой вершин,
    // поскольку граф является неориентированным.
    using EdgeKey = std::pair<int, int>;

    EdgeKey make_key(int u, int v) {
        return u < v ? EdgeKey{ u, v } : EdgeKey{ v, u };
    }
}

PathResult aco(const Graph& g, int src, int dst,
    const ACOParams& params, std::mt19937& rng) {
    PathResult result;

    if (src < 0 || src >= g.n || dst < 0 || dst >= g.n)
        return result;

    if (g.is_deleted(src) || g.is_deleted(dst))
        return result;

    std::map<EdgeKey, double> pheromone;

    for (const auto& e : g.edges) {
        int u = std::get<0>(e);
        int v = std::get<1>(e);

        if (g.is_deleted(u) || g.is_deleted(v))
            continue;

        pheromone[make_key(u, v)] = 1.0;
    }

    if (pheromone.empty())
        return result;

    std::uniform_real_distribution<double> unit_dist(0.0, 1.0);

    Weight best_cost = INF_PATH;
    std::vector<int> best_path;
    bool any_ant_succeeded = false;

    for (int iter = 0; iter < params.max_iter; ++iter) {
        std::map<EdgeKey, double> deposit;

        for (int ant = 0; ant < params.num_ants; ++ant) {
            std::vector<char> visited(g.n, 0);
            std::vector<int> path{ src };

            visited[src] = 1;

            int cur = src;
            Weight path_cost = 0;
            bool reached = false;

            const int max_path_len = g.n + 1;

            while (cur != dst &&
                static_cast<int>(path.size()) <= max_path_len) {

                auto neighbors = g.live_neighbors(cur);

                std::vector<std::pair<int, Weight>> candidates;

                for (const auto& neighbor : neighbors) {
                    if (!visited[neighbor.first])
                        candidates.push_back(neighbor);
                }

                if (candidates.empty())
                    break;

                // p(u,v) ~ tau(u,v)^alpha * eta(u,v)^beta
                std::vector<double> weights;
                weights.reserve(candidates.size());

                double sum = 0.0;

                for (const auto& candidate : candidates) {
                    int v = candidate.first;
                    Weight w = candidate.second;

                    EdgeKey key = make_key(cur, v);
                    auto it = pheromone.find(key);

                    double tau =
                        (it != pheromone.end()) ? it->second : 1.0;

                    double eta =
                        1.0 / static_cast<double>(std::max<Weight>(w, 1));

                    double value =
                        std::pow(tau, params.alpha) *
                        std::pow(eta, params.beta);

                    weights.push_back(value);
                    sum += value;
                }

                int chosen_idx = 0;

                if (sum <= 0.0 || !std::isfinite(sum)) {
                    std::uniform_int_distribution<int> idx_dist(
                        0,
                        static_cast<int>(candidates.size()) - 1
                    );

                    chosen_idx = idx_dist(rng);
                }
                else {
                    double r = unit_dist(rng) * sum;
                    double acc = 0.0;

                    for (size_t i = 0; i < weights.size(); ++i) {
                        acc += weights[i];

                        if (r <= acc) {
                            chosen_idx = static_cast<int>(i);
                            break;
                        }

                        chosen_idx = static_cast<int>(i);
                    }
                }

                int next_v = candidates[chosen_idx].first;
                Weight w = candidates[chosen_idx].second;

                path.push_back(next_v);
                visited[next_v] = 1;
                path_cost += w;

                cur = next_v;

                if (cur == dst) {
                    reached = true;
                    break;
                }
            }

            if (!reached)
                continue;

            any_ant_succeeded = true;

            if (path_cost < best_cost) {
                best_cost = path_cost;
                best_path = path;
            }

            double contribution =
                (path_cost > 0)
                ? params.Q / static_cast<double>(path_cost)
                : params.Q;

            for (size_t i = 0; i + 1 < path.size(); ++i) {
                EdgeKey key = make_key(path[i], path[i + 1]);
                deposit[key] += contribution;
            }
        }

        // Испарение феромона
        for (auto& item : pheromone) {
            double& tau = item.second;

            tau *= (1.0 - params.evaporation);

            if (tau < 1e-6)
                tau = 1e-6;
        }

        // Отложение феромона по найденным маршрутам
        for (const auto& item : deposit) {
            pheromone[item.first] += item.second;
        }
    }

    if (!any_ant_succeeded || best_path.empty())
        return result;

    result.found = true;
    result.path = std::move(best_path);
    result.cost = best_cost;

    return result;
}