#include "dstar_lite.h"
#include <cmath>
#include <algorithm>
#include <limits>

namespace {
    constexpr double kMaxCoordDistance =
        1000.0 * 1.4142135623730951;
}

// D* Lite выполняет поиск от целевой вершины к исходной.
double DStarLite::heuristic(int u, int v) const {
    double dx = graph.coord_x[u] - graph.coord_x[v];
    double dy = graph.coord_y[u] - graph.coord_y[v];
    double dist = std::sqrt(dx * dx + dy * dy);

    double scale =
        static_cast<double>(graph.min_edge_weight) /
        kMaxCoordDistance;

    return dist * scale;
}

DStarLite::DStarLite(Graph& g, int src_, int dst_)
    : n(g.n), src(src_), dst(dst_), graph(g), km(0.0) {
    g_val.assign(n, kInf);
    rhs.assign(n, kInf);
}

DStarLite::Key DStarLite::calculate_key(int u) {
    double m = std::min(g_val[u], rhs[u]);
    return { m + heuristic(src, u) + km, m };
}

void DStarLite::remove_from_open(int u) {
    auto it = open_map.find(u);
    if (it != open_map.end()) {
        open_set.erase({ it->second, u });
        open_map.erase(it);
    }
}

void DStarLite::insert_or_update(int u) {
    remove_from_open(u);

    Key k = calculate_key(u);
    open_map[u] = k;
    open_set.insert({ k, u });
}

void DStarLite::update_vertex(int u) {
    if (graph.is_deleted(u)) {
        g_val[u] = kInf;
        rhs[u] = kInf;
        remove_from_open(u);
        return;
    }

    if (u != dst) {
        double best = kInf;

        auto neighbors = graph.live_neighbors(u);

        for (const auto& neighbor : neighbors) {
            int v = neighbor.first;
            Weight w = neighbor.second;

            if (g_val[v] >= kInf) continue;

            best = std::min(best,
                g_val[v] + static_cast<double>(w));
        }

        rhs[u] = best;
    }

    remove_from_open(u);

    if (std::abs(g_val[u] - rhs[u]) > 1e-9) {
        insert_or_update(u);
    }
}

void DStarLite::initialize() {
    g_val.assign(n, kInf);
    rhs.assign(n, kInf);

    open_map.clear();
    open_set.clear();

    km = 0.0;

    rhs[dst] = 0.0;

    Key k = calculate_key(dst);
    open_map[dst] = k;
    open_set.insert({ k, dst });
}

void DStarLite::compute_shortest_path() {
    while (!open_set.empty()) {
        auto top_it = open_set.begin();

        Key k_old = top_it->first;
        int u = top_it->second;

        // Каноническое условие остановки D* Lite.
        Key k_src = calculate_key(src);
        bool src_consistent =
            std::abs(g_val[src] - rhs[src]) < 1e-9;

        if (!(k_old < k_src) && src_consistent) {
            break;
        }

        Key k_new = calculate_key(u);

        if (k_old < k_new) {
            insert_or_update(u);
            continue;
        }

        if (g_val[u] > rhs[u]) {
            g_val[u] = rhs[u];
            remove_from_open(u);

            auto neighbors = graph.live_neighbors(u);

            for (const auto& neighbor : neighbors) {
                update_vertex(neighbor.first);
            }
        }
        else {
            g_val[u] = kInf;

            update_vertex(u);

            auto neighbors = graph.live_neighbors(u);

            for (const auto& neighbor : neighbors) {
                update_vertex(neighbor.first);
            }
        }
    }
}

void DStarLite::update_edge(int u, int v, Weight new_w) {
    km += 0.0;

    bool existed = graph.has_edge(u, v);

    if (new_w < 0) {
        if (!existed) return;
        graph.remove_edge(u, v);
    }
    else if (!existed) {
        graph.add_edge(u, v, new_w);
    }
    else {
        graph.set_edge_weight(u, v, new_w);
    }

    // Инкрементальное обновление после изменения ребра.
    update_vertex(u);
    update_vertex(v);

    compute_shortest_path();
}

void DStarLite::remove_vertex(int v) {
    if (v < 0 || v >= n || graph.is_deleted(v)) return;

    std::vector<int> neighbors;

    auto live_neighbors = graph.live_neighbors(v);

    for (const auto& pr : live_neighbors) {
        neighbors.push_back(pr.first);
    }

    graph.remove_vertex(v);

    update_vertex(v);

    // Инкрементальное обновление после удаления вершины.
    for (int u : neighbors) {
        update_vertex(u);
    }

    compute_shortest_path();
}

void DStarLite::add_vertex(int new_v) {
    if (new_v >= static_cast<int>(g_val.size())) {
        g_val.resize(new_v + 1, kInf);
        rhs.resize(new_v + 1, kInf);
        n = new_v + 1;
    }

    g_val[new_v] = kInf;
    rhs[new_v] = kInf;
}

PathResult DStarLite::get_path() {
    PathResult result;

    if (src < 0 || src >= n || dst < 0 || dst >= n)
        return result;

    if (g_val[src] >= kInf)
        return result;

    std::vector<int> path;
    std::vector<char> visited(n, 0);

    int cur = src;

    path.push_back(cur);
    visited[cur] = 1;

    // Защита от циклов при восстановлении пути.
    int steps = 0;
    const int max_steps = n + 1;

    while (cur != dst) {
        if (++steps > max_steps) {
            return PathResult{};
        }

        int best_v = -1;
        double best_cost = kInf;

        auto neighbors = graph.live_neighbors(cur);

        for (const auto& neighbor : neighbors) {
            int v = neighbor.first;
            Weight w = neighbor.second;

            if (g_val[v] >= kInf)
                continue;

            double c =
                static_cast<double>(w) + g_val[v];

            if (c < best_cost - 1e-9) {
                best_cost = c;
                best_v = v;
            }
        }

        if (best_v == -1 || visited[best_v]) {
            return PathResult{};
        }

        path.push_back(best_v);
        visited[best_v] = 1;
        cur = best_v;
    }

    Weight total = 0;

    for (size_t i = 0; i + 1 < path.size(); ++i) {
        int a = path[i];
        int b = path[i + 1];

        Weight w = -1;

        for (const auto& pr : graph.adj[a]) {
            if (pr.first == b) {
                w = pr.second;
                break;
            }
        }

        if (w < 0) {
            return PathResult{};
        }

        total += w;
    }

    result.found = true;
    result.path = std::move(path);
    result.cost = total;

    return result;
}