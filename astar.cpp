#include "astar.h"
#include <queue>
#include <algorithm>
#include <cmath>

namespace {
    // Максимальное расстояние между двумя вершинами
    // в области генерации координат.
    constexpr double kMaxCoordDistance =
        1000.0 * 1.4142135623730951;
}

Heuristic euclidean_heuristic(const Graph& g, int dst) {
    double scale =
        static_cast<double>(g.min_edge_weight) /
        kMaxCoordDistance;

    double dx_dst = g.coord_x[dst];
    double dy_dst = g.coord_y[dst];

    return [&g, scale, dx_dst, dy_dst](int v) -> Weight {
        double dx = g.coord_x[v] - dx_dst;
        double dy = g.coord_y[v] - dy_dst;

        double dist = std::sqrt(dx * dx + dy * dy);
        double h = dist * scale;

        return static_cast<Weight>(std::floor(h));
        };
}

PathResult a_star(const Graph& g,
    int src,
    int dst,
    const Heuristic& heuristic) {
    PathResult result;

    if (src < 0 || src >= g.n || dst < 0 || dst >= g.n)
        return result;

    if (g.is_deleted(src) || g.is_deleted(dst))
        return result;

    std::vector<Weight> g_score(g.n, INF_PATH);
    std::vector<int> parent(g.n, -1);
    std::vector<char> closed(g.n, 0);

    using QItem = std::pair<Weight, int>;

    std::priority_queue<
        QItem,
        std::vector<QItem>,
        std::greater<QItem>
    > open;

    g_score[src] = 0;
    open.push({ heuristic(src), src });

    while (!open.empty()) {
        auto [f, u] = open.top();
        open.pop();

        if (closed[u])
            continue;

        if (u == dst)
            break;

        closed[u] = 1;

        auto neighbors = g.live_neighbors(u);

        for (const auto& neighbor : neighbors) {
            int v = neighbor.first;
            Weight w = neighbor.second;

            if (closed[v])
                continue;

            Weight tentative = g_score[u] + w;

            if (tentative < g_score[v]) {
                g_score[v] = tentative;
                parent[v] = u;

                open.push({
                    tentative + heuristic(v),
                    v
                    });
            }
        }
    }

    if (g_score[dst] >= INF_PATH)
        return result;

    std::vector<int> path;

    for (int cur = dst; cur != -1; cur = parent[cur]) {
        path.push_back(cur);

        if (cur == src)
            break;
    }

    std::reverse(path.begin(), path.end());

    result.found = true;
    result.path = std::move(path);
    result.cost = g_score[dst];

    return result;
}