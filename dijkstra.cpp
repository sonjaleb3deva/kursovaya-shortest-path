#include "dijkstra.h"
#include <queue>
#include <algorithm>

PathResult dijkstra(const Graph& g, int src, int dst) {
    PathResult result;

    if (src < 0 || src >= g.n || dst < 0 || dst >= g.n)
        return result;

    if (g.is_deleted(src) || g.is_deleted(dst))
        return result;

    std::vector<Weight> dist(g.n, INF_PATH);
    std::vector<int> parent(g.n, -1);
    std::vector<char> visited(g.n, 0);

    using QItem = std::pair<Weight, int>;

    std::priority_queue<
        QItem,
        std::vector<QItem>,
        std::greater<QItem>
    > pq;

    dist[src] = 0;
    pq.push({ 0, src });

    while (!pq.empty()) {
        auto [d, u] = pq.top();
        pq.pop();

        if (visited[u])
            continue;

        visited[u] = 1;

        if (u == dst)
            break;

        auto neighbors = g.live_neighbors(u);

        for (const auto& neighbor : neighbors) {
            int v = neighbor.first;
            Weight w = neighbor.second;

            if (visited[v])
                continue;

            Weight nd = d + w;

            if (nd < dist[v]) {
                dist[v] = nd;
                parent[v] = u;
                pq.push({ nd, v });
            }
        }
    }

    if (dist[dst] >= INF_PATH)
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
    result.cost = dist[dst];

    return result;
}