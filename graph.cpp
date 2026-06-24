#include "graph.h"
#include <random>
#include <algorithm>
#include <numeric>


void Graph::add_edge(int u, int v, Weight w) {
    if (u < 0 || u >= n || v < 0 || v >= n)
        return;
    if (u == v)
        return;
    if (is_deleted(u) || is_deleted(v))
        return;
    if (has_edge(u, v))
        return;

    adj[u].push_back({ v, w });
    adj[v].push_back({ u, w });  

    adj_rev[v].push_back({ u, w });
    adj_rev[u].push_back({ v, w });

    edges.push_back({ u, v, w });

    ++m;

    if (w < min_edge_weight)
        min_edge_weight = w;
}

bool Graph::remove_edge(int u, int v) {
    if (u < 0 || u >= n || v < 0 || v >= n)
        return false;
    if (is_deleted(u) || is_deleted(v))
        return false;

    bool removed = false;

    auto remove_from_list = [&](std::vector<std::pair<int, Weight>>& list) {
        auto it = std::find_if(list.begin(), list.end(),
            [v](const auto& item) { return item.first == v; });
        if (it != list.end()) {
            list.erase(it);
            removed = true;
        }
        };

    remove_from_list(adj[u]);
    remove_from_list(adj[v]);
    remove_from_list(adj_rev[u]);
    remove_from_list(adj_rev[v]);

    if (removed) {
        auto it = std::find_if(edges.begin(), edges.end(),
            [u, v](const Edge& e) {
                int a = std::get<0>(e);
                int b = std::get<1>(e);
                return (a == u && b == v) || (a == v && b == u);
            });
        if (it != edges.end()) {
            edges.erase(it);
        }
        --m;
    }

    return removed;
}

bool Graph::set_edge_weight(int u, int v, Weight new_w) {
    if (u < 0 || u >= n || v < 0 || v >= n)
        return false;
    if (is_deleted(u) || is_deleted(v))
        return false;
    if (new_w < 0)
        return false;

    bool found = false;

    for (auto& item : adj[u]) {
        if (item.first == v) {
            item.second = new_w;
            found = true;
            break;
        }
    }

    if (!found)
        return false;

    for (auto& item : adj[v]) {
        if (item.first == u) {
            item.second = new_w;
            break;
        }
    }

    for (auto& item : adj_rev[u]) {
        if (item.first == v) {
            item.second = new_w;
            break;
        }
    }

    for (auto& item : adj_rev[v]) {
        if (item.first == u) {
            item.second = new_w;
            break;
        }
    }

    for (auto& e : edges) {
        int a = std::get<0>(e);
        int b = std::get<1>(e);
        if ((a == u && b == v) || (a == v && b == u)) {
            std::get<2>(e) = new_w;
            break;
        }
    }

    return true;
}

void Graph::remove_vertex(int v) {
    if (v < 0 || v >= n)
        return;
    if (is_deleted(v))
        return;

    std::vector<int> neighbors;
    for (const auto& item : adj[v]) {
        neighbors.push_back(item.first);
    }

    for (int u : neighbors) {
        remove_edge(u, v);
    }

    deleted[v] = 1;

    adj[v].clear();
    adj_rev[v].clear();
}

bool Graph::has_edge(int u, int v) const {
    if (u < 0 || u >= n || v < 0 || v >= n)
        return false;

    for (const auto& item : adj[u]) {
        if (item.first == v)
            return true;
    }
    return false;
}

std::vector<std::pair<int, Weight>> Graph::live_neighbors(int u) const {
    std::vector<std::pair<int, Weight>> result;

    if (u < 0 || u >= n || is_deleted(u))
        return result;

    for (const auto& item : adj[u]) {
        int v = item.first;
        if (!is_deleted(v)) {
            result.push_back(item);
        }
    }

    return result;
}


Graph generate_graph(int n, double density, unsigned int seed) {
    Graph g(n);

    if (n <= 1) {
        return g;
    }

    std::mt19937 rng(seed);

    std::uniform_int_distribution<int> weight_dist(1, 100);
    std::uniform_real_distribution<double> coord_dist(0.0, 1000.0);

    for (int i = 0; i < n; ++i) {
        g.coord_x[i] = coord_dist(rng);
        g.coord_y[i] = coord_dist(rng);
    }

    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::shuffle(order.begin(), order.end(), rng);

    for (int i = 1; i < n; ++i) {
        std::uniform_int_distribution<int> pick(0, i - 1);

        int u = order[i];
        int v = order[pick(rng)];

        g.add_edge(u, v, weight_dist(rng));
    }

    long long max_edges = static_cast<long long>(n) * (n - 1) / 2;
    long long target_edges = static_cast<long long>(density * max_edges);

    target_edges = std::max<long long>(target_edges, n - 1);
    target_edges = std::min<long long>(target_edges, max_edges);

    std::uniform_int_distribution<int> vert_dist(0, n - 1);

    long long attempts = 0;
    const long long max_attempts = target_edges * 50LL + 10000LL;

    while (g.m < target_edges && attempts < max_attempts) {
        ++attempts;

        int u = vert_dist(rng);
        int v = vert_dist(rng);

        if (u == v) {
            continue;
        }

        if (g.has_edge(u, v)) {
            continue;
        }

        g.add_edge(u, v, weight_dist(rng));
    }

    return g;
}
