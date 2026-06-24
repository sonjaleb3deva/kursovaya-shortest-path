#include "graph.h"
#include <random>
#include <algorithm>
#include <numeric>

Graph generate_graph(int n, double density, unsigned int seed) {
    Graph g(n);

    if (n <= 1) {
        return g;
    }

    std::mt19937 rng(seed);

    std::uniform_int_distribution<int> weight_dist(1, 100);
    std::uniform_real_distribution<double> coord_dist(0.0, 1000.0);

    // Генерация координат вершин для эвристики A*
    for (int i = 0; i < n; ++i) {
        g.coord_x[i] = coord_dist(rng);
        g.coord_y[i] = coord_dist(rng);
    }

    // Построение случайного остовного дерева для обеспечения связности
    std::vector<int> order(n);
    std::iota(order.begin(), order.end(), 0);
    std::shuffle(order.begin(), order.end(), rng);

    for (int i = 1; i < n; ++i) {
        std::uniform_int_distribution<int> pick(0, i - 1);

        int u = order[i];
        int v = order[pick(rng)];

        g.add_edge(u, v, weight_dist(rng));
    }

    // Добавление рёбер до достижения заданной плотности
    long long max_edges =
        static_cast<long long>(n) * (n - 1) / 2;

    long long target_edges =
        static_cast<long long>(density * max_edges);

    target_edges = std::max<long long>(target_edges, n - 1);
    target_edges = std::min<long long>(target_edges, max_edges);

    std::uniform_int_distribution<int> vert_dist(0, n - 1);

    long long attempts = 0;
    const long long max_attempts =
        target_edges * 50LL + 10000LL;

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