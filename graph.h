#pragma once

#include <vector>
#include <utility>
#include <tuple>
#include <limits>
#include <cstdint>
#include <algorithm>

using Weight = long long;

constexpr Weight INF_PATH = std::numeric_limits<Weight>::max() / 4;

using Edge = std::tuple<int, int, Weight>;
using AdjList = std::vector<std::vector<std::pair<int, Weight>>>;

struct Graph {
    int n = 0;
    int m = 0;

    AdjList adj;
    AdjList adj_rev;
    std::vector<Edge> edges;

    std::vector<double> coord_x;
    std::vector<double> coord_y;

    Weight min_edge_weight = 1;

    std::vector<char> deleted;

    Graph() = default;

    explicit Graph(int vertices)
        : n(vertices), m(0) {
        adj.resize(n);
        adj_rev.resize(n);
        coord_x.assign(n, 0.0);
        coord_y.assign(n, 0.0);
        deleted.assign(n, 0);
    }

    bool is_deleted(int v) const {
        return v >= 0 && v < n && deleted[v];
    }

    int add_isolated_vertex(double x, double y) {
        int idx = n;

        adj.emplace_back();
        adj_rev.emplace_back();

        coord_x.push_back(x);
        coord_y.push_back(y);

        deleted.push_back(0);

        ++n;
        return idx;
    }

    bool remove_edge(int u, int v);

    bool set_edge_weight(int u, int v, Weight new_w);

    void remove_vertex(int v);

    void add_edge(int u, int v, Weight w);

    bool has_edge(int u, int v) const;

    std::vector<std::pair<int, Weight>> live_neighbors(int u) const;
};

Graph generate_graph(int n, double density, unsigned int seed);