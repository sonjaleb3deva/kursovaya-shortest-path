#pragma once

#include "graph.h"
#include "dijkstra.h"
#include <vector>
#include <map>
#include <set>
#include <utility>

class DStarLite {
public:
    DStarLite(Graph& g, int src, int dst);

    void initialize();
    void compute_shortest_path();

    void update_edge(int u, int v, Weight new_w);
    void remove_vertex(int v);
    void add_vertex(int new_v);

    PathResult get_path();

    int current_source() const { return src; }

private:
    using Key = std::pair<double, double>;
    static constexpr double kInf = std::numeric_limits<double>::infinity();

    int n;
    int src;
    int dst;

    Graph& graph;

    std::vector<double> g_val;
    std::vector<double> rhs;

    std::map<int, Key> open_map;
    std::set<std::pair<Key, int>> open_set;

    double km;
    std::vector<double> last_src_dummy;

    double heuristic(int u, int v) const;
    Key calculate_key(int u);

    void update_vertex(int u);
    void insert_or_update(int u);
    void remove_from_open(int u);
};