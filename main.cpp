#include "graph.h"
#include "dijkstra.h"
#include "astar.h"
#include "dstar_lite.h"
#include "aco.h"
#include "timer.h"
#include "stats.h"
#include "validation.h"
#include <iostream>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <random>
#include <algorithm>
#include <iomanip>
#include <map>
#include <cstdlib>
#include <filesystem>


namespace cfg {

    const std::vector<int> GRAPH_SIZES = { 100, 500, 1000, 2000 };

    const std::vector<double> DENSITIES = { 0.05, 0.10, 0.25 };

   const int RUNS_PER_CONFIG = 30;

    ACOParams make_aco_params(int graph_size) {
        ACOParams p;
        if (graph_size <= 100) { p.num_ants = 20; p.max_iter = 100; }
        else if (graph_size <= 500) { p.num_ants = 15; p.max_iter = 60; }
        else if (graph_size <= 1000) { p.num_ants = 10; p.max_iter = 40; }
        else { p.num_ants = 8; p.max_iter = 25; }
        return p;
    }

    const unsigned int BASE_SEED = 42;

    const std::string OUTPUT_DIR = "./results/";

} 

struct ExperimentRow {
    int graph_size = 0;
    double density = 0.0;
    std::string change_type = "none"; 
    std::string algorithm;            // Dijkstra / A* / D*Lite / ACO
    int run_number = 0;
    long long path_length = -1;     
    long long optimal_length = -1;
    double deviation_percent = -1.0;  
    double search_time_us = 0.0;
    double update_time_us = -1.0;    
};

class CsvWriter {
public:
    explicit CsvWriter(const std::string& path, const std::string& header) {
        file_.open(path, std::ios::out | std::ios::trunc);
        file_ << header << "\n";
    }
    void write_line(const std::string& line) {
        file_ << line << "\n";
    }
    bool is_open() const { return file_.is_open(); }
    ~CsvWriter() { if (file_.is_open()) file_.close(); }
private:
    std::ofstream file_;
};

std::string row_to_csv(const ExperimentRow& r) {
    std::ostringstream os;
    os << r.graph_size << ","
        << r.density << ","
        << r.change_type << ","
        << r.algorithm << ","
        << r.run_number << ","
        << r.path_length << ","
        << r.optimal_length << ","
        << std::fixed << std::setprecision(4) << r.deviation_percent << ","
        << std::fixed << std::setprecision(3) << r.search_time_us << ","
        << std::fixed << std::setprecision(3) << r.update_time_us;
    return os.str();
}

double compute_deviation_percent(const PathResult& result, const PathResult& optimum) {
    if (!result.found || !optimum.found) return -1.0;
    if (optimum.cost <= 0) return 0.0; 
    double dev = (static_cast<double>(result.cost) - static_cast<double>(optimum.cost))
        / static_cast<double>(optimum.cost) * 100.0;
    return dev;
}

std::pair<int, int> pick_src_dst(const Graph& g, std::mt19937& rng) {
    std::vector<int> live;
    for (int i = 0; i < g.n; ++i) if (!g.is_deleted(i)) live.push_back(i);
    if (live.size() < 2) return { -1, -1 };
    std::uniform_int_distribution<int> dist(0, static_cast<int>(live.size()) - 1);
    int a = live[dist(rng)];
    int b;
    do { b = live[dist(rng)]; } while (b == a);
    return { a, b };
}

void run_search_time_experiment(std::vector<ExperimentRow>& all_rows, CsvWriter& csv) {

    std::cout << "\n=== Эксперимент 1: время поиска и качество пути ===\n";

    for (int size : cfg::GRAPH_SIZES) {
        for (double density : cfg::DENSITIES) {
            std::cout << "  Конфигурация: n=" << size << ", density=" << density << " ... " << std::flush;

            int successful_runs = 0;

            for (int run = 1; run <= cfg::RUNS_PER_CONFIG; ++run) {
                 unsigned int seed = cfg::BASE_SEED
                    + static_cast<unsigned int>(size) * 1000003u
                    + static_cast<unsigned int>(density * 10000) * 37u
                    + static_cast<unsigned int>(run) * 7u;

                Graph g = generate_graph(size, density, seed);

                std::mt19937 local_rng(seed); 
                std::pair<int, int> src_dst = pick_src_dst(g, local_rng);
                int src = src_dst.first;
                int dst = src_dst.second;
                if (src < 0) continue;

                // --- Эталон: Дейкстра ---
                Timer t;
                t.start();
                PathResult dij = dijkstra(g, src, dst);
                double dij_time = t.elapsed_us();

                // --- A* ---
                Heuristic h = euclidean_heuristic(g, dst);
                t.start();
                PathResult astar_res = a_star(g, src, dst, h);
                double astar_time = t.elapsed_us();

                // --- D* Lite ---
                t.start();
                DStarLite dstar(g, src, dst);
                dstar.initialize();
                dstar.compute_shortest_path();
                PathResult dstar_res = dstar.get_path();
                double dstar_time = t.elapsed_us();

                // --- ACO ---
                ACOParams aco_params = cfg::make_aco_params(size);
                std::mt19937 aco_rng(seed ^ 0x9E3779B9u); 
                t.start();
                PathResult aco_res = aco(g, src, dst, aco_params, aco_rng);
                double aco_time = t.elapsed_us();

                // --- Автоматическая проверка корректности  ---
                validate::check_all(dij, g, src, dst, dij, "Dijkstra (n=" + std::to_string(size) + ")", true);
                validate::check_all(astar_res, g, src, dst, dij, "A* (n=" + std::to_string(size) + ")", true);
                validate::check_all(dstar_res, g, src, dst, dij, "D*Lite (n=" + std::to_string(size) + ")", true);
                validate::check_all(aco_res, g, src, dst, dij, "ACO (n=" + std::to_string(size) + ")", false);

                if (dij.found) ++successful_runs;

                long long opt_cost = dij.found ? dij.cost : -1;

                struct AlgEntry { std::string name; const PathResult* res; double time_us; };
                std::vector<AlgEntry> entries = {
                    {"Dijkstra", &dij, dij_time},
                    {"A*", &astar_res, astar_time},
                    {"D*Lite", &dstar_res, dstar_time},
                    {"ACO", &aco_res, aco_time}
                };

                for (const auto& e : entries) {
                    ExperimentRow row;
                    row.graph_size = size;
                    row.density = density;
                    row.change_type = "none";
                    row.algorithm = e.name;
                    row.run_number = run;
                    row.path_length = e.res->found ? e.res->cost : -1;
                    row.optimal_length = opt_cost;
                    row.deviation_percent = compute_deviation_percent(*e.res, dij);
                    row.search_time_us = e.time_us;
                    row.update_time_us = -1.0;
                    all_rows.push_back(row);
                    csv.write_line(row_to_csv(row));
                }
            }

            std::cout << successful_runs << "/" << cfg::RUNS_PER_CONFIG << " успешных прогонов Дейкстры\n";
        }
    }
}

const std::vector<std::string> CHANGE_TYPES = {
    "add_edge", "remove_edge", "change_weight", "add_vertex", "remove_vertex"
};

void run_change_experiment(std::vector<ExperimentRow>& all_rows, CsvWriter& csv,
    std::map<std::pair<int, std::string>, RunningStats>& speedup_by_size_change) {

    std::cout << "\n=== Эксперимент 2: реакция алгоритмов на изменения графа ===\n";
    double density_for_change_tests = cfg::DENSITIES[cfg::DENSITIES.size() / 2];

    for (int size : cfg::GRAPH_SIZES) {
        if (size <= 1) {
            std::cout << "  n=" << size << " - пропуск (слишком малый размер)\n";
            continue;
        }

        for (const auto& change_type : CHANGE_TYPES) {
            std::cout << "  n=" << size << ", изменение='" << change_type << "' ... " << std::flush;

            int successful = 0;

            for (int run = 1; run <= cfg::RUNS_PER_CONFIG; ++run) {
                unsigned int seed = cfg::BASE_SEED
                    + static_cast<unsigned int>(size) * 1000003u
                    + static_cast<unsigned int>(run) * 13u
                    + 999u; 

                Graph base_graph = generate_graph(size, density_for_change_tests, seed);
                std::mt19937 local_rng(seed);
                std::pair<int, int> src_dst = pick_src_dst(base_graph, local_rng);
                int src = src_dst.first;
                int dst = src_dst.second;
                if (src < 0) continue;

                PathResult dij_before = dijkstra(base_graph, src, dst);
                if (!dij_before.found) continue;

                Graph dstar_graph = base_graph; 
                DStarLite dstar(dstar_graph, src, dst);
                dstar.initialize();
                dstar.compute_shortest_path();

                Graph full_graph = base_graph;

                std::uniform_int_distribution<int> vert_dist(0, size - 1);
                std::uniform_int_distribution<int> weight_dist(1, 100);

                int u = -1, v = -1;
                Weight new_weight = 0;
                int new_vertex_idx = -1;
                bool change_applicable = true;

                if (change_type == "add_edge") {
                    bool found_pair = false;
                    for (int attempt = 0; attempt < 50 && !found_pair; ++attempt) {
                        int a = vert_dist(local_rng), b = vert_dist(local_rng);
                        if (a == b) continue;
                        if (base_graph.is_deleted(a) || base_graph.is_deleted(b)) continue;
                        if (base_graph.has_edge(a, b)) continue;
                        u = a; v = b; found_pair = true;
                    }
                    change_applicable = found_pair;
                    new_weight = weight_dist(local_rng);
                }
                else if (change_type == "remove_edge" || change_type == "change_weight") {
                    if (base_graph.edges.empty()) { change_applicable = false; }
                    else {
                        std::uniform_int_distribution<int> edge_dist(0, static_cast<int>(base_graph.edges.size()) - 1);
                        const Edge& e = base_graph.edges[edge_dist(local_rng)];
                        u = std::get<0>(e);
                        v = std::get<1>(e);
                        new_weight = (change_type == "change_weight") ? weight_dist(local_rng) : -1;
                    }
                }
                else if (change_type == "add_vertex") {
                    std::uniform_real_distribution<double> coord_dist(0.0, 1000.0);
                    double x = coord_dist(local_rng), y = coord_dist(local_rng);
                    new_vertex_idx = full_graph.add_isolated_vertex(x, y);
                    dstar.add_vertex(dstar_graph.add_isolated_vertex(x, y));
                    int anchor;
                    do { anchor = vert_dist(local_rng); } while (anchor == new_vertex_idx || base_graph.is_deleted(anchor));
                    new_weight = weight_dist(local_rng);
                    u = anchor; v = new_vertex_idx;
                }
                else if (change_type == "remove_vertex") {
                    int candidate = -1;
                    bool found_candidate = false;
                    for (int attempt = 0; attempt < 50; ++attempt) {
                        candidate = vert_dist(local_rng);
                        if (candidate == src || candidate == dst) continue;
                        if (base_graph.is_deleted(candidate)) continue;
                        found_candidate = true;
                        break;
                    }
                    change_applicable = found_candidate;
                    u = candidate;
                }

                if (!change_applicable) continue;

                Timer t;

                t.start();
                if (change_type == "add_edge") full_graph.add_edge(u, v, new_weight);
                else if (change_type == "remove_edge") full_graph.remove_edge(u, v);
                else if (change_type == "change_weight") full_graph.set_edge_weight(u, v, new_weight);
                else if (change_type == "add_vertex") full_graph.add_edge(u, v, new_weight);
                else if (change_type == "remove_vertex") full_graph.remove_vertex(u);
                PathResult dij_after_full = dijkstra(full_graph, src, dst);
                double dijkstra_recompute_time = t.elapsed_us();

                Heuristic h_full = euclidean_heuristic(full_graph, dst);
                t.start();
                PathResult astar_after_full = a_star(full_graph, src, dst, h_full);
                double astar_recompute_time = t.elapsed_us();

                ACOParams aco_params = cfg::make_aco_params(size);
                std::mt19937 aco_rng(seed ^ 0xABCDEF01u);
                t.start();
                PathResult aco_after_full = aco(full_graph, src, dst, aco_params, aco_rng);
                double aco_recompute_time = t.elapsed_us();

                t.start();
                if (change_type == "add_edge") dstar.update_edge(u, v, new_weight);
                else if (change_type == "remove_edge") dstar.update_edge(u, v, -1);
                else if (change_type == "change_weight") dstar.update_edge(u, v, new_weight);
                else if (change_type == "add_vertex") dstar.update_edge(u, v, new_weight);
                else if (change_type == "remove_vertex") dstar.remove_vertex(u);
                double dstar_update_time = t.elapsed_us();
                PathResult dstar_after = dstar.get_path();

                // --- Проверка корректности после изменения ---
                validate::check_all(dij_after_full, full_graph, src, dst, dij_after_full,
                    "Dijkstra после " + change_type, true);
                validate::check_all(astar_after_full, full_graph, src, dst, dij_after_full,
                    "A* после " + change_type, true);
                validate::check_all(dstar_after, dstar_graph, src, dst, dij_after_full,
                    "D*Lite после " + change_type, true);
                validate::check_all(aco_after_full, full_graph, src, dst, dij_after_full,
                    "ACO после " + change_type, false);

                if (dij_after_full.found) ++successful;

                long long opt_cost = dij_after_full.found ? dij_after_full.cost : -1;

                // --- Запись строк CSV для всех 4 алгоритмов ---
                struct AlgEntry {
                    std::string name; const PathResult* res;
                    double search_time; double update_time;
                };
                std::vector<AlgEntry> entries = {
                    {"Dijkstra", &dij_after_full, dijkstra_recompute_time, -1.0},
                    {"A*", &astar_after_full, astar_recompute_time, -1.0},
                    {"D*Lite", &dstar_after, 0.0, dstar_update_time},
                    {"ACO", &aco_after_full, aco_recompute_time, -1.0}
                };

                for (const auto& e : entries) {
                    ExperimentRow row;
                    row.graph_size = size;
                    row.density = density_for_change_tests;
                    row.change_type = change_type;
                    row.algorithm = e.name;
                    row.run_number = run;
                    row.path_length = e.res->found ? e.res->cost : -1;
                    row.optimal_length = opt_cost;
                    row.deviation_percent = compute_deviation_percent(*e.res, dij_after_full);
                    row.search_time_us = e.search_time;
                    row.update_time_us = e.update_time;
                    all_rows.push_back(row);
                    csv.write_line(row_to_csv(row));
                }

                // --- Ускорение D* Lite относительно полного пересчёта Дейкстрой ---
                if (dstar_update_time > 0.0) {
                    double speedup = dijkstra_recompute_time / dstar_update_time;
                    std::pair<int, std::string> key = std::make_pair(size, change_type);
                    speedup_by_size_change[key].add(speedup);
                }
            }

            std::cout << successful << "/" << cfg::RUNS_PER_CONFIG << " успешных прогонов\n";
        }
    }
}


const std::vector<std::string> ALGORITHMS = { "Dijkstra", "A*", "D*Lite", "ACO" };

void print_table1_search_time(const std::vector<ExperimentRow>& rows, std::ostream& out) {
    out << "\nТаблица 1. Среднее время поиска пути (мкс)\n";
    out << "Алгоритм";
    for (int size : cfg::GRAPH_SIZES) out << "\t" << size;
    out << "\n";

    for (const auto& alg : ALGORITHMS) {
        out << alg;
        for (int size : cfg::GRAPH_SIZES) {
            RunningStats st;
            for (const auto& r : rows) {
                if (r.algorithm == alg && r.graph_size == size && r.change_type == "none"
                    && r.path_length >= 0) {
                    st.add(r.search_time_us);
                }
            }
            out << "\t";
            if (st.empty()) out << "н/д";
            else out << std::fixed << std::setprecision(1) << st.mean();
        }
        out << "\n";
    }
}

void print_table2_update_time(const std::vector<ExperimentRow>& rows, std::ostream& out) {
    out << "\nТаблица 2. Среднее время обновления маршрута после изменения графа (мкс)\n";
    out << "Алгоритм";
    for (const auto& ct : CHANGE_TYPES) out << "\t" << ct;
    out << "\n";

    for (const auto& alg : ALGORITHMS) {
        out << alg;
        for (const auto& ct : CHANGE_TYPES) {
            RunningStats st;
            for (const auto& r : rows) {
                if (r.algorithm != alg || r.change_type != ct || r.path_length < 0) continue;
                double t = (alg == "D*Lite") ? r.update_time_us : r.search_time_us;
                if (t >= 0.0) st.add(t);
            }
            out << "\t";
            if (st.empty()) out << "н/д";
            else out << std::fixed << std::setprecision(1) << st.mean();
        }
        out << "\n";
    }
}

void print_table3_deviation(const std::vector<ExperimentRow>& rows, std::ostream& out) {
    out << "\nТаблица 3. Среднее отклонение от оптимального решения (%)\n";
    out << "Алгоритм\tОтклонение (%)\n";

    for (const auto& alg : ALGORITHMS) {
        RunningStats st;
        for (const auto& r : rows) {
            if (r.algorithm == alg && r.deviation_percent >= 0.0) st.add(r.deviation_percent);
        }
        out << alg << "\t";
        if (st.empty()) out << "н/д";
        else out << std::fixed << std::setprecision(3) << st.mean();
        out << "\n";
    }
}

void print_table4_speedup(std::map<std::pair<int, std::string>, RunningStats>& speedup_map, std::ostream& out) {
    out << "\nТаблица 4. Ускорение D* Lite относительно полного пересчёта Дейкстрой\n";
    out << "Размер графа\tУскорение (x)\n";

    for (int size : cfg::GRAPH_SIZES) {
        RunningStats combined;
        for (const auto& ct : CHANGE_TYPES) {
            auto it = speedup_map.find({ size, ct });
            if (it == speedup_map.end()) continue;
            for (double v : it->second.samples) combined.add(v);
        }
        out << size << "\t";
        if (combined.empty()) out << "н/д";
        else out << std::fixed << std::setprecision(2) << combined.mean();
        out << "\n";
    }
}


void generate_report(const std::vector<ExperimentRow>& rows,
    std::map<std::pair<int, std::string>, RunningStats>& speedup_map,
    const std::string& path) {

    std::ofstream out(path, std::ios::out | std::ios::trunc);
    if (!out.is_open()) {
        std::cerr << "[ОШИБКА] Не удалось создать " << path << "\n";
        return;
    }

    out << "============================================================\n";
    out << "поиска кратчайшего пути в изменяющихся графах\n";
    out << "============================================================\n\n";

    // --- 1. Самый быстрый алгоритм поиска (по среднему времени поиска "с нуля") ---
    std::string fastest_alg;
    double fastest_time = -1.0;
    std::map<std::string, RunningStats> search_time_by_alg;
    for (const auto& r : rows) {
        if (r.change_type == "none" && r.path_length >= 0) {
            search_time_by_alg[r.algorithm].add(r.search_time_us);
        }
    }
    for (const auto& item : search_time_by_alg) {
        const std::string& alg = item.first;
        const RunningStats& st = item.second;
        if (st.empty()) continue;
        double m = st.mean();
        if (fastest_time < 0.0 || m < fastest_time) { fastest_time = m; fastest_alg = alg; }
    }

    out << "1. САМЫЙ БЫСТРЫЙ АЛГОРИТМ ПОИСКА ПУТИ\n";
    if (!fastest_alg.empty()) {
        out << "   По результатам " << rows.size() << " зафиксированных измерений,\n"
            << "   наименьшее среднее время поиска пути показал алгоритм: " << fastest_alg
            << " (" << std::fixed << std::setprecision(1) << fastest_time << " мкс в среднем).\n";
    }
    else {
        out << "   Недостаточно данных для определения самого быстрого алгоритма.\n";
    }
    out << "\n";

    // --- 2. Алгоритм с оптимальными решениями (отклонение == 0 у всех найденных путей) ---
    out << "2. АЛГОРИТМЫ, ДАЮЩИЕ ОПТИМАЛЬНЫЕ РЕШЕНИЯ\n";
    std::map<std::string, RunningStats> dev_by_alg;
    for (const auto& r : rows) {
        if (r.deviation_percent >= 0.0) dev_by_alg[r.algorithm].add(r.deviation_percent);
    }
    for (const auto& alg : ALGORITHMS) {
        auto it = dev_by_alg.find(alg);
        if (it == dev_by_alg.end() || it->second.empty()) {
            out << "   " << alg << ": нет данных\n";
            continue;
        }
        double m = it->second.mean();
        out << "   " << alg << ": среднее отклонение от оптимума = "
            << std::fixed << std::setprecision(4) << m << "%";
        if (m < 1e-6) out << " (алгоритм гарантированно находит оптимум)";
        out << "\n";
    }
    out << "\n";

    // --- 3. Среднее отклонение ACO ---
    out << "3. СРЕДНЕЕ ОТКЛОНЕНИЕ ACO ОТ ОПТИМАЛЬНОГО РЕШЕНИЯ\n";
    auto aco_it = dev_by_alg.find("ACO");
    if (aco_it != dev_by_alg.end() && !aco_it->second.empty()) {
        out << "   Среднее отклонение: " << std::fixed << std::setprecision(3)
            << aco_it->second.mean() << "%\n"
            << "   Минимум: " << aco_it->second.min_val() << "%, Максимум: " << aco_it->second.max_val()
            << "%, Стандартное отклонение: " << aco_it->second.stddev() << "%\n"
            << "   (по " << aco_it->second.count() << " успешным запускам ACO)\n";
    }
    else {
        out << "   Нет успешных запусков ACO с найденным путём.\n";
    }
    out << "\n";

    // --- 4. Средний выигрыш D* Lite при обновлении маршрута ---
    out << "4. СРЕДНИЙ ВЫИГРЫШ D* LITE ПРИ ОБНОВЛЕНИИ МАРШРУТА\n";
    RunningStats overall_speedup;
    for (auto& item : speedup_map) {
        const std::pair<int, std::string>& key = item.first;
        RunningStats& st = item.second;
        for (double v : st.samples) overall_speedup.add(v);
    }
    if (!overall_speedup.empty()) {
        out << "   Среднее ускорение инкрементального обновления D* Lite относительно\n"
            << "   полного пересчёта Дейкстрой: " << std::fixed << std::setprecision(2)
            << overall_speedup.mean() << "x\n"
            << "   (минимум: " << overall_speedup.min_val() << "x, максимум: "
            << overall_speedup.max_val() << "x, по " << overall_speedup.count() << " измерениям)\n";

        out << "   По размерам графа:\n";
        for (int size : cfg::GRAPH_SIZES) {
            RunningStats by_size;
            for (const auto& ct : CHANGE_TYPES) {
                auto it = speedup_map.find({ size, ct });
                if (it == speedup_map.end()) continue;
                for (double v : it->second.samples) by_size.add(v);
            }
            if (by_size.empty()) continue;
            out << "     n=" << size << ": " << std::fixed << std::setprecision(2)
                << by_size.mean() << "x\n";
        }
    }
    else {
        out << "   Недостаточно данных для расчёта ускорения D* Lite.\n";
    }
    out << "\n";

    out.close();
}



void write_time_vs_vertices_csv(const std::vector<ExperimentRow>& rows, const std::string& path) {
    CsvWriter csv(path, "Algorithm,Graph_size,Mean_search_time_us,Min_us,Max_us,Stddev_us,Samples");
    for (const auto& alg : ALGORITHMS) {
        for (int size : cfg::GRAPH_SIZES) {
            RunningStats st;
            for (const auto& r : rows) {
                if (r.algorithm == alg && r.graph_size == size && r.change_type == "none" && r.path_length >= 0)
                    st.add(r.search_time_us);
            }
            if (st.empty()) continue;
            std::ostringstream os;
            os << alg << "," << size << "," << std::fixed << std::setprecision(3)
                << st.mean() << "," << st.min_val() << "," << st.max_val() << "," << st.stddev()
                << "," << st.count();
            csv.write_line(os.str());
        }
    }
}

void write_time_vs_density_csv(const std::vector<ExperimentRow>& rows, const std::string& path) {
    CsvWriter csv(path, "Algorithm,Density,Mean_search_time_us,Min_us,Max_us,Stddev_us,Samples");
    for (const auto& alg : ALGORITHMS) {
        for (double density : cfg::DENSITIES) {
            RunningStats st;
            for (const auto& r : rows) {
                if (r.algorithm == alg && std::abs(r.density - density) < 1e-9
                    && r.change_type == "none" && r.path_length >= 0)
                    st.add(r.search_time_us);
            }
            if (st.empty()) continue;
            std::ostringstream os;
            os << alg << "," << density << "," << std::fixed << std::setprecision(3)
                << st.mean() << "," << st.min_val() << "," << st.max_val() << "," << st.stddev()
                << "," << st.count();
            csv.write_line(os.str());
        }
    }
}

void write_update_time_by_change_csv(const std::vector<ExperimentRow>& rows, const std::string& path) {
    CsvWriter csv(path, "Algorithm,Change_type,Mean_update_time_us,Min_us,Max_us,Stddev_us,Samples");
    for (const auto& alg : ALGORITHMS) {
        for (const auto& ct : CHANGE_TYPES) {
            RunningStats st;
            for (const auto& r : rows) {
                if (r.algorithm != alg || r.change_type != ct || r.path_length < 0) continue;
                double t = (alg == "D*Lite") ? r.update_time_us : r.search_time_us;
                if (t >= 0.0) st.add(t);
            }
            if (st.empty()) continue;
            std::ostringstream os;
            os << alg << "," << ct << "," << std::fixed << std::setprecision(3)
                << st.mean() << "," << st.min_val() << "," << st.max_val() << "," << st.stddev()
                << "," << st.count();
            csv.write_line(os.str());
        }
    }
}

void write_path_quality_csv(const std::vector<ExperimentRow>& rows, const std::string& path) {
    CsvWriter csv(path, "Algorithm,Graph_size,Mean_deviation_percent,Success_rate_percent,Samples");
    for (const auto& alg : ALGORITHMS) {
        for (int size : cfg::GRAPH_SIZES) {
            RunningStats dev_st;
            int total = 0, success = 0;
            for (const auto& r : rows) {
                if (r.algorithm != alg || r.graph_size != size) continue;
                ++total;
                if (r.path_length >= 0) ++success;
                if (r.deviation_percent >= 0.0) dev_st.add(r.deviation_percent);
            }
            if (total == 0) continue;
            double success_rate = 100.0 * static_cast<double>(success) / static_cast<double>(total);
            std::ostringstream os;
            os << alg << "," << size << "," << std::fixed << std::setprecision(4)
                << (dev_st.empty() ? 0.0 : dev_st.mean()) << "," << std::setprecision(2)
                << success_rate << "," << dev_st.count();
            csv.write_line(os.str());
        }
    }
}

void write_dstar_speedup_csv(std::map<std::pair<int, std::string>, RunningStats>& speedup_map,
    const std::string& path) {
    CsvWriter csv(path, "Graph_size,Change_type,Mean_speedup_x,Min_x,Max_x,Stddev_x,Samples");
    for (int size : cfg::GRAPH_SIZES) {
        for (const auto& ct : CHANGE_TYPES) {
            std::pair<int, std::string> key = std::make_pair(size, ct);
            std::map<std::pair<int, std::string>, RunningStats>::iterator it = speedup_map.find(key);
            if (it == speedup_map.end() || it->second.empty()) continue;
            const RunningStats& st = it->second;
            std::ostringstream os;
            os << size << "," << ct << "," << std::fixed << std::setprecision(3)
                << st.mean() << "," << st.min_val() << "," << st.max_val() << "," << st.stddev()
                << "," << st.count();
            csv.write_line(os.str());
        }
    }
}

int main() {
    setlocale(LC_ALL, "ru");

    std::cout << std::fixed;

    std::cout << "============================================================\n";
    std::cout << "Сравнительный анализ алгоритмов поиска кратчайшего пути\n";
    std::cout << "в изменяющихся графах: Dijkstra, A*, D* Lite, ACO\n";
    std::cout << "============================================================\n";
    std::cout << "Конфигурация: размеры графов = {";
    for (size_t i = 0; i < cfg::GRAPH_SIZES.size(); ++i)
        std::cout << cfg::GRAPH_SIZES[i] << (i + 1 < cfg::GRAPH_SIZES.size() ? ", " : "");
    std::cout << "}, плотности = {";
    for (size_t i = 0; i < cfg::DENSITIES.size(); ++i)
        std::cout << cfg::DENSITIES[i] << (i + 1 < cfg::DENSITIES.size() ? ", " : "");
    std::cout << "}, повторов на конфигурацию = " << cfg::RUNS_PER_CONFIG << "\n";

    std::vector<ExperimentRow> all_rows;
    std::map<std::pair<int, std::string>, RunningStats> speedup_by_size_change;

    CsvWriter experiments_csv(cfg::OUTPUT_DIR + "experiments.csv",
        "Graph_size,Density,Change_Type,Algorithm,run_number,Path_length,"
        "Optimal_length,Deviation_percent,search_time_us,update_time_us");

    run_search_time_experiment(all_rows, experiments_csv);
    run_change_experiment(all_rows, experiments_csv, speedup_by_size_change);
    std::cout << "\n============================================================\n";
    std::cout << "ИТОГОВАЯ СТАТИСТИКА\n";
    std::cout << "============================================================\n";
    print_table1_search_time(all_rows, std::cout);
    print_table2_update_time(all_rows, std::cout);
    print_table3_deviation(all_rows, std::cout);
    print_table4_speedup(speedup_by_size_change, std::cout);

    std::ofstream tables_out(cfg::OUTPUT_DIR + "summary_tables.txt", std::ios::out | std::ios::trunc);
    if (tables_out.is_open()) {
        print_table1_search_time(all_rows, tables_out);
        print_table2_update_time(all_rows, tables_out);
        print_table3_deviation(all_rows, tables_out);
        print_table4_speedup(speedup_by_size_change, tables_out);
        tables_out.close();
    }

    write_time_vs_vertices_csv(all_rows, cfg::OUTPUT_DIR + "time_vs_vertices.csv");
    write_time_vs_density_csv(all_rows, cfg::OUTPUT_DIR + "time_vs_density.csv");
    write_update_time_by_change_csv(all_rows, cfg::OUTPUT_DIR + "update_time_by_change_type.csv");
    write_path_quality_csv(all_rows, cfg::OUTPUT_DIR + "path_quality_comparison.csv");
    write_dstar_speedup_csv(speedup_by_size_change, cfg::OUTPUT_DIR + "dstar_speedup.csv");

    generate_report(all_rows, speedup_by_size_change, cfg::OUTPUT_DIR + "report.txt");

    std::cout << "\nГотово. Результаты сохранены в директории: " << cfg::OUTPUT_DIR << "\n";
    std::cout << "  - experiments.csv               (полные сырые данные всех прогонов)\n";
    std::cout << "  - summary_tables.txt             (таблицы 1-4)\n";
    std::cout << "  - time_vs_vertices.csv           (для графика: время vs число вершин)\n";
    std::cout << "  - time_vs_density.csv            (для графика: время vs плотность)\n";
    std::cout << "  - update_time_by_change_type.csv (для графика: время обновления vs тип изменения)\n";
    std::cout << "  - path_quality_comparison.csv    (для графика: сравнение качества маршрутов)\n";
    std::cout << "  - dstar_speedup.csv               (для графика: ускорение D* Lite)\n";

    return 0;
}
