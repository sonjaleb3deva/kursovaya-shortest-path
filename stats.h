#pragma once

#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>

struct RunningStats {
    std::vector<double> samples;

    void add(double value) {
        samples.push_back(value);
    }

    bool empty() const {
        return samples.empty();
    }

    size_t count() const {
        return samples.size();
    }

    double mean() const {
        if (samples.empty()) return 0.0;

        double sum = std::accumulate(samples.begin(), samples.end(), 0.0);
        return sum / static_cast<double>(samples.size());
    }

    double min_val() const {
        if (samples.empty()) return 0.0;
        return *std::min_element(samples.begin(), samples.end());
    }

    double max_val() const {
        if (samples.empty()) return 0.0;
        return *std::max_element(samples.begin(), samples.end());
    }

    double stddev() const {
        if (samples.size() < 2) return 0.0;

        double avg = mean();
        double sum_sq = 0.0;

        for (double value : samples) {
            double diff = value - avg;
            sum_sq += diff * diff;
        }

        return std::sqrt(sum_sq / static_cast<double>(samples.size() - 1));
    }
};