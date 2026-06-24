#pragma once

#include <chrono>

// Класс для измерения времени выполнения алгоритмов.
class Timer {
private:
    std::chrono::steady_clock::time_point start_time;

public:
    void start() {
        start_time = std::chrono::steady_clock::now();
    }

    double elapsed_us() const {
        auto end_time = std::chrono::steady_clock::now();
        return std::chrono::duration<double, std::micro>(
            end_time - start_time).count();
    }

    long long elapsed_ns() const {
        auto end_time = std::chrono::steady_clock::now();
        return std::chrono::duration_cast<std::chrono::nanoseconds>(
            end_time - start_time).count();
    }
};