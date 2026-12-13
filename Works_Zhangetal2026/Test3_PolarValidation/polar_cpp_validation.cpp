#include "_TLI_estimate.h"

#include <omp.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <exception>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string_view>
#include <vector>

int main(int argc, char* argv[]) {
    using Tesseroid::Component;
    using Tesseroid::Prism;
    constexpr int threads = 15;
    constexpr double earth_radius = 6371.2;
    constexpr std::array names{"Normal", "Small", "Thin", "ZonalBand"};
    constexpr std::array prisms{
        Prism{69.99, 89.99, -10, 10, 6341.2, 6371.2, 1},
        Prism{89.89, 89.99, -0.05, 0.05, 6370.2, 6371.2, 1},
        Prism{69.99, 89.99, -10, 10, 6371.19, 6371.2, 1},
        Prism{69.99, 89.99, -180, 180, 6341.2, 6371.2, 1}};
    static constexpr std::array components{Component::V, Component::Vz, Component::Vxx, Component::Vyy,
                                           Component::Vzz, Component::Vxxz, Component::Vyyz, Component::Vzzz};
    const bool smoke = argc == 3 && std::string_view{argv[2]} == "--smoke";
    if (argc != 2 && !smoke) {
        std::cerr << "Usage: polar_cpp_validation OUTPUT.csv [--smoke]\n";
        return 2;
    }

    std::vector<int> heights;
    if (smoke) {
        heights = {-1000000, -31000, -30000, -18594, -1000, -10, -1, 0, 1000, 1000000};
    } else {
        auto sample = [&](int first, int last, int step) {
            for (int h = first; h <= last; h += step)
                heights.push_back(h);
        };
        sample(-1000000, 1000000, 1000);
        for (int face : {-30000, -1000, 0})
            sample(face - 1000, face + 1000, 100);
        for (int face : {-30000, -1000, -10, 0})
            sample(face - 5, face + 5, 1);

        // Analytical zero crossings bracketed at 128 digits, rounded to metres.
        constexpr std::array zero_centers{
            -893729, -880753, -40158, -18904, -18594, -17597, -15151, -15140,
            -15070, -10335, -5475, -2816, -501, -500, -201, -5,
            1811, 4462, 4931, 9316, 11499, 14128, 41006, 52744};
        for (int center : zero_centers)
            for (int offset : {1, 5, 20, 100}) {
                heights.push_back(center - offset);
                heights.push_back(center + offset);
            }

        // Absolute peaks and near-source relative peaks from the 1 km grid.
        constexpr std::array peak_centers{
            -56000, -44000, -28000, -26000, -25000, -23000, -19000, -18000,
            -16000, -14000, -10000, -6000, -3000, -2000, -1000, 0,
            5000, 9000, 12000, 14000, 38000};
        for (int center : peak_centers)
            for (int offset : {100, 250}) {
                heights.push_back(center - offset);
                heights.push_back(center + offset);
            }

        std::sort(heights.begin(), heights.end());
        heights.erase(std::unique(heights.begin(), heights.end()), heights.end());
    }
    const int height_count = static_cast<int>(heights.size());
    const int point_count = height_count * static_cast<int>(prisms.size());
    struct Row {
        std::array<double, components.size()> values{};
        std::exception_ptr failure;
        int unconverged = 0;
    };
    std::vector<Row> rows(point_count);
    const auto options = Tesseroid::work_detail::options(1e-14, 1e-14);

    const auto started = std::chrono::steady_clock::now();
    int actual_threads = 0;
    omp_set_dynamic(0);
    #pragma omp parallel num_threads(threads)
    {
        #pragma omp single
        actual_threads = omp_get_num_threads();
        #pragma omp for schedule(dynamic, 1)
        for (int i = 0; i < point_count; ++i) {
            const int height_index = i % height_count;
            const double height = heights[height_index] / 1000.0;
            auto& row = rows[i];
            try {
                const auto all = Tesseroid::estimate_all_degrees(
                    prisms[i / height_count], {90.0, 0.0, earth_radius + height}, options);
                for (std::size_t j = 0; j < components.size(); ++j) {
                    const auto& result = all[static_cast<std::size_t>(components[j])];
                    if (!std::isfinite(result.value))
                        throw std::runtime_error("production estimator returned a nonfinite value");
                    row.values[j] = result.value;
                    row.unconverged += !result.converged;
                }
            } catch (...) {
                row.failure = std::current_exception();
            }
        }
    }

    if (actual_threads != threads) {
        std::cerr << "Expected " << threads << " OpenMP threads, observed " << actual_threads << '\n';
        return 1;
    }
    int unconverged = 0;
    for (int i = 0; i < point_count; ++i) {
        if (rows[i].failure) {
            try {
                std::rethrow_exception(rows[i].failure);
            } catch (const std::exception& error) {
                std::cerr << "Point " << i << ": " << error.what() << '\n';
                return 1;
            }
        }
        unconverged += rows[i].unconverged;
    }

    std::ofstream out{std::filesystem::path{argv[1]}};
    out << "case,height";
    for (const auto component : components)
        out << ',' << Tesseroid::component_name(component);
    out << '\n' << std::setprecision(17) << std::scientific;
    for (int i = 0; i < point_count; ++i) {
        const int height_index = i % height_count;
        out << names[i / height_count] << ',' << heights[height_index] / 1000.0;
        for (const double value : rows[i].values)
            out << ',' << value;
        out << '\n';
    }
    out.close();
    if (!out) {
        std::cerr << "Could not write " << argv[1] << '\n';
        return 2;
    }
    const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - started;
    std::cout << "points=" << point_count << " threads=" << actual_threads
              << " unconverged_comparisons=" << unconverged
              << " elapsed_seconds=" << elapsed.count() << '\n';
}
