#include "../../../C++Codes/_TLI_estimate.h"

#include <array>
#include <chrono>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <omp.h>
#include <vector>

namespace {

constexpr int threads = 15;
constexpr int progressInterval = 8192;
constexpr std::array<int, 20> work1Order{0, 1, 2, 3, 4, 5, 7, 6, 8, 9,
                                        10, 11, 12, 14, 13, 16, 17, 15, 18, 19};

template <typename T>
void read(std::ifstream& stream, T* data, std::size_t count = 1) {
    if (!stream.read(reinterpret_cast<char*>(data), sizeof(T) * count)) {
        throw std::runtime_error("Invalid Work1 parameter file.");
    }
}

} // namespace

#ifdef _MSC_VER
int wmain(int argc, wchar_t** argv) {
#else
int main(int argc, char** argv) {
#endif
    if (argc != 3) {
        std::cerr << "Usage: Test4_Work1_GravityEstimate input.ForPar output.dat\n";
        return 2;
    }
    try {
        const std::filesystem::path inputPath(argv[1]), outputPath(argv[2]);
        std::ifstream input(inputPath, std::ios::binary);
        double atol, rtol;
        std::int32_t modelCount, count;
        std::array<double, 7> model;
        read(input, &atol);
        read(input, &rtol);
        read(input, &modelCount);
        if (modelCount != 1) {
            throw std::runtime_error("The trace validation requires a single tesseroid.");
        }
        read(input, model.data(), model.size());
        read(input, &count);
        const auto payload = std::filesystem::file_size(inputPath) - static_cast<std::uintmax_t>(input.tellg());
        if (count <= 0 || payload != 3ULL * count * sizeof(double)) {
            throw std::runtime_error("The coordinate count does not match the input file size.");
        }

        const Tesseroid::Prism prism{model[0], model[1], model[2], model[3], model[4], model[5], model[6]};
        const auto options = Tesseroid::work_detail::options(atol, rtol);
        const auto n = static_cast<std::size_t>(count);
        std::vector<double> data((3 + work1Order.size()) * n);
        read(input, data.data(), 3 * n);
        input.close();

        omp_set_dynamic(0);
        int actualThreads = 0;
#pragma omp parallel num_threads(threads)
        {
#pragma omp single
            actualThreads = omp_get_num_threads();
        }
        if (actualThreads != threads) {
            throw std::runtime_error("OpenMP could not start all 15 threads.");
        }
        const auto start = std::chrono::steady_clock::now();
        const auto elapsed = [&] {
            return std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        };
        std::cout << "points=" << count << " threads=" << actualThreads << " atol=" << atol << " rtol=" << rtol
                  << " column_mib=" << (data.size() * sizeof(double)) / 1048576.0 << std::endl;
        int incompletePoints = 0, incompleteComponents = 0;
        for (int first = 0; first < count; first += progressInterval) {
            const int last = std::min(count, first + progressInterval);
            int failed = 0;
#pragma omp parallel for num_threads(threads) schedule(guided, 8) reduction(+:failed,incompletePoints,incompleteComponents)
            for (int index = first; index < last; ++index) {
                const auto i = static_cast<std::size_t>(index);
                try {
                    const auto estimate = Tesseroid::estimate_all_degrees(prism, {data[n + i], data[i], data[2 * n + i]}, options);
                    if (estimate.size() != work1Order.size()) {
                        throw std::runtime_error("Incomplete field evaluation.");
                    }
                    int incomplete = 0;
                    for (std::size_t k = 0; k < work1Order.size(); ++k) {
                        const auto& component = estimate[work1Order[k]];
                        if (!std::isfinite(component.value)) {
                            throw std::runtime_error("Nonfinite TLI value.");
                        }
                        data[(k + 3) * n + i] = component.value;
                        incomplete += !component.converged;
                    }
                    incompletePoints += incomplete > 0;
                    incompleteComponents += incomplete;
                } catch (const std::exception& error) {
                    ++failed;
#pragma omp critical
                    std::cerr << "point=" << index << " error=" << error.what() << '\n';
                }
            }
            if (failed != 0) {
                throw std::runtime_error("TLI point evaluation failed.");
            }
            std::cout << "done=" << last << '/' << count << " seconds=" << std::fixed
                      << std::setprecision(3) << elapsed() << std::endl;
        }

        std::ofstream output(outputPath, std::ios::binary | std::ios::trunc);
        output.write(reinterpret_cast<const char*>(&count), sizeof(count));
        output.write(reinterpret_cast<const char*>(data.data()), sizeof(double) * data.size());
        output.close();
        if (!output) {
            throw std::runtime_error("Could not write the Work1 result.");
        }
        std::cout << "complete_seconds=" << elapsed() << " unconverged_points=" << incompletePoints
                  << " unconverged_components=" << incompleteComponents << std::endl;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
