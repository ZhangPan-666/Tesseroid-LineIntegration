#pragma once

#include "_TLI_estimate.h"
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <vector>

namespace Tesseroid {
namespace forward_file {

// Work1 files store all rows of one column before the next column.
struct Columns {
    int rows;
    std::vector<double> data;

    Columns(int count, int columns)
        : rows(count), data(static_cast<std::size_t>(count) * columns) {}

    double* operator[](int column) {
        return rows ? data.data() + static_cast<std::size_t>(column) * rows : nullptr;
    }
};

template<std::size_t N>
int run(int argc, char** argv, work_detail::Execution mode, int rank = 0) {
    const char* parameters = N == 20 ? "TFG.ForPar" : "TFM.ForPar";
    const char* results = N == 20 ? "Result_TFG.dat" : "Result_TFM.dat";
    try {
        if (argc > 2) throw std::invalid_argument("Expected at most one component name.");
        const unsigned mask = work_detail::output_mask(argc == 2 ? argv[1] : "all", N);
        std::ifstream input(parameters, std::ios::binary);
        input.exceptions(std::ios::badbit | std::ios::failbit);
        double atol, rtol;
        input.read(reinterpret_cast<char*>(&atol), sizeof(atol));
        input.read(reinterpret_cast<char*>(&rtol), sizeof(rtol));

        auto read_columns = [&](int columns) {
            int rows;
            input.read(reinterpret_cast<char*>(&rows), sizeof(rows));
            if (rows < 0) throw std::runtime_error("Negative row count");
            Columns block(rows, columns);
            if (rows)
                input.read(reinterpret_cast<char*>(block.data.data()), block.data.size() * sizeof(double));
            return block;
        };
        work_detail::Model<N> model{};
        auto source = read_columns(static_cast<int>(model.size()));
        for (std::size_t k = 0; k < model.size(); ++k) model[k] = source[static_cast<int>(k)];
        auto points = read_columns(3);
        input.close();

        std::array<std::vector<double>, N> field;
        std::array<double*, N> target{};
        if (rank == 0) {
            for (std::size_t k = 0; k < N; ++k) {
                if (!(mask & (1u << k))) continue;
                field[k].resize(points.rows);
                target[k] = field[k].data();
            }
            std::printf("Computing %s (%d points)\n", argc == 2 ? argv[1] : "all", points.rows);
        }
        work_detail::evaluate<N>(mode, source.rows, model, points.rows, points[1], points[0],
                                 points[2], atol, rtol, target);
        if (rank == 0) {
            std::ofstream output(results, std::ios::binary);
            output.exceptions(std::ios::badbit | std::ios::failbit);
            output.write(reinterpret_cast<const char*>(&points.rows), sizeof(points.rows));
            auto write = [&](const std::vector<double>& values) {
                if (!values.empty())
                    output.write(reinterpret_cast<const char*>(values.data()), values.size() * sizeof(double));
            };
            write(points.data);
            std::vector<double> missing;
            if (mask != (1u << N) - 1) missing.assign(points.rows, std::numeric_limits<double>::quiet_NaN());
            for (const auto& column : field) write(column.empty() ? missing : column);
            output.close();
        }
    } catch (const std::exception& error) {
        std::fprintf(stderr, "%s -> %s (rank %d): %s\n", parameters, results, rank, error.what());
#ifdef TLI_ENABLE_MPI
        MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
#endif
        return EXIT_FAILURE;
    }
    return EXIT_SUCCESS;
}

} // namespace forward_file
} // namespace Tesseroid
