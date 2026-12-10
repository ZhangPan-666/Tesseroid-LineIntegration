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

template<class Calculate>
int run(const char* parameters, const char* results, int model_columns, int result_columns,
        int rank, Calculate calculate) {
    try {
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
        auto model = read_columns(model_columns);
        auto points = read_columns(3);
        input.close();

        Columns field(rank == 0 ? points.rows : 0, result_columns);
        calculate(model, points, field, atol, rtol);
        if (rank == 0) {
            std::ofstream output(results, std::ios::binary);
            output.exceptions(std::ios::badbit | std::ios::failbit);
            output.write(reinterpret_cast<const char*>(&points.rows), sizeof(points.rows));
            for (const auto* block : {&points, &field}) {
                if (!block->data.empty())
                    output.write(reinterpret_cast<const char*>(block->data.data()), block->data.size() * sizeof(double));
            }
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

template<class Estimate>
int gravity(Estimate estimate, int rank = 0) {
    return run("TFG.ForPar", "Result_TFG.dat", 7, 20, rank,
        [&](Columns& model, Columns& points, Columns& field, double atol, double rtol) {
            estimate(model.rows, model[0], model[1], model[2], model[3], model[4], model[5], model[6],
                     points.rows, points[1], points[0], points[2], atol, rtol,
                     field[0], field[1], field[2], field[3], field[4], field[5], field[6], field[7],
                     field[8], field[9], field[10], field[11], field[12], field[13], field[14],
                     field[15], field[16], field[17], field[18], field[19]);
        });
}

template<class Estimate>
int magnetic(Estimate estimate, int rank = 0) {
    return run("TFM.ForPar", "Result_TFM.dat", 9, 10, rank,
        [&](Columns& model, Columns& points, Columns& field, double atol, double rtol) {
            estimate(model.rows, model[0], model[1], model[2], model[3], model[4], model[5], model[6],
                     model[7], model[8], points.rows, points[1], points[0], points[2], atol, rtol,
                     field[0], field[1], field[2], field[3], field[4], field[5], field[6], field[7],
                     field[8], field[9]);
        });
}

} // namespace forward_file
} // namespace Tesseroid
