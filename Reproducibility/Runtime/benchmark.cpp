#include "_TLI_estimate.h"
#include "_mpi_progress.h"
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int side = 401, columns = 22;
constexpr int warmup = 2, repetitions = 10;
constexpr double height = 1000., radius = 6371200. + height;
constexpr double south = 30., north = 50., west = 110., east = 130.;
constexpr const char* names[] = {
    "V", "Vx", "Vy", "Vz", "Vxx", "Vxy", "Vyy", "Vzx", "Vzy", "Vzz",
    "Vxxx", "Vxxy", "Vxxz", "Vxyz", "Vyyx", "Vyyy", "Vyyz", "Vzzx", "Vzzy", "Vzzz"
};

double longitude(int i) { return 100.05 + (i % side) * .1; }
double latitude(int i) { return 20.05 + (i / side) * .1; }

std::string csv_header() {
    std::string header = "point_index,longitude_deg,latitude_deg,observation_height_m,radius_m,"
                         "inside_angular_bounds,distance_to_nearest_angular_boundary_deg";
    for (auto name : names)
        header += std::string(",") + name + "_mean_s";
    return header + ",all_components_mean_s,checksum";
}

void benchmark(int i, double* row) {
    using namespace Tesseroid;
    constexpr double rad = PI / 180.;
    const Prism prism{south * rad, north * rad, west * rad, east * rad, 6341200., 6371200., 2670.};
    const Point point{latitude(i) * rad, detail::normalize_longitude(longitude(i) * rad), radius};
    const auto options = work_detail::options(1.e-16, 1.e-16);
    volatile double sum = 0.;
    for (int k = 0; k < 20; ++k) {
        const auto id = component(names[k]);
        auto evaluate = [&] {
            const double v = estimate(id, prism, point, options);
            if (!std::isfinite(v))
                throw std::runtime_error(std::string(names[k]) + " non-finite at point " + std::to_string(i));
            sum += v;
        };
        for (int j = 0; j < warmup; ++j)
            evaluate();
        const double start = MPI_Wtime();
        for (int j = 0; j < repetitions; ++j)
            evaluate();
        row[k] = (MPI_Wtime() - start) / repetitions;
        row[20] += row[k];
    }
    row[21] = sum;
}

void write_csv(const std::vector<double>& data, int points) {
    std::ofstream out("RuntimeTest_LaplacePoisson_HeightPlus1km.csv");
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << csv_header() << '\n' << std::setprecision(17);
    for (int i = 0; i < points; ++i) {
        const double x = longitude(i), y = latitude(i);
        const bool inside = y > south && y < north && x > west && x < east;
        const double gap = std::min({std::abs(y - south), std::abs(y - north), std::abs(x - west), std::abs(x - east)});
        out << i << ',' << x << ',' << y << ',' << height << ',' << radius << ',' << inside << ',' << gap;
        for (int k = 0; k < columns; ++k)
            out << ',' << data[i * columns + k];
        out << '\n';
    }
    out.close();
}
} // namespace

int main(int argc, char** argv) {
    using namespace Tesseroid;
    if (argc > 2 || (argc == 2 && std::string(argv[1]) != "--sample")) return 2;
    const int points = argc == 2 ? 8 : side * side;
    if (MPI_Init(&argc, &argv) != MPI_SUCCESS)
        return 1;
    mpi::check(MPI_Comm_set_errhandler(MPI_COMM_WORLD, MPI_ERRORS_RETURN), "MPI error handler");
    int rank, ranks;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);
    try {
        std::vector<int> counts(ranks), offsets(ranks);
        for (int r = 0; r < ranks; ++r) {
            counts[r] = (points / ranks + (r < points % ranks)) * columns;
            if (r)
                offsets[r] = offsets[r - 1] + counts[r - 1];
        }
        int count = counts[rank] / columns;
        std::vector<double> local(counts[rank]), global(rank == 0 ? points * columns : 0);
        if (!rank)
            std::printf("Test 12 | %d ranks | %d points | %d warm-up, %d timed evaluations per component\n",
                        ranks, points, warmup, repetitions);
        RankZeroProgress progress(rank, count);
        mpi::check(MPI_Barrier(MPI_COMM_WORLD), "start timing");
        const double start = MPI_Wtime();
        for (int i = 0; i < count; ++i) {
            benchmark(offsets[rank] / columns + i, local.data() + i * columns);
            progress.update(i + 1);
        }
        const double elapsed = MPI_Wtime() - start;
        mpi::gather(local.data(), counts[rank], MPI_DOUBLE, global.data(), counts.data(), offsets.data(),
                    "benchmark result gather");
        const double maximum = mpi::maximum_elapsed(elapsed, rank, ranks);
        if (!rank) {
            mpi::stage(rank, "writing CSV");
            write_csv(global, points);
            std::cout << "Benchmark completed in " << maximum << " s (maximum rank benchmark time).\n" << std::flush;
        }
    } catch (const std::exception& e) {
        mpi::fail("single-prism benchmark", e.what());
    }
    return mpi::finalize(rank);
}
