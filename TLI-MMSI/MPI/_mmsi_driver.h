#pragma once
#include "../C++/_tesseroid_MSI.h"
#include <chrono>
#include <fstream>
#include <string>

namespace Tesseroid {
inline int magnetic_axis(const std::string& mode) {
    return mode == "vector" ? 0 : mode == "vx" ? 1 : mode == "vy" ? 2 : mode == "vz" ? 3 : -1;
}

template <bool M> int run_shell(int argc, char** argv, bool subset) {
    const int axis = M && subset && argc > 1 ? magnetic_axis(argv[1]) : 0;
    if (axis < 0 || (M && subset && argc > 2))
        return 2;
    const auto selected = mmsi::columns(M, subset ? (M ? axis : 3) : -1);
    if (MPI_Init(&argc, &argv) != MPI_SUCCESS)
        return EXIT_FAILURE;
    mpi::check(MPI_Comm_set_errhandler(MPI_COMM_WORLD, MPI_ERRORS_RETURN), "MPI error handler");
    int rank = 0, ranks = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);
    const char* input = M ? "MSIM.ForPar" : "MSIG.ForPar";
    const char* output = M ? "ResultM.dat" : "ResultG.dat";
    const char* magnetic[] = {"Work2 TLI-MMSI magnetic vector", "Work2 TLI-MMSI magnetic Vx",
                              "Work2 TLI-MMSI magnetic Vy", "Work2 TLI-MMSI magnetic Vz"};
    const char* task = M ? (subset ? magnetic[axis] : "Work1 TLI-MMSI magnetization")
                         : (subset ? "Work2 TLI-MMSI gravity Vz" : "Work1 TLI-MMSI gravity");
    try {
        tli_mmsi_detail::Shell<M> shell{};
        auto& h = shell.header;
        auto& a = shell.data;
        auto& n = shell.count;
        auto& nx = shell.nx;
        auto& ny = shell.ny;
        typename tli_mmsi_detail::Shell<M>::Output out{};
        std::array<std::vector<double>, M ? 10 : 20> columns;
        mpi::stage(rank, "reading input parameters");
        if (rank == 0) {
            std::ifstream in(input, std::ios::binary);
            if (!in)
                throw std::runtime_error(input);
            auto read = [&](void* target, std::streamsize bytes) {
                if (!in.read(static_cast<char*>(target), bytes))
                    throw std::runtime_error("Truncated MMSI input");
            };
            read(h, sizeof h);
            read(&nx, sizeof nx);
            read(&ny, sizeof ny);
            if (nx <= 0 || ny <= 0 || nx > std::numeric_limits<int>::max() / ny || !(h[6] > 0 && h[7] > 0) ||
                std::round((h[3] - h[2]) / h[6]) != nx - 1 || std::round((h[5] - h[4]) / h[7]) != ny - 1)
                throw std::runtime_error("Invalid source dimensions");
            for (int j = 0; j < (M ? 5 : 3); j++) {
                a[j].resize(nx * ny);
                read(a[j].data(), a[j].size() * sizeof(double));
            }
            read(&n, sizeof n);
            if (n <= 0)
                throw std::runtime_error("Invalid observation count");
            for (int j = 5; j < 8; j++) {
                a[j].resize(n);
                read(a[j].data(), a[j].size() * sizeof(double));
            }
            for (int k = selected.begin; k < selected.end; ++k) {
                columns[k].resize(n);
                out[k] = columns[k].data();
            }
            std::printf("%s | %s -> %s | MPI processes %d\nGrid %d x %d | steps %.9g x %.9g deg | observations %d\n",
                        task, input, output, ranks, nx, ny, h[6], h[7], n);
            std::fflush(stdout);
        }
        mpi::broadcast(h, 8, MPI_DOUBLE, "input parameters");
        for (int* v : {&nx, &ny, &n})
            mpi::broadcast(v, 1, MPI_INT, "input dimensions");
        mpi::check(MPI_Barrier(MPI_COMM_WORLD), "start timing");
        const auto start = std::chrono::steady_clock::now();
        shell.solve(out, tli_mmsi_detail::Execution::Distributed, subset, axis);
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        const double elapsed = mpi::maximum_elapsed(seconds, rank, ranks);
        if (rank == 0) {
            std::printf("%s elapsed time: %.6f seconds\n", task, elapsed);
            mpi::stage(rank, M ? "writing magnetization results" : "writing gravity results");
            std::ofstream file(output, std::ios::binary);
            file.write(reinterpret_cast<const char*>(&n), sizeof n);
            auto write = [&](const double* col) {
                file.write(reinterpret_cast<const char*>(col), sizeof(double) * std::size_t(n));
            };
            for (int j = 5; j < 8; j++)
                write(a[j].data());
            const std::vector<double> missing(subset ? n : 0, std::numeric_limits<double>::quiet_NaN());
            for (auto col : out)
                write(col ? col : missing.data());
            file.close();
            if (!file)
                throw std::runtime_error("Cannot write MMSI output");
        }
    } catch (const std::exception& e) {
        mpi::fail(task, e.what());
    }
    return mpi::finalize(rank);
}
}
