#pragma once

#include <mpi.h>

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace Tesseroid {
namespace mpi {

inline void stage(int rank, const char* message) {
    if (rank == 0) {
        std::printf("[MPI] %s\n", message);
        std::fflush(stdout);
    }
}

[[noreturn]] inline void fail(const char* operation, const char* detail, int exit_code = 1) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    std::fprintf(stderr, "[MPI error] rank %d | %s | %s\n", rank, operation, detail);
    std::fflush(stderr);
    MPI_Abort(MPI_COMM_WORLD, exit_code);
    std::abort();
}

inline void check(int status, const char* operation) {
    if (status == MPI_SUCCESS)
        return;
    char message[MPI_MAX_ERROR_STRING]{};
    int length = 0;
    MPI_Error_string(status, message, &length);
    fail(operation, message);
}

inline void broadcast(void* buffer, int count, MPI_Datatype type, const char* operation) {
    check(MPI_Bcast(buffer, count, type, 0, MPI_COMM_WORLD), operation);
}

inline void gather(const void* local, int count, MPI_Datatype type, void* output,
                   const int* counts, const int* offsets, const char* operation,
                   int part = 1, int parts = 1) {
    int rank = 0;
    check(MPI_Comm_rank(MPI_COMM_WORLD, &rank), operation);
    if (rank == 0) {
        std::printf("[MPI] %s %d/%d | entering MPI_Barrier\n", operation, part, parts);
        std::fflush(stdout);
    }
    check(MPI_Barrier(MPI_COMM_WORLD), "align result gather");
    if (rank == 0) {
        std::printf("[MPI] %s %d/%d | entering MPI_Gatherv\n", operation, part, parts);
        std::fflush(stdout);
    }
    const double empty = 0.0;
    check(MPI_Gatherv(count == 0 ? &empty : local, count, type, output, counts,
                      offsets, type, 0, MPI_COMM_WORLD), operation);
}

inline double maximum_elapsed(double elapsed, int rank, int ranks) {
    stage(rank, "result collection complete | entering timing MPI_Barrier");
    std::vector<double> times(rank == 0 ? ranks : 0);
    check(MPI_Barrier(MPI_COMM_WORLD), "align elapsed time gather");
    stage(rank, "collecting elapsed times | entering MPI_Gather");
    check(MPI_Gather(&elapsed, 1, MPI_DOUBLE, times.data(), 1, MPI_DOUBLE, 0,
                     MPI_COMM_WORLD), "elapsed time gather");
    return rank == 0 ? *std::max_element(times.begin(), times.end()) : 0.0;
}

inline int finalize(int rank) {
    stage(rank, "finalizing MPI");
    if (MPI_Finalize() != MPI_SUCCESS) {
        std::fprintf(stderr, "[MPI error] rank %d | MPI_Finalize failed\n", rank);
        return EXIT_FAILURE;
    }
    stage(rank, "rank 0 returned from MPI_Finalize");
    return EXIT_SUCCESS;
}

} // namespace mpi

class RankZeroProgress {
public:
    RankZeroProgress(int rank, int localCount) : count_(rank == 0 ? localCount : 0) {
        update(0);
    }

    void update(int completed) {
        if (count_ == 0) return;
        const int percent = static_cast<int>(100LL * completed / count_);
        if (percent <= lastPercent_) return;
        lastPercent_ = percent;
        std::printf("[progress rank 0] %3d%% | %d/%d local points completed\n",
                    percent, completed, count_);
        std::fflush(stdout);
    }

private:
    const int count_;
    int lastPercent_ = -1;
};

} // namespace Tesseroid
