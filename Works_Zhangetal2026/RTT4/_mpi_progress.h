#pragma once

#include <mpi.h>

#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace Tesseroid {
namespace mpi {

inline void stage(int rank, const char* message) {
#ifdef RTT4_CALL
    rtt4_trace::note("phase", message);
#endif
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
                   int part = 1, int parts = 1, double* barrier_seconds = nullptr) {
    int rank = 0;
    check(MPI_Comm_rank(MPI_COMM_WORLD, &rank), operation);
#ifdef RTT4_CALL
    rtt4_trace::note("field", operation, part);
#endif
    if (rank == 0) {
        std::printf("[MPI] %s %d/%d | entering MPI_Barrier\n", operation, part, parts);
        std::fflush(stdout);
    }
    const auto start = barrier_seconds ? std::chrono::steady_clock::now() : std::chrono::steady_clock::time_point{};
    check(MPI_Barrier(MPI_COMM_WORLD), "align result gather");
    if (barrier_seconds)
        *barrier_seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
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

} // namespace mpi

class RankZeroProgress {
public:
    RankZeroProgress(int rank, int count, bool global = false)
        : count_(rank == 0 ? count : 0), global_(global) {
        update(0);
    }

    void update(int completed) {
        if (count_ == 0) return;
        const int reached = static_cast<int>(100LL * completed / count_);
        if (next_percent_ > reached) return;
        next_percent_ = reached + 1;
        std::printf("[progress %s] %3d%% | %d/%d %s points completed\n",
                    global_ ? "all ranks" : "rank 0", reached, completed, count_,
                    global_ ? "global" : "local");
        std::fflush(stdout);
    }

private:
    const int count_;
    const bool global_;
    int next_percent_ = 0;
};


} // namespace Tesseroid
