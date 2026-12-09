#pragma once

#include <mpi.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <numeric>
#include <thread>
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

inline double sync_timeout() {
    static const double timeout = [] {
        const char* setting = std::getenv("TLI_MPI_SYNC_TIMEOUT");
        if (setting == nullptr)
            return 1800.0;
        char* end = nullptr;
        const double seconds = std::strtod(setting, &end);
        if (end == setting || *end != '\0' || !std::isfinite(seconds) || seconds < 0.0)
            fail("TLI_MPI_SYNC_TIMEOUT", "expected a finite nonnegative number of seconds");
        return seconds;
    }();
    return timeout;
}

inline void barrier(const char* operation) {
    const double limit = sync_timeout();
    const double start = MPI_Wtime();
    MPI_Request request = MPI_REQUEST_NULL;
    check(MPI_Ibarrier(MPI_COMM_WORLD, &request), operation);
    double next_report = 30.0;
    for (;;) {
        int ready = 0;
        check(MPI_Test(&request, &ready, MPI_STATUS_IGNORE), operation);
        if (ready)
            return;
        const double waited = MPI_Wtime() - start;
        if (limit > 0.0 && waited >= limit) {
            char detail[128];
            std::snprintf(detail, sizeof(detail), "synchronization timed out after %.1f s (limit %.1f s)", waited, limit);
            fail(operation, detail, 3);
        }
        if (waited >= next_report) {
            int rank = 0;
            MPI_Comm_rank(MPI_COMM_WORLD, &rank);
            if (rank == 0 || (rank == 1 && next_report == 30.0)) {
                std::printf("[MPI waiting] rank %d | %s | %.0f s\n", rank, operation, waited);
                std::fflush(stdout);
            }
            next_report = waited + 30.0;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(2));
    }
}

inline void broadcast(void* buffer, int count, MPI_Datatype type, const char* operation) {
    check(MPI_Bcast(buffer, count, type, 0, MPI_COMM_WORLD), operation);
}

inline void gather(const void* local, int count, MPI_Datatype type, void* output,
                   const int* counts, const int* offsets, const char* operation) {
    const double empty = 0.0;
    barrier(operation);
    check(MPI_Gatherv(count == 0 ? &empty : local, count, type, output, counts,
                      offsets, type, 0, MPI_COMM_WORLD), operation);
}

inline double maximum_elapsed(double elapsed, int rank, int ranks) {
    std::vector<double> times(rank == 0 ? ranks : 0);
    barrier("elapsed time gather");
    check(MPI_Gather(&elapsed, 1, MPI_DOUBLE, times.data(), 1, MPI_DOUBLE, 0,
                     MPI_COMM_WORLD), "elapsed time gather");
    return rank == 0 ? *std::max_element(times.begin(), times.end()) : 0.0;
}

} // namespace mpi

class MpiProgress {
public:
    MpiProgress(int points, int rank, int processes)
        : points_(points), rank_(rank), rounds_(points / processes + (points % processes != 0)),
          step_(std::max(1, rounds_ / 25 + (rounds_ % 25 != 0))), counts_(processes, 1), offsets_(processes),
          gathered_(rank == 0 ? processes : 0) {
        std::iota(offsets_.begin(), offsets_.end(), 0);
        mpi::stage(rank_, "checking progress communication before computation");
        sync(0, "initial progress checkpoint");
        print();
    }

    void update(int completed) {
        // Even when the last round is uneven, every rank enters the earlier checkpoints.
        if (completed < rounds_ && completed % step_ == 0) {
            sync(completed, "progress checkpoint");
            if (rank_ == 0 && MPI_Wtime() - last_print_ >= 10.0)
                print();
        }
    }

    void finish(int completed) {
        sync(completed, "final progress checkpoint");
        print();
    }

private:
    void sync(int local, const char* operation) {
        mpi::gather(&local, 1, MPI_INT, gathered_.data(), counts_.data(), offsets_.data(), operation);
        if (rank_ == 0)
            completed_ = std::accumulate(gathered_.begin(), gathered_.end(), 0);
        mpi::broadcast(&completed_, 1, MPI_INT, "progress count broadcast");
    }

    void print() {
        if (rank_ != 0)
            return;
        last_print_ = MPI_Wtime();
        const int tenths = points_ > 0 ? static_cast<int>(1000LL * completed_ / points_) : 1000;
        const int filled = tenths / 50;
        const double elapsed = last_print_ - started_;
        std::printf("[progress] [%.*s%.*s] %5.1f%% (%d/%d points) | elapsed %.0f s",
                    filled, "####################", 20 - filled, "--------------------",
                    tenths / 10.0, completed_, points_, elapsed);
        if (completed_ > 0)
            std::printf(" | ETA %.1f min", elapsed * (points_ - completed_) / completed_ / 60.0);
        std::putchar('\n');
        std::fflush(stdout);
    }

    const int points_;
    const int rank_;
    const int rounds_;
    const int step_;
    std::vector<int> counts_, offsets_, gathered_;
    int completed_ = 0;
    const double started_ = MPI_Wtime();
    double last_print_ = started_;
};

} // namespace Tesseroid
