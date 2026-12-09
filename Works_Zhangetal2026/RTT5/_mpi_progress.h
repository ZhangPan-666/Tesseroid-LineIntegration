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

} // namespace mpi

class MpiProgress {
public:
    MpiProgress(int points, int rank, int processes)
        : points_(points), rank_(rank), next_percent_(points == 0 ? 100 : 0) {
        const int rounds = points / processes + (points % processes != 0);
        step_ = std::max(1, rounds / 100 + (rounds % 100 != 0));
        if (rank_ == 0) record(0);
    }

    void update(int local) {
        if (rank_ == 0) {
            record(local - reported_);
            reported_ = local;
            int ready = 0;
            do {
                mpi::check(MPI_Iprobe(MPI_ANY_SOURCE, tag_, MPI_COMM_WORLD, &ready, MPI_STATUS_IGNORE),
                           "poll progress");
                if (ready) receive();
            } while (ready);
        } else if (local % step_ == 0) {
            int ready = 0;
            mpi::check(MPI_Test(&pending_, &ready, MPI_STATUS_IGNORE), "test progress send");
            if (ready) {
                delta_ = local - reported_;
                reported_ = local;
                mpi::check(MPI_Isend(&delta_, 1, MPI_INT, 0, tag_, MPI_COMM_WORLD, &pending_),
                           "send progress");
            }
        }
    }

    void finish(int local) {
        if (rank_ == 0) {
            record(local - reported_);
            while (total_ < points_)
                receive();
        } else {
            mpi::check(MPI_Wait(&pending_, MPI_STATUS_IGNORE), "finish progress send");
            const int remaining = local - reported_;
            if (remaining > 0) {
                mpi::check(MPI_Send(&remaining, 1, MPI_INT, 0, tag_, MPI_COMM_WORLD),
                           "send final progress");
            }
        }
    }

private:
    void receive() {
        int delta = 0;
        mpi::check(MPI_Recv(&delta, 1, MPI_INT, MPI_ANY_SOURCE, tag_, MPI_COMM_WORLD, MPI_STATUS_IGNORE),
                   "receive progress");
        record(delta);
    }

    void record(int delta) {
        total_ += delta;
        const int reached = points_ > 0 ? static_cast<int>(100LL * total_ / points_) : 100;
        while (next_percent_ <= reached) {
            const int filled = next_percent_ / 5;
            const double elapsed = MPI_Wtime() - started_;
            std::printf("[progress] [%.*s%.*s] %3d.0%% (%d/%d points) | elapsed %.0f s",
                        filled, "####################", 20 - filled, "--------------------",
                        next_percent_, total_, points_, elapsed);
            if (total_ > 0)
                std::printf(" | ETA %.1f min", elapsed * (points_ - total_) / total_ / 60.0);
            std::putchar('\n');
            std::fflush(stdout);
            ++next_percent_;
        }
    }

    static constexpr int tag_ = 17025;
    const int points_, rank_;
    int next_percent_;
    int step_ = 1;
    int reported_ = 0, total_ = 0;
    int delta_ = 0; // Owned by the outstanding send until MPI_Test or MPI_Wait completes.
    MPI_Request pending_ = MPI_REQUEST_NULL;
    const double started_ = MPI_Wtime();
};


} // namespace Tesseroid
