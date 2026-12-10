#include "_mpi_progress.h"
#include <cstring>
#include <thread>

namespace Tesseroid {
// The point-to-point protocol used in RTT5 job 11803.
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
}

int main(int argc, char** argv) {
    if (argc != 2 || (std::strcmp(argv[1], "on") && std::strcmp(argv[1], "off"))) return 2;
    if (MPI_Init(&argc, &argv) != MPI_SUCCESS) return 3;
    int rank, ranks;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);
    const int points = 241001, count = points/ranks + (rank < points%ranks);
    const auto skew = std::chrono::milliseconds(50*(rank%13));
    rtt4_trace::note("phase", "progress-loop");
    if (std::strcmp(argv[1], "on") == 0) {
        Tesseroid::MpiProgress progress(points, rank, ranks);
        for (int i = 0; i < count; ++i) {
            if (i == count/2) std::this_thread::sleep_for(skew);
            progress.update(i+1);
        }
        rtt4_trace::note("phase", "progress-finish");
        progress.finish(count);
    } else if (count) std::this_thread::sleep_for(skew);
    return MPI_Finalize() == MPI_SUCCESS ? 0 : 4;
}
