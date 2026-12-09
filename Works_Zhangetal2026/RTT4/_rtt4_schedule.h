#pragma once

#include "_mpi_progress.h"

namespace Tesseroid {
namespace rtt4 {

enum class Layout { contiguous, staggered, dynamic };

struct Schedule {
    Layout layout = Layout::contiguous;
    std::vector<int> counts, offsets, order;
    std::vector<double> packed;
    double request_s = 0, release_s = 0, dispatcher_s = 0;

    template<class Compute>
    void run(int n, int rank, int ranks, Compute compute, int latitude_rows = 1) {
        counts.resize(ranks);
        offsets.resize(ranks);
        if (layout != Layout::dynamic || ranks == 1) {
            for (int r = 0; r < ranks; ++r) {
                counts[r] = n / ranks + (r < n % ranks);
                if (r) offsets[r] = offsets[r-1] + counts[r-1];
            }
            const int rounds = counts.front();
            auto point_id = [&](int worker, int round) {
                if (layout != Layout::staggered) return offsets[worker] + round;
                const int start = round * ranks;
                const int width = std::min(ranks, n - start);
                // Rotate each round to sample a different part of each longitude column.
                const auto phase = static_cast<long long>(round) * latitude_rows / rounds;
                const auto shift = (phase + latitude_rows - start % latitude_rows) % latitude_rows;
                return start + static_cast<int>((worker + shift) % width);
            };
            if (rank == 0 && layout == Layout::staggered) {
                order.resize(n);
                for (int r = 0; r < ranks; ++r)
                    for (int i = 0; i < counts[r]; ++i) order[offsets[r] + i] = point_id(r, i);
                packed.resize(n);
            }
            RankZeroProgress progress(rank, counts[rank], layout == Layout::dynamic);
            for (int i = 0; i < counts[rank]; ++i) {
                compute(point_id(rank, i));
                progress.update(i+1);
            }
            return;
        }

        constexpr int completed_tag = 710, assignment_tag = 711;
        if (rank == 0) {
            const double start = MPI_Wtime();
            std::vector<std::vector<int>> by_rank(ranks);
            std::vector<int> active(ranks, -1);
            int next = std::min(n, ranks-1);
            for (int r = 1; r <= next; ++r) active[r] = r-1;
            RankZeroProgress progress(0, n, true);
            for (int done = 0; done < n; ++done) {
                int id = -1;
                MPI_Status status;
                mpi::check(MPI_Recv(&id, 1, MPI_INT, MPI_ANY_SOURCE, completed_tag,
                                    MPI_COMM_WORLD, &status), "receive completed point");
                const int worker = status.MPI_SOURCE;
                if (id < 0 || worker == 0 || active[worker] != id)
                    mpi::fail("point dispatch", "unexpected completion");
                by_rank[worker].push_back(id);
                active[worker] = -1;
                if (next < n) {
                    active[worker] = next++;
                    mpi::check(MPI_Send(&active[worker], 1, MPI_INT, worker, assignment_tag,
                                        MPI_COMM_WORLD), "assign next point");
                }
                progress.update(done+1);
            }
            // All completion messages have been received before workers enter collection.
            const int stop = -1;
            for (int r = 1; r < ranks; ++r)
                mpi::check(MPI_Send(&stop, 1, MPI_INT, r, assignment_tag, MPI_COMM_WORLD), "release worker");
            dispatcher_s = MPI_Wtime() - start;
            order.reserve(n);
            for (int r = 0; r < ranks; ++r) {
                offsets[r] = static_cast<int>(order.size());
                counts[r] = static_cast<int>(by_rank[r].size());
                order.insert(order.end(), by_rank[r].begin(), by_rank[r].end());
            }
            packed.resize(n);
        } else {
            int id = rank-1;
            bool has_work = id < n;
            for (;;) {
                if (has_work) compute(id);
                const double start = MPI_Wtime();
                if (has_work) {
                    ++counts[rank];
                    mpi::check(MPI_Send(&id, 1, MPI_INT, 0, completed_tag, MPI_COMM_WORLD), "report completed point");
                }
                mpi::check(MPI_Recv(&id, 1, MPI_INT, 0, assignment_tag, MPI_COMM_WORLD,
                                    MPI_STATUS_IGNORE), "receive next point");
                const double elapsed = MPI_Wtime() - start;
                if (id == -1) { release_s = elapsed; break; }
                if (id < 0 || id >= n) mpi::fail("point dispatch", "invalid assignment");
                request_s += elapsed;
                has_work = true;
            }
        }
    }

    void gather_component(const std::vector<double>& local, double* output, int field,
                          double* first_wait = nullptr) {
        mpi::gather(local.data(), static_cast<int>(local.size()), MPI_DOUBLE,
                    order.empty() ? output : packed.data(), counts.data(), offsets.data(),
                    "gravity result gather", field, 20, first_wait);
        for (std::size_t j = 0; j < order.size(); ++j) output[order[j]] = packed[j];
    }
};
}
}
