#pragma once

#include <chrono>
#include <cstdint>
#include <vector>
#ifdef TLI_ENABLE_MPI
#include "_rtt4_schedule.h"
#include <limits>
#include <type_traits>
#endif

namespace Tesseroid {
namespace rtt4 {

using Clock = std::chrono::steady_clock;
inline double seconds(Clock::time_point start, Clock::time_point end) {
    return std::chrono::duration<double>(end - start).count();
}

struct Point {
    double near_s, center_s, far_s;
    std::int64_t center_evals, center_calls, center_unconverged;
    std::int64_t far_batches, far_rectangles, far_cap_hits;
};
inline thread_local Point current_point{};

#ifdef TLI_ENABLE_MPI
struct Rank {
    char host[MPI_MAX_PROCESSOR_NAME + 1];
    double setup_s, broadcast_s, loop_s, first_wait_s, program_s, work_s, request_s, release_s, dispatcher_s;
};

struct Run {
    Rank rank{};
    Schedule schedule;
    std::vector<Point> points;
    Clock::time_point start;
};

// Each rank sends homogeneous records only after the benchmark clock has stopped.
inline void write_profile(Run& run, int rank, int ranks, int n,
                          const double* lon, const double* lat, const double* radius) {
    static_assert(std::is_pod<Point>::value && std::is_pod<Rank>::value,
                  "MPI_BYTE records must be plain data");
    if (static_cast<std::size_t>(n) > std::numeric_limits<int>::max() / sizeof(Point))
        mpi::fail("diagnostics", "point records exceed MPI displacement range");
    int host_length = 0;
    mpi::check(MPI_Get_processor_name(run.rank.host, &host_length), "diagnostic host name");
    run.rank.host[host_length] = '\0';
    std::vector<Rank> all_ranks(rank == 0 ? ranks : 0);
    mpi::stage(rank, "collecting diagnostic rank records | entering MPI_Gather");
    mpi::check(MPI_Gather(&run.rank, sizeof(Rank), MPI_BYTE, all_ranks.data(), sizeof(Rank),
                          MPI_BYTE, 0, MPI_COMM_WORLD), "collect rank diagnostics");
    std::vector<int> counts(ranks), offsets(ranks);
    int pos = 0;
    for (int r = 0; r < ranks; ++r) {
        offsets[r] = pos;
        counts[r] = static_cast<int>(run.schedule.counts[r] * sizeof(Point));
        pos += counts[r];
    }
    if (counts[rank] != static_cast<int>(run.points.size() * sizeof(Point)))
        mpi::fail("diagnostics", "local point count differs from the partition");
    std::vector<Point> all_points(rank == 0 ? n : 0);
    mpi::gather(run.points.data(), counts[rank], MPI_BYTE, all_points.data(),
                counts.data(), offsets.data(), "collect point diagnostics");
    if (rank != 0) return;
    mpi::stage(rank, "writing point and rank diagnostics");
    FILE* rf = std::fopen("Ranks.tsv", "w");
    FILE* pf = std::fopen("Points.tsv", "w");
    if (!rf || !pf) mpi::fail("diagnostics", "cannot open profile output");
    std::fprintf(rf, "rank\thost\tfirst_point\tpoints\tsetup_s\tbroadcast_s\tloop_s\tready_s\tfirst_barrier_s\tcollect_cleanup_s\tprogram_s\tpoint_work_s\trequest_s\tend_queue_s\tdispatcher_s\n");
    std::fprintf(pf, "point\trank\tlon_deg\tlat_deg\tradius_km\tnear_s\tcenter_s\tfar_s\tcenter_evals\tcenter_calls\tcenter_unconverged\tfar_batches\tfar_rectangles\tfar_cap_hits\n");
    std::vector<int> owner(n, -1), position(n);
    for (int r = 0; r < ranks; ++r) {
        const Rank& row = all_ranks[r];
        const int first = offsets[r] / sizeof(Point), count = counts[r] / sizeof(Point);
        for (int j = first; j < first+count; ++j) {
            const int id = run.schedule.order.empty() ? j : run.schedule.order[j];
            if (id < 0 || id >= n || owner[id] != -1) mpi::fail("diagnostics", "duplicate or invalid point");
            owner[id] = r;
            position[id] = j;
        }
        const int first_id = count == 0 ? -1 : (run.schedule.order.empty() ? first : run.schedule.order[first]);
        const double ready = row.setup_s + row.loop_s;
        std::fprintf(rf, "%d\t%s\t%d\t%d\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\t%.12g\n",
                     r, row.host, first_id, count, row.setup_s, row.broadcast_s, row.loop_s, ready,
                     row.first_wait_s, row.program_s - ready, row.program_s, row.work_s, row.request_s,
                     row.release_s, row.dispatcher_s);
    }
    for (int i = 0; i < n; ++i) {
        if (owner[i] < 0) mpi::fail("diagnostics", "missing point");
        const Point& v = all_points[position[i]];
        std::fprintf(pf, "%d\t%d\t%.17g\t%.17g\t%.17g\t%.12g\t%.12g\t%.12g\t%lld\t%lld\t%lld\t%lld\t%lld\t%lld\n",
                     i, owner[i], lon[i], lat[i], radius[i], v.near_s, v.center_s, v.far_s,
                     static_cast<long long>(v.center_evals), static_cast<long long>(v.center_calls),
                     static_cast<long long>(v.center_unconverged), static_cast<long long>(v.far_batches),
                     static_cast<long long>(v.far_rectangles), static_cast<long long>(v.far_cap_hits));
    }
    if (std::ferror(rf) || std::ferror(pf) || std::fclose(rf) || std::fclose(pf))
        mpi::fail("diagnostics", "failed to write profile output");
}
#endif
}
}
