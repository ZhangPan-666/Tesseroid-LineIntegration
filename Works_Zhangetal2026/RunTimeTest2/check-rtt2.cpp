#include "_mpi_progress.h"
#include <chrono>
#include <thread>
#include <vector>

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    int rank = 0, ranks = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);
    const char* expected = std::getenv("SLURM_NTASKS");
    if (expected && std::atoi(expected) != ranks)
        Tesseroid::mpi::fail("communication check", "MPI world size differs from the Slurm allocation");
    if (rank == 0) {
        char version[MPI_MAX_LIBRARY_VERSION_STRING];
        int length = 0;
        Tesseroid::mpi::check(MPI_Get_library_version(version, &length), "MPI library version");
        std::printf("[MPI] %d ranks | %.*s\n", ranks, length, version);
        std::fflush(stdout);
    }
    for (int points : {3, 241001}) {
        std::vector<int> counts(ranks), offsets(ranks);
        for (int r = 0; r < ranks; ++r) {
            counts[r] = points / ranks + (r < points % ranks);
            if (r) offsets[r] = offsets[r - 1] + counts[r - 1];
        }
        Tesseroid::MpiProgress progress(points, rank, ranks);
        std::vector<double> local(counts[rank]), global(rank == 0 ? points : 0);
        for (int i = 0; i < counts[rank]; ++i) {
            if (i == counts[rank] / 2)
                std::this_thread::sleep_for(std::chrono::milliseconds(50 * (rank % 13)));
            progress.update(i + 1);
        }
        progress.finish(counts[rank]);
        for (int k = 0; k < 20; ++k) {
            for (int i = 0; i < counts[rank]; ++i)
                local[i] = (offsets[rank] + i) * 20.0 + k;
            Tesseroid::mpi::gather(local.data(), counts[rank], MPI_DOUBLE, global.data(),
                                   counts.data(), offsets.data(), "gravity result gather", k + 1, 20);
            if (rank == 0)
                for (int i = 0; i < points; ++i)
                    if (global[i] != i * 20.0 + k)
                        Tesseroid::mpi::fail("communication check", "incorrect gathered component");
        }
        const auto maximum = Tesseroid::mpi::maximum_elapsed(static_cast<double>(rank + 5), rank, ranks);
        if (rank == 0 && maximum != ranks + 4)
            Tesseroid::mpi::fail("communication check", "incorrect maximum elapsed time");
        if (rank == 0) {
            std::printf("Verified %d points, 20 components, %d ranks, maximum time\n", points, ranks);
            std::fflush(stdout);
        }
    }
    MPI_Finalize();
}
