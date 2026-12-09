#include "_rtt4_schedule.h"
#include <chrono>
#include <cstring>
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
    const bool dynamic = argc == 2 && std::strcmp(argv[1], "dynamic") == 0;
    const bool staggered = argc == 2 && std::strcmp(argv[1], "staggered") == 0;
    if (argc > 2 || (argc == 2 && !dynamic && !staggered && std::strcmp(argv[1], "static")))
        Tesseroid::mpi::fail("communication check", "unknown schedule");
    for (int points : {3, dynamic ? 7201 : 241001}) {
        Tesseroid::rtt4::Schedule schedule;
        if (dynamic) schedule.layout = Tesseroid::rtt4::Layout::dynamic;
        if (staggered) schedule.layout = Tesseroid::rtt4::Layout::staggered;
        std::vector<int> ids;
        schedule.run(points, rank, ranks, [&](int p) {
            if (ids.empty())
                std::this_thread::sleep_for(std::chrono::milliseconds(5 * (rank % 13)));
            ids.push_back(p);
        }, points == 3 ? 1 : 601);
        std::vector<double> local(ids.size()), global(rank == 0 ? points : 0);
        for (int k = 0; k < 20; ++k) {
            for (std::size_t i = 0; i < ids.size(); ++i)
                local[i] = ids[i] * 20.0 + k;
            schedule.gather_component(local, global.data(), k+1);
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
