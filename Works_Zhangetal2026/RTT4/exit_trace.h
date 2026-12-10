#pragma once
#include <mpi.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <unistd.h>
#include <sys/time.h>

// Only the diagnostic builds include this header. Flush each record before entering MPI.
namespace rtt4_trace {
inline void note(const char* event, const char* detail, int value = 0) {
    static FILE* file = std::getenv("RTT4_RECORD") ? std::fopen(std::getenv("RTT4_RECORD"), "a") : nullptr;
    if (!file) { std::perror("RTT4_RECORD"); std::exit(75); }
    timeval now;
    gettimeofday(&now, nullptr);
    if (std::fprintf(file, "%ld.%06ld\t%s\t%s\t%d\n", long(now.tv_sec), long(now.tv_usec),
                     event, detail, value) < 0 || std::fflush(file)) std::exit(75);
}

inline int init(int* argc, char*** argv) {
    note("enter", "MPI_Init");
    const int rc = MPI_Init(argc, argv);
    note("return", "MPI_Init", rc);
    if (rc != MPI_SUCCESS) return rc;
    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);
    if (rank != std::atoi(std::getenv("RTT4_RANK")) || size != std::atoi(std::getenv("RTT4_SIZE"))) {
        std::fprintf(stderr, "rank mapping mismatch: actual rank=%d size=%d expected %s/%s\n", rank, size,
                     std::getenv("RTT4_RANK"), std::getenv("RTT4_SIZE"));
        MPI_Abort(MPI_COMM_WORLD, 76);
        std::abort();
    }
    FILE* info = std::fopen("/proc/self/status", "r");
    char line[1024];
    if (info) {
        while (std::fgets(line, sizeof(line), info)) if (std::strncmp(line, "Cpus_allowed_list:", 18) == 0) {
            char* mask = line + 18 + std::strspn(line+18, " \t");
            mask[std::strcspn(mask, "\r\n")] = 0;
            note("affinity", mask, rank);
        }
        std::fclose(info);
    }
    if (!rank) {
        char version[MPI_MAX_LIBRARY_VERSION_STRING];
        int n = 0;
        if (MPI_Get_library_version(version, &n) == MPI_SUCCESS) {
            for (int i = 0; i < n; ++i) if (version[i] == '\n' || version[i] == '\r') version[i] = ' ';
            std::printf("[runtime] %.*s\n", n, version);
        }
        FILE* maps = std::fopen("/proc/self/maps", "r");
        if (maps) {
            while (std::fgets(line, sizeof(line), maps))
                if (std::strstr(line, "r-xp") && (std::strstr(line, "libmpi") || std::strstr(line, "libpmi") ||
                    std::strstr(line, "libfabric") || std::strstr(line, "libpsm") || std::strstr(line, "libverbs")))
                    std::printf("[mapped] %s", line);
            std::fclose(maps);
        }
        std::fflush(stdout);
    }
    return rc;
}

template<class F> int call(const char* name, F operation) {
    note("enter", name);
    const int rc = operation();
    note("return", name, rc);
    return rc;
}
}
#define MPI_Init(a,b) rtt4_trace::init(a,b)
#ifndef RTT4_EXIT_ONLY
#define RTT4_CALL(fn,...) rtt4_trace::call(#fn,[&] { return P##fn(__VA_ARGS__); })
#define MPI_Barrier(...) RTT4_CALL(MPI_Barrier,__VA_ARGS__)
#define MPI_Gather(...) RTT4_CALL(MPI_Gather,__VA_ARGS__)
#define MPI_Gatherv(...) RTT4_CALL(MPI_Gatherv,__VA_ARGS__)
#define MPI_Bcast(...) RTT4_CALL(MPI_Bcast,__VA_ARGS__)
#endif
#define MPI_Finalize() rtt4_trace::call("MPI_Finalize", [] { return PMPI_Finalize(); })
