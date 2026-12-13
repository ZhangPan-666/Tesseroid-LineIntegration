#pragma once

#include <mpi.h>
#include <chrono>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <dirent.h>
#include <fcntl.h>
#include <fstream>
#include <string>
#include <sys/mman.h>
#include <sys/prctl.h>
#include <sys/wait.h>
#include <unistd.h>

namespace cluster {
struct alignas(64) Slot {
    int points, scanned, columns, phase;
};

Slot* slot = nullptr;

#ifdef TLI_ENABLE_MPI
inline void scan() {
    static int completed = 0;
    if (slot) __atomic_store_n(&slot->scanned, ++completed, __ATOMIC_RELAXED);
}
#endif

inline void update(int completed) {
    if (slot) __atomic_store_n(&slot->points, completed, __ATOMIC_RELAXED);
}

inline int finalize() {
    if (slot) __atomic_store_n(&slot->phase, 1, __ATOMIC_RELEASE);
    const int rc = MPI_Finalize();
    if (slot) __atomic_store_n(&slot->phase, 2, __ATOMIC_RELEASE);
    return rc;
}

[[noreturn]] void sample(const Slot* slots, int count, int node) {
    // Drop inherited Slurm and PMI descriptors before the parent enters MPI.
    DIR* dir = opendir("/proc/self/fd");
    if (!dir) _exit(1);
    while (dirent* ent = readdir(dir)) {
        const int fd = std::atoi(ent->d_name);
        if (fd != dirfd(dir)) close(fd);
    }
    closedir(dir);
    const std::string file = "node." + std::to_string(node), tmp = "." + file;
    int previous = -1, in = -1, out = -1;
    for (int tick = 0;; ++tick) {
        int points = 0, scanned = 0, columns = 0, entered = 0, returned = 0;
        for (int i = 0; i < count; ++i) {
            const int phase = __atomic_load_n(&slots[i].phase, __ATOMIC_ACQUIRE);
            entered += phase >= 1;
            returned += phase == 2;
            points += __atomic_load_n(&slots[i].points, __ATOMIC_RELAXED);
            scanned += __atomic_load_n(&slots[i].scanned, __ATOMIC_RELAXED);
            columns += __atomic_load_n(&slots[i].columns, __ATOMIC_RELAXED);
        }
        if (entered != in || returned != out || tick % 20 == 0 || (points != previous && tick % 5 == 0)) {
            std::ofstream stream(tmp);
            stream << points << ' ' << scanned << ' ' << columns << ' ' << entered << ' ' << returned << '\n';
            stream.close();
            if (stream && !std::rename(tmp.c_str(), file.c_str())) {
                if (returned == count) _exit(0);
                previous = points;
                in = entered;
                out = returned;
            }
        }
        usleep(100000);
    }
}

class Session {
    pid_t child = -1;
    std::string path;
public:
    Session() {
        const char* key = std::getenv("TLI_PROGRESS_KEY");
        const char* local = std::getenv("SLURM_LOCALID");
        const char* task = std::getenv("SLURM_PROCID");
        const char* size = std::getenv("TLI_PPN");
        if (!key || !local || !task || !size) return;
        const int id = std::atoi(local), count = std::atoi(size);
        if (id < 0 || id >= count) return;
        const std::string name = "/tli." + std::to_string(getuid()) + "." + key;
        path = "/dev/shm" + name;
        const int flags = O_CREAT | O_RDWR | O_NOFOLLOW;
        int fd = open(path.c_str(), flags, 0600);
        if (fd < 0) {
            path = "/tmp" + name;
            fd = open(path.c_str(), flags, 0600);
        }
        if (fd < 0) return;
        const size_t bytes = count * sizeof(Slot);
        void* mem = posix_fallocate(fd, 0, bytes) ? MAP_FAILED :
                    mmap(nullptr, bytes, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
        close(fd);
        if (mem == MAP_FAILED) return;
        Slot* slots = static_cast<Slot*>(mem);
        slot = slots + id;
        if (id) {
            path.clear();
            return;
        }
        const pid_t parent = getpid();
        child = fork();
        if (child == 0) {
            if (prctl(PR_SET_PDEATHSIG, SIGKILL) || getppid() != parent) _exit(1);
            sample(slots, count, std::atoi(task) / count);
        }
    }

    ~Session() {
        if (slot && !path.empty()) unlink(path.c_str());
        if (child <= 0) return;
        for (int i = 0; i < 20; ++i) {
            if (waitpid(child, nullptr, WNOHANG) != 0) return;
            usleep(100000);
        }
        kill(child, SIGKILL);
    }
};

volatile std::sig_atomic_t closing = 0;

int watch(int nodes, int ranks, int total) {
    if (nodes < 1 || ranks < nodes || total < 1) return 2;
    if (prctl(PR_SET_PDEATHSIG, SIGKILL)) return 1;
    std::signal(SIGTERM, [](int) { closing = 1; alarm(3); });
    using namespace std::chrono;
    const auto start = steady_clock::now();
    int last = -1, heartbeat = -10;
    for (;;) {
        const bool closed = closing;
        int points = 0, scanned = 0, columns = 0, entered = 0, returned = 0, seen = 0;
        for (int node = 0; node < nodes; ++node) {
            std::ifstream file("node." + std::to_string(node));
            int p, s, n, a, b;
            if (!(file >> p >> s >> n >> a >> b)) continue;
            if (p < 0 || p > total - points || s < 0 || s > n || b < 0 || b > a || a > ranks / nodes) return 2;
            points += p;
            scanned += s;
            columns += n;
            entered += a;
            returned += b;
            ++seen;
        }
        const int elapsed = int(duration_cast<seconds>(steady_clock::now() - start).count());
        const int percent = int(100LL * points / total);
        while (last < percent) {
            std::printf("[global] %3d%% threshold | snapshot %d/%d points | %d/%d nodes | %d s\n",
                        ++last, points, total, seen, nodes, elapsed);
            heartbeat = elapsed;
        }
        if (elapsed - heartbeat >= 10 || returned == ranks || closed) {
            std::printf("[monitor] %d/%d points | %d/%d nodes | ", points, total, seen, nodes);
            if (columns) std::printf("source scan %.2f%% | ", 100. * scanned / columns);
            std::printf("Finalize in/out %d/%d | %d s\n", entered, returned, elapsed);
            heartbeat = elapsed;
        }
        std::fflush(stdout);
        if (returned == ranks || closed) return seen == nodes && points == total && returned == ranks ? 0 : 1;
        usleep(500000);
    }
}
}
