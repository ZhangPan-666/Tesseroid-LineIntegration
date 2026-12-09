#include <mpi.h>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <limits>
#include <string>
#include <thread>
#include <vector>
#ifdef __linux__
#include <fcntl.h>
#include <sys/mman.h>
#include <unistd.h>
#endif

// Each rank updates one node-local record; inspecting a stalled call needs no MPI.
namespace trace {
int rank = -1, pass = 0, field = 0, point = 0;
const char* phase = "startup";
char host[128] = "unknown";
const int width = 384;
char* page = nullptr;
FILE* file = nullptr;
unsigned long sequence = 0;

void open_file(const char* dir, int id) {
    if (id < 0 || file || page) return;
    rank = id;
#ifdef __linux__
    gethostname(host, sizeof(host)-1);
#else
    if (std::getenv("COMPUTERNAME")) std::snprintf(host, sizeof(host), "%s", std::getenv("COMPUTERNAME"));
#endif
    const std::string path = std::string(dir) + "/" + std::to_string(id) + ".state";
#ifdef __linux__
    int fd = ::open(path.c_str(), O_CREAT | O_TRUNC | O_RDWR, 0600);
    if (fd < 0 || ftruncate(fd, width) != 0) { std::perror("RTT5 trace"); std::exit(5); }
    void* p = mmap(nullptr, width, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
    close(fd);
    if (p == MAP_FAILED) { std::perror("RTT5 mmap"); std::exit(5); }
    page = static_cast<char*>(p);
#else
    file = std::fopen(path.c_str(), "w+b");
    if (!file) { std::perror("RTT5 trace"); std::exit(5); }
#endif
}

void note(const char* state, const char* call, int peer = -1) {
    if (!page && !file) return;
    char row[width];
    int n = std::snprintf(row, sizeof(row), "%d\t%s\t%d\t%d\t%s\t%s\t%s\t%d\t%d\t%lu",
                          rank, host, pass, field, phase, state, call, peer, point, ++sequence);
    if (n < 0 || n >= width-1) std::abort();
    std::memset(row+n, ' ', width-1-n);
    row[width-1] = '\n';
    if (page) std::memcpy(page, row, width);
    else {
        std::rewind(file);
        if (std::fwrite(row, 1, width, file) != width || std::fflush(file)) std::abort();
    }
}

template<class F> int invoke(const char* call, int peer, F action) {
    note("ENTER", call, peer);
    const int rc = action();
    note(rc == MPI_SUCCESS ? "RETURN" : "ERROR", call, peer);
    return rc;
}
}

// The profiling entry points execute the same MPI operations as the RTT4 header.
#define RTT5_CALL(fn, peer, ...) trace::invoke("MPI_" #fn, peer, [&] { return PMPI_##fn(__VA_ARGS__); })
#define MPI_Barrier(...) RTT5_CALL(Barrier,-1,__VA_ARGS__)
#define MPI_Gatherv(...) RTT5_CALL(Gatherv,0,__VA_ARGS__)
#define MPI_Gather(...) RTT5_CALL(Gather,0,__VA_ARGS__)
#define MPI_Test(...) RTT5_CALL(Test,0,__VA_ARGS__)
#define MPI_Wait(...) RTT5_CALL(Wait,0,__VA_ARGS__)
#define MPI_Isend(b,n,t,p,...) RTT5_CALL(Isend,p,b,n,t,p,__VA_ARGS__)
#define MPI_Send(b,n,t,p,...) RTT5_CALL(Send,p,b,n,t,p,__VA_ARGS__)
#define MPI_Recv(b,n,t,p,...) RTT5_CALL(Recv,p,b,n,t,p,__VA_ARGS__)
#define MPI_Iprobe(p,...) RTT5_CALL(Iprobe,p,p,__VA_ARGS__)
#define MPI_Comm_rank(...) RTT5_CALL(Comm_rank,-1,__VA_ARGS__)
#define MPI_Comm_size(...) RTT5_CALL(Comm_size,-1,__VA_ARGS__)
#define MPI_Comm_set_errhandler(...) RTT5_CALL(Comm_set_errhandler,-1,__VA_ARGS__)
#define MPI_Get_library_version(...) RTT5_CALL(Get_library_version,-1,__VA_ARGS__)
#include "_mpi_progress.h"

using Tesseroid::mpi::check;
using Tesseroid::mpi::fail;
using Tesseroid::mpi::stage;

void progress(int points, int ranks, int count, bool active) {
    trace::phase = "progress";
    trace::note("BEGIN", active ? "progress-on" : "progress-off");
    if (active) {
        Tesseroid::MpiProgress p(points, trace::rank, ranks);
        for (int i = 0; i < count; ++i) {
            if (i == count/2) std::this_thread::sleep_for(std::chrono::milliseconds(50*(trace::rank%13)));
            trace::point = i+1;
            p.update(i+1);
        }
        trace::phase = "progress.finish";
        p.finish(count);
    } else if (count) {
        std::this_thread::sleep_for(std::chrono::milliseconds(50*(trace::rank%13)));
        trace::point = count;
    }
    trace::note("DONE", active ? "progress-finish" : "progress-off");
}

void point_to_point(const double* local, int count, double* output, const std::vector<int>& counts,
                    const std::vector<int>& offsets, int tag) {
    if (trace::rank == 0) {
        if (count) std::copy(local, local+count, output);
        for (int p = 1; p < static_cast<int>(counts.size()); ++p) {
            if (counts[p]) check(MPI_Recv(output+offsets[p], counts[p], MPI_DOUBLE, p, tag,
                                           MPI_COMM_WORLD, MPI_STATUS_IGNORE), "result receive");
        }
    } else if (count) {
        check(MPI_Send(local, count, MPI_DOUBLE, 0, tag, MPI_COMM_WORLD), "result send");
    }
}

void trial(int points, int ranks, bool active, const std::string& method,
           int fixed, int fields, bool warmup) {
    const int rank = trace::rank;
    trace::field = 0;
    trace::point = 0;
    std::vector<int> counts(ranks), offsets(ranks);
    for (int p = 0; p < ranks; ++p) {
        counts[p] = fixed > 0 ? fixed : points/ranks + (p < points%ranks);
        if (p) offsets[p] = offsets[p-1] + counts[p-1];
    }
    const int total = offsets.back()+counts.back(), count = counts[rank];
    const int largest = counts[0];
    const int work = points/ranks + (rank < points%ranks);
    if (rank == 0) {
        std::printf("[test] pass=%d progress_points=%d total_values=%d max_bytes_per_rank=%d fields=%d\n",
                    trace::pass, points, total, largest*8, fields);
        std::fflush(stdout);
    }
    std::vector<double> local(std::max(1, count)), output(rank==0 ? total : 0);
    progress(points, ranks, work, active);
    if (method == "progress-only") return;
    trace::phase = "results";
    if (method == "barrier-only") {
        stage(rank, "entering standalone MPI_Barrier");
        check(MPI_Barrier(MPI_COMM_WORLD), "standalone barrier");
        return;
    }
    std::vector<double> padded, packed;
    if (method == "padded") {
        padded.resize(largest);
        if (rank == 0) packed.resize(static_cast<std::size_t>(largest)*ranks);
    }
    for (int k = 1; k <= fields; ++k) {
        trace::field = k;
        for (int i = 0; i < count; ++i) local[i] = (offsets[rank]+i)*32.0+k;
        if (method == "aligned") {
            Tesseroid::mpi::gather(local.data(), count, MPI_DOUBLE, output.data(), counts.data(), offsets.data(),
                                   "gravity result gather", k, fields);
        } else if (method == "direct") {
            check(MPI_Gatherv(local.data(), count, MPI_DOUBLE, output.data(), counts.data(), offsets.data(),
                              MPI_DOUBLE, 0, MPI_COMM_WORLD), "direct Gatherv");
        } else if (method == "chunk32") {
            std::vector<int> sizes(ranks), starts(ranks);
            for (int first = 0; first < largest; first += 32) {
                for (int p = 0; p < ranks; ++p) {
                    sizes[p] = std::min(32, std::max(0, counts[p]-first));
                    starts[p] = offsets[p] + std::min(first, counts[p]);
                }
                check(MPI_Gatherv(local.data()+(sizes[rank] ? first : 0), sizes[rank], MPI_DOUBLE, output.data(),
                                  sizes.data(), starts.data(), MPI_DOUBLE, 0, MPI_COMM_WORLD), "chunked Gatherv");
            }
        } else if (method == "padded") {
            std::copy_n(local.data(), count, padded.data());
            check(MPI_Gather(padded.data(), largest, MPI_DOUBLE, packed.data(), largest, MPI_DOUBLE, 0,
                             MPI_COMM_WORLD), "fixed-count gather");
            if (!rank) for (int p = 0; p < ranks; ++p)
                std::copy_n(packed.data()+static_cast<std::size_t>(p)*largest, counts[p], output.data()+offsets[p]);
        } else {
            point_to_point(local.data(), count, output.data(), counts, offsets, 18001);
        }
        if (!rank) for (int i = 0; i < total; ++i)
            if (output[i] != i*32.0+k) fail("verification", "wrong field value or global position");
    }
    trace::phase = "timing";
    const double t = rank+5.;
    double maximum = 0;
    if (method == "aligned") maximum = Tesseroid::mpi::maximum_elapsed(t, rank, ranks);
    else {
        std::vector<double> times(rank==0 ? ranks : 0);
        if (method == "p2p") {
            for (int p = 0; p < ranks; ++p) { counts[p] = 1; offsets[p] = p; }
            point_to_point(&t, 1, times.data(), counts, offsets, 18002);
        } else check(MPI_Gather(&t, 1, MPI_DOUBLE, times.data(), 1, MPI_DOUBLE, 0, MPI_COMM_WORLD), "timing gather");
        if (!rank) maximum = *std::max_element(times.begin(), times.end());
    }
    if (!rank && maximum != ranks+4.) fail("verification", "wrong maximum");
    stage(rank, warmup ? "three-point warmup verified" : "data and timing verified");
}

// One rank per node under Slurm. The round-robin schedule covers each unordered pair once.
void links(const char* dir, int ranks) {
    const int rank = trace::rank, n = ranks + ranks%2;
    const std::string path = std::string(dir)+"/"+std::to_string(rank)+".links";
    FILE* log = std::fopen(path.c_str(),"w");
    if (!log) fail("opening link trace", path.c_str());
    std::vector<int> ring(n);
    for (int p=0; p<n; ++p) ring[p]=p;
    std::vector<double> send(4096), recv(4096);
    for (int i=0; i<4096; ++i) send[i] = rank*8192.0+i;
    for (int round=0; round<n-1; ++round) {
        trace::field = round+1;
        int pos = static_cast<int>(std::find(ring.begin(),ring.end(),rank)-ring.begin());
        int peer = ring[n-1-pos];
        if (peer < ranks) for (int length : {1,134,4096}) {
            trace::point = length;
            double before = MPI_Wtime();
            check(RTT5_CALL(Sendrecv,peer,send.data(),length,MPI_DOUBLE,peer,18003,recv.data(),length,
                            MPI_DOUBLE,peer,18003,MPI_COMM_WORLD,MPI_STATUS_IGNORE), "pair Sendrecv");
            for (int i=0; i<length; ++i)
                if (recv[i] != peer*8192.0+i) fail("pair verification","incorrect peer data");
            std::fprintf(log,"%d\t%s\t%d\t%d\t%d\t%.6f\n",rank,trace::host,peer,round+1,length*8,MPI_Wtime()-before);
            std::fflush(log);
        }
        std::rotate(ring.begin()+1,ring.end()-1,ring.end());
    }
    std::fclose(log);
}

int main(int argc, char** argv) {
    if (argc != 7) { std::fprintf(stderr,"usage: rtt5 TRACE_DIR RANKS METHOD PROGRESS VALUES FIELDS\n"); return 2; }
    for (const char* key : {"SLURM_PROCID","OMPI_COMM_WORLD_RANK","PMI_RANK","PMI_ID"}) {
        if (std::getenv(key)) { trace::open_file(argv[1], std::atoi(std::getenv(key))); break; }
    }
    trace::note("ENTER","MPI_Init");
    if (MPI_Init(&argc,&argv) != MPI_SUCCESS) return 3;
    trace::note("RETURN","MPI_Init");
    int rank = 0, ranks = 1;
    MPI_Comm_rank(MPI_COMM_WORLD,&rank);
    MPI_Comm_size(MPI_COMM_WORLD,&ranks);
    trace::open_file(argv[1],rank);
    if (trace::rank!=rank || std::atoi(argv[2])!=ranks) fail("rank mapping","launcher and MPI world disagree");
    check(MPI_Comm_set_errhandler(MPI_COMM_WORLD,MPI_ERRORS_RETURN),"MPI error handler");
    const std::string method=argv[3], setting=argv[4];
    const int fixed=std::atoi(argv[5]), fields=std::atoi(argv[6]);
    if ((method!="aligned" && method!="direct" && method!="chunk32" && method!="padded" && method!="p2p" &&
         method!="barrier-only" && method!="progress-only" && method!="links" && method!="replay") || (setting!="on" && setting!="off") || fixed<0 ||
         fixed>4096 || fields<1 || fields>20 || static_cast<long long>(ranks)*fixed>16000000)
        fail("arguments","invalid method or size");
    if (!rank) {
        char version[MPI_MAX_LIBRARY_VERSION_STRING]; int len=0;
        check(MPI_Get_library_version(version,&len),"MPI library version");
        std::printf("[MPI] ranks=%d method=%s progress=%s fixed=%d fields=%d | %.*s\n",
                    ranks,method.c_str(),setting.c_str(),fixed,fields,len,version);
        std::fflush(stdout);
    }
    if (method=="links") {
        trace::phase="links";
        links(argv[1],ranks);
    } else {
        if (method=="replay") {
            trace::pass=1;
            trial(3,ranks,setting=="on","aligned",0,20,true);
        }
        trace::pass=2;
        trial(241001,ranks,setting=="on",method=="replay" ? "aligned" : method,fixed,fields,false);
    }
    trace::phase="shutdown";
    trace::note("ENTER","MPI_Finalize");
    if (MPI_Finalize()!=MPI_SUCCESS) return 4;
    trace::note("DONE","MPI_Finalize");
    if (!rank) { std::printf("RTT5_VERIFIED ranks=%d\n",ranks); std::fflush(stdout); }
    return 0;
}
