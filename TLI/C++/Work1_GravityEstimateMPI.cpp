#define TLI_ENABLE_MPI
#include "_TLI_forward_file.h"

int main(int argc, char** argv) {
    if (MPI_Init(&argc, &argv) != MPI_SUCCESS) return EXIT_FAILURE;
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    const int status = Tesseroid::forward_file::run<20>(argc, argv, Tesseroid::work_detail::Execution::MPI, rank);
    return MPI_Finalize() == MPI_SUCCESS ? status : EXIT_FAILURE;
}
