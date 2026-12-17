#include "_TLI_forward_file.h"

int main(int argc, char** argv) {
    return Tesseroid::forward_file::run<10>(argc, argv, Tesseroid::work_detail::Execution::OpenMP);
}
