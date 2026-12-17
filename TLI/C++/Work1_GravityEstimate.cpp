#include "_TLI_forward_file.h"

int main(int argc, char** argv) {
    return Tesseroid::forward_file::run<20>(argc, argv, Tesseroid::work_detail::Execution::Serial);
}
