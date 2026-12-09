#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
void check_csv(std::ifstream& output, std::int32_t points) {
    constexpr char header[] =
        "point_index,longitude_deg,latitude_deg,observation_height_m,radius_m,inside_angular_bounds,"
        "distance_to_nearest_angular_boundary_deg,V_mean_s,Vx_mean_s,Vy_mean_s,Vz_mean_s,Vxx_mean_s,"
        "Vxy_mean_s,Vyy_mean_s,Vzx_mean_s,Vzy_mean_s,Vzz_mean_s,Vxxx_mean_s,Vxxy_mean_s,Vxxz_mean_s,"
        "Vxyz_mean_s,Vyyx_mean_s,Vyyy_mean_s,Vyyz_mean_s,Vzzx_mean_s,Vzzy_mean_s,Vzzz_mean_s,"
        "all_components_mean_s,checksum";
    std::string line;
    if (!std::getline(output, line) || line != header)
        throw std::runtime_error("Unexpected Test 12 output columns");
    for (std::int32_t row = 0; row < points; ++row) {
        if (!std::getline(output, line))
            throw std::runtime_error("Missing Test 12 row " + std::to_string(row));
        const char* field = line.c_str();
        for (int column = 0; column < 29; ++column) {
            char* next;
            const double value = std::strtod(field, &next);
            const char separator = column == 28 ? '\0' : ',';
            if (next == field || *next != separator || !std::isfinite(value) ||
                (column == 0 && value != row) || (column >= 7 && column <= 27 && value < 0))
                throw std::runtime_error("Invalid Test 12 value in row " + std::to_string(row));
            field = next + 1;
        }
    }
    if (std::getline(output, line) || output.bad())
        throw std::runtime_error("Unexpected data after the last Test 12 row");
}

void check_work(std::ifstream& output, const std::string& mode, std::int32_t points, const char* input) {
    std::int32_t count;
    if (!output.read(reinterpret_cast<char*>(&count), sizeof(count)) || count != points)
        throw std::runtime_error("Unexpected Work observation count");

    std::ifstream model(input, std::ios::binary);
    const std::streamsize bytes = static_cast<std::streamsize>(points) * 8;
    if (!model.seekg(-3 * static_cast<std::streamoff>(bytes), std::ios::end))
        throw std::runtime_error("Cannot read the input observation coordinates");
    std::vector<double> values(points), coordinates(points);
    for (int axis = 0; axis < 3; ++axis) {
        if (!output.read(reinterpret_cast<char*>(values.data()), bytes) ||
            !model.read(reinterpret_cast<char*>(coordinates.data()), bytes) ||
            std::memcmp(values.data(), coordinates.data(), bytes) != 0)
            throw std::runtime_error("Work coordinates do not match the input");
    }
    const int columns = mode == "all10" || mode == "vector" ? 10 : 20;
    for (int column = 0; column < columns; ++column) {
        if (!output.read(reinterpret_cast<char*>(values.data()), bytes))
            throw std::runtime_error("Missing Work component " + std::to_string(column + 1));
        const bool absent = (mode == "vz" && column != 3) || (mode == "vector" && (column < 1 || column > 3));
        for (double value : values)
            if (!(absent ? std::isnan(value) : std::isfinite(value)))
                throw std::runtime_error("Invalid Work component " + std::to_string(column + 1));
    }
    if (output.peek() != std::char_traits<char>::eof() || output.bad())
        throw std::runtime_error("Unexpected data after the last Work component");
}

double read_time(const char* path, bool per_component) {
    const std::string marker = per_component ? "Benchmark completed in " : "elapsed time: ";
    const std::string suffix = per_component ? " s (maximum rank computation time)." : " seconds";
    std::ifstream stream(path);
    std::string line;
    double seconds = -1;
    while (std::getline(stream, line)) {
        const auto start = line.find(marker);
        if (start == std::string::npos)
            continue;
        const char* number = line.c_str() + start + marker.size();
        char* end;
        const double value = std::strtod(number, &end);
        if (end == number || suffix != end || !std::isfinite(value) || value < 0 || seconds >= 0)
            throw std::runtime_error("Invalid or repeated program timing");
        seconds = value;
    }
    if (seconds < 0 || stream.bad())
        throw std::runtime_error("Missing program timing");
    return seconds;
}
}

int main(int argc, char** argv) {
    try {
        if (argc != 6)
            throw std::runtime_error("Usage: validate_output mode points output model log");
        const std::uint16_t endian = 1;
        if (*reinterpret_cast<const unsigned char*>(&endian) != 1 || sizeof(double) != 8)
            throw std::runtime_error("Work files require a little-endian host with 64-bit doubles");
        const std::string mode = argv[1];
        const bool per_component = mode == "per_component";
        if (!per_component && mode != "all20" && mode != "vz" && mode != "all10" && mode != "vector")
            throw std::runtime_error("Unknown validation mode " + mode);
        const int points = std::stoi(argv[2]);
        if (points <= 0)
            throw std::runtime_error("Invalid expected observation count");
        std::ifstream output(argv[3], std::ios::binary);
        if (!output)
            throw std::runtime_error("Cannot open the result file");
        if (per_component)
            check_csv(output, points);
        else
            check_work(output, mode, points, argv[4]);
        std::cout << std::fixed << std::setprecision(6) << read_time(argv[5], per_component) << '\n';
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
