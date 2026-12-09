#include <mpi.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

#include "_TLI_estimate.h"
#include "_mpi_progress.h"

namespace
{

constexpr double EARTH_RADIUS_M = 6371200.0;
constexpr double OBSERVATION_HEIGHT_M = 1000.0;

constexpr double PRISM_LAT_MIN_DEG = 30.0;
constexpr double PRISM_LAT_MAX_DEG = 50.0;
constexpr double PRISM_LON_MIN_DEG = 110.0;
constexpr double PRISM_LON_MAX_DEG = 130.0;
constexpr double PRISM_R_MIN_M = EARTH_RADIUS_M - 30000.0;
constexpr double PRISM_R_MAX_M = EARTH_RADIUS_M;
constexpr double PRISM_DENSITY = 2670.0;

constexpr double GRID_LAT_MIN_DEG = 20.05;
constexpr double GRID_LAT_MAX_DEG = 60.05;
constexpr double GRID_LAT_STEP_DEG = 0.1;
constexpr double GRID_LON_MIN_DEG = 100.05;
constexpr double GRID_LON_MAX_DEG = 140.05;
constexpr double GRID_LON_STEP_DEG = 0.1;

constexpr int WARMUP_REPETITIONS = 2;
constexpr int TIMED_REPETITIONS = 10;

constexpr double ABS_TOL = 1.0e-16;
constexpr double REL_TOL = 1.0e-16;

constexpr double MODEL_GRAVITATIONAL_CONSTANT = 1.0;

constexpr const char* OUTPUT_FILE =
    "RuntimeTest_LaplacePoisson_HeightPlus1km.csv";

constexpr int COMPONENT_COUNT = 20;

const std::array<const char*, COMPONENT_COUNT> COMPONENT_NAMES = {
    "V",
    "Vx", "Vy", "Vz",
    "Vxx", "Vxy", "Vyy", "Vzx", "Vzy", "Vzz",
    "Vxxx", "Vxxy", "Vxxz", "Vxyz", "Vyyx",
    "Vyyy", "Vyyz", "Vzzx", "Vzzy", "Vzzz"
};

constexpr double PI = 3.141592653589793238462643383279502884;
constexpr double DEG_TO_RAD = PI / 180.0;

struct GridPoint
{
    double latitude = 0.0;
    double longitude = 0.0;
};

struct RuntimeRecord
{
    double latitude = 0.0;
    double longitude = 0.0;
    std::array<double, COMPONENT_COUNT> meanSeconds{};
    double allComponentsMeanSeconds = 0.0;
    double checksum = 0.0;
};

void mpiDistribute(int total, std::vector<int>& counts,
                   std::vector<int>& displacements)
{
    const int size = static_cast<int>(counts.size());
    for (int p = 0; p < size; ++p) {
        counts[p] = total / size + (p < total % size ? 1 : 0);
        displacements[p] = p == 0 ? 0 : displacements[p - 1] + counts[p - 1];
    }
}

std::vector<double> makeAxis(double begin, double end, double step)
{
    if (!(step > 0.0) || end < begin) {
        throw std::runtime_error("Invalid grid-axis parameters.");
    }

    const long long count =
        static_cast<long long>(std::floor((end - begin) / step + 0.5)) + 1;

    std::vector<double> axis;
    axis.reserve(static_cast<std::size_t>(count));
    for (long long i = 0; i < count; ++i) {
        axis.push_back(begin + static_cast<double>(i) * step);
    }
    return axis;
}

double evaluateOneComponent(
    const char* componentName,
    double latitude,
    double longitude,
    double radius)
{
    using namespace Tesseroid;

    const Prism prism{
        PRISM_LAT_MIN_DEG * DEG_TO_RAD,
        PRISM_LAT_MAX_DEG * DEG_TO_RAD,
        PRISM_LON_MIN_DEG * DEG_TO_RAD,
        PRISM_LON_MAX_DEG * DEG_TO_RAD,
        PRISM_R_MIN_M,
        PRISM_R_MAX_M,
        PRISM_DENSITY};

    const Point point{
        latitude * DEG_TO_RAD,
        detail::normalize_longitude(longitude * DEG_TO_RAD),
        radius};

    EstimateOptions options;
    options.integration.atol = ABS_TOL;
    options.integration.rtol = REL_TOL;
    options.gravitational_constant = MODEL_GRAVITATIONAL_CONSTANT;

    EstimateInfo info;
    const double value = estimate(component(componentName), prism, point,
                                  options, &info);

    if (!std::isfinite(value)) {
        throw std::runtime_error(
            std::string("TLI estimate returned a non-finite value for ") +
            componentName + " at (" +
            std::to_string(latitude) + ", " + std::to_string(longitude) + ")");
    }

    return value;
}

RuntimeRecord benchmarkPoint(const GridPoint& point)
{
    const double radius = EARTH_RADIUS_M + OBSERVATION_HEIGHT_M;

    RuntimeRecord record;
    record.latitude = point.latitude;
    record.longitude = point.longitude;

    volatile double sink = 0.0;

    for (int component = 0; component < COMPONENT_COUNT; ++component) {
        for (int repeat = 0; repeat < WARMUP_REPETITIONS; ++repeat) {
            sink += evaluateOneComponent(
                COMPONENT_NAMES[component],
                point.latitude,
                point.longitude,
                radius);
        }

        const double start = MPI_Wtime();
        for (int repeat = 0; repeat < TIMED_REPETITIONS; ++repeat) {
            sink += evaluateOneComponent(
                COMPONENT_NAMES[component],
                point.latitude,
                point.longitude,
                radius);
        }
        const double elapsed = MPI_Wtime() - start;
        record.meanSeconds[component] =
            elapsed / static_cast<double>(TIMED_REPETITIONS);
    }

    record.allComponentsMeanSeconds = 0.0;
    for (double seconds : record.meanSeconds) {
        record.allComponentsMeanSeconds += seconds;
    }

    record.checksum = sink;
    return record;
}

void writeCsv(
    const std::vector<GridPoint>& points,
    const std::vector<double>& gathered,
    int valuesPerPoint)
{
    std::ofstream output(OUTPUT_FILE);
    if (!output) {
        throw std::runtime_error(
            std::string("Cannot create output file: ") + OUTPUT_FILE);
    }

    output << std::setprecision(17);
    output << "point_index,longitude_deg,latitude_deg,"
           << "observation_height_m,radius_m,"
           << "inside_angular_bounds,"
           << "distance_to_nearest_angular_boundary_deg";
    for (const char* name : COMPONENT_NAMES) {
        output << ',' << name << "_mean_s";
    }
    output << ",all_components_mean_s,checksum\n";

    const double radius = EARTH_RADIUS_M + OBSERVATION_HEIGHT_M;
    for (std::size_t i = 0; i < points.size(); ++i) {
        const std::size_t offset = i * static_cast<std::size_t>(valuesPerPoint);
        const bool insideAngularBounds =
            points[i].latitude > PRISM_LAT_MIN_DEG &&
            points[i].latitude < PRISM_LAT_MAX_DEG &&
            points[i].longitude > PRISM_LON_MIN_DEG &&
            points[i].longitude < PRISM_LON_MAX_DEG;

        const double boundaryDistance = std::min(
            std::min(
                std::abs(points[i].latitude - PRISM_LAT_MIN_DEG),
                std::abs(points[i].latitude - PRISM_LAT_MAX_DEG)),
            std::min(
                std::abs(points[i].longitude - PRISM_LON_MIN_DEG),
                std::abs(points[i].longitude - PRISM_LON_MAX_DEG)));

        output << i << ','
               << points[i].longitude << ','
               << points[i].latitude << ','
               << OBSERVATION_HEIGHT_M << ','
               << radius << ','
               << (insideAngularBounds ? 1 : 0) << ','
               << boundaryDistance;

        for (int component = 0; component < COMPONENT_COUNT; ++component) {
            output << ',' << gathered[offset + component];
        }
        output << ',' << gathered[offset + COMPONENT_COUNT]
               << ',' << gathered[offset + COMPONENT_COUNT + 1]
               << '\n';
    }
    output.close();
    if (!output)
        throw std::runtime_error(std::string("Cannot write output file: ") + OUTPUT_FILE);
}

} // namespace

int main(int argc, char** argv)
{
    if (MPI_Init(&argc, &argv) != MPI_SUCCESS)
        return 1;
    Tesseroid::mpi::check(MPI_Comm_set_errhandler(MPI_COMM_WORLD, MPI_ERRORS_RETURN), "MPI error handler");

    int rank = 0;
    int processCount = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &processCount);

    try {
        const std::vector<double> latitudes =
            makeAxis(GRID_LAT_MIN_DEG, GRID_LAT_MAX_DEG, GRID_LAT_STEP_DEG);
        const std::vector<double> longitudes =
            makeAxis(GRID_LON_MIN_DEG, GRID_LON_MAX_DEG, GRID_LON_STEP_DEG);

        std::vector<GridPoint> points;
        points.reserve(latitudes.size() * longitudes.size());
        for (double latitude : latitudes) {
            for (double longitude : longitudes) {
                points.push_back(GridPoint{latitude, longitude});
            }
        }

        std::vector<int> counts(processCount, 0);
        std::vector<int> displacements(processCount, 0);
        mpiDistribute(static_cast<int>(points.size()), counts, displacements);

        const int localCount = counts[rank];
        const int localBegin = displacements[rank];
        constexpr int valuesPerPoint = COMPONENT_COUNT + 2;

        std::vector<double> localResults(
            static_cast<std::size_t>(localCount) * valuesPerPoint, 0.0);

        if (rank == 0) {
            std::cout
                << "TLI line-integration runtime benchmark\n"
                << "Manuscript Test 12, observation height +1 km\n"
                << "MPI processes: " << processCount << '\n'
                << "Grid points: " << points.size()
                << " (" << longitudes.size() << " longitude x "
                << latitudes.size() << " latitude)\n"
                << "Warm-up repetitions: " << WARMUP_REPETITIONS << '\n'
                << "Timed repetitions: " << TIMED_REPETITIONS << '\n'
                << "Observation height relative to RE: "
                << OBSERVATION_HEIGHT_M << " m\n"
                << "Observation radius: "
                << (EARTH_RADIUS_M + OBSERVATION_HEIGHT_M) << " m\n"
                << "Output: " << OUTPUT_FILE << "\n\n";
        }

        Tesseroid::MpiProgress progress(static_cast<int>(points.size()), rank, processCount);
        Tesseroid::mpi::check(MPI_Barrier(MPI_COMM_WORLD), "start timing");
        const double benchmarkStart = MPI_Wtime();

        for (int localIndex = 0; localIndex < localCount; ++localIndex) {
            const int globalIndex = localBegin + localIndex;
            const RuntimeRecord record = benchmarkPoint(points[globalIndex]);
            const std::size_t offset =
                static_cast<std::size_t>(localIndex) * valuesPerPoint;

            for (int component = 0; component < COMPONENT_COUNT; ++component) {
                localResults[offset + component] =
                    record.meanSeconds[component];
            }
            localResults[offset + COMPONENT_COUNT] =
                record.allComponentsMeanSeconds;
            localResults[offset + COMPONENT_COUNT + 1] = record.checksum;
            progress.update(localIndex + 1);
        }

        const double localElapsed = MPI_Wtime() - benchmarkStart;
        progress.finish(localCount);

        std::vector<int> resultCounts(processCount, 0);
        std::vector<int> resultDisplacements(processCount, 0);
        for (int source = 0; source < processCount; ++source) {
            resultCounts[source] = counts[source] * valuesPerPoint;
            resultDisplacements[source] =
                displacements[source] * valuesPerPoint;
        }

        Tesseroid::mpi::stage(rank, "gathering benchmark results");

        std::vector<double> gatheredResults;
        if (rank == 0) {
            gatheredResults.resize(points.size() * valuesPerPoint);
        }

        Tesseroid::mpi::gather(
            localResults.data(),
            resultCounts[rank],
            MPI_DOUBLE,
            rank == 0 ? gatheredResults.data() : nullptr,
            resultCounts.data(),
            resultDisplacements.data(),
            "benchmark result gather");

        const double maximumElapsed = Tesseroid::mpi::maximum_elapsed(localElapsed, rank, processCount);

        if (rank == 0) {
            std::cout << "[rank 0] writing CSV\n" << std::flush;
            writeCsv(points, gatheredResults, valuesPerPoint);
            std::cout << "\nBenchmark completed in "
                      << maximumElapsed
                      << " s (maximum rank benchmark time).\n"
                      << "CSV written to " << OUTPUT_FILE << '\n'
                      << std::flush;
        }

        Tesseroid::mpi::stage(rank, "finalizing MPI");
    }
    catch (const std::exception& error) {
        std::cerr << "Rank " << rank << " error: " << error.what() << '\n';
        MPI_Abort(MPI_COMM_WORLD, 1);
        return 1;
    }

    MPI_Finalize();

    if (rank == 0) {
        std::cout << "finished MPI_Finalize\n" << std::flush;
    }
    return 0;
}
