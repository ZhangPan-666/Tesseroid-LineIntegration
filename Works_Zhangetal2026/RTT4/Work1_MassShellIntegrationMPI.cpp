#include "_tesseroid_MSI.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <limits>
#include <cstring>

int main(int argc, char** argv) {
    int rank, nprocs;
    int NumLon, NumLat, NumCoordinates;
    long long NumModel = 0;

    double AbsTol, RelTol;
    double Lons, Lone, Lats, Late, dLon, dLat;

    double *R1 = nullptr, *R2 = nullptr, *rho = nullptr;
    double *Longitude = nullptr, *Latitude = nullptr, *Radius = nullptr;

    constexpr char ParametersFile[] = "MSIG.ForPar";
    constexpr char ResultsFile[] = "ResultG.dat";

    if (MPI_Init(&argc, &argv) != MPI_SUCCESS)
        return 1;
    Tesseroid::mpi::check(MPI_Comm_set_errhandler(MPI_COMM_WORLD, MPI_ERRORS_RETURN), "MPI error handler");
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    Tesseroid::mpi::stage(rank, "reading input parameters");

    int ReadOK = 1;

    if (rank == 0) {
        FILE* fp_Parameters = fopen(ParametersFile, "rb");

        if (fp_Parameters == NULL) {
            printf("\nError: failed to open parameter file.\n");
            printf("Calculation aborted.\n");
            ReadOK = 0;
        }

        if (ReadOK) {
            if (fread(&AbsTol, 8, 1, fp_Parameters) != 1 || fread(&RelTol, 8, 1, fp_Parameters) != 1 ||
                fread(&Lons, 8, 1, fp_Parameters) != 1 || fread(&Lone, 8, 1, fp_Parameters) != 1 ||
                fread(&Lats, 8, 1, fp_Parameters) != 1 || fread(&Late, 8, 1, fp_Parameters) != 1 ||
                fread(&dLon, 8, 1, fp_Parameters) != 1 || fread(&dLat, 8, 1, fp_Parameters) != 1 ||
                fread(&NumLon, 4, 1, fp_Parameters) != 1 || fread(&NumLat, 4, 1, fp_Parameters) != 1 ||
                NumLon <= 0 || NumLat <= 0 || !(dLon > 0 && dLat > 0) ||
                std::round((Lone - Lons) / dLon) != NumLon - 1 ||
                std::round((Late - Lats) / dLat) != NumLat - 1 ||
                static_cast<long long>(NumLon) * NumLat > std::numeric_limits<int>::max()) {
                printf("\nError: failed to read parameter file header.\n");
                ReadOK = 0;
            }
        }

        if (ReadOK) {
            NumModel = static_cast<long long>(NumLon) * static_cast<long long>(NumLat);

            R1 = (double*)malloc(sizeof(double) * NumModel);
            R2 = (double*)malloc(sizeof(double) * NumModel);
            rho = (double*)malloc(sizeof(double) * NumModel);

            if (R1 == NULL || R2 == NULL || rho == NULL) {
                printf("\nError: failed to allocate model memory.\n");
                ReadOK = 0;
            }
        }

        if (ReadOK) {
            if (fread(R2, 8, NumModel, fp_Parameters) != (size_t)NumModel ||
                fread(R1, 8, NumModel, fp_Parameters) != (size_t)NumModel ||
                fread(rho, 8, NumModel, fp_Parameters) != (size_t)NumModel ||
                fread(&NumCoordinates, 4, 1, fp_Parameters) != 1 || NumCoordinates <= 0) {
                printf("\nError: failed to read model data.\n");
                ReadOK = 0;
            }
        }

        if (ReadOK) {
            Longitude = (double*)malloc(sizeof(double) * NumCoordinates);
            Latitude = (double*)malloc(sizeof(double) * NumCoordinates);
            Radius = (double*)malloc(sizeof(double) * NumCoordinates);

            if (Longitude == NULL || Latitude == NULL || Radius == NULL) {
                printf("\nError: failed to allocate coordinate memory.\n");
                ReadOK = 0;
            }
        }

        if (ReadOK) {
            if (fread(Longitude, 8, NumCoordinates, fp_Parameters) != (size_t)NumCoordinates ||
                fread(Latitude, 8, NumCoordinates, fp_Parameters) != (size_t)NumCoordinates ||
                fread(Radius, 8, NumCoordinates, fp_Parameters) != (size_t)NumCoordinates) {
                printf("\nError: failed to read coordinate data.\n");
                ReadOK = 0;
            }
        }

        if (fp_Parameters != NULL) {
            fclose(fp_Parameters);
        }
    }

    Tesseroid::mpi::broadcast(&ReadOK, 1, MPI_INT, "input read status broadcast");

    if (!ReadOK) {
        for (double* column : {R1, R2, rho, Longitude, Latitude, Radius}) std::free(column);
        MPI_Finalize();
        return 1;
    }

    Tesseroid::mpi::broadcast(&AbsTol, 1, MPI_DOUBLE, "input parameters broadcast");
    Tesseroid::mpi::broadcast(&RelTol, 1, MPI_DOUBLE, "input parameters broadcast");

    Tesseroid::mpi::broadcast(&Lons, 1, MPI_DOUBLE, "input parameters broadcast");
    Tesseroid::mpi::broadcast(&Lone, 1, MPI_DOUBLE, "input parameters broadcast");
    Tesseroid::mpi::broadcast(&Lats, 1, MPI_DOUBLE, "input parameters broadcast");
    Tesseroid::mpi::broadcast(&Late, 1, MPI_DOUBLE, "input parameters broadcast");
    Tesseroid::mpi::broadcast(&dLon, 1, MPI_DOUBLE, "input parameters broadcast");
    Tesseroid::mpi::broadcast(&dLat, 1, MPI_DOUBLE, "input parameters broadcast");

    Tesseroid::mpi::broadcast(&NumLon, 1, MPI_INT, "input parameters broadcast");
    Tesseroid::mpi::broadcast(&NumLat, 1, MPI_INT, "input parameters broadcast");
    Tesseroid::mpi::broadcast(&NumCoordinates, 1, MPI_INT, "input parameters broadcast");

    std::array<double*, 20> field{};
    if (rank == 0) {
        for (auto& column : field) {
            column = static_cast<double*>(std::malloc(sizeof(double) * NumCoordinates));
            if (!column) {
                std::fprintf(stderr, "Cannot allocate result columns.\n");
                MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
            }
        }
    }

    if (rank == 0) {
        const auto r2Range = std::minmax_element(R2, R2 + NumModel);
        const auto r1Range = std::minmax_element(R1, R1 + NumModel);
        const auto rhoRange = std::minmax_element(rho, rho + NumModel);
        const auto lonRange = std::minmax_element(Longitude, Longitude + NumCoordinates);
        const auto latRange = std::minmax_element(Latitude, Latitude + NumCoordinates);
        const auto radRange = std::minmax_element(Radius, Radius + NumCoordinates);
        printf("\n========== Work1 mass-shell parameters ==========\n");
        printf("Files: %s -> %s | MPI processes: %d\n", ParametersFile, ResultsFile, nprocs);
        printf("Grid: lon [%.15g, %.15g], step %.15g deg; lat [%.15g, %.15g], step %.15g deg\n", Lons, Lone, dLon, Lats,
               Late, dLat);
        printf("Grid size: %d x %d = %lld nodes\n", NumLon, NumLat, NumModel);
        printf("R2 range: [%.15g, %.15g]; R1 range: [%.15g, %.15g]\n", *r2Range.first, *r2Range.second, *r1Range.first,
               *r1Range.second);
        printf("Density range: [%.15g, %.15g]\n", *rhoRange.first, *rhoRange.second);
        printf("Observations: %d; lon [%.15g, %.15g] deg; lat [%.15g, %.15g] deg; radius [%.15g, %.15g]\n",
               NumCoordinates, *lonRange.first, *lonRange.second, *latRange.first, *latRange.second, *radRange.first,
               *radRange.second);
        printf("Tolerance: abs %.6e, rel %.6e\n", AbsTol, RelTol);
        printf("Components: V, first-, second-, and third-order derivatives\n");
        printf("==================================================\n\n");
        fflush(stdout);
    }

    Tesseroid::rtt4::Run profile;
    const char* schedule = argc == 2 ? argv[1] : "static";
    if (argc > 2) Tesseroid::mpi::fail("arguments", "expected one schedule");
    if (!std::strcmp(schedule, "staggered")) profile.schedule.layout = Tesseroid::rtt4::Layout::staggered;
    else if (!std::strcmp(schedule, "dynamic")) profile.schedule.layout = Tesseroid::rtt4::Layout::dynamic;
    else if (std::strcmp(schedule, "static")) Tesseroid::mpi::fail("arguments", "unknown schedule");
    if (rank == 0) { std::printf("[MPI] schedule=%s\n", schedule); std::fflush(stdout); }
    Tesseroid::mpi::check(MPI_Barrier(MPI_COMM_WORLD), "start timing");
    profile.start = Tesseroid::rtt4::Clock::now();
    Tesseroid::MassShellIntegrationMPI(profile, Lons, Lone, Lats, Late, dLon, dLat, R2, R1, rho, NumCoordinates, Latitude,
                                       Longitude, Radius, AbsTol, RelTol,
        field[0], field[1], field[2], field[3], field[4], field[5], field[6], field[7],
        field[8], field[9], field[10], field[11], field[12], field[13], field[14], field[15],
        field[16], field[17], field[18], field[19]);

    profile.rank.program_s = Tesseroid::rtt4::seconds(profile.start, Tesseroid::rtt4::Clock::now());
    const double maximumElapsed = Tesseroid::mpi::maximum_elapsed(profile.rank.program_s, rank, nprocs);
    if (rank == 0)
        printf("Work1 TLI-MMSI gravity elapsed time: %.6f seconds\n", maximumElapsed);

    Tesseroid::mpi::stage(rank, "writing gravity results");
    if (rank == 0) {
        FILE* file = std::fopen(ResultsFile, "wb");
        const auto count = static_cast<std::size_t>(NumCoordinates);
        bool ok = file && std::fwrite(&NumCoordinates, sizeof(NumCoordinates), 1, file) == 1;
        for (const double* column : {Longitude, Latitude, Radius})
            ok = ok && std::fwrite(column, sizeof(double), count, file) == count;
        for (const double* column : field)
            ok = ok && std::fwrite(column, sizeof(double), count, file) == count;
        if (file && std::fclose(file) != 0) ok = false;
        if (!ok) {
            std::fprintf(stderr, "Failed to write %s.\n", ResultsFile);
            MPI_Abort(MPI_COMM_WORLD, EXIT_FAILURE);
        }
    }

    Tesseroid::rtt4::write_profile(profile, rank, nprocs, NumCoordinates, Longitude, Latitude, Radius);

    for (double* column : {R1, R2, rho, Longitude, Latitude, Radius}) std::free(column);
    for (double* column : field) std::free(column);

    Tesseroid::mpi::stage(rank, "finalizing MPI");
    MPI_Finalize();

    return 0;
}
