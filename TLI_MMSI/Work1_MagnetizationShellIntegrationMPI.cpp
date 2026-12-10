#include "_tesseroid_MSI.h"
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <limits>

int main(int argc, char** argv) {
    int rank, nprocs;
    int NumLon, NumLat, NumCoordinates;
    long long NumModel = 0;

    double AbsTol, RelTol;
    double Lons, Lone, Lats, Late, dLon, dLat;

    double *R1 = nullptr, *R2 = nullptr, *Mx = nullptr, *My = nullptr, *Mz = nullptr;
    double *Longitude = nullptr, *Latitude = nullptr, *Radius = nullptr;

    constexpr char ParametersFile[] = "MSIM.ForPar";
    constexpr char ResultsFile[] = "ResultM.dat";

    if (MPI_Init(&argc, &argv) != MPI_SUCCESS) return EXIT_FAILURE;
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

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
            Mx = (double*)malloc(sizeof(double) * NumModel);
            My = (double*)malloc(sizeof(double) * NumModel);
            Mz = (double*)malloc(sizeof(double) * NumModel);

            if (R1 == NULL || R2 == NULL || Mx == NULL || My == NULL || Mz == NULL) {
                printf("\nError: failed to allocate model memory.\n");
                ReadOK = 0;
            }
        }

        if (ReadOK) {
            if (fread(R2, 8, NumModel, fp_Parameters) != (size_t)NumModel ||
                fread(R1, 8, NumModel, fp_Parameters) != (size_t)NumModel ||
                fread(Mx, 8, NumModel, fp_Parameters) != (size_t)NumModel ||
                fread(My, 8, NumModel, fp_Parameters) != (size_t)NumModel ||
                fread(Mz, 8, NumModel, fp_Parameters) != (size_t)NumModel ||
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

    MPI_Bcast(&ReadOK, 1, MPI_INT, 0, MPI_COMM_WORLD);

    if (!ReadOK) {
        for (double* column : {R1, R2, Mx, My, Mz, Longitude, Latitude, Radius}) std::free(column);
        MPI_Finalize();
        return EXIT_FAILURE;
    }

    MPI_Bcast(&AbsTol, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&RelTol, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);

    MPI_Bcast(&Lons, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&Lone, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&Lats, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&Late, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&dLon, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&dLat, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);

    MPI_Bcast(&NumLon, 1, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(&NumLat, 1, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(&NumCoordinates, 1, MPI_INT, 0, MPI_COMM_WORLD);

    std::array<double*, 10> field{};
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
        const auto mxRange = std::minmax_element(Mx, Mx + NumModel);
        const auto myRange = std::minmax_element(My, My + NumModel);
        const auto mzRange = std::minmax_element(Mz, Mz + NumModel);
        const auto lonRange = std::minmax_element(Longitude, Longitude + NumCoordinates);
        const auto latRange = std::minmax_element(Latitude, Latitude + NumCoordinates);
        const auto radRange = std::minmax_element(Radius, Radius + NumCoordinates);
        printf("\n======= Work1 magnetization-shell parameters =======\n");
        printf("Files: %s -> %s | MPI processes: %d\n", ParametersFile, ResultsFile, nprocs);
        printf("Grid: lon [%.15g, %.15g], step %.15g deg; lat [%.15g, %.15g], step %.15g deg\n", Lons, Lone, dLon, Lats,
               Late, dLat);
        printf("Grid size: %d x %d = %lld nodes\n", NumLon, NumLat, NumModel);
        printf("R2 range: [%.15g, %.15g]; R1 range: [%.15g, %.15g]\n", *r2Range.first, *r2Range.second, *r1Range.first,
               *r1Range.second);
        printf("Magnetization ranges: Mx [%.15g, %.15g], My [%.15g, %.15g], Mz [%.15g, %.15g]\n", *mxRange.first,
               *mxRange.second, *myRange.first, *myRange.second, *mzRange.first, *mzRange.second);
        printf("Observations: %d; lon [%.15g, %.15g] deg; lat [%.15g, %.15g] deg; radius [%.15g, %.15g]\n",
               NumCoordinates, *lonRange.first, *lonRange.second, *latRange.first, *latRange.second, *radRange.first,
               *radRange.second);
        printf("Tolerance: abs %.6e, rel %.6e\n", AbsTol, RelTol);
        printf("Components: V, first- and second-order derivatives\n");
        printf("====================================================\n\n");
        fflush(stdout);
    }

    MPI_Barrier(MPI_COMM_WORLD);
    const auto start = std::chrono::high_resolution_clock::now();
    Tesseroid::MagnetizationShellIntegrationMPI(Lons, Lone, Lats, Late, dLon, dLat, R2, R1, Mx, My, Mz, NumCoordinates,
                                                Latitude, Longitude, Radius, AbsTol, RelTol,
        field[0], field[1], field[2], field[3], field[4], field[5], field[6], field[7],
        field[8], field[9]);

    MPI_Barrier(MPI_COMM_WORLD);
    const double localElapsed = std::chrono::duration<double>(
        std::chrono::high_resolution_clock::now() - start).count();
    double maximumElapsed = 0.0;
    MPI_Reduce(&localElapsed, &maximumElapsed, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);
    if (rank == 0)
        printf("Work1 TLI-MMSI magnetization elapsed time: %.6f seconds\n", maximumElapsed);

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

    for (double* column : {R1, R2, Mx, My, Mz, Longitude, Latitude, Radius}) std::free(column);
    for (double* column : field) std::free(column);

    MPI_Barrier(MPI_COMM_WORLD);
    MPI_Finalize();

    return 0;
}
