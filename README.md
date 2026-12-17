# Tesseroid Line Integration

C++17 and MATLAB software for modelling gravity and magnetic fields in spherical geometry. The gravity solver evaluates the Newtonian potential and its Cartesian derivatives through third order (20 quantities). The magnetic solver returns the scalar potential, three field components and six independent field gradients (10 quantities).

| Directory | Contents |
| --- | --- |
| [TLI](TLI/) | Individual tesseroids and collections of homogeneous tesseroids. C++ and MATLAB interfaces, serial, OpenMP and MPI drivers. |
| [TLI-MMSI](TLI-MMSI/) | Gridded mass and magnetization shells. C++ solver and pure MPI drivers. |
| [Lean](Lean/) | Formal derivation of the line-integral representation and derivative identities, with the hypotheses of each theorem. |
| [SInfo](SInfo/) | [Numerical results and statistics](SInfo/ESM_1.pdf) and [derivation and analytical checks](SInfo/ESM_2.pdf). |
| [Reproducibility](Reproducibility/) | Build instructions, experiments 1–14, reference results and [data checksums](Reproducibility/checksums.csv). |

## Evaluate one tesseroid

The [C++ interface](TLI/C++/_TLI_estimate.h) is header-only. The following example uses radians, metres and kg/m³. The default gravitational constant is $6.67430\times10^{-11}$ in SI units.

```cpp
#include "_TLI_estimate.h"
#include <iostream>

int main() {
    using namespace Tesseroid;
    Prism body{0.1, 0.11, 0.2, 0.21, 6341200., 6371200., 2670.};
    Point point{0.105, 0.205, 6400000.};
    const auto field = estimate_all(body, point);
    for (const auto& value : field) {
        if (!value.converged) return 1;
        std::cout << component_name(value.component) << ' ' << value.value << '\n';
    }
}
```

Save the example as `example.cpp` in the repository root and run `c++ -O2 -std=c++17 -I TLI/C++ example.cpp -o example`. To request just one component, use `estimate(Component::Vz, body, point)`. For angles in degrees, `estimate_all_degrees` uses the same physical scaling as `estimate_all`.

A source is specified by its southern and northern latitudes, western and eastern longitudes, inner and outer radii and density. A point takes latitude, longitude and radius. Latitudes are geocentric. The local axes point north, east and radially outward. Split sources that cross the antimeridian. Use the zero meridian as the reference at a pole.

The exact reduction leaves two pairs of one-dimensional integrals,

$$
V=\frac{G\rho}{2}\left(C_0+I_\varphi+I_\lambda\right).
$$

The code evaluates these integrals numerically. Each `EstimateInfo` reports convergence, an error estimate and the work used. A point strictly inside a homogeneous body has Hessian trace $-4\pi G\rho$. The open upper radial face uses an exterior limit. The lower face, lateral faces, edges and corners are excluded. The [Lean proofs](Lean/README.md) concern the mathematical identities. Numerical accuracy is assessed separately in [Tests 1–11](Reproducibility/README.md).

## Build the programs

Run these commands from the repository root with CMake 3.18 or newer and a C++17 compiler.

```sh
cmake -S Reproducibility -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release --parallel
ctest --test-dir build -C Release --output-on-failure
```

For the OpenMP and MPI programs, see the [full build](Reproducibility/README.md#build). The MPI targets use one thread per rank. The two solver families have separate headers with overlapping definitions in the `Tesseroid` namespace. Compile them in separate executables. Keep the two source trees together since they share the quadrature header.

## MATLAB

On Windows with MATLAB, Visual Studio and Intel oneAPI installed, run the following from the repository root. The first call to the build function creates the MEX gateway. Set `TLI_ONEAPI_ROOT` if oneAPI is installed in a custom location.

```matlab
addpath(fullfile(pwd,'TLI','MATLAB'))
build_Tesseroid_LineIntegration_mex
body = [8.3 11.1 19.7 23.4 6341.2 6371.2 1];
point = [10.7 22.55 6372.2];
vz = Tesseroid_GravityEstimate(body,point,1e-16,1e-16,'Vz');
[fx,fy,fz] = Tesseroid_MagneticEstimateP([body(1:6),1,2,3],point,1e-16,1e-16,'vector');
```

Each row describes one source or observation. Gravity rows use `[south north west east innerRadius outerRadius density]` and observations use `[latitude longitude radius]`. Magnetic rows replace density with the north, east and up magnetization components at the source centre. The `P` suffix selects OpenMP. Omit the selector to return the first requested columns, one MATLAB output per column.

## Gridded shells

The [shell interface](TLI-MMSI/C++/_tesseroid_MSI.h) provides `MassShellIntegration` and `MagnetizationShellIntegration`. Grid limits are cell centres, latitude varies fastest and upper radii precede lower radii. The [MPI programs](TLI-MMSI/MPI/) compute all components or a specified subset.

For the regional experiments the solver interpolates the interfaces and material values in longitude and sine of latitude. It rotates magnetization into Cartesian coordinates before interpolation. Weighted line integrals resolve the near field. Neighbouring observations share radial moments in the transition region and local solid-harmonic expansions for distant sources. Far-field coefficients still require quadrature. Other supported geometries use the general three-region solver. The shell interface does not return per-component error bounds.

## Coordinates, units and column order

The array, MATLAB, file and shell interfaces use **degrees and scaled outputs**. They set $G=1$ for gravity. With lengths in km and density in kg/m³, multiply an order-$n$ gravity result by $G_{\mathrm{SI}}\,1000^{2-n}$ to obtain SI units. With lengths in km, volume magnetization in A/m and $\mu_0/(4\pi)=10^{-7}$, multiply the raw magnetic scalar by −0.1 for mT m, the field by 100 for nT and the gradient by 100 for pT/m.

| Order | `estimate_all` and `estimate_all_degrees` | MATLAB, file and shell interfaces |
| --- | --- | --- |
| 0–1 | V, Vx, Vy, Vz | V, Vx, Vy, Vz |
| 2 | Vxx, Vxy, Vxz, Vyy, Vyz, Vzz | Vxx, Vxy, Vyy, Vzx, Vzy, Vzz |
| 3 | Vxxx, Vxxy, Vxxz, Vxyy, Vxyz, Vxzz, Vyyy, Vyyz, Vyzz, Vzzz | Vxxx, Vxxy, Vxxz, Vxyz, Vyyx, Vyyy, Vyyz, Vzzx, Vzzy, Vzzz |

Magnetic results use the first ten positions in the last column. The binary files store observation coordinates in **longitude, latitude, radius** order. The [file layout and driver names](Reproducibility/README.md#file-interfaces) give the full input and output conventions.

## Citation and licence

Pan Zhang and Jinsong Du, *An exact line-integral formulation for evaluating tesseroid potentials and their derivatives through third order*. Please cite the manuscript and record the Git commit used for a calculation.

The software is distributed under the [MIT licence](LICENSE). External data products retain their own terms of use.
