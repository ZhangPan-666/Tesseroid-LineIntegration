#ifdef TLI_STABILITY_SHELL
#include "_tesseroid_MSI.h"
#else
#include "_TLI_estimate.h"
#endif
#include <fstream>
#include <iostream>
#include <string>

int main(int argc, char **argv) {
    using namespace Tesseroid;
    if (argc != 2)
        return 2;
    std::ifstream input(argv[1]);
    if (!input)
        return 2;
    EstimateOptions options;
    options.gravitational_constant = 1.0;
    options.integration.atol = options.integration.rtol = 1e-13;
    std::string type, name;
    int cells = 0, rays = 0, failures = 0;
#ifdef TLI_STABILITY_SHELL
    // At a pole the last half-step covers three quarters of the strip's area
    // up to O(step^2), below binary64 precision for this step in radians.
    const double polar_step = std::ldexp(1.0, -20);
    for (double sign : {-1.0, 1.0}) {
        const double first = sign > 0.0 ? 90.0 - polar_step : -90.0;
        const double weight = sphinterp::latitude_fraction(first + 0.5 * polar_step, first, polar_step);
        if (std::abs(weight - (sign > 0.0 ? 0.75 : 0.25)) > 8 * std::numeric_limits<double>::epsilon()) {
            std::cerr << "Polar interpolation lost area at " << first << '\n';
            ++failures;
        }
    }
    const auto global = tli_mmsi_detail::make_grid(0, 359, 0, 0, 1, 1, 360);
    const auto seam = tli_mmsi_detail::prepare_row_interpolation(global, -std::numeric_limits<double>::epsilon());
    if (seam.i0 != 0 || seam.i1 != 1 || seam.t != 0) {
        std::cerr << "Invalid longitude interpolation at the periodic seam\n";
        ++failures;
    }
    const std::vector<double> one{7.0};
    FixedMatrix<1, 1> lon{}, lat{}, a{}, b{}, c{};
    sphinterp::SphBilinearInterp(0, 0, 0, 0, 1, 1, one, one, one, lon, lat, 2, 3, 2, 3, a, b, c);
    if (a(0, 0) != 7.0 || b(0, 0) != 7.0 || c(0, 0) != 7.0)
        ++failures;
#endif
    while (input >> type >> name) {
        std::array<double, 20> computed{};
        bool check = true;
        if (type == "cell") {
            Prism body;
            Point point;
            if (!(input >> body.lat1 >> body.lat2 >> body.lon1 >> body.lon2 >> body.r1 >> body.r2 >>
                  body.density >> point.lat >> point.lon >> point.r))
                return 2;
#ifdef TLI_STABILITY_SHELL
            for (std::size_t k = 0; k < computed.size(); ++k) {
                EstimateInfo info;
                computed[k] = estimate(static_cast<Component>(k), body, point, options, &info);
                if (!info.converged)
                    ++failures;
            }
#else
            const auto field = estimate_all(body, point, options);
            for (std::size_t k = 0; k < computed.size(); ++k) {
                computed[k] = field[k].value;
                if (!field[k].converged)
                    ++failures;
            }
#endif
            ++cells;
        } else if (type == "ray") {
            double lo, hi, r, lat, lon, obs_lat, obs_lon;
            if (!(input >> lo >> hi >> r >> lat >> lon >> obs_lat >> obs_lon))
                return 2;
#ifdef TLI_STABILITY_SHELL
            const auto ray = surfacekernel_detail::surface_ray(lat, lon, obs_lat, obs_lon);
            for (std::size_t k = 0; k < computed.size(); ++k)
                computed[k] = surfacekernel_detail::radial_kernel(k, ray, (lo - r) / r, (hi - r) / r,
                                                                  0.5 * ((hi - lo) / r));
#else
            check = false;
#endif
            ++rays;
        } else
            return 2;
        for (std::size_t k = 0; k < computed.size(); ++k) {
            double reference;
            if (!(input >> reference))
                return 2;
            const double tolerance =
                std::max(1e-13, 500 * std::numeric_limits<double>::epsilon() * std::abs(reference));
            if (check && !(std::abs(computed[k] - reference) <= tolerance)) {
                std::cerr << name << " component " << k << " error " << computed[k] - reference << '\n';
                ++failures;
            }
        }
    }
    std::cout << cells << " cells, " << rays << " radial reference cases, " << failures << " failures\n";
    return !input.eof() || cells != 25 || rays != 10 || failures != 0;
}
