#ifdef TLI_SMOKE_MMSI
#include "../TLI_MMSI/_tesseroid_MSI.h"
#else
#include "../C++Codes/_TLI_estimate.h"
#endif

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <limits>
#include <vector>

int main() {
    using namespace Tesseroid;
#ifndef TLI_SMOKE_MMSI
    constexpr double degree = PI / 180.0;

    EstimateOptions options;
    options.integration.atol = 1.0e-14;
    options.integration.rtol = 1.0e-9;
    options.gravitational_constant = 1.0;
    const Prism prism{34.95 * degree, 35.05 * degree,
                      119.95 * degree, 120.05 * degree,
                      6341.2, 6371.2, 2670.0};
    const Point point{35.051 * degree, 120.0 * degree, 6372.2};
    const auto tli = estimate_all(prism, point, options);
    for (const auto& component : tli)
        if (!std::isfinite(component.value) || !std::isfinite(component.error))
            return 1;

    // Independent six-face reference, with kilometres and G=density=1.
    Prism near_prism = prism;
    near_prism.density = 1.0;
    const Point near_point{35.051 * degree, 120.013 * degree, 6372.2};
    const double vzzz = estimate(Component::Vzzz, near_prism, near_point, options);
    constexpr double reference_vzzz = -0.2453317556115143;
    if (!std::isfinite(vzzz) || std::abs(vzzz - reference_vzzz) > 1.0e-10)
        return 4;

    near_prism.r1 = 6371.19;
    const Point thin_point{35.0501 * degree, 120.04 * degree, 6371.201};
    const double thin_vzzz = estimate(Component::Vzzz, near_prism, thin_point, options);
    if (!std::isfinite(thin_vzzz) || std::abs(thin_vzzz - 87.51275198665788) > 1.0e-6)
        return 5;

    const Prism degree_prism{34.95, 35.05, 119.95, 120.05, 6341.2, 6371.2, 1.0};
    const auto corner = estimate_all_degrees(degree_prism, {35.050001, 120.049999, 6371.2001}, options);
    Prism thin_prism = degree_prism;
    thin_prism.r1 = 6371.19;
    const auto lateral = estimate_all_degrees(thin_prism, {35.0501, 120.048, 6371.195}, options);
    for (const auto* field : {&corner, &lateral})
        for (const auto& item : *field)
            if (!item.converged || !std::isfinite(item.value) || !std::isfinite(item.error))
                return 6;

    constexpr double corner_vxyy = 1890.2899980138287;
    constexpr double lateral_vyzz = 0.28294706313515477;
    constexpr double tolerance = 2.0 * std::numeric_limits<double>::epsilon();
    if (std::abs(corner[static_cast<std::size_t>(Component::Vxyy)].value - corner_vxyy) > tolerance * corner_vxyy ||
        std::abs(lateral[static_cast<std::size_t>(Component::Vyzz)].value - lateral_vyzz) > tolerance * lateral_vyzz)
        return 7;

    const Point target{35.0, 120.0, 6372.2};
    const auto& p = degree_prism;
    double vz = 0, bz = 0;
    Tesseroid_GravityEstimate(1, &p.lat1, &p.lat2, &p.lon1, &p.lon2, &p.r1, &p.r2, &p.density,
        1, &target.lat, &target.lon, &target.r, 1e-13, 1e-13, nullptr, nullptr, nullptr, &vz,
        nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr, nullptr,
        nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
    const double mx = 0.3, my = -0.5, mz = 0.7;
    Tesseroid_MagneticEstimate(1, &p.lat1, &p.lat2, &p.lon1, &p.lon2, &p.r1, &p.r2, &mx, &my, &mz,
        1, &target.lat, &target.lon, &target.r, 1e-13, 1e-13, nullptr, nullptr, nullptr, &bz,
        nullptr, nullptr, nullptr, nullptr, nullptr, nullptr);
    const work_detail::Selection<10> magnetic_z(1u << 3);
    const auto reference = estimate_all_degrees(p, target, options);
    const double expected_bz = mx*reference[6].value + my*reference[8].value + mz*reference[9].value;
    if (magnetic_z.derivatives != ((1u << 6) | (1u << 8) | (1u << 9)) ||
        !(std::abs(vz - reference[3].value) < 1e-13) || !(std::abs(bz - expected_bz) < 1e-13))
        return 8;

    std::cout << "TLI smoke test passed\n";
#else
    const auto grid = tli_mmsi_detail::make_grid(
        119.95, 120.05, 34.95, 35.05, 0.1, 0.1, 4);
    const std::vector<double> r2(4, 6371.2);
    const std::vector<double> r1(4, 6341.2);
    const std::vector<double> density(4, 2670.0);
    const auto mmsi = tli_mmsi_detail::point_estimate(
        grid, r2, r1, density, 35.0, 120.0, 6372.2,
        1.0e-14, 1.0e-9);
    for (double value : mmsi)
        if (!std::isfinite(value))
            return 2;

    const double trace2 = mmsi[4] + mmsi[7] + mmsi[9];
    const double scale2 = std::max({1.0, std::abs(mmsi[4]),
                                    std::abs(mmsi[7]), std::abs(mmsi[9])});
    if (std::abs(trace2) / scale2 > 1.0e-8)
        return 3;

    std::cout << "TLI-MMSI smoke test passed\n";
#endif
    return 0;
}
