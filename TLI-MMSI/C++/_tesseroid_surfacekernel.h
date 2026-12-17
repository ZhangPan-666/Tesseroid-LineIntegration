#pragma once
#include "_sphinterp.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace Phithreshold {

const double PI = 4.0 * std::atan(1.0);
const double Deg2Rad = PI / 180.0;
} // namespace Phithreshold

namespace Tesseroid {

namespace surfacekernel_detail {
struct SurfaceRay {
    std::array<double, 3> u;
    double chord, cos_lat;
};

inline SurfaceRay surface_ray(double lat, double lon, double obs_lat, double obs_lon) {
    const double deg = Phithreshold::Deg2Rad;
    const double cl = std::sin((90.0 - std::abs(lat)) * deg);
    const double co = std::sin((90.0 - std::abs(obs_lat)) * deg);
    const double dl = std::remainder(lon - obs_lon, 360.0);
    const double sl = std::sin(0.5 * dl * deg), sf = std::sin(0.5 * (lat - obs_lat) * deg);
    const double s = 2.0 * (sf * sf + co * cl * sl * sl);
    // Use the complementary angle for a ray close to the antipode.
    const bool opposite = std::abs(dl) > 90.0;
    const double back = (dl > 0.0 ? 180.0 - dl : -180.0 - dl) * deg;
    const double hb = std::sin(0.5 * back);
    const double north = co == 0.0 ? -std::copysign(1.0, obs_lat) * cl * std::cos(dl * deg)
                         : opposite
                             ? std::sin((lat + obs_lat) * deg) - 2.0 * std::sin(obs_lat * deg) * cl * hb * hb
                             : std::sin((lat - obs_lat) * deg) + 2.0 * std::sin(obs_lat * deg) * cl * sl * sl;
    return {{{north, cl * std::sin(opposite ? back : dl * deg), 1.0 - s}}, s, cl};
}

// Integrate the Cartesian Newton numerator polynomial times
// (1+2*alpha*t+beta*t*t)^(-n/2) on -1 <= t <= 1.
inline double radial_kernel(std::size_t component, const SurfaceRay &ray, double lo, double hi, double half) {
    const double mid = 0.5 * lo + 0.5 * hi;
    const double a = 1.0 + mid, u = mid + ray.chord;
    const double distance = std::sqrt(mid * mid + 2.0 * a * ray.chord);
    if (half == 0.0)
        return 0.0;
    if (ray.chord == 0.0 && std::min(lo, hi) <= 0.0 && std::max(lo, hi) >= 0.0)
        return std::numeric_limits<double>::quiet_NaN();
    if (std::abs(half) > 0.125 * distance && mid != lo && mid != hi)
        return radial_kernel(component, ray, lo, mid, 0.5 * half) +
               radial_kernel(component, ray, mid, hi, 0.5 * half);

    static constexpr int axes[20][3] = {{-1, -1, -1}, {0, -1, -1}, {1, -1, -1}, {2, -1, -1}, {0, 0, -1},
                                        {0, 1, -1},   {0, 2, -1},  {1, 1, -1},  {1, 2, -1},  {2, 2, -1},
                                        {0, 0, 0},    {0, 0, 1},   {0, 0, 2},   {0, 1, 1},   {0, 1, 2},
                                        {0, 2, 2},    {1, 1, 1},   {1, 1, 2},   {1, 2, 2},   {2, 2, 2}};
    const int order = component == 0 ? 0 : component < 4 ? 1 : component < 10 ? 2 : 3;
    const double inv = 1.0 / distance, ratio = half * inv, alpha = (u * inv) * ratio, beta = ratio * ratio;
    const double x[3] = {a * ray.u[0] * inv, a * ray.u[1] * inv, std::fma(mid, ray.u[2], -ray.chord) * inv};
    const double v[3] = {ratio * ray.u[0], ratio * ray.u[1], ratio * ray.u[2]};
    const int *axis = axes[component];
    double poly[6] = {order < 2 ? 1.0 : order == 2 ? 3.0 : 15.0};
    for (int j = 0; j < order; ++j) {
        const int axis_j = axis[j];
        for (int k = j + 1; k > 0; --k)
            poly[k] = std::fma(poly[k], x[axis_j], poly[k - 1] * v[axis_j]);
        poly[0] *= x[axis_j];
    }
    double c0 = 0.0, c1 = 0.0;
    if (order == 2 && axis[0] == axis[1])
        c0 = 1.0;
    if (order == 3) {
        for (int j = 0; j < 3; ++j)
            if (axis[(j + 1) % 3] == axis[(j + 2) % 3]) {
                c0 += 3.0 * x[axis[j]];
                c1 += 3.0 * v[axis[j]];
            }
    }
    poly[0] -= c0;
    poly[1] -= c1 + 2.0 * alpha * c0;
    poly[2] -= beta * c0 + 2.0 * alpha * c1;
    poly[3] -= beta * c1;
    for (int j = order + 2; j >= 0; --j) {
        double t = a * a * poly[j];
        if (j >= 1)
            t = std::fma(2.0 * a * half, poly[j - 1], t);
        if (j >= 2)
            t = std::fma(half * half, poly[j - 2], t);
        poly[j] = t;
    }
    // |coefficient j| <= binomial(n+j-1,j)*|ratio|^j, with n <= 7.
    const double q = std::abs(ratio);
    const int terms = q <= 1.0 / 1024 ? 7 : q <= 1.0 / 64 ? 13 : q <= 1.0 / 16 ? 21 : 29;
    const int n = 2 * order + 1;
    double previous = 0.0, current = 1.0, sum = 0.0;
    for (int j = 0; j < terms; ++j) {
        double integral = 0.0;
        for (int k = j % 2; k <= order + 2; k += 2)
            integral += poly[k] / (k + j + 1);
        sum = std::fma(current, integral, sum);
        const double next = -std::fma((2 * j + n) * alpha, current, (j - 1 + n) * beta * previous) / (j + 1);
        previous = current;
        current = next;
    }
    double scale = 2.0 * half * inv;
    for (int j = 0; j < order; ++j)
        scale *= inv;
    return scale * sum;
}
inline Matrix14 EvaluateSurfaceKernel(const std::vector<double> &R2, const std::vector<double> &R1,
                                      const std::vector<double> &rho, const Matrix14 &FaiI,
                                      const Matrix14 &LamdaI, const double r, const double fai,
                                      const double lamda, const double Lons, const double Lone,
                                      const double Lats, const double Late, const double dLon,
                                      const double dLat, const double Lon0s, const double Lon0e,
                                      const double Lat0s, const double Lat0e, std::size_t component) {
    constexpr int R = 14;
    constexpr int C = 14;

    Matrix14 Kernel;
    Matrix14 lower_gap, thickness, rho_interp;
    auto gap = [&](std::size_t i) { return R1[i] - r; };
    auto width = [&](std::size_t i) { return R2[i] - R1[i]; };

    sphinterp::SphBilinearInterp(Lons, Lone, Lats, Late, dLon, dLat, gap, width, rho, LamdaI, FaiI, Lon0s,
                                 Lon0e, Lat0s, Lat0e, lower_gap, thickness, rho_interp);

    for (int i = 0; i < R; ++i) {
        for (int j = 0; j < C; ++j) {
            const double weight = rho_interp(i, j);
            if (weight == 0.0 || thickness(i, j) == 0.0) {
                Kernel(i, j) = 0.0;
                continue;
            }

            const auto ray = surface_ray(FaiI(i, j), LamdaI(i, j), fai, lamda);
            const double half = 0.5 * (thickness(i, j) / r);
            const double lo = lower_gap(i, j) / r, hi = (lower_gap(i, j) + thickness(i, j)) / r;
            Kernel(i, j) = weight * ray.cos_lat * radial_kernel(component, ray, lo, hi, half);
        }
    }

    return Kernel;
}

} // namespace surfacekernel_detail
} // namespace Tesseroid
