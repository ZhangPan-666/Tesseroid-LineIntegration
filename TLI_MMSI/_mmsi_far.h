#pragma once
#include "_mmsi_field.h"
#include <complex>
#ifdef TLI_MMSI_SIMD
#include <immintrin.h>
#endif
#include <utility>

namespace mmsi {
using Complex = std::complex<double>;
using Harmonics = vector<Complex>;
inline int harmonic_index(int n, int m) {
    return n * (n + 1) + m;
}
inline Harmonics harmonic_derivative(const Harmonics& c, int axis, double length, int p) {
    Harmonics out(c.size());
    for (int n = 1; n <= p; n++)
        for (int m = -n; m <= n; m++) {
            Complex v = c[harmonic_index(n, m)] / length;
            if (axis == 2) {
                if (abs(m) < n)
                    out[harmonic_index(n - 1, m)] += std::sqrt(double(n * n - m * m)) * v;
            } else {
                if (m < n - 1)
                    out[harmonic_index(n - 1, m + 1)] +=
                        std::sqrt(double((n - m) * (n - m - 1))) * v * (axis == 0 ? Complex(.5, 0) : Complex(0, -.5));
                if (m > 1 - n)
                    out[harmonic_index(n - 1, m - 1)] -=
                        std::sqrt(double((n + m) * (n + m - 1))) * v * (axis == 0 ? Complex(.5, 0) : Complex(0, .5));
            }
        }
    return out;
}

struct Quadrature {
    int angle, depth;
};

template <bool M, bool Gradient = false> class Expansion {
    static constexpr int limit = 32, channels = M ? 3 : 1, width = Gradient ? 4 : M ? 10 : 20;
    Vec origin;
    double length;
    int p;
    Quadrature q;
    struct Node {
        Vec pos, m;
    };
    vector<Node> nodes;
    array<Harmonics, width> coeff;

  public:
    explicit Expansion(Vec o, double scale, int degree, Quadrature rule)
        : origin(o), length(scale), p(degree), q(rule) {
        if (p > limit)
            throw std::runtime_error("Harmonics order too large");
        for (int k = 0; k < channels; k++)
            coeff[k].resize((p + 1) * (p + 1));
        nodes.reserve(4096);
    }

  private:
    void flush() {
        constexpr int batch = 64;
        alignas(64) double re[3][limit + 1][batch], im[3][limit + 1][batch];
        alignas(64) double x[batch], y[batch], z[batch], d[batch], f[batch], w[channels][batch];
        alignas(64) double wf[channels][batch];
        for (std::size_t st = 0; st < nodes.size(); st += batch) {
            const auto count = min<std::size_t>(batch, nodes.size() - st);
            for (std::size_t i = 0; i < count; i++) {
                const auto& a = nodes[st + i];
                f[i] = 1. / size(a.pos);
                auto unit = f[i] * a.pos;
                x[i] = unit[0];
                y[i] = unit[1];
                z[i] = unit[2];
                d[i] = length * f[i];
                for (int c = 0; c < channels; c++)
                    w[c][i] = a.m[c];
                re[0][0][i] = 1;
                im[0][0][i] = 0;
            }
            for (std::size_t i = count; i < batch; i++) {
                x[i] = y[i] = z[i] = d[i] = f[i] = re[0][0][i] = im[0][0][i] = 0;
                for (int c = 0; c < channels; c++)
                    w[c][i] = 0;
            }
            for (int n = 0; n <= p; n++) {
                int r = n % 3, b = (n + 2) % 3, a = (n + 1) % 3;
                for (int c = 0; c < channels; c++)
                    for (int i = 0; i < batch; i++)
                        wf[c][i] = w[c][i] * f[i];
                for (int m = 0; m <= n; m++) {
                    if (m < n - 1) {
                        double den = std::sqrt(double(n * n - m * m));
                        double s = (2. * n - 1) / den, t = std::sqrt(double((n - 1) * (n - 1) - m * m)) / den;
                        for (int i = 0; i < batch; i++) {
                            re[r][m][i] = s * z[i] * re[b][m][i] - t * re[a][m][i];
                            im[r][m][i] = s * z[i] * im[b][m][i] - t * im[a][m][i];
                        }
                    } else if (m == n - 1) {
                        double s = std::sqrt(2. * n - 1);
                        for (int i = 0; i < batch; i++) {
                            re[r][m][i] = s * z[i] * re[b][m][i];
                            im[r][m][i] = s * z[i] * im[b][m][i];
                        }
                    } else if (n > 0) {
                        double s = -std::sqrt((2. * n - 1) / (2 * n));
                        for (int i = 0; i < batch; i++) {
                            double u = re[b][m - 1][i], v = im[b][m - 1][i];
                            re[r][m][i] = s * (x[i] * u - y[i] * v);
                            im[r][m][i] = s * (x[i] * v + y[i] * u);
                        }
                    }
                    if (Gradient && n < (M ? 2 : 1))
                        continue;
                    for (int c = 0; c < channels; c++) {
#ifdef TLI_MMSI_SIMD
                        __m256d pr[4]{}, pi[4]{};
                        for (int i = 0; i < batch; i += 16)
                            for (int j = 0; j < 4; j++) {
                                auto v = _mm256_load_pd(wf[c] + i + 4 * j);
                                pr[j] = _mm256_fmadd_pd(_mm256_load_pd(re[r][m] + i + 4 * j), v, pr[j]);
                                pi[j] = _mm256_fnmadd_pd(_mm256_load_pd(im[r][m] + i + 4 * j), v, pi[j]);
                            }
                        auto sr = _mm256_add_pd(_mm256_add_pd(pr[0], pr[1]), _mm256_add_pd(pr[2], pr[3]));
                        auto si = _mm256_add_pd(_mm256_add_pd(pi[0], pi[1]), _mm256_add_pd(pi[2], pi[3]));
                        auto halves = _mm256_hadd_pd(sr, si);
                        auto sum = _mm_add_pd(_mm256_castpd256_pd128(halves), _mm256_extractf128_pd(halves, 1));
                        coeff[c][harmonic_index(n, m)] +=
                            Complex(_mm_cvtsd_f64(sum), _mm_cvtsd_f64(_mm_unpackhi_pd(sum, sum)));
#else
                        double sr = 0., si = 0.;
                        for (int i = 0; i < batch; ++i) {
                            sr += re[r][m][i] * wf[c][i];
                            si -= im[r][m][i] * wf[c][i];
                        }
                        coeff[c][harmonic_index(n, m)] += Complex(sr, si);
#endif
                    }
                }
                for (int i = 0; i < batch; i++)
                    f[i] *= d[i];
            }
        }
        nodes.clear();
    }

  public:
    void panel(const Model<M>& g, Cell c, Box box) {
        double dx = box.e - box.w, dy = box.n - box.s;
        if (dx <= 0 || dy <= 0)
            return;
        const Rule &ang = gl[q.angle], &depth = gl[q.depth];
        const double west = g.west + g.step * c.i, east = g.west + g.step * (c.i + 1);
        const double south = g.south + g.step * c.j, north = g.south + g.step * (c.j + 1);
        auto sw = g.at(c.i, c.j), se = sw, nw = sw, ne = sw;
        if (!c.border) {
            se = g.at(c.i + 1, c.j);
            nw = g.at(c.i, c.j + 1);
            ne = g.at(c.i + 1, c.j + 1);
        }
        const double du = sin_diff(north, south);
        for (int v = 0; v < q.angle; v++) {
            double lat = box.s + dy * ang.point[v], fy = c.border ? 0 : sin_diff(lat, south) / du;
            double cy = std::cos(lat * rad), sy = std::sin(lat * rad);
            auto left = mix(sw, nw, fy), right = mix(se, ne, fy);
            for (int u = 0; u < q.angle; u++) {
                double lon = box.w + dx * ang.point[u];
                auto z = mix(left, right, c.border ? 0 : (lon - west) / (east - west));
                Vec e{cy * std::cos(lon * rad), cy * std::sin(lon * rad), sy};
                double weight = rad * rad * dx * dy * cy * ang.weight[u] * ang.weight[v] * z.thickness;
                for (int k = 0; k < q.depth; k++) {
                    double r = g.radius + z.top - depth.point[k] * z.thickness;
                    nodes.push_back({r * e - origin, (weight * depth.weight[k] * r * r) * z.value});
                    if (nodes.size() == 4096)
                        flush();
                }
            }
        }
    }
    void finish() {
        flush();
        for (int k = 0; k < channels; k++)
            for (int n = 1; n <= p; n++)
                for (int m = 1; m <= n; m++)
                    coeff[k][harmonic_index(n, -m)] = (m % 2 ? -1. : 1.) * std::conj(coeff[k][harmonic_index(n, m)]);
        if (M) {
            auto u = harmonic_derivative(coeff[0], 0, length, p);
            for (int k = 1; k < 3; k++) {
                auto v = harmonic_derivative(coeff[k], k, length, p);
                for (std::size_t j = 0; j < u.size(); j++)
                    u[j] += v[j];
            }
            coeff[0] = std::move(u);
        }
        for (int i = 0; i < 3; i++)
            coeff[1 + i] = harmonic_derivative(coeff[0], i, length, p);
        if constexpr (Gradient)
            return;
        int k = 4, t = 10;
        for (int i = 0; i < 3; i++)
            for (int j = i; j < 3; j++) {
                coeff[k] = harmonic_derivative(coeff[i + 1], j, length, p);
                if (!M)
                    for (int l = j; l < 3; l++)
                        coeff[t++] = harmonic_derivative(coeff[k], l, length, p);
                k++;
            }
    }
    void add(Vec point, Fields& result) const {
        auto a = (1. / length) * (point - origin);
        double z = a[2], r2 = dot(a, a);
        Complex xy(a[0], a[1]);
        Complex h[3][limit + 1];
        h[0][0] = 1.;
        const int degree = Gradient ? p - (M ? 2 : 1) : p;
        for (int n = 0; n <= degree; n++) {
            int r = n % 3, b = (n + 2) % 3, t = (n + 1) % 3;
            for (int m = 0; m <= n; m++) {
                if (m < n - 1)
                    h[r][m] =
                        ((2. * n - 1) * z * h[b][m] - std::sqrt(double((n - 1) * (n - 1) - m * m)) * r2 * h[t][m]) /
                        std::sqrt(double(n * n - m * m));
                else if (m == n - 1)
                    h[r][m] = std::sqrt(2. * n - 1) * z * h[b][m];
                else if (n > 0)
                    h[r][m] = -std::sqrt((2. * n - 1) / (2 * n)) * xy * h[b][m - 1];
                for (int k = Gradient ? 1 : 0; k < width; k++)
                    result[k] += (m ? 2. : 1.) * std::real(coeff[k][harmonic_index(n, m)] * h[r][m]);
            }
        }
    }
};

template <bool M, int Select = -1> Fields local_frame(const Fields& v, const Frame& f) {
    Fields out{};
    for (int i = Select > 0 ? Select : 1; i <= (Select > 0 ? Select : 3); i++)
        for (int a = 0; a < 3; a++)
            out[i] += v[1 + a] * f[i - 1][a];
    if (Select >= 0)
        return out;
    out[0] = v[0];
    double two[3][3], three[3][3][3];
    int k = 4, t = 10;
    for (int i = 0; i < 3; i++)
        for (int j = i; j < 3; j++) {
            two[i][j] = two[j][i] = v[k++];
            if (!M)
                for (int l = j; l < 3; l++) {
                    three[i][j][l] = three[i][l][j] = three[j][i][l] = three[j][l][i] = three[l][i][j] =
                        three[l][j][i] = v[t++];
                }
        }
    k = 4;
    t = 10;
    for (int i = 0; i < 3; i++) {
        for (int j = i; j < 3; j++) {
            for (int a = 0; a < 3; a++)
                for (int b = 0; b < 3; b++)
                    out[k] += f[i][a] * f[j][b] * two[a][b];
            k++;
            if (!M)
                for (int l = j; l < 3; l++) {
                    for (int a = 0; a < 3; a++)
                        for (int b = 0; b < 3; b++)
                            for (int c = 0; c < 3; c++)
                                out[t] += f[i][a] * f[j][b] * f[l][c] * three[a][b][c];
                    t++;
                }
        }
    }
    return out;
}

struct SurfaceRay {
    Vec u;
    double chord, cos_lat;
};

inline SurfaceRay band_ray(double lat, double lon, double obs_lat, double obs_lon) {
    const double cl = std::sin((90. - abs(lat)) * rad), co = std::sin((90. - abs(obs_lat)) * rad);
    const double dl = lon - obs_lon;
    const double sl = std::sin(.5 * dl * rad), sf = std::sin(.5 * (lat - obs_lat) * rad);
    const double s = 2. * (sf * sf + co * cl * sl * sl);
    const double north = std::sin((lat - obs_lat) * rad) + 2. * std::sin(obs_lat * rad) * cl * sl * sl;
    return {{north, cl * std::sin(dl * rad), 1. - s}, s, cl};
}

template <bool M, int Select> void radial_all(const SurfaceRay& ray, double lo, double hi, double half, double* out) {
    if (half == 0.)
        return;
    const double m = .5 * lo + .5 * hi, a = 1. + m;
    const double d = std::sqrt(m * m + 2. * a * ray.chord);
    if (!(d > 0.))
        throw std::runtime_error("Singular ray");
    if (std::abs(half) > .125 * d) {
        radial_all<M, Select>(ray, lo, m, .5 * half, out);
        radial_all<M, Select>(ray, m, hi, .5 * half, out);
        return;
    }
    const double inv = 1. / d, h = half * inv, b = h * h, A = 2. * (m + ray.chord) * inv * h;
    const double q = std::abs(h);
    const int count = q <= 1. / 1024 ? 7 : q <= 1. / 64 ? 13 : q <= 1. / 16 ? 21 : 29;
    static constexpr double odd[] = {1.,      1. / 3,  1. / 5,  1. / 7,  1. / 9,  1. / 11, 1. / 13,
                                     1. / 15, 1. / 17, 1. / 19, 1. / 21, 1. / 23, 1. / 25, 1. / 27,
                                     1. / 29, 1. / 31, 1. / 33, 1. / 35, 1. / 37};
    double mu[9]{}, prev = 0., next = 1.;
    for (int j = 0; j < count; j++) {
        for (int k = j % 2; k <= 8; k += 2)
            mu[k] = std::fma(next, odd[(j + k) / 2], mu[k]);
        double f = -std::fma((j + 3.5) * A, next, (j + 6.) * b * prev) / (j + 1);
        prev = next;
        next = f;
    }
    double v7[7], v5[5], v3[3];
    for (int i = 0; i < 7; i++)
        v7[i] = a * a * mu[i] + half * (2. * a * mu[i + 1] + half * mu[i + 2]);
    for (int i = 0; i < 5; i++)
        v5[i] = v7[i] + A * v7[i + 1] + b * v7[i + 2];
    for (int i = 0; i < 3; i++)
        v3[i] = v5[i] + A * v5[i + 1] + b * v5[i + 2];
    const double s0 = 2. * h, s1 = s0 * inv;
    const double xz = std::fma(m, ray.u[2], -ray.chord) * inv, uz = h * ray.u[2];
    if (!M && Select >= 0) {
        out[3] += s1 * (xz * v3[0] + uz * v3[1]);
        return;
    }
    const double s2 = s1 * inv;
    const double x[] = {a * ray.u[0] * inv, a * ray.u[1] * inv, xz};
    const double u[] = {h * ray.u[0], h * ray.u[1], uz};
    double g[3];
    if (Select < 0) {
        out[0] += s0 * (v3[0] + A * v3[1] + b * v3[2]);
        for (int i = 0; i < 3; i++) {
            out[i + 1] += s1 * (x[i] * v3[0] + u[i] * v3[1]);
            g[i] = 3. * (x[i] * v5[0] + u[i] * v5[1]);
        }
    }
    int t = 4, r = 10;
    for (int i = 0; i < 3; i++)
        for (int j = i; j < 3; j++, t++) {
            if (Select > 0 && i != Select - 1 && j != Select - 1)
                continue;
            double c = x[i] * x[j], e = x[i] * u[j] + u[i] * x[j], f = u[i] * u[j];
            out[t] += s2 * (3. * (c * v5[0] + e * v5[1] + f * v5[2]) - (i == j ? v3[0] : 0.));
            if (Select >= 0)
                continue;
            const double s3 = s2 * inv;
            double w = c * v7[0] + e * v7[1] + f * v7[2], z = c * v7[1] + e * v7[2] + f * v7[3];
            for (int k = j; k < 3; k++) {
                double v = 15. * (x[k] * w + u[k] * z);
                if (i == j)
                    v -= g[k];
                if (j == k)
                    v -= g[i];
                if (i == k)
                    v -= g[j];
                out[r++] += s3 * v;
            }
        }
}

inline void accumulate_term(double x, double& sum, double& error) {
    double t = sum + x;
    error += std::abs(sum) >= std::abs(x) ? (sum - t) + x : (x - t) + sum;
    sum = t;
}
template <class Emit> void difference(Box b, Box h, Emit panel) {
    double w = max(h.w, b.w), e = min(h.e, b.e), s = max(h.s, b.s), n = min(h.n, b.n);
    if (w >= e || s >= n) {
        panel(b);
        return;
    }
    if (s > b.s)
        panel(Box{b.w, b.e, b.s, s});
    if (n < b.n)
        panel(Box{b.w, b.e, n, b.n});
    if (w > b.w)
        panel(Box{b.w, w, s, n});
    if (e < b.e)
        panel(Box{e, b.e, s, n});
}

template <bool M, int Select = -1> Fields band(const Model<M>& g, Box box, double x, double y, int q) {
    constexpr Columns cols = columns(M, Select);
    const auto& rule = gl[q];
    Frame frame = M ? axes(x, y) : Frame{};
    Fields sum{}, err{};
    double area = 0;
    auto split = [&](double lo, double hi, double origin, auto emit) {
        int i = int(std::floor((lo - origin) / g.step)) - 1;
        for (; origin + i * g.step < hi; ++i) {
            double a = origin + i * g.step, b = origin + (i + 1) * g.step;
            double l = max(lo, a), h = min(hi, b);
            if (l >= h)
                continue;
            int n = int(std::ceil(h - l));
            double left = l;
            for (int k = 1; k <= n; ++k) {
                double right = k == n ? h : l + (h - l) * k / n;
                emit(i, a, b, left, right - left);
                left = right;
            }
        }
    };
    difference(box, {x - 1, x + 1, y - 1, y + 1}, [&](Box b) {
        if (b.w < x + 1 && b.e > x - 1 && b.s < y + 1 && b.n > y - 1)
            throw std::logic_error("Overlapping H1");
        split(b.w, b.e, g.west, [&](int i, double west, double east, double w, double dx) {
            split(b.s, b.n, g.south, [&](int j, double south, double north, double s, double dy) {
                area += dx * dy;
                double du = sin_diff(north, south);
                for (int v = 0; v < q; v++) {
                    double lat = s + dy * rule.point[v], fy = sin_diff(lat, south) / du;
                    auto left = mix(g.at(i, j), g.at(i, j + 1), fy),
                         right = mix(g.at(i + 1, j), g.at(i + 1, j + 1), fy);
                    for (int u = 0; u < q; u++) {
                        double lon = w + dx * rule.point[u];
                        auto z = mix(left, right, (lon - west) / (east - west));
                        if (z.thickness == 0)
                            continue;
                        auto ray = band_ray(lat, lon, y, x);
                        double da = dx * dy * rad * rad * rule.weight[u] * rule.weight[v] * ray.cos_lat;
                        double lo = (z.top - z.thickness) / g.radius, hi = z.top / g.radius;
                        double half = .5 * z.thickness / g.radius;
                        constexpr int terms = Select < 0 ? 20 : M ? 10 : 4;
                        double a[terms]{};
                        radial_all<M, Select>(ray, lo, hi, half, a);
                        for (int k = M ? (Select < 0 ? 1 : 4) : cols.begin; k < terms; k++) {
                            double factor = k == 0 ? g.radius * g.radius : k < 4 ? g.radius : k < 10 ? 1. : 1. / g.radius;
                            a[k] *= da * factor;
                        }
                        if (M) {
                            const auto m = rotate(frame, z.value);
                            for (int k = cols.begin; k < cols.end; k++) {
                                double d = 0;
                                for (int l = 0; l < 3; l++)
                                    d += m[l] * a[tensor[k][l]];
                                accumulate_term(d, sum[k], err[k]);
                            }
                        } else
                            for (int k = cols.begin; k < cols.end; k++)
                                accumulate_term(z.value[0] * a[order[k]], sum[k], err[k]);
                    }
                }
            });
        });
    });
    if (abs(area + 4 - (box.e - box.w) * (box.n - box.s)) > 1.e-10)
        throw std::logic_error("Incomplete partition");
    for (int k = cols.begin; k < cols.end; k++)
        sum[k] += err[k];
    return sum;
}
}
