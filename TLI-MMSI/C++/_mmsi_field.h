#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

#if defined(__AVX2__) && (defined(__FMA__) || defined(_MSC_VER) || defined(__INTEL_COMPILER))
#define TLI_MMSI_SIMD
#endif

namespace mmsi {
using std::abs;
using std::array;
using std::max;
using std::min;
using std::size_t;
using std::vector;
constexpr double rad = 3.14159265358979323846 / 180., R = 6386.2;
constexpr array<size_t, 20> order = {{0, 1, 2, 3, 4, 5, 7, 6, 8, 9, 10, 11, 12, 14, 13, 16, 17, 15, 18, 19}};
constexpr int tensor[10][3] = {{1, 2, 3},    {4, 5, 6},    {5, 7, 8},    {6, 8, 9},
                               {10, 11, 12}, {11, 13, 14}, {13, 16, 17}, {12, 14, 15},
                               {14, 17, 18}, {15, 18, 19}};
struct Columns {
    int begin, end;
};
constexpr Columns columns(bool magnetic, int select) {
    return select < 0 ? Columns{0, magnetic ? 10 : 20} : select == 0 ? Columns{1, 4} : Columns{select, select + 1};
}
using Vec = array<double, 3>;
using Frame = array<Vec, 3>;
using Fields = array<double, 20>;

inline Vec operator-(Vec a, Vec b) {
    return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
}
inline Vec operator*(double w, Vec v) {
    return {w * v[0], w * v[1], w * v[2]};
}
inline double dot(Vec a, Vec b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
inline double size(Vec v) {
    return std::sqrt(dot(v, v));
}
inline Vec rotate(const Frame& f, Vec a) {
    return {dot(f[0], a), dot(f[1], a), dot(f[2], a)};
}
inline Frame axes(double x, double y) {
    double c = std::cos(x * rad), s = std::sin(x * rad), p = std::cos(y * rad), q = std::sin(y * rad);
    return {{{-q * c, -q * s, p}, {-s, c, 0}, {p * c, p * s, q}}};
}

struct Rule {
    array<double, 15> point{}, weight{};
    void init(int q) {
        for (int i = 0; i < q; i++) {
            double x = std::cos(180 * rad * (i + .75) / (q + .5)), d = 0;
            for (int k = 0; k < 20; k++) {
                double a = 1, b = x;
                for (int n = 2; n <= q; n++) {
                    double y = ((2 * n - 1) * x * b - (n - 1) * a) / n;
                    a = b;
                    b = y;
                }
                d = q * (a - x * b) / (1 - x * x);
                double step = b / d;
                x -= step;
                if (abs(step) < 2e-16)
                    break;
            }
            point[i] = .5 * (1 + x);
            weight[i] = 1 / ((1 - x * x) * d * d);
        }
    }
};
struct QuadratureRules {
    Rule table[16];
    QuadratureRules() {
        for (int q : {3, 4, 5, 6, 7, 8, 9, 10, 15})
            table[q].init(q);
    }
    const Rule& operator[](int q) const { return table[q]; }
};
static const QuadratureRules gl;
struct Source {
    double top, thickness;
    Vec value;
};
inline Source mix(Source a, Source b, double t) {
    Source r{a.top + t * (b.top - a.top), a.thickness + t * (b.thickness - a.thickness), {}};
    for (int k = 0; k < 3; k++)
        r.value[k] = a.value[k] + t * (b.value[k] - a.value[k]);
    return r;
}
struct Box {
    double w, e, s, n;
};
struct Cell {
    Box box;
    int i, j;
    bool border;
};

template <bool M> struct Model {
    const array<const double*, 5>& src;
    int nx, ny;
    double step, west, south, radius;
    vector<Vec> magnetic;

    Model(const array<const double*, 5>& a, int cols, int rows, double spacing, double r)
        : src(a), nx(cols), ny(rows), step(spacing), west(-180. + step / 2), south(-90. + step / 2), radius(r) {
        if (!M)
            return;
        magnetic.resize(nx * ny);
        for (int i = 0; i < nx; i++)
            for (int j = 0; j < ny; j++) {
                int k = i * ny + j;
                auto f = axes(west + i * step, south + j * step);
                for (int m = 0; m < 3; m++)
                    magnetic[k][m] = f[0][m] * a[2][k] + f[1][m] * a[3][k] + f[2][m] * a[4][k];
            }
    }
    Source at(int i, int j) const {
        int k = i * ny + j;
        return {src[0][k] - radius, src[0][k] - src[1][k], M ? magnetic[k] : Vec{src[2][k], 0., 0.}};
    }
    template <class F> void panels(F visit) const {
        auto split = [&](Cell c) {
            if (step <= 1.) {
                visit(c);
                return;
            }
            Box b = c.box;
            int x = int(std::ceil(b.e - b.w)), y = int(std::ceil(b.n - b.s));
            for (int a = 0; a < x; a++)
                for (int v = 0; v < y; v++) {
                    c.box = {b.w + (b.e - b.w) * a / x, b.w + (b.e - b.w) * (a + 1) / x,
                             b.s + (b.n - b.s) * v / y, b.s + (b.n - b.s) * (v + 1) / y};
                    visit(c);
                }
        };
        for (int i = -1; i < nx; i++)
            for (int j = -1; j < ny; j++) {
                double w = max(-180., west + i * step), e = min(180., west + (i + 1) * step);
                double s = max(-90., south + j * step), n = min(90., south + (j + 1) * step);
                bool bx = i < 0 || i == nx - 1, by = j < 0 || j == ny - 1;
                if (!bx && !by) {
                    split(Cell{{w, e, s, n}, i, j, false});
                    continue;
                }
                int lx = bx ? 1 : 2, ly = by ? 1 : 2;
                for (int x = 0; x < lx; x++)
                    for (int y = 0; y < ly; y++) {
                        Box b{x ? .5 * (w + e) : w, x + 1 == lx ? e : .5 * (w + e), y ? .5 * (s + n) : s,
                              y + 1 == ly ? n : .5 * (s + n)};
                        split(Cell{b, max(0, min(nx - 1, i + x)), max(0, min(ny - 1, j + y)), true});
                    }
            }
    }
};

inline double sin_diff(double y, double b) {
    return 2 * std::cos(.5 * (y + b) * rad) * std::sin(.5 * (y - b) * rad);
}
}
