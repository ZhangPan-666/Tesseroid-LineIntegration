#pragma once
#include "_mmsi_field.h"
#ifdef TLI_MMSI_SIMD
#include <immintrin.h>
#endif

namespace mmsi {
namespace slope {

#ifdef TLI_MMSI_SIMD
#if defined(__clang__)
using D = double __attribute__((ext_vector_type(4)));
inline __m256d lanes(D x) {
    return x;
}
#else
struct D {
    __m256d data;
    D() = default;
    D(double v) : data(_mm256_set1_pd(v)) {}
    D(double a, double b, double c, double d) : data(_mm256_setr_pd(a, b, c, d)) {}
    D(__m256d v) : data(v) {}
    friend D operator+(D a, D b) { return _mm256_add_pd(a.data, b.data); }
    friend D operator-(D a, D b) { return _mm256_sub_pd(a.data, b.data); }
    friend D operator*(D a, D b) { return _mm256_mul_pd(a.data, b.data); }
    friend D operator/(D a, D b) { return _mm256_div_pd(a.data, b.data); }
    D operator-() const { return _mm256_xor_pd(data, _mm256_set1_pd(-0.)); }
};

inline __m256d lanes(D x) {
    return x.data;
}
#endif
inline void store(double* p, D x) { _mm256_storeu_pd(p, lanes(x)); }
inline D root(D x) { return _mm256_sqrt_pd(lanes(x)); }
#else
struct D {
    double a, b, c, d;
    D() = default;
    D(double x) : a(x), b(x), c(x), d(x) {}
    D(double x, double y, double z, double w) : a(x), b(y), c(z), d(w) {}
    friend D operator+(D x, D y) { return {x.a + y.a, x.b + y.b, x.c + y.c, x.d + y.d}; }
    friend D operator-(D x, D y) { return {x.a - y.a, x.b - y.b, x.c - y.c, x.d - y.d}; }
    friend D operator*(D x, D y) { return {x.a * y.a, x.b * y.b, x.c * y.c, x.d * y.d}; }
    friend D operator/(D x, D y) { return {x.a / y.a, x.b / y.b, x.c / y.c, x.d / y.d}; }
    D operator-() const { return {-a, -b, -c, -d}; }
};
inline void store(double* p, D x) {
    p[0] = x.a;
    p[1] = x.b;
    p[2] = x.c;
    p[3] = x.d;
}
inline D root(D x) { return {std::sqrt(x.a), std::sqrt(x.b), std::sqrt(x.c), std::sqrt(x.d)}; }
#endif
using Vec = array<D, 3>;
constexpr double ri = 1. / R;

inline D log1p4(D x) {
    double u[4];
    store(u, x);
    return {std::log1p(u[0]), std::log1p(u[1]), std::log1p(u[2]), std::log1p(u[3])};
}
inline D dot(Vec a, Vec b) {
    return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
}
inline Vec mix(Vec a, Vec b, double x, double y) {
    return {x * a[0] + y * b[0], x * a[1] + y * b[1], x * a[2] + y * b[2]};
}

struct Observer {
    double phi, cp, sp;
    explicit Observer(double lat) : phi(lat), cp(std::cos(lat * rad)), sp(std::sin(lat * rad)) {}
};

struct Quadrature {
    int count;
    const double *node, *weight;
};
constexpr double nodes8[] = {.98014492824876809, .89833323870681336, .7627662049581645,  .59171732124782495,
                             .40828267875217505, .2372337950418355,  .10166676129318664, .019855071751231912};
constexpr double weights8[] = {.05061426814518824, .11119051722668724, .15685332293894361, .181341891689181,
                               .181341891689181,   .15685332293894361, .11119051722668724, .05061426814518824};
using State = array<double, 5>;
struct Panel {
    Box p;
    array<State, 4> f;
};
struct Material {
    double c, x, y, xy;
    double cov(const Material& m) const { return (x * m.x + y * m.y + xy * m.xy / 3) / 3; }
};
inline Material bilinear(double a, double b, double c, double d) {
    return {.25 * ((a + b) + (c + d)), .25 * ((b - a) + (d - c)), .25 * ((c - a) + (d - b)),
            .25 * ((d - c) - (b - a))};
}
struct Angle {
    double s, c, bend;
};
inline Angle trig(double x) {
    x *= rad;
    double s = std::sin(.5 * x), c = std::cos(.5 * x);
    return {2 * s * c, 1 - 2 * s * s, 2 * s * s};
}
struct Lat {
    double s, c;
    Angle a;
};
inline Lat latitude(const Observer& o, double f) {
    Angle a = trig(f - o.phi);
    return {o.sp * a.c + o.cp * a.s, o.cp * a.c - o.sp * a.s, a};
}
struct Longitude {
    Angle w, e, m;
    double width;
    array<Angle, 8> z;
    void init(double l, double h, const Quadrature& q) {
        w = trig(l);
        e = trig(h);
        m = trig(.5 * (l + h));
        width = (h - l) * rad;
        for (int i = 0; i < q.count; i++)
            z[i] = trig(l + (h - l) * q.node[i]);
    }
};
struct Latitude {
    Lat s, n;
    double u, width, du;
    array<Lat, 8> z;
    void init(const Observer& o, double l, double h, const Quadrature& q) {
        s = latitude(o, l);
        n = latitude(o, h);
        width = (h - l) * rad;
        du = sin_diff(h, l);
        u = .5 * (std::sin(h * rad) + std::sin(l * rad));
        for (int i = 0; i < q.count; i++)
            z[i] = latitude(o, l + (h - l) * q.node[i]);
    }
};

template <int Degree> struct Terms;
template <> struct Terms<1> { D c, x; };
template <> struct Terms<2> { D c, x, y, xx, xy, yy; };
template <> struct Terms<3> { D c, x, y, xx, xy, yy, xxx, xxy, xyy, yyy; };

template <bool M, int Select> struct Eval {
    static constexpr int first = columns(M, Select).begin;
    static constexpr int last = columns(M, Select).end;
    static constexpr int degree = Select < 0 ? 3 : M ? 2 : 1;
    static constexpr int count = Select < 0 ? 20 : last - first;
    static constexpr int width = Select < 0 ? 20 : M ? (Select == 0 ? 10 : 7) : 2;
    static constexpr int channels = M ? 3 : 1, traits = M ? 5 : 2;

    struct B : Terms<degree> {
        template <class F> B combine(const B& b, F f) const {
            B r;
            r.c = f(this->c, b.c);
            r.x = f(this->x, b.x);
            if constexpr (degree >= 2) {
                r.y = f(this->y, b.y);
                r.xx = f(this->xx, b.xx);
                r.xy = f(this->xy, b.xy);
                r.yy = f(this->yy, b.yy);
            }
            if constexpr (degree == 3) {
                r.xxx = f(this->xxx, b.xxx);
                r.xxy = f(this->xxy, b.xxy);
                r.xyy = f(this->xyy, b.xyy);
                r.yyy = f(this->yyy, b.yyy);
            }
            return r;
        }
        B operator+(const B& b) const { return combine(b, [](D u, D v) { return u + v; }); }
        B operator-(const B& b) const { return combine(b, [](D u, D v) { return u - v; }); }
        B operator*(D s) const { return combine(*this, [s](D u, D) { return u * s; }); }
        B operator*(const B& b) const {
            const B& a = *this;
            B r;
            r.c = a.c * b.c;
            r.x = a.x * b.c + a.c * b.x;
            if constexpr (degree >= 2) {
                r.y = a.y * b.c + a.c * b.y;
                r.xx = a.xx * b.c + a.x * b.x + a.c * b.xx;
                r.xy = a.xy * b.c + a.x * b.y + a.y * b.x + a.c * b.xy;
                r.yy = a.yy * b.c + a.y * b.y + a.c * b.yy;
            }
            if constexpr (degree == 3) {
                r.xxx = a.xxx * b.c + a.xx * b.x + a.x * b.xx + a.c * b.xxx;
                r.xxy = a.xxy * b.c + a.xx * b.y + a.xy * b.x + a.x * b.xy + a.y * b.xx + a.c * b.xxy;
                r.xyy = a.xyy * b.c + a.yy * b.x + a.xy * b.y + a.y * b.xy + a.x * b.yy + a.c * b.xyy;
                r.yyy = a.yyy * b.c + a.yy * b.y + a.y * b.yy + a.c * b.yyy;
            }
            return r;
        }
        B shiftedX() const {
            B r{};
            r.x = this->c;
            if constexpr (degree >= 2) {
                r.xx = this->x;
                r.xy = this->y;
            }
            if constexpr (degree == 3) {
                r.xxx = this->xx;
                r.xxy = this->xy;
                r.xyy = this->yy;
            }
            return r;
        }
        B affine(D a, D b, D d) const {
            B r = *this * a + shiftedX() * b;
            if constexpr (degree >= 2) {
                r.y = r.y + this->c * d;
                r.xy = r.xy + this->x * d;
                r.yy = r.yy + this->y * d;
            }
            if constexpr (degree == 3) {
                r.xxy = r.xxy + this->xx * d;
                r.xyy = r.xyy + this->xy * d;
                r.yyy = r.yyy + this->yy * d;
            }
            return r;
        }
        B reciprocal() const {
            const B& a = *this;
            B r;
            D v = 1. / a.c, n = -v * v;
            r.c = v;
            r.x = n * a.x;
            if constexpr (degree >= 2) {
                D v3 = v * v * v;
                r.y = n * a.y;
                r.xx = n * a.xx + v3 * a.x * a.x;
                r.xy = n * a.xy + 2 * v3 * a.x * a.y;
                r.yy = n * a.yy + v3 * a.y * a.y;
                if constexpr (degree == 3) {
                    D f = -v3 * v;
                    r.xxx = n * a.xxx + 2 * v3 * a.x * a.xx + f * a.x * a.x * a.x;
                    r.xxy = n * a.xxy + 2 * v3 * (a.x * a.xy + a.y * a.xx) + 3 * f * a.x * a.x * a.y;
                    r.xyy = n * a.xyy + 2 * v3 * (a.x * a.yy + a.y * a.xy) + 3 * f * a.x * a.y * a.y;
                    r.yyy = n * a.yyy + 2 * v3 * a.y * a.yy + f * a.y * a.y * a.y;
                }
            }
            return r;
        }
        B divR() const {
            B r;
            r.c = this->c * ri;
            r.x = (this->x - r.c) * ri;
            if constexpr (degree >= 2) {
                r.y = this->y * ri;
                r.xx = (this->xx - r.x) * ri;
                r.xy = (this->xy - r.y) * ri;
                r.yy = this->yy * ri;
            }
            if constexpr (degree == 3) {
                r.xxx = (this->xxx - r.xx) * ri;
                r.xxy = (this->xxy - r.xy) * ri;
                r.xyy = (this->xyy - r.yy) * ri;
                r.yyy = this->yyy * ri;
            }
            return r;
        }
        B divAngle(D den, D slope) const {
            B r;
            r.c = this->c * den;
            r.x = this->x * den;
            if constexpr (degree >= 2) {
                r.y = (this->y - slope * r.c) * den;
                r.xx = this->xx * den;
                r.xy = (this->xy - slope * r.x) * den;
                r.yy = (this->yy - slope * r.y) * den;
            }
            if constexpr (degree == 3) {
                r.xxx = this->xxx * den;
                r.xxy = (this->xxy - slope * r.xx) * den;
                r.xyy = (this->xyy - slope * r.xy) * den;
                r.yyy = (this->yyy - slope * r.yy) * den;
            }
            return r;
        }
    };
    struct Poly {
        D c, y, yy, yyy;
        Poly(D a, D b, D d = 0., D e = 0.) : c(a), y(b), yy(d), yyy(e) {}
        Poly(double a = 0.) : Poly(a, 0.) {}
        explicit Poly(const B& h) : Poly(h.c, 0.) {
            if constexpr (degree >= 2) {
                y = h.y;
                yy = h.yy;
            }
            if constexpr (degree == 3)
                yyy = h.yyy;
        }
        friend Poly operator+(Poly a, Poly b) {
            return {a.c + b.c, degree >= 2 ? a.y + b.y : D(0.), degree >= 2 ? a.yy + b.yy : D(0.),
                    degree == 3 ? a.yyy + b.yyy : D(0.)};
        }
        friend Poly operator-(Poly a, Poly b) {
            return {a.c - b.c, degree >= 2 ? a.y - b.y : D(0.), degree >= 2 ? a.yy - b.yy : D(0.),
                    degree == 3 ? a.yyy - b.yyy : D(0.)};
        }
        friend Poly operator*(Poly a, Poly b) {
            Poly r(a.c * b.c, 0.);
            if constexpr (degree >= 2) {
                r.y = a.y * b.c + a.c * b.y;
                r.yy = a.yy * b.c + a.y * b.y + a.c * b.yy;
            }
            if constexpr (degree == 3)
                r.yyy = a.yyy * b.c + a.yy * b.y + a.y * b.yy + a.c * b.yyy;
            return r;
        }
        friend Poly operator*(double k, Poly a) {
            return {a.c * k, degree >= 2 ? a.y * k : D(0.), degree >= 2 ? a.yy * k : D(0.),
                    degree == 3 ? a.yyy * k : D(0.)};
        }
        friend Poly operator/(Poly a, Poly b) {
            D t = 1. / b.c;
            Poly r(a.c * t, 0.);
            if constexpr (degree >= 2) {
                r.y = (a.y - b.y * r.c) * t;
                r.yy = (a.yy - b.yy * r.c - b.y * r.y) * t;
            }
            if constexpr (degree == 3)
                r.yyy = (a.yyy - b.yyy * r.c - b.yy * r.y - b.y * r.yy) * t;
            return r;
        }
    };
    static Poly logp(Poly a) {
        Poly r(log1p4(a.c), 0.);
        if constexpr (degree >= 2) {
            D u = 1. / (1. + a.c), h = a.y * u;
            r.y = h;
            r.yy = a.yy * u - .5 * h * h;
            if constexpr (degree == 3)
                r.yyy = a.yyy * u - h * a.yy * u + h * h * h / 3.;
        }
        return r;
    }
    struct Cart {
        array<D, width> a;
        Cart operator+(const Cart& b) const {
            Cart t;
            for (int i = 0; i < width; i++)
                t.a[i] = a[i] + b.a[i];
            return t;
        }
        Cart operator-(const Cart& b) const {
            Cart t;
            for (int i = 0; i < width; i++)
                t.a[i] = a[i] - b.a[i];
            return t;
        }
        Cart operator*(D v) const {
            Cart t;
            for (int i = 0; i < width; i++)
                t.a[i] = a[i] * v;
            return t;
        }
        Cart linear(Vec v) const {
            if constexpr (degree == 1)
                return {{0., v[2] * a[0]}};
            else {
                D x = v[0], y = v[1], z = v[2];
                Cart t;
                t.a[0] = 0.;
                t.a[1] = x * a[0];
                t.a[2] = y * a[0];
                t.a[3] = z * a[0];
                if constexpr (Select > 0) {
                    for (int j = 0; j < 3; j++) {
                        D b = v[Select - 1] * a[j + 1];
                        t.a[4 + j] = j + 1 == Select ? b : b + v[j] * a[Select];
                    }
                } else {
                    t.a[4] = x * a[1];
                    t.a[5] = x * a[2] + y * a[1];
                    t.a[6] = x * a[3] + z * a[1];
                    t.a[7] = y * a[2];
                    t.a[8] = y * a[3] + z * a[2];
                    t.a[9] = z * a[3];
                }
                if constexpr (degree == 3) {
                    t.a[10] = x * a[4];
                    t.a[11] = x * a[5] + y * a[4];
                    t.a[12] = x * a[6] + z * a[4];
                    t.a[13] = x * a[7] + y * a[5];
                    t.a[14] = x * a[8] + y * a[6] + z * a[5];
                    t.a[15] = x * a[9] + z * a[6];
                    t.a[16] = y * a[7];
                    t.a[17] = y * a[8] + z * a[7];
                    t.a[18] = y * a[9] + z * a[8];
                    t.a[19] = z * a[9];
                }
                return t;
            }
        }
    };
    struct Sum {
        D s[count]{}, c[count]{};
        void add(int i, D x, D w) {
            D v = w * x - c[i], t = s[i] + v;
            c[i] = (t - s[i]) - v;
            s[i] = t;
        }
        double value(int i, int fact) const {
            double x[4];
            store(x, s[i]);
            return ((x[0] + x[2]) + (x[1] + x[3])) * fact;
        }
        Fields tensor() const {
            constexpr int fact[20] = {1, 1, 1, 1, 2, 1, 1, 2, 1, 2, 6, 2, 2, 2, 1, 2, 6, 2, 2, 6};
            Fields a{};
            for (int i = 0; i < count; i++)
                a[i] = value(i, fact[i]);
            return a;
        }
    };
    struct Ray {
        Vec n, nu;
        D tau;
        Cart lift(const B& a) const {
            if constexpr (degree == 1)
                return {{a.c, a.x}};
            else {
                D x = -n[0], y = -n[1], z = n[2], xx = x * x, xy = x * y, yy = y * y;
                double h = .5 * ri;
                D H = h * (a.x + z * a.y), ab = a.xy - ri * a.y;
                Cart t;
                t.a[0] = a.c;
                t.a[1] = x * a.y;
                t.a[2] = y * a.y;
                t.a[3] = a.x;
                if constexpr (Select > 0) {
                    t.a[4] = Select == 1 ? H + xx * a.yy : Select == 2 ? 2 * xy * a.yy : x * ab;
                    t.a[5] = Select == 1 ? 2 * xy * a.yy : Select == 2 ? H + yy * a.yy : y * ab;
                    t.a[6] = Select == 1 ? x * ab : Select == 2 ? y * ab : a.xx;
                } else {
                    t.a[4] = H + xx * a.yy;
                    t.a[5] = 2 * xy * a.yy;
                    t.a[6] = x * ab;
                    t.a[7] = H + yy * a.yy;
                    t.a[8] = y * ab;
                    t.a[9] = a.xx;
                }
                if constexpr (degree == 3) {
                    D G = h * (2 * a.xx - ri * a.x + z * (ab - ri * a.y)), K = h * (ab + 2 * z * a.yy);
                    D A = a.xxy - ri * ab, U = a.xyy - 2 * ri * a.yy;
                    t.a[10] = x * (K + xx * a.yyy);
                    t.a[11] = y * (K + 3 * xx * a.yyy);
                    t.a[12] = G + xx * U;
                    t.a[13] = x * (K + 3 * yy * a.yyy);
                    t.a[14] = 2 * xy * U;
                    t.a[15] = x * A;
                    t.a[16] = y * (K + yy * a.yyy);
                    t.a[17] = G + yy * U;
                    t.a[18] = y * A;
                    t.a[19] = a.xxx;
                }
                return t;
            }
        }
        Cart affine(const Cart& u) const { return u * (nu[2] * R) + u.linear(nu); }
    };
    struct Coeff {
        B C, D0;
    };
    struct Endpoint {
        B d, z, f;
        Coeff h;
        B slope;
        Endpoint(const Ray& ray, double offset) {
            double g = -offset, s = R + offset;
            D t = ray.tau;
            D v = root(g * g + (2 * s * R) * t), iv = 1. / v;
            d.c = v;
            d.x = (g + s * t) * iv;
            if constexpr (degree >= 2) {
                d.y = s * iv;
                d.xx = .5 * (1. - d.x * d.x) * iv;
                d.xy = (s * ri - d.x * d.y) * iv;
                d.yy = -.5 * d.y * d.y * iv;
            }
            if constexpr (degree == 3) {
                d.xxx = -d.x * d.xx * iv;
                d.xxy = -(d.x * d.xy + d.y * d.xx) * iv;
                d.xyy = -(d.x * d.yy + d.y * d.xy) * iv;
                d.yyy = -d.y * d.yy * iv;
            }
            B dg = d;
            dg.c = dg.c + g;
            dg.x = dg.x + 1.;
            f = dg.reciprocal();
            z = f * g + f.shiftedX();
            h.C = (f * (-2 * s * s)).divAngle(1. / (2. - t), -ri);
            B q = z;
            q.c = q.c + 1.;
            h.D0 = (h.C * q).affine(-t / 3., 0., -ri / 3.);
            B A = d.reciprocal().affine(.5 * (R + s), .5, 0.);
            A.c = A.c + 1.5;
            slope = (h.C * A) * (1. / s);
        }
    };
    static B layer(Poly f, const B& d) {
        B r;
        r.c = f.c;
        r.x = (2 * f.c + d.c) * ri;
        if constexpr (degree >= 2) {
            r.y = f.y;
            r.xx = (r.x + d.x) * (.5 * ri);
            r.xy = (2 * f.y + d.y) * ri;
            r.yy = f.yy;
        }
        if constexpr (degree == 3) {
            r.xxx = d.xx * (ri / 3.);
            r.xxy = (r.xy + d.xy) * (.5 * ri);
            r.xyy = (2 * f.yy + d.yy) * ri;
            r.yyy = f.yyy;
        }
        return r;
    }
    static Coeff bulk(const Ray& ray, const Endpoint& lo, const Endpoint& hi, double da0, double db0) {
        double w = db0 - da0, ga = -da0, gb = -db0, a = R + da0, b = R + db0;
        Poly t(ray.tau, ri), da(lo.d), db(hi.d), za(lo.z), zb(hi.z);
        Poly dd = (2 * R * t - (ga + gb)) / (da + db);
        Poly dz = (Poly() - da - ga * dd) / ((da + ga) * (db + gb));
        Poly fa = R + (R + 2 * a) * za, fb = R + (R + 2 * b) * zb;
        Poly df = 2 * zb + (R + 2 * a) * dz;
        Poly dq = (2. / 3) * ((a + b) * fb + a * a * (df - fa * (dd + 1.) / (da + (R + a)))) / (db + (R + b));
        Poly log = logp((2 * w) / (da + db - w));
        double A = w * (a * a + a * b + b * b) / (3 * R);
        Poly C = .5 * (w * (dq - R * dd) - R * R * (1. - t) * log) - A / (2. - t);
        B dc = lo.h.C * a - hi.h.C * b, dtau{};
        if constexpr (M)
            dtau = lo.h.D0 * a - hi.h.D0 * b;
        if (w < .05) {
            B sum{};
            sum.c = 2 * R * ray.tau - (ga + gb);
            sum.x = 2 * (ray.tau - 1);
            if constexpr (degree >= 2) {
                sum.y = 2.;
                sum.xy = 2 * ri;
            }
            B one{};
            one.c = 1.;
            B df = (one - sum * (lo.d + hi.d).reciprocal()) * lo.f * hi.f;
            B dC = ((lo.f * (a + b) + df * (b * b)) * (-2.)).divAngle(1. / (2. - ray.tau), -ri);
            dc = (lo.h.C + dC * b) * (-w);
            if constexpr (M) {
                B dz = df.affine(gb, 1., 0.) - lo.f;
                B dD = (dC * (hi.z + one) + lo.h.C * dz).affine(-ray.tau / 3., 0., -ri / 3.);
                dtau = (lo.h.D0 + dD * b) * (-w);
            }
        }
        Coeff result{layer(C, dc), {}};
        if constexpr (M) {
            Poly B1 = db + gb - db * zb, dB = dd * (1. - zb) - 1. - da * dz;
            Poly dt = R * (dd * (db * db + db * da + da * da) - 2 * ((ga - b) * B1 + a * ga * dB));
            Poly I = .5 * (w * (db + (R * t - ga) * dd) + R * R * t * (2. - t) * log);
            Poly corr = (A - .5 * w * (a + b) + w * dt * (1. / (12 * R * R))) / (2. - t) + .25 * I;
            result.D0 = layer(Poly() - t * C - corr, dtau);
        }
        return result;
    }
    struct Projection {
        B H, J, U, F, K;
        Projection(const Coeff& f, const Ray& ray) {
            H = f.C.divR();
            B d = f.D0.divR();
            J = (H + d).divR();
            U = d - J.shiftedX();
            B t = f.C.affine(ray.tau, 0., ri).affine(2. - ray.tau, 0., -ri);
            F = t.divR();
            K = t.affine(1. - ray.tau, 0., -ri);
        }
        B value(const Ray& ray, Vec v, double offset) const { return H * (v[2] - offset) + U * v[2] + F * dot(v, ray.n); }
        Cart weight(const Ray& ray, Vec g, double shift) const {
            return ray.affine(ray.lift(value(ray, g, shift)) + ray.lift(J).linear(g)) - ray.lift(K) * dot(g, ray.nu);
        }
    };
    static Ray directions(const Observer& o, const Longitude& X, const Latitude& Y, int i) {
        auto l = X.z[i], a = X.w, b = X.e;
        auto s = Y.s, n = Y.n, f = Y.z[i];
        D cp = {s.c, n.c, f.c, f.c}, sl = {l.s, l.s, a.s, b.s};
        D bend = cp * D{l.bend, l.bend, a.bend, b.bend};
        D tau = D{s.a.bend, n.a.bend, f.a.bend, f.a.bend} + o.cp * bend;
        Vec dir = {D{s.a.s, n.a.s, f.a.s, f.a.s} + o.sp * bend, cp * sl, 1. - tau};
        Vec nu = {D{s.a.c - o.sp * s.s * l.bend, n.a.c - o.sp * n.s * l.bend, o.sp * a.s, o.sp * b.s},
                  D{-s.s * l.s, -n.s * l.s, a.c, b.c},
                  D{-s.a.s + o.cp * s.s * l.bend, -n.a.s + o.cp * n.s * l.bend, -o.cp * a.s, -o.cp * b.s}};
        return {dir, nu, tau};
    }
    const Observer& o;
    Sum accum[channels];
    explicit Eval(const Observer& observer) : o(observer) {}
    static constexpr int entry(int j, int i) {
        return Select < 0 ? i : !M ? 1 : Select ? 4 + j : tensor[i + 1][j];
    }
    void patch(const Longitude& X, const Latitude& Y, const Quadrature& q, const array<Material, traits>& mat) {
        const auto &a = mat[0], &b = mat[1];
        double h = 2. / (X.width * std::sqrt(1 - Y.u * Y.u)), k = 2. / Y.du;
        Vec ex{o.sp * X.m.s * h, X.m.c * h, -o.cp * X.m.s * h}, ey{o.cp * k, 0., o.sp * k};
        Vec ga = mix(ex, ey, a.x, a.y), gb = mix(ex, ey, b.x, b.y);
        double shift = k * Y.u, va = .5 * a.cov(a), vb = .5 * b.cov(b);
        D dw = {-X.width * Y.s.c, X.width * Y.n.c, -Y.width, Y.width};
        for (int i = 0; i < q.count; i++) {
            Ray ray = directions(o, X, Y, i);
            Endpoint lo(ray, a.c), hi(ray, b.c);
            auto layer = bulk(ray, lo, hi, a.c, b.c);
            Projection A(lo.h, ray), B1(hi.h, ray);
            B val = (layer.C + hi.slope * vb - lo.slope * va).divR() + B1.value(ray, gb, shift * b.y) -
                    A.value(ray, ga, shift * a.y);
            Cart iso = ray.affine(ray.lift(val) + ray.lift(B1.J).linear(gb) - ray.lift(A.J).linear(ga)) +
                       ray.lift(A.K * dot(ga, ray.nu) - B1.K * dot(gb, ray.nu));
            D weight = dw * q.weight[i];
            if constexpr (M) {
                Projection P(layer, ray);
                Cart mx = P.weight(ray, ex, 0.), my = P.weight(ray, ey, shift);
                Cart ca = ray.affine(ray.lift(A.H)), cb = ray.affine(ray.lift(B1.H));
                for (int j = 0; j < channels; j++) {
                    const auto& m = mat[2 + j];
                    double vc = b.cov(m), uc = a.cov(m);
                    for (int l = 0; l < count; l++) {
                        int k = entry(j, l);
                        D v = iso.a[k] * m.c + mx.a[k] * m.x + my.a[k] * m.y + cb.a[k] * vc - ca.a[k] * uc;
                        accum[j].add(l, v, weight);
                    }
                }
            } else
                for (int l = 0; l < count; l++)
                    accum[0].add(l, iso.a[entry(0, l)], weight);
        }
    }
    void integrate(const Panel& panel, int nx, int ny, const Quadrature& rule) {
        const auto& p = panel.p;
        array<Material, traits> full;
        for (int j = 0; j < traits; j++)
            full[j] = bilinear(panel.f[0][j], panel.f[1][j], panel.f[2][j], panel.f[3][j]);
        double u = std::sin(p.s * rad), du = sin_diff(p.n, p.s);
        vector<Longitude> cols(nx);
        for (int i = 0; i < nx; i++) {
            double w = i ? p.w + (p.e - p.w) * i / nx : p.w;
            double e = i == nx - 1 ? p.e : p.w + (p.e - p.w) * (i + 1) / nx;
            cols[i].init(w, e, rule);
        }
        for (int j = 0; j < ny; j++) {
            double s = j ? std::asin(u + du * j / ny) / rad : p.s;
            double n = j == ny - 1 ? p.n : std::asin(u + du * (j + 1) / ny) / rad;
            double dy = (2. * j + 1 - ny) / ny;
            Latitude row;
            row.init(o, s, n, rule);
            for (int i = 0; i < nx; i++) {
                double dx = (2. * i + 1 - nx) / nx;
                array<Material, traits> sub;
                for (int l = 0; l < traits; l++) {
                    auto a = full[l];
                    sub[l] = {a.c + ((a.x + dy * a.xy) * dx + dy * a.y), (a.x + dy * a.xy) / nx,
                              (a.y + dx * a.xy) / ny, a.xy / (nx * ny)};
                }
                patch(cols[i], row, rule, sub);
            }
        }
    }
    Fields result() const {
        if constexpr (Select >= 0) {
            Fields result{};
            if constexpr (M)
                for (int i = first; i < last; i++)
                    for (int j = 0; j < channels; j++)
                        result[i] += accum[j].value(i - first, i == j + 1 ? 2 : 1);
            else
                result[3] = accum[0].value(0, 1);
            return result;
        } else if constexpr (!M) {
            return accum[0].tensor();
        } else {
            Fields result{};
            for (int j = 0; j < channels; ++j) {
                const Fields field = accum[j].tensor();
                for (int i = first; i < last; ++i)
                    result[i] += field[tensor[i][j]];
            }
            return result;
        }
    }
};
struct Plan {
    int n[4];
    double w[3];
};

constexpr Plan plans[] = {{{1, 2, 3, 4}, {-9.2592592592592574e-05, 0.047407407407407398, -0.78107142857142864}},
                          {{2, 3, 4, 5}, {-0.0037624926513815404, 0.21696428571428555, -1.6053301979227901}},
                          {{3, 4, 5, 6}, {-0.025228405315614627, 0.60479881875230723, -2.8675196734789763}},
                          {{3, 4, 6, 8}, {-0.0050493506493506386, 0.078019047619047474, -0.88868571428571352}},
                          {{4, 6, 8, 10}, {-0.0037624926513815404, 0.21696428571428555, -1.6053301979227901}},
                          {{6, 8, 10, 12}, {-0.025228405315614627, 0.60479881875230723, -2.8675196734789763}}};

template <bool M, int Select>
inline void accumulate(const Panel& panel, const Observer& o, int digits, Fields& sum, Fields& error) {
    const auto& g = panel.p;
    const auto& f = panel.f;
    double dx = std::max({0., g.w, -g.e}) * o.cp * rad * R;
    double dy = std::max({0., g.s - o.phi, o.phi - g.n}) * rad * R;
    double height = -.25 * ((f[0][1] + f[1][1]) + (f[2][1] + f[3][1]));
    double distance = std::hypot(dx, dy);
    double scale = rad * R / std::hypot(distance, height);
    double a = (g.e - g.w) * o.cp * scale, b = (g.n - g.s) * scale;
    int nx = std::max(1, int(std::ceil(a))), ny = std::max(1, int(std::ceil(b)));
    double z = std::max(a / nx, b / ny);
    int level;
    if (M) {
        level = digits == 8 ? (z >= .40) + (z >= .60) + (z >= .90)
                            : (z >= .22) + (z >= .35) + (z >= .50) + (z >= .70) + (z >= .83);
        if (g.w >= -.5 && g.e <= .5 && g.s >= o.phi - .5 && g.n <= o.phi + .5) {
            auto by_top = [](const State& l, const State& h) { return l[1] < h[1]; };
            auto by_base = [](const State& l, const State& h) { return l[0] < h[0]; };
            auto top = std::minmax_element(f.begin(), f.end(), by_top);
            auto base = std::minmax_element(f.begin(), f.end(), by_base);
            double peak = (*top.second)[1];
            double relief = std::max(peak - (*top.first)[1], (*base.second)[0] - (*base.first)[0]);
            if (relief > .2 * std::hypot(distance, peak)) {
                nx *= 2;
                ny *= 2;
            }
        }
    } else {
        level = digits == 8 ? (z >= .45) + (z >= .70)
                            : (z >= .25) + (z >= .40) + (z >= .60) + (z >= .80) + (digits == 12);
    }
    const Plan& plan = plans[level];
    const Quadrature q4{4, &gl[4].point[0], &gl[4].weight[0]}, q8{8, nodes8, weights8};
    Fields y[4];
    for (int j = 0; j < 4; j++) {
        int n = plan.n[j];
        Eval<M, Select> e(o);
        e.integrate(panel, nx * n, ny * n, z > .31 * n ? q8 : q4);
        y[j] = e.result();
    }
    for (int j = Eval<M, Select>::first; j < Eval<M, Select>::last; j++) {
        double v = y[3][j];
        for (int l = 0; l < 3; l++)
            v += plan.w[l] * (y[l][j] - y[3][j]);
        v -= error[j];
        double t = sum[j] + v;
        error[j] = (t - sum[j]) - v;
        sum[j] = t;
    }
}
template <bool M> vector<double> breaks(double center, double first, double step) {
    vector<double> a{center - 1., center + 1.};
    for (int k = int(std::ceil((center - 1. - first) / step)); ; k++) {
        double z = first + k * step;
        if (z >= center + 1. - 1.e-10)
            break;
        if (z > center - 1. + 1.e-10)
            a.push_back(z);
    }
    if (!M)
        for (int j = -4; j <= 4; j++)
            a.push_back(center + .25 * std::sinh(std::asinh(4.) * j / 5.));
    std::sort(a.begin(), a.end());
    a.erase(std::unique(a.begin(), a.end(), [](double x, double y) { return abs(x - y) < 1.e-10; }), a.end());
    return a;
}
}

template <bool M, int Select = -1> Fields local_field(const Model<M>& m, double x, double y, int digits) {
    static_assert(Select == -1 || (M ? Select >= 0 && Select <= 3 : Select == 3), "Unsupported field selection");
    auto l = slope::breaks<M>(x, m.west, m.step), p = slope::breaks<M>(y, m.south, m.step);
    auto f = axes(x, y);
    vector<slope::State> corners(l.size() * p.size());
    for (size_t i = 0; i < l.size(); i++) {
        int a = int((l[i] - m.west) / m.step);
        double west = m.west + a * m.step, east = m.west + (a + 1) * m.step;
        double u = (l[i] - west) / (east - west);
        for (size_t j = 0; j < p.size(); j++) {
            int b = int((p[j] - m.south) / m.step);
            double south = m.south + b * m.step, north = m.south + (b + 1) * m.step;
            double v = sin_diff(p[j], south) / sin_diff(north, south);
            auto z = mix(mix(m.at(a, b), m.at(a, b + 1), v), mix(m.at(a + 1, b), m.at(a + 1, b + 1), v), u);
            if (M)
                z.value = rotate(f, z.value);
            corners[i * p.size() + j] = {z.top - z.thickness, z.top, z.value[0], z.value[1], z.value[2]};
        }
    }

    const slope::Observer obs(y);
    Fields result{}, error{};
    for (size_t i = 1; i < l.size(); i++)
        for (size_t j = 1; j < p.size(); j++) {
            size_t k = (i - 1) * p.size() + j - 1;
            slope::Panel panel{{l[i - 1] - x, l[i] - x, p[j - 1], p[j]},
                               {{corners[k], corners[k + p.size()], corners[k + 1], corners[k + p.size() + 1]}}};
            slope::accumulate<M, Select>(panel, obs, digits, result, error);
        }
    for (int k = slope::Eval<M, Select>::first; k < slope::Eval<M, Select>::last; k++)
        if (!std::isfinite(result[k]))
            throw std::runtime_error("Non-finite local field");
    if (!M && Select < 0) {
        Fields v = result;
        for (int k = 0; k < 20; k++)
            result[k] = v[order[k]];
    }
    return result;
}
}
