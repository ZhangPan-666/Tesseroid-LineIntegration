#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>

namespace Tesseroid {

constexpr double PI = 3.141592653589793238462643383279502884;

enum class Component {
    V, Vx, Vy, Vz,
    Vxx, Vxy, Vxz, Vyy, Vyz, Vzz,
    Vxxx, Vxxy, Vxxz, Vxyy, Vxyz, Vxzz,
    Vyyy, Vyyz, Vyzz, Vzzz
};

inline const char* component_name(Component c) {
    static constexpr const char* names[] = {
        "V", "Vx", "Vy", "Vz", "Vxx", "Vxy", "Vxz", "Vyy", "Vyz", "Vzz",
        "Vxxx", "Vxxy", "Vxxz", "Vxyy", "Vxyz", "Vxzz", "Vyyy", "Vyyz", "Vyzz", "Vzzz"};
    return names[static_cast<std::size_t>(c)];
}

inline Component component(const std::string& name) {
    for (int i = 0; i < 20; ++i) {
        const auto c = static_cast<Component>(i);
        if (name == component_name(c)) return c;
    }
    if (name == "Vzx") return Component::Vxz;
    if (name == "Vzy") return Component::Vyz;
    if (name == "Vyyx") return Component::Vxyy;
    if (name == "Vzzx") return Component::Vxzz;
    if (name == "Vzzy") return Component::Vyzz;
    throw std::invalid_argument("unknown gravity component: " + name);
}

inline int component_order(Component c) {
    const int i = static_cast<int>(c);
    return i == 0 ? 0 : (i <= 3 ? 1 : (i <= 9 ? 2 : 3));
}

struct Prism {
    double lat1 = 0.0;
    double lat2 = 0.0;
    double lon1 = 0.0;
    double lon2 = 0.0;
    double r1 = 0.0;
    double r2 = 0.0;
    double density = 0.0;
};

struct Point {
    double lat = 0.0;
    double lon = 0.0;
    double r = 0.0;
};

enum class EdgeKind { Latitude, Longitude };

struct Edge {
    EdgeKind kind = EdgeKind::Latitude;
    double fixed = 0.0;
    double a = 0.0;
    double b = 0.0;
    int sign = 1;
};

namespace detail {

// Graded-lexicographic indices for total degree <= 3.
inline constexpr std::array<int,64> jet_index{{
     0, 3, 9,19,  2, 8,18, 0,  7,17, 0, 0, 16, 0, 0, 0,
     1, 6,15, 0,  5,14, 0, 0, 13, 0, 0, 0,  0, 0, 0, 0,
     4,12, 0, 0, 11, 0, 0, 0,  0, 0, 0, 0,  0, 0, 0, 0,
    10, 0, 0, 0,  0, 0, 0, 0,  0, 0, 0, 0,  0, 0, 0, 0}};
inline constexpr int ji(int x,int y,int z) { return jet_index[(x*4+y)*4+z]; }

struct JetExponent { std::uint8_t x,y,z; };
inline constexpr std::array<JetExponent,20> jet_exponent{{
    {0,0,0},{1,0,0},{0,1,0},{0,0,1},
    {2,0,0},{1,1,0},{1,0,1},{0,2,0},{0,1,1},{0,0,2},
    {3,0,0},{2,1,0},{2,0,1},{1,2,0},{1,1,1},{1,0,2},
    {0,3,0},{0,2,1},{0,1,2},{0,0,3}}};
struct JetProduct { std::uint8_t left,right,out; };
inline const auto jet_products = [] {
    std::array<JetProduct,84> result{};std::size_t n=0;
    for(std::size_t i=0;i<jet_exponent.size();++i)
    for(std::size_t j=0;j<jet_exponent.size();++j){
        const int x=jet_exponent[i].x+jet_exponent[j].x;
        const int y=jet_exponent[i].y+jet_exponent[j].y;
        const int z=jet_exponent[i].z+jet_exponent[j].z;
        if(x+y+z<=3)result[n++]={static_cast<std::uint8_t>(i),
            static_cast<std::uint8_t>(j),static_cast<std::uint8_t>(ji(x,y,z))};
    }
    return result;
}();

struct JetContext {
    std::array<std::uint8_t,20> indices{};
    std::array<JetProduct,84> products{};
    std::size_t index_count=0,product_count=0;
};
inline const std::array<JetContext,21>& jet_context_table(){
    static const std::array<JetContext,21> table=[] {
        std::array<JetContext,21> result{};
        for(std::size_t target=0;target<result.size();++target){
            const bool full=target==20;
            const auto alpha=full?JetExponent{3,3,3}:jet_exponent[target];
            auto& context=result[target];
            for(std::size_t i=0;i<jet_exponent.size();++i){
                const auto beta=jet_exponent[i];
                if(full||(beta.x<=alpha.x&&beta.y<=alpha.y&&beta.z<=alpha.z))
                    context.indices[context.index_count++]=static_cast<std::uint8_t>(i);
            }
            for(const auto& product:jet_products){
                const auto beta=jet_exponent[product.out];
                if(full||(beta.x<=alpha.x&&beta.y<=alpha.y&&beta.z<=alpha.z))
                    context.products[context.product_count++]=product;
            }
        }
        return result;
    }();
    return table;
}
inline thread_local const JetContext* active_jet_context=&jet_context_table()[20];
struct ScopedJetContext {
    const JetContext* previous;
    explicit ScopedJetContext(std::size_t component_index):previous(active_jet_context){
        active_jet_context=&jet_context_table()[component_index];
    }
    ~ScopedJetContext(){active_jet_context=previous;}
};

// Normalized multivariate Taylor coefficients through total degree three.
struct Jet {
    std::array<double, 20> a{};

    Jet() = default;
    Jet(double value) { a[0] = value; }

    double value() const { return a[0]; }
    double& at(int x, int y, int z) { return a[ji(x, y, z)]; }
    double at(int x, int y, int z) const { return a[ji(x, y, z)]; }

    static Jet variable(double value, int axis) {
        Jet result(value);
        if (axis == 0) result.at(1, 0, 0) = 1.0;
        if (axis == 1) result.at(0, 1, 0) = 1.0;
        if (axis == 2) result.at(0, 0, 1) = 1.0;
        return result;
    }
};

inline Jet operator+(const Jet& x, const Jet& y) {
    Jet z;
    for(std::size_t n=0;n<active_jet_context->index_count;++n){
        const auto i=active_jet_context->indices[n];z.a[i]=x.a[i]+y.a[i];
    }
    return z;
}
inline Jet operator-(const Jet& x, const Jet& y) {
    Jet z;
    for(std::size_t n=0;n<active_jet_context->index_count;++n){
        const auto i=active_jet_context->indices[n];z.a[i]=x.a[i]-y.a[i];
    }
    return z;
}
inline Jet operator-(const Jet& x) {
    Jet z;
    for(std::size_t n=0;n<active_jet_context->index_count;++n){
        const auto i=active_jet_context->indices[n];z.a[i]=-x.a[i];
    }
    return z;
}
inline Jet operator*(const Jet& x, const Jet& y) {
    Jet z;
    for(std::size_t n=0;n<active_jet_context->product_count;++n){
        const auto& term=active_jet_context->products[n];
        z.a[term.out]+=x.a[term.left]*y.a[term.right];
    }
    return z;
}
inline Jet operator*(const Jet& x, double y) {
    Jet z;
    for(std::size_t n=0;n<active_jet_context->index_count;++n){
        const auto i=active_jet_context->indices[n];z.a[i]=x.a[i]*y;
    }
    return z;
}
inline Jet operator*(double x, const Jet& y) { return y * x; }
inline Jet operator/(const Jet& x, double y) { return x * (1.0 / y); }
inline Jet operator+(const Jet& x, double y) { Jet z = x; z.a[0] += y; return z; }
inline Jet operator+(double x, const Jet& y) { return y + x; }
inline Jet operator-(const Jet& x, double y) { Jet z = x; z.a[0] -= y; return z; }
inline Jet operator-(double x, const Jet& y) { return Jet(x) - y; }

inline Jet compose3(const Jet& x, double f0, double f1,
                    double f2, double f3) {
    Jet h = x - x.value();
    const Jet h2 = h * h;
    return Jet(f0) + f1 * h + f2 * h2 + f3 * (h2 * h);
}

inline Jet inverse(const Jet& x) {
    const double v = x.value();
    return compose3(x, 1.0 / v, -1.0 / (v * v),
                    1.0 / (v * v * v), -1.0 / (v * v * v * v));
}
inline Jet operator/(const Jet& x, const Jet& y) { return x * inverse(y); }
inline Jet sqrt(const Jet& x) {
    const double v = x.value();
    const double s = std::sqrt(v);
    return compose3(x, s, 1.0 / (2.0 * s),
                    -1.0 / (8.0 * v * s), 1.0 / (16.0 * v * v * s));
}
inline Jet log(const Jet& x) {
    const double v = x.value();
    return compose3(x, std::log(v), 1.0 / v,
                    -1.0 / (2.0 * v * v), 1.0 / (3.0 * v * v * v));
}
inline Jet log1p(const Jet& x) {
    const double reciprocal = 1.0 / (1.0 + x.value());
    const double squared = reciprocal * reciprocal;
    return compose3(x, std::log1p(x.value()), reciprocal,
                    -0.5 * squared, squared * reciprocal / 3.0);
}

// Taylor coefficients in the source parameter are observation-coordinate jets.
template<std::size_t N> struct SourceJet {
    std::array<Jet,N+1> a{};
    double value() const { return a[0].value(); }
    SourceJet() = default;
    SourceJet(const Jet& value) { a[0]=value; }
    static SourceJet variable(const Jet& value) {
        SourceJet z(value);z.a[1]=Jet(1.0);return z;
    }
};

template<std::size_t N> inline SourceJet<N> operator+(const SourceJet<N>&x,const SourceJet<N>&y){
    SourceJet<N>z;for(std::size_t i=0;i<=N;++i)z.a[i]=x.a[i]+y.a[i];return z;
}
template<std::size_t N> inline SourceJet<N> operator-(const SourceJet<N>&x,const SourceJet<N>&y){
    SourceJet<N>z;for(std::size_t i=0;i<=N;++i)z.a[i]=x.a[i]-y.a[i];return z;
}
template<std::size_t N> inline SourceJet<N> operator-(const SourceJet<N>&x){
    SourceJet<N>z;for(std::size_t i=0;i<=N;++i)z.a[i]=-x.a[i];return z;
}
template<std::size_t N> inline SourceJet<N> operator+(const SourceJet<N>&x,const Jet&y){SourceJet<N>z=x;z.a[0]=z.a[0]+y;return z;}
template<std::size_t N> inline SourceJet<N> operator+(const Jet&x,const SourceJet<N>&y){return y+x;}
template<std::size_t N> inline SourceJet<N> operator-(const SourceJet<N>&x,const Jet&y){SourceJet<N>z=x;z.a[0]=z.a[0]-y;return z;}
template<std::size_t N> inline SourceJet<N> operator-(const Jet&x,const SourceJet<N>&y){return SourceJet<N>{x}-y;}
template<std::size_t N> inline SourceJet<N> operator*(const SourceJet<N>&x,const SourceJet<N>&y){
    SourceJet<N>z;for(std::size_t n=0;n<=N;++n)for(std::size_t k=0;k<=n;++k)z.a[n]=z.a[n]+x.a[k]*y.a[n-k];return z;
}
template<std::size_t N> inline SourceJet<N> operator*(const SourceJet<N>&x,const Jet&y){
    SourceJet<N>z;for(std::size_t i=0;i<=N;++i)z.a[i]=x.a[i]*y;return z;
}
template<std::size_t N> inline SourceJet<N> operator*(const Jet&x,const SourceJet<N>&y){return y*x;}
template<std::size_t N> inline SourceJet<N> inverse(const SourceJet<N>&x){
    SourceJet<N>z;z.a[0]=inverse(x.a[0]);
    for(std::size_t n=1;n<=N;++n){Jet s;for(std::size_t k=1;k<=n;++k)s=s+x.a[k]*z.a[n-k];z.a[n]=-s*z.a[0];}
    return z;
}
template<std::size_t N> inline SourceJet<N> operator/(const SourceJet<N>&x,const SourceJet<N>&y){return x*inverse(y);}
template<std::size_t N> inline SourceJet<N> sqrt(const SourceJet<N>&x){
    SourceJet<N>z;z.a[0]=sqrt(x.a[0]);
    for(std::size_t n=1;n<=N;++n){Jet s;for(std::size_t k=1;k<n;++k)s=s+z.a[k]*z.a[n-k];z.a[n]=(x.a[n]-s)/(2.0*z.a[0]);}
    return z;
}
template<std::size_t N> inline SourceJet<N> log(const SourceJet<N>&x){
    SourceJet<N>xp;for(std::size_t n=0;n<N;++n)xp.a[n]=x.a[n+1]*static_cast<double>(n+1);
    const SourceJet<N>q=xp/x;SourceJet<N>z;z.a[0]=log(x.a[0]);
    for(std::size_t n=0;n<N;++n)z.a[n+1]=q.a[n]/static_cast<double>(n+1);
    return z;
}

template<std::size_t N> inline SourceJet<N> log1p(const SourceJet<N>& x) {
    auto result=log(x+Jet(1.0));
    result.a[0]=log1p(x.a[0]);
    return result;
}

template<std::size_t N> struct BiSourceJet {
    std::array<std::array<Jet,N+1>,N+1> a{};
    double value() const { return a[0][0].value(); }
    BiSourceJet()=default;BiSourceJet(const Jet&v){a[0][0]=v;}
    static BiSourceJet variable_a(const Jet&v){BiSourceJet z(v);z.a[1][0]=Jet(1);return z;}
    static BiSourceJet variable_s(const Jet&v){BiSourceJet z(v);z.a[0][1]=Jet(1);return z;}
};
template<std::size_t N> inline BiSourceJet<N> operator+(const BiSourceJet<N>&x,const BiSourceJet<N>&y){BiSourceJet<N>z;for(std::size_t i=0;i<=N;++i)for(std::size_t j=0;j<=N;++j)z.a[i][j]=x.a[i][j]+y.a[i][j];return z;}
template<std::size_t N> inline BiSourceJet<N> operator-(const BiSourceJet<N>&x,const BiSourceJet<N>&y){BiSourceJet<N>z;for(std::size_t i=0;i<=N;++i)for(std::size_t j=0;j<=N;++j)z.a[i][j]=x.a[i][j]-y.a[i][j];return z;}
template<std::size_t N> inline BiSourceJet<N> operator-(const BiSourceJet<N>&x){BiSourceJet<N>z;for(std::size_t i=0;i<=N;++i)for(std::size_t j=0;j<=N;++j)z.a[i][j]=-x.a[i][j];return z;}
template<std::size_t N> inline BiSourceJet<N> operator*(const BiSourceJet<N>&x,const BiSourceJet<N>&y){
    BiSourceJet<N> z;
    for(std::size_t i=0;i<=N;++i)
        for(std::size_t j=0;j<=N;++j)
            for(std::size_t p=0;p<=i;++p)
                for(std::size_t q=0;q<=j;++q)
                    z.a[i][j]=z.a[i][j]+x.a[p][q]*y.a[i-p][j-q];
    return z;
}
template<std::size_t N> inline BiSourceJet<N> operator*(const BiSourceJet<N>&x,const Jet&y){BiSourceJet<N>z;for(std::size_t i=0;i<=N;++i)for(std::size_t j=0;j<=N;++j)z.a[i][j]=x.a[i][j]*y;return z;}
template<std::size_t N> inline BiSourceJet<N> operator*(const Jet&x,const BiSourceJet<N>&y){return y*x;}
template<std::size_t N> inline BiSourceJet<N> operator/(const BiSourceJet<N>& a,const BiSourceJet<N>& b) {
    BiSourceJet<N> z;
    const Jet inv=inverse(b.a[0][0]);
    for(std::size_t i=0;i<=N;++i) for(std::size_t j=0;j<=N;++j){
        Jet term=a.a[i][j];
        for(std::size_t k=0;k<=i;++k)
            for(std::size_t l=k==0 ? 1 : 0;l<=j;++l)
                term=term-b.a[k][l]*z.a[i-k][j-l];
        z.a[i][j]=term*inv;
    }
    return z;
}
template<std::size_t N> inline BiSourceJet<N> sqrt(const BiSourceJet<N>& a) {
    BiSourceJet<N> z;
    z.a[0][0]=sqrt(a.a[0][0]);
    const Jet factor=0.5*inverse(z.a[0][0]);
    for(std::size_t i=0;i<=N;++i) for(std::size_t j=0;j<=N;++j){
        if(i==0 && j==0) continue;
        Jet term=a.a[i][j];
        for(std::size_t k=0;k<=i;++k)
            for(std::size_t l=k==0 ? 1 : 0;l<=j;++l)
                if(k!=i || l!=j) term=term-z.a[k][l]*z.a[i-k][j-l];
        z.a[i][j]=term*factor;
    }
    return z;
}

struct Vec3 { double x, y, z; };
struct JVec3 { Jet x, y, z; };
struct DirectionCosine {
    Jet c{};
    Jet one_minus_c{};
};

inline Jet dot(const JVec3& a, Vec3 b) { return a.x*b.x+a.y*b.y+a.z*b.z; }

inline double sinc(double x) {
    const double x2=x*x;
    return std::abs(x)<1.0e-4
        ? 1.0-x2/6.0+x2*x2/120.0-x2*x2*x2/5040.0
        : std::sin(x)/x;
}

inline Jet observation_radius_jet(double radius) {
    // The observation axes are orthonormal, with z pointing radially out.
    // Expand sqrt((radius+z)^2+x^2+y^2) through total degree three.
    const double inverse_radius = 1.0 / radius;
    Jet r(radius);
    r.at(0, 0, 1) = 1.0;
    r.at(2, 0, 0) = r.at(0, 2, 0) = 0.5 * inverse_radius;
    r.at(2, 0, 1) = r.at(0, 2, 1) = -0.5 * inverse_radius * inverse_radius;
    return r;
}

struct LocalFrame {
    double lat, lon, sin_lat, cos_lat;
    JVec3 direction;
};

inline LocalFrame local_frame(const Point &point, const Jet &r) {
    const bool pole = std::abs(std::cos(point.lat)) <= 64.0 * std::numeric_limits<double>::epsilon();
    const Jet x = Jet::variable(0, 0) / r, y = Jet::variable(0, 1) / r;
    const JVec3 n{x, y, 1.0 - 0.5 * (x * x + y * y)};
    return {point.lat, pole ? 0.0 : point.lon, std::sin(point.lat), pole ? 0.0 : std::cos(point.lat), n};
}

struct LocalEdge {
    DirectionCosine angle;
    Jet tangent;
};

inline LocalEdge local_edge(const LocalFrame &frame, double lat, double dlat, double dlon, EdgeKind kind) {
    const double sl = std::sin(lat), cl = std::cos(lat);
    const double sd = std::sin(dlon), cd = std::cos(dlon);
    const double h = std::sin(0.5 * dlon), k = std::sin(0.5 * dlat);
    const double versine = 2.0 * h * h;
    const double s = 2.0 * k * k + frame.cos_lat * cl * versine;
    const double north = std::sin(dlat) + frame.sin_lat * cl * versine;
    const Vec3 radial{north, cl * sd, 1.0 - s};
    const JVec3 &n = frame.direction;
    const Jet chord = s - (n.x * radial.x + n.y * radial.y + (n.z - 1.0) * radial.z);
    const Vec3 tangent = kind == EdgeKind::Latitude
                             ? Vec3{std::cos(dlat) - frame.sin_lat * sl * versine, -sl * sd,
                                    -std::sin(dlat) + frame.cos_lat * sl * versine}
                             : Vec3{frame.sin_lat * sd, cd, -frame.cos_lat * sd};
    return {{dot(n, radial), chord}, dot(n, tangent)};
}

template <class S> inline S chord_distance(const S &a, const S &r, const S &s) {
    const S gap = a - r;
    return sqrt(gap * gap + Jet(2.0) * a * r * s);
}

template <class S> inline S chord_q(const S &a, const S &r, const S &s, const S &d) {
    if (r.value() < a.value()) {
        const S gap = a - r, den = d + gap;
        return Jet(2.0 / 3.0) * a * r * r * (Jet(2.0) * a * a * s / den - gap) / (den * (a + d + r));
    }
    const S gap = r - a;
    return Jet(2.0 / 3.0) * a * a * (r * d + Jet(2.0) * gap * (r + a)) / ((d + gap) * (r + d + a));
}

template <class S> inline S w_hat_from_s(const Prism &prism, const Jet &radius, const S &s) {
    const S r{radius}, a{Jet(prism.r1)}, b{Jet(prism.r2)};
    const S d1 = chord_distance(a, r, s), d2 = chord_distance(b, r, s);
    const S u1 = a - r + r * s, u2 = b - r + r * s;
    const double width = prism.r2 - prism.r1;
    const S transverse = r * r * s * (Jet(2.0) - s);
    const S lower = u1.value() < 0.0 ? transverse / (d1 - u1) : d1 + u1;
    const S upper = u2.value() > 0.0 ? transverse / (d2 + u2) : d2 - u2;
    const S log_ratio = log1p(S{Jet(2.0 * width)} / (lower + upper));
    const S h = r * (Jet(width) * (u1 + u2) / (d1 + d2)) + r * r * (Jet(1.0) - s) * log_ratio;
    return (chord_q(b, r, s, d2) - chord_q(a, r, s, d1) - h) * Jet(1.0 / width);
}

inline bool jet_term_small(const Jet &term, const Jet &sum, double factor = 128.0) {
    const double eps = factor * std::numeric_limits<double>::epsilon();
    for (int i = 0; i <= 3; ++i)
        for (int j = 0; j <= 3 - i; ++j)
            for (int k = 0; k <= 3 - i - j; ++k)
                if (std::abs(term.at(i, j, k)) > eps * std::max(1.0, std::abs(sum.at(i, j, k))))
                    return false;
    return true;
}

template <std::size_t N>
inline Jet mixed_chord_difference(double lo, double hi, const Jet &r, const Jet &sm, const Jet &sp) {
    using B = BiSourceJet<N>;
    const double ha = 0.5 * (hi - lo);
    const B a = B::variable_a(Jet(lo + ha)), s = B::variable_s(0.5 * (sm + sp)), radius{r};
    const B d = chord_distance(a, radius, s), q = chord_q(a, radius, s, d), hprime = radius * a / d;
    const Jet hs = 0.5 * (sp - sm), hs2 = hs * hs;
    Jet value;
    double radial_power = 1.0;
    for (std::size_t i = 1; i <= N; i += 2) {
        Jet angular_power(1.0);
        for (std::size_t j = 1; j <= N; j += 2) {
            value = value -
                    angular_power * radial_power * (q.a[i][j] - hprime.a[i - 1][j] / static_cast<double>(i));
            angular_power = angular_power * hs2;
        }
        radial_power *= ha * ha;
    }
    return value;
}

template <std::size_t N>
inline Jet radial_series(double mid, double half, const Jet &radius, const Jet &chord) {
    using S = SourceJet<N>;
    const S a = S::variable(Jet(mid)), r{radius}, s{chord};
    const S d = chord_distance(a, r, s), q = chord_q(a, r, s, d), hprime = r * a / d;
    Jet value = q.a[1] - hprime.a[0];
    double power = 1.0;
    for (std::size_t k = 3; k <= N; k += 2) {
        power *= half * half;
        value = value + power * (q.a[k] - hprime.a[k - 1] / static_cast<double>(k));
    }
    return value;
}

inline Jet radial_u_taylor_difference(double a1, double a2, const Jet &r, const Jet &s) {
    auto local = [&](double lo, double hi) {
        const double half = 0.5 * (hi - lo), mid = lo + half, gap = mid - r.value();
        const double distance = std::sqrt(gap * gap + 2.0 * mid * r.value() * s.value());
        if (half < 1.0e-9 * distance)
            return radial_series<1>(mid, half, r, s);
        if (half < 1.0e-5 * distance)
            return radial_series<3>(mid, half, r, s);
        return radial_series<9>(mid, half, r, s);
    };
    const double rv = r.value();
    if (a1 < rv && rv < a2)
        return ((rv - a1) * local(a1, rv) + (a2 - rv) * local(rv, a2)) / (a2 - a1);
    return local(a1, a2);
}

inline Jet radial_f_divided_difference(double a1, double a2, const Jet &r) {
    if (r.value() < a1)
        return Jet(a1 + a2);
    if (r.value() >= a2)
        return (2.0 / 3.0) * (a1 * a1 + a1 * a2 + a2 * a2) / r;
    const Jet below = (2.0 / 3.0) * (r - a1) * (r * r + r * a1 + a1 * a1) / r;
    return ((a2 - r) * (a2 + r) + below) / (a2 - a1);
}

constexpr double series_span_ratio = 0.05;

// Select a chord-based endpoint difference when the radial Taylor interval
// is wide compared with the distance to the observation point.
inline bool use_chord_endpoints(const Prism &prism, double radius, double s) {
    const double width = prism.r2 - prism.r1;
    const double midpoint = prism.r1 + 0.5 * width, gap = midpoint - radius;
    const double distance = std::sqrt(gap * gap + 2.0 * midpoint * radius * s);
    return width > series_span_ratio * distance || width > 1.0e-4 * std::max(1.0, prism.r2);
}

inline Jet w_hat(const Prism &prism, const Jet &r, const DirectionCosine &angle) {
    const Jet &s = angle.one_minus_c;
    if (use_chord_endpoints(prism, r.value(), s.value()))
        return w_hat_from_s(prism, r, s);
    return radial_u_taylor_difference(prism.r1, prism.r2, r, s);
}

inline Jet w_hat_divided_difference_c_from_s(const Prism &prism, const Jet &r, const Jet &sm, const Jet &sp) {
    constexpr std::size_t N = 9;
    const Jet midpoint = 0.5 * (sp + sm), half = 0.5 * (sp - sm);
    const SourceJet<N> ss = SourceJet<N>::variable(midpoint);
    const SourceJet<N> series = w_hat_from_s(prism, r, ss);

    const Jet h2 = half * half;
    Jet sum = -series.a[1], hp = h2;
    for (std::size_t order = 3; order <= N; order += 2) {
        const Jet term = -hp * series.a[order];
        sum = sum + term;
        if (jet_term_small(term, sum) && order >= 5)
            break;
        hp = hp * h2;
    }
    return sum;
}

inline Jet w_hat_divided_difference_c(const Prism &prism, const Jet &r, const DirectionCosine &am,
                                      const DirectionCosine &ap) {
    const Jet &sm = am.one_minus_c;
    const Jet &sp = ap.one_minus_c;
    const double min_s = std::min(sm.value(), sp.value()), max_s = std::max(sm.value(), sp.value());
    const double radius = r.value(), closest = std::min(prism.r2, std::max(prism.r1, radius));
    const double gap = radius - closest;
    const double scale = min_s + 0.5 * (gap / radius) * (gap / closest);
    if (max_s - min_s > series_span_ratio * scale)
        return (w_hat(prism, r, ap) - w_hat(prism, r, am)) / (sm - sp);
    if (use_chord_endpoints(prism, radius, min_s))
        return w_hat_divided_difference_c_from_s(prism, r, sm, sp);
    auto local = [&](double lo, double hi) {
        const double half = 0.5 * (hi - lo), mid = lo + half, offset = mid - radius;
        const double distance = std::sqrt(offset * offset + 2.0 * mid * radius * min_s);
        if (half < 1.0e-5 * distance && max_s - min_s < 1.0e-5 * scale)
            return mixed_chord_difference<3>(lo, hi, r, sm, sp);
        return mixed_chord_difference<9>(lo, hi, r, sm, sp);
    };
    if (prism.r1 < radius && radius < prism.r2)
        return ((radius - prism.r1) * local(prism.r1, radius) +
                (prism.r2 - radius) * local(radius, prism.r2)) /
               (prism.r2 - prism.r1);
    return local(prism.r1, prism.r2);
}

inline double factorial(int n) { return n < 2 ? 1.0 : (n == 2 ? 2.0 : 6.0); }
inline double derivative(const Jet& jet, Component component) {
    const auto index = static_cast<std::size_t>(component);
    if (index >= jet_exponent.size()) return jet.value();
    const auto& powers = jet_exponent[index];
    return jet.a[index] * factorial(powers.x) * factorial(powers.y) * factorial(powers.z);
}

using Components = std::array<double,20>;

inline Components derivatives(const Jet& x) {
    Components out{};
    for (int i=0;i<20;++i)
        out[static_cast<std::size_t>(i)]=derivative(x,static_cast<Component>(i));
    return out;
}

} // namespace detail

inline std::array<Edge,4> edges(const Prism& p) {
    return {Edge{EdgeKind::Latitude,p.lat1,p.lon1,p.lon2,-1},
            Edge{EdgeKind::Latitude,p.lat2,p.lon1,p.lon2,+1},
            Edge{EdgeKind::Longitude,p.lon1,p.lat1,p.lat2,-1},
            Edge{EdgeKind::Longitude,p.lon2,p.lat1,p.lat2,+1}};
}

inline detail::Jet edge_kernel(const Prism& prism,const Point& point,const Edge& edge,double parameter) {
    using namespace detail;
    const Jet r=observation_radius_jet(point.r);
    const auto frame=local_frame(point,r);
    const bool latitude=edge.kind==EdgeKind::Latitude;
    const double lat=latitude ? edge.fixed : parameter,lon=latitude ? parameter : edge.fixed;
    const auto geometry=local_edge(frame,lat,lat-frame.lat,lon-frame.lon,edge.kind);
    return edge.sign*(latitude ? std::cos(lat) : 1.0)*geometry.tangent*
           (prism.r2-prism.r1)*w_hat(prism,r,geometry.angle);
}

inline double kernel(Component component,const Prism& prism,const Point& point,const Edge& edge,double parameter) {
    const detail::ScopedJetContext context(static_cast<std::size_t>(component));
    return detail::derivative(edge_kernel(prism,point,edge,parameter),component);
}

inline detail::Components kernel_all(const Prism& prism,const Point& point,const Edge& edge,double parameter) {
    const detail::ScopedJetContext context(20);
    return detail::derivatives(edge_kernel(prism,point,edge,parameter));
}

// Pair opposite edges after factoring out their angular spacing and radial thickness.
namespace detail {
struct PreparedPairedKernel {
    Jet r;
    LocalFrame frame;
    EdgeKind kind;
    double width, mid, sinc_half, sinc_full;
};
} // namespace detail

inline detail::PreparedPairedKernel prepare_paired_kernel(const Prism &prism, const Point &point,
                                                          EdgeKind kind) {
    using namespace detail;
    const Jet r = observation_radius_jet(point.r);
    const double lo = kind == EdgeKind::Latitude ? prism.lat1 : prism.lon1;
    const double hi = kind == EdgeKind::Latitude ? prism.lat2 : prism.lon2;
    const double width = hi - lo;
    return {r, local_frame(point, r), kind, width, lo + 0.5 * width, sinc(0.5 * width), sinc(width)};
}

inline detail::Jet paired_kernel_jet(const Prism &prism, const detail::PreparedPairedKernel &p,
                                     double parameter, double offset) {
    using namespace detail;
    const auto &f = p.frame;
    const bool latitude = p.kind == EdgeKind::Latitude;
    auto edge = [&](double fixed) {
        const double lat = latitude ? fixed : parameter;
        return local_edge(f, lat, latitude ? fixed - f.lat : offset, latitude ? offset : fixed - f.lon,
                          p.kind);
    };
    const auto m = edge(latitude ? prism.lat1 : prism.lon1);
    const auto q = edge(latitude ? prism.lat2 : prism.lon2);
    const Jet wm = w_hat(prism, p.r, m.angle), wp = w_hat(prism, p.r, q.angle);
    const Jet am = latitude ? std::cos(prism.lat1) * m.tangent : m.tangent;
    const Jet ap = latitude ? std::cos(prism.lat2) * q.tangent : q.tangent;
    const auto mid = edge(p.mid);
    Jet da, dc;
    if (latitude) {
        da = -p.sinc_full * (std::cos(p.mid) * mid.angle.c + std::sin(p.mid) * mid.tangent);
        dc = p.sinc_half * mid.tangent;
    } else {
        const double dl = p.mid - f.lon, cos_lon = std::cos(dl);
        da = p.sinc_half * dot(f.direction, Vec3{f.sin_lat * cos_lon, -std::sin(dl), -f.cos_lat * cos_lon});
        dc = p.sinc_half * std::cos(parameter) * mid.tangent;
    }
    const double span = latitude ? p.width : p.width * std::cos(parameter);
    const double eps = std::numeric_limits<double>::epsilon();
    const double min_s = std::min(m.angle.one_minus_c.value(), q.angle.one_minus_c.value());
    const double max_s = std::max(m.angle.one_minus_c.value(), q.angle.one_minus_c.value());
    const double closest = std::min(prism.r2, std::max(prism.r1, p.r.value()));
    const double gap = (p.r.value() - closest) / p.r.value();
    const Jet dw = span * span > std::max(64.0 * eps, series_span_ratio * series_span_ratio *
                                                          (2.0 * max_s + gap * gap)) &&
                           min_s > 32.0 * eps
                       ? (wp - wm) / p.width
                       : dc * w_hat_divided_difference_c(prism, p.r, m.angle, q.angle);
    return 0.5 * ((ap + am) * dw + (wp + wm) * da);
}

inline detail::Jet paired_kernel_jet(const Prism &prism, const detail::PreparedPairedKernel &p,
                                     double parameter) {
    const double origin = p.kind == EdgeKind::Latitude ? p.frame.lon : p.frame.lat;
    return paired_kernel_jet(prism, p, parameter, parameter - origin);
}

inline detail::Jet paired_kernel_jet(const Prism &prism, const Point &point, EdgeKind kind,
                                     double parameter) {
    return paired_kernel_jet(prism, prepare_paired_kernel(prism, point, kind), parameter);
}

inline double paired_kernel_prepared(Component component, const Prism &prism,
                                     const detail::PreparedPairedKernel &prepared, double parameter) {
    const detail::ScopedJetContext context(static_cast<std::size_t>(component));
    return detail::derivative(paired_kernel_jet(prism, prepared, parameter), component);
}

inline detail::Components paired_kernel_all(const Prism &prism, const Point &point, EdgeKind kind,
                                            double parameter) {
    const detail::ScopedJetContext context(20);
    return detail::derivatives(paired_kernel_jet(prism, point, kind, parameter));
}

inline double paired_kernel(Component component, const Prism &prism, const Point &point, EdgeKind kind,
                            double parameter) {
    const detail::ScopedJetContext context(static_cast<std::size_t>(component));
    return detail::derivative(paired_kernel_jet(prism, point, kind, parameter), component);
}

inline detail::Jet scaled_spherical_flux(const Prism &prism, const Point &point) {
    const double half = 0.5 * (prism.lat2 - prism.lat1);
    const double mid = prism.lat1 + half;
    return detail::radial_f_divided_difference(prism.r1, prism.r2, detail::observation_radius_jet(point.r)) *
           (std::cos(mid) * detail::sinc(half));
}

inline detail::Components scaled_explicit_all(const Prism &prism, const Point &point) {
    const detail::ScopedJetContext context(20);
    return detail::derivatives(scaled_spherical_flux(prism, point));
}

inline double scaled_explicit(Component component, const Prism &prism, const Point &point) {
    const detail::ScopedJetContext context(static_cast<std::size_t>(component));
    return detail::derivative(scaled_spherical_flux(prism, point), component);
}

inline double explicit_term(Component component, const Prism &prism, const Point &point) {
    return (prism.r2 - prism.r1) * (prism.lat2 - prism.lat1) * (prism.lon2 - prism.lon1) *
           scaled_explicit(component, prism, point);
}

} // namespace Tesseroid
