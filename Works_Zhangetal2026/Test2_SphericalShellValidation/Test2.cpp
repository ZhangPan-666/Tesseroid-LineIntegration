#define TLI_MMSI_REQUIRED
#ifndef TLI_SHELL_SAMPLE
#define TLI_ENABLE_MPI
#endif
#line 1 "_tesseroid_MSI.h"


#line 1 "_TLI_estimate.h"


#line 1 "_integral.h"


#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <queue>
#include <vector>

namespace Tesseroid {

struct IntegralInfo {
    double error = 0.0;
    // Approximation to the integral of |f| used by the global roundoff floor.
    double absolute = 0.0;
    std::size_t evaluations = 0;
    std::size_t intervals = 0;
    bool converged = true;
};

struct IntegralOptions {
    double atol = 1.0e-12;
    double rtol = 1.0e-10;
    std::size_t max_evaluations = 200000;
    std::size_t max_intervals = 10000;
    bool use_gk21 = false;
};

namespace detail {

inline void compensated_add(double value,double& sum,double& correction){
    const double updated=sum+value;
    correction+=(std::abs(sum)>=std::abs(value))
        ? (sum-updated)+value
        : (value-updated)+sum;
    sum=updated;
}

struct GKInterval {
    double a = 0.0;
    double b = 0.0;
    double value = 0.0;
    double error = 0.0;
    double absolute = 0.0;
};

struct LargerError {
    bool operator()(const GKInterval& lhs, const GKInterval& rhs) const {
        return lhs.error < rhs.error;
    }
};

template <class F>
inline GKInterval gk15(const F& f, double a, double b,
                       std::size_t& evaluations) {
    static constexpr std::array<double, 8> xgk = {
        0.991455371120812639206854697526329,
        0.949107912342758524526189684047851,
        0.864864423359769072789712788640926,
        0.741531185599394439863864773280788,
        0.586087235467691130294144838258730,
        0.405845151377397166906606412076961,
        0.207784955007898467600689403773245,
        0.0};
    static constexpr std::array<double, 4> wg = {
        0.129484966168869693270611432679082,
        0.279705391489276667901467771423780,
        0.381830050505118944950369775488975,
        0.417959183673469387755102040816327};
    static constexpr std::array<double, 8> wgk = {
        0.022935322010529224963732008058970,
        0.063092092629978553290700663189204,
        0.104790010322250183839876322541518,
        0.140653259715525918745189590510238,
        0.169004726639267902826583426598550,
        0.190350578064785409913256402421014,
        0.204432940075298892414161999234649,
        0.209482141084727828012999174891714};

    const double center = 0.5 * (a + b);
    const double half = 0.5 * (b - a);
    const double fc = f(center);
    evaluations += 1;

    double resg = wg[3] * fc;
    double resk = wgk[7] * fc;
    double resabs = wgk[7] * std::abs(fc);
    std::array<double, 7> fsum{}, fleft{}, fright{};

    for (std::size_t j = 0; j < 7; ++j) {
        const double abscissa = half * xgk[j];
        const double f1 = f(center - abscissa);
        const double f2 = f(center + abscissa);
        evaluations += 2;
        fleft[j] = f1;
        fright[j] = f2;
        fsum[j] = f1 + f2;
        resk = std::fma(wgk[j],fsum[j],resk);
        resabs = std::fma(wgk[j],std::abs(f1)+std::abs(f2),resabs);
    }
    resg += wg[0] * fsum[1] + wg[1] * fsum[3] + wg[2] * fsum[5];

    const double mean = 0.5 * resk;
    double resasc = wgk[7] * std::abs(fc - mean);
    for (std::size_t j = 0; j < 7; ++j) {
        resasc += wgk[j] * (std::abs(fleft[j] - mean) + std::abs(fright[j] - mean));
    }

    const double value = resk * half;
    resabs *= std::abs(half);
    resasc *= std::abs(half);
    double error = std::abs((resk - resg) * half);
    if (resasc > 0.0 && error > 0.0) {
        const double scale = std::pow(200.0 * error / resasc, 1.5);
        error = resasc * std::min(1.0, scale);
    }
    const double roundoff = 50.0 * std::numeric_limits<double>::epsilon() * resabs;
    error = std::max(error, roundoff);
    return GKInterval{a, b, value, error, resabs};
}

template <class F>
inline GKInterval gk21(const F& f,double a,double b,
                       std::size_t& evaluations){
    static constexpr std::array<double,11> xgk={
        0.995657163025808080735527280689003,0.973906528517171720077964012084452,
        0.930157491355708226001207180059508,0.865063366688984510732096688423493,
        0.780817726586416897063717578345042,0.679409568299024406234327365114874,
        0.562757134668604683339000099272694,0.433395394129247190799265943165784,
        0.294392862701460198131126603103866,0.148874338981631210884826001129720,
        0.0};
    static constexpr std::array<double,5> wg={
        0.066671344308688137593568809893332,0.149451349150580593145776339657697,
        0.219086362515982043995534934228163,0.269266719309996355091226921569469,
        0.295524224714752870173892994651338};
    static constexpr std::array<double,11> wgk={
        0.011694638867371874278064396062192,0.032558162307964727478818972459390,
        0.054755896574351996031381300244580,0.075039674810919952767043140916190,
        0.093125454583697605535065465083366,0.109387158802297641899210590325805,
        0.123491976262065851077958109831074,0.134709217311473325928054001771707,
        0.142775938577060080797094273138717,0.147739104901338491374841515972068,
        0.149445554002916905664936468389821};
    const double center=0.5*(a+b),half=0.5*(b-a);
    const double fc=f(center);++evaluations;
    double resg=0.0,resk=wgk[10]*fc,resabs=wgk[10]*std::abs(fc);
    std::array<double,10> fl{},fr{},fs{};
    for(std::size_t j=0;j<10;++j){
        const double dx=half*xgk[j];
        fl[j]=f(center-dx);fr[j]=f(center+dx);evaluations+=2;
        fs[j]=fl[j]+fr[j];
        resk=std::fma(wgk[j],fs[j],resk);
        resabs=std::fma(wgk[j],std::abs(fl[j])+std::abs(fr[j]),resabs);
        if((j&1U)!=0U)resg=std::fma(wg[(j-1)/2],fs[j],resg);
    }
    const double mean=0.5*resk;
    double resasc=wgk[10]*std::abs(fc-mean);
    for(std::size_t j=0;j<10;++j)
        resasc+=wgk[j]*(std::abs(fl[j]-mean)+std::abs(fr[j]-mean));
    const double value=resk*half;
    resabs*=std::abs(half);resasc*=std::abs(half);
    double error=std::abs((resk-resg)*half);
    if(resasc>0.0&&error>0.0){
        const double scale=std::pow(200.0*error/resasc,1.5);
        error=resasc*std::min(1.0,scale);
    }
    error=std::max(error,50.0*std::numeric_limits<double>::epsilon()*resabs);
    return GKInterval{a,b,value,error,resabs};
}

template<class F>
inline GKInterval scalar_rule(const F& f,double a,double b,
                              std::size_t& evaluations,bool use_gk21){
    return use_gk21?gk21(f,a,b,evaluations):gk15(f,a,b,evaluations);
}

inline std::size_t scalar_rule_cost(bool use_gk21){
    return use_gk21?21U:15U;
}

} // namespace detail

template <class F>
inline double integral(const F& f, double a, double b,
                            const IntegralOptions& options = {},
                            IntegralInfo* info = nullptr) {
    IntegralInfo local;
    if (a == b) {
        if (info) *info = local;
        return 0.0;
    }
    if (b < a) {
        const double value = -integral(f, b, a, options, &local);
        if (info) *info = local;
        return value;
    }

    std::priority_queue<detail::GKInterval, std::vector<detail::GKInterval>,
                        detail::LargerError> queue;
    auto first=detail::scalar_rule(f,a,b,local.evaluations,options.use_gk21);
    queue.push(first);
    double total = first.value;
    double correction = 0.0;
    double total_error = first.error;
    double total_absolute = first.absolute;
    local.intervals = 1;

    const double rtol = std::max(options.rtol,
        500.0 * std::numeric_limits<double>::epsilon());
    auto tolerance = [&]() {
        const double roundoff_floor=50.0*std::numeric_limits<double>::epsilon()*
            total_absolute;
        return std::max({std::max(0.0,options.atol),
            rtol*std::abs(total+correction),roundoff_floor});
    };

    while (total_error > tolerance()) {
        if (queue.empty() || local.evaluations+2*detail::scalar_rule_cost(options.use_gk21)>options.max_evaluations ||
            local.intervals + 1 > options.max_intervals) {
            local.converged = false;
            break;
        }
        const auto worst = queue.top();
        queue.pop();
        const double mid = 0.5 * (worst.a + worst.b);
        if (mid == worst.a || mid == worst.b) {
            local.converged = false;
            break;
        }
        auto left=detail::scalar_rule(f,worst.a,mid,local.evaluations,options.use_gk21);
        auto right=detail::scalar_rule(f,mid,worst.b,local.evaluations,options.use_gk21);
        const double delta=(left.value-worst.value)+right.value;
        detail::compensated_add(delta,total,correction);
        total_error += left.error + right.error - worst.error;
        total_error = std::max(0.0, total_error);
        total_absolute += left.absolute + right.absolute - worst.absolute;
        total_absolute = std::max(0.0,total_absolute);
        queue.push(left);
        queue.push(right);
        ++local.intervals;
    }

    local.error = total_error;
    local.absolute = total_absolute;
    if (info) *info = local;
    return total+correction;
}

} // namespace Tesseroid
#line 4 "_TLI_estimate.h"
#line 1 "_TLI_integralkernel.h"


#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>

namespace Tesseroid {

constexpr double PI = 3.141592653589793238462643383279502884;

enum class Component {
    V, Vx, Vy, Vz,
    Vxx, Vxy, Vxz, Vyy, Vyz, Vzz,
    Vxxx, Vxxy, Vxxz, Vxyy, Vxyz, Vxzz,
    Vyyy, Vyyz, Vyzz, Vzzz
};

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
inline constexpr std::size_t jet_hessian_row = 21;
inline const auto& jet_context_table() {
    static const auto table = [] {
        std::array<JetContext, jet_hessian_row + 3> result{};
        for (std::size_t target = 0; target < result.size(); ++target) {
            auto needed = [target](JetExponent b) {
                if (target == 20)
                    return true;
                if (target >= jet_hessian_row) {
                    const int order = b.x + b.y + b.z;
                    const int powers[] = {b.x, b.y, b.z};
                    return order < 2 || (order == 2 && powers[target - jet_hessian_row] > 0);
                }
                const auto a = jet_exponent[target];
                return b.x <= a.x && b.y <= a.y && b.z <= a.z;
            };
            auto& context = result[target];
            for (std::size_t i = 0; i < jet_exponent.size(); ++i)
                if (needed(jet_exponent[i]))
                    context.indices[context.index_count++] = static_cast<std::uint8_t>(i);
            for (const auto& product : jet_products)
                if (needed(jet_exponent[product.out]))
                    context.products[context.product_count++] = product;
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
    SourceJet<N> xp;
    for (std::size_t n = 0; n < N; ++n)
        xp.a[n] = x.a[n + 1] * static_cast<double>(n + 1);
    const SourceJet<N> q = xp / x;
    SourceJet<N> z;
    z.a[0] = log(x.a[0]);
    for (std::size_t n = 0; n < N; ++n)
        z.a[n + 1] = q.a[n] / static_cast<double>(n + 1);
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

inline std::array<int, 3> multi_index(Component c) {
    switch (c) {
    case Component::V: return {0,0,0};
    case Component::Vx: return {1,0,0}; case Component::Vy: return {0,1,0}; case Component::Vz: return {0,0,1};
    case Component::Vxx: return {2,0,0}; case Component::Vxy: return {1,1,0}; case Component::Vxz: return {1,0,1};
    case Component::Vyy: return {0,2,0}; case Component::Vyz: return {0,1,1}; case Component::Vzz: return {0,0,2};
    case Component::Vxxx: return {3,0,0}; case Component::Vxxy: return {2,1,0}; case Component::Vxxz: return {2,0,1};
    case Component::Vxyy: return {1,2,0}; case Component::Vxyz: return {1,1,1}; case Component::Vxzz: return {1,0,2};
    case Component::Vyyy: return {0,3,0}; case Component::Vyyz: return {0,2,1}; case Component::Vyzz: return {0,1,2};
    case Component::Vzzz: return {0,0,3};
    }
    return {0,0,0};
}

inline double factorial(int n) { return n < 2 ? 1.0 : (n == 2 ? 2.0 : 6.0); }
inline double derivative(const Jet& x, Component c) {
    const auto m = multi_index(c);
    return x.at(m[0],m[1],m[2])*
           factorial(m[0])*factorial(m[1])*factorial(m[2]);
}

using Components = std::array<double,20>;

inline Components derivatives(const Jet& x) {
    Components out{};
    for (int i=0;i<20;++i)
        out[static_cast<std::size_t>(i)]=derivative(x,static_cast<Component>(i));
    return out;
}

} // namespace detail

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

inline double paired_kernel_prepared(Component component, const Prism &prism,
                                     const detail::PreparedPairedKernel &p, double parameter) {
    const detail::ScopedJetContext context(static_cast<std::size_t>(component));
    const double origin = p.kind == EdgeKind::Latitude ? p.frame.lon : p.frame.lat;
    return detail::derivative(paired_kernel_jet(prism, p, parameter, parameter - origin), component);
}

inline double scaled_explicit(Component component, const Prism &prism, const Point &point) {
    using namespace detail;
    const ScopedJetContext context(static_cast<std::size_t>(component));
    const Jet r = observation_radius_jet(point.r);
    const double hc = 0.5 * (prism.lat2 - prism.lat1);
    const double latc = 0.5 * (prism.lat1 + prism.lat2);
    const double sinc = detail::sinc(hc);
    const Jet fdd = radial_f_divided_difference(prism.r1, prism.r2, r);
    return derivative(fdd * (std::cos(latc) * sinc), component);
}

} // namespace Tesseroid
#line 5 "_TLI_estimate.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>


namespace Tesseroid {

struct EstimateOptions {
    IntegralOptions integration{};
    double radial_limit_relative_step = 1.0e-5;
    std::size_t radial_limit_max_refinements = 4;
    double gravitational_constant = 6.67430e-11;
};

struct EstimateInfo {
    Component component = Component::V;
    double value = 0.0;
    double error = 0.0;
    double absolute = 0.0;
    std::size_t integral_evaluations = 0;
    std::size_t intervals = 0;
    bool converged = true;
    double milliseconds = 0.0;
};

namespace detail {

inline double clamp(double x, double a, double b) {
    return std::min(b, std::max(a, x));
}

inline bool close_coordinate(double x,double y){
    return std::abs(x-y)<=64.0*std::numeric_limits<double>::epsilon()*
        std::max({1.0,std::abs(x),std::abs(y)});
}

inline double coordinate_tolerance(double x,double a,double b){
    return 64.0*std::numeric_limits<double>::epsilon()*
        std::max({1.0,std::abs(x),std::abs(a),std::abs(b)});
}

inline bool open_coordinate(double x,double a,double b){
    const double tol=coordinate_tolerance(x,a,b);
    return x>a+tol&&x<b-tol;
}

inline bool closed_coordinate(double x,double a,double b){
    const double tol=coordinate_tolerance(x,a,b);
    return x>=a-tol&&x<=b+tol;
}

enum class BoundaryLocation { Regular, OuterRadialFace, LowerRadialFace, EdgeOrCorner };

inline BoundaryLocation boundary_location(const Prism&p,const Point&x){
    const bool on_r1=close_coordinate(x.r,p.r1);
    const bool on_r2=close_coordinate(x.r,p.r2);
    const bool lat_open=open_coordinate(x.lat,p.lat1,p.lat2);
    const double lon=x.lon+std::round((0.5*(p.lon1+p.lon2)-x.lon)/(2.0*PI))*(2.0*PI);
    const bool lon_open=open_coordinate(lon,p.lon1,p.lon2);
    const bool lat_closed=closed_coordinate(x.lat,p.lat1,p.lat2);
    const bool lon_closed=closed_coordinate(lon,p.lon1,p.lon2);
    if((on_r1||on_r2)&&lat_open&&lon_open)
        return on_r2?BoundaryLocation::OuterRadialFace:BoundaryLocation::LowerRadialFace;
    if((on_r1||on_r2)&&lat_closed&&lon_closed)
        return BoundaryLocation::EdgeOrCorner;

    const bool radial=p.r1<=x.r&&x.r<=p.r2;
    const bool polar=std::abs(std::cos(x.lat))<=64.0*std::numeric_limits<double>::epsilon();
    const bool latitude_face=(close_coordinate(x.lat,p.lat1)||close_coordinate(x.lat,p.lat2))&&
        radial&&(lon_closed||polar);
    const bool longitude_face=(close_coordinate(lon,p.lon1)||close_coordinate(lon,p.lon2))&&
        radial&&lat_closed&&!polar;
    return latitude_face||longitude_face?BoundaryLocation::EdgeOrCorner:BoundaryLocation::Regular;
}

inline double normalize_longitude(double longitude){
    double value=std::remainder(longitude,2.0*PI);
    if(value>=PI)value=-PI;
    return value;
}

inline void validate_geometry(const Prism& prism,const Point& point){
    const bool finite=std::isfinite(prism.r1)&&std::isfinite(prism.r2)&&
        std::isfinite(prism.lat1)&&std::isfinite(prism.lat2)&&
        std::isfinite(prism.lon1)&&std::isfinite(prism.lon2)&&
        std::isfinite(prism.density)&&std::isfinite(point.r)&&
        std::isfinite(point.lat)&&std::isfinite(point.lon);
    if(!finite||!(prism.r1>0.0&&prism.r2>prism.r1&&point.r>0.0&&
       prism.lat1>=-0.5*PI&&prism.lat1<prism.lat2&&prism.lat2<=0.5*PI&&
       prism.lon1>=-PI&&prism.lon1<prism.lon2&&prism.lon2<=PI&&
       point.lat>=-0.5*PI&&point.lat<=0.5*PI&&point.lon>=-PI&&point.lon<PI))
        throw std::invalid_argument(
            "invalid geometry: require positive ordered radii, principal latitude bounds, "
            "and -pi <= lon1 < lon2 <= pi; split antimeridian-crossing tesseroids first");
}

inline double periodic_candidate(double x, double a, double b,
                                      double period) {
    const double k = std::round((0.5*(a+b)-x)/period);
    double best = x + k*period;
    if (best < a) best += period;
    if (best > b) best -= period;
    return clamp(best,a,b);
}

inline double angular_separation(const Point& point,double source_lat,double source_lon){
    const double half_lat=0.5*(source_lat-point.lat);
    const double half_lon=0.5*std::remainder(source_lon-point.lon,2.0*PI);
    const double slat=std::sin(half_lat),slon=std::sin(half_lon);
    const double hav=clamp(slat*slat+std::cos(point.lat)*std::cos(source_lat)*slon*slon,0.0,1.0);
    const double opposite_lat=std::sin(0.5*(source_lat+point.lat)),clon=std::cos(half_lon);
    const double opposite=opposite_lat*opposite_lat+std::cos(point.lat)*std::cos(source_lat)*clon*clon;
    return 2.0*std::atan2(std::sqrt(hav),std::sqrt(std::max(0.0,opposite)));
}

inline double geometric_projection(const Edge& edge,const Point& point){
    if(edge.kind==EdgeKind::Latitude){
        if(std::abs(std::cos(point.lat))<=
           64.0*std::numeric_limits<double>::epsilon())
            return 0.5*(edge.a+edge.b);
        return periodic_candidate(point.lon,edge.a,edge.b,2.0*PI);
    }
    const double latitude=std::atan2(
        std::sin(point.lat),
        std::cos(point.lat)*std::cos(edge.fixed-point.lon));
    return clamp(latitude,edge.a,edge.b);
}

// Analytic longitude integration avoids cancellation at the pole. The DE rule
// uses b = 2*sqrt(r*rho)*sin(theta/2) = |r-rho|*sinh(s).
struct PolarDENode { double x,complement,w; };

inline std::vector<PolarDENode> polar_de_nodes(double step){
    std::vector<PolarDENode> nodes;
    for(int k=0;k<1000;++k){
        const double t=static_cast<double>(k)*step;
        const double u=0.5*PI*std::sinh(t);
        if(u>20.0)break;
        const double ch=std::cosh(u);
        const double tail=std::exp(-2.0*u),small=tail/(1.0+tail),large=1.0-small;
        const double w=0.25*PI*std::cosh(t)/(ch*ch)*step;
        nodes.push_back({large,small,w});
        if(k!=0) nodes.push_back({small,large,w});
    }
    return nodes;
}

// [1,cos,sin,cos^2,cos*sin,sin^2,cos^3,cos^2*sin,cos*sin^2,sin^3]
constexpr unsigned polar_axial=1u|(1u<<3)|(1u<<9)|(1u<<19);
inline std::array<double,10> polar_longitude_moments(double a,double b,unsigned mask){
    const double width=b-a,half=0.5*width,mid=a+half;
    if(!(mask&~polar_axial)) return {{width}};
    if(width==2.0*PI) return {{width,0,0,PI,0,PI,0,0,0,0}};
    const double sm=std::sin(mid),cm=std::cos(mid),sh=std::sin(half);
    if(mask<(1u<<4)) return {{width,2*sh*cm,2*sh*sm}};
    const double w2=width*width;
    const double s2=half*(width<0.125 ? w2*(1.0/6.0+w2*(-1.0/120.0+
        w2*(1.0/5040.0+w2*(-1.0/362880.0+w2/39916800.0)))) : 1.0-sinc(width));
    const double c2=width-s2;
    std::array<double,10> m{{width,2*sh*cm,2*sh*sm,cm*cm*c2+sm*sm*s2,sm*cm*(c2-s2),sm*sm*c2+cm*cm*s2}};
    if(mask>=(1u<<10)){
        const double cs2=(2.0/3.0)*sh*sh*sh,c3=2.0*sh-cs2;
        if(mask&(1u<<10)) m[6]=cm*(cm*cm*c3+3*sm*sm*cs2);
        if(mask&(1u<<11)) m[7]=sm*(cm*cm*c3+(sm*sm-2*cm*cm)*cs2);
        if(mask&(1u<<13)) m[8]=cm*(sm*sm*c3+(cm*cm-2*sm*sm)*cs2);
        if(mask&(1u<<16)) m[9]=sm*(sm*sm*c3+3*cm*cm*cs2);
    }
    return m;
}

inline bool polar_cartesian_applicable(const Prism& prism,const Point& point){
    const bool north=close_coordinate(point.lat,0.5*PI);
    const bool south=close_coordinate(point.lat,-0.5*PI);
    const bool radially_separate=point.r>prism.r2||point.r<prism.r1;
    // Radial or angular separation is sufficient for a nonsingular polar integral.
    const bool angularly_separate=(north||south)&&
        !closed_coordinate(point.lat,prism.lat1,prism.lat2);
    return (north||south)&&(radially_separate||angularly_separate);
}

inline Components polar_cartesian_level(const Prism& prism,const Point& point,
                                        const std::array<double,10>& moments,
                                        const std::vector<PolarDENode>& nodes,unsigned mask,
                                        Components& magnitude,std::size_t& evaluations){
    const bool north=point.lat>=0.0;
    const double pole_sign=north?1.0:-1.0;
    const double theta_min=north?0.5*PI-prism.lat2:prism.lat1+0.5*PI;
    const double theta_max=north?0.5*PI-prism.lat1:prism.lat2+0.5*PI;
    const bool transverse=(mask&~polar_axial)!=0;
    Components total{},correction{};
    magnitude={};

    // Split at the observation radius to resolve the interior radial ridge.
    std::array<std::pair<double,double>,2> radial_panels{{
        {prism.r1,prism.r2},{0.0,0.0}}};
    std::size_t radial_panel_count=1;
    if(point.r>prism.r1&&point.r<prism.r2){
        radial_panels[0]={prism.r1,point.r};
        radial_panels[1]={point.r,prism.r2};
        radial_panel_count=2;
    }

    for(std::size_t panel_index=0;panel_index<radial_panel_count;++panel_index){
      const double radial_a=radial_panels[panel_index].first;
      const double radial_b=radial_panels[panel_index].second;
      const double radial_width=radial_b-radial_a;
      for(const auto& radial_node:nodes){
        const double rho=radial_a+radial_width*radial_node.x;
        const double radial_delta=radial_node.x<=0.5
            ? std::fma(-radial_width,radial_node.x,point.r-radial_a)
            : std::fma(radial_width,radial_node.complement,point.r-radial_b);
        const double radial_gap=std::abs(radial_delta);
        const double root=std::sqrt(point.r*rho);
        const double b_min=2.0*root*std::sin(0.5*theta_min);
        const double b_max=2.0*root*std::sin(0.5*theta_max);
        const double s_min=radial_gap==0.0?0.0:std::asinh(b_min/radial_gap);
        const double span=radial_gap==0.0?b_max-b_min:std::asinh(b_max/radial_gap)-s_min;
        const double ratio=transverse?std::sqrt(rho/point.r):0.0;
        for(const auto& angular_node:nodes){
            double b,angular_jacobian;
            if(radial_gap==0.0){
                b=b_min+span*angular_node.x;
                angular_jacobian=span*angular_node.w;
            }else{
                const double parameter=s_min+span*angular_node.x;
                b=radial_gap*std::sinh(parameter);
                angular_jacobian=radial_gap*std::cosh(parameter)*span*angular_node.w;
            }
            double qx_scale=0.0,qy_scale=0.0;
            if(transverse){
                const double h=b/(2.0*root);
                const double offset=b*ratio*std::sqrt(std::max(0.0,(1.0-h)*(1.0+h)));
                qx_scale=pole_sign*offset;
                qy_scale=-offset;
            }
            const double qz=radial_delta+b*b/(2.0*point.r);
            const double distance2=radial_delta*radial_delta+b*b;
            const double inverse=1.0/std::sqrt(distance2);
            const double inverse3=mask>1u?inverse/distance2:0.0;
            const double inverse5=mask>=(1u<<4)?inverse3/distance2:0.0;
            const double inverse7=mask>=(1u<<10)?inverse5/distance2:0.0;
            const double jacobian=(rho*b/point.r)*
                radial_width*radial_node.w*
                angular_jacobian;

            auto add=[&](std::size_t k,double value){
                const double term=jacobian*value;
                compensated_add(term,total[k],correction[k]);
                magnitude[k]+=std::abs(term);
            };
            if(mask&(1u<<0)) add(0,moments[0]*inverse);
            if(mask&(1u<<1)) add(1,-qx_scale*moments[1]*inverse3);
            if(mask&(1u<<2)) add(2,-qy_scale*moments[2]*inverse3);
            if(mask&(1u<<3)) add(3,-qz*moments[0]*inverse3);
            if(mask>=(1u<<4)){
                if(mask&(1u<<4)) add(4,3.0*qx_scale*qx_scale*moments[3]*inverse5-moments[0]*inverse3);
                if(mask&(1u<<5)) add(5,3.0*qx_scale*qy_scale*moments[4]*inverse5);
                if(mask&(1u<<6)) add(6,3.0*qx_scale*qz*moments[1]*inverse5);
                if(mask&(1u<<7)) add(7,3.0*qy_scale*qy_scale*moments[5]*inverse5-moments[0]*inverse3);
                if(mask&(1u<<8)) add(8,3.0*qy_scale*qz*moments[2]*inverse5);
                if(mask&(1u<<9)) add(9,(3.0*qz*qz*inverse5-inverse3)*moments[0]);
            }
            if(mask>=(1u<<10)){
                if(mask&(1u<<10)) add(10,9.0*qx_scale*moments[1]*inverse5-15.0*qx_scale*qx_scale*qx_scale*moments[6]*inverse7);
                if(mask&(1u<<11)) add(11,3.0*qy_scale*moments[2]*inverse5-15.0*qx_scale*qx_scale*qy_scale*moments[7]*inverse7);
                if(mask&(1u<<12)) add(12,3.0*qz*moments[0]*inverse5-15.0*qx_scale*qx_scale*qz*moments[3]*inverse7);
                if(mask&(1u<<13)) add(13,3.0*qx_scale*moments[1]*inverse5-15.0*qx_scale*qy_scale*qy_scale*moments[8]*inverse7);
                if(mask&(1u<<14)) add(14,-15.0*qx_scale*qy_scale*qz*moments[4]*inverse7);
                if(mask&(1u<<15)) add(15,3.0*qx_scale*moments[1]*inverse5-15.0*qx_scale*qz*qz*moments[1]*inverse7);
                if(mask&(1u<<16)) add(16,9.0*qy_scale*moments[2]*inverse5-15.0*qy_scale*qy_scale*qy_scale*moments[9]*inverse7);
                if(mask&(1u<<17)) add(17,3.0*qz*moments[0]*inverse5-15.0*qy_scale*qy_scale*qz*moments[5]*inverse7);
                if(mask&(1u<<18)) add(18,3.0*qy_scale*moments[2]*inverse5-15.0*qy_scale*qz*qz*moments[2]*inverse7);
                if(mask&(1u<<19)) add(19,(9.0*qz*inverse5-15.0*qz*qz*qz*inverse7)*moments[0]);
            }
        }
      }
    }
    evaluations+=radial_panel_count*nodes.size()*nodes.size();
    for(std::size_t component_index=0;component_index<20;++component_index)
        if(mask&(1u<<component_index)) total[component_index]+=correction[component_index];
    return total;
}

inline std::vector<EstimateInfo> polar_cartesian_estimate_all(
    const Prism& prism,const Point& point,const EstimateOptions& options,unsigned mask=(1u<<20)-1u){
    const auto start=std::chrono::steady_clock::now();
    Components previous{},previous_difference{},coarse_difference{};
    Components current{},absolute{};
    std::size_t evaluations=0;
    constexpr std::array<double,5> steps{{
        0.25,0.125,0.0625,0.03125,0.015625}};
    const bool touches_observation_pole=
        (point.lat>=0.0&&close_coordinate(prism.lat2,0.5*PI))||
        (point.lat<0.0&&close_coordinate(prism.lat1,-0.5*PI));
    const double radial_gap=point.r>prism.r2
        ? point.r-prism.r2:prism.r1-point.r;
    const std::size_t step_count=
        touches_observation_pole&&radial_gap/point.r<1.0e-6?5:4;
    const auto moments=polar_longitude_moments(prism.lon1,prism.lon2,mask);
    std::size_t interval_count=0;
    for(std::size_t step_index=0;step_index<step_count;++step_index){
        const auto nodes=polar_de_nodes(steps[step_index]);
        interval_count=nodes.size();
        current=polar_cartesian_level(prism,point,moments,nodes,mask,absolute,evaluations);
        if(step_index>0){
            coarse_difference=previous_difference;
            for(std::size_t k=0;k<current.size();++k)
                if(mask&(1u<<k)) previous_difference[k]=std::abs(current[k]-previous[k]);
        }
        previous=current;
    }

    const double scale=options.gravitational_constant*prism.density;
    const double scale_abs=std::abs(scale);
    std::vector<EstimateInfo> result(20);
    const double milliseconds=std::chrono::duration<double,std::milli>(
        std::chrono::steady_clock::now()-start).count();
    for(std::size_t k=0;k<20;++k){
        auto& item=result[k];
        item.component=static_cast<Component>(k);
        if(!(mask&(1u<<k))) continue;
        item.value=scale*current[k];
        const double fine_difference=previous_difference[k];
        const double preceding_difference=coarse_difference[k];
        double normalized_error=fine_difference;
        if(preceding_difference>0.0&&
           fine_difference<0.25*preceding_difference)
            normalized_error=std::min(
                normalized_error,
                2.0*fine_difference*fine_difference/preceding_difference);
        item.error=scale_abs*normalized_error;
        item.absolute=scale_abs*absolute[k];
        item.integral_evaluations=evaluations;
        item.intervals=interval_count;
        const double effective_rtol=std::max(
            options.integration.rtol,
            500.0*std::numeric_limits<double>::epsilon());
        const double tolerance=std::max({
            options.integration.atol,
            effective_rtol*std::abs(item.value),
            50.0*std::numeric_limits<double>::epsilon()*item.absolute});
        item.converged=std::isfinite(item.value)&&std::isfinite(item.error)&&
                       item.error<=tolerance;
        item.milliseconds=milliseconds;
    }
    return result;
}

} // namespace detail

inline double estimate(Component component_id, const Prism& prism,
                       const Point& point, const EstimateOptions& options={},
                       EstimateInfo* output=nullptr) {
    const auto start=std::chrono::steady_clock::now();
    detail::validate_geometry(prism,point);
    if(detail::polar_cartesian_applicable(prism,point)){
        const auto k=static_cast<std::size_t>(component_id);
        if(k>=20) throw std::invalid_argument("Invalid component");
        const auto value=detail::polar_cartesian_estimate_all(prism,point,options,1u<<k)[k];
        if(output)*output=value;
        return value.value;
    }
    const detail::BoundaryLocation location=detail::boundary_location(prism,point);
    if(location==detail::BoundaryLocation::EdgeOrCorner)
        throw std::domain_error(
            "observation point lies on a latitude/longitude edge or corner; no boundary convention is defined");
    if(location==detail::BoundaryLocation::LowerRadialFace)
        throw std::domain_error(
            "observation point lies on the lower material face; specify an inner one-sided convention before evaluation");

    if(location==detail::BoundaryLocation::OuterRadialFace){
        double h=std::min(options.radial_limit_relative_step*point.r,
                          0.1*(prism.r2-prism.r1));
        h=std::max(h,256.0*std::numeric_limits<double>::epsilon()*point.r);
        EstimateInfo best;best.component=component_id;
        const std::size_t refinements=std::max<std::size_t>(1,options.radial_limit_max_refinements);
        for(std::size_t refinement=0;refinement<refinements;++refinement){
            Point p1=point,p2=point,p3=point;
            p1.r=prism.r2+h;p2.r=prism.r2+0.5*h;p3.r=prism.r2+0.25*h;
            EstimateInfo i1,i2,i3;
            const double f1=estimate(component_id,prism,p1,options,&i1);
            const double f2=estimate(component_id,prism,p2,options,&i2);
            const double f3=estimate(component_id,prism,p3,options,&i3);
            const double r1=f2+(f2-f1),r2=f3+(f3-f2);
            best=i3;best.value=r2+(r2-r1)/3.0;
            best.error=(8.0*i3.error+6.0*i2.error+i1.error)/3.0+std::abs(best.value-r2);
            best.absolute=(8.0*i3.absolute+6.0*i2.absolute+i1.absolute)/3.0;
            best.integral_evaluations=i1.integral_evaluations+i2.integral_evaluations+i3.integral_evaluations;
            best.intervals=i1.intervals+i2.intervals+i3.intervals;
            best.milliseconds=i1.milliseconds+i2.milliseconds+i3.milliseconds;
            const double effective_rtol=std::max(options.integration.rtol,
                500.0*std::numeric_limits<double>::epsilon());
            const double tolerance=std::max({options.integration.atol,
                effective_rtol*std::abs(best.value),
                50.0*std::numeric_limits<double>::epsilon()*best.absolute});
            best.converged=i1.converged&&i2.converged&&i3.converged&&best.error<=tolerance;
            if(best.converged)break;
            h*=0.5;
        }
        if(output)*output=best;
        return best.value;
    }

    EstimateInfo result;result.component=component_id;
    const double dr=prism.r2-prism.r1,dlat=prism.lat2-prism.lat1,dlon=prism.lon2-prism.lon1;
    const double physical_scale=0.5*options.gravitational_constant*prism.density*dr*dlat*dlon;
    if(physical_scale==0.0){
        result.milliseconds=std::chrono::duration<double,std::milli>(
            std::chrono::steady_clock::now()-start).count();
        if(output)*output=result;
        return 0.0;
    }

    const bool at_pole=std::abs(std::cos(point.lat))<=64.0*std::numeric_limits<double>::epsilon();
    const double effective_lon=at_pole?0.0:point.lon;
    const std::size_t component_index=static_cast<std::size_t>(component_id);
    const bool symmetry_odd=(component_index==2||component_index==5||component_index==8||
        component_index==11||component_index==14||component_index==16||component_index==18);
    const bool exact_zero=symmetry_odd && effective_lon-prism.lon1==prism.lon2-effective_lon;
    if(exact_zero){
        result.value=0.0;result.error=0.0;result.converged=true;
        result.milliseconds=std::chrono::duration<double,std::milli>(
            std::chrono::steady_clock::now()-start).count();
        if(output)*output=result;
        return 0.0;
    }

    double total=scaled_explicit(component_id,prism,point),correction=0.0,total_error=0.0;
    double total_absolute=std::abs(total);
    bool all_converged=true;
    const double normalized_atol=options.integration.atol/std::max(
        std::abs(physical_scale),std::numeric_limits<double>::min());

    for(int family=0;family<2;++family){
        const EdgeKind kind=family==0?EdgeKind::Latitude:EdgeKind::Longitude;
        const double center=family==0?0.5*(prism.lon1+prism.lon2):0.5*(prism.lat1+prism.lat2);
        const double half=family==0?0.5*dlon:0.5*dlat;
        detail::PreparedPairedKernel prepared;
        {
            const detail::ScopedJetContext context(static_cast<std::size_t>(component_id));
            prepared=prepare_paired_kernel(prism,point,kind);
        }
        const double origin=family==0 ? prepared.frame.lon : prepared.frame.lat;
        const double lower=family==0 ? prism.lon1 : prism.lat1;
        const double upper=family==0 ? prism.lon2 : prism.lat2;
        const double offset_mid=0.5*((lower-origin)+(upper-origin));
        auto f=[&](double z){
            const detail::ScopedJetContext context(component_index);
            return detail::derivative(paired_kernel_jet(prism,prepared,std::fma(half,z,center),
                std::fma(half,z,offset_mid)),component_id);
        };

        double fixed=0.0,t0=0.0;
        if(family==0){
            fixed=std::abs(point.lat-prism.lat1)<=std::abs(point.lat-prism.lat2)
                ?prism.lat1:prism.lat2;
            t0=at_pole?center:detail::periodic_candidate(point.lon,prism.lon1,prism.lon2,2.0*PI);
        }else{
            const double d1=std::abs(std::remainder(prism.lon1-effective_lon,2.0*PI));
            const double d2=std::abs(std::remainder(prism.lon2-effective_lon,2.0*PI));
            fixed=d1<=d2?prism.lon1:prism.lon2;
            t0=std::atan2(std::sin(point.lat),std::cos(point.lat)*std::cos(fixed-point.lon));
            t0=detail::clamp(t0,prism.lat1,prism.lat2);
        }
        const double z0=detail::clamp((t0-center)/half,-1.0,1.0);
        double source_lat=t0,source_lon=fixed;
        if(family==0){source_lat=fixed;source_lon=t0;}
        const double gamma=detail::angular_separation(point,source_lat,source_lon);
        double radial_gap=0.0;
        if(point.r<prism.r1)radial_gap=prism.r1-point.r;
        else if(point.r>prism.r2)radial_gap=point.r-prism.r2;
        const double core_width=std::sqrt(gamma*gamma+
            (radial_gap/point.r)*(radial_gap/point.r))/std::max(half,1e-30);
        const bool use_gk21=core_width<1.5&&radial_gap/point.r<0.02;
        const double ztol=256.0*std::numeric_limits<double>::epsilon();
        std::vector<double> split{-1.0,z0,1.0};
        std::sort(split.begin(),split.end());
        split.erase(std::unique(split.begin(),split.end(),[&](double a,double b){
            return std::abs(a-b)<=ztol;}),split.end());
        const std::size_t pieces=split.size()-1;
        for(std::size_t p=0;p<pieces;++p){
            const double a=split[p],b=split[p+1];
            const bool projection_left=std::abs(a-z0)<=ztol;
            const bool projection_right=std::abs(b-z0)<=ztol;
            auto mapped=[&](double s){
                double z=s,jacobian=1.0;
                if(projection_left&&projection_right){
                    z=a+(b-a)*std::pow(std::sin(0.5*s),2);
                    jacobian=0.5*(b-a)*std::sin(s);
                }else if(projection_left){
                    z=a+2.0*(b-a)*std::pow(std::sin(0.5*s),2);
                    jacobian=(b-a)*std::sin(s);
                }else if(projection_right){
                    z=b-2.0*(b-a)*std::pow(std::sin(0.5*s),2);
                    jacobian=(b-a)*std::sin(s);
                }
                return f(z)*jacobian;
            };
            const double integration_a=(projection_left||projection_right)
                ?0.0:a;
            const double integration_b=(projection_left||projection_right)
                ?((projection_left&&projection_right)?PI:0.5*PI):b;
            IntegralOptions piece_options=options.integration;
            piece_options.use_gk21=use_gk21;
            piece_options.atol=normalized_atol/(2.0*static_cast<double>(pieces));
            piece_options.max_evaluations=std::min<std::size_t>(options.integration.max_evaluations,10000);
            piece_options.max_intervals=std::min<std::size_t>(options.integration.max_intervals,500);
            IntegralInfo info;
            const double value=integral(mapped,integration_a,integration_b,
                                        piece_options,&info);
            detail::compensated_add(0.5*value,total,correction);
            total_error+=0.5*info.error;
            total_absolute+=0.5*info.absolute;
            result.integral_evaluations+=info.evaluations;result.intervals+=info.intervals;
            all_converged=all_converged&&info.converged;
        }
    }

    result.value=physical_scale*(total+correction);
    result.error=std::abs(physical_scale)*total_error;
    result.absolute=std::abs(physical_scale)*total_absolute;
    const double effective_rtol=std::max(options.integration.rtol,
        500.0*std::numeric_limits<double>::epsilon());
    const double tolerance=std::max({options.integration.atol,
        effective_rtol*std::abs(result.value),
        50.0*std::numeric_limits<double>::epsilon()*result.absolute});
    result.converged=all_converged&&std::isfinite(result.value)&&
        std::isfinite(result.error)&&result.error<=tolerance;
    result.milliseconds=std::chrono::duration<double,std::milli>(
        std::chrono::steady_clock::now()-start).count();
    if(output)*output=result;
    return result.value;
}

} // namespace Tesseroid
#line 4 "_tesseroid_MSI.h"
#line 1 "_integral2.h"



#line 4 "_integral2.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <queue>
#include <vector>

namespace Tesseroid {

template <std::size_t R, std::size_t C> struct FixedMatrix {
    std::array<double, R * C> values{};

    double& operator()(std::size_t row, std::size_t col) {
        return values[row * C + col];
    }

    const double& operator()(std::size_t row, std::size_t col) const {
        return values[row * C + col];
    }

    void fill(double value) { values.fill(value); }
};

using Matrix14 = FixedMatrix<14, 14>;

struct Gauss3Kronrod7Const {
    const std::array<double, 7> low_weights{{
        0.0, 5.0 / 9.0, 0.0, 8.0 / 9.0, 0.0, 5.0 / 9.0, 0.0}};
    const std::array<double, 7> high_weights{{
        0.1046562260264672, 0.2684880898683334,
        0.4013974147759622, 0.4509165386584744,
        0.4013974147759622, 0.2684880898683334,
        0.1046562260264672}};
    const std::array<double, 14> nodes{{
        0.009877182822994962, 0.05635083268962915,
        0.14143906266329936, 0.25, 0.35856093733670064,
        0.44364916731037085, 0.490122817177005,
        0.509877182822995, 0.5563508326896291,
        0.6414390626632993, 0.75, 0.8585609373367007,
        0.9436491673103709, 0.990122817177005}};
};

struct SubRectangle {
    double q = 0.0;
    double e = 0.0;
    double L = 0.0;
    double R = 0.0;
    double B = 0.0;
    double T = 0.0;
    double adjer = 0.0;
};

struct Integral2Info {
    double errbnd = 0.0;
    bool minRectWarn = false;
    bool maxNFEWarn = false;
    int NFE = 0;
};

struct TensorEvalResult {
    bool subdivided = true;
    std::array<double, 4> qsub{};
    std::array<double, 4> esub{};
};

inline double sum4(const std::array<double, 4>& values) {
    double sum=0.0,correction=0.0;
    for(double value:values) detail::compensated_add(value,sum,correction);
    return sum+correction;
}

class RectangleQueue {
  private:
    struct Compare {
        bool operator()(const SubRectangle& a, const SubRectangle& b) const {
            return a.adjer < b.adjer;
        }
    };

    std::priority_queue<SubRectangle, std::vector<SubRectangle>, Compare> queue_;
    double err_ok_ = 0.0;
    double sum_adjer_ = 0.0;

    void pushRect(double q, double e, double L, double R, double B,
                  double T, double adjer) {
        queue_.push(SubRectangle{q, e, L, R, B, T, adjer});
        sum_adjer_ += adjer;
    }

  public:
    bool empty() const { return queue_.empty(); }
    double errBnd() const { return err_ok_ + sum_adjer_; }
    void addErrOk(double value) { err_ok_ += value; }

    SubRectangle pop() {
        const SubRectangle rect = queue_.top();
        queue_.pop();
        sum_adjer_ -= rect.adjer;
        return rect;
    }

    void saveRectInfo(const std::array<double, 4>& qsub,
                      const std::array<double, 4>& esub,
                      double thetaL, double thetaR, double phiB, double phiT,
                      double tolerance, double area, double eps100,
                      double adjust) {
        const double thetaM = 0.5 * (thetaL + thetaR);
        const double phiM = 0.5 * (phiB + phiT);
        const double subArea = 0.25 * (thetaR - thetaL) * (phiT - phiB);
        double localTolerance = tolerance * subArea / area;
        localTolerance = std::max(
            std::abs(localTolerance), eps100 * std::abs(sum4(qsub)));

        auto save = [&](std::size_t i, double L, double R, double B, double T) {
            const double adjustedError = adjust * esub[i];
            if (adjustedError > localTolerance)
                pushRect(qsub[i], esub[i], L, R, B, T, adjustedError);
            else
                err_ok_ += adjustedError;
        };

        save(0, thetaL, thetaM, phiB, phiM);
        save(1, thetaM, thetaR, phiB, phiM);
        save(2, thetaL, thetaM, phiM, phiT);
        save(3, thetaM, thetaR, phiM, phiT);
    }
};

template <class Func>
inline TensorEvalResult PartitionIntegralQuad(
    double thetaL, double thetaR, double phiB, double phiT,
    int& nfe, double xmin, double xmax,
    double ymin, double ymax, const Func& function) {
    TensorEvalResult result;
    constexpr double tiny = 100.0 * std::numeric_limits<double>::epsilon();
    if (std::abs(thetaR - thetaL) <= tiny ||
        std::abs(phiT - phiB) <= tiny || std::abs(xmax - xmin) <= tiny ||
        std::abs(ymax - ymin) <= tiny) {
        result.subdivided = false;
        return result;
    }

    const Gauss3Kronrod7Const rule{};
    const double dtheta = thetaR - thetaL;
    const double dphi = phiT - phiB;
    const double dydt = ymax - ymin;
    std::array<double, 14> theta{}, phi{}, x{}, y{};
    Matrix14 X, Y;

    for (std::size_t i = 0; i < 14; ++i) {
        theta[i] = thetaL + rule.nodes[i] * dtheta;
        phi[i] = phiB + rule.nodes[i] * dphi;
        auto coordinate=[](double t,double lo,double hi){
            constexpr double pi=3.14159265358979323846;
            if(t<0.5*pi){
                const double s=std::sin(0.5*t);
                return std::fma(lo-hi,s*s,hi);
            }
            const double c=std::cos(0.5*t);
            return std::fma(hi-lo,c*c,lo);
        };
        x[i]=coordinate(theta[i],xmin,xmax);
        y[i]=coordinate(phi[i],ymin,ymax);
    }
    for (std::size_t i = 0; i < 14; ++i) {
        for (std::size_t j = 0; j < 14; ++j) {
            X(i, j) = x[j];
            Y(i, j) = y[i];
        }
    }

    Matrix14 values = function(X, Y);
    ++nfe;
    const double scale = 0.0625 * dtheta * dphi;

    for (std::size_t phiHalf = 0; phiHalf < 2; ++phiHalf) {
        for (std::size_t thetaHalf = 0; thetaHalf < 2; ++thetaHalf) {
            double high = 0.0;
            double difference=0.0,high_correction=0.0,error_correction=0.0;
            for (std::size_t i = 0; i < 7; ++i) {
                const std::size_t row = phiHalf * 7 + i;
                const double phiJacobian = dydt * std::sin(phi[row]);
                for (std::size_t j = 0; j < 7; ++j) {
                    const std::size_t col = thetaHalf * 7 + j;
                    const double jacobian = 0.25 * (xmax - xmin) *
                                            phiJacobian * std::sin(theta[col]);
                    const double weightedValue = values(row, col) * jacobian;
                    const double wh=rule.high_weights[i]*rule.high_weights[j];
                    const double wl=rule.low_weights[i]*rule.low_weights[j];
                    detail::compensated_add(wh*weightedValue,high,high_correction);
                    detail::compensated_add((wh-wl)*weightedValue,difference,error_correction);
                }
            }
            const std::size_t quadrant = phiHalf * 2 + thetaHalf;
            result.qsub[quadrant]=(high+high_correction)*scale;
            result.esub[quadrant]=std::abs((difference+error_correction)*scale);
        }
    }
    return result;
}

template <class Func>
inline double integral2t(const Func& function, double xmin, double xmax,
                         double ymin, double ymax, double absoluteTolerance = 1e-10,
                         double relativeTolerance = 1e-6, int maxFunEvals = 1000,
                         Integral2Info* info = nullptr) {
    constexpr double pi = 3.141592653589793238462643383279502884;
    int nfe = 0;
    const double thetaL = 0.0;
    const double thetaR = pi;
    const double phiB = 0.0;
    const double phiT = pi;
    const double area = pi * pi;

    auto first = PartitionIntegralQuad(
        thetaL, thetaR, phiB, phiT, nfe,
        xmin, xmax, ymin, ymax, function);
    double integral = sum4(first.qsub),correction=0.0;
    const double eps100 = 100.0 * std::numeric_limits<double>::epsilon();
    relativeTolerance = std::max(relativeTolerance, eps100);
    const double relativeEighth = std::max(relativeTolerance / 8.0, eps100);
    const double absoluteEighth = absoluteTolerance / 8.0;
    double tolerance = std::max(absoluteEighth,
                                relativeEighth * std::abs(integral+correction));
    double adjust = 1.0;

    RectangleQueue manager;
    manager.saveRectInfo(first.qsub, first.esub, thetaL, thetaR, phiB, phiT,
                         tolerance, area, eps100, adjust);
    bool minRectWarn = false;
    bool maxNFEWarn = false;

    while (!manager.empty() && manager.errBnd() > tolerance) {
        if(nfe>=maxFunEvals){ maxNFEWarn=true; break; }
        const SubRectangle rect = manager.pop();
        auto next = PartitionIntegralQuad(
            rect.L, rect.R, rect.B, rect.T, nfe,
            xmin, xmax, ymin, ymax, function);
        if (!next.subdivided) {
            minRectWarn = true;
            manager.addErrOk(rect.adjer);
            continue;
        }

        const double newIntegral = sum4(next.qsub);
        adjust = rect.e > 0.0
                     ? std::min(1.0, std::abs(rect.q - newIntegral) / rect.e)
                     : 1.0;
        detail::compensated_add(newIntegral-rect.q,integral,correction);
        tolerance = std::max(absoluteEighth,
                             relativeEighth * std::abs(integral+correction));
        manager.saveRectInfo(next.qsub, next.esub, rect.L, rect.R,
                             rect.B, rect.T, tolerance, area, eps100, adjust);
    }

    if (info != nullptr) {
        info->errbnd = manager.errBnd();
        info->minRectWarn = minRectWarn;
        info->maxNFEWarn = maxNFEWarn;
        info->NFE = nfe;
    }
    return integral+correction;
}

}
#line 5 "_tesseroid_MSI.h"
#line 1 "_tesseroid_surfacekernel.h"

#line 1 "_sphinterp.h"


#line 3 "_sphinterp.h"
#include <algorithm>
#include <cmath>
#include <vector>

namespace sphinterp {

template <typename T> inline T clamp_value(const T& x, const T& lo, const T& hi) {
    return std::max(lo, std::min(x, hi));
}

inline double NormalizeLon180(double lon) {
    while (lon < -180.0)
        lon += 360.0;
    while (lon >= 180.0)
        lon -= 360.0;
    return lon;
}

inline bool InWrappedLonInterval(double lon, double Lon0s, double Lon0e) {
    constexpr double epsLon = 1e-12;

    if ((std::abs(Lon0s + 180.0) <= epsLon && std::abs(Lon0e - 180.0) <= epsLon) ||
        (std::abs(Lon0s - Lon0e) >= 360.0 - epsLon)) {
        return true;
    }

    lon = NormalizeLon180(lon);
    Lon0s = NormalizeLon180(Lon0s);
    Lon0e = NormalizeLon180(Lon0e);

    if (Lon0s <= Lon0e) {
        return (lon >= Lon0s && lon <= Lon0e);
    } else {
        return (lon >= Lon0s || lon <= Lon0e);
    }
}

inline double latitude_fraction(double lat,double first,double step) {
    constexpr double degree=0.017453292519943295769;
    const double half=0.5*step,offset=0.5*(lat-first);
    const double gap=90.0-std::abs(first),sign=first>=0.0 ? -1.0 : 1.0;
    return (std::sin(offset*degree)/std::sin(half*degree))*
           (std::sin((gap+sign*offset)*degree)/std::sin((gap+sign*half)*degree));
}

inline double sample(const std::vector<double>& field,std::size_t index) { return field[index]; }
template<class Field> inline double sample(const Field& field,std::size_t index) { return field(index); }

template <std::size_t R = 14, std::size_t C = 14,class A,class B,class D>
inline void SphBilinearInterp(const double Lons, const double Lone, const double Lats, const double Late,
                              const double dLon, const double dLat, const A& F1,
                              const B& F2, const D& F3,
                              const Tesseroid::FixedMatrix<R, C>& LonQ,
                              const Tesseroid::FixedMatrix<R, C>& LatQ,
                              const double Lon0s, const double Lon0e, const double Lat0s, const double Lat0e,
                              Tesseroid::FixedMatrix<R, C>& O1,
                              Tesseroid::FixedMatrix<R, C>& O2,
                              Tesseroid::FixedMatrix<R, C>& O3) {
    const long long NumLat = static_cast<long long>(std::llround((Late - Lats) / dLat)) + 1;
    const long long NumLon = static_cast<long long>(std::llround((Lone - Lons) / dLon)) + 1;

    O1.fill(0.0);
    O2.fill(0.0);
    O3.fill(0.0);


    for (std::size_t i = 0; i < R; ++i) {
        for (std::size_t j = 0; j < C; ++j) {

            double lon0 = NormalizeLon180(LonQ(i, j));
            const double lat0 = LatQ(i, j);

            if (InWrappedLonInterval(lon0, Lon0s, Lon0e) && lat0 >= Lat0s && lat0 <= Lat0e) {
                O1(i, j) = 0.0;
                O2(i, j) = 0.0;
                O3(i, j) = 0.0;
                continue;
            }

            if (lon0 < Lons || lon0 > Lone || lat0 < Lats || lat0 > Late) {

                const long long k0 =
                    clamp_value(static_cast<long long>(std::llround((lon0 - Lons) / dLon)) + 1, 1LL, NumLon);

                const long long l0 =
                    clamp_value(static_cast<long long>(std::llround((lat0 - Lats) / dLat)) + 1, 1LL, NumLat);

                const long long idx = (k0 - 1) * NumLat + l0 - 1;

                O1(i, j) = sample(F1,idx);
                O2(i, j) = sample(F2,idx);
                O3(i, j) = sample(F3,idx);
                continue;
            }

            const double epsIndex = 1e-12;

            long long l = static_cast<long long>(std::floor((lat0 - Lats) / dLat + epsIndex)) + 1;
            long long k = static_cast<long long>(std::floor((lon0 - Lons) / dLon + epsIndex)) + 1;

            l = clamp_value(l, 1LL, std::max(1LL,NumLat - 1));
            k = clamp_value(k, 1LL, std::max(1LL,NumLon - 1));

            const double lat1 = Lats + (l - 1) * dLat;

            const double lon1 = Lons + (k - 1) * dLon;
            const double tphi=NumLon>1 ? (lon0-lon1)/dLon : 0.0;
            const double tx=NumLat>1 ? latitude_fraction(lat0,lat1,dLat) : 0.0;

            const long long idx00 = (k - 1) * NumLat + l - 1;
            const long long idx10=idx00+(NumLon>1 ? NumLat : 0);
            const long long idx01=idx00+(NumLat>1 ? 1 : 0);
            const long long idx11=idx10+(NumLat>1 ? 1 : 0);
            auto interpOneField = [&](const auto& F) {
                const double bottom=std::fma(tphi,sample(F,idx10)-sample(F,idx00),sample(F,idx00));
                const double top=std::fma(tphi,sample(F,idx11)-sample(F,idx01),sample(F,idx01));
                return std::fma(tx,top-bottom,bottom);
            };

            O1(i, j) = interpOneField(F1);
            O2(i, j) = interpOneField(F2);
            O3(i, j) = interpOneField(F3);
        }
    }
}

}
#line 3 "_tesseroid_surfacekernel.h"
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
#line 6 "_tesseroid_MSI.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <unordered_map>
#include <vector>

#ifdef TLI_ENABLE_MPI
#line 1 "_mpi_progress.h"


#line 1 "cluster_progress.h"


#include <mpi.h>
#include <chrono>
#include <csignal>
#include <cstdio>
#include <cstdlib>
#include <dirent.h>
#include <fcntl.h>
#include <fstream>
#include <string>
#include <sys/mman.h>
#include <sys/prctl.h>
#include <sys/wait.h>
#include <unistd.h>

namespace cluster {
struct alignas(64) Slot {
    int points, scanned, columns, phase;
};

Slot* slot = nullptr;

#ifdef TLI_ENABLE_MPI
inline void scan() {
    static int completed = 0;
    if (slot) __atomic_store_n(&slot->scanned, ++completed, __ATOMIC_RELAXED);
}
#endif

inline void update(int completed) {
    if (slot) __atomic_store_n(&slot->points, completed, __ATOMIC_RELAXED);
}

inline int finalize() {
    if (slot) __atomic_store_n(&slot->phase, 1, __ATOMIC_RELEASE);
    const int rc = MPI_Finalize();
    if (slot) __atomic_store_n(&slot->phase, 2, __ATOMIC_RELEASE);
    return rc;
}

[[noreturn]] void sample(const Slot* slots, int count, int node) {
    // Drop inherited Slurm and PMI descriptors before the parent enters MPI.
    DIR* dir = opendir("/proc/self/fd");
    if (!dir) _exit(1);
    while (dirent* ent = readdir(dir)) {
        const int fd = std::atoi(ent->d_name);
        if (fd != dirfd(dir)) close(fd);
    }
    closedir(dir);
    const std::string file = "node." + std::to_string(node), tmp = "." + file;
    int previous = -1, in = -1, out = -1;
    for (int tick = 0;; ++tick) {
        int points = 0, scanned = 0, columns = 0, entered = 0, returned = 0;
        for (int i = 0; i < count; ++i) {
            const int phase = __atomic_load_n(&slots[i].phase, __ATOMIC_ACQUIRE);
            entered += phase >= 1;
            returned += phase == 2;
            points += __atomic_load_n(&slots[i].points, __ATOMIC_RELAXED);
            scanned += __atomic_load_n(&slots[i].scanned, __ATOMIC_RELAXED);
            columns += __atomic_load_n(&slots[i].columns, __ATOMIC_RELAXED);
        }
        if (entered != in || returned != out || tick % 20 == 0 || (points != previous && tick % 5 == 0)) {
            std::ofstream stream(tmp);
            stream << points << ' ' << scanned << ' ' << columns << ' ' << entered << ' ' << returned << '\n';
            stream.close();
            if (stream && !std::rename(tmp.c_str(), file.c_str())) {
                if (returned == count) _exit(0);
                previous = points;
                in = entered;
                out = returned;
            }
        }
        usleep(100000);
    }
}

class Session {
    pid_t child = -1;
    std::string path;
public:
    Session() {
        const char* key = std::getenv("TLI_PROGRESS_KEY");
        const char* local = std::getenv("SLURM_LOCALID");
        const char* task = std::getenv("SLURM_PROCID");
        const char* size = std::getenv("TLI_PPN");
        if (!key || !local || !task || !size) return;
        const int id = std::atoi(local), count = std::atoi(size);
        if (id < 0 || id >= count) return;
        const std::string name = "/tli." + std::to_string(getuid()) + "." + key;
        path = "/dev/shm" + name;
        const int flags = O_CREAT | O_RDWR | O_NOFOLLOW;
        int fd = open(path.c_str(), flags, 0600);
        if (fd < 0) {
            path = "/tmp" + name;
            fd = open(path.c_str(), flags, 0600);
        }
        if (fd < 0) return;
        const size_t bytes = count * sizeof(Slot);
        void* mem = posix_fallocate(fd, 0, bytes) ? MAP_FAILED :
                    mmap(nullptr, bytes, PROT_READ | PROT_WRITE, MAP_SHARED, fd, 0);
        close(fd);
        if (mem == MAP_FAILED) return;
        Slot* slots = static_cast<Slot*>(mem);
        slot = slots + id;
        if (id) {
            path.clear();
            return;
        }
        const pid_t parent = getpid();
        child = fork();
        if (child == 0) {
            if (prctl(PR_SET_PDEATHSIG, SIGKILL) || getppid() != parent) _exit(1);
            sample(slots, count, std::atoi(task) / count);
        }
    }

    ~Session() {
        if (slot && !path.empty()) unlink(path.c_str());
        if (child <= 0) return;
        for (int i = 0; i < 20; ++i) {
            if (waitpid(child, nullptr, WNOHANG) != 0) return;
            usleep(100000);
        }
        kill(child, SIGKILL);
    }
};

volatile std::sig_atomic_t closing = 0;

int watch(int nodes, int ranks, int total) {
    if (nodes < 1 || ranks < nodes || total < 1) return 2;
    if (prctl(PR_SET_PDEATHSIG, SIGKILL)) return 1;
    std::signal(SIGTERM, [](int) { closing = 1; alarm(3); });
    using namespace std::chrono;
    const auto start = steady_clock::now();
    int last = -1, heartbeat = -10;
    for (;;) {
        const bool closed = closing;
        int points = 0, scanned = 0, columns = 0, entered = 0, returned = 0, seen = 0;
        for (int node = 0; node < nodes; ++node) {
            std::ifstream file("node." + std::to_string(node));
            int p, s, n, a, b;
            if (!(file >> p >> s >> n >> a >> b)) continue;
            if (p < 0 || p > total - points || s < 0 || s > n || b < 0 || b > a || a > ranks / nodes) return 2;
            points += p;
            scanned += s;
            columns += n;
            entered += a;
            returned += b;
            ++seen;
        }
        const int elapsed = int(duration_cast<seconds>(steady_clock::now() - start).count());
        const int percent = int(100LL * points / total);
        while (last < percent) {
            std::printf("[global] %3d%% threshold | snapshot %d/%d points | %d/%d nodes | %d s\n",
                        ++last, points, total, seen, nodes, elapsed);
            heartbeat = elapsed;
        }
        if (elapsed - heartbeat >= 10 || returned == ranks || closed) {
            std::printf("[monitor] %d/%d points | %d/%d nodes | ", points, total, seen, nodes);
            if (columns) std::printf("source scan %.2f%% | ", 100. * scanned / columns);
            std::printf("Finalize in/out %d/%d | %d s\n", entered, returned, elapsed);
            heartbeat = elapsed;
        }
        std::fflush(stdout);
        if (returned == ranks || closed) return seen == nodes && points == total && returned == ranks ? 0 : 1;
        usleep(500000);
    }
}
}

#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace Tesseroid {
namespace mpi {

inline void stage(int rank, const char* message) {
    if (rank == 0) {
        std::printf("[MPI] %s\n", message);
        std::fflush(stdout);
    }
}

[[noreturn]] inline void fail(const char* operation, const char* detail, int exit_code = 1) {
    int rank = 0;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    std::fprintf(stderr, "[MPI error] rank %d | %s | %s\n", rank, operation, detail);
    std::fflush(stderr);
    MPI_Abort(MPI_COMM_WORLD, exit_code);
    std::abort();
}

inline void check(int status, const char* operation) {
    if (status == MPI_SUCCESS)
        return;
    char message[MPI_MAX_ERROR_STRING]{};
    int length = 0;
    MPI_Error_string(status, message, &length);
    fail(operation, message);
}

inline void broadcast(void* buffer, int count, MPI_Datatype type, const char* operation) {
    check(MPI_Bcast(buffer, count, type, 0, MPI_COMM_WORLD), operation);
}

inline void gather(const void* local, int count, MPI_Datatype type, void* output,
                   const int* counts, const int* offsets, const char* operation,
                   int part = 1, int parts = 1) {
    int rank = 0;
    check(MPI_Comm_rank(MPI_COMM_WORLD, &rank), operation);
    if (rank == 0) {
        std::printf("[MPI] %s %d/%d | entering MPI_Barrier\n", operation, part, parts);
        std::fflush(stdout);
    }
    check(MPI_Barrier(MPI_COMM_WORLD), "align result gather");
    if (rank == 0) {
        std::printf("[MPI] %s %d/%d | entering MPI_Gatherv\n", operation, part, parts);
        std::fflush(stdout);
    }
    const double empty = 0.0;
    check(MPI_Gatherv(count == 0 ? &empty : local, count, type, output, counts,
                      offsets, type, 0, MPI_COMM_WORLD), operation);
}

inline double maximum_elapsed(double elapsed, int rank, int ranks) {
    stage(rank, "result collection complete | entering timing MPI_Barrier");
    std::vector<double> times(rank == 0 ? ranks : 0);
    check(MPI_Barrier(MPI_COMM_WORLD), "align elapsed time gather");
    stage(rank, "collecting elapsed times | entering MPI_Gather");
    check(MPI_Gather(&elapsed, 1, MPI_DOUBLE, times.data(), 1, MPI_DOUBLE, 0,
                     MPI_COMM_WORLD), "elapsed time gather");
    return rank == 0 ? *std::max_element(times.begin(), times.end()) : 0.0;
}

inline int finalize(int rank) {
    stage(rank, "finalizing MPI");
    if (cluster::finalize() != MPI_SUCCESS) {
        std::fprintf(stderr, "[MPI error] rank %d | MPI_Finalize failed\n", rank);
        return EXIT_FAILURE;
    }
    stage(rank, "rank 0 returned from MPI_Finalize");
    return EXIT_SUCCESS;
}

} // namespace mpi

} // namespace Tesseroid
#line 19 "_tesseroid_MSI.h"
#endif

#if defined(_OPENMP) && !defined(TLI_ENABLE_MPI)
#include <omp.h>
#endif

namespace Tesseroid {

enum TesseroidMSIComponent : std::uint32_t {
    MSI_V = 1u << 0,
    MSI_Vx = 1u << 1,
    MSI_Vy = 1u << 2,
    MSI_Vz = 1u << 3,
    MSI_Vxx = 1u << 4,
    MSI_Vxy = 1u << 5,
    MSI_Vyy = 1u << 6,
    MSI_Vzx = 1u << 7,
    MSI_Vzy = 1u << 8,
    MSI_Vzz = 1u << 9,
    MSI_Vxxx = 1u << 10,
    MSI_Vxxy = 1u << 11,
    MSI_Vxxz = 1u << 12,
    MSI_Vxyz = 1u << 13,
    MSI_Vyyx = 1u << 14,
    MSI_Vyyy = 1u << 15,
    MSI_Vyyz = 1u << 16,
    MSI_Vzzx = 1u << 17,
    MSI_Vzzy = 1u << 18,
    MSI_Vzzz = 1u << 19,
    MSI_All = (1u << 20) - 1u
};

namespace tli_mmsi_detail {

constexpr double degree = PI / 180.0;
using Values = std::array<double, 20>;

template <class T>
inline T clamp_value(T value, T lower, T upper) {
    return value < lower ? lower : (value > upper ? upper : value);
}

inline double smoothstep5(double t) {
    t = clamp_value(t, 0.0, 1.0);
    return t * t * t * (10.0 + t * (-15.0 + 6.0 * t));
}

inline thread_local std::size_t requested_component_context = 20;
inline thread_local std::uint32_t requested_component_mask =
    (1u << 20) - 1u;

class ScopedComponentContext {
  public:
    explicit ScopedComponentContext(
        std::size_t component,
        std::uint32_t component_mask = (1u << 20) - 1u)
        : previous_(requested_component_context),
          previous_mask_(requested_component_mask) {
        requested_component_context = component;
        requested_component_mask = component_mask;
    }
    ~ScopedComponentContext() {
        requested_component_context = previous_;
        requested_component_mask = previous_mask_;
    }

  private:
    std::size_t previous_;
    std::uint32_t previous_mask_;
};

struct Grid {
    double lon_first_deg = 0.0;
    double lon_last_deg = 0.0;
    double lat_first_deg = 0.0;
    double lat_last_deg = 0.0;
    double dlon_deg = 0.0;
    double dlat_deg = 0.0;
    std::size_t nlon = 0;
    std::size_t nlat = 0;
    bool global_lon = false;

    double lon_west_deg() const { return lon_first_deg - 0.5 * dlon_deg; }
    double lon_east_deg() const { return lon_last_deg + 0.5 * dlon_deg; }
    double lat_south_deg() const {
        return std::max(-90.0, lat_first_deg - 0.5 * dlat_deg);
    }
    double lat_north_deg() const {
        return std::min(90.0, lat_last_deg + 0.5 * dlat_deg);
    }
};

inline Grid make_grid(double lons, double lone, double lats, double late,
                      double dlon, double dlat, std::size_t model_size) {
    if (!(dlon > 0.0 && dlat > 0.0 && lone >= lons && late >= lats))
        throw std::invalid_argument("TLI-MMSI requires positive grid spacing and ordered bounds");

    Grid g;
    g.lon_first_deg = lons;
    g.lon_last_deg = lone;
    g.lat_first_deg = lats;
    g.lat_last_deg = late;
    g.dlon_deg = dlon;
    g.dlat_deg = dlat;
    g.nlon = static_cast<std::size_t>(std::llround((lone - lons) / dlon)) + 1;
    g.nlat = static_cast<std::size_t>(std::llround((late - lats) / dlat)) + 1;
    if (g.nlon == 0 || g.nlat == 0 || g.nlon * g.nlat != model_size)
        throw std::invalid_argument("TLI-MMSI grid dimensions do not match source array size");

    const double span = g.lon_east_deg() - g.lon_west_deg();
    g.global_lon = std::abs(span - 360.0) <=
                   128.0 * std::numeric_limits<double>::epsilon() *
                       std::max(360.0, std::abs(span));
    return g;
}

inline std::size_t index(const Grid& g, std::size_t ilon, std::size_t ilat) {
    return ilon * g.nlat + ilat;
}

struct State {
    double r2 = 0.0;
    double r1 = 0.0;
    double rho = 0.0;
};

struct AngularRectangle {
    double lon1 = 0.0;
    double lon2 = 0.0;
    double lat1 = 0.0;
    double lat2 = 0.0;
};

struct RowInterpolation {
    std::size_t i0 = 0;
    std::size_t i1 = 0;
    double t = 0.0;
};

inline RowInterpolation prepare_row_interpolation(const Grid& g,
                                                  double lon_deg) {
    double u = (lon_deg - g.lon_first_deg) / g.dlon_deg;
    if (g.global_lon) {
        u = std::fmod(u, static_cast<double>(g.nlon));
        if (u < 0.0)
            u += static_cast<double>(g.nlon);
        const std::size_t i0 = static_cast<std::size_t>(std::floor(u));
        const std::size_t left = i0 == g.nlon ? 0 : i0;
        return {left, left + 1 == g.nlon ? 0 : left + 1, u - static_cast<double>(i0)};
    }
    if (u <= 0.0)
        return {0, 0, 0.0};
    if (u >= static_cast<double>(g.nlon - 1))
        return {g.nlon - 1, g.nlon - 1, 0.0};
    const std::size_t i0 = static_cast<std::size_t>(std::floor(u));
    return {i0, i0 + 1, u - static_cast<double>(i0)};
}

struct ColumnInterpolation {
    std::size_t j0 = 0;
    std::size_t j1 = 0;
    double t = 0.0;
};

inline ColumnInterpolation prepare_column_interpolation(const Grid& g,
                                                        double lat_deg) {
    double u = (lat_deg - g.lat_first_deg) / g.dlat_deg;
    if (u <= 0.0)
        return {0, 0, 0.0};
    if (u >= static_cast<double>(g.nlat - 1))
        return {g.nlat - 1, g.nlat - 1, 0.0};
    const std::size_t j0 = static_cast<std::size_t>(std::floor(u));
    const double lat0=g.lat_first_deg+static_cast<double>(j0)*g.dlat_deg;
    return {j0,j0+1,sphinterp::latitude_fraction(lat_deg,lat0,g.dlat_deg)};
}

inline double interpolate_prepared(const Grid& g,
                                   const std::vector<double>& field,
                                   const RowInterpolation& interpolation,
                                   std::size_t row) {
    const double a = field[index(g, interpolation.i0, row)];
    if (interpolation.i0 == interpolation.i1) return a;
    const double b = field[index(g, interpolation.i1, row)];
    return std::fma(interpolation.t, b - a, a);
}

inline double interpolate_prepared(const Grid& g,
                                   const std::vector<double>& field,
                                   const ColumnInterpolation& interpolation,
                                   std::size_t column) {
    const double a = field[index(g, column, interpolation.j0)];
    if (interpolation.j0 == interpolation.j1) return a;
    const double b = field[index(g, column, interpolation.j1)];
    return std::fma(interpolation.t, b - a, a);
}

inline State row_state(const Grid& g, const std::vector<double>& r2,
                       const std::vector<double>& r1,
                       const std::vector<double>& rho, std::size_t row,
                       const RowInterpolation& interpolation) {
    return {interpolate_prepared(g, r2, interpolation, row),
            interpolate_prepared(g, r1, interpolation, row),
            interpolate_prepared(g, rho, interpolation, row)};
}

inline State column_state(const Grid& g, const std::vector<double>& r2,
                          const std::vector<double>& r1,
                          const std::vector<double>& rho, std::size_t column,
                          const ColumnInterpolation& interpolation) {
    return {interpolate_prepared(g, r2, interpolation, column),
            interpolate_prepared(g, r1, interpolation, column),
            interpolate_prepared(g, rho, interpolation, column)};
}

inline std::size_t periodic_index(long long index_value,
                                  std::size_t count) {
    const long long n = static_cast<long long>(count);
    const long long wrapped = ((index_value % n) + n) % n;
    return static_cast<std::size_t>(wrapped);
}

inline double interpolate_row_smooth(const Grid& g,
                                     const std::vector<double>& field,
                                     std::size_t row, double lon_deg) {
    const double u = (lon_deg - g.lon_first_deg) / g.dlon_deg;
    const long long knot = static_cast<long long>(std::llround(u));
    const double half_width =
        std::min(0.05 / g.dlon_deg, 0.01);
    const bool valid = g.global_lon
        ? g.nlon >= 3
        : knot > 0 && knot + 1 < static_cast<long long>(g.nlon);
    if (!valid || std::abs(u - static_cast<double>(knot)) > half_width)
        return interpolate_prepared(g, field, prepare_row_interpolation(g, lon_deg), row);

    auto value = [&](long long column) {
        const std::size_t i = g.global_lon
            ? periodic_index(column, g.nlon)
            : static_cast<std::size_t>(column);
        return field[index(g, i, row)];
    };
    const double fm = value(knot - 1);
    const double f0 = value(knot);
    const double fp = value(knot + 1);
    const double offset = u - static_cast<double>(knot);
    const double left = std::fma(offset, f0 - fm, f0);
    const double right = std::fma(offset, fp - f0, f0);
    const double weight = smoothstep5(
        (offset + half_width) / (2.0 * half_width));
    return std::fma(weight, right - left, left);
}

inline double interpolate_point_smooth(const Grid& g,
                                       const std::vector<double>& field,
                                       double lon_deg, double lat_deg) {
    const double u = (lat_deg - g.lat_first_deg) / g.dlat_deg;
    const long long knot = static_cast<long long>(std::llround(u));
    const double half_width =
        std::min(0.05 / g.dlat_deg, 0.01);
    if (knot > 0 && knot + 1 < static_cast<long long>(g.nlat) &&
        std::abs(u - static_cast<double>(knot)) <= half_width) {
        const std::size_t jm = static_cast<std::size_t>(knot - 1);
        const std::size_t j0 = static_cast<std::size_t>(knot);
        const std::size_t jp = static_cast<std::size_t>(knot + 1);
        const double fm = interpolate_row_smooth(g, field, jm, lon_deg);
        const double f0 = interpolate_row_smooth(g, field, j0, lon_deg);
        const double fp = interpolate_row_smooth(g, field, jp, lon_deg);
        const double center=g.lat_first_deg+static_cast<double>(knot)*g.dlat_deg;
        const double left=std::fma(sphinterp::latitude_fraction(lat_deg,center,-g.dlat_deg),fm-f0,f0);
        const double right=std::fma(sphinterp::latitude_fraction(lat_deg,center,g.dlat_deg),fp-f0,f0);
        const double weight = smoothstep5(
            (u - static_cast<double>(knot) + half_width) /
            (2.0 * half_width));
        return std::fma(weight, right - left, left);
    }

    ColumnInterpolation lat = prepare_column_interpolation(g, lat_deg);
    const double south = interpolate_row_smooth(
        g, field, lat.j0, lon_deg);
    const double north = interpolate_row_smooth(
        g, field, lat.j1, lon_deg);
    return std::fma(lat.t, north - south, south);
}

inline State point_state_smooth(const Grid& g,
                                const std::vector<double>& r2,
                                const std::vector<double>& r1,
                                const std::vector<double>& rho,
                                double lon_deg, double lat_deg) {
    return {interpolate_point_smooth(g, r2, lon_deg, lat_deg),
            interpolate_point_smooth(g, r1, lon_deg, lat_deg),
            interpolate_point_smooth(g, rho, lon_deg, lat_deg)};
}


inline bool active(const State& s) {
    return std::isfinite(s.r1) && std::isfinite(s.r2) &&
           std::isfinite(s.rho) && s.r1 > 0.0 && s.r2 > s.r1 &&
           s.rho != 0.0;
}

template<class Prepared>
inline detail::Jet state_boundary_kernel(
    const State& state,const Prepared& prepared,
    const detail::DirectionCosine& cosine) {
    if (!active(state))
        return detail::Jet(0.0);
    Prism prism;
    prism.lat1 = -0.5 * PI;
    prism.lat2 = 0.5 * PI;
    prism.lon1 = -PI;
    prism.lon2 = PI;
    prism.r1 = state.r1;
    prism.r2 = state.r2;
    prism.density = 1.0;
    return (state.r2-state.r1)*detail::w_hat(prism,prepared.r,cosine);
}

template<class Prepared>
inline detail::Jet endpoint_u_difference(
    double positive_radius,double negative_radius,const Prepared& prepared,
    const detail::DirectionCosine& cosine) {
    if(positive_radius==negative_radius)
        return detail::Jet(0.0);
    const double lo=std::min(positive_radius,negative_radius);
    const double hi=std::max(positive_radius,negative_radius);
    Prism prism;
    prism.lat1=-0.5*PI; prism.lat2=0.5*PI;
    prism.lon1=-PI; prism.lon2=PI;
    prism.r1=lo; prism.r2=hi; prism.density=1.0;
    const detail::Jet difference=
        (hi-lo)*detail::w_hat(prism,prepared.r,cosine);
    return positive_radius>negative_radius?difference:-difference;
}

template<class Prepared>
inline detail::Jet material_jump_kernel(
    const State& positive,const State& negative,const Prepared& prepared,
    const detail::DirectionCosine& cosine) {
    if(!active(positive))
        return active(negative)
            ? -negative.rho*state_boundary_kernel(negative,prepared,cosine)
            : detail::Jet(0.0);
    if(!active(negative))
        return positive.rho*state_boundary_kernel(positive,prepared,cosine);

    const bool same_radii=
        positive.r1==negative.r1&&positive.r2==negative.r2;
    const bool same_density=positive.rho==negative.rho;
    if(same_radii&&same_density)
        return detail::Jet(0.0);
    if(same_radii)
        return (positive.rho-negative.rho)*
               state_boundary_kernel(positive,prepared,cosine);

    const detail::Jet delta_w=
        endpoint_u_difference(positive.r2,negative.r2,prepared,cosine)-
        endpoint_u_difference(positive.r1,negative.r1,prepared,cosine);
    if(same_density)
        return positive.rho*delta_w;

    const detail::Jet wp=state_boundary_kernel(positive,prepared,cosine);
    const detail::Jet wm=state_boundary_kernel(negative,prepared,cosine);
    const double rho_bar=0.5*(positive.rho+negative.rho);
    const double delta_rho=positive.rho-negative.rho;
    return rho_bar*delta_w+delta_rho*0.5*(wp+wm);
}

struct PreparedVectorGridLine {
    EdgeKind kind = EdgeKind::Latitude;
    double fixed = 0.0;
    detail::Jet r{};
    detail::LocalFrame frame{};
};

inline PreparedVectorGridLine prepare_vector_grid_line(
    EdgeKind kind, double fixed, const Point& point) {
    const detail::ScopedJetContext context(requested_component_context);
    const detail::Jet radius=detail::observation_radius_jet(point.r);
    return {kind,fixed,radius,detail::local_frame(point,radius)};
}

inline Values prepared_jump_vector(const PreparedVectorGridLine& prepared,
                                   const State& positive,
                                   const State& negative,
                                   double parameter) {
    const detail::ScopedJetContext context(requested_component_context);
    const bool latitude=prepared.kind==EdgeKind::Latitude;
    const double lat=latitude ? prepared.fixed : parameter;
    const double lon=latitude ? parameter : prepared.fixed;
    const auto& frame=prepared.frame;
    const auto edge=detail::local_edge(frame,lat,lat-frame.lat,lon-frame.lon,prepared.kind);
    const detail::Jet boundary=(latitude ? std::cos(lat) : 1.0)*edge.tangent*
        material_jump_kernel(positive,negative,prepared,edge.angle);
    return detail::derivatives(boundary);
}

inline void accumulate_values(const Values& source, Values& destination) {
    for (std::size_t k = 0; k < destination.size(); ++k)
        destination[k] += source[k];
}

inline Values selected_latitude_aggregate_vector(
    const Grid& g, const std::vector<double>& r2,
    const std::vector<double>& r1, const std::vector<double>& rho,
    const std::vector<PreparedVectorGridLine>& prepared_lines,
    double longitude_rad, const std::vector<std::size_t>& selected) {
    const RowInterpolation interpolation =
        prepare_row_interpolation(g, longitude_rad / degree);
    Values total{}, correction{};
    for (const std::size_t j : selected) {
        const State south =
            j > 0 ? row_state(g, r2, r1, rho, j - 1, interpolation)
                  : State{};
        const State north =
            j < g.nlat ? row_state(g, r2, r1, rho, j, interpolation)
                       : State{};
        const Values value = prepared_jump_vector(
            prepared_lines[j], south, north, longitude_rad);
        for (std::size_t k = 0; k < total.size(); ++k)
            detail::compensated_add(value[k], total[k], correction[k]);
    }
    for (std::size_t k = 0; k < total.size(); ++k)
        total[k] += correction[k];
    return total;
}

inline Values selected_longitude_aggregate_vector(
    const Grid& g, const std::vector<double>& r2,
    const std::vector<double>& r1, const std::vector<double>& rho,
    const std::vector<PreparedVectorGridLine>& prepared_lines,
    double latitude_rad, const std::vector<std::size_t>& selected) {
    const ColumnInterpolation interpolation =
        prepare_column_interpolation(g, latitude_rad / degree);
    Values total{}, correction{};
    for (const std::size_t i : selected) {
        State west{}, east{};
        if (g.global_lon) {
            const std::size_t east_index = i % g.nlon;
            const std::size_t west_index =
                (east_index + g.nlon - 1) % g.nlon;
            west = column_state(g, r2, r1, rho, west_index,
                                interpolation);
            east = column_state(g, r2, r1, rho, east_index,
                                interpolation);
        } else {
            if (i > 0)
                west = column_state(g, r2, r1, rho, i - 1,
                                    interpolation);
            if (i < g.nlon)
                east = column_state(g, r2, r1, rho, i,
                                    interpolation);
        }
        const Values value = prepared_jump_vector(
            prepared_lines[i], west, east, latitude_rad);
        for (std::size_t k = 0; k < total.size(); ++k)
            detail::compensated_add(value[k], total[k], correction[k]);
    }
    for (std::size_t k = 0; k < total.size(); ++k)
        total[k] += correction[k];
    return total;
}

struct SharedPointCache {
    struct RadialCoefficients {
        double value = 0.0;
        double slope = 0.0;
        double inverse_part = 0.0;
    };

    std::vector<PreparedVectorGridLine> latitude_lines;
    std::vector<PreparedVectorGridLine> longitude_lines;
    std::unordered_map<double, Values> latitude_all;
    std::unordered_map<double, Values> longitude_all;
    RadialCoefficients full_radial;
    bool has_full_radial = false;
};

inline std::vector<std::size_t> missing_indices(
    const std::vector<std::size_t>& all,
    const std::vector<std::size_t>& selected) {
    std::vector<std::size_t> missing;
    missing.reserve(all.size() - std::min(all.size(), selected.size()));
    std::size_t j = 0;
    for (const std::size_t value : all) {
        while (j < selected.size() && selected[j] < value)
            ++j;
        if (j == selected.size() || selected[j] != value)
            missing.push_back(value);
    }
    return missing;
}

using RadialCoefficients = SharedPointCache::RadialCoefficients;

inline RadialCoefficients radial_layer(double lo,double hi,double r,double weight) {
    const double width=hi-lo;
    if(r<lo) return {weight*width*(hi+lo),0.0,0.0};
    if(r>=hi){
        const double v=(2.0/3.0)*weight*width*(hi*hi+hi*lo+lo*lo)/r;
        return {v,-v,v};
    }
    const double below=(2.0/3.0)*(r-lo)*(r*r+r*lo+lo*lo)/r;
    return {weight*((hi-r)*(hi+r)+below),-weight*below,
            -(2.0/3.0)*weight*lo*lo*(lo/r)};
}

inline Values radial_derivatives(const RadialCoefficients& c,const Point& point) {
    const detail::ScopedJetContext context(requested_component_context);
    const detail::Jet t=(detail::observation_radius_jet(point.r)-point.r)/point.r;
    return detail::derivatives(c.value+t*(c.slope+t*(0.5*c.slope+
        1.5*c.inverse_part-t*c.inverse_part)));
}

inline double latitude_measure(double lo,double hi) {
    return 2.0*std::cos(lo+0.5*(hi-lo))*std::sin(0.5*(hi-lo));
}

template <class Function>
inline Values gauss1_vector(const Function& function, double a, double b) {
    Values value = function(0.5 * (a + b));
    for (double& item : value)
        item *= b - a;
    return value;
}

template <class Function>
inline Values gauss2_vector(const Function& function, double a, double b) {
    constexpr double node = 0.577350269189625764509148780501957;
    const double center = 0.5 * (a + b);
    const double half = 0.5 * (b - a);
    const Values left = function(center - half * node);
    const Values right = function(center + half * node);
    Values value{};
    for (std::size_t k = 0; k < value.size(); ++k)
        value[k] = half * (left[k] + right[k]);
    return value;
}

template <class Function>
inline Values gauss6_vector(const Function& function, double a, double b) {
    static constexpr std::array<double, 3> nodes{
        0.238619186083196908630501721681,
        0.661209386466264513661399595020,
        0.932469514203152027812301554494};
    static constexpr std::array<double, 3> weights{
        0.467913934572691047389870343990,
        0.360761573048138607569833513838,
        0.171324492379170345040296142173};
    const double center = 0.5 * (a + b);
    const double half = 0.5 * (b - a);
    Values sum{};
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        const double offset = half * nodes[i];
        const Values left = function(center - offset);
        const Values right = function(center + offset);
        for (std::size_t k = 0; k < sum.size(); ++k)
            sum[k] += weights[i] * (left[k] + right[k]);
    }
    for (double& value : sum)
        value *= half;
    return sum;
}

template <class Function>
inline Values gauss10_vector(const Function& function, double a, double b) {
    static constexpr std::array<double, 5> nodes{
        0.148874338981631210884826001130,
        0.433395394129247190799265943166,
        0.679409568299024406234327365115,
        0.865063366688984510732096688423,
        0.973906528517171720077964012084};
    static constexpr std::array<double, 5> weights{
        0.295524224714752870173892994651,
        0.269266719309996355091226921569,
        0.219086362515982043995534934228,
        0.149451349150580593145776339658,
        0.066671344308688137593568809893};
    const double center = 0.5 * (a + b);
    const double half = 0.5 * (b - a);
    Values sum{};
    for (std::size_t i = 0; i < nodes.size(); ++i) {
        const double offset = half * nodes[i];
        const Values left = function(center - offset);
        const Values right = function(center + offset);
        for (std::size_t k = 0; k < sum.size(); ++k)
            sum[k] += weights[i] * (left[k] + right[k]);
    }
    for (double& value : sum)
        value *= half;
    return sum;
}



template <class Function>
inline Values integrate_vector_line(
    const Function& function, const Edge& edge, const Point& point,
    double interpolation_origin, double interpolation_step) {
    if (!(interpolation_step > 0.0))
        throw std::invalid_argument(
            "TLI-MMSI panel integration requires a positive grid step");

    const double geometric = tli_mmsi_detail::clamp_value(
        detail::geometric_projection(edge, point), edge.a, edge.b);

    std::vector<double> panel{edge.a, geometric, edge.b};
    const long long first = static_cast<long long>(std::ceil(
        (edge.a - interpolation_origin) / interpolation_step));
    const long long last = static_cast<long long>(std::floor(
        (edge.b - interpolation_origin) / interpolation_step));
    for (long long i = first; i <= last; ++i) {
        const double knot = interpolation_origin +
                            static_cast<double>(i) * interpolation_step;
        if (knot > edge.a && knot < edge.b)
            panel.push_back(knot);
    }
    std::sort(panel.begin(), panel.end());
    const double position_tolerance =
        128.0 * std::numeric_limits<double>::epsilon() *
        std::max(1.0, std::abs(edge.b - edge.a));
    panel.erase(std::unique(
        panel.begin(), panel.end(), [&](double a, double b) {
            return std::abs(a - b) <= position_tolerance;
        }), panel.end());

    const bool fine_grid = interpolation_step <= 0.125 * degree;
    constexpr double accurate_window = 5.0 * degree;
    auto projection_at = [&](double coordinate) {
        return std::abs(coordinate - geometric) <= position_tolerance;
    };

    Values total{}, correction{};
    auto accumulate = [&](const Values& value) {
        for (std::size_t k = 0; k < total.size(); ++k)
            detail::compensated_add(value[k], total[k], correction[k]);
    };
    // At high latitudes a nearby meridian can be much closer than one grid step.
    const double separation = edge.kind == EdgeKind::Longitude
        ? detail::angular_separation(point, geometric, edge.fixed)
        : interpolation_step;
    const bool narrow_projection = separation > position_tolerance &&
                                   separation < 0.25 * interpolation_step;
    for (std::size_t i = 1; i < panel.size(); ++i) {
        const double a = panel[i - 1], b = panel[i];
        if (narrow_projection) {
            const double left = std::asinh((a - geometric) / separation);
            const double right = std::asinh((b - geometric) / separation);
            constexpr double transformed_step = 0.75;
            const int pieces = std::max(1, static_cast<int>(std::ceil((right - left) / transformed_step)));
            const double step = (right - left) / pieces;
            auto mapped = [&](double u) {
                Values value = function(std::fma(separation, std::sinh(u), geometric));
                const double jacobian = separation * std::cosh(u);
                for (double& item : value)
                    item *= jacobian;
                return value;
            };
            for (int j = 0; j < pieces; ++j)
                accumulate(gauss10_vector(mapped, left + j * step,
                    j + 1 == pieces ? right : left + (j + 1) * step));
            continue;
        }
        const bool projection_left = projection_at(a);
        const bool projection_right = projection_at(b);
        if (projection_left || projection_right) {
            auto mapped = [&](double s) {
                double coordinate = 0.0, jacobian = 0.0;
                if (projection_left && projection_right) {
                    coordinate = a+(b-a)*std::pow(std::sin(0.5*s),2);
                    jacobian = 0.5 * (b - a) * std::sin(s);
                } else if (projection_left) {
                    coordinate=a+2.0*(b-a)*std::pow(std::sin(0.5*s),2);
                    jacobian = (b - a) * std::sin(s);
                } else {
                    coordinate=b-2.0*(b-a)*std::pow(std::sin(0.5*s),2);
                    jacobian=(b-a)*std::sin(s);
                }
                Values value = function(coordinate);
                for (double& item : value)
                    item *= jacobian;
                return value;
            };
            accumulate(gauss10_vector(
                mapped, 0.0,
                projection_left && projection_right ? PI : 0.5 * PI));
            continue;
        }

        if (!fine_grid) {
            accumulate(gauss10_vector(function, a, b));
            continue;
        }
        double distance = std::abs(0.5 * (a + b) - geometric);
        if (edge.kind == EdgeKind::Latitude)
            distance = std::abs(std::remainder(distance, 2.0 * PI));
        const bool accurate = distance <= accurate_window;
        accumulate(accurate ? gauss2_vector(function, a, b)
                            : gauss1_vector(function, a, b));
    }
    for (std::size_t k = 0; k < total.size(); ++k)
        total[k] += correction[k];
    return total;
}

inline void add_scaled(const Values& source, double scale, Values& sum) {
    for (std::size_t k = 0; k < sum.size(); ++k)
        sum[k] = std::fma(scale, source[k], sum[k]);
}

inline Values explicit_sum_outside_rectangle(
    const Grid& g, const std::vector<double>& r2,
    const std::vector<double>& r1, const std::vector<double>& rho,
    const Point& point, const AngularRectangle& hole) {
    double sum_value = 0.0;
    double sum_slope = 0.0;
    double sum_inverse = 0.0;
    const double dlon = g.dlon_deg * degree;
    const double lon_west = g.lon_west_deg() * degree;
    const double lat_south = g.lat_south_deg() * degree;
#if defined(_OPENMP) && !defined(TLI_ENABLE_MPI)
#pragma omp parallel for reduction(+ : sum_value, sum_slope, sum_inverse) schedule(static) if(!omp_in_parallel())
#endif
    for (long long jj = 0; jj < static_cast<long long>(g.nlat); ++jj) {
        const std::size_t j = static_cast<std::size_t>(jj);
        const double lat1 = std::max(-0.5 * PI,
            lat_south + static_cast<double>(j) * g.dlat_deg * degree);
        const double lat2 = std::min(0.5 * PI,
            lat_south + static_cast<double>(j + 1) * g.dlat_deg * degree);
        for (std::size_t i = 0; i < g.nlon; ++i) {
            const std::size_t p = index(g, i, j);
            const State state{r2[p], r1[p], rho[p]};
            if (!active(state))
                continue;
            const double lon1 = lon_west + static_cast<double>(i) * dlon;
            const double lon2 = lon1 + dlon;
            const double overlap_lon = std::max(
                0.0, std::min(lon2, hole.lon2) - std::max(lon1, hole.lon1));
            const double overlap_lat1 = std::max(lat1, hole.lat1);
            const double overlap_lat2 = std::min(lat2, hole.lat2);
            const double full_lat=latitude_measure(lat1,lat2);
            double area=dlon*full_lat;
            if(overlap_lon>0.0 && overlap_lat2>overlap_lat1){
                const double margin_lon=std::max(0.0,std::min(lon2,hole.lon1)-lon1)
                                      +std::max(0.0,lon2-std::max(lon1,hole.lon2));
                area=margin_lon*full_lat+overlap_lon*(latitude_measure(lat1,overlap_lat1)
                                                    +latitude_measure(overlap_lat2,lat2));
            }
            const auto term=radial_layer(state.r1,state.r2,point.r,area*state.rho);
            sum_value+=term.value; sum_slope+=term.slope; sum_inverse+=term.inverse_part;
        }
    }
    return radial_derivatives({sum_value,sum_slope,sum_inverse},point);
}

inline Values explicit_sum_outside_rectangle_shared(
    const Grid& g, const std::vector<double>& r2,
    const std::vector<double>& r1, const std::vector<double>& rho,
    const Point& point, const AngularRectangle& hole,
    SharedPointCache& cache) {
    const double dlon = g.dlon_deg * degree;
    const double dlat = g.dlat_deg * degree;
    const double lon_west = g.lon_west_deg() * degree;
    const double lat_south = g.lat_south_deg() * degree;
    if (!cache.has_full_radial) {
        const double full_weight_scale = dlon;
        double sum_value = 0.0;
        double sum_slope = 0.0;
        double sum_inverse = 0.0;
#if defined(_OPENMP) && !defined(TLI_ENABLE_MPI)
#pragma omp parallel for reduction(+ : sum_value, sum_slope, sum_inverse) schedule(static) if(!omp_in_parallel())
#endif
        for (long long jj = 0; jj < static_cast<long long>(g.nlat); ++jj) {
            const std::size_t j = static_cast<std::size_t>(jj);
            const double lat1 = std::max(-0.5 * PI,
                lat_south + static_cast<double>(j) * dlat);
            const double lat2 = std::min(0.5 * PI,
                lat_south + static_cast<double>(j + 1) * dlat);
            for (std::size_t i = 0; i < g.nlon; ++i) {
                const std::size_t p = index(g, i, j);
                const State state{r2[p], r1[p], rho[p]};
                if (!active(state))
                    continue;
                const double weight = full_weight_scale *
                    latitude_measure(lat1,lat2) * state.rho;
                const auto term=radial_layer(state.r1,state.r2,point.r,weight);
                sum_value+=term.value; sum_slope+=term.slope; sum_inverse+=term.inverse_part;
            }
        }
        cache.full_radial = {sum_value, sum_slope,
                             sum_inverse};
        cache.has_full_radial = true;
    }

    RadialCoefficients coefficients = cache.full_radial;
    const long long first_lat = std::max<long long>(
        0, static_cast<long long>(std::floor((hole.lat1 - lat_south) / dlat)) - 1);
    const long long last_lat = std::min<long long>(
        static_cast<long long>(g.nlat) - 1,
        static_cast<long long>(std::ceil((hole.lat2 - lat_south) / dlat)) + 1);
    const long long first_lon = std::max<long long>(
        0, static_cast<long long>(std::floor((hole.lon1 - lon_west) / dlon)) - 1);
    const long long last_lon = std::min<long long>(
        static_cast<long long>(g.nlon) - 1,
        static_cast<long long>(std::ceil((hole.lon2 - lon_west) / dlon)) + 1);
    for (long long jj = first_lat; jj <= last_lat; ++jj) {
        const std::size_t j = static_cast<std::size_t>(jj);
        const double lat1 = std::max(-0.5 * PI,
            lat_south + static_cast<double>(j) * dlat);
        const double lat2 = std::min(0.5 * PI,
            lat_south + static_cast<double>(j + 1) * dlat);
        const double overlap_lat1 = std::max(lat1, hole.lat1);
        const double overlap_lat2 = std::min(lat2, hole.lat2);
        if (!(overlap_lat2 > overlap_lat1))
            continue;
        for (long long ii = first_lon; ii <= last_lon; ++ii) {
            const std::size_t i = static_cast<std::size_t>(ii);
            const std::size_t p = index(g, i, j);
            const State state{r2[p], r1[p], rho[p]};
            if (!active(state))
                continue;
            const double lon1 = lon_west + static_cast<double>(i) * dlon;
            const double lon2 = lon1 + dlon;
            const double overlap_lon = std::max(
                0.0, std::min(lon2, hole.lon2) -
                     std::max(lon1, hole.lon1));
            if (!(overlap_lon > 0.0))
                continue;
            const double overlap = overlap_lon *
                latitude_measure(overlap_lat1,overlap_lat2) * state.rho;
            const auto term=radial_layer(state.r1,state.r2,point.r,overlap);
            coefficients.value-=term.value;
            coefficients.slope-=term.slope;
            coefficients.inverse_part-=term.inverse_part;
        }
    }
    return radial_derivatives(coefficients, point);
}

inline bool coordinate_inside(double value, double lower, double upper) {
    const double tolerance = 128.0 * std::numeric_limits<double>::epsilon() *
        std::max({1.0, std::abs(value), std::abs(lower), std::abs(upper)});
    return value >= lower - tolerance && value <= upper + tolerance;
}

inline long long cell_below(double coordinate, double lower, double step,
                            std::size_t count) {
    if (coordinate <= lower)
        return -1;
    double u = (coordinate - lower) / step;
    const double nearest = std::round(u);
    if (std::abs(u - nearest) <=
        128.0 * std::numeric_limits<double>::epsilon() *
            std::max(1.0, std::abs(u)))
        u = nearest;
    return std::min<long long>(static_cast<long long>(count) - 1,
                               static_cast<long long>(std::ceil(u)) - 1);
}

inline long long cell_above(double coordinate, double lower, double step,
                            std::size_t count) {
    const double upper = lower + static_cast<double>(count) * step;
    if (coordinate >= upper)
        return -1;
    double u = (coordinate - lower) / step;
    const double nearest = std::round(u);
    if (std::abs(u - nearest) <=
        128.0 * std::numeric_limits<double>::epsilon() *
            std::max(1.0, std::abs(u)))
        u = nearest;
    return std::max<long long>(0,
        static_cast<long long>(std::floor(u)));
}

template <class Function>
inline void add_gauss6_interval(const Function& function, double a, double b,
                                Values& total) {
    if (b > a)
        add_scaled(gauss6_vector(function, a, b), 1.0, total);
}

template <class Function>
inline void add_composite_gauss6(const Function& function, double a, double b,
                                 double maximum_width, Values& total) {
    if (!(b > a))
        return;
    const std::size_t pieces = std::max<std::size_t>(
        1, static_cast<std::size_t>(std::ceil((b - a) / maximum_width)));
    for (std::size_t i = 0; i < pieces; ++i) {
        const double left = std::fma(
            static_cast<double>(i) / static_cast<double>(pieces), b - a, a);
        const double right = i + 1 == pieces ? b : std::fma(
            static_cast<double>(i + 1) / static_cast<double>(pieces),
            b - a, a);
        add_gauss6_interval(function, left, right, total);
    }
}

template <class Function>
inline void add_accurate_interval(const Function& function, EdgeKind kind,
                                  double fixed, double a, double b,
                                  const Point& point,
                                  double interpolation_origin,
                                  double interpolation_step, Values& total) {
    if (!(b > a))
        return;
    const Edge edge{kind, fixed, a, b, +1};
    add_scaled(integrate_vector_line(function, edge, point,
                                     interpolation_origin,
                                     interpolation_step),
               1.0, total);
}

template <class Function>
inline void add_accuracy_correction(const Function& function, EdgeKind kind,
                                    double fixed, double a, double b,
                                    const Point& point,
                                    double interpolation_origin,
                                    double interpolation_step, double weight,
                                    Values& total) {
    if (!(b > a) || weight == 0.0)
        return;
    const Edge edge{kind, fixed, a, b, +1};
    const Values accurate = integrate_vector_line(
        function, edge, point, interpolation_origin, interpolation_step);
    const Values baseline = gauss6_vector(function, a, b);
    add_scaled(accurate, weight, total);
    add_scaled(baseline, -weight, total);
}

template <class Function>
inline void add_line_outside_hole(
    const Function& function, EdgeKind kind, double fixed,
    double domain_a, double domain_b, double local_a, double local_b,
    double hole_a, double hole_b, const Point& point,
    double interpolation_origin, double interpolation_step,
    double far_maximum_width, Values& total) {
    auto add_piece = [&](double a, double b) {
        if (!(b > a))
            return;
        add_composite_gauss6(function, a, std::min(b, local_a),
                             far_maximum_width, total);
        add_accurate_interval(function, kind, fixed,
                              std::max(a, local_a), std::min(b, local_b),
                              point, interpolation_origin,
                              interpolation_step, total);
        add_composite_gauss6(function, std::max(a, local_b), b,
                             far_maximum_width, total);
    };
    add_piece(domain_a, std::min(domain_b, hole_a));
    add_piece(std::max(domain_a, hole_b), domain_b);
}

inline Values constant_tesseroid_estimate(
    const AngularRectangle& rectangle, const State& state, const Point& point,
    double absolute_tolerance, double relative_tolerance) {
    Values values{};
    if (!active(state) || rectangle.lon2 <= rectangle.lon1 ||
        rectangle.lat2 <= rectangle.lat1)
        return values;
    Prism prism;
    // Rotate the local frame so the source rectangle remains continuous at the seam.
    const double half_width = 0.5 * (rectangle.lon2 - rectangle.lon1);
    const double center = std::remainder(
        0.5 * (rectangle.lon1 + rectangle.lon2) - point.lon, 2.0 * PI);
    prism.lon1 = center - half_width;
    prism.lon2 = center + half_width;
    prism.lat1 = rectangle.lat1;
    prism.lat2 = rectangle.lat2;
    prism.r1 = state.r1;
    prism.r2 = state.r2;
    prism.density = state.rho;
    EstimateOptions options;
    options.gravitational_constant = 1.0;
    constexpr double tolerance_floor = 1.0e-13;
    options.integration.atol = std::max(
        std::max(absolute_tolerance, 0.0), tolerance_floor);
    options.integration.rtol = std::max(
        std::max(relative_tolerance, 0.0), tolerance_floor);
    const Point local{point.lat, 0.0, point.r};
    if (detail::polar_cartesian_applicable(prism, local)) {
        detail::validate_geometry(prism, local);
        const auto polar = detail::polar_cartesian_estimate_all(prism, local, options, requested_component_mask);
        for (std::size_t k = 0; k < values.size(); ++k)
            values[k] = polar[k].value;
        return values;
    }
    for (std::size_t k = 0; k < values.size(); ++k)
        if (requested_component_mask & (1u << k))
            values[k] = estimate(static_cast<Component>(k), prism, local, options);
    return values;
}

inline Values point_estimate_configuration(
    const Grid& g, const std::vector<double>& r2,
    const std::vector<double>& r1, const std::vector<double>& rho,
    double observation_lat_deg, double observation_lon_deg,
    double observation_radius, double absolute_tolerance,
    double relative_tolerance, double hole_lat_center_deg,
    double hole_lon_center_deg, std::size_t component_context,
    std::uint32_t canonical_component_mask,
    SharedPointCache* shared_cache = nullptr) {
    const ScopedComponentContext requested_context(
        component_context, canonical_component_mask);
    const Point point{observation_lat_deg * degree,
                      detail::normalize_longitude(observation_lon_deg *
                                                  degree),
                      observation_radius};
    const double observation_lon_normalized_deg = point.lon / degree;
    const double lon_a = g.lon_west_deg() * degree;
    const double lon_b = g.lon_east_deg() * degree;
    double lon_projection = point.lon;
    while (lon_projection < lon_a)
        lon_projection += 2.0 * PI;
    while (lon_projection > lon_b)
        lon_projection -= 2.0 * PI;
    double hole_lon_projection =
        detail::normalize_longitude(hole_lon_center_deg * degree);
    while (hole_lon_projection < lon_a)
        hole_lon_projection += 2.0 * PI;
    while (hole_lon_projection > lon_b)
        hole_lon_projection -= 2.0 * PI;
    const double lat_a = g.lat_south_deg() * degree;
    const double lat_b = g.lat_north_deg() * degree;
    const double hole_lat_center = hole_lat_center_deg * degree;

    const AngularRectangle hole{
        std::max(lon_a, hole_lon_projection - 0.5 * g.dlon_deg * degree),
        std::min(lon_b, hole_lon_projection + 0.5 * g.dlon_deg * degree),
        std::max(lat_a, hole_lat_center - 0.5 * g.dlat_deg * degree),
        std::min(lat_b, hole_lat_center + 0.5 * g.dlat_deg * degree)};
    const bool fine_grid =
        std::max(g.dlon_deg, g.dlat_deg) < 1.0;
    const double local_lon_half_width = degree;
    const double local_lat_half_width = degree;
    const AngularRectangle local{
        std::max(lon_a, lon_projection - local_lon_half_width),
        std::min(lon_b, lon_projection + local_lon_half_width),
        std::max(lat_a, point.lat - local_lat_half_width),
        std::min(lat_b, point.lat + local_lat_half_width)};

    Values total = shared_cache
        ? explicit_sum_outside_rectangle_shared(
            g, r2, r1, rho, point, hole, *shared_cache)
        : explicit_sum_outside_rectangle(g, r2, r1, rho, point, hole);
    const std::size_t latitude_first =
        g.lat_south_deg() == -90.0 ? 1U : 0U;
    const std::size_t latitude_last =
        g.lat_north_deg() == 90.0 ? g.nlat - 1 : g.nlat;
    std::vector<PreparedVectorGridLine> local_latitude_lines;
    if (shared_cache) {
        if (shared_cache->latitude_lines.empty()) {
            shared_cache->latitude_lines.resize(g.nlat + 1);
            for (std::size_t j = 0; j <= g.nlat; ++j) {
                const double fixed = lat_a + static_cast<double>(j) *
                                               g.dlat_deg * degree;
                shared_cache->latitude_lines[j] =
                    prepare_vector_grid_line(EdgeKind::Latitude, fixed, point);
            }
        }
    } else {
        local_latitude_lines.resize(g.nlat + 1);
        for (std::size_t j = 0; j <= g.nlat; ++j) {
            const double fixed = lat_a + static_cast<double>(j) *
                                           g.dlat_deg * degree;
            local_latitude_lines[j] =
                prepare_vector_grid_line(EdgeKind::Latitude, fixed, point);
        }
    }
    const auto& latitude_lines = shared_cache
        ? shared_cache->latitude_lines : local_latitude_lines;
    std::vector<std::size_t> all_latitude;
    std::vector<std::size_t> far_latitude;
    if (latitude_last >= latitude_first)
        for (std::size_t j = latitude_first; j <= latitude_last; ++j) {
            all_latitude.push_back(j);
            const double fixed = latitude_lines[j].fixed;
            if (!coordinate_inside(fixed, hole.lat1, hole.lat2))
                far_latitude.push_back(j);
        }
    auto latitude_function = [&](const std::vector<std::size_t>& selected) {
        const auto* selected_lines = &selected;
        return [&, selected_lines](double longitude) {
            if (!shared_cache || selected_lines->size() <= 1)
                return selected_latitude_aggregate_vector(
                    g, r2, r1, rho, latitude_lines, longitude,
                    *selected_lines);
            const auto cached = shared_cache->latitude_all.find(longitude);
            Values total{};
            if (cached == shared_cache->latitude_all.end()) {
                total = selected_latitude_aggregate_vector(
                    g, r2, r1, rho, latitude_lines, longitude,
                    all_latitude);
                shared_cache->latitude_all.emplace(longitude, total);
            } else {
                total = cached->second;
            }
            const std::vector<std::size_t> omitted = missing_indices(
                all_latitude, *selected_lines);
            if (!omitted.empty()) {
                const Values removed = selected_latitude_aggregate_vector(
                    g, r2, r1, rho, latitude_lines, longitude, omitted);
                for (std::size_t k = 0; k < total.size(); ++k)
                    total[k] -= removed[k];
            }
            return total;
        };
    };
    const double far_width = fine_grid ? 60.0 * degree : 10.0 * degree;
    const double switching_far_width = fine_grid ? far_width : degree;
    if (!far_latitude.empty()) {
        const auto function = latitude_function(far_latitude);
        add_composite_gauss6(function, lon_a, lon_b,
                             far_width, total);
    }
    for (const std::size_t j : all_latitude) {
        const std::vector<std::size_t> one{j};
        const auto single = latitude_function(one);
        const double fixed = latitude_lines[j].fixed;
        const bool crosses_hole = coordinate_inside(fixed, hole.lat1,
                                                     hole.lat2);
        if (crosses_hole) {
            add_line_outside_hole(
                single, EdgeKind::Latitude, fixed, lon_a, lon_b,
                local.lon1, local.lon2, hole.lon1, hole.lon2, point,
                g.lon_first_deg * degree, g.dlon_deg * degree,
                switching_far_width, total);
        }
        if (!fine_grid && !crosses_hole &&
            std::min(std::abs(fixed - hole.lat1),
                     std::abs(fixed - hole.lat2)) <= g.dlat_deg * degree) {
            Values fine{}, coarse{};
            add_composite_gauss6(single, lon_a, lon_b,
                                 switching_far_width, fine);
            add_composite_gauss6(single, lon_a, lon_b, far_width, coarse);
            accumulate_values(fine, total);
            add_scaled(coarse, -1.0, total);
        }
        if (fine_grid && !crosses_hole) {
            const double distance = std::abs(fixed - point.lat);
            const double transition = g.dlat_deg * degree;
            const double weight = clamp_value(
                (degree + transition - distance) / transition, 0.0, 1.0);
            add_accuracy_correction(
                single, EdgeKind::Latitude, fixed, local.lon1,
                local.lon2, point, g.lon_first_deg * degree,
                g.dlon_deg * degree, weight, total);
        }
    }

    const std::size_t longitude_count =
        g.global_lon ? g.nlon : g.nlon + 1;
    std::vector<PreparedVectorGridLine> local_longitude_lines;
    if (shared_cache) {
        if (shared_cache->longitude_lines.empty()) {
            shared_cache->longitude_lines.resize(longitude_count);
            for (std::size_t i = 0; i < longitude_count; ++i) {
                const double fixed = lon_a + static_cast<double>(i) *
                                               g.dlon_deg * degree;
                shared_cache->longitude_lines[i] =
                    prepare_vector_grid_line(EdgeKind::Longitude, fixed, point);
            }
        }
    } else {
        local_longitude_lines.resize(longitude_count);
        for (std::size_t i = 0; i < longitude_count; ++i) {
            const double fixed = lon_a + static_cast<double>(i) *
                                           g.dlon_deg * degree;
            local_longitude_lines[i] =
                prepare_vector_grid_line(EdgeKind::Longitude, fixed, point);
        }
    }
    const auto& longitude_lines = shared_cache
        ? shared_cache->longitude_lines : local_longitude_lines;
    std::vector<std::size_t> all_longitude(longitude_count);
    std::vector<std::size_t> far_longitude;
    for (std::size_t i = 0; i < longitude_count; ++i) {
        all_longitude[i] = i;
        if (!coordinate_inside(longitude_lines[i].fixed,
                               hole.lon1, hole.lon2))
            far_longitude.push_back(i);
    }
    auto longitude_function = [&](const std::vector<std::size_t>& selected) {
        const auto* selected_lines = &selected;
        return [&, selected_lines](double latitude) {
            if (!shared_cache || selected_lines->size() <= 1)
                return selected_longitude_aggregate_vector(
                    g, r2, r1, rho, longitude_lines, latitude,
                    *selected_lines);
            const auto cached = shared_cache->longitude_all.find(latitude);
            Values total{};
            if (cached == shared_cache->longitude_all.end()) {
                total = selected_longitude_aggregate_vector(
                    g, r2, r1, rho, longitude_lines, latitude,
                    all_longitude);
                shared_cache->longitude_all.emplace(latitude, total);
            } else {
                total = cached->second;
            }
            const std::vector<std::size_t> omitted = missing_indices(
                all_longitude, *selected_lines);
            if (!omitted.empty()) {
                const Values removed = selected_longitude_aggregate_vector(
                    g, r2, r1, rho, longitude_lines, latitude, omitted);
                for (std::size_t k = 0; k < total.size(); ++k)
                    total[k] -= removed[k];
            }
            return total;
        };
    };
    if (!far_longitude.empty()) {
        const auto function = longitude_function(far_longitude);
        add_composite_gauss6(function, lat_a, lat_b,
                             far_width, total);
    }
    for (const std::size_t i : all_longitude) {
        const std::vector<std::size_t> one{i};
        const auto single = longitude_function(one);
        const double fixed = longitude_lines[i].fixed;
        const bool crosses_hole = coordinate_inside(fixed, hole.lon1,
                                                     hole.lon2);
        if (crosses_hole) {
            add_line_outside_hole(
                single, EdgeKind::Longitude, fixed, lat_a, lat_b,
                local.lat1, local.lat2, hole.lat1, hole.lat2, point,
                g.lat_first_deg * degree, g.dlat_deg * degree,
                switching_far_width, total);
        }
        if (!fine_grid && !crosses_hole &&
            std::min(std::abs(fixed - hole.lon1),
                     std::abs(fixed - hole.lon2)) <= g.dlon_deg * degree) {
            Values coarse{};
            add_accurate_interval(
                single, EdgeKind::Longitude, fixed, lat_a, lat_b, point,
                g.lat_first_deg * degree, g.dlat_deg * degree, total);
            add_composite_gauss6(single, lat_a, lat_b, far_width, coarse);
            add_scaled(coarse, -1.0, total);
        }
        if (fine_grid && !crosses_hole) {
            const double distance = g.global_lon
                ? std::abs(std::remainder(fixed - point.lon, 2.0 * PI))
                : std::abs(fixed - point.lon);
            const double transition = g.dlon_deg * degree;
            const double weight = clamp_value(
                (degree + transition - distance) / transition, 0.0, 1.0);
            add_accuracy_correction(
                single, EdgeKind::Longitude, fixed, local.lat1,
                local.lat2, point, g.lat_first_deg * degree,
                g.dlat_deg * degree, weight, total);
        }
    }

    const double lat_step = g.dlat_deg * degree;
    const double lon_step = g.dlon_deg * degree;
    const long long south_row = cell_below(hole.lat1, lat_a, lat_step,
                                           g.nlat);
    const long long north_row = cell_above(hole.lat2, lat_a, lat_step,
                                           g.nlat);
    auto add_hole_latitude_edge = [&](double fixed, long long row,
                                      bool outside_positive) {
        const PreparedVectorGridLine prepared =
            prepare_vector_grid_line(EdgeKind::Latitude, fixed, point);
        const auto function = [&](double longitude) {
            const State outside = row >= 0
                ? row_state(g, r2, r1, rho, static_cast<std::size_t>(row),
                            prepare_row_interpolation(g, longitude / degree))
                : State{};
            return outside_positive
                ? prepared_jump_vector(prepared, outside, State{}, longitude)
                : prepared_jump_vector(prepared, State{}, outside, longitude);
        };
        add_accurate_interval(function, EdgeKind::Latitude, fixed,
                              hole.lon1, hole.lon2, point,
                              g.lon_first_deg * degree, lon_step, total);
    };
    add_hole_latitude_edge(hole.lat1, south_row, true);
    add_hole_latitude_edge(hole.lat2, north_row, false);

    const long long west_column = cell_below(hole.lon1, lon_a, lon_step,
                                             g.nlon);
    const long long east_column = cell_above(hole.lon2, lon_a, lon_step,
                                             g.nlon);
    auto add_hole_longitude_edge = [&](double fixed, long long column,
                                       bool outside_positive) {
        const PreparedVectorGridLine prepared =
            prepare_vector_grid_line(EdgeKind::Longitude, fixed, point);
        const auto function = [&](double latitude) {
            const State outside = column >= 0
                ? column_state(g, r2, r1, rho,
                               static_cast<std::size_t>(column),
                               prepare_column_interpolation(g, latitude / degree))
                : State{};
            return outside_positive
                ? prepared_jump_vector(prepared, outside, State{}, latitude)
                : prepared_jump_vector(prepared, State{}, outside, latitude);
        };
        add_accurate_interval(function, EdgeKind::Longitude, fixed,
                              hole.lat1, hole.lat2, point,
                              g.lat_first_deg * degree, lat_step, total);
    };
    add_hole_longitude_edge(hole.lon1, west_column, true);
    add_hole_longitude_edge(hole.lon2, east_column, false);

    for (double& value : total)
        value *= 0.5;
    const State local_state = point_state_smooth(
        g, r2, r1, rho, observation_lon_normalized_deg,
        observation_lat_deg);
    const Values local_tesseroid = constant_tesseroid_estimate(
        hole, local_state, point, absolute_tolerance, relative_tolerance);
    accumulate_values(local_tesseroid, total);
    return total;
}

struct BlendAxis {
    std::array<double, 2> center{};
    std::array<double, 2> weight{1.0, 0.0};
    std::size_t count = 1;
};

inline BlendAxis blend_axis(double coordinate, double first, double step,
                            std::size_t count, bool periodic) {
    BlendAxis axis;
    axis.center[0] = coordinate;
    if (!(step > 0.0) || count == 0)
        return axis;

    const double u = (coordinate - first) / step;
    const long long nearest = static_cast<long long>(std::llround(u));
    if (!periodic &&
        (nearest < 0 || nearest >= static_cast<long long>(count)))
        return axis;

    const double knot = first + static_cast<double>(nearest) * step;
    const double distance = periodic
        ? std::remainder(coordinate - knot, 360.0)
        : coordinate - knot;
    const double half_width = std::min(0.05, 0.01 * step);
    if (!(half_width > 0.0) || std::abs(distance) > half_width)
        return axis;

    const double w = smoothstep5(
        (distance + half_width) / (2.0 * half_width));
    axis.center = {knot - half_width, knot + half_width};
    axis.weight = {1.0 - w, w};
    axis.count = 2;
    return axis;
}

inline Values point_estimate_tli(
    const Grid& g, const std::vector<double>& r2,
    const std::vector<double>& r1, const std::vector<double>& rho,
    double observation_lat_deg, double observation_lon_deg,
    double observation_radius, double absolute_tolerance,
    double relative_tolerance, std::size_t component_context = 20,
    std::uint32_t canonical_component_mask = (1u << 20) - 1u) {
    const double longitude = g.global_lon
        ? detail::normalize_longitude(observation_lon_deg * degree) / degree
        : observation_lon_deg;
    const BlendAxis longitude_axis = blend_axis(
        longitude, g.lon_first_deg, g.dlon_deg, g.nlon, g.global_lon);
    const BlendAxis latitude_axis = blend_axis(
        observation_lat_deg, g.lat_first_deg, g.dlat_deg, g.nlat, false);

    SharedPointCache shared_cache;
    SharedPointCache* shared_cache_pointer =
        latitude_axis.count * longitude_axis.count > 1
            ? &shared_cache : nullptr;
    Values total{};
    for (std::size_t j = 0; j < latitude_axis.count; ++j)
        for (std::size_t i = 0; i < longitude_axis.count; ++i) {
            const double weight =
                latitude_axis.weight[j] * longitude_axis.weight[i];
            const Values value = point_estimate_configuration(
                g, r2, r1, rho, observation_lat_deg, observation_lon_deg,
                observation_radius, absolute_tolerance, relative_tolerance,
                latitude_axis.center[j], longitude_axis.center[i],
                component_context, canonical_component_mask,
                shared_cache_pointer);
            add_scaled(value, weight, total);
        }
    return total;
}

inline State point_state(const Grid& g, const std::vector<double>& r2,
                         const std::vector<double>& r1,
                         const std::vector<double>& rho,
                         double lon_deg, double lat_deg) {
    const auto longitude = prepare_row_interpolation(g, lon_deg);
    const ColumnInterpolation latitude =
        prepare_column_interpolation(g, lat_deg);
    auto interpolate = [&](const std::vector<double>& field) {
        const double south = interpolate_prepared(g, field, longitude, latitude.j0);
        const double north = interpolate_prepared(g, field, longitude, latitude.j1);
        return std::fma(latitude.t, north - south, south);
    };
    return {interpolate(r2), interpolate(r1), interpolate(rho)};
}

struct HybridNearModel {
    Grid grid;
    std::vector<double> r2;
    std::vector<double> r1;
    std::vector<double> rho;
    AngularRectangle rectangle;
};

inline HybridNearModel make_hybrid_near_model(
    const Grid& source_grid, const std::vector<double>& source_r2,
    const std::vector<double>& source_r1,
    const std::vector<double>& source_rho, double observation_lon_deg,
    double observation_lat_deg) {
    const double lon_half_width_deg =
        std::max(1.0, 0.5 * source_grid.dlon_deg);
    const double lat_half_width_deg =
        std::max(1.0, 0.5 * source_grid.dlat_deg);
    const std::size_t nlon = std::max<std::size_t>(
        1, static_cast<std::size_t>(std::llround(
               2.0 * lon_half_width_deg / source_grid.dlon_deg)));
    // Tile the near rectangle exactly, including fractional rows at the poles.
    const double dlon = 2.0 * lon_half_width_deg / static_cast<double>(nlon);
    const double lon_first = observation_lon_deg - lon_half_width_deg + 0.5 * dlon;
    const double lat_south = std::max(
        -90.0, observation_lat_deg - lat_half_width_deg);
    const double lat_north = std::min(
        90.0, observation_lat_deg + lat_half_width_deg);
    const double lat_span = lat_north - lat_south;
    const std::size_t clipped_nlat = std::max<std::size_t>(
        1, static_cast<std::size_t>(std::llround(
               lat_span / source_grid.dlat_deg)));
    const double dlat = lat_span / static_cast<double>(clipped_nlat);
    const double lat_first = lat_south + 0.5 * dlat;

    HybridNearModel model;
    model.grid.lon_first_deg = lon_first;
    model.grid.lon_last_deg = lon_first +
        static_cast<double>(nlon - 1) * dlon;
    model.grid.lat_first_deg = lat_first;
    model.grid.lat_last_deg = lat_first +
        static_cast<double>(clipped_nlat - 1) * dlat;
    model.grid.dlon_deg = dlon;
    model.grid.dlat_deg = dlat;
    model.grid.nlon = nlon;
    model.grid.nlat = clipped_nlat;
    model.grid.global_lon = false;
    const std::size_t count = nlon * clipped_nlat;
    model.r2.resize(count);
    model.r1.resize(count);
    model.rho.resize(count);
    for (std::size_t i = 0; i < nlon; ++i) {
        const double lon = lon_first +
            static_cast<double>(i) * dlon;
        for (std::size_t j = 0; j < clipped_nlat; ++j) {
            const double lat = lat_first + static_cast<double>(j) * dlat;
            const State state = point_state(
                source_grid, source_r2, source_r1, source_rho, lon, lat);
            const std::size_t p = index(model.grid, i, j);
            model.r2[p] = state.r2;
            model.r1[p] = state.r1;
            model.rho[p] = state.rho;
        }
    }
    model.rectangle = {
        model.grid.lon_west_deg() * degree, model.grid.lon_east_deg() * degree,
        model.grid.lat_south_deg() * degree, model.grid.lat_north_deg() * degree};
    return model;
}

inline Values hybrid_far_area(
    const Grid& g, const std::vector<double>& r2,
    const std::vector<double>& r1, const std::vector<double>& rho,
    const Point& point, const AngularRectangle& near_rectangle,
    double absolute_tolerance, double relative_tolerance,
    std::uint32_t canonical_component_mask) {
    const double observation_lat_deg = point.lat / degree;
    const double observation_lon_deg = point.lon / degree;
    const double west = near_rectangle.lon1 / degree;
    const double east = near_rectangle.lon2 / degree;
    const double south = near_rectangle.lat1 / degree;
    const double north = near_rectangle.lat2 / degree;
    const double domain_west = observation_lon_deg - 180.0;
    const double domain_east = observation_lon_deg + 180.0;
    const std::array<std::array<double, 4>, 4> rectangles{{
        {{-90.0, south, domain_west, domain_east}},
        {{north, 90.0, domain_west, domain_east}},
        {{south, north, domain_west, west}},
        {{south, north, east, domain_east}}}};
    const std::array<double, 4> radial_scale{{
        point.r * point.r, point.r, 1.0, 1.0 / point.r}};
    Values result{};
    for (std::size_t k = 0; k < result.size(); ++k) {
        if ((canonical_component_mask & (1u << k)) == 0)
            continue;
        auto function = [&](const Matrix14& lat, const Matrix14& lon) {
            return surfacekernel_detail::EvaluateSurfaceKernel(
                r2, r1, rho, lat, lon, point.r,
                observation_lat_deg, observation_lon_deg,
                g.lon_first_deg, g.lon_last_deg,
                g.lat_first_deg, g.lat_last_deg,
                g.dlon_deg, g.dlat_deg, west, east, south, north,
                k);
        };
        double value = 0.0,correction=0.0;
        for (const auto& rectangle : rectangles) {
            if (!(rectangle[1] > rectangle[0] &&
                  rectangle[3] > rectangle[2]))
                continue;
            const double piece=integral2t(
                function, rectangle[0], rectangle[1],
                rectangle[2], rectangle[3], absolute_tolerance,
                relative_tolerance, 500);
            detail::compensated_add(piece,value,correction);
        }
        const int order = component_order(static_cast<Component>(k));
        result[k] = (value+correction) * degree * degree * radial_scale[order];
    }
    return result;
}

inline Values point_estimate(
    const Grid& g, const std::vector<double>& r2,
    const std::vector<double>& r1, const std::vector<double>& rho,
    double observation_lat_deg, double observation_lon_deg,
    double observation_radius, double absolute_tolerance,
    double relative_tolerance, std::size_t component_context = 20,
    std::uint32_t canonical_component_mask = (1u << 20) - 1u) {
    const ScopedComponentContext requested_context(
        component_context, canonical_component_mask);
    const double normalized_lon_deg = detail::normalize_longitude(
        observation_lon_deg * degree) / degree;
    const Point point{observation_lat_deg * degree,
                      normalized_lon_deg * degree,
                      observation_radius};
    HybridNearModel near = make_hybrid_near_model(
        g, r2, r1, rho, normalized_lon_deg, observation_lat_deg);
    Values result{};
    auto uniform = [](const std::vector<double>& values) {
        return std::all_of(values.begin() + 1, values.end(),
                           [&](double value) { return value == values.front(); });
    };
    if (uniform(near.r2) && uniform(near.r1) && uniform(near.rho)) {
        const State state{near.r2.front(), near.r1.front(), near.rho.front()};
        result = constant_tesseroid_estimate(
            near.rectangle, state, point,
            absolute_tolerance, relative_tolerance);
    } else {
        result = point_estimate_tli(
            near.grid, near.r2, near.r1, near.rho,
            observation_lat_deg, normalized_lon_deg,
            observation_radius, absolute_tolerance, relative_tolerance,
            component_context, canonical_component_mask);
    }
    const Values far = hybrid_far_area(
        g, r2, r1, rho, point, near.rectangle,
        absolute_tolerance, relative_tolerance,
        canonical_component_mask);
    accumulate_values(far, result);
    return result;
}

}
}

#line 1 "_mmsi_batch.h"

#line 1 "_mmsi_far.h"

#line 1 "_mmsi_field.h"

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
        for (int i = -1; i < nx; i++) {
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
#ifdef TLI_ENABLE_MPI
            cluster::scan();
#endif
        }
    }
};

inline double sin_diff(double y, double b) {
    return 2 * std::cos(.5 * (y + b) * rad) * std::sin(.5 * (y - b) * rad);
}
}
#line 3 "_mmsi_far.h"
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
#line 3 "_mmsi_batch.h"
#line 1 "_mmsi_near.h"


#line 3 "_mmsi_near.h"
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
#line 4 "_mmsi_batch.h"

#ifndef TLI_MMSI_DIGITS
#define TLI_MMSI_DIGITS 10
#endif

namespace mmsi {
constexpr int digits = TLI_MMSI_DIGITS;
static_assert(digits == 8 || digits == 10, "TLI_MMSI_DIGITS must be 8 or 10");

struct Tile {
    int group, start, nx, ny;
};
struct Group {
    int first, last;
    Vec center;
    double span;
    int degree(double distance, int derivatives) const {
        if (!(span >= 0. && span < distance))
            throw std::invalid_argument("Invalid harmonic expansion radius");
        return derivatives + int(std::ceil(14. * std::log(10.) / std::log(1. / max(.0001, span / distance))));
    }
};
struct Layout {
    vector<Group> groups;
    vector<Tile> tiles;
    vector<int> index;
    vector<double> shell_lon, shell_lat;
    int offset(int tile) const { return tile == int(tiles.size()) ? int(index.size()) : tiles[tile].start; }
    template <bool M>
    bool prepare(const double* h, int cols, int rows, const array<const double*, 5>& src, int count,
                 const double* lat, const double* lon, const double* radius) {
        const double step = h[6];
        if (count < 1 || cols < 36 || cols > 7200 || rows != cols / 2 || cols % 2 != 0 ||
            step != 360. / cols || h[7] != step || h[2] != -180. + step / 2 || h[3] != -h[2] || h[4] != -90. + step / 2 || h[5] != -h[4] ||
            (M && step != .25))
            return false;
        bool uniform = !M && step == 1.;
        for (int k = 0; k < cols * rows; k++) {
            if (!(src[0][k] >= src[1][k] && src[1][k] >= R - 110. && src[0][k] <= R - 1. &&
                  (M ? (std::isfinite(src[2][k]) && std::isfinite(src[3][k]) && std::isfinite(src[4][k]))
                     : src[2][k] == 1.)))
                return false;
            uniform = uniform && src[0][k] == src[0][0] && src[1][k] == src[1][0];
        }
        if (uniform && radius[0] != R) {
            double r = radius[0];
            if (r < R - 110. || r > R || r == src[0][0] || r == src[1][0])
                return false;
            // A uniform shell is invariant under a rigid rotation of the local meridian frame.
            shell_lon.resize(count);
            shell_lat.resize(count);
            for (int i = 0; i < count; ++i) {
                if (!(radius[i] == r && abs(lat[i]) <= 90. && abs(lon[i]) <= 180.))
                    return false;
                shell_lon[i] = abs(lon[i]) > 178.5 ? std::remainder(lon[i], 180.) : lon[i];
                shell_lat[i] = abs(lat[i]) > 45. ? std::remainder(lat[i], 90.) : lat[i];
            }
            for (int i = 0; i < count;) {
                int j = i + 1;
                while (j < count && j < i + 3 && shell_lon[j] == shell_lon[i] && shell_lat[j] == shell_lat[i] + (j - i))
                    ++j;
                for (int k = i; k < j; ++k) {
                    tiles.push_back({int(groups.size()), k, 1, 1});
                    index.push_back(k);
                }
                groups.push_back({i, j, r * axes(shell_lon[i], .5 * (shell_lat[i] + shell_lat[j - 1]))[2],
                                  .5 * r * rad * (j - i - 1)});
                i = j;
            }
            return true;
        }
        int ny = 1;
        while (ny < count && lon[ny] == lon[0])
            ++ny;
        int nx = count / ny;
        if (nx * ny != count || nx > 401 || ny > 601)
            return false;
        for (int p = 0; p < count; p++)
            if (!(radius[p] == R && lon[p] >= 130. && lon[p] <= 150. && lat[p] >= 10. && lat[p] <= 40. &&
                  abs(lon[p] - lon[0] - .05 * (p / ny)) < 1.e-10 && abs(lat[p] - lat[0] - .05 * (p % ny)) < 1.e-10))
                return false;
        constexpr int side = M ? 11 : 7, stride = 3 * side;
        index.reserve(count);
        for (int i = 0; i < nx; i += stride)
            for (int j = 0; j < ny; j += stride) {
                int endx = min(nx, i + stride), endy = min(ny, j + stride);
                int first = int(tiles.size());
                for (int x = i; x < endx; x += side)
                    for (int y = j; y < endy; y += side) {
                        Tile t{int(groups.size()), int(index.size()), min(side, endx - x), min(side, endy - y)};
                        tiles.push_back(t);
                        for (int a = x; a < x + t.nx; a++)
                            for (int b = y; b < y + t.ny; b++)
                                index.push_back(a * ny + b);
                    }
                int u = endx - i - 1, v = endy - j - 1;
                groups.push_back({first, int(tiles.size()),
                                  R * axes(lon[i * ny + j] + .025 * u, lat[i * ny + j] + .025 * v)[2],
                                  R * rad * .025 * std::hypot(double(u), double(v))});
            }
        return true;
    }
};

inline double distance_to(Box b, Vec center, double r) {
    return size(r * axes(.5 * (b.w + b.e), .5 * (b.s + b.n))[2] - center);
}
template <bool M, int Select = -1, class Emit>
void solve_group(const Model<M>& model, const Layout& plan, const Group& group, int first, int last,
                 const double* lat, const double* lon, Emit emit) {
    constexpr auto output = columns(M, Select);
    constexpr int guard = Select < 0 ? 10 : output.begin;
    const bool shell = !plan.shell_lat.empty();
    if (shell) {
        lat = plan.shell_lat.data();
        lon = plan.shell_lon.data();
    }
    const double h = model.step;
    const int outer_q = M || h <= .25 ? 3 : h <= .5 ? 4 : 5;
    const int middle_q = M ? 4 : h <= .1 ? 3 : h <= .25 ? 4 : h <= .5 ? 5 : 7;
    const int ring_q = M ? 5 : h <= .1 ? 4 : h <= .25 ? 5 : h <= .5 ? 6 : 8;
    const int inner_q = M ? 6 : h <= .1 ? 5 : h <= .25 ? 7 : h <= .5 ? 10 : 15;
    constexpr int derivatives = Select < 0 ? 3 : M ? 2 : 1;
    using Layer = Expansion<M, (Select >= 0)>;
    Layer outer(group.center, 480., group.degree(2400, derivatives), {outer_q, M || h <= .25 ? 3 : 4});
    Layer middle(group.center, 240., group.degree(700, derivatives), {middle_q, M || h <= .25 ? 4 : 5});
    vector<Cell> close;
    model.panels([&](Cell c) {
        double d = distance_to(c.box, group.center, model.radius);
        if (d >= 2600)
            outer.panel(model, c, c.box);
        else if (d >= 900)
            middle.panel(model, c, c.box);
        else
            close.push_back(c);
    });
    outer.finish();
    middle.finish();
    for (int id = max(group.first, first); id < min(group.last, last); id++) {
        const Tile& t = plan.tiles[id];
        int n = t.nx * t.ny;
        const int* ids = plan.index.data() + t.start;
        Box box{lon[ids[0]] - 1., lon[ids[n - 1]] + 1., lat[ids[0]] - 1., lat[ids[n - 1]] + 1.};
        Vec origin = model.radius * axes(lon[ids[0]] + .025 * (t.nx - 1), lat[ids[0]] + .025 * (t.ny - 1))[2];
        Layer ring(origin, 140., shell ? derivatives : 20, {ring_q, M ? 4 : 6});
        Layer inner(origin, 100., shell ? derivatives : 30, {inner_q, M ? 7 : 9});
        for (auto c : close) {
            if (distance_to(c.box, origin, model.radius) >= 400)
                ring.panel(model, c, c.box);
            else
                difference(c.box, box, [&](Box cut) { inner.panel(model, c, cut); });
        }
        ring.finish();
        inner.finish();
        vector<Fields> far(n), near(n);
        auto local = [&](int i, int level) { return local_field<M, Select>(model, lon[ids[i]], lat[ids[i]], level); };
        for (int i = 0; i < n; i++) {
            double x = lon[ids[i]], y = lat[ids[i]];
            auto f = axes(x, y);
            Vec point = model.radius * f[2];
            Fields distant{};
            outer.add(point, distant);
            middle.add(point, distant);
            ring.add(point, distant);
            inner.add(point, distant);
            auto row = local_frame<M, Select>(distant, f);
            if (!shell)
                far[i] = band<M, Select>(model, box, x, y, M ? 7 : inner_q);
            for (int k = output.begin; k < output.end; k++)
                far[i][k] += row[order[k]];
        }
        if (shell) {
            const double y = lat[ids[0]];
            const Tesseroid::tli_mmsi_detail::ScopedComponentContext context(
                Select < 0 ? 20 : 3, Select < 0 ? Tesseroid::MSI_All : Tesseroid::MSI_Vz);
            const auto v = Tesseroid::tli_mmsi_detail::constant_tesseroid_estimate(
                {-rad, rad, (y - 1.) * rad, (y + 1.) * rad},
                {model.src[0][0], model.src[1][0], model.src[2][0]}, {y * rad, 0., model.radius}, 0., 0.);
            for (int k = output.begin; k < output.end; ++k)
                near[0][k] = v[order[k]];
        } else if (M) {
            for (int i = 0; i < n; i++)
                near[i] = local(i, digits);
        } else if (digits == 8 && t.nx >= 3 && t.ny >= 3) {
            int probe[] = {0, t.nx / 2 * t.ny + t.ny / 2, n - 1};
            Fields change{}, peak{}, high[3];
            for (int j = 0; j < 3; j++) {
                int i = probe[j];
                near[i] = local(i, 8);
                high[j] = local(i, 10);
                for (int k = output.begin; k < output.end; k++) {
                    double a = near[i][k] + far[i][k], b = high[j][k] + far[i][k];
                    peak[k] = max(peak[k], abs(a));
                    change[k] = max(change[k], abs(a - b));
                }
            }
            bool upgrade = false;
            for (int k = output.begin; k < output.end; k++)
                upgrade |= change[k] > 2.e-9 * peak[k];
            for (int i = 0; i < n; i++)
                if (i != probe[0] && i != probe[1] && i != probe[2])
                    near[i] = local(i, upgrade ? 10 : 8);
            if (upgrade)
                for (int j = 0; j < 3; j++)
                    near[probe[j]] = high[j];
        } else {
            Fields scale{}, peak{};
            for (int i = 0; i < n; i++) {
                near[i] = local(i, 10);
                for (int k = guard; k < output.end; k++) {
                    scale[k] = max({scale[k], abs(near[i][k]), abs(far[i][k])});
                    peak[k] = max(peak[k], abs(near[i][k] + far[i][k]));
                }
            }
            bool upgrade = false;
            for (int k = guard; k < output.end; k++)
                upgrade |= scale[k] > 128. * peak[k];
            if (upgrade)
                for (int i = 0; i < n; i++)
                    near[i] = local(i, 12);
        }
        for (int i = 0; i < n; i++) {
            Fields& v = near[i];
            for (int k = output.begin; k < output.end; k++) {
                v[k] += far[i][k];
                if (!std::isfinite(v[k]))
                    throw std::runtime_error("Non-finite MMSI field");
            }
            emit(t.start + i, v);
        }
    }
}
}
#line 1582 "_tesseroid_MSI.h"

namespace Tesseroid {
namespace tli_mmsi_detail {
constexpr auto& canonical_order = mmsi::order;

inline void store(const Values& x, double* V, double* Vx, double* Vy,
                  double* Vz, double* Vxx, double* Vxy, double* Vyy,
                  double* Vzx, double* Vzy, double* Vzz, double* Vxxx,
                  double* Vxxy, double* Vxxz, double* Vxyz, double* Vyyx,
                  double* Vyyy, double* Vyyz, double* Vzzx, double* Vzzy,
                  double* Vzzz, std::uint32_t mask) {
    const std::array<double*, 20> output{
        V, Vx, Vy, Vz, Vxx, Vxy, Vyy, Vzx, Vzy, Vzz,
        Vxxx, Vxxy, Vxxz, Vxyz, Vyyx, Vyyy, Vyyz, Vzzx, Vzzy, Vzzz};
    for (std::size_t i = 0; i < output.size(); ++i) {
        if (output[i])
            *output[i] = (mask & (1u << i)) ? x[canonical_order[i]] : 0.0;
    }
}

inline std::size_t single_component_context(std::uint32_t mask) {
    if (mask == 0 || (mask & (mask - 1U)) != 0)
        return 20;
    std::size_t bit = 0;
    while ((mask & (1U << bit)) == 0)
        ++bit;
    return bit;
}

inline std::uint32_t canonical_component_mask(std::uint32_t public_mask) {
    std::uint32_t result = 0;
    for (std::size_t bit = 0; bit < canonical_order.size(); ++bit)
        if (public_mask & (1u << bit))
            result |= 1u << canonical_order[bit];
    return result;
}

}

inline void Tesseroid_GravityPointEstimate(
    double Lons, double Lone, double Lats, double Late, double dLon,
    double dLat, const std::vector<double>& R2,
    const std::vector<double>& R1, const std::vector<double>& rho, double fai,
    double lamda, double r, double AbsTol, double RelTol, double* V,
    double* Vx, double* Vy, double* Vz, double* Vxx, double* Vxy,
    double* Vyy, double* Vzx, double* Vzy, double* Vzz, double* Vxxx,
    double* Vxxy, double* Vxxz, double* Vxyz, double* Vyyx, double* Vyyy,
    double* Vyyz, double* Vzzx, double* Vzzy, double* Vzzz,
    std::uint32_t componentMask = MSI_All) {
    if (R2.size() != R1.size() || R2.size() != rho.size() || R2.empty())
        throw std::invalid_argument("TLI-MMSI source arrays must be non-empty and equally sized");
    const auto grid =
        tli_mmsi_detail::make_grid(Lons, Lone, Lats, Late, dLon, dLat, R2.size());
    const auto mask = tli_mmsi_detail::canonical_component_mask(componentMask);
    const auto values = tli_mmsi_detail::point_estimate(
        grid, R2, R1, rho, fai, lamda, r, AbsTol, RelTol,
        tli_mmsi_detail::single_component_context(mask), mask);
    tli_mmsi_detail::store(values, V, Vx, Vy, Vz, Vxx, Vxy, Vyy, Vzx,
                           Vzy, Vzz, Vxxx, Vxxy, Vxxz, Vxyz, Vyyx, Vyyy,
                           Vyyz, Vzzx, Vzzy, Vzzz, componentMask);
}

namespace tli_mmsi_detail {
inline void magnetic_point(
    const Grid& grid, const std::vector<double>& R2, const std::vector<double>& R1,
    const std::vector<double>& Mx, const std::vector<double>& My, const std::vector<double>& Mz,
    double fai, double lamda, double r, double AbsTol, double RelTol,
    const std::array<double*, 10>& out, mmsi::Columns columns) {
    if (Mx.size() != My.size() || Mx.size() != Mz.size() ||
        Mx.size() != R1.size() || Mx.size() != R2.size())
        throw std::invalid_argument("TLI-MMSI magnetization arrays must have matching sizes");

    std::array<std::vector<double>, 3> source;
    for (auto& v : source)
        v.resize(R2.size());
    const double co = std::cos(fai * degree);
    const double so = std::sin(fai * degree);
    for (std::size_t i = 0; i < grid.nlon; ++i) {
        const double source_lon = grid.lon_first_deg + i * grid.dlon_deg;
        const double beta = (source_lon - lamda) * degree;
        const double cb = std::cos(beta), sb = std::sin(beta);
        for (std::size_t j = 0; j < grid.nlat; ++j) {
            const std::size_t p = i * grid.nlat + j;
            const double source_lat = (grid.lat_first_deg + j * grid.dlat_deg) * degree;
            const double cs = std::cos(source_lat), ss = std::sin(source_lat);
            source[0][p] = (cb * so * ss + co * cs) * Mx[p] +
                          sb * so * My[p] -
                          (cb * so * cs - co * ss) * Mz[p];
            source[1][p] = -sb * ss * Mx[p] + cb * My[p] + sb * cs * Mz[p];
            source[2][p] = -(cb * co * ss - so * cs) * Mx[p] -
                          sb * co * My[p] +
                          (cb * co * cs + so * ss) * Mz[p];
        }
    }

    for (int axis = 0; axis < 3; ++axis) {
        std::uint32_t mask = 0;
        for (int k = columns.begin; k < columns.end; ++k)
            if (out[k])
                mask |= 1u << mmsi::tensor[k][axis];
        if (!mask)
            return;
        const auto row = (1u << mmsi::tensor[1][axis]) | (1u << mmsi::tensor[2][axis]) |
                         (1u << mmsi::tensor[3][axis]);
        const auto target = mask == row ? detail::jet_hessian_row + axis : single_component_context(mask);
        const Values field = point_estimate(grid, R2, R1, source[axis], fai, lamda, r, AbsTol, RelTol, target, mask);
        for (int k = columns.begin; k < columns.end; ++k)
            if (out[k]) {
                double v = field[mmsi::tensor[k][axis]];
                *out[k] = axis ? *out[k] + v : v;
            }
    }
}

}

inline void Tesseroid_MagneticPointEstimate(
    double Lons, double Lone, double Lats, double Late, double dLon,
    double dLat, const std::vector<double>& R2,
    const std::vector<double>& R1, const std::vector<double>& Mx,
    const std::vector<double>& My, const std::vector<double>& Mz, double fai,
    double lamda, double r, double AbsTol, double RelTol, double* V,
    double* Vx, double* Vy, double* Vz, double* Vxx, double* Vxy,
    double* Vyy, double* Vzx, double* Vzy, double* Vzz) {
    const auto grid = tli_mmsi_detail::make_grid(Lons, Lone, Lats, Late, dLon, dLat, R2.size());
    tli_mmsi_detail::magnetic_point(grid, R2, R1, Mx, My, Mz, fai, lamda, r, AbsTol, RelTol,
        {{V, Vx, Vy, Vz, Vxx, Vxy, Vyy, Vzx, Vzy, Vzz}}, {0, 10});
}

namespace tli_mmsi_detail {
enum class Execution { Serial, Threaded, Distributed };

template <bool M> struct Shell {
    double header[8];
    int nx, ny, count;
    std::array<std::vector<double>, 8> data;
    using Output = std::array<double*, M ? 10 : 20>;

    void solve(Output out, Execution mode, bool subset = false, int axis = 0) {
#if !defined(TLI_ENABLE_MPI) && !defined(_OPENMP)
        (void)mode;
#endif
        if (axis && (!M || !subset || axis < 1 || axis > 3))
            throw std::invalid_argument("Invalid magnetic field component");
        const auto columns = mmsi::columns(M, subset ? (M ? axis : 3) : -1);
        const int begin = columns.begin, end = columns.end;
        int rank = 0, ranks = 1;
#ifdef TLI_ENABLE_MPI
        const bool mpi_job = mode == Execution::Distributed;
        if (mpi_job) {
            MPI_Comm_rank(MPI_COMM_WORLD, &rank);
            MPI_Comm_size(MPI_COMM_WORLD, &ranks);
            mpi::stage(rank, "broadcasting model and observations");
            for (int j = 0; j < 8; j++) {
                if (!M && (j == 3 || j == 4))
                    continue;
                int n = j < 5 ? nx * ny : count;
                if (rank)
                    data[j].resize(n);
                mpi::broadcast(data[j].data(), n, MPI_DOUBLE, "model and observations broadcast");
            }
        }
#endif
        const auto& lon = data[5];
        const auto& lat = data[6];
        const auto& radius = data[7];
        const std::array<const double*, 5> src{
            {data[0].data(), data[1].data(), data[2].data(), data[3].data(), data[4].data()}};
        mmsi::Layout layout;
        const bool batch = layout.prepare<M>(header, nx, ny, src, count, lat.data(), lon.data(), radius.data());
#ifdef TLI_MMSI_REQUIRED
        if (!batch)
            throw std::invalid_argument("Experiment requires a supported continuous MMSI model and observation grid");
#endif
        const int tasks = batch ? int(layout.tiles.size()) : count;
        auto offset = [&](int i) { return batch ? layout.offset(i) : i; };
        auto boundary = [&](int i) { return i * (tasks / ranks) + std::min(i, tasks % ranks); };
        const int first = boundary(rank), last = boundary(rank + 1);
        const int base = offset(first), n = offset(last) - base;
        std::array<std::vector<double>, M ? 10 : 20> local;
        for (int k = begin; k < end; k++)
            local[k].resize(n);
#ifdef TLI_ENABLE_MPI
        if (mpi_job && rank == 0) {
            std::printf("[MMSI] computing %d of %zu components\n", end - begin, out.size());
            if (batch) {
#ifdef TLI_MMSI_SIMD
                const char* kernel = "AVX2/FMA";
#else
                const char* kernel = "scalar";
#endif
                std::printf("[MMSI] continuous model | %s | %.8g deg | %s | %d tiles | %zu groups\n",
                            layout.shell_lat.empty() ? "weighted TLI" : "uniform shell TLI", header[6], kernel,
                            tasks, layout.groups.size());
                if (layout.shell_lat.empty())
                    std::printf("[MMSI] level %d\n", mmsi::digits);
            } else
                std::printf("[MMSI] general three-region integration | abs %.6e rel %.6e\n", header[0], header[1]);
        }
#endif
        auto emit = [&](int j, const Values& v) {
            for (int k = begin; k < end; k++)
                local[k][j - base] = v[k];
#ifdef TLI_ENABLE_MPI
            cluster::update(j - base + 1);
#endif
        };
        if (batch) {
            if (first < last) {
                const mmsi::Model<M> model(src, nx, ny, header[6], radius[0]);
                auto evaluate = mmsi::solve_group<M, -1, decltype(emit)>;
                if (subset) {
                    if constexpr (M) {
                        constexpr decltype(evaluate) magnetic[] = {
                            mmsi::solve_group<M, 0, decltype(emit)>, mmsi::solve_group<M, 1, decltype(emit)>,
                            mmsi::solve_group<M, 2, decltype(emit)>, mmsi::solve_group<M, 3, decltype(emit)>};
                        evaluate = magnetic[axis];
                    } else
                        evaluate = mmsi::solve_group<M, 3, decltype(emit)>;
                }
                const int from = layout.tiles[first].group, to = layout.tiles[last - 1].group;
#ifdef TLI_ENABLE_MPI
                if (cluster::slot) __atomic_store_n(&cluster::slot->columns, (to - from + 1) * (nx + 1), __ATOMIC_RELAXED);
#endif
#if defined(_OPENMP) && !defined(TLI_ENABLE_MPI)
#pragma omp parallel for schedule(dynamic) if (mode == Execution::Threaded && from < to)
#endif
                for (int g = from; g <= to; g++)
                    evaluate(model, layout, layout.groups[g], first, last, lat.data(), lon.data(), emit);
            }
        } else {
            const auto grid =
                make_grid(header[2], header[3], header[4], header[5], header[6], header[7], data[0].size());
#if defined(_OPENMP) && !defined(TLI_ENABLE_MPI)
#pragma omp parallel for schedule(dynamic) if (mode == Execution::Threaded && count > 1)
#endif
            for (int j = first; j < last; j++) {
                Values v{};
                if (M) {
                    magnetic_point(grid, data[0], data[1], data[2], data[3], data[4], lat[j], lon[j], radius[j],
                                   header[0], header[1], {{&v[0], &v[1], &v[2], &v[3], &v[4], &v[5], &v[6],
                                                          &v[7], &v[8], &v[9]}}, columns);
                } else {
                    const Values x = point_estimate(grid, data[0], data[1], data[2], lat[j], lon[j], radius[j],
                                                    header[0], header[1], subset ? 3 : 20, subset ? MSI_Vz : MSI_All);
                    for (int k = begin; k < end; k++)
                        v[k] = x[canonical_order[k]];
                }
                emit(j, v);
            }
        }
#ifdef TLI_ENABLE_MPI
        std::vector<int> counts, displacements;
        if (mpi_job) {
            counts.resize(ranks);
            displacements.resize(ranks);
            for (int p = 0; p < ranks; p++) {
                displacements[p] = offset(boundary(p));
                counts[p] = offset(boundary(p + 1)) - displacements[p];
            }
            mpi::stage(rank, M ? "gathering magnetization results" : "gathering gravity results");
        }
#endif
        for (int k = begin; k < end; k++) {
            double* target = out[k];
            std::vector<double> sorted;
            if (batch && rank == 0) {
                sorted.resize(count);
                target = sorted.data();
            }
#ifdef TLI_ENABLE_MPI
            if (mpi_job)
                mpi::gather(local[k].data(), n, MPI_DOUBLE, target, counts.data(), displacements.data(),
                            M ? "magnetic result gather" : "gravity result gather", k - begin + 1, end - begin);
            else
#endif
                std::copy(local[k].begin(), local[k].end(), target);
            if (batch && rank == 0)
                for (int j = 0; j < count; j++)
                    out[k][layout.index[j]] = sorted[j];
        }
    }

    void from_arrays(const std::array<const double*, 8>& src, Output out, Execution mode) {
        if (count <= 0)
            return;
        if (!(header[6] > 0 && header[7] > 0))
            throw std::invalid_argument("Invalid MMSI spacing");
        long long a = std::llround((header[3] - header[2]) / header[6]) + 1;
        long long b = std::llround((header[5] - header[4]) / header[7]) + 1;
        if (a <= 0 || b <= 0 || a > std::numeric_limits<int>::max() / b)
            throw std::invalid_argument("Invalid MMSI grid");
        nx = int(a);
        ny = int(b);
        int rank = 0;
#ifdef TLI_ENABLE_MPI
        if (mode == Execution::Distributed)
            MPI_Comm_rank(MPI_COMM_WORLD, &rank);
#endif
        if (!rank)
            for (int i = 0; i < 8; i++) {
                if (!M && (i == 3 || i == 4))
                    continue;
                data[i].assign(src[i], src[i] + (i < 5 ? nx * ny : count));
            }
        unsigned mask = 0;
        if (!rank)
            for (std::size_t i = 0; i < out.size(); ++i)
                if (out[i])
                    mask |= 1u << i;
#ifdef TLI_ENABLE_MPI
        if (mode == Execution::Distributed)
            mpi::broadcast(&mask, 1, MPI_UNSIGNED, "requested outputs");
#endif
        if (mask == (1u << out.size()) - 1)
            solve(out, mode);
        else if (mask == MSI_Vz || (M && (mask == MSI_Vx || mask == MSI_Vy)))
            solve(out, mode, true, M ? int(single_component_context(mask)) : 0);
        else if (M && mask == (MSI_Vx | MSI_Vy | MSI_Vz))
            solve(out, mode, true);
        else
            throw std::invalid_argument("Expected the full field, gravity Vz, or magnetic vector or axis");
    }
};
}

inline void MassShellIntegration(const double Lons, const double Lone, const double Lats, const double Late,
                                 const double dLon, const double dLat, const double* R2In, const double* R1In,
                                 const double* rhoIn, const int NumPoint, const double* Latitude,
                                 const double* Longitude, const double* Radius, const double AbsTol,
                                 const double RelTol, double* V, double* Vx, double* Vy, double* Vz, double* Vxx,
                                 double* Vxy, double* Vyy, double* Vzx, double* Vzy, double* Vzz, double* Vxxx,
                                 double* Vxxy, double* Vxxz, double* Vxyz, double* Vyyx, double* Vyyy, double* Vyyz,
                                 double* Vzzx, double* Vzzy, double* Vzzz) {
    tli_mmsi_detail::Shell<false> shell{{AbsTol, RelTol, Lons, Lone, Lats, Late, dLon, dLat}, 0, 0, NumPoint, {}};
    shell.from_arrays(
        {{R2In, R1In, rhoIn, nullptr, nullptr, Longitude, Latitude, Radius}},
        {{V, Vx, Vy, Vz, Vxx, Vxy, Vyy, Vzx, Vzy, Vzz, Vxxx, Vxxy, Vxxz, Vxyz, Vyyx, Vyyy, Vyyz, Vzzx, Vzzy, Vzzz}},
        tli_mmsi_detail::Execution::Serial);
}

inline void MagnetizationShellIntegration(const double Lons, const double Lone, const double Lats, const double Late,
                                          const double dLon, const double dLat, const double* R2In,
                                          const double* R1In, const double* MxIn, const double* MyIn,
                                          const double* MzIn, const int NumPoint, const double* Latitude,
                                          const double* Longitude, const double* Radius, const double AbsTol,
                                          const double RelTol, double* V, double* Vx, double* Vy, double* Vz,
                                          double* Vxx, double* Vxy, double* Vyy, double* Vzx, double* Vzy,
                                          double* Vzz) {
    tli_mmsi_detail::Shell<true> shell{{AbsTol, RelTol, Lons, Lone, Lats, Late, dLon, dLat}, 0, 0, NumPoint, {}};
    shell.from_arrays({{R2In, R1In, MxIn, MyIn, MzIn, Longitude, Latitude, Radius}},
                      {{V, Vx, Vy, Vz, Vxx, Vxy, Vyy, Vzx, Vzy, Vzz}}, tli_mmsi_detail::Execution::Serial);
}

inline void MassShellIntegrationOpenMP(const double Lons, const double Lone, const double Lats, const double Late,
                                       const double dLon, const double dLat, const double* R2In, const double* R1In,
                                       const double* rhoIn, const int NumPoint, const double* Latitude,
                                       const double* Longitude, const double* Radius, const double AbsTol,
                                       const double RelTol, double* V, double* Vx, double* Vy, double* Vz,
                                       double* Vxx, double* Vxy, double* Vyy, double* Vzx, double* Vzy, double* Vzz,
                                       double* Vxxx, double* Vxxy, double* Vxxz, double* Vxyz, double* Vyyx,
                                       double* Vyyy, double* Vyyz, double* Vzzx, double* Vzzy, double* Vzzz) {
    tli_mmsi_detail::Shell<false> shell{{AbsTol, RelTol, Lons, Lone, Lats, Late, dLon, dLat}, 0, 0, NumPoint, {}};
    shell.from_arrays(
        {{R2In, R1In, rhoIn, nullptr, nullptr, Longitude, Latitude, Radius}},
        {{V, Vx, Vy, Vz, Vxx, Vxy, Vyy, Vzx, Vzy, Vzz, Vxxx, Vxxy, Vxxz, Vxyz, Vyyx, Vyyy, Vyyz, Vzzx, Vzzy, Vzzz}},
        tli_mmsi_detail::Execution::Threaded);
}

inline void MagnetizationShellIntegrationOpenMP(const double Lons, const double Lone, const double Lats,
                                                const double Late, const double dLon, const double dLat,
                                                const double* R2In, const double* R1In, const double* MxIn,
                                                const double* MyIn, const double* MzIn, const int NumPoint,
                                                const double* Latitude, const double* Longitude, const double* Radius,
                                                const double AbsTol, const double RelTol, double* V, double* Vx,
                                                double* Vy, double* Vz, double* Vxx, double* Vxy, double* Vyy,
                                                double* Vzx, double* Vzy, double* Vzz) {
    tli_mmsi_detail::Shell<true> shell{{AbsTol, RelTol, Lons, Lone, Lats, Late, dLon, dLat}, 0, 0, NumPoint, {}};
    shell.from_arrays({{R2In, R1In, MxIn, MyIn, MzIn, Longitude, Latitude, Radius}},
                      {{V, Vx, Vy, Vz, Vxx, Vxy, Vyy, Vzx, Vzy, Vzz}}, tli_mmsi_detail::Execution::Threaded);
}

#ifdef TLI_ENABLE_MPI
inline void MassShellIntegrationMPI(const double Lons, const double Lone, const double Lats, const double Late,
                                    const double dLon, const double dLat, const double* R2In, const double* R1In,
                                    const double* rhoIn, const int NumPoint, const double* Latitude,
                                    const double* Longitude, const double* Radius, const double AbsTol,
                                    const double RelTol, double* V, double* Vx, double* Vy, double* Vz, double* Vxx,
                                    double* Vxy, double* Vyy, double* Vzx, double* Vzy, double* Vzz, double* Vxxx,
                                    double* Vxxy, double* Vxxz, double* Vxyz, double* Vyyx, double* Vyyy,
                                    double* Vyyz, double* Vzzx, double* Vzzy, double* Vzzz) {
    tli_mmsi_detail::Shell<false> shell{{AbsTol, RelTol, Lons, Lone, Lats, Late, dLon, dLat}, 0, 0, NumPoint, {}};
    shell.from_arrays(
        {{R2In, R1In, rhoIn, nullptr, nullptr, Longitude, Latitude, Radius}},
        {{V, Vx, Vy, Vz, Vxx, Vxy, Vyy, Vzx, Vzy, Vzz, Vxxx, Vxxy, Vxxz, Vxyz, Vyyx, Vyyy, Vyyz, Vzzx, Vzzy, Vzzz}},
        tli_mmsi_detail::Execution::Distributed);
}

inline void MagnetizationShellIntegrationMPI(const double Lons, const double Lone, const double Lats,
                                             const double Late, const double dLon, const double dLat,
                                             const double* R2In, const double* R1In, const double* MxIn,
                                             const double* MyIn, const double* MzIn, const int NumPoint,
                                             const double* Latitude, const double* Longitude, const double* Radius,
                                             const double AbsTol, const double RelTol, double* V, double* Vx,
                                             double* Vy, double* Vz, double* Vxx, double* Vxy, double* Vyy,
                                             double* Vzx, double* Vzy, double* Vzz) {
    tli_mmsi_detail::Shell<true> shell{{AbsTol, RelTol, Lons, Lone, Lats, Late, dLon, dLat}, 0, 0, NumPoint, {}};
    shell.from_arrays({{R2In, R1In, MxIn, MyIn, MzIn, Longitude, Latitude, Radius}},
                      {{V, Vx, Vy, Vz, Vxx, Vxy, Vyy, Vzx, Vzy, Vzz}}, tli_mmsi_detail::Execution::Distributed);
}

#endif
}
#ifdef TLI_ENABLE_MPI
#line 1 "_mmsi_driver.h"


#line 3 "_mmsi_driver.h"
#include <chrono>
#include <fstream>
#include <string>

namespace Tesseroid {
inline int magnetic_axis(const std::string& mode) {
    return mode == "vector" ? 0 : mode == "vx" ? 1 : mode == "vy" ? 2 : mode == "vz" ? 3 : -1;
}

template <bool M> int run_shell(int argc, char** argv, bool subset) {
    const int axis = M && subset && argc > 1 ? magnetic_axis(argv[1]) : 0;
    if (axis < 0 || (M && subset && argc > 2))
        return 2;
    const auto selected = mmsi::columns(M, subset ? (M ? axis : 3) : -1);
    if (MPI_Init(&argc, &argv) != MPI_SUCCESS)
        return EXIT_FAILURE;
    mpi::check(MPI_Comm_set_errhandler(MPI_COMM_WORLD, MPI_ERRORS_RETURN), "MPI error handler");
    int rank = 0, ranks = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);
    const char* input = M ? "MSIM.ForPar" : "MSIG.ForPar";
    const char* output = M ? "ResultM.dat" : "ResultG.dat";
    const char* magnetic[] = {"Work2 TLI-MMSI magnetic vector", "Work2 TLI-MMSI magnetic Vx",
                              "Work2 TLI-MMSI magnetic Vy", "Work2 TLI-MMSI magnetic Vz"};
    const char* task = M ? (subset ? magnetic[axis] : "Work1 TLI-MMSI magnetization")
                         : (subset ? "Work2 TLI-MMSI gravity Vz" : "Work1 TLI-MMSI gravity");
    try {
        tli_mmsi_detail::Shell<M> shell{};
        auto& h = shell.header;
        auto& a = shell.data;
        auto& n = shell.count;
        auto& nx = shell.nx;
        auto& ny = shell.ny;
        typename tli_mmsi_detail::Shell<M>::Output out{};
        std::array<std::vector<double>, M ? 10 : 20> columns;
        mpi::stage(rank, "reading input parameters");
        if (rank == 0) {
            std::ifstream in(input, std::ios::binary);
            if (!in)
                throw std::runtime_error(input);
            auto read = [&](void* target, std::streamsize bytes) {
                if (!in.read(static_cast<char*>(target), bytes))
                    throw std::runtime_error("Truncated MMSI input");
            };
            read(h, sizeof h);
            read(&nx, sizeof nx);
            read(&ny, sizeof ny);
            if (nx <= 0 || ny <= 0 || nx > std::numeric_limits<int>::max() / ny || !(h[6] > 0 && h[7] > 0) ||
                std::round((h[3] - h[2]) / h[6]) != nx - 1 || std::round((h[5] - h[4]) / h[7]) != ny - 1)
                throw std::runtime_error("Invalid source dimensions");
            for (int j = 0; j < (M ? 5 : 3); j++) {
                a[j].resize(nx * ny);
                read(a[j].data(), a[j].size() * sizeof(double));
            }
            read(&n, sizeof n);
            if (n <= 0)
                throw std::runtime_error("Invalid observation count");
            for (int j = 5; j < 8; j++) {
                a[j].resize(n);
                read(a[j].data(), a[j].size() * sizeof(double));
            }
            for (int k = selected.begin; k < selected.end; ++k) {
                columns[k].resize(n);
                out[k] = columns[k].data();
            }
            std::printf("%s | %s -> %s | MPI processes %d\nGrid %d x %d | steps %.9g x %.9g deg | observations %d\n",
                        task, input, output, ranks, nx, ny, h[6], h[7], n);
            std::fflush(stdout);
        }
        mpi::broadcast(h, 8, MPI_DOUBLE, "input parameters");
        for (int* v : {&nx, &ny, &n})
            mpi::broadcast(v, 1, MPI_INT, "input dimensions");
        mpi::check(MPI_Barrier(MPI_COMM_WORLD), "start timing");
        const auto start = std::chrono::steady_clock::now();
        shell.solve(out, tli_mmsi_detail::Execution::Distributed, subset, axis);
        const double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        const double elapsed = mpi::maximum_elapsed(seconds, rank, ranks);
        if (rank == 0) {
            std::printf("%s elapsed time: %.6f seconds\n", task, elapsed);
            mpi::stage(rank, M ? "writing magnetization results" : "writing gravity results");
            std::ofstream file(output, std::ios::binary);
            file.write(reinterpret_cast<const char*>(&n), sizeof n);
            auto write = [&](const double* col) {
                file.write(reinterpret_cast<const char*>(col), sizeof(double) * std::size_t(n));
            };
            for (int j = 5; j < 8; j++)
                write(a[j].data());
            const std::vector<double> missing(subset ? n : 0, std::numeric_limits<double>::quiet_NaN());
            for (auto col : out)
                write(col ? col : missing.data());
            file.close();
            if (!file)
                throw std::runtime_error("Cannot write MMSI output");
        }
    } catch (const std::exception& e) {
        mpi::fail(task, e.what());
    }
    return mpi::finalize(rank);
}
}
#endif

#line 1 "Test2.cpp"
#ifdef TLI_SHELL_SAMPLE
#include <omp.h>

#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int nlon = 360, nlat = 180, grid_count = nlon * nlat;
constexpr int components = 20, columns = 3 + components, meridian = 180;
constexpr double earth = 6371.2, inner = earth - 30.0;
constexpr std::array<double, 3> heights{1.0, -31.0, -15.0};
constexpr std::array<const char*, 3> suffix{"1km", "-31km", "-15km"};
void write_work(const std::filesystem::path& path, const std::vector<double>& values) {
    const auto count = static_cast<std::int32_t>(values.size() / columns);
    std::ofstream stream(path, std::ios::binary);
    stream.exceptions(std::ios::failbit | std::ios::badbit);
    stream.write(reinterpret_cast<const char*>(&count), sizeof(count));
    stream.write(reinterpret_cast<const char*>(values.data()), values.size() * sizeof(double));
    stream.close();
}
}

int wmain(int argc, wchar_t* argv[]) {
    if (argc > 2) {
        std::cerr << "Usage: shell_sample.exe [output-directory]\n";
        return 1;
    }
    try {
        const std::filesystem::path out = argc > 1 ? argv[1] : L"sample";
        std::filesystem::create_directories(out);
        namespace shell = Tesseroid::tli_mmsi_detail;

        std::vector<int> lattice;
        for (int j = 0; j < nlat; ++j)
            lattice.push_back(meridian * nlat + j);
        for (int i = 0; i < nlon; ++i)
            if (i != meridian)
                lattice.push_back(i * nlat + (37 * i) % nlat);
        const int count = static_cast<int>(lattice.size());
        std::vector<double> direct(columns * count);
        std::vector<double> expanded(columns * grid_count);

        shell::Shell<false> model{{0., 0., -179.5, 179.5, -89.5, 89.5, 1., 1.}, nlon, nlat, count, {}};
        model.data[0].assign(grid_count, earth);
        model.data[1].assign(grid_count, inner);
        model.data[2].assign(grid_count, 1.);
        for (int i = 0; i < count; ++i) {
            direct[i] = -179.5 + lattice[i] / nlat;
            direct[count + i] = -89.5 + lattice[i] % nlat;
        }
        model.data[5].assign(direct.begin(), direct.begin() + count);
        model.data[6].assign(direct.begin() + count, direct.begin() + 2 * count);
        shell::Shell<false>::Output output{};
        for (int k = 0; k < components; ++k)
            output[k] = direct.data() + (3 + k) * count;

        omp_set_dynamic(0);
        omp_set_max_active_levels(1);
        omp_set_num_threads(15);
        for (std::size_t test = 0; test < heights.size(); ++test) {
            const auto start = std::chrono::steady_clock::now();
            const double radius = earth + heights[test];
            std::fill_n(direct.data() + 2 * count, count, radius);
            model.data[7].assign(count, radius);
            std::cout << "Test " << test + 6 << ", " << suffix[test] << ", "
                      << count << " direct points, " << omp_get_max_threads()
                      << " OpenMP threads\n" << std::flush;
            model.solve(output, shell::Execution::Threaded);

            for (int i = 0; i < nlon; ++i) {
                const int first = i * nlat;
                std::fill_n(expanded.data() + first, nlat, -179.5 + i);
                for (int col = 1; col < columns; ++col)
                    std::copy_n(direct.data() + col * count, nlat,
                                expanded.data() + col * grid_count + first);
            }
            const std::string tag = suffix[test];
            write_work(out / ("ShellDirect_" + tag + ".dat"), direct);
            write_work(out / ("ResultsPan_10x10Split_" + tag + ".dat"), expanded);
            const double seconds = std::chrono::duration<double>(
                std::chrono::steady_clock::now() - start).count();
            std::cout << "Test " << test + 6 << " completed in " << seconds << " s\n" << std::flush;
        }
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
#else
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
void check_work(std::ifstream& output, std::int32_t points, const char* input) {
    std::int32_t count;
    if (!output.read(reinterpret_cast<char*>(&count), sizeof(count)) || count != points)
        throw std::runtime_error("Unexpected Work observation count");

    std::ifstream model(input, std::ios::binary);
    const std::streamsize bytes = static_cast<std::streamsize>(points) * 8;
    if (!model.seekg(-3 * static_cast<std::streamoff>(bytes), std::ios::end))
        throw std::runtime_error("Cannot read the input observation coordinates");
    std::vector<double> values(points), coordinates(points);
    for (int axis = 0; axis < 3; ++axis) {
        if (!output.read(reinterpret_cast<char*>(values.data()), bytes) ||
            !model.read(reinterpret_cast<char*>(coordinates.data()), bytes) ||
            std::memcmp(values.data(), coordinates.data(), bytes) != 0)
            throw std::runtime_error("Work coordinates do not match the input");
    }
    const int columns = 20;
    for (int column = 0; column < columns; ++column) {
        if (!output.read(reinterpret_cast<char*>(values.data()), bytes))
            throw std::runtime_error("Missing Work component " + std::to_string(column + 1));
        for (double value : values)
            if (!std::isfinite(value))
                throw std::runtime_error("Invalid Work component " + std::to_string(column + 1));
    }
    if (output.peek() != std::char_traits<char>::eof() || output.bad())
        throw std::runtime_error("Unexpected data after the last Work component");
}

double read_time(const char* path) {
    const std::string marker = "elapsed time: ";
    const std::string suffix = " seconds";
    std::ifstream stream(path);
    std::string line;
    double seconds = -1;
    while (std::getline(stream, line)) {
        const auto start = line.find(marker);
        if (start == std::string::npos)
            continue;
        const char* number = line.c_str() + start + marker.size();
        char* end;
        const double value = std::strtod(number, &end);
        if (end == number || suffix != end || !std::isfinite(value) || value < 0 || seconds >= 0)
            throw std::runtime_error("Invalid or repeated program timing");
        seconds = value;
    }
    if (seconds < 0 || stream.bad())
        throw std::runtime_error("Missing program timing");
    return seconds;
}
}

static int validate(char** argv) {
    try {
        const std::uint16_t endian = 1;
        if (*reinterpret_cast<const unsigned char*>(&endian) != 1 || sizeof(double) != 8)
            throw std::runtime_error("Work files require a little-endian host with 64-bit doubles");
        const std::string mode = argv[1];
        if (mode != "all20")
            throw std::runtime_error("Unknown validation mode " + mode);
        const int points = std::stoi(argv[2]);
        if (points <= 0)
            throw std::runtime_error("Invalid expected observation count");
        std::ifstream output(argv[3], std::ios::binary);
        if (!output)
            throw std::runtime_error("Cannot open the result file");
        check_work(output, points, argv[4]);
        std::cout << std::fixed << std::setprecision(6) << read_time(argv[5]) << '\n';
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}

int main(int argc, char** argv) {
    if (argc == 5 && std::string(argv[1]) == "--watch")
        return cluster::watch(std::atoi(argv[2]), std::atoi(argv[3]), std::atoi(argv[4]));
    if (argc == 7 && std::string(argv[1]) == "--validate")
        return validate(argv + 1);
    if (argc != 2 || std::string(argv[1]) != "all20")
        return 2;
    cluster::Session session;
    return Tesseroid::run_shell<false>(argc, argv, false);
}
#endif
