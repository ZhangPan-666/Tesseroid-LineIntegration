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
#line 5 "_TLI_estimate.h"
#line 1 "_TLI_near_field.h"



#line 4 "_TLI_near_field.h"
#line 1 "_TLI_gauss_legendre.h"


#line 1 "_TLI_precision.h"


#include <array>
#include <cmath>
#include <limits>
#include <utility>

#if defined(_MSC_VER)
#pragma float_control(precise, on, push)
#endif

namespace Tesseroid::detail::near_field {

struct Real {
    double hi = 0.0;
    double lo = 0.0;

    constexpr Real() = default;
    constexpr Real(double high, double low = 0.0) : hi(high), lo(low) {}
    explicit constexpr operator double() const { return hi; }
};

inline Real two_sum(double a, double b) {
    const double sum = a + b;
    const double tail = sum - a;
    return {sum, (a - (sum - tail)) + (b - tail)};
}

inline Real operator+(Real a, Real b) {
    const Real high = two_sum(a.hi, b.hi);
    const Real low = two_sum(a.lo, b.lo);
    const Real combined = two_sum(high.hi, high.lo + low.hi);
    return two_sum(combined.hi, combined.lo + low.lo);
}

inline Real operator+(Real a, double b) {
    const Real sum = two_sum(a.hi, b);
    return two_sum(sum.hi, sum.lo + a.lo);
}

inline Real operator+(double a, Real b) { return b + a; }
inline Real operator-(Real a) { return {-a.hi, -a.lo}; }
inline Real operator-(Real a, Real b) { return a + (-b); }
inline Real operator-(Real a, double b) { return a + (-b); }
inline Real operator-(double a, Real b) { return -b + a; }

inline Real operator*(Real a, Real b) {
    const double product = a.hi * b.hi;
    const double error = std::fma(a.hi, b.hi, -product) + a.hi * b.lo + a.lo * b.hi;
    return two_sum(product, error);
}

inline Real operator*(Real a, double b) {
    const double product = a.hi * b;
    if (b == 0.5 || b == 2.0 || b == -1.0) return {product, a.lo * b};
    return two_sum(product, std::fma(a.hi, b, -product) + a.lo * b);
}

inline Real operator*(double a, Real b) { return b * a; }

inline Real operator/(Real a, Real b) {
    const double high = a.hi / b.hi;
    const Real remainder = a - b * high;
    const double low = remainder.hi / b.hi;
    return two_sum(high, low) + (remainder - b * low).hi / b.hi;
}

inline Real& operator+=(Real& a, Real b) { return a = a + b; }

inline bool operator==(Real a, Real b) { return a.hi == b.hi && a.lo == b.lo; }
inline bool operator!=(Real a, Real b) { return !(a == b); }
inline bool operator<(Real a, Real b) {
    return a.hi < b.hi || (a.hi == b.hi && a.lo < b.lo);
}
inline bool operator>(Real a, Real b) { return b < a; }

inline Real abs(Real x) { return x < 0 ? -x : x; }

inline Real scale_by_power_of_two(Real x, int exponent) {
    return {std::ldexp(x.hi, exponent), std::ldexp(x.lo, exponent)};
}

inline Real sqrt(Real x) {
    if (x == 0) return x;
    const double root = std::sqrt(x.hi);
    return two_sum(root, (x - Real(root) * root).hi / (2.0 * root));
}

inline constexpr Real pi{3.1415926535897931, 1.2246467991473532e-16};
inline constexpr Real ln2{0.69314718055994529, 2.3190468138462996e-17};

inline const auto reciprocals = [] {
    std::array<Real, 42> result{};
    for (std::size_t i = 1; i < result.size(); ++i)
        result[i] = Real(1) / static_cast<double>(i);
    return result;
}();

inline const auto inverse_factorials = [] {
    std::array<Real, 30> result{};
    result[0] = 1;
    for (std::size_t i = 1; i < result.size(); ++i)
        result[i] = result[i - 1] * reciprocals[i];
    return result;
}();

inline Real log(Real x) {
    if (!(x > 0)) return std::numeric_limits<double>::quiet_NaN();
    int exponent;
    const double high = std::frexp(x.hi, &exponent);
    Real mantissa{high, std::ldexp(x.lo, -exponent)};
    if (high < 0.70710678118654757) {
        mantissa = 2 * mantissa;
        --exponent;
    }
    const Real ratio = (mantissa - 1) / (mantissa + 1);
    const Real square = ratio * ratio;
    Real series = reciprocals[41];
    for (int i = 39; i >= 1; i -= 2) series = reciprocals[i] + square * series;
    return exponent * ln2 + (2 * ratio) * series;
}

inline std::pair<Real, Real> sincos(Real angle) {
    const int quadrant = static_cast<int>(std::round(angle.hi / (0.5 * pi.hi)));
    const Real x = angle - pi * (0.5 * quadrant);
    const Real minus_square = -x * x;
    const double magnitude = std::abs(x.hi);
    const int terms = magnitude < 0.01 ? 6 : (magnitude < 0.125 ? 9 : 14);
    Real sine = inverse_factorials[2 * terms + 1];
    Real cosine = inverse_factorials[2 * terms];
    for (int i = terms - 1; i >= 0; --i) {
        sine = inverse_factorials[2 * i + 1] + minus_square * sine;
        cosine = inverse_factorials[2 * i] + minus_square * cosine;
    }
    sine = x * sine;
    switch ((quadrant + 4) % 4) {
        case 0: return {sine, cosine};
        case 1: return {cosine, -sine};
        case 2: return {-sine, -cosine};
        default: return {-cosine, sine};
    }
}

inline Real asinh(Real x) {
    const Real a = abs(x);
    if (a < 1e-11) return x - (x * x * x) * reciprocals[6];
    const Real value = a > 1e100 ? log(a) + ln2 : log(a + sqrt(1 + a * a));
    return x < 0 ? -value : value;
}

inline std::pair<Real, Real> sinhcosh(Real x) {
    const int exponent = static_cast<int>(std::round(x.hi / ln2.hi));
    const Real remainder = x - exponent * ln2;
    Real series = inverse_factorials[24];
    for (int i = 23; i >= 1; --i) series = inverse_factorials[i] + remainder * series;
    const Real increment = remainder * series;
    if (exponent == 0) {
        const Real half_ratio = (0.5 * increment) / (1 + increment);
        return {half_ratio * (2 + increment), 1 + half_ratio * increment};
    }
    const Real exp = scale_by_power_of_two(1 + increment, exponent);
    const Real inverse = 1 / exp;
    return {(exp - inverse) * 0.5, (exp + inverse) * 0.5};
}

} // namespace Tesseroid::detail::near_field

#if defined(_MSC_VER)
#pragma float_control(pop)
#endif
#line 4 "_TLI_gauss_legendre.h"

namespace Tesseroid::detail::near_field {

struct GaussNode { Real coordinate, weight; };

// Positive nodes and weights of the symmetric Gauss–Legendre rules.

inline constexpr std::array<GaussNode, 12> gauss24{{
    {{0.06405689286260563, -3.8940572030843924e-18}, {0.12793819534675216, -2.3463464323618126e-18}},
    {{0.1911188674736163, -1.511796925720138e-18}, {0.1258374563468283, -6.378909352776821e-18}},
    {{0.3150426796961634, -2.2454009015222363e-17}, {0.12167047292780339, -2.0081385799594554e-19}},
    {{0.4337935076260451, 1.1230353338563027e-17}, {0.1155056680537256, 2.1552772973718842e-18}},
    {{0.5454214713888396, -2.7041126422104026e-17}, {0.10744427011596563, 4.113417050012542e-19}},
    {{0.6480936519369755, 2.372806271361407e-17}, {0.09761865210411388, 3.8874947738607746e-18}},
    {{0.7401241915785544, 6.326231640742655e-18}, {0.08619016153195327, 1.5740755196972858e-18}},
    {{0.820001985973903, -2.5126255321982337e-17}, {0.0733464814110803, 5.894777856910201e-18}},
    {{0.8864155270044011, -3.7273784348231524e-17}, {0.05929858491543678, -2.5916486103160615e-18}},
    {{0.9382745520027328, -3.9371485806932436e-17}, {0.04427743881741981, -1.5797517950528749e-18}},
    {{0.9747285559713095, 2.4394038263943126e-17}, {0.028531388628933663, -1.892826074174435e-19}},
    {{0.9951872199970213, 4.953319652513121e-17}, {0.0123412297999872, -6.362144969204398e-19}},
}};

inline constexpr std::array<GaussNode, 16> gauss32{{
    {{0.04830766568773832, -1.0823887937355691e-18}, {0.0965400885147278, 2.3921675903415145e-18}},
    {{0.1444719615827965, 5.896477317927168e-18}, {0.09563872007927486, -1.5443765910285133e-18}},
    {{0.23928736225213706, 9.866977009938267e-18}, {0.09384439908080457, -7.428833318947708e-19}},
    {{0.33186860228212767, -1.7322512507942286e-17}, {0.09117387869576389, -6.098630120418987e-18}},
    {{0.42135127613063533, 1.2669012582310482e-17}, {0.08765209300440381, 1.2650405119183659e-19}},
    {{0.5068999089322294, 3.0608658253958064e-17}, {0.08331192422694675, 6.627130604182229e-18}},
    {{0.5877157572407623, 2.4748697774509385e-17}, {0.07819389578707031, -4.604664541142977e-18}},
    {{0.6630442669302152, -3.045078950748031e-17}, {0.0723457941088485, 1.6365503743121054e-18}},
    {{0.7321821187402897, -3.0924248426473855e-17}, {0.06582222277636185, -2.64570078838998e-18}},
    {{0.7944837959679424, 2.1411189707536002e-17}, {0.058684093478535544, 2.948122592678491e-18}},
    {{0.84936761373257, -2.9688180781309036e-19}, {0.050998059262376175, 1.4910740178987887e-18}},
    {{0.8963211557660521, 3.27914172951693e-17}, {0.04283589802222668, -2.367126564958019e-18}},
    {{0.9349060759377397, 2.2400720424980087e-17}, {0.03427386291302143, 1.6493679117042415e-18}},
    {{0.9647622555875064, 4.088711358450183e-17}, {0.02539206530926206, 6.636912225042373e-19}},
    {{0.9856115115452684, -4.629527539902715e-17}, {0.01627439473090567, 2.2978344461868e-19}},
    {{0.9972638618494816, -6.33174860761419e-18}, {0.007018610009470096, 2.3899012840112396e-19}},
}};

inline constexpr std::array<GaussNode, 20> gauss40{{
    {{0.03877241750605082, -8.331790327107182e-19}, {0.0775059479784248, 6.163307001890504e-18}},
    {{0.11608407067525521, -1.9085227190063375e-18}, {0.07703981816424797, -6.765789737079761e-18}},
    {{0.1926975807013711, -7.565744322583385e-18}, {0.07611036190062624, 7.446698738593667e-19}},
    {{0.2681521850072537, -3.859521100609538e-18}, {0.07472316905796826, 3.0582450256952924e-18}},
    {{0.3419940908257585, -1.6941289944747572e-17}, {0.07288658239580406, -2.446638956977294e-18}},
    {{0.413779204371605, 2.095249418877874e-17}, {0.07061164739128678, -6.664683382430129e-19}},
    {{0.4830758016861787, 1.6593811430996348e-17}, {0.0679120458152339, 5.332066509407581e-18}},
    {{0.5494671250951282, 1.8288834773642444e-17}, {0.06480401345660104, -4.21218761298404e-18}},
    {{0.6125538896679802, 4.871507301568712e-17}, {0.06130624249292894, 1.5402315893257328e-18}},
    {{0.6719566846141796, -1.8470757253910518e-17}, {0.05743976909939155, -8.095970282184989e-19}},
    {{0.7273182551899271, 4.611496368849061e-18}, {0.05322784698393682, 1.1774775198347453e-18}},
    {{0.7783056514265194, -3.04284904008729e-17}, {0.04869580763507223, 4.7195493019661935e-19}},
    {{0.8246122308333117, -3.5833443755224796e-17}, {0.04387090818567327, 3.4383018360767714e-18}},
    {{0.8659595032122595, 5.2255223997672983e-17}, {0.038782167974472016, 1.336971743328169e-18}},
    {{0.9020988069688743, -4.8196560282165127e-17}, {0.033460195282547844, 3.028404468340761e-18}},
    {{0.9328128082786765, 1.3747581609970865e-17}, {0.0279370069800234, 1.521338146577001e-18}},
    {{0.9579168192137917, -2.5715324051633767e-17}, {0.02224584919416696, -1.1231731329769518e-18}},
    {{0.9772599499837743, -3.823338471031511e-17}, {0.01642105838190789, -8.100469526806774e-19}},
    {{0.990726238699457, 3.2839887741772983e-17}, {0.010498284531152813, 8.217887162215783e-19}},
    {{0.9982377097105593, -5.0814263371789e-17}, {0.004521277098533191, 3.4220873024376216e-19}},
}};

inline constexpr std::array<GaussNode, 24> gauss48{{
    {{0.03238017096286936, 1.615165171161926e-18}, {0.06473769681268392, 4.989749094578831e-18}},
    {{0.0970046992094627, 1.956238146311195e-18}, {0.06446616443595009, -5.734370004353738e-18}},
    {{0.1612223560688917, 9.054193107272835e-18}, {0.06392423858464819, 1.3110197759349048e-18}},
    {{0.22476379039468905, 1.0924451316434937e-17}, {0.06311419228625402, 5.653692882177054e-18}},
    {{0.28736248735545555, 2.3074443470174402e-17}, {0.062039423159892665, -9.67663927479786e-19}},
    {{0.34875588629216075, -1.6820256051647457e-17}, {0.06070443916589388, -8.390306244028093e-19}},
    {{0.4086864819907167, 8.691937274322318e-18}, {0.059114839698395635, 3.9860307139872193e-19}},
    {{0.4669029047509584, -9.503582851539439e-18}, {0.057277292100403214, 1.7016046635533744e-18}},
    {{0.523160974722233, 3.720824202353758e-17}, {0.055199503699984165, -1.9713169222532382e-18}},
    {{0.5772247260839727, 2.0363105582515247e-17}, {0.05289018948519367, -4.494514590402326e-20}},
    {{0.6288673967765136, 2.540659998695754e-17}, {0.05035903555385447, 2.3467503721654377e-18}},
    {{0.6778723796326639, 1.4586740755241772e-17}, {0.04761665849249048, -3.3347014682055506e-18}},
    {{0.7240341309238146, 2.0778907844904654e-17}, {0.04467456085669428, 3.550990312115456e-19}},
    {{0.7671590325157404, -1.8562158801255765e-17}, {0.04154508294346475, 1.3763003561853365e-18}},
    {{0.8070662040294426, 2.814410562010173e-18}, {0.03824135106583071, -2.438082581706997e-18}},
    {{0.8435882616243935, 4.342980832163702e-17}, {0.03477722256477044, -3.3221280630093793e-18}},
    {{0.8765720202742479, 3.1950874789317805e-17}, {0.03116722783279809, -7.407859786015937e-19}},
    {{0.9058791367155696, 4.002366881667906e-17}, {0.027426509708356948, 4.912999487781932e-19}},
    {{0.9313866907065543, 9.832679206045463e-19}, {0.02357076083932438, -1.318461866029279e-18}},
    {{0.9529877031604309, -4.938686313282237e-17}, {0.01961616045735553, -1.1754149174281186e-18}},
    {{0.9705915925462473, -2.218229932861139e-17}, {0.015579315722943849, 1.5487603835954287e-20}},
    {{0.9841245837228269, 6.593628137227424e-18}, {0.01147723457923454, -4.03895941543336e-19}},
    {{0.9935301722663508, -6.428632460316898e-18}, {0.0073275539012762625, -3.9114090268036732e-19}},
    {{0.9987710072524261, 5.011046051231786e-17}, {0.0031533460523058385, 1.3920372283104607e-19}},
}};

inline constexpr std::array<GaussNode, 32> gauss64{{
    {{0.024350292663424433, -1.206850029193905e-20}, {0.048690957009139724, -3.3045861823486603e-18}},
    {{0.07299312178779904, -2.9163755251720135e-18}, {0.04857546744150343, -1.2772027692889083e-18}},
    {{0.12146281929612056, -3.806342773308752e-18}, {0.048344762234802954, 2.8548755747435952e-18}},
    {{0.16964442042399283, -1.3022265004519112e-17}, {0.04799938859645831, -2.5684179897883368e-18}},
    {{0.21742364374000708, 9.913877236425309e-19}, {0.04754016571483031, 3.211721524733771e-19}},
    {{0.2646871622087674, -7.24726096190134e-18}, {0.04696818281621002, -3.0662855488568862e-18}},
    {{0.31132287199021097, -1.3637275144496682e-17}, {0.046284796581314416, 9.765450821768898e-19}},
    {{0.3572201583376681, -9.586181005018145e-18}, {0.04549162792741814, 2.4386549410643004e-18}},
    {{0.4022701579639916, -2.2142196057621995e-17}, {0.044590558163756566, -3.1632776819606426e-18}},
    {{0.4463660172534641, 1.1180490179329592e-18}, {0.04358372452932345, 2.9517388682857768e-18}},
    {{0.48940314570705296, 1.87437137574244e-18}, {0.04247351512365359, -1.7119817032608608e-18}},
    {{0.5312794640198946, -1.9383099406599826e-17}, {0.04126256324262353, 1.072755834512479e-18}},
    {{0.571895646202634, 3.3873763748962965e-17}, {0.03995374113272034, -1.2236946676200828e-18}},
    {{0.6111553551723933, -2.731415029553182e-17}, {0.038550153178615626, 3.1693825813309044e-18}},
    {{0.6489654712546573, 2.865134601642805e-17}, {0.03705512854024005, -7.789944121910705e-19}},
    {{0.6852363130542333, -2.7750783181844326e-17}, {0.035472213256882386, -2.0460232641837795e-18}},
    {{0.7198818501716109, -5.512318826388863e-17}, {0.033805161837141606, 3.1179609160976343e-18}},
    {{0.7528199072605319, -4.312923567486201e-17}, {0.03205792835485155, 3.2399951713555406e-18}},
    {{0.7839723589433414, 2.232572267877196e-17}, {0.030234657072402478, 9.060264065351795e-19}},
    {{0.8132653151227975, 2.1192375002945733e-17}, {0.028339672614259483, -1.0779702647491349e-19}},
    {{0.8406292962525803, 4.690035887397791e-17}, {0.02637746971505466, 2.1604770495845585e-19}},
    {{0.8659993981540928, 4.98748911183133e-17}, {0.024352702568710874, -5.711969198495574e-19}},
    {{0.8893154459951141, -3.4100892167996796e-17}, {0.022270173808383253, 7.150220241298314e-19}},
    {{0.9105221370785028, -1.878010493675889e-17}, {0.02013482315353021, 3.8338090102282212e-19}},
    {{0.9295691721319396, 6.318145198967042e-18}, {0.017951715775697343, -1.1196958600435003e-19}},
    {{0.9464113748584028, 5.0842503554552515e-17}, {0.015726030476024718, 1.1975822564155514e-18}},
    {{0.9610087996520538, -5.006179455482819e-17}, {0.013463047896718643, -6.191613893099487e-21}},
    {{0.973326827789911, -1.1755069621605588e-17}, {0.011168139460131128, 6.363607058478991e-19}},
    {{0.983336253884626, -2.0119560244423054e-17}, {0.008846759826363947, 7.877738603105086e-19}},
    {{0.9910133714767443, 3.3780733483844094e-17}, {0.006504457968978363, 8.372311876899024e-20}},
    {{0.9963401167719553, -5.150745778159209e-17}, {0.004147033260562468, -2.9007110714432806e-19}},
    {{0.9993050417357722, -3.0962332967075526e-17}, {0.001783280721696433, -7.081806822804027e-20}},
}};

} // namespace Tesseroid::detail::near_field
#line 5 "_TLI_near_field.h"

#line 6 "_TLI_near_field.h"

#include <vector>

namespace Tesseroid::detail::near_field {

using Vector = std::array<Real, 3>;
using Indices = std::vector<std::uint8_t>;

struct Selection {
    unsigned closure = 0;
    Indices active, targets;
    std::vector<JetProduct> square, cube;

    explicit Selection(unsigned mask) {
        for (const auto& t : jet_products)
            if (mask & (1u << t.out)) closure |= 1u << t.left;
        for (std::uint8_t k = 0; k < jet_exponent.size(); ++k) {
            if (mask & (1u << k)) targets.push_back(k);
            if (closure & (1u << k)) active.push_back(k);
        }
        for (const auto& t : jet_products) {
            if (!(closure & (1u << t.out)) || !t.left || !t.right) continue;
            square.push_back(t);
            if (t.left >= 4 && t.right < 4) cube.push_back(t);
        }
    }
};

struct Taylor {
    std::array<Real, 20> coefficient{};

    Taylor() = default;
    explicit Taylor(Real constant) : coefficient{constant} {}

    Taylor difference(const Taylor& other, const Indices& indices) const {
        Taylor result;
        for (const auto k : indices) result.coefficient[k] = coefficient[k] - other.coefficient[k];
        return result;
    }
};

inline Taylor multiply_affine(const Taylor& value, Real constant, const Vector& linear, const Indices& indices) {
    Taylor product;
    for (const auto k : indices) {
        const auto& powers = jet_exponent[k];
        Real term = value.coefficient[k] * constant;
        if (powers.x) term += value.coefficient[ji(powers.x - 1, powers.y, powers.z)] * linear[0];
        if (powers.y) term += value.coefficient[ji(powers.x, powers.y - 1, powers.z)] * linear[1];
        if (powers.z) term += value.coefficient[ji(powers.x, powers.y, powers.z - 1)] * linear[2];
        product.coefficient[k] = term;
    }
    return product;
}

struct FixedProduct {
    struct Term {
        std::size_t input, output;
        Real multiplier;
    };

    std::vector<Term> terms;

    FixedProduct(const Taylor& factor, unsigned closure) {
        for (const auto& term : jet_products)
            if ((closure & (1u << term.out)) && factor.coefficient[term.left] != 0)
                terms.push_back({term.right, term.out, factor.coefficient[term.left]});
    }

    void add_to(Taylor& sum, const Taylor& value) const {
        for (const auto& term : terms)
            sum.coefficient[term.output] += term.multiplier * value.coefficient[term.input];
    }
};

struct ReciprocalLog {
    Taylor reciprocal;
    Taylor centered_log;
};

inline ReciprocalLog reciprocal_log(const Taylor& value, const Selection& selection) {
    const Real inverse = 1 / value.coefficient[0];
    ReciprocalLog result{Taylor(inverse), Taylor{}};
    if (selection.closure == 1) return result;
    Taylor normalized, square, cube;
    for (const auto k : selection.active)
        if (k) normalized.coefficient[k] = value.coefficient[k] * inverse;
    for (const auto& term : selection.square)
        square.coefficient[term.out] += normalized.coefficient[term.left] * normalized.coefficient[term.right];
    for (const auto& term : selection.cube)
        cube.coefficient[term.out] += square.coefficient[term.left] * normalized.coefficient[term.right];
    for (const auto k : selection.active) {
        if (!k) continue;
        Real r = -normalized.coefficient[k], l = normalized.coefficient[k];
        if (k >= 4) {
            r = square.coefficient[k] + r;
            l = l - 0.5 * square.coefficient[k];
        }
        if (k >= 10) {
            r = r - cube.coefficient[k];
            l += reciprocals[3] * cube.coefficient[k];
        }
        result.reciprocal.coefficient[k] = r * inverse;
        result.centered_log.coefficient[k] = l;
    }
    return result;
}

inline Taylor radial_taylor(Real radius) {
    Taylor result(radius);
    const Real half_inverse = 0.5 / radius;
    result.coefficient[ji(0, 0, 1)] = 1;
    result.coefficient[ji(2, 0, 0)] = result.coefficient[ji(0, 2, 0)] = half_inverse;
    result.coefficient[ji(2, 0, 1)] = result.coefficient[ji(0, 2, 1)] = -half_inverse / radius;
    return result;
}

inline Taylor inverse_radial_taylor(Real radius) {
    const Real inverse = 1 / radius;
    const Real square = inverse * inverse;
    const Real cube = square * inverse;
    const Real fourth = cube * inverse;
    Taylor result(inverse);
    result.coefficient[ji(0, 0, 1)] = -square;
    result.coefficient[ji(2, 0, 0)] = result.coefficient[ji(0, 2, 0)] = -0.5 * cube;
    result.coefficient[ji(0, 0, 2)] = cube;
    result.coefficient[ji(2, 0, 1)] = result.coefficient[ji(0, 2, 1)] = 1.5 * fourth;
    result.coefficient[ji(0, 0, 3)] = -fourth;
    return result;
}

inline Taylor distance_taylor(const Vector& displacement, Real squared_distance, unsigned closure) {
    const Real distance = sqrt(squared_distance);
    Taylor result(distance);
    if (closure == 1) return result;
    const Real inverse = 1 / distance;
    Vector unit{};
    for (int i = 0; i < 3; ++i)
        if (closure & (2u << i)) result.coefficient[i + 1] = unit[i] = displacement[i] * inverse;
    if (closure < (1u << 4)) return result;
    const Real inverse_squared = inverse * inverse;
    for (int i = 0; i < 3; ++i) {
        for (int j = i; j < 3; ++j) {
            const auto x = (i == 0) + (j == 0);
            const auto y = (i == 1) + (j == 1);
            const auto z = (i == 2) + (j == 2);
            const auto ij = ji(x, y, z);
            if (!(closure & (1u << ij))) continue;
            const Real pair = unit[i] * unit[j];
            result.coefficient[ij] = (Real(i == j) - pair) * inverse * (i == j ? 0.5 : 1.0);
            for (int k = j; k < 3; ++k) {
                const auto ijk = ji(x + (k == 0), y + (k == 1), z + (k == 2));
                if (!(closure & (1u << ijk))) continue;
                Real triple = 3 * pair * unit[k];
                if (i == j) triple = triple - unit[k];
                if (i == k) triple = triple - unit[j];
                if (j == k) triple = triple - unit[i];
                const Real normalization = i == k ? reciprocals[6] : Real(i == j || j == k ? 0.5 : 1.0);
                result.coefficient[ijk] = triple * inverse_squared * normalization;
            }
        }
    }
    return result;
}

struct Geometry {
    Real chord;
    Vector direction;
    Vector normal;
};

struct HalfAngle {
    Real square;
    Real sine;
    Real cosine;

    explicit HalfAngle(Real angle) {
        const auto half_angle = sincos(angle * 0.5);
        square = half_angle.first * half_angle.first;
        sine = 2 * half_angle.first * half_angle.second;
        cosine = 1 - 2 * square;
    }
};

struct Line {
    EdgeKind kind;
    int orientation;
    Real lower;
    Real upper;
    HalfAngle fixed;
};

struct EndpointValue {
    Taylor algebraic;
    Taylor centered_log;
    Real log_argument;
};

struct RadialEndpoint {
    Real radius;
    Real gap;
    Real outer_shift;
    FixedProduct outer_factor;
    FixedProduct inner_factor;

    RadialEndpoint(Real boundary, const Taylor& radial, const Taylor& inverse_radial, const Selection& selection)
        : radius(boundary), gap(radial.coefficient[0] - boundary),
          outer_shift(radial.coefficient[0] + radius),
          outer_factor(factor(radial, inverse_radial, true, selection.active), selection.closure),
          inner_factor(factor(radial, inverse_radial, false, selection.active), selection.closure) {}

    Taylor factor(const Taylor& radial, const Taylor& inverse_radial, bool outer, const Indices& active) const {
        const Real observation_radius = radial.coefficient[0];
        const Real twice_squared = 2 * radius * radius, third = radius * reciprocals[3];
        Taylor result;
        for (const auto k : active) {
            const Real term = (inverse_radial.coefficient[k] * twice_squared - radial.coefficient[k]) * third;
            result.coefficient[k] = outer ? term : -term;
        }
        result.coefficient[0] = (outer ? (2 * radius - observation_radius) * outer_shift
                                       : gap * (observation_radius + 2 * radius)) *
            (third / observation_radius);
        return result;
    }

    EndpointValue evaluate(const Geometry& geometry, const Taylor& radial, const Selection& selection) const {
        const Vector displacement{-radius * geometry.direction[0], -radius * geometry.direction[1],
                                  gap + radius * geometry.chord};
        const Real squared_distance = gap * gap + 2 * radius * radial.coefficient[0] * geometry.chord;
        const Taylor distance = distance_taylor(displacement, squared_distance, selection.closure);
        const bool inside = gap < 0;
        Taylor outer_sum(distance.coefficient[0] + outer_shift), inner_sum(distance.coefficient[0] + abs(gap));
        EndpointValue result;
        for (const auto k : selection.active) {
            result.algebraic.coefficient[k] = -distance.coefficient[k];
            if (!k) continue;
            const Real shift = radial.coefficient[k];
            outer_sum.coefficient[k] = distance.coefficient[k] + shift;
            inner_sum.coefficient[k] = inside ? distance.coefficient[k] - shift : outer_sum.coefficient[k];
        }
        const auto outer = reciprocal_log(outer_sum, selection);
        const auto inner = reciprocal_log(inner_sum, selection);
        outer_factor.add_to(result.algebraic, outer.reciprocal);
        inner_factor.add_to(result.algebraic, inner.reciprocal);
        for (const auto k : selection.active) {
            const Real term = inner.centered_log.coefficient[k];
            result.centered_log.coefficient[k] = outer.centered_log.coefficient[k] + (inside ? term : -term);
        }
        result.log_argument = inside ? (outer_sum.coefficient[0] * inner_sum.coefficient[0]) / (2 * radius)
                                     : outer_sum.coefficient[0] * inner.reciprocal.coefficient[0];
        return result;
    }
};

struct Kernel {
    const Selection& selection;
    Real radius, sine_latitude, cosine_latitude;
    Taylor radial, inverse_radial;
    RadialEndpoint lower, upper;

    Kernel(Real observation_radius, const std::pair<Real, Real>& latitude, Real inner, Real outer,
           const Selection& selected)
        : selection(selected), radius(observation_radius), sine_latitude(latitude.first), cosine_latitude(latitude.second),
          radial(radial_taylor(radius)), inverse_radial(inverse_radial_taylor(radius)),
          lower(inner, radial, inverse_radial, selection), upper(outer, radial, inverse_radial, selection) {}

    Geometry geometry(const Line& line, Real parameter) const {
        const HalfAngle moving(parameter);
        const bool parallel = line.kind == EdgeKind::Latitude;
        const HalfAngle& phi = parallel ? line.fixed : moving;
        const HalfAngle& lambda = parallel ? moving : line.fixed;
        const Real sp = sine_latitude * phi.cosine + cosine_latitude * phi.sine;
        const Real cp = cosine_latitude * phi.cosine - sine_latitude * phi.sine;
        const Real chord = 2 * (phi.square + cosine_latitude * cp * lambda.square);
        const Vector direction{phi.sine + 2 * sine_latitude * cp * lambda.square,
                               cp * lambda.sine, 1 - chord};
        Vector normal;
        if (parallel) {
            normal = {(phi.cosine - 2 * sine_latitude * sp * lambda.square) * cp,
                      -sp * lambda.sine * cp,
                      (-phi.sine + 2 * cosine_latitude * sp * lambda.square) * cp};
        } else {
            normal = {sine_latitude * lambda.sine, lambda.cosine, -cosine_latitude * lambda.sine};
        }
        return {chord, direction, normal};
    }

    Taylor operator()(const Line& line, Real parameter) const {
        const Geometry g = geometry(line, parameter);
        const auto first = lower.evaluate(g, radial, selection);
        const auto last = upper.evaluate(g, radial, selection);
        Taylor logarithm = last.centered_log.difference(first.centered_log, selection.active);
        Real denominator = first.log_argument;
        if (!(lower.gap < 0) && upper.gap < 0) {
            Taylor projection = radial;
            projection.coefficient[0] = radius * g.chord;
            projection.coefficient[1] = -g.direction[0];
            projection.coefficient[2] = -g.direction[1];
            projection.coefficient[3] = g.chord;
            const auto correction = reciprocal_log(projection, selection);
            logarithm = logarithm.difference(correction.centered_log, selection.active);
            denominator = denominator * projection.coefficient[0];
        }
        if (selection.targets.front() < 10) logarithm.coefficient[0] = log(last.log_argument / denominator);
        Taylor primitive = multiply_affine(logarithm, radius * g.direction[2], g.direction, selection.active);
        for (const auto k : selection.active)
            primitive.coefficient[k] = last.algebraic.coefficient[k] - first.algebraic.coefficient[k] -
                                       primitive.coefficient[k];
        return multiply_affine(primitive, radius * g.normal[2], g.normal, selection.targets);
    }

    Taylor spherical_term(Real solid_angle) const {
        const Real lo = lower.radius, hi = upper.radius, width = hi - lo;
        if (radius < lo) return Taylor(width * (hi + lo) * solid_angle);
        Taylor term;
        if (!(radius < hi)) {
            const Real below = (2 * reciprocals[3]) * width * (hi * hi + hi * lo + lo * lo) * solid_angle;
            for (const auto k : selection.targets) term.coefficient[k] = inverse_radial.coefficient[k] * below;
            return term;
        }
        const Real core = 2 * lo * lo * lo * reciprocals[3];
        const Real shell = 2 * reciprocals[3] * (radius - lo) * (radius * radius + radius * lo + lo * lo);
        for (const auto k : selection.targets) {
            Real value;
            if (k == 0) value = (hi - radius) * (hi + radius) + shell / radius;
            else if (k == ji(0, 0, 1)) value = -shell / (radius * radius);
            else {
                if (k == ji(2, 0, 0) || k == ji(0, 2, 0) || k == ji(0, 0, 2)) value = -reciprocals[3];
                value = value - inverse_radial.coefficient[k] * core;
            }
            term.coefficient[k] = value * solid_angle;
        }
        return term;
    }
};

struct LineMapping {
    Line line;
    Real center;
    Real width;
    std::vector<Real> splits;
};

inline LineMapping map_line(const Kernel& kernel, const Line& line) {
    const bool parallel = line.kind == EdgeKind::Latitude;
    const Real sp = kernel.sine_latitude, cp = kernel.cosine_latitude;
    const Real offset = 2 * line.fixed.square;
    const Real projection = parallel ? Real(0) : Real(std::atan2(
        static_cast<double>(sp * cp * offset), static_cast<double>(1 - cp * cp * offset)));
    const Real center = std::min(std::max(projection, line.lower), line.upper);
    const Real chord = kernel.geometry(line, center).chord;
    const Real nearest = std::min(std::max(kernel.radius * (1 - chord), kernel.lower.radius),
                                  kernel.upper.radius);
    const Real gap = kernel.radius - nearest;
    const Real curvature = parallel ? abs(cp * (cp * line.fixed.cosine - sp * line.fixed.sine))
        : sqrt(sp * sp + cp * cp * line.fixed.cosine * line.fixed.cosine);
    const Real radial_product = nearest * kernel.radius;
    const Real width = curvature > 0 ? sqrt((gap * gap + 2 * radial_product * chord) /
        (radial_product * curvature)) : Real(0);
    if (!(width > 0 && width < (line.upper - line.lower) * 0.5))
        return {line, center, 0, {line.lower, line.upper}};

    const Real start = asinh((line.lower - center) / width);
    const Real finish = asinh((line.upper - center) / width);
    if (!std::isfinite(start.hi) || !std::isfinite(finish.hi))
        return {line, center, 0, {line.lower, line.upper}};
    std::vector<Real> splits{start};
    constexpr std::array<double, 11> cuts{-12, -8, -5, -3, -1.5, 0, 1.5, 3, 5, 8, 12};
    for (const double cut : cuts)
        if (cut > start && cut < finish) splits.emplace_back(cut);
    splits.push_back(finish);
    return {line, center, width, std::move(splits)};
}

struct Rule {
    const GaussNode* nodes;
    std::size_t pairs;

    constexpr std::size_t evaluations() const { return 2 * pairs; }
};

inline constexpr std::array<Rule, 5> rules{{
    {&gauss24[0], gauss24.size()}, {&gauss32[0], gauss32.size()}, {&gauss40[0], gauss40.size()},
    {&gauss48[0], gauss48.size()}, {&gauss64[0], gauss64.size()}
}};

inline Taylor integrate_panel(const Kernel& kernel, const LineMapping& mapping,
                              Real lower, Real upper, Rule rule) {
    Taylor result;
    const Real center = (lower + upper) * 0.5;
    const Real half_width = (upper - lower) * 0.5;
    const Real oriented_width = mapping.line.orientation < 0 ? -half_width : half_width;
    const auto add = [&](Real argument, Real weight) {
        if (mapping.width != 0) {
            const auto hyperbolic = sinhcosh(argument);
            argument = mapping.center + mapping.width * hyperbolic.first;
            weight = weight * mapping.width * hyperbolic.second;
        }
        const auto value = kernel(mapping.line, argument);
        for (const auto k : kernel.selection.targets)
            result.coefficient[k] += value.coefficient[k] * weight;
    };
    for (std::size_t i = 0; i < rule.pairs; ++i) {
        const auto& node = rule.nodes[i];
        const Real offset = half_width * node.coordinate;
        const Real weight = oriented_width * node.weight;
        add(center - offset, weight);
        add(center + offset, weight);
    }
    return result;
}

struct Panel {
    std::size_t line;
    Real lower;
    Real upper;
    std::size_t level;
    Taylor fine;
    Taylor difference;
};

struct Integral {
    Taylor value, error, absolute;
    std::size_t evaluations;
    std::size_t intervals;
};

inline bool integrate(
    const Kernel& kernel, const std::array<LineMapping, 4>& mappings, const Taylor& spherical,
    const std::array<bool, 20>& symmetry, const IntegralOptions& options, Integral& result) {
    const auto& targets = kernel.selection.targets;
    constexpr std::size_t initial_cost = rules[0].evaluations() + rules[1].evaluations();
    std::size_t initial_count = 0;
    for (const auto& mapping : mappings) initial_count += mapping.splits.size() - 1;
    if (initial_count > options.max_intervals || initial_count > options.max_evaluations / initial_cost)
        return false;
    std::vector<Panel> panels;
    panels.reserve(initial_count);
    std::size_t evaluations = 0;
    const auto initial_panel = [&](std::size_t line, Real lower, Real upper) {
        evaluations += initial_cost;
        const Taylor coarse = integrate_panel(kernel, mappings[line], lower, upper, rules[0]);
        const Taylor fine = integrate_panel(kernel, mappings[line], lower, upper, rules[1]);
        return Panel{line, lower, upper, 1, fine, fine.difference(coarse, targets)};
    };
    for (std::size_t i = 0; i < mappings.size(); ++i) {
        const auto& splits = mappings[i].splits;
        for (std::size_t j = 1; j < splits.size(); ++j)
            panels.push_back(initial_panel(i, splits[j - 1], splits[j]));
    }

    for (int step = 0; ; ++step) {
        result = {Taylor{}, Taylor{}, Taylor{}, evaluations, panels.size()};
        std::array<Real, 20> tolerance{};
        for (const auto k : targets) {
            result.value.coefficient[k] = spherical.coefficient[k];
            result.absolute.coefficient[k] = abs(spherical.coefficient[k]);
        }
        for (const auto& panel : panels) {
            for (const auto k : targets) {
                result.value.coefficient[k] += panel.fine.coefficient[k];
                result.absolute.coefficient[k] += abs(panel.fine.coefficient[k]);
                result.error.coefficient[k] += abs(panel.difference.coefficient[k]);
            }
        }

        bool accepted = true;
        for (const auto k : targets) {
            auto& value = result.value.coefficient[k];
            auto& error = result.error.coefficient[k];
            auto& absolute = result.absolute.coefficient[k];
            if (!std::isfinite(value.hi) || !std::isfinite(error.hi) || !std::isfinite(absolute.hi))
                return false;
            if (symmetry[k]) value = error = absolute = 0;
            tolerance[k] = std::max(4e-16 * abs(value), 1e-28 * absolute);
            accepted = accepted && !(error > tolerance[k]);
        }
        if (accepted || step == 64) return true;

        std::size_t worst = 0;
        double worst_ratio = -1;
        for (std::size_t i = 0; i < panels.size(); ++i) {
            const auto& panel = panels[i];
            for (const auto k : targets) {
                if (!(result.error.coefficient[k] > tolerance[k])) continue;
                const double local_error = static_cast<double>(abs(panel.difference.coefficient[k]));
                const double goal = static_cast<double>(tolerance[k]);
                const double ratio = goal > 0 ? local_error / goal : local_error;
                if (ratio > worst_ratio) {
                    worst_ratio = ratio;
                    worst = i;
                }
            }
        }

        auto& panel = panels[worst];
        const auto remaining = options.max_evaluations - evaluations;
        if (panel.level + 1 < rules.size()) {
            const Rule rule = rules[panel.level + 1];
            if (remaining < rule.evaluations()) return true;
            evaluations += rule.evaluations();
            ++panel.level;
            const Taylor fine = integrate_panel(kernel, mappings[panel.line], panel.lower, panel.upper, rule);
            panel.difference = fine.difference(panel.fine, targets);
            panel.fine = fine;
        } else {
            if (remaining < 2 * initial_cost || panels.size() == options.max_intervals) return true;
            const Real middle = (panel.lower + panel.upper) * 0.5;
            const auto right = initial_panel(panel.line, middle, panel.upper);
            panel = initial_panel(panel.line, panel.lower, middle);
            panels.push_back(right);
        }
    }
}

inline bool evaluate(const Prism& prism, const Point& point, bool degrees,
                     double gravitational_constant, const IntegralOptions& options, Integral& integral,
                     unsigned mask = (1u << 20) - 1u) {
    if (!(mask & ((1u << 20) - 1u)) || prism.density == 0 || gravitational_constant == 0) {
        integral = Integral{};
        return true;
    }

    static const Real radians_per_degree = pi / 180;
    const Real angle_scale = degrees ? radians_per_degree : Real(1);
    const Real period = degrees ? Real(360) : 2 * pi;
    const Real longitude_center = (Real(prism.lon1) + prism.lon2) * 0.5;
    const double turns = std::round(static_cast<double>((Real(point.lon) - longitude_center) / period));
    const Real longitude_shift = turns * period;
    const Real latitude = point.lat * angle_scale;
    const Real south = (Real(prism.lat1) - point.lat) * angle_scale;
    const Real north = (Real(prism.lat2) - point.lat) * angle_scale;
    const Real west = (Real(prism.lon1) - point.lon + longitude_shift) * angle_scale;
    const Real east = (Real(prism.lon2) - point.lon + longitude_shift) * angle_scale;

    // A binary length scale preserves the supplied radial gaps.
    int length_exponent;
    const Real radius = std::frexp(point.r, &length_exponent);
    const Real inner = std::ldexp(prism.r1, -length_exponent);
    const Real outer = std::ldexp(prism.r2, -length_exponent);
    const Selection selection(mask);
    const Kernel kernel(radius, sincos(latitude), inner, outer, selection);
    const std::array<LineMapping, 4> mappings{{
        map_line(kernel, {EdgeKind::Latitude, -1, west, east, HalfAngle(south)}),
        map_line(kernel, {EdgeKind::Latitude, +1, west, east, HalfAngle(north)}),
        map_line(kernel, {EdgeKind::Longitude, -1, south, north, HalfAngle(west)}),
        map_line(kernel, {EdgeKind::Longitude, +1, south, north, HalfAngle(east)})
    }};

    const Real solid_angle = 2 * sincos(latitude + (south + north) * 0.5).second *
        sincos((north - south) * 0.5).first * (east - west);
    std::array<bool, 20> symmetry{};
    for (const auto k : selection.targets) {
        const auto& powers = jet_exponent[k];
        symmetry[k] = (west == -east && powers.y % 2) ||
                      (point.lat == 0 && south == -north && powers.x % 2);
    }
    if (!integrate(kernel, mappings, kernel.spherical_term(solid_angle), symmetry, options, integral))
        return false;

    const Real scale = Real(gravitational_constant) * prism.density * 0.5;
    for (const auto k : selection.targets) {
        const auto& powers = jet_exponent[k];
        const int exponent = (2 - powers.x - powers.y - powers.z) * length_exponent;
        const Real factor = scale * factorial(powers.x) * factorial(powers.y) * factorial(powers.z);
        auto scale_coefficient = [&](Real value, Real multiplier) {
            return scale_by_power_of_two(value * multiplier, exponent);
        };
        integral.value.coefficient[k] = scale_coefficient(integral.value.coefficient[k], factor);
        integral.error.coefficient[k] = scale_coefficient(integral.error.coefficient[k], abs(factor));
        integral.absolute.coefficient[k] = scale_coefficient(integral.absolute.coefficient[k], abs(factor));
    }
    return true;
}

} // namespace Tesseroid::detail::near_field
#line 6 "_TLI_estimate.h"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

#ifdef TLI_ENABLE_MPI
#include <mpi.h>
#endif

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
    const bool symmetry_odd=component_index<detail::jet_exponent.size()&&
        detail::jet_exponent[component_index].y%2!=0;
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

inline double estimate_component_independent(Component component,const Prism& prism,const Point& point,
                                             const EstimateOptions& options,EstimateInfo* info) {
    return estimate(component,prism,point,options,info);
}

inline double estimate(const std::string& name, const Prism& prism,
                       const Point& point, const EstimateOptions& options={},
                       EstimateInfo* info=nullptr) {
    return estimate(component(name),prism,point,options,info);
}

namespace detail {

inline bool near_field_applicable(const Prism& prism, const Point& point) {
    const double longitude_span = prism.lon2 - prism.lon1;
    if (longitude_span > PI || prism.r2 / point.r > 2.0 ||
        std::abs(std::cos(point.lat)) <= 64.0 * std::numeric_limits<double>::epsilon())
        return false;

    const double latitude_center = 0.5 * (prism.lat1 + prism.lat2);
    const double source_size = std::max({prism.lat2 - prism.lat1,
        longitude_span * std::cos(latitude_center), (prism.r2 - prism.r1) / prism.r2});
    const double radial_gap = std::max({0.0, prism.r1 - point.r, point.r - prism.r2}) / prism.r2;
    if (radial_gap > source_size) return false;

    const double longitude_center = 0.5 * (prism.lon1 + prism.lon2);
    const double nearby_longitude = longitude_center + std::remainder(point.lon - longitude_center, 2.0 * PI);
    const double angle = angular_separation(point, std::min(std::max(point.lat, prism.lat1), prism.lat2),
        std::min(std::max(nearby_longitude, prism.lon1), prism.lon2));
    return std::hypot(radial_gap, angle) <= source_size &&
        boundary_location(prism, point) == BoundaryLocation::Regular;
}

inline std::vector<EstimateInfo> estimate_in_units(const Prism& input_prism, Point input_point,
                                                   const EstimateOptions& options, bool degrees,
                                                   unsigned mask = (1u << 20) - 1) {
    const double angle_scale = degrees ? PI / 180.0 : 1.0;
    if (degrees) {
        input_point.lon = std::remainder(input_point.lon, 360.0);
        if (input_point.lon >= 180.0) input_point.lon = -180.0;
    }
    const double longitude = input_point.lon * angle_scale;
    const Point point{input_point.lat * angle_scale,
        degrees ? normalize_longitude(longitude) : longitude, input_point.r};
    const Prism prism{input_prism.lat1 * angle_scale, input_prism.lat2 * angle_scale,
        input_prism.lon1 * angle_scale, input_prism.lon2 * angle_scale,
        input_prism.r1, input_prism.r2, input_prism.density};
    validate_geometry(prism, point);
    if (polar_cartesian_applicable(prism, point))
        return polar_cartesian_estimate_all(prism, point, options, mask);

    std::vector<EstimateInfo> result(20);
    if (near_field_applicable(prism, point)) {
        const auto start = std::chrono::steady_clock::now();
        near_field::Integral integral;
        if (near_field::evaluate(input_prism, input_point, degrees,
                options.gravitational_constant, options.integration, integral, mask)) {
            const double milliseconds = std::chrono::duration<double, std::milli>(
                std::chrono::steady_clock::now() - start).count();
            const double epsilon = std::numeric_limits<double>::epsilon();
            const double relative_tolerance = std::max(options.integration.rtol, 500.0 * epsilon);
            for (std::size_t k = 0; k < result.size(); ++k) {
                if (!(mask & (1u << k))) continue;
                auto& item = result[k];
                item.component = static_cast<Component>(k);
                item.value = static_cast<double>(integral.value.coefficient[k]);
                item.error = static_cast<double>(integral.error.coefficient[k]);
                item.absolute = static_cast<double>(integral.absolute.coefficient[k]);
                item.integral_evaluations = integral.evaluations;
                item.intervals = integral.intervals;
                item.milliseconds = milliseconds;
                const double tolerance = std::max({options.integration.atol,
                    relative_tolerance * std::abs(item.value), 50.0 * epsilon * item.absolute});
                item.converged = item.error <= tolerance;
            }
            if (std::all_of(result.begin(), result.end(), [](const EstimateInfo& item) {
                return std::isfinite(item.value) && std::isfinite(item.error) && std::isfinite(item.absolute);
            })) return result;
        }
    }
    for (std::size_t k = 0; k < result.size(); ++k)
        if (mask & (1u << k)) estimate(static_cast<Component>(k), prism, point, options, &result[k]);
    return result;
}

} // namespace detail

inline std::vector<EstimateInfo> estimate_all(const Prism& prism, const Point& point,
                                               const EstimateOptions& options = {}) {
    return detail::estimate_in_units(prism, point, options, false);
}

// Angular coordinates are in degrees.
inline std::vector<EstimateInfo> estimate_all_degrees(const Prism& prism, const Point& point,
                                                       const EstimateOptions& options = {}) {
    return detail::estimate_in_units(prism, point, options, true);
}

// Work1 uses degrees, kilometres, and G=1.
namespace work_detail {

inline constexpr unsigned order[] = {
    0,1,2,3,4,5,7,6,8,9,10,11,12,14,13,16,17,15,18,19
};
inline constexpr unsigned tensor[10][3] = {
    {1,2,3}, {4,5,6}, {5,7,8}, {6,8,9}, {10,11,12}, {11,13,14},
    {13,16,17}, {12,14,15}, {14,17,18}, {15,18,19}
};

inline unsigned output_mask(std::string name, unsigned count) {
    for (auto& ch : name)
        if (ch >= 'A' && ch <= 'Z') ch += 'a' - 'A';
    if (name == "all") return (1u << count) - 1;
    if (name == "vector") return 14u;
    if (!name.empty() && name[0] == 'v') name[0] = 'V';
    const auto target = static_cast<unsigned>(component(name));
    for (unsigned k = 0; k < count; ++k)
        if (order[k] == target) return 1u << k;
    throw std::invalid_argument("Unavailable magnetic component: " + name);
}

// Output columns follow Work1 order. Derivative bits follow the Taylor indices.
template<std::size_t N>
struct Selection {
    std::vector<unsigned> columns;
    unsigned derivatives = 0;

    explicit Selection(unsigned mask) {
        for (unsigned k = 0; k < N; ++k) {
            if (!(mask & (1u << k))) continue;
            columns.push_back(k);
            if constexpr (N == 10) {
                for (auto i : tensor[k]) derivatives |= 1u << i;
            } else {
                derivatives |= 1u << order[k];
            }
        }
    }
};

inline EstimateOptions options(double atol,double rtol){
    EstimateOptions value;
    value.integration.atol=std::max(0.0,atol);
    value.integration.rtol=std::max(0.0,rtol);
    value.gravitational_constant=1.0;
    return value;
}

template<std::size_t N>
using Model = std::array<const double*, N == 10 ? 9 : 7>;

template<std::size_t N, class Inspect>
inline std::array<double,N> coordinate(std::size_t rows, const Model<N>& model,
    const Point& point, const EstimateOptions& opts, const Selection<N>& selected, Inspect inspect) {
    constexpr double degree = PI / 180.0;
    double cp = 0, sp = 0;
    if constexpr (N == 10) {
        cp = std::cos(degree * point.lat);
        sp = std::sin(degree * point.lat);
    }
    std::array<double,N> sum{}, correction{};
    for (std::size_t j = 0; j < rows; ++j) {
        const Prism prism{model[0][j], model[1][j], model[2][j], model[3][j],
                          model[4][j], model[5][j], N == 10 ? 1.0 : model[6][j]};
        const auto g = detail::estimate_in_units(prism, point, opts, true, selected.derivatives);
        inspect(g, j);
        if constexpr (N == 10) {
            const double beta = degree * (0.5 * (prism.lon1 + prism.lon2) - point.lon);
            const double source_lat = degree * 0.5 * (prism.lat1 + prism.lat2);
            const double cb = std::cos(beta), sb = std::sin(beta);
            const double cs = std::cos(source_lat), ss = std::sin(source_lat);
            const double mx = model[6][j], my = model[7][j], mz = model[8][j];
            const double x = (cb*sp*ss+cp*cs)*mx + (sb*sp)*my - (cb*sp*cs-cp*ss)*mz;
            const double y = (-sb*ss)*mx + cb*my + sb*cs*mz;
            const double z = -(cb*cp*ss-sp*cs)*mx - (sb*cp)*my + (cb*cp*cs+sp*ss)*mz;
            for (auto k : selected.columns) {
                const auto& t = tensor[k];
                const double value = x*g[t[0]].value + y*g[t[1]].value + z*g[t[2]].value;
                detail::compensated_add(value, sum[k], correction[k]);
            }
        } else {
            for (auto k : selected.columns)
                detail::compensated_add(g[order[k]].value, sum[k], correction[k]);
        }
    }
    for (auto k : selected.columns) sum[k] += correction[k];
    return sum;
}

enum class Execution { Serial, OpenMP, MPI };

template<std::size_t N>
inline void evaluate(Execution mode, int rows, const Model<N>& model, int points,
    const double* latitude, const double* longitude, const double* radius,
    double atol, double rtol, const std::array<double*,N>& output) {
    if (rows < 0 || points < 0) throw std::invalid_argument("Negative model or point count");
    unsigned mask = 0;
    for (unsigned k = 0; k < N; ++k)
        if (output[k]) mask |= 1u << k;
    int first = 0, count = points;
    auto target = output;
#ifdef TLI_ENABLE_MPI
    std::vector<int> counts, offsets;
    std::array<std::vector<double>,N> local;
    if (mode == Execution::MPI) {
        int rank, size;
        MPI_Comm_rank(MPI_COMM_WORLD, &rank);
        MPI_Comm_size(MPI_COMM_WORLD, &size);
        MPI_Bcast(&mask, 1, MPI_UNSIGNED, 0, MPI_COMM_WORLD);
        counts.resize(size);
        offsets.resize(size);
        for (int p = 0; p < size; ++p) {
            counts[p] = points / size + (p < points % size);
            offsets[p] = p * (points / size) + std::min(p, points % size);
        }
        first = offsets[rank];
        count = counts[rank];
        for (unsigned k = 0; k < N; ++k) {
            if (!(mask & (1u << k))) continue;
            local[k].resize(count);
            target[k] = local[k].data();
        }
    }
#endif
    if (!mask) return;
    const Selection<N> selected(mask);
    const auto opts = options(atol, rtol);
    auto compute = [&](int j) {
        const int i = first + j;
        const auto field = coordinate(rows, model, {latitude[i], longitude[i], radius[i]},
                                      opts, selected, [](const auto&, std::size_t) {});
        for (auto k : selected.columns) target[k][j] = field[k];
    };
#ifdef _OPENMP
    if (mode == Execution::OpenMP) {
#pragma omp parallel for schedule(dynamic)
        for (int j = 0; j < count; ++j) compute(j);
        return;
    }
#elif !defined(TLI_ENABLE_MPI)
    (void)mode;
#endif
    for (int j = 0; j < count; ++j) compute(j);
#ifdef TLI_ENABLE_MPI
    if (mode == Execution::MPI)
        for (auto k : selected.columns)
            MPI_Gatherv(target[k], count, MPI_DOUBLE, output[k], counts.data(),
                        offsets.data(), MPI_DOUBLE, 0, MPI_COMM_WORLD);
#endif
}

} // namespace work_detail

inline void Tesseroid_GravityEstimate(
    int NumDensityModel,const double* Fai1,const double* Fai2,
    const double* Lamda1,const double* Lamda2,const double* R1,
    const double* R2,const double* rho,int NumCoordinates,
    const double* Latitude,const double* Longitude,const double* Radius,
    double AbsTol,double RelTol,double* V,double* Vx,double* Vy,double* Vz,
    double* Vxx,double* Vxy,double* Vyy,double* Vzx,double* Vzy,double* Vzz,
    double* Vxxx,double* Vxxy,double* Vxxz,double* Vxyz,double* Vyyx,
    double* Vyyy,double* Vyyz,double* Vzzx,double* Vzzy,double* Vzzz){
    work_detail::evaluate<20>(work_detail::Execution::Serial, NumDensityModel,
        {Fai1,Fai2,Lamda1,Lamda2,R1,R2,rho}, NumCoordinates, Latitude, Longitude, Radius,
        AbsTol, RelTol, {V,Vx,Vy,Vz,Vxx,Vxy,Vyy,Vzx,Vzy,Vzz,
         Vxxx,Vxxy,Vxxz,Vxyz,Vyyx,Vyyy,Vyyz,Vzzx,Vzzy,Vzzz});
}

inline void Tesseroid_GravityEstimateOpenMP(
    int NumDensityModel,const double* Fai1,const double* Fai2,
    const double* Lamda1,const double* Lamda2,const double* R1,
    const double* R2,const double* rho,int NumCoordinates,
    const double* Latitude,const double* Longitude,const double* Radius,
    double AbsTol,double RelTol,double* V,double* Vx,double* Vy,double* Vz,
    double* Vxx,double* Vxy,double* Vyy,double* Vzx,double* Vzy,double* Vzz,
    double* Vxxx,double* Vxxy,double* Vxxz,double* Vxyz,double* Vyyx,
    double* Vyyy,double* Vyyz,double* Vzzx,double* Vzzy,double* Vzzz){
    work_detail::evaluate<20>(work_detail::Execution::OpenMP, NumDensityModel,
        {Fai1,Fai2,Lamda1,Lamda2,R1,R2,rho}, NumCoordinates, Latitude, Longitude, Radius,
        AbsTol, RelTol, {V,Vx,Vy,Vz,Vxx,Vxy,Vyy,Vzx,Vzy,Vzz,
         Vxxx,Vxxy,Vxxz,Vxyz,Vyyx,Vyyy,Vyyz,Vzzx,Vzzy,Vzzz});
}

inline void Tesseroid_MagneticEstimate(
    int NumMagnetizationModel,const double* Fai1,const double* Fai2,
    const double* Lamda1,const double* Lamda2,const double* R1,
    const double* R2,const double* Mx,const double* My,const double* Mz,
    int NumCoordinates,const double* Latitude,const double* Longitude,
    const double* Radius,double AbsTol,double RelTol,double* V,double* Vx,
    double* Vy,double* Vz,double* Vxx,double* Vxy,double* Vyy,double* Vzx,
    double* Vzy,double* Vzz){
    work_detail::evaluate<10>(work_detail::Execution::Serial, NumMagnetizationModel,
        {Fai1,Fai2,Lamda1,Lamda2,R1,R2,Mx,My,Mz}, NumCoordinates, Latitude, Longitude, Radius,
        AbsTol, RelTol, {V,Vx,Vy,Vz,Vxx,Vxy,Vyy,Vzx,Vzy,Vzz});
}

inline void Tesseroid_MagneticEstimateOpenMP(
    int NumMagnetizationModel,const double* Fai1,const double* Fai2,
    const double* Lamda1,const double* Lamda2,const double* R1,
    const double* R2,const double* Mx,const double* My,const double* Mz,
    int NumCoordinates,const double* Latitude,const double* Longitude,
    const double* Radius,double AbsTol,double RelTol,double* V,double* Vx,
    double* Vy,double* Vz,double* Vxx,double* Vxy,double* Vyy,double* Vzx,
    double* Vzy,double* Vzz){
    work_detail::evaluate<10>(work_detail::Execution::OpenMP, NumMagnetizationModel,
        {Fai1,Fai2,Lamda1,Lamda2,R1,R2,Mx,My,Mz}, NumCoordinates, Latitude, Longitude, Radius,
        AbsTol, RelTol, {V,Vx,Vy,Vz,Vxx,Vxy,Vyy,Vzx,Vzy,Vzz});
}

#ifdef TLI_ENABLE_MPI
inline void Tesseroid_GravityEstimateMPI(
    int NumDensityModel,const double* Fai1,const double* Fai2,
    const double* Lamda1,const double* Lamda2,const double* R1,
    const double* R2,const double* rho,int NumCoordinates,
    const double* Latitude,const double* Longitude,const double* Radius,
    double AbsTol,double RelTol,double* V,double* Vx,double* Vy,double* Vz,
    double* Vxx,double* Vxy,double* Vyy,double* Vzx,double* Vzy,double* Vzz,
    double* Vxxx,double* Vxxy,double* Vxxz,double* Vxyz,double* Vyyx,
    double* Vyyy,double* Vyyz,double* Vzzx,double* Vzzy,double* Vzzz){
    work_detail::evaluate<20>(work_detail::Execution::MPI, NumDensityModel,
        {Fai1,Fai2,Lamda1,Lamda2,R1,R2,rho}, NumCoordinates, Latitude, Longitude, Radius,
        AbsTol, RelTol, {V,Vx,Vy,Vz,Vxx,Vxy,Vyy,Vzx,Vzy,Vzz,
         Vxxx,Vxxy,Vxxz,Vxyz,Vyyx,Vyyy,Vyyz,Vzzx,Vzzy,Vzzz});
}

inline void Tesseroid_MagneticEstimateMPI(
    int NumMagnetizationModel,const double* Fai1,const double* Fai2,
    const double* Lamda1,const double* Lamda2,const double* R1,
    const double* R2,const double* Mx,const double* My,const double* Mz,
    int NumCoordinates,const double* Latitude,const double* Longitude,
    const double* Radius,double AbsTol,double RelTol,double* V,double* Vx,
    double* Vy,double* Vz,double* Vxx,double* Vxy,double* Vyy,double* Vzx,
    double* Vzy,double* Vzz){
    work_detail::evaluate<10>(work_detail::Execution::MPI, NumMagnetizationModel,
        {Fai1,Fai2,Lamda1,Lamda2,R1,R2,Mx,My,Mz}, NumCoordinates, Latitude, Longitude, Radius,
        AbsTol, RelTol, {V,Vx,Vy,Vz,Vxx,Vxy,Vyy,Vzx,Vzy,Vzz});
}
#endif

} // namespace Tesseroid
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

#line 1 "RunTimeTest1.cpp"
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
constexpr int side = 401, points = side * side, columns = 22;
constexpr int warmup = 2, repetitions = 10;
constexpr double height = 1000., radius = 6371200. + height;
constexpr double south = 30., north = 50., west = 110., east = 130.;
constexpr const char* names[] = {
    "V", "Vx", "Vy", "Vz", "Vxx", "Vxy", "Vyy", "Vzx", "Vzy", "Vzz",
    "Vxxx", "Vxxy", "Vxxz", "Vxyz", "Vyyx", "Vyyy", "Vyyz", "Vzzx", "Vzzy", "Vzzz"
};

double longitude(int i) { return 100.05 + (i % side) * .1; }
double latitude(int i) { return 20.05 + (i / side) * .1; }

std::string csv_header() {
    std::string header = "point_index,longitude_deg,latitude_deg,observation_height_m,radius_m,"
                         "inside_angular_bounds,distance_to_nearest_angular_boundary_deg";
    for (auto name : names)
        header += std::string(",") + name + "_mean_s";
    return header + ",all_components_mean_s,checksum";
}

void benchmark(int i, double* row) {
    using namespace Tesseroid;
    constexpr double rad = PI / 180.;
    const Prism prism{south * rad, north * rad, west * rad, east * rad, 6341200., 6371200., 2670.};
    const Point point{latitude(i) * rad, detail::normalize_longitude(longitude(i) * rad), radius};
    const auto options = work_detail::options(1.e-16, 1.e-16);
    volatile double sum = 0.;
    for (int k = 0; k < 20; ++k) {
        const auto id = component(names[k]);
        auto evaluate = [&] {
            const double v = estimate(id, prism, point, options);
            if (!std::isfinite(v))
                throw std::runtime_error(std::string(names[k]) + " non-finite at point " + std::to_string(i));
            sum += v;
        };
        for (int j = 0; j < warmup; ++j)
            evaluate();
        const double start = MPI_Wtime();
        for (int j = 0; j < repetitions; ++j)
            evaluate();
        row[k] = (MPI_Wtime() - start) / repetitions;
        row[20] += row[k];
    }
    row[21] = sum;
}

void write_csv(const std::vector<double>& data) {
    std::ofstream out("RuntimeTest_LaplacePoisson_HeightPlus1km.csv");
    out.exceptions(std::ios::failbit | std::ios::badbit);
    out << csv_header() << '\n' << std::setprecision(17);
    for (int i = 0; i < points; ++i) {
        const double x = longitude(i), y = latitude(i);
        const bool inside = y > south && y < north && x > west && x < east;
        const double gap = std::min({std::abs(y - south), std::abs(y - north), std::abs(x - west), std::abs(x - east)});
        out << i << ',' << x << ',' << y << ',' << height << ',' << radius << ',' << inside << ',' << gap;
        for (int k = 0; k < columns; ++k)
            out << ',' << data[i * columns + k];
        out << '\n';
    }
    out.close();
}

void check_csv(std::ifstream& output, std::int32_t points) {
    std::string line;
    if (!std::getline(output, line) || line != csv_header())
        throw std::runtime_error("Unexpected Test 12 output columns");
    for (std::int32_t row = 0; row < points; ++row) {
        if (!std::getline(output, line))
            throw std::runtime_error("Missing Test 12 row " + std::to_string(row));
        const char* field = line.c_str();
        for (int column = 0; column < 29; ++column) {
            char* next;
            const double value = std::strtod(field, &next);
            const char separator = column == 28 ? '\0' : ',';
            if (next == field || *next != separator || !std::isfinite(value) ||
                (column == 0 && value != row) || (column >= 7 && column <= 27 && value < 0))
                throw std::runtime_error("Invalid Test 12 value in row " + std::to_string(row));
            field = next + 1;
        }
    }
    if (std::getline(output, line) || output.bad())
        throw std::runtime_error("Unexpected data after the last Test 12 row");
}

double read_time(const char* path) {
    const std::string marker = "Benchmark completed in ";
    const std::string suffix = " s (maximum rank benchmark time).";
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
        const int points = std::stoi(argv[2]);
        if (points <= 0)
            throw std::runtime_error("Invalid expected observation count");
        std::ifstream output(argv[3]);
        if (!output)
            throw std::runtime_error("Cannot open the result file");
        check_csv(output, points);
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
    if (argc != 2 || std::string(argv[1]) != "per_component")
        return 2;
    using namespace Tesseroid;
    cluster::Session session;
    if (MPI_Init(&argc, &argv) != MPI_SUCCESS)
        return 1;
    mpi::check(MPI_Comm_set_errhandler(MPI_COMM_WORLD, MPI_ERRORS_RETURN), "MPI error handler");
    int rank, ranks;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &ranks);
    try {
        std::vector<int> counts(ranks), offsets(ranks);
        for (int r = 0; r < ranks; ++r) {
            counts[r] = (points / ranks + (r < points % ranks)) * columns;
            if (r)
                offsets[r] = offsets[r - 1] + counts[r - 1];
        }
        int count = counts[rank] / columns;
        std::vector<double> local(counts[rank]), global(rank == 0 ? points * columns : 0);
        if (!rank)
            std::printf("Test 12 | %d ranks | %d points | %d warm-up, %d timed evaluations per component\n",
                        ranks, points, warmup, repetitions);
        mpi::check(MPI_Barrier(MPI_COMM_WORLD), "start timing");
        const double start = MPI_Wtime();
        for (int i = 0; i < count; ++i) {
            benchmark(offsets[rank] / columns + i, local.data() + i * columns);
            cluster::update(i + 1);
        }
        const double elapsed = MPI_Wtime() - start;
        mpi::gather(local.data(), counts[rank], MPI_DOUBLE, global.data(), counts.data(), offsets.data(),
                    "benchmark result gather");
        const double maximum = mpi::maximum_elapsed(elapsed, rank, ranks);
        if (!rank) {
            mpi::stage(rank, "writing CSV");
            write_csv(global);
            std::cout << "Benchmark completed in " << maximum << " s (maximum rank benchmark time).\n" << std::flush;
        }
    } catch (const std::exception& e) {
        mpi::fail("single-prism benchmark", e.what());
    }
    return mpi::finalize(rank);
}
