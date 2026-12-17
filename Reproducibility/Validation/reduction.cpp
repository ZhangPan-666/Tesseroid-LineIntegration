#include "_TLI_estimate.h"
#include <iomanip>
#include <iostream>
#include <limits>
#include <cmath>

int main() {
    using namespace Tesseroid;
    const auto options=work_detail::options(1e-16,1e-16);
    const Prism prism{8.3,11.1,19.7,23.4,6341200.0,6371200.0,1.0};
    std::cout << "height_km,component,order,value_physical,value_normalized,estimated_error_physical,converged,evaluations,intervals,milliseconds\n";
    std::cout << std::setprecision(std::numeric_limits<double>::max_digits10);
    for (int height : {1,400}) {
        const Point point{10.7,22.55,6371200.0+1000.0*height};
        const auto result=estimate_all_degrees(prism,point,options);
        if(result.size()!=20) return 2;
        for (std::size_t k=0;k<20;++k) {
            const auto& r=result[k];
            if(!std::isfinite(r.value) || !std::isfinite(r.error)) return 3;
            const auto c=static_cast<Component>(k);
            const int order=component_order(c);
            const double normalized=r.value/std::pow(point.r,2-order);
            std::cout<<height<<','<<component_name(c)<<','<<order<<','<<r.value<<','<<normalized<<','<<r.error<<','
                     <<(r.converged?1:0)<<','<<r.integral_evaluations<<','<<r.intervals<<','<<r.milliseconds<<'\n';
        }
    }
}
