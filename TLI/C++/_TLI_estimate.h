#pragma once

#include "_integral.h"
#include "_TLI_integralkernel.h"
#include "_TLI_near_field.h"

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
