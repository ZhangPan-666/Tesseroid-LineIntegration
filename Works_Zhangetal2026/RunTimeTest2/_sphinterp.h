#pragma once
#include "_integral2.h"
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
