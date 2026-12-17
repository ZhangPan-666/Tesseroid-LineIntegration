#pragma once

#include "_integral.h"
#include "_TLI_gauss_legendre.h"
#include "_TLI_integralkernel.h"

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
