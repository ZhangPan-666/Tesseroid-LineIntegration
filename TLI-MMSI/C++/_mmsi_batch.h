#pragma once
#include "_mmsi_far.h"
#include "_mmsi_near.h"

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
