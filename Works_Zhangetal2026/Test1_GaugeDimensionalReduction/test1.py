"""Verify the three high-precision reference integrals and production TLI, and render Figure 2."""

import argparse
import csv
import hashlib
import json
import math
import platform
import time
import zipfile
from concurrent.futures import ProcessPoolExecutor, as_completed
from datetime import datetime, timezone
from decimal import Decimal, localcontext
from functools import lru_cache
from itertools import combinations_with_replacement
from pathlib import Path

import gmpy2 as gm
import mpmath
from mpmath import mp
from mpmath.libmp import BACKEND

HERE = Path(__file__).resolve().parent
HEIGHTS = (1, 400)
NAMES = 'V Vx Vy Vz Vxx Vxy Vxz Vyy Vyz Vzz Vxxx Vxxy Vxxz Vxyy Vxyz Vxzz Vyyy Vyyz Vyzz Vzzz'.split()
EXP = [tuple(name.count(c) for c in 'xyz') for name in NAMES]
PAIRS = tuple(combinations_with_replacement(range(3), 2))
TRIPLES = tuple(combinations_with_replacement(range(3), 3))


def make_geometry(height):
    if height not in HEIGHTS:
        raise ValueError('Test 1 heights are 1 km and 400 km.')
    scale = mp.mpf('6371200') + mp.mpf(str(height)) * 1000
    deg = mp.pi / 180
    centre_lat = (mp.mpf('8.3') + mp.mpf('11.1')) / 2
    centre_lon = (mp.mpf('19.7') + mp.mpf('23.4')) / 2
    lat, lon = centre_lat + 1, centre_lon + 1
    return dict(
        r1=mp.mpf('6341200') / scale,
        r2=mp.mpf('6371200') / scale,
        lat=lat * deg,
        lon=lon * deg,
        lat1=mp.mpf('8.3') * deg,
        lat2=mp.mpf('11.1') * deg,
        lon1=mp.mpf('19.7') * deg,
        lon2=mp.mpf('23.4') * deg,
        scale=scale,
        height_km=height,
        point_lat_deg=lat,
        point_lon_deg=lon,
        source_centre_lat_deg=centre_lat,
        source_centre_lon_deg=centre_lon,
    )


@lru_cache(maxsize=64)
def standard_nodes(order, precision):
    with mp.workprec(precision):
        x, w = mp.gauss_quadrature(order, 'legendre')
        return tuple(zip(x, w, strict=True))


def nodes(lo, hi, order):
    pairs = standard_nodes(order, mp.prec)
    return [((hi + lo) / 2 + (hi - lo) / 2 * a, (hi - lo) / 2 * b) for a, b in pairs]


def angular_nodes(g, key, order):
    return nodes(g[key + '1'], g[key], order) + nodes(g[key], g[key + '2'], order)


def direction(g, phi, lam):
    cp, sp = mp.cos(phi), mp.sin(phi)
    cb, sb = mp.cos(lam - g['lon']), mp.sin(lam - g['lon'])
    c0, s0 = mp.cos(g['lat']), mp.sin(g['lat'])
    return (c0 * sp - s0 * cp * cb, cp * sb, s0 * sp + c0 * cp * cb), cp


def kernels(d, ell):
    inv = 1 / ell
    i3, i5, i7 = inv**3, inv**5, inv**7
    vals = [inv] + [a * i3 for a in d]
    vals += [3 * d[i] * d[j] * i5 - (i == j) * i3 for i, j in PAIRS]
    vals += [
        15 * d[i] * d[j] * d[k] * i7 - 3 * ((i == j) * d[k] + (i == k) * d[j] + (j == k) * d[i]) * i5
        for i, j, k in TRIPLES
    ]
    return vals


def integrate_direct_mpmath(g, order, radial_order):
    """Direct tensor-product 3-D quadrature, with no analytic radial moments."""
    radial = nodes(g['r1'], g['r2'], radial_order)
    out = [mp.zero] * 20
    for phi, wp in angular_nodes(g, 'lat', order):
        for lam, wl in angular_nodes(g, 'lon', order):
            d, cp = direction(g, phi, lam)
            weight = wp * wl * cp
            for a, wa in radial:
                delta = [a * d[0], a * d[1], a * d[2] - 1]
                values = kernels(delta, mp.sqrt(sum(v * v for v in delta)))
                w = weight * wa * a * a
                for k in range(20):
                    out[k] += w * values[k]
    return out


def surrounding_domains(g):
    return [
        (g['lat2'], mp.pi / 2, -mp.pi, mp.pi),
        (-mp.pi / 2, g['lat1'], -mp.pi, mp.pi),
        (g['lat1'], g['lat2'], -mp.pi, g['lon1']),
        (g['lat1'], g['lat2'], g['lon2'], mp.pi),
    ]


def mapped_nodes(lo, hi, centre, scale, order):
    edges = [lo, centre, hi] if lo < centre < hi else [lo, hi]
    result = []
    for a, b in zip(edges[:-1], edges[1:], strict=True):
        a, b = mp.asinh((a - centre) / scale), mp.asinh((b - centre) / scale)
        result.extend((centre + scale * mp.sinh(t), w * scale * mp.cosh(t)) for t, w in nodes(a, b, order))
    return result


def shell_values(g):
    """Exterior complete-shell derivatives, observer radius normalized to one."""
    mass = 4 * mp.pi / 3 * (g['r2'] - g['r1']) * (g['r2'] ** 2 + g['r1'] * g['r2'] + g['r1'] ** 2)
    value = [mp.zero] * 20
    for k, v in [
        (0, mass),
        (3, -mass),
        (4, -mass),
        (7, -mass),
        (9, 2 * mass),
        (12, 3 * mass),
        (17, 3 * mass),
        (19, -6 * mass),
    ]:
        value[k] = v
    return value


def quadrature_panels(g, order):
    """Use shell complements at 1 km and the original target at 400 km."""
    if g['height_km'] == 1:
        scale = min(
            g['lat'] - g['lat1'],
            g['lat2'] - g['lat'],
            (g['lon'] - g['lon1']) * mp.cos(g['lat']),
            (g['lon2'] - g['lon']) * mp.cos(g['lat']),
        )
        return [
            (mapped_nodes(p1, p2, g['lat'], scale, order), mapped_nodes(l1, l2, g['lon'], scale, order))
            for p1, p2, l1, l2 in surrounding_domains(g)
        ]
    return [(angular_nodes(g, 'lat', order), angular_nodes(g, 'lon', order))]


def integrate_3d(g, order, radial_order):
    """Numerical radial quadrature of the Newton kernel at the current MPFR precision."""
    panels = quadrature_panels(g, order)
    with gm.context(precision=mp.prec):
        radial = [
            (a, w * a**2)
            for a, w in ((to_mpfr(a), to_mpfr(w)) for a, w in nodes(g['r1'], g['r2'], radial_order))
        ]
        out = [gm.mpfr(0)] * 20
        for ps, ls in panels:
            for phi, wp in ps:
                for lam, wl in ls:
                    d, cp = direction(g, phi, lam)
                    tx, ty, c = map(to_mpfr, d)
                    angular_weight = to_mpfr(wp * wl * cp)
                    for a, wa in radial:
                        x, y, z = a * tx, a * ty, a * c - 1
                        inv = 1 / gm.sqrt(x * x + y * y + z * z)
                        i3 = inv * inv * inv
                        i5 = i3 * inv * inv
                        i7 = i5 * inv * inv
                        vals = [
                            inv,
                            x * i3,
                            y * i3,
                            z * i3,
                            3 * x * x * i5 - i3,
                            3 * x * y * i5,
                            3 * x * z * i5,
                            3 * y * y * i5 - i3,
                            3 * y * z * i5,
                            3 * z * z * i5 - i3,
                            15 * x * x * x * i7 - 9 * x * i5,
                            15 * x * x * y * i7 - 3 * y * i5,
                            15 * x * x * z * i7 - 3 * z * i5,
                            15 * x * y * y * i7 - 3 * x * i5,
                            15 * x * y * z * i7,
                            15 * x * z * z * i7 - 3 * x * i5,
                            15 * y * y * y * i7 - 9 * y * i5,
                            15 * y * y * z * i7 - 3 * z * i5,
                            15 * y * z * z * i7 - 3 * y * i5,
                            15 * z * z * z * i7 - 9 * z * i5,
                        ]
                        weight = angular_weight * wa
                        for k in range(20):
                            out[k] += weight * vals[k]
        value = [mp.mpf(v) for v in out]
    return [s - v for s, v in zip(shell_values(g), value, strict=True)] if g['height_km'] == 1 else value


def moments(r1, r2, d):
    tx, ty, c = d
    b2 = tx * tx + ty * ty
    u1, u2 = r1 - c, r2 - c
    l1, l2 = gm.sqrt(u1 * u1 + b2), gm.sqrt(u2 * u2 + b2)
    du = u2 - u1
    dl = du * (u2 + u1) / (l1 + l2)
    logl = gm.log1p(dl / l1)
    cache = {}
    same_side = u1 * u2 > 0
    small_b2 = same_side and b2 < gm.mpfr(1) / 400 * min(u1 * u1, u2 * u2)
    logu = gm.log1p(du / u1) if same_side and not small_b2 else None
    if small_b2:
        q1, q2 = abs(u1), abs(u2)
        logq = gm.log1p((q2 - q1) / q1)
        power_cache = {}

    def endpoint(power):
        if same_side:
            return u1 / l1**power * gm.expm1(logu - power * logl)
        return u2 / l2**power - u1 / l1**power

    def power_integral(alpha):
        if not same_side:
            raise ValueError('Radial line crosses the observation point.')
        if alpha not in power_cache:
            val = logq if alpha == -1 else q1 ** (alpha + 1) * gm.expm1((alpha + 1) * logq) / (alpha + 1)
            power_cache[alpha] = val * (1 if u1 > 0 else -1)
        return power_cache[alpha]

    def small_b(n, k):
        coefficient = gm.mpfr(1)
        total = gm.mpfr(0)
        quiet = 0
        eps = gm.exp2(1 - mp.prec)
        for j in range(1000):
            term = coefficient * power_integral(k - n - 2 * j) * (1 if u1 > 0 else (-1) ** k)
            total += term
            quiet = quiet + 1 if j > 0 and abs(term) < eps * abs(total) else 0
            if quiet >= 2:
                return total
            coefficient *= -(gm.mpfr(n) / 2 + j) * b2 / (j + 1)
        raise ArithmeticError('Small-angle radial series failed to converge.')

    def base(n, k):
        key = (n, k)
        if key in cache:
            return cache[key]
        if b2 == 0:
            v = (1 if u1 > 0 else (-1) ** k) * power_integral(k - n)
        elif small_b2:
            v = small_b(n, k)
        elif k >= 2:
            v = base(n - 2, k - 2) - b2 * base(n, k - 2)
        elif k == 1:
            v = dl if n == 1 else l1 ** (2 - n) * gm.expm1((2 - n) * logl) / (2 - n)
        elif n == 1:
            if u1 > 0 and u2 > 0:
                v = gm.log1p((du + dl) / (u1 + l1))
            elif u1 < 0 and u2 < 0:
                v = -gm.log1p((dl - du) / (l1 - u1))
            else:
                b = gm.sqrt(b2)
                v = gm.asinh(u2 / b) - gm.asinh(u1 / b)
        elif n < 1:
            p = -n
            v = endpoint(-p) / (p + 1) + gm.mpfr(p) * b2 / (p + 1) * base(n + 2, 0)
        else:
            v = endpoint(n - 2) / ((n - 2) * b2) + gm.mpfr(n - 3) / ((n - 2) * b2) * base(n - 2, 0)
        cache[key] = v
        return v

    def moment(n, p):
        return gm.fsum(math.comb(p, k) * c ** (p - k) * base(n, k) for k in range(p + 1))

    def z(n, p, q):
        return gm.fsum(
            math.comb(p, k) * c ** (p - k) * math.comb(q, m) * c**m * (-b2) ** (q - m) * base(n, k + m)
            for k in range(p + 1)
            for m in range(q + 1)
        )

    m12, m33, m32, m54, m53, m75 = [
        moment(n, p) for n, p in [(1, 2), (3, 3), (3, 2), (5, 4), (5, 3), (7, 5)]
    ]
    z321, z531, z522, z741, z521, z732, z723 = [
        z(n, p, q)
        for n, p, q in [(3, 2, 1), (5, 3, 1), (5, 2, 2), (7, 4, 1), (5, 2, 1), (7, 3, 2), (7, 2, 3)]
    ]
    return [
        m12,
        tx * m33,
        ty * m33,
        z321,
        3 * tx * tx * m54 - m32,
        3 * tx * ty * m54,
        3 * tx * z531,
        3 * ty * ty * m54 - m32,
        3 * ty * z531,
        3 * z522 - m32,
        15 * tx**3 * m75 - 9 * tx * m53,
        15 * tx * tx * ty * m75 - 3 * ty * m53,
        15 * tx * tx * z741 - 3 * z521,
        15 * ty * ty * tx * m75 - 3 * tx * m53,
        15 * tx * ty * z741,
        15 * tx * z732 - 3 * tx * m53,
        15 * ty**3 * m75 - 9 * ty * m53,
        15 * ty * ty * z741 - 3 * z521,
        15 * ty * z732 - 3 * ty * m53,
        15 * z723 - 9 * z521,
    ]


def to_mpfr(value):
    return gm.mpfr(mp.nstr(value, mp.dps + 10))


def integrate_2d(g, order):
    """Integrate analytic radial moments in latitude and longitude."""
    with gm.context(precision=mp.prec):
        r1, r2 = to_mpfr(g['r1']), to_mpfr(g['r2'])
        out = [gm.mpfr(0)] * 20
        for ps, ls in quadrature_panels(g, order):
            for phi, wp in ps:
                for lam, wl in ls:
                    d, cp = direction(g, phi, lam)
                    values = moments(r1, r2, tuple(map(to_mpfr, d)))
                    weight = to_mpfr(wp * wl * cp)
                    for k in range(20):
                        out[k] += weight * values[k]
        result = [mp.mpf(str(v)) for v in out]
    return [s - v for s, v in zip(shell_values(g), result, strict=True)] if g['height_km'] == 1 else result


CONV = [
    [
        (i, j)
        for i, a in enumerate(EXP)
        for j, b in enumerate(EXP)
        if tuple(a[k] + b[k] for k in range(3)) == e
    ]
    for e in EXP
]
FACT = [math.prod(math.factorial(k) for k in e) for e in EXP]


class Jet:
    """Cartesian Taylor coefficients, total degree <=3; coefficients include 1/alpha!."""

    def __init__(self, value=0, coeff=None):
        self.c = coeff if coeff is not None else [mp.mpf(value)] + [mp.zero] * 19

    def __add__(self, other):
        other = other if isinstance(other, Jet) else Jet(other)
        return Jet(coeff=[a + b for a, b in zip(self.c, other.c, strict=True)])

    __radd__ = __add__

    def __neg__(self):
        return Jet(coeff=[-a for a in self.c])

    def __sub__(self, other):
        return self + -other

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if not isinstance(other, Jet):
            return Jet(coeff=[a * other for a in self.c])
        return Jet(coeff=[sum((self.c[i] * other.c[j] for i, j in terms), mp.zero) for terms in CONV])

    __rmul__ = __mul__

    def __pow__(self, power):
        if power == 2:
            return self * self
        if power == 3:
            return self * self * self
        p = mp.mpf(power)
        a = self.c[0]
        d = self - a
        return (
            Jet(1)
            + d * (p / a)
            + (d * d) * (p * (p - 1) / (2 * a * a))
            + (d * d * d) * (p * (p - 1) * (p - 2) / (6 * a**3))
        ) * (a**p)

    def __truediv__(self, other):
        return self * (other**-1) if isinstance(other, Jet) else self * (1 / mp.mpf(other))

    def __rtruediv__(self, other):
        return self**-1 * other

    def asinh(self):
        a = self.c[0]
        d = self - a
        b = 1 + a * a
        return (
            Jet(mp.asinh(a))
            + d / mp.sqrt(b)
            - (d * d) * (a / (2 * b ** mp.mpf('1.5')))
            + (d * d * d) * ((2 * a * a - 1) / (6 * b ** mp.mpf('2.5')))
        )

    def derivatives(self):
        return [a * f for a, f in zip(self.c, FACT, strict=True)]


def integrate_1d(g, order):
    """Differentiate the exterior line-integral formula through third order."""
    x, y, z = Jet(), Jet(), Jet(1)
    x.c[1], y.c[2], z.c[3] = mp.one, mp.one, mp.one
    ro = (x * x + y * y + z * z) ** mp.mpf('.5')
    r1, r2 = g['r1'], g['r2']

    def mean(a):
        return 2 * a / (3 * ro)

    def q(a, c):
        ell = ((a - ro) ** 2 + 2 * a * ro * (1 - c)) ** mp.mpf('.5')
        p = -((a * a - ro * ro) * ell + ell**3 / 3) / (2 * a * a * ro)
        dm = a + ro
        pm = -((a * a - ro * ro) * dm + dm**3 / 3) / (2 * a * a * ro)
        return a * a / (1 - c * c) * (p - pm - mean(a) * (c + 1))

    def w(c):
        s = ro * (1 - c * c) ** mp.mpf('.5')
        u1, u2 = r1 - ro * c, r2 - ro * c
        ell1 = (u1 * u1 + s * s) ** mp.mpf('.5')
        ell2 = (u2 * u2 + s * s) ** mp.mpf('.5')
        h = ro * (ell2 - ell1 + ro * c * ((u2 / s).asinh() - (u1 / s).asinh()))
        return q(r2, c) - q(r1, c) - h

    omega = (g['lon2'] - g['lon1']) * (mp.sin(g['lat2']) - mp.sin(g['lat1']))
    out = (r2 * r2 * mean(r2) - r1 * r1 * mean(r1)) * omega
    for sign, phi in [(-1, g['lat1']), (1, g['lat2'])]:
        for lam, weight in angular_nodes(g, 'lon', order):
            d, cp = direction(g, phi, lam)
            c = (x * d[0] + y * d[1] + z * d[2]) / ro
            beta = lam - g['lon']
            ep = (
                mp.cos(g['lat']) * mp.cos(phi) + mp.sin(g['lat']) * mp.sin(phi) * mp.cos(beta),
                -mp.sin(phi) * mp.sin(beta),
                mp.sin(g['lat']) * mp.cos(phi) - mp.cos(g['lat']) * mp.sin(phi) * mp.cos(beta),
            )
            cphi = (x * ep[0] + y * ep[1] + z * ep[2]) / ro
            out = out + cphi * w(c) * (sign * cp * weight)
    for sign, lam in [(-1, g['lon1']), (1, g['lon2'])]:
        beta = lam - g['lon']
        el = (mp.sin(g['lat']) * mp.sin(beta), mp.cos(beta), -mp.cos(g['lat']) * mp.sin(beta))
        for phi, weight in angular_nodes(g, 'lat', order):
            d, _ = direction(g, phi, lam)
            c = (x * d[0] + y * d[1] + z * d[2]) / ro
            cl = (x * el[0] + y * el[1] + z * el[2]) / ro
            out = out + cl * w(c) * (sign * weight)
    return (out / 2).derivatives()


METHODS = {'1d': integrate_1d, '2d': integrate_2d, '3d': integrate_3d}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json(path, data):
    temporary = path.with_suffix('.tmp')
    temporary.write_text(json.dumps(data, indent=2) + '\n', encoding='utf-8')
    temporary.replace(path)


def write_csv(path, rows):
    temporary = path.with_suffix('.tmp')
    with temporary.open('w', encoding='utf-8', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def read_csv(path):
    with path.open(encoding='utf-8-sig', newline='') as stream:
        return list(csv.DictReader(stream))


def stable(a, b, atol, rtol):
    return all(
        mp.isfinite(x) and mp.isfinite(y) and abs(x - y) <= max(atol, rtol * max(abs(x), abs(y)))
        for x, y in zip(a, b, strict=True)
    )


def case_config(args, height, sources):
    geometry = dict(
        source_lat_deg=['8.3', '11.1'],
        source_lon_deg=['19.7', '23.4'],
        source_radius_m=['6341200', '6371200'],
        source_centre_deg=['9.7', '21.55'],
        observation_lat_lon_deg=['10.7', '22.55'],
        angular_offset_deg=['1', '1'],
        observation_radius_m=str(6371200 + 1000 * height),
        height_above_outer_radius_km=height,
    )
    return dict(
        height_km=height,
        geometry=geometry,
        methods=args.methods,
        digits=args.digits,
        orders=args.orders,
        atol=args.atol,
        rtol=args.rtol,
        sources=sources,
        python=platform.python_version(),
        mpmath=mpmath.__version__,
        gmpy2=gm.version(),
        backend=BACKEND,
    )


def run_task(config, method, digits, checkpoint):
    if checkpoint.exists():
        run = json.loads(checkpoint.read_text(encoding='utf-8'))
        if run['finished']:
            return run
    else:
        run = dict(
            method=method,
            digits=digits,
            levels=[],
            finished=False,
            quadrature_converged=False,
            precision_converged=False,
        )

    with mp.workdps(digits):
        height = config['height_km']
        geometry = make_geometry(height)
        atol, rtol = mp.mpf(config['atol']), mp.mpf(config['rtol'])
        previous = [mp.mpf(value) for value in run['levels'][-1]['values']] if run['levels'] else None
        count = run['levels'][-1]['stable_steps'] if run['levels'] else 0
        for order in config['orders'][len(run['levels']) :]:
            radial_order = max(8, order // 2) if method == '3d' else None
            print(f'START {height} km {method} dps={digits} n={order}', flush=True)
            start = time.perf_counter()
            if radial_order is None:
                current = METHODS[method](geometry, order)
            else:
                current = METHODS[method](geometry, order, radial_order)
            seconds = time.perf_counter() - start
            if len(current) != len(NAMES) or not all(mp.isfinite(value) for value in current):
                raise ArithmeticError(
                    f'Invalid result at {height} km, {method}, {digits} dps, order {order}.'
                )
            change = (
                max(
                    abs(a - b) / max(mp.one, abs(a), abs(b)) for a, b in zip(current, previous, strict=True)
                )
                if previous
                else mp.inf
            )
            count = count + 1 if previous and stable(current, previous, atol, rtol) else 0
            values = [mp.nstr(value, digits) for value in current]
            run['levels'].append(
                dict(
                    order=order,
                    radial_order=radial_order,
                    seconds=seconds,
                    change=mp.nstr(change, digits),
                    stable_steps=count,
                    values=values,
                )
            )
            run.update(
                values=values,
                quadrature_converged=count >= 2,
                finished=count >= 2 or order == config['orders'][-1],
            )
            write_json(checkpoint, run)
            print(
                f'DONE {height} km {method} dps={digits} n={order} {seconds:.3f}s stable={count}',
                flush=True,
            )
            previous = current
            if run['finished']:
                break
    return run


def export_case(config, runs, directory, created_utc):
    history = []
    summary = [dict(component=name, order=sum(exp)) for name, exp in zip(NAMES, EXP, strict=True)]
    with mp.workdps(max(config['digits']) + 15):
        atol, rtol = mp.mpf(config['atol']), mp.mpf(config['rtol'])
        for method in config['methods']:
            levels = [r for r in runs if r['method'] == method]
            for index, run in enumerate(levels):
                if index >= 2:
                    run['precision_converged'] = all(
                        a['quadrature_converged']
                        and b['quadrature_converged']
                        and stable(
                            list(map(mp.mpf, a['values'])), list(map(mp.mpf, b['values'])), atol, rtol
                        )
                        for a, b in zip(
                            levels[index - 2 : index], levels[index - 1 : index + 1], strict=True
                        )
                    )
                for level in run['levels']:
                    history.append(
                        dict(
                            method=method,
                            digits=run['digits'],
                            order=level['order'],
                            radial_order=level['radial_order'],
                            seconds=level['seconds'],
                            max_scaled_change=level['change'],
                            stable_steps=level['stable_steps'],
                        )
                    )
            final = levels[-1]
            seconds = sum(level['seconds'] for run in levels for level in run['levels'])
            for row, value in zip(summary, final['values'], strict=True):
                row.update(
                    {
                        f'done{method}': final['finished'],
                        f'conv{method}': final['quadrature_converged'] and final['precision_converged'],
                        f'value{method}': value,
                        f'seconds{method}': seconds,
                    }
                )

        for row in summary:
            for left, right in [('3d', '2d'), ('3d', '1d'), ('2d', '1d')]:
                if left in config['methods'] and right in config['methods']:
                    a, b = mp.mpf(row['value' + left]), mp.mpf(row['value' + right])
                    absolute = abs(a - b)
                    row['abs' + left + right] = mp.nstr(absolute, 18)
                    row['rel' + left + right] = mp.nstr(
                        absolute / max(abs(a), abs(b), mp.mpf('1e-100')), 18
                    )

    write_json(directory / 'checkpoint.json', dict(config=config, created_utc=created_utc, runs=runs))
    write_csv(directory / 'summary_current.csv', summary)
    write_csv(directory / 'precision_history.csv', history)
    (directory / 'progress.log').write_text(
        ''.join(
            f'{row["method"]} dps={row["digits"]} n={row["order"]} seconds={row["seconds"]:.3f} stable={row["stable_steps"]}\n'
            for row in history
        ),
        encoding='utf-8',
    )
    return all(run['quadrature_converged'] for run in runs) and (
        len(config['digits']) < 3
        or all(run['precision_converged'] for run in runs if run['digits'] == config['digits'][-1])
    )


def run_cases(args):
    started = time.perf_counter()
    created = datetime.now(timezone.utc).isoformat()
    script = Path(__file__)
    sources = {script.name: sha(script)}
    tasks = []
    states = {}
    for height in args.height:
        config = case_config(args, height, sources)
        directory = args.output / f'plus{height}km'
        config_file = directory / 'metadata.json'
        final_file = directory / 'checkpoint.json'
        if config_file.exists() and json.loads(config_file.read_text(encoding='utf-8'))['config'] != config:
            raise ValueError(
                f'{directory}: settings or source changed. Select a separate --output directory.'
            )
        initial = json.loads(final_file.read_text(encoding='utf-8')) if final_file.exists() else None
        if initial and initial['config'] != config:
            raise ValueError(f'{directory}: checkpoint does not match the current configuration.')
        scratch = directory / '.steps'
        scratch.mkdir(parents=True, exist_ok=True)
        write_json(
            config_file,
            dict(
                config=config,
                axes='x north, y east, z outward; fixed Cartesian frame',
                input='Exact decimal angles, mp.pi, radii normalized by observation radius, G*rho=1',
                stopping='Two successive mixed-tolerance quadrature refinements and two successive working-precision refinements',
                two_dimensional_reference='Analytic radial moments, including precision-dependent small-angle series',
                nearfield='At 1 km, 2D and 3D use the complete shell minus four complement integrals; 400 km integrates the target',
                arithmetic='Arbitrary-precision geometry and nodes; 2D and 3D inner loops use MPFR at the same bit precision',
            ),
        )
        completed = {(r['method'], r['digits']): r for r in initial['runs']} if initial else {}
        states[height] = (config, directory, initial['created_utc'] if initial else created, completed)
        for method in args.methods:
            for digits in args.digits:
                if (method, digits) not in completed:
                    tasks.append((config, method, digits, scratch / f'{method}_{digits}.json'))

    tasks.sort(key=lambda t: (t[0]['height_km'], {'2d': 0, '3d': 1, '1d': 2}[t[1]], -t[2]))
    workers = min(args.workers, len(tasks))
    print(f'{len(tasks)} pending tasks; {workers} worker processes', flush=True)
    if workers:
        with ProcessPoolExecutor(max_workers=workers) as pool:
            futures = {
                pool.submit(run_task, *task): (task[0]['height_km'], task[1], task[2]) for task in tasks
            }
            for future in as_completed(futures):
                height, method, digits = futures[future]
                states[height][3][method, digits] = future.result()

    temporary = args.output / 'computation_sources.tmp'
    with zipfile.ZipFile(temporary, 'w', compression=zipfile.ZIP_DEFLATED) as archive:
        archive.write(script, script.name)
    temporary.replace(args.output / 'computation_sources.zip')

    succeeded = []
    for config, directory, created_utc, completed in states.values():
        runs = [completed[method, digits] for method in args.methods for digits in args.digits]
        succeeded.append(export_case(config, runs, directory, created_utc))
        scratch = directory / '.steps'
        for method, digits in completed:
            step = scratch / f'{method}_{digits}.json'
            step.unlink(missing_ok=True)
            step.with_suffix('.tmp').unlink(missing_ok=True)
        scratch.rmdir()

    if workers:
        write_json(
            args.output / 'execution.json',
            dict(
                started_utc=created,
                tasks=len(tasks),
                workers=workers,
                wall_seconds=time.perf_counter() - started,
            ),
        )
    if len(args.digits) < 3:
        print('Diagnostic with fewer than three precision levels.', flush=True)
    if not all(succeeded):
        raise SystemExit('Convergence checks failed. See precision_history.csv.')


def self_test():
    mp.dps = 50
    d = [mp.mpf('.2'), mp.mpf('-.13'), mp.mpf('-.4')]
    x, y, z = Jet(), Jet(), Jet()
    x.c[1] = y.c[2] = z.c[3] = mp.one
    scalar = ((d[0] - x) ** 2 + (d[1] - y) ** 2 + (d[2] - z) ** 2) ** mp.mpf('-.5')
    truth = kernels(d, mp.sqrt(sum(t * t for t in d)))
    assert stable(scalar.derivatives(), truth, mp.mpf('1e-44'), mp.mpf('1e-44'))
    for height in HEIGHTS:
        g = make_geometry(height)
        assert (
            g['point_lat_deg'] != g['source_centre_lat_deg']
            and g['point_lon_deg'] != g['source_centre_lon_deg']
        )
        assert abs((g['scale'] - mp.mpf('6371200')) / 1000 - height) < mp.mpf('1e-40')
        for lat, lon in [('9.2', '20.4'), ('10.7000001', '22.5500001'), ('10.7', '22.55')]:
            unit, _ = direction(g, mp.mpf(lat) * mp.pi / 180, mp.mpf(lon) * mp.pi / 180)
            with gm.context(precision=mp.prec):
                raw = moments(to_mpfr(g['r1']), to_mpfr(g['r2']), tuple(map(to_mpfr, unit)))
                analytical = [mp.mpf(str(v)) for v in raw]
            direct = []
            for k in range(20):

                def kernel(a, u=unit, component=k):
                    d = [a * u[0], a * u[1], a * u[2] - 1]
                    return a * a * kernels(d, mp.sqrt(sum(t * t for t in d)))[component]

                direct.append(mp.quadgl(kernel, [g['r1'], g['r2']]))
            assert stable(analytical, direct, mp.mpf('1e-32'), mp.mpf('1e-32')), (height, lat, lon)
    g = make_geometry(400)
    assert stable(integrate_3d(g, 8, 8), integrate_direct_mpmath(g, 8, 8), mp.mpf('1e-43'), mp.mpf('1e-43'))
    g = make_geometry(1)
    area = (g['lon2'] - g['lon1']) * (mp.sin(g['lat2']) - mp.sin(g['lat1']))
    area += mp.fsum((b - a) * (mp.sin(q) - mp.sin(p)) for p, q, a, b in surrounding_domains(g))
    assert abs(area - 4 * mp.pi) < mp.mpf('1e-45')
    print(
        'PASS: 20 Taylor derivatives; 120 analytical radial components vs independent numerical radial integrals (including zero/small angular separation).',
        flush=True,
    )


CPP_DRIVER = r"""#include "_TLI_estimate.h"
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
"""


def plot_results(output):
    import matplotlib

    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MultipleLocator

    fresh = output / 'double_tli' / 'double_tli.csv'
    production = read_csv(fresh)
    by_key = {(int(row['height_km']), row['component']): row for row in production}
    expected_keys = {(height, name) for height in HEIGHTS for name in NAMES}
    if len(production) != len(expected_keys) or set(by_key) != expected_keys:
        raise ValueError('The production CSV must contain exactly the 40 expected results.')

    metrics = {
        'rel3d2d': '2-D radial integration versus 3-D reference',
        'rel3d1d': '1-D line integration versus 3-D reference',
        'rel3dCpp': 'Production TLI (binary64) versus 3-D reference',
    }
    inputs = {}
    tables = {}
    comparison, timings, maxima = [], [], []
    with localcontext() as ctx:
        ctx.prec = 80
        for height in HEIGHTS:
            directory = output / f'plus{height}km'
            summary = directory / 'summary_current.csv'
            inputs[str(height)] = sha(summary)
            tables[height] = rows = read_csv(summary)
            if [row['component'] for row in rows] != NAMES or any(
                row[f'conv{method}'].lower() not in ('true', '1') for row in rows for method in METHODS
            ):
                raise ValueError(f'Incomplete high-precision results at {height} km.')
            for row in rows:
                name = row['component']
                result = by_key[height, name]
                a, b = Decimal(result['value_normalized']), Decimal(row['value3d'])
                if not a.is_finite() or not b.is_finite():
                    raise ValueError(f'Nonfinite result at {height} km, {name}.')
                relative = abs(a - b) / max(abs(a), abs(b), Decimal('1e-100'))
                row['rel3dCpp'] = relative
                comparison.append(
                    dict(
                        height_km=height,
                        component=name,
                        value_normalized=result['value_normalized'],
                        reference=row['value3d'],
                        relative_error=f'{relative:.29e}',
                        log10_relative_error=f'{relative.log10():.18f}' if relative else '',
                        internal_converged=result['converged'],
                    )
                )
            for metric in (*metrics, 'rel2d1d'):
                row = max(rows, key=lambda r: Decimal(r[metric]))
                maxima.append(
                    dict(
                        height_km=height,
                        comparison=metric,
                        max_relative=f'{Decimal(row[metric]):.17e}',
                        component=row['component'],
                    )
                )
            checkpoint = json.loads((directory / 'checkpoint.json').read_text(encoding='utf-8'))
            for run in checkpoint['runs']:
                final = run['levels'][-1]
                timings.append(
                    dict(
                        height_km=height,
                        method=run['method'],
                        digits=run['digits'],
                        final_order=final['order'],
                        final_radial_order=final['radial_order'],
                        total_seconds=sum(level['seconds'] for level in run['levels']),
                        final_level_seconds=final['seconds'],
                        max_final_change=final['change'],
                        precision_converged=run['precision_converged'],
                    )
                )

    write_csv(fresh.parent / 'comparison.csv', comparison)
    write_csv(output / 'timings_and_convergence.csv', timings)
    write_csv(output / 'maximum_differences.csv', maxima)
    colors, markers, styles = ('#20597A', '#A75329'), ('o', 's'), ('-', '--')
    plt.rcParams.update(
        {
            'font.family': 'DejaVu Serif',
            'font.size': 10,
            'mathtext.fontset': 'cm',
            'svg.fonttype': 'none',
            'axes.linewidth': 0.75,
            'axes.labelcolor': '#17252F',
            'axes.edgecolor': '#6B7880',
            'xtick.color': '#17252F',
            'ytick.color': '#17252F',
            'text.color': '#17252F',
        }
    )
    fig, axes = plt.subplots(3, 1, figsize=(10.4, 7.45), sharex=True)
    fig.subplots_adjust(left=0.093, right=0.986, top=0.895, bottom=0.13, hspace=0.47)
    limits = {}
    zero_markers = []
    for index, (ax, (metric, title)) in enumerate(zip(axes, metrics.items(), strict=True)):
        series = [[Decimal(row[metric]) for row in tables[h]] for h in HEIGHTS]
        if any(not x.is_finite() or x < 0 for curve in series for x in curve):
            raise ValueError(f'Invalid relative difference for {metric}.')
        values = [x.adjusted() for curve in series for x in curve if x]
        bottom = min(values, default=-1) - (1 if any(not x for curve in series for x in curve) else 0)
        top = max(values, default=0) + 1
        major_step = 5 if top - bottom >= 15 else 2 if top - bottom >= 9 else 1
        ticks = list(range(math.floor(bottom / major_step) * major_step, top + 1, major_step))
        limits[metric] = [ticks[0] - 0.27, top + max(0.24, 0.05 * (top - bottom))]
        ax.set_ylim(limits[metric])
        ax.set_yticks(ticks, [rf'$10^{{{tick}}}$' for tick in ticks])
        ax.yaxis.set_minor_locator(MultipleLocator(major_step / 2))
        ax.grid(axis='y', which='major', color='#D6DFE4', linewidth=0.7)
        ax.set_axisbelow(True)

        for height, curve, color, marker, line in zip(
            HEIGHTS, series, colors, markers, styles, strict=True
        ):
            log_curve = [float(x.log10()) if x else float('nan') for x in curve]
            ax.plot(
                range(len(NAMES)),
                log_curve,
                color=color,
                linestyle=line,
                marker=marker,
                linewidth=1.35,
                markersize=4.1,
                label=f'{height} km',
                clip_on=False,
            )
            zeros = [i for i, x in enumerate(curve) if not x]
            if zeros:
                ax.scatter(
                    zeros, [bottom] * len(zeros), marker='v', facecolors='white', edgecolors=color, zorder=4
                )
                zero_markers.extend(
                    dict(height_km=height, component=NAMES[i], comparison=metric, display_floor=bottom)
                    for i in zeros
                )
        for boundary in (0.5, 3.5, 9.5):
            ax.axvline(boundary, color='#DBE3E7', linewidth=0.75, linestyle=':')
        ax.set_title(f'({chr(97 + index)})  {title}', loc='left', fontsize=11, pad=7)
        ax.tick_params(axis='both', direction='in', top=True, right=True)
        ax.set_xlim(-0.5, len(NAMES) - 0.5)
    axes[-1].set_xticks(
        range(len(NAMES)), [rf'$V_{{{name[1:]}}}$' if name != 'V' else '$V$' for name in NAMES], fontsize=11
    )
    axes[-1].set_xlabel('Potential and Cartesian derivatives', labelpad=12)
    fig.supylabel('Relative difference', x=0.012, fontsize=11)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(
        handles,
        labels,
        loc='upper center',
        ncol=2,
        frameon=False,
        bbox_to_anchor=(0.52, 0.994),
        handlelength=3.2,
        columnspacing=3,
    )
    if zero_markers:
        fig.text(0.093, 0.035, 'Open triangles indicate equality at the recorded precision.', fontsize=9)
    destination = output / 'figures'
    destination.mkdir(exist_ok=True)
    write_json(
        destination / 'plot_metadata.json',
        dict(
            plot_source_sha256=sha(Path(__file__)),
            input_sha256=inputs,
            fresh_double_csv_sha256=sha(fresh),
            zero_difference_markers=zero_markers,
            double_unconverged=[
                dict(height_km=int(row['height_km']), component=row['component'])
                for row in production
                if row['converged'] != '1'
            ],
            y_axis='Base-10 logarithmic scale with power-of-ten labels',
            panel_log10_limits=limits,
            matplotlib=matplotlib.__version__,
        ),
    )
    for suffix in ('png', 'svg'):
        fig.savefig(destination / f'Figure2_DimensionalReduction.{suffix}', dpi=600)
    plt.close(fig)


def build_production(kernel_dir, output, compiler):
    import shutil
    import subprocess
    import tempfile

    destination = output / 'double_tli'
    destination.mkdir(parents=True, exist_ok=True)
    driver = destination / 'double_reference.cpp'
    driver.write_text(CPP_DRIVER, encoding='utf-8', newline='\n')
    sources = [
        driver,
        *(
            kernel_dir / name
            for name in (
                '_TLI_estimate.h',
                '_TLI_integralkernel.h',
                '_TLI_near_field.h',
                '_TLI_precision.h',
                '_TLI_gauss_legendre.h',
                '_integral.h',
            )
        ),
    ]
    options = ['/nologo', '/O2', '/fp:precise', '/std:c++17', '/EHsc', '/utf-8']
    version = subprocess.check_output(
        [compiler, '--version'], text=True, encoding='utf-8', errors='replace'
    ).strip()
    with tempfile.TemporaryDirectory(prefix='tli-test1-') as temporary:
        build = Path(temporary)
        for source in sources:
            shutil.copyfile(source, build / source.name)
        executable = build / 'double_reference.exe'
        subprocess.run(
            [
                compiler,
                *options,
                '/I' + str(build),
                '/Fo' + str(build / 'double_reference.obj'),
                '/Fe' + str(executable),
                str(build / driver.name),
            ],
            cwd=build,
            check=True,
        )
        csv_text = subprocess.check_output([str(executable)], text=True, encoding='ascii')
        csv_path = destination / 'double_tli.csv'
        csv_path.write_text(csv_text, encoding='utf-8', newline='')
        shutil.copyfile(executable, destination / executable.name)
        with zipfile.ZipFile(
            destination / 'cpp_sources.zip', 'w', compression=zipfile.ZIP_DEFLATED
        ) as archive:
            for source in sources:
                archive.write(build / source.name, source.name)
        write_json(
            destination / 'metadata.json',
            dict(
                geometry=dict(
                    source_lat_deg=['8.3', '11.1'],
                    source_lon_deg=['19.7', '23.4'],
                    source_r_m=[6341200, 6371200],
                    observation_lat_deg='10.7',
                    observation_lon_deg='22.55',
                    heights_km=list(HEIGHTS),
                ),
                G=1,
                density=1,
                normalization='value_physical / point_radius_m**(2-derivative_order)',
                requested_abs_tol='1e-16',
                requested_rel_tol='1e-16',
                effective_rel_tol_floor='500*binary64 epsilon',
                entry_point='Tesseroid::estimate_all_degrees',
                compiler=version,
                compiler_flags=options,
                number_format='binary64 values serialized with max_digits10',
                source_sha256={str(source.resolve()): sha(build / source.name) for source in sources},
                executable_sha256=sha(executable),
                csv_sha256=sha(csv_path),
            ),
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--height', nargs='+', type=int, choices=HEIGHTS, default=list(HEIGHTS))
    parser.add_argument('--methods', nargs='+', choices=METHODS, default=list(METHODS))
    parser.add_argument('--digits', nargs='+', type=int, default=[28, 40, 52])
    parser.add_argument('--orders', nargs='+', type=int, default=[8, 16, 32, 48, 64, 80, 96, 128, 192, 256])
    parser.add_argument('--atol', default='1e-20')
    parser.add_argument('--rtol', default='1e-20')
    parser.add_argument('--output', type=Path, default=HERE / 'reproduction')
    parser.add_argument('--workers', type=int, choices=range(1, 16), default=15, metavar='1-15')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--self-test', action='store_true')
    mode.add_argument('--production', action='store_true', help='Build and run the binary64 C++ reference.')
    mode.add_argument('--plot-only', action='store_true', help='Read both heights and render Figure 2.')
    parser.add_argument('--kernel-dir', type=Path, default=HERE.parent.parent / 'C++Codes')
    parser.add_argument('--compiler', default='icx-cl')
    args = parser.parse_args()
    if BACKEND != 'gmpy':
        parser.error('Install requirements.txt and load the gmpy2 backend.')
    if args.self_test:
        self_test()
        return
    if args.production:
        build_production(args.kernel_dir, args.output, args.compiler)
        return
    if args.plot_only:
        plot_results(args.output)
        return
    if len(set(args.height)) != len(args.height) or len(set(args.methods)) != len(args.methods):
        parser.error('Select each height and method once.')
    if len(args.orders) < 3 or args.orders != sorted(set(args.orders)) or min(args.orders) < 2:
        parser.error('Use at least three increasing node orders >= 2.')
    if min(args.digits) < 28 or args.digits != sorted(set(args.digits)):
        parser.error('Use increasing working precision >= 28 decimal digits.')
    if not all(mp.isfinite(mp.mpf(t)) and mp.mpf(t) > 0 for t in (args.atol, args.rtol)):
        parser.error('Tolerances must be finite and positive.')
    run_cases(args)


if __name__ == '__main__':
    main()
