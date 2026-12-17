"""Run one paper grid test (6–11) or MPI benchmark (12–14)."""
import argparse
import csv
import hashlib
import os
from pathlib import Path
import shlex
import shutil
import struct
import subprocess
from tempfile import TemporaryDirectory

import numpy as np


SPACINGS = ('10', '5', '2', '1', '0.5', '0.25', '0.1', '0.05')
HEIGHTS = (1, -31, -15)
COMPONENTS = 'V Vx Vy Vz Vxx Vxy Vyy Vzx Vzy Vzz Vxxx Vxxy Vxxz Vxyz Vyyx Vyyy Vyyz Vzzx Vzzy Vzzz'.split()


def write_grid(path, shell, height):
    if shell:
        lon, lat = np.arange(-179.5, 180), np.arange(-89.5, 90)
    else:
        # Match the symmetric endpoint rounding of the 0.1-degree MATLAB grids.
        def axis(a, b):
            return np.r_[a + 0.1*np.arange(200), (a+b)/2, b - 0.1*np.arange(199, -1, -1)]
        lon, lat = axis(100.05, 140.05), axis(20.05, 60.05)
    n = len(lon) * len(lat)
    with path.open('wb') as f:
        if shell:
            f.write(struct.pack('<8d2i', 0, 0, -179.5, 179.5, -89.5, 89.5, 1, 1, 360, 180))
            for value in (6371.2, 6341.2, 1):
                np.full(n, value, dtype='<f8').tofile(f)
        else:
            f.write(struct.pack('<2di7d', 1e-16, 1e-16, 1, 30, 50, 110, 130, 6341.2, 6371.2, 1))
        f.write(struct.pack('<i', n))
        np.repeat(lon, len(lat)).astype('<f8').tofile(f)
        np.tile(lat, len(lon)).astype('<f8').tofile(f)
        np.full(n, 6371.2 + height, dtype='<f8').tofile(f)


def observations(path, n, sample, regional):
    offset = path.stat().st_size - 4 - 24*n
    with path.open('r+b') as f:
        f.seek(offset)
        if struct.unpack('<i', f.read(4))[0] != n:
            raise ValueError(f'Unexpected observation count in {path.name}')
        coords = np.fromfile(f, '<f8').reshape(3, n)
        if sample:
            indices = np.arange(16) if regional else np.linspace(0, n-1, 16, dtype=int)
            coords = coords[:, indices].copy()
            f.seek(offset)
            f.write(struct.pack('<i', len(indices)))
            coords.tofile(f)
            f.truncate()
    return coords


def read_result(path, coords, size, selected):
    n = coords.shape[1]
    with path.open('rb') as f:
        if struct.unpack('<i', f.read(4))[0] != n or path.stat().st_size != 4 + 8*(3+size)*n:
            raise ValueError(f'Unexpected dimensions in {path.name}')
        data = np.fromfile(f, '<f8').reshape(3+size, n)
    if not np.array_equal(data[:3], coords):
        raise ValueError('Observation order changed')
    field = data[3:]
    for i, column in enumerate(field):
        valid = np.isfinite(column) if i in selected else np.isnan(column)
        if not valid.all():
            raise ValueError(f'Unexpected values in {COMPONENTS[i]}')
    return field


def shell_reference(r):
    a, b = 6341.2, 6371.2
    d2 = (b-a)*(b+a)
    result = np.zeros(20)
    if r < a:
        result[0] = 2*np.pi*d2
        return result
    # Reproduce the rounding of the archived MATLAB reference.
    r2 = r*r
    r3 = r2*r
    r4 = r3*r
    if r > b:
        d3 = (b-a)*(b*b+b*a+a*a)
        v = 4*np.pi*d3/(3*r)
        vz = -4*np.pi*d3/(3*r2)
        xx = -4*np.pi*d3/(3*r3)
        zz = 8*np.pi*d3/(3*r3)
        xxz = 4*np.pi*d3/r4
        zzz = -8*np.pi*d3/r4
    else:
        a3 = a*a*a
        d3 = (r-a)*(r2+r*a+a*a)
        v = 2*np.pi*(d2-(r-a)**2*(r+2*a)/(3*r))
        vz = -4*np.pi*d3/(3*r2)
        xx = -4*np.pi*d3/(3*r3)
        zz = -4*np.pi/3*(1+2*a3/r3)
        xxz = -4*np.pi*a3/r4
        zzz = 8*np.pi*a3/r4
    result[[0, 3, 4, 6, 9, 12, 16, 19]] = v, vz, xx, xx, zz, xxz, xxz, zzz
    return result


def trace_residuals(coords, field):
    lon, lat, r = coords
    inside = (110 < lon) & (lon < 130) & (30 < lat) & (lat < 50) & (6341.2 < r) & (r < 6371.2)
    traces = field[[4, 10, 11, 12]] + field[[6, 14, 15, 16]] + field[[9, 17, 18, 19]]
    traces[0] += 4*np.pi*inside
    return np.abs(traces)


def run(args, work, dest, spacing):
    def execute(program, *extra):
        exe = args.bin.resolve() / (program + ('.exe' if os.name == 'nt' else ''))
        launcher = [] if program == 'trace' else shlex.split(args.launcher)
        subprocess.run([*launcher, exe, *extra], cwd=work, check=True)

    test = args.test
    if test == 12:
        execute('benchmark', *(['--sample'] if args.sample else []))
        file = 'RuntimeTest_LaplacePoisson_HeightPlus1km.csv'
        (work/file).replace(dest/file)
        return
    shell = test <= 8
    trace = 9 <= test <= 11
    magnetic = test == 14
    if test <= 11:
        h = HEIGHTS[test-(6 if shell else 9)]
        name = f'MSIG_Shell_{h}km.ForPar' if shell else f'TFG_{h}km.ForPar'
        target = f'ShellDirect_{h}km.dat' if shell else f'ResultsPan_{h}km.dat'
        write_grid(dest/name, shell, h)
        source = dest/name
        n = 64800 if shell else 160801
    else:
        source = args.data / ('MSIM.ForPar' if magnetic else f'MSIG_{spacing}.ForPar')
        target = 'ResultM.dat' if magnetic else f'Results20G_{spacing}Degree.dat'
        n = 241001
    with source.open('rb') as f:
        signature = hashlib.file_digest(f, 'sha256').hexdigest()
    if signature != args.hashes[source.name]:
        raise ValueError(f'Input differs from the paper data: {source.name}')
    model = work / ('MSIM.ForPar' if magnetic else 'TFG.ForPar' if trace else 'MSIG.ForPar')
    shutil.copyfile(source, model)
    coords = observations(model, n, args.sample, test >= 13)
    size = 10 if magnetic else 20
    output = work / ('ResultM.dat' if magnetic else 'ResultG.dat')
    if trace:
        execute('trace', model, output)
    else:
        execute('Work1_MagnetizationShellIntegrationMPI' if magnetic else 'Work1_MassShellIntegrationMPI')
    field = read_result(output, coords, size, range(size))
    output.replace(dest/target)
    if shell or trace:
        if shell:
            labels = COMPONENTS
            errors = np.abs(field-shell_reference(coords[2, 0])[:, None])
        else:
            labels = ('trace2', 'trace3x', 'trace3y', 'trace3z')
            errors = trace_residuals(coords, field)
        with (dest/f'test{test}.csv').open('w', newline='') as f:
            writer = csv.writer(f)
            writer.writerow(('quantity', 'points', 'rms', 'median', 'p99', 'max'))
            for label, e in zip(labels, errors):
                writer.writerow((label, e.size, np.sqrt(np.mean(e**2)), np.median(e),
                                 np.quantile(e, .99, method='hazen'), e.max()))
        return
    if magnetic:
        execute('Work2_MagnetizationShellIntegrationVectorMPI', 'vector')
        subset, name = [1, 2, 3], 'ResultVectorM.dat'
    else:
        execute('Work2_MassShellIntegrationVzMPI')
        subset, name = [3], f'ResultsVz_{spacing}Degree.dat'
    partial = read_result(output, coords, size, subset)
    output.replace(dest/name)
    print(name, 'maximum absolute differences in raw units', np.max(np.abs(field[subset]-partial[subset]), axis=1))
    if magnetic:
        residual = np.abs((field[4]+field[6]+field[9])*100)
        print('Magnetic trace | p50, p90, p99, max (pT/m)', np.quantile(residual, [.5, .9, .99, 1], method='linear'))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('test', type=int, choices=range(6, 15))
    parser.add_argument('--bin', type=Path, default=Path('build'))
    parser.add_argument('--data', type=Path, default=Path('data'))
    parser.add_argument('--output', type=Path, default=Path('results'))
    parser.add_argument('--launcher', default='mpiexec -n 2', help='MPI launcher and flags')
    parser.add_argument('--spacing', choices=SPACINGS, help='Run just this source spacing for Test 13')
    parser.add_argument('--sample', action='store_true', help='Use a small subset and save it under sample/')
    args = parser.parse_args()
    if args.spacing and args.test != 13:
        parser.error('--spacing applies to Test 13 only')
    with Path(__file__).with_name('checksums.csv').open() as f:
        args.hashes = {row['file']: row['sha256'] for row in csv.DictReader(f)}
    dest = args.output.resolve()
    if args.sample:
        dest /= 'sample'
    dest.mkdir(parents=True, exist_ok=True)
    for spacing in (SPACINGS if args.test == 13 and not args.spacing else [args.spacing]):
        with TemporaryDirectory(dir=dest) as folder:
            run(args, Path(folder), dest, spacing)


if __name__ == '__main__':
    main()
