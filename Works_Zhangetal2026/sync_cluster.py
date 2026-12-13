from hashlib import sha256
import json
import struct
from pathlib import Path
import argparse
import re

works = Path(__file__).resolve().parent
mmsi = works.parent / "TLI_MMSI"
tli = works.parent / "C++Codes"


def kernel(name):
    seen = set()

    def expand(path):
        if path in seen:
            return ""
        seen.add(path)
        lines = [f'#line 1 "{path.name}"']
        for number, line in enumerate(path.read_text(encoding="utf-8-sig").splitlines(), 1):
            match = re.fullmatch(r'\s*#include "([^"]+)"', line)
            if match:
                lines.extend([expand(path.parent / match[1]), f'#line {number + 1} "{path.name}"'])
            else:
                lines.append("" if line == "#pragma once" else line)
        return "\n".join(lines)

    if name == "RunTimeTest1":
        code = expand(tli / "_TLI_estimate.h") + "\n" + expand(mmsi / "_mpi_progress.h")
    elif name == "Test2":
        code = ("#define TLI_MMSI_REQUIRED\n#ifndef TLI_SHELL_SAMPLE\n#define TLI_ENABLE_MPI\n#endif\n"
                + expand(mmsi / "_tesseroid_MSI.h") + "\n#ifdef TLI_ENABLE_MPI\n"
                + expand(mmsi / "_mmsi_driver.h") + "\n#endif")
    else:
        code = "#define TLI_MMSI_REQUIRED\n#define TLI_ENABLE_MPI\n" + expand(mmsi / "_mmsi_driver.h")
    mpi = code.index('#line 1 "_mpi_progress.h"')
    start = code.index("class RankZeroProgress", mpi)
    code = code[:start] + code[code.index("} // namespace Tesseroid", start):]
    code = code[:mpi] + code[mpi:].replace("#include <mpi.h>", expand(works / "cluster_progress.h"), 1)
    changes = {"if (MPI_Finalize() != MPI_SUCCESS)": "if (cluster::finalize() != MPI_SUCCESS)"}
    if name != "RunTimeTest1":
        column = "for (int i = -1; i < nx; i++)"
        end = "            }\n    }\n};\n\ninline double sin_diff"
        groups = "const int from = layout.tiles[first].group, to = layout.tiles[last - 1].group;"
        changes.update({
            "        RankZeroProgress progress(mpi_job ? rank : -1, n);\n": "",
            "progress.update(j - base + 1);": "cluster::update(j - base + 1);",
            groups: groups + "\n#ifdef TLI_ENABLE_MPI\n                if (cluster::slot) __atomic_store_n(&cluster::slot->columns, (to - from + 1) * (nx + 1), __ATOMIC_RELAXED);\n#endif",
            column: column + " {",
            end: "            }\n#ifdef TLI_ENABLE_MPI\n            cluster::scan();\n#endif\n        " + end.lstrip(),
        })
    for old, new in changes.items():
        if code.count(old) != 1:
            raise ValueError(f"{name}: check progress hook {old!r}")
        code = code.replace(old, new)
    return code


def digest(file):
    h = sha256()
    with file.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def sync(folder, name, check, sources_only=False):
    src = folder / (name + ".cpp")
    manifest = next(folder.glob("Cluster_*.sha256"))
    marker = f'#line 1 "{src.name}"\n'
    _, found, driver = src.read_text(encoding="utf-8").partition(marker)
    if not found:
        raise ValueError(f"Missing driver in {src}")
    code = (kernel(name).strip() + "\n\n" + marker + driver).encode()
    records = []
    listed = set()
    for line in manifest.read_text(encoding="utf-8").splitlines():
        old, item = line.split("  ", 1)
        listed.add(item)
        if sources_only and item.endswith(".ForPar"):
            records.append(line + "\n")
            continue
        value = sha256(code).hexdigest() if item == src.name else digest(folder / item)
        if item not in (src.name, "run.pbs") and old != value:
            raise ValueError(f"Changed input {folder / item}")
        records.append(f"{value}  {item}\n")
    if not {src.name, "run.pbs"} <= listed:
        raise ValueError(f"Missing source or job in {manifest}")
    for path, data in ((src, code), (manifest, "".join(records).encode())):
        if path.read_bytes() != data:
            if check:
                raise ValueError(f"Out of date: {path}")
            path.write_bytes(data)
    print(f"{folder.name} OK")


def shell_inputs(shell):
    step = shell["spacing_deg"]
    nlon, nlat = shell["lon_lat_shape"]
    points = shell["points"]
    if (nlon * step, nlat * step, points) != (360, 180, nlon * nlat):
        raise ValueError("The shell model and observations require the same global grid.")
    lon0, lat0 = -180 + step / 2, -90 + step / 2
    inner, outer = shell["radii_km"]
    model = struct.pack("<8d2i", shell["absolute_tolerance"], shell["relative_tolerance"],
                        lon0, -lon0, lat0, -lat0, step, step, nlon, nlat)
    model += b"".join(struct.pack("<d", value) * points for value in (outer, inner, shell["grho"]))
    observations = struct.pack("<i", points)
    observations += b"".join(struct.pack("<d", lon0 + i * step) * nlat for i in range(nlon))
    observations += struct.pack("<{}d".format(nlat), *(lat0 + j * step for j in range(nlat))) * nlon
    for case in shell["cases"]:
        yield case, model + observations + struct.pack("<d", outer + case["height_km"]) * points


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Refresh standalone C++ programs from the TLI production kernels.")
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--check-sources", action="store_true", help="Check bundles without external ForPar inputs.")
    modes.add_argument("--check", action="store_true", help="Verify sources and upload manifests without writing.")
    modes.add_argument("--prepare-shell", action="store_true", help="Recreate missing 1 degree shell inputs.")
    args = parser.parse_args()
    if args.prepare_shell:
        folder = works / "Test2_SphericalShellValidation"
        shell = json.loads((folder / "Inputs.json").read_text(encoding="utf-8"))
        for case, payload in shell_inputs(shell):
            file = folder / case["file"]
            if file.parent != folder or len(payload) != case["bytes"] or sha256(payload).hexdigest() != case["sha256"]:
                raise ValueError(f"Invalid shell input {file}")
            if not file.exists():
                file.write_bytes(payload)
    for test in ("RunTimeTest1", "RunTimeTest2", "RunTimeTest3", "Test2_SphericalShellValidation"):
        if not args.prepare_shell or test.startswith("Test2"):
            sync(works / test, test.split("_")[0], args.check or args.check_sources, args.check_sources)
