# Changelog

## 2026-12-13

- Implement continuous TLI-MMSI with weighted near-field lines, radial moments and shared local harmonic expansions. Separate the gravity radial and magnetic vector or axis evaluations.
- Synchronize C++ and MATLAB drivers, validation sources and four standalone Linux MPI programs. Read progress independently of solver communication.
- Update the two supplementary PDFs, statistics and SHA-256 manifests for Tests 1–14. The source on main supersedes the bundled 2026-10-18 archive.

## 0.1.0-rc.1 — publication candidate, 2026-10-18

- Package ordinary homogeneous-tesseroid TLI and hybrid gridded-shell TLI-MMSI from the supplied research snapshot.
- Preserve production numerical headers and their variant differences.
- Add CMake, optional OpenMP/pure-MPI targets, independent numerical release checks, examples and CI definitions.
- Add English/Chinese documentation, canonical/public component mapping, physical-unit guidance, data manifests and reproduction limits.
- Replace workstation-specific script inputs with explicit environment configuration; add a portable shell-driver directory-creation branch and MATLAB-selected-compiler MEX build.
- Preserve MEX validation error identifiers by raising typed C++ gateway errors before handing the message to MATLAB.
- Separate source from archived result arrays and exclude build artifacts, global derived source models, manuscript drafts and generated figures.
- Apply the author-selected MIT license to the software.

This candidate has not been published remotely. Historical experiment arrays are not claimed as fresh runs of the candidate.
