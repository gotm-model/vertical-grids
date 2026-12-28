# vertical_grids

The vertical grids of a water column, made once at start-up: sigma layers, equal or zoomed
towards the bottom and the surface (the formula of Antoine Garapon), and the
terrain-following s-coordinates of ROMS and CROCO (Shchepetkin and McWilliams, 2005, 2009;
transformations 1 and 2, stretching functions 1, 2, 4 and 5). Each gives the layers as
fractions of the water depth, so that a time step only multiplies them by the depth; the
s-coordinates' interfaces are those of ROMS and CROCO for the same depth and elevation.

An add-on for GOTM and MBW: pure Fortran kernels (`src/vertical_grids.F90`) for many
columns at once, without state, and their C interface (`src/vertical_grids_c.F90`).

    cmake -S . -B build && cmake --build build && ctest --test-dir build
    pip install . && pytest

In Python (MBW): `vertical_grids.sigma_fractions(nz, ddl, ddu)`,
`vertical_grids.s_fractions(nz, h, hc, theta_s, theta_b, vtransform, vstretching)` and
`s_interfaces`, `s_levels`, `s_stretching` (for arrays of depths `h`); errors raise
`ValueError`. `tests/test_python.py` checks CROCO's stretching and interfaces of its Benguela
test case.

Options: `VERTICAL_GRIDS_REAL_KIND` (real32, real64; the kernels are bind(c)),
`VERTICAL_GRIDS_PYTHON` (set by pip), `VERTICAL_GRIDS_TESTS`. The Python package is always
real64.

In GOTM it is always built: `grid: method: analytical` (sigma layers) and
`grid: method: s_coordinate` with the settings in `grid: s_coordinate` (`hc`, `theta_s`,
`theta_b`, `vtransform`, `vstretching`); from Python also `gotm.grids` and
`gotm.Simulation(grid_fractions=...)`. The example `examples/gotm/s_coordinate` runs a
column on s-coordinates. GOTM's scientific documentation describes the coordinates (chapter
Mean flow, Vertical coordinates).

Licence: EUPL-1.2 (LICENSE). Status: beta.

<!-- SPDX-FileCopyrightText: 2026 Bolding & Bruggeman ApS -->
<!-- SPDX-License-Identifier: EUPL-1.2 -->
