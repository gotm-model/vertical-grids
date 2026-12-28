---
title: "Vertical grids"
subtitle: "An extension of GOTM (beta) – the vertical grids of a water column made at start-up, zoomed sigma layers and the s-coordinates of ROMS and CROCO"
author: "the GOTM developers (Bolding & Bruggeman ApS)"
date: "December 2026"
---

# What it does

The layers of a water column, made once: sigma layers and the s-coordinates of ROMS and CROCO

## Where a column is resolved

- A column has to resolve the surface (wind, heat), the bed (bottom boundary layer) and a thermocline in between
- Equal sigma layers in a deep column: a thick surface layer
- 3D models (ROMS, CROCO) use s-coordinates: a GOTM column with the same layers compares directly with them
- One code for GOTM and MBW: pure kernels, many columns at once, no state

::: notes
The coordinate decides the resolution. In a column there is no pressure gradient error and no advection through the coordinate surfaces, so it is only resolution, and consistency with the 3D model the column is compared with.
:::

## How it works

- Interfaces as fractions of the water depth: z_k = zeta + (zeta + H) S_k, made once from the bathymetric depth H
- Sigma: equal, or zoomed to bottom and surface (ddl, ddu; Garapon's tanh formula)
- s-coordinates: S = (hc s + H C(s)) / (hc + H) (vtransform 2; 1: Song and Haidvogel), stretching C(s) of ROMS 1, 2, 4, 5 (theta_s, theta_b)
- Shallower than hc: close to sigma; deeper: stretched, with surface layers of about hc/N
- Checks: monotonic stretching, positive layers (vtransform 1 needs hc <= H)

::: notes
The kernels reproduce CROCO's stretching of its Benguela case to rounding. A time step only multiplies the fractions by the water depth, so the interfaces are exactly those of ROMS and CROCO for the same depth and elevation.
:::

# Example

A stratified 100 m column, wind and cooling, on 30 s-coordinate layers

## The mixed layer deepens through thin surface layers

![](../../examples/gotm/s_coordinate/s_coordinate.png)

::: notes
hc 10 m, theta_s 5, theta_b 1: the surface layers are 0.3 m, the bottom layer 9 m. In four days the mixed layer deepens to about 30 m. The script checks GOTM's layers against the Python package, to the precision of the output.
:::

# Using it

In GOTM and MBW

## In GOTM and MBW

- GOTM: always built; grid: method: s_coordinate, settings in grid: s_coordinate (hc, theta_s, theta_b, vtransform, vstretching); analytical uses the same kernels
- Python: gotm.grids, or the package vertical_grids (pip install): sigma_fractions, s_fractions, s_interfaces for arrays of depths
- Any fractions to a run without a file: gotm.Simulation(grid_fractions=...) with method file_sigma
- MBW builds its grids with the package

::: notes
The theory is in GOTM's scientific documentation, chapter Mean flow, Vertical coordinates.
:::

## Examples {.generated}

- **GOTM**: a 100 m stratified column stirred by wind and cooled at the surface for four days on 30 s-coordinate layers (hc 10 m, theta_s 5, theta_b 1): the mixed layer deepens to about 30 m through layers that are 0.3 m thin at the surface; s_coordinate.py runs it, checks GOTM's layers against vertical_grids.s_fractions and draws the figure (`examples/gotm/s_coordinate`, compared with `examples/gotm/s_coordinate/reference.json`)

## Facts {.generated}

| | |
|---|---|
| Repository | https://github.com/gotm-model/vertical-grids |
| Kind | extension: a process of the model's own physics |
| Models | GOTM |
| Status | beta |
| Licence | EUPL-1.2 |
| Maintainer | the GOTM developers (Bolding & Bruggeman ApS) |
| Tests | `ctest -L vertical_grids` |
| Documentation | README.md, docs/vertical_grids.md (a chapter of the scientific documentation) |
