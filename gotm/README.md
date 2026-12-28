# vertical_grids in GOTM

GOTM always builds vertical_grids (as airsea): its grids need it. GOTM has no adapter for
it; GOTM's own code calls the kernels:

- `src/meanflow/updategrid.F90`: `grid: method: analytical` (`sigma_interfaces`, to the last
  bit as GOTM always had it) and `grid: method: s_coordinate` (`s_fractions` of the depth
  `location: depth`, the settings in `grid: s_coordinate`, read in `src/gotm/gotm.F90`);
- `src/operators/vertical_adaptive.F90`: the background of the adaptive coordinates
  (`zoomed_sigma`);
- `python/gotm/_gotm.pyx` and `python/gotm/grids.py`: `gotm.grids` on the C interface of
  `src/vertical_grids_c.F90`, so that GOTM's Python package needs no second package.

**cmake/externals/vertical_grids.cmake**, included in GOTM's `CMakeLists.txt` before the
libraries:

```cmake
set(VERTICAL_GRIDS_REAL_KIND real64 CACHE STRING "Kind of the reals of vertical_grids: GOTM's" FORCE)
set(VERTICAL_GRIDS_TESTS ON CACHE BOOL "" FORCE)
externals_add(vertical_grids gotm-model/vertical-grids <full commit sha> ADDON NEEDED always)
```

and `vertical_grids::vertical_grids` linked to `gotm_operators`. Your own checkout during
development: `-DFETCHCONTENT_SOURCE_DIR_VERTICAL_GRIDS=<dir>`.

Check: all test cases bit-identical (`tools/regression.py`), `ctest -L vertical_grids`, the
library-only build (`GOTM_BUILD_LIBRARIES_ONLY`), and GOTM's Python tests
(`python/tests/test_grids.py`).
