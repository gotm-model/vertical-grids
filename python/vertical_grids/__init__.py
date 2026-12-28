"""vertical_grids: the vertical grids of a water column, made once at start-up, as GOTM and
MBW build them: the Fortran kernels (src/vertical_grids.F90, bind(c)) for many columns at once,
arrays of float64

Each gives the layers as fractions of the water depth, bottom first, so that a time step only
multiplies them by the depth:

* :func:`sigma_interfaces`, :func:`sigma_fractions`: equidistant sigma layers, or zoomed
  towards the bottom (``ddl``) and the surface (``ddu``), as GOTM's ``grid: method: analytical``;
* :func:`s_levels`, :func:`s_stretching`, :func:`s_interfaces`, :func:`s_fractions`: the
  terrain-following s-coordinates of ROMS and CROCO, as GOTM's ``grid: method: s_coordinate``
  (`Shchepetkin & McWilliams 2005 <https://doi.org/10.1016/j.ocemod.2004.08.002>`_; the ROMS
  wiki's "Vertical S-coordinate").

The interfaces of the s-coordinates are ``z_w = zeta + (zeta + h) * S``, with the bathymetric
depth ``h`` and

* ``vtransform=1`` (Song & Haidvogel 1994): ``S = (hc * s + (h - hc) * C(s)) / h``;
* ``vtransform=2`` (Shchepetkin 2005, CROCO's ``NEW_S_COORD``):
  ``S = (hc * s + h * C(s)) / (hc + h)``.

The fractions ``S[k+1] - S[k]`` follow from ``h`` (fixed); a layer's thickness is its fraction
times the water depth ``zeta + h``, so the interfaces are those of ROMS and CROCO for the same
``h`` and ``zeta``. The kernels keep no state.
"""

import numpy as np
import numpy.typing as npt

from . import _vertical_grids as _backend

__all__ = ["sigma_interfaces", "sigma_fractions", "zoomed_sigma", "s_levels", "s_stretching", "s_interfaces",
           "s_fractions"]

_AT = {"w": 0, "r": 1}


def _check(ierr: int):
    if ierr != 0:
        raise ValueError(_backend.error_message(ierr))


def sigma_interfaces(nz: int, ddl: float = 0.0, ddu: float = 0.0) -> np.ndarray:
    """Return the ``nz + 1`` interfaces of sigma layers, from 0 (bed) to 1 (surface):
    equidistant, or zoomed towards the bottom (``ddl``) and the surface (``ddu``) with the
    formula of Antoine Garapon. As GOTM's ``grid: method: analytical``, to the last bit.

    Args:
        nz: number of layers
        ddl: zooming towards the bottom (0: none, 2: strong)
        ddu: zooming towards the surface (0: none, 2: strong)
    """
    if nz < 1:
        raise ValueError(f"nz must be at least 1, not {nz}")
    return _backend.sigma_interfaces(int(nz), float(ddl), float(ddu))


def sigma_fractions(nz: int, ddl: float = 0.0, ddu: float = 0.0) -> np.ndarray:
    """Return the ``nz`` layer thicknesses as fractions of the water depth (bottom first) of
    :func:`sigma_interfaces`: the layers of GOTM's ``grid: method: analytical``."""
    return np.diff(sigma_interfaces(nz, ddl, ddu))


def zoomed_sigma(nz: int, ddl: float = 0.0, ddu: float = 0.0) -> np.ndarray:
    """Return the ``nz`` layer thicknesses as fractions of the water depth (bottom first):
    exactly ``1/nz`` without zooming, else the differences of :func:`sigma_interfaces`. The
    background of GOTM's adaptive coordinates; :func:`sigma_fractions` is GOTM's
    ``analytical`` grid, whose equal layers differ from ``1/nz`` in the last bits (its
    interfaces are sums of ``1/nz``)."""
    if nz < 1:
        raise ValueError(f"nz must be at least 1, not {nz}")
    return _backend.zoomed_sigma(int(nz), float(ddl), float(ddu))


def s_levels(nz: int, vstretching: int = 4, at: str = "w") -> np.ndarray:
    """Return the s coordinate of ROMS and CROCO, from -1 (bottom) to 0 (surface):
    equidistant, except with ``vstretching=5`` (quadratic, Souza et al. 2015).

    Args:
        nz: number of layers
        vstretching: stretching function (1, 2, 4 or 5)
        at: ``"w"`` for the ``nz + 1`` interfaces, ``"r"`` for the ``nz`` layer centres
    """
    if at not in _AT:
        raise ValueError(f"at must be 'w' or 'r', not {at!r}")
    ierr, s = _backend.s_levels(int(nz), int(vstretching), _AT[at])
    _check(ierr)
    return s


def s_stretching(s: npt.ArrayLike, theta_s: float, theta_b: float, vstretching: int = 4) -> np.ndarray:
    """Return the stretching function C(s) of ROMS and CROCO, from -1 (bottom) to 0
    (surface), as ROMS's ``set_scoord``.

    Args:
        s: s coordinate(s), between -1 and 0
        theta_s: surface control parameter (0-10 with vstretching 2, 4, 5)
        theta_b: bottom control parameter (0-1 with vstretching 1, 0-4 with 4, 5)
        vstretching: 1 (Song & Haidvogel 1994), 2 (Shchepetkin 2005), 4 (Shchepetkin 2010,
            CROCO's ``NEW_S_COORD``) or 5 (Souza et al. 2015)
    """
    s = np.asarray(s, dtype=float)
    ierr, c = _backend.s_stretching(np.ascontiguousarray(s.ravel()), float(theta_s), float(theta_b),
                                 int(vstretching))
    _check(ierr)
    return c.reshape(s.shape)


def s_interfaces(nz: int, h: npt.ArrayLike, hc: float, theta_s: float = 7.0, theta_b: float = 2.0,
                 vtransform: int = 2, vstretching: int = 4) -> np.ndarray:
    """Return the scaled interface positions ``S`` of ROMS's and CROCO's s-coordinates, shape
    ``(nz + 1,) + h.shape``, -1 at the bottom and 0 at the surface:
    ``z_w = zeta + (zeta + h) * S``. Where ``h <= 0``, ``S = s``.

    Args:
        nz: number of layers
        h: bathymetric depth(s) (m)
        hc: critical depth (m): above it the layers are close to equidistant in z
        theta_s: surface control parameter
        theta_b: bottom control parameter
        vtransform: transformation equation, 1 or 2
        vstretching: stretching function, 1, 2, 4 or 5

    Raises:
        ValueError: for a wrong setting, a stretching that is not monotonic, or layers of zero
            or negative thickness (with ``vtransform=1`` when ``hc`` exceeds a depth)
    """
    if nz < 1:
        raise ValueError(f"nz must be at least 1, not {nz}")
    h = np.asarray(h, dtype=float)
    ierr, sw = _backend.s_interfaces(int(nz), np.ascontiguousarray(h.ravel()), float(hc), float(theta_s),
                                  float(theta_b), int(vtransform), int(vstretching))
    _check(ierr)
    return np.ascontiguousarray(sw.T).reshape((nz + 1,) + h.shape)


def s_fractions(nz: int, h: npt.ArrayLike, hc: float, theta_s: float = 7.0, theta_b: float = 2.0,
                vtransform: int = 2, vstretching: int = 4) -> np.ndarray:
    """Return the layers of ROMS's and CROCO's s-coordinates as fractions of the water depth,
    shape ``(nz,) + h.shape``, bottom first, summing to 1 (:func:`s_interfaces`). With
    ``h`` GOTM's ``depth``, these are the layers of its ``grid: method: s_coordinate``."""
    S = s_interfaces(nz, h, hc, theta_s, theta_b, vtransform, vstretching)
    return S[1:] - S[:-1]

# SPDX-FileCopyrightText: 2026 Bolding & Bruggeman ApS
# SPDX-License-Identifier: EUPL-1.2
