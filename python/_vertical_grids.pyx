# cython: language_level=3
"""The bind(c) interface of vertical_grids (src/vertical_grids_c.F90) for numpy arrays."""
cimport numpy as cnp
import numpy as np

cnp.import_array()

cdef enum:
    NSTR = 256

cdef extern void vertical_grids_c_sigma_interfaces(int nz, double ddl, double ddu, double* ga)
cdef extern void vertical_grids_c_zoomed_sigma(int nz, double ddl, double ddu, double* d)
cdef extern int vertical_grids_c_s_levels(int nz, int vstretching, int at, double* s)
cdef extern int vertical_grids_c_s_stretching(int n, const double* s, double theta_s, double theta_b,
                                              int vstretching, double* c)
cdef extern int vertical_grids_c_s_interfaces(int nz, int ncol, const double* h, double hc, double theta_s,
                                              double theta_b, int vtransform, int vstretching, double* sw)
cdef extern void vertical_grids_c_error_message(int ierr, char* message, int nstr)


def error_message(int ierr):
    cdef char m[NSTR]
    vertical_grids_c_error_message(ierr, m, NSTR)
    return m.decode()


def sigma_interfaces(int nz, double ddl, double ddu):
    cdef cnp.ndarray[double, ndim=1, mode="c"] ga = np.empty(nz + 1)
    vertical_grids_c_sigma_interfaces(nz, ddl, ddu, &ga[0])
    return ga


def zoomed_sigma(int nz, double ddl, double ddu):
    cdef cnp.ndarray[double, ndim=1, mode="c"] d = np.empty(nz)
    vertical_grids_c_zoomed_sigma(nz, ddl, ddu, &d[0])
    return d


def s_levels(int nz, int vstretching, int at):
    cdef cnp.ndarray[double, ndim=1, mode="c"] s = np.zeros(nz + 1)
    ierr = vertical_grids_c_s_levels(nz, vstretching, at, &s[0])
    return ierr, (s if at == 0 else s[1:])


def s_stretching(const double[::1] s not None, double theta_s, double theta_b, int vstretching):
    cdef cnp.ndarray[double, ndim=1, mode="c"] c = np.empty(s.shape[0])
    if s.shape[0] == 0:
        return 0, c
    ierr = vertical_grids_c_s_stretching(s.shape[0], &s[0], theta_s, theta_b, vstretching, &c[0])
    return ierr, c


def s_interfaces(int nz, const double[::1] h not None, double hc, double theta_s, double theta_b,
                 int vtransform, int vstretching):
    """Returns (ierr, S) with S of shape (ncol, nz + 1)."""
    cdef int ncol = h.shape[0]
    cdef cnp.ndarray[double, ndim=2, mode="c"] sw = np.zeros((max(ncol, 1), nz + 1))
    if ncol == 0:
        return 0, sw[:0]
    ierr = vertical_grids_c_s_interfaces(nz, ncol, &h[0], hc, theta_s, theta_b, vtransform, vstretching,
                                         &sw[0, 0])
    return ierr, sw

# SPDX-FileCopyrightText: 2026 Bolding & Bruggeman ApS
# SPDX-License-Identifier: EUPL-1.2
