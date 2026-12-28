"""The Python package (pip install . && pytest): CROCO's s-coordinates of its Benguela test
case, the stretching functions and their errors, and sigma layers as MBW computes them."""
import numpy as np
import pytest

import vertical_grids

# CROCO's Cs_r of the Benguela test case (croco_ini.nc: 32 levels, theta_s 7, theta_b 2, hc
# 200 m, Vtransform 2, Vstretching 4 = CROCO's NEW_S_COORD); from MBW's tests
CROCO_BENGUELA_CS_R = [
    -0.9638900885393871, -0.8823762954873249, -0.7925026950592067, -0.6993572097738946,
    -0.6075122741282495, -0.5205092289425975, -0.4407093721583079, -0.3693914575862339,
    -0.30697055929697653, -0.25324621220472276, -0.20762683587554862, -0.16930805737659363,
    -0.13740156932727746, -0.11102067428950442, -0.089331997223513, -0.07158282001634893,
    -0.057112000850029605, -0.045350565508661914, -0.03581631859651637, -0.02810541343860699,
    -0.021882765878924654, -0.016872453078725216, -0.012848736486390061, -0.009628023689836862,
    -0.0070618834890457905, -0.005031111728484579, -0.0034407830853980343,
    -0.0022161960030393055, -0.0012996108384935201, -0.0006476863396893722,
    -0.00022953129704983072, -2.5303324553926907e-05,
]


def croco_z_w(h, zeta, hc, theta_s, theta_b, nz):
    """CROCO's set_depth with NEW_S_COORD, written out independently"""
    out = []
    for k in range(nz + 1):
        sc = (k - nz) / nz
        csrf = (1.0 - np.cosh(theta_s * sc)) / (np.cosh(theta_s) - 1.0)
        cs = (np.exp(theta_b * csrf) - 1.0) / (1.0 - np.exp(-theta_b))
        z0 = (hc * sc + h * cs) / (hc + h)
        out.append(zeta + (zeta + h) * z0)
    return np.array(out)


def test_croco_benguela():
    s_r = vertical_grids.s_levels(32, 4, at="r")
    np.testing.assert_allclose(s_r, (np.arange(1, 33) - 32.5) / 32, rtol=0.0, atol=1e-15)
    np.testing.assert_allclose(vertical_grids.s_stretching(s_r, 7.0, 2.0, 4), CROCO_BENGUELA_CS_R, rtol=0.0, atol=1e-15)
    h = np.array([10.0, 75.0, 200.0, 1000.0, 5000.0])
    S = vertical_grids.s_interfaces(32, h, 200.0, 7.0, 2.0)
    assert S.shape == (33, 5)
    for zeta in (0.0, 0.7, -0.4):
        ref = croco_z_w(h, zeta, 200.0, 7.0, 2.0, 32)
        np.testing.assert_allclose(zeta + (zeta + h) * S, ref, rtol=0.0, atol=1e-12 * h.max())
        # thicknesses from the bathymetric depth, scaled with the water depth (as GOTM does)
        hn = vertical_grids.s_fractions(32, h, 200.0, 7.0, 2.0) * (h + zeta)
        zw = -h + np.concatenate([np.zeros((1, h.size)), np.cumsum(hn, axis=0)])
        np.testing.assert_allclose(zw, ref, rtol=0.0, atol=1e-11 * h.max())


def test_stretching_and_errors():
    s = np.linspace(-1.0, 0.0, 21)
    for vstretching, theta_s, theta_b in ((1, 5.0, 0.4), (2, 7.0, 2.0), (4, 7.0, 2.0), (4, 0.0, 0.0), (5, 7.0, 2.0)):
        c = vertical_grids.s_stretching(s, theta_s, theta_b, vstretching)
        assert c[0] == pytest.approx(-1.0, abs=1e-14) and c[-1] == pytest.approx(0.0, abs=1e-14)
        assert (np.diff(c) > 0.0).all()
    sw = vertical_grids.s_levels(10, 5)
    assert (sw[0], sw[-1]) == (-1.0, 0.0) and (np.diff(sw) > 0.0).all()
    h = np.linspace(5.0, 104.0, 7)
    for vtransform in (1, 2):
        for vstretching in (1, 2, 4, 5):
            theta_b = 0.4 if vstretching == 1 else 2.0
            f = vertical_grids.s_fractions(20, h, 5.0, 5.0, theta_b, vtransform, vstretching)
            np.testing.assert_allclose(f.sum(axis=0), 1.0, rtol=1e-14)
            assert (f > 0.0).all()
    with pytest.raises(ValueError, match="not monotonic"):   # theta_b > 1 with vstretching 1
        vertical_grids.s_interfaces(10, 20.0, 10.0, theta_b=2.0, vstretching=1)
    with pytest.raises(ValueError, match="vstretching"):
        vertical_grids.s_interfaces(10, 20.0, 10.0, vstretching=3)
    with pytest.raises(ValueError, match="vtransform"):
        vertical_grids.s_interfaces(10, 20.0, 10.0, vtransform=3)
    with pytest.raises(ValueError, match="hc must not exceed"):   # vtransform 1 needs hc <= h
        vertical_grids.s_interfaces(10, h, 50.0, theta_s=7.0, vtransform=1)
    assert (vertical_grids.s_interfaces(4, [-1.0, 0.0], 5.0) == vertical_grids.s_levels(4)[:, None]).all()   # dry: S = s


def test_sigma_as_mbw():
    """sigma_fractions as MBW's calculate_sigma (NumPy), to rounding"""
    for nz, ddl, ddu in ((10, 0.0, 0.0), (30, 0.0, 1.5), (25, 1.0, 1.0), (7, 2.0, 0.0)):
        ga = np.linspace(0.0, 1.0, nz + 1)
        if ddl > 0.0 or ddu > 0.0:
            ga[1:-1] = (np.tanh((ddl + ddu) * ga[1:-1] - ddl) + np.tanh(ddl)) / (np.tanh(ddl) + np.tanh(ddu))
        np.testing.assert_allclose(vertical_grids.sigma_fractions(nz, ddl, ddu), np.diff(ga), rtol=0.0, atol=1e-15)
        assert vertical_grids.sigma_interfaces(nz, ddl, ddu)[0] == 0.0


def test_zoomed_sigma():
    for nz in (10, 30):
        assert (vertical_grids.zoomed_sigma(nz) == 1.0 / nz).all()   # exactly, without zooming
    np.testing.assert_allclose(vertical_grids.zoomed_sigma(25, 1.0, 1.0), vertical_grids.sigma_fractions(25, 1.0, 1.0),
                               rtol=0.0, atol=1e-15)

# SPDX-FileCopyrightText: 2026 Bolding & Bruggeman ApS
# SPDX-License-Identifier: EUPL-1.2
