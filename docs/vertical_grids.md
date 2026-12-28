(sec:vertical_gridsIntro)=
# Vertical grids
## Introduction

The layers of a water column of depth \(D\) are fractions of it: interfaces
\(\gamma_k\) from \(-1\) (bed) to 0 (surface) give the thicknesses
\(h_k = (\gamma_k-\gamma_{k-1})D\). The kernels make the \(\gamma_k\) once at start-up, so
that a time step only scales the fractions with the water depth.

Sigma layers are equal, or zoomed towards the bottom (\(d_l\)) and the surface (\(d_u\))
with the formula of Antoine Garapon,

\begin{equation}
\label{vertical_grids_zooming}
\gamma_k = \frac{\tanh\left( (d_l+d_u)\,\frac{k}{N}-d_l\right) + \tanh(d_l)}
{\tanh(d_l)+\tanh(d_u)} - 1
\point
\end{equation}

The s-coordinates of ROMS and CROCO [@ShchepetkinMcWilliams05; @ShchepetkinMcWilliams09]
put the interfaces at \(z_k = \zeta + (\zeta+H) S_k\) for the bathymetric depth \(H\), with
\(S_k = (h_c s_k + (H-h_c) C(s_k))/H\) (transformation 1) or
\(S_k = (h_c s_k + H C(s_k))/(h_c+H)\) (transformation 2), the critical depth \(h_c\), the s
levels \(s_k\) from \(-1\) to 0 and a stretching function \(C(s)\) (ROMS's 1, 2, 4 and 5).
GOTM's scientific documentation describes them in full (chapter Mean flow, Vertical
coordinates), with the doc comments of the kernels that follow here.

<!-- SPDX-FileCopyrightText: 2026 Bolding & Bruggeman ApS -->
<!-- SPDX-License-Identifier: EUPL-1.2 -->
