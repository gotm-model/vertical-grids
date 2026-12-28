module vertical_grids
   !! Vertical grids of a water column, made once at start-up: pure kernels, for GOTM and MBW
   !! alike
   !!
   !! Each gives the layers of a column as fractions of its water depth (bottom first), so
   !! that a time step only multiplies them by the depth:
   !!
   !! - [[sigma_interfaces]], [[zoomed_sigma]]: equidistant sigma layers, or zoomed towards
   !!   the bottom (`ddl`) and the surface (`ddu`) with the formula of Antoine Garapon (GOTM's
   !!   `grid: method: analytical`);
   !! - [[s_levels]], [[s_stretching]], [[s_interfaces]], [[s_fractions]]: the terrain-following
   !!   s-coordinates of ROMS and CROCO
   !!   ([Shchepetkin and McWilliams, 2005](https://doi.org/10.1016/j.ocemod.2004.08.002);
   !!   [2009](https://doi.org/10.1016/j.jcp.2009.09.002); the ROMS wiki's "Vertical
   !!   S-coordinate"), as ROMS's `set_scoord` and `set_depth` (GOTM's
   !!   `grid: method: s_coordinate`).
   !!
   !! The s-coordinates put the interfaces at \(z_w = \zeta + (\zeta + h)\,S(s_w)\), with the
   !! bathymetric depth \(h\), the s levels \(s_w\) from \(-1\) (bottom) to 0 (surface) and the
   !! stretching \(C(s)\):
   !!
   !! - `vtransform` 1 (Song and Haidvogel 1994; CROCO without `NEW_S_COORD`):
   !!   \(S = (h_c s + (h - h_c) C)/h\), which needs \(h_c \le h\);
   !! - `vtransform` 2 (Shchepetkin 2005; CROCO's `NEW_S_COORD`): \(S = (h_c s + h C)/(h_c + h)\).
   !!
   !! The layer fractions \(S_k - S_{k-1}\) follow from \(h\) (fixed), and a layer's thickness
   !! is its fraction times the water depth \(\zeta + h\): the interfaces are those of ROMS
   !! and CROCO for the same \(h\) and \(\zeta\).
   !!
   !! Everything is `pure`, without module state; the kind of the reals is the host's
   !! ([[vertical_grids_kinds]]). GOTM builds its grids with them (`grid: method`), MBW and
   !! other Python hosts through the C interface [[vertical_grids_c]] (Python: the package
   !! `vertical_grids`; in GOTM also `gotm.grids`). They follow MBW's
   !! `vertical_coordinates.py` (`s_levels`, `s_stretching`, `SCoordinates`,
   !! `calculate_sigma`).
   !!
   !! ### Authors
   !! - Karsten Bolding (MBW's Python version and this port); the zooming by Antoine Garapon
   use vertical_grids_kinds, only: rk

   implicit none
   private

   public :: sigma_interfaces, zoomed_interfaces, zoomed_sigma
   public :: s_levels, s_stretching, s_interfaces, s_fractions, s_error_message

   integer, parameter, public :: S_AT_W = 0, S_AT_R = 1
      !! [[s_levels]]: at the `nz+1` interfaces (w points) or the `nz` layer centres (rho points)
   integer, parameter, public :: S_OK = 0, S_BAD_VTRANSFORM = 1, S_BAD_VSTRETCHING = 2, &
                                 S_NOT_MONOTONIC = 3, S_NEGATIVE_LAYER = 4, S_BAD_HC = 5, &
                                 S_TOO_FEW_LAYERS = 6
      !! Error codes of the s-coordinate kernels ([[s_error_message]])

contains

   pure function sigma_interfaces(nz, ddl, ddu) result(ga)
      !! The interfaces (0 at the bed, 1 at the surface) of sigma layers: equidistant if
      !! neither `ddl` nor `ddu` is positive, else zoomed ([[zoomed_interfaces]]). As
      !! `grid: method: analytical`, to the last bit.
      integer,  intent(in) :: nz
         !! number of layers
      real(rk), intent(in) :: ddl, ddu
         !! zooming towards bottom and surface (0: none, 2: strong)
      real(rk) :: ga(0:nz)
      integer  :: k
      if (ddu <= 0._rk .and. ddl <= 0._rk) then
         ga(0) = 0._rk
         do k=1,nz
            ga(k) = ga(k-1) + 1._rk/nz
         end do
      else
         ! as updategrid always had it, to the last bit: a scalar tanh (a vectorised tanh
         ! differs in the last bits)
         ga(0) = 0._rk
!GCC$ novector
         do k=1,nz
            ga(k) = tanh((ddl+ddu)*k/nz-ddl)+tanh(ddl)
            ga(k) = ga(k)/(tanh(ddl)+tanh(ddu))
         end do
      end if
   end function sigma_interfaces

   pure function zoomed_interfaces(nz, ddl, ddu) result(ga)
      !! The interfaces (0 at the bed, 1 at the surface) of sigma layers zoomed towards bottom
      !! and surface, from Antoine Garapon (ICCH, DK). Needs `ddl` or `ddu` > 0.
      integer,  intent(in) :: nz
         !! number of layers
      real(rk), intent(in) :: ddl, ddu
         !! zooming towards bottom and surface (0: none, 2: strong)
      real(rk) :: ga(0:nz)
      integer  :: k
      ga(0) = 0._rk
      do k=1,nz
         ga(k) = (tanh((ddl + ddu)*k/nz - ddl) + tanh(ddl))/(tanh(ddl) + tanh(ddu))
      end do
   end function zoomed_interfaces

   pure function zoomed_sigma(nz, ddl, ddu) result(d)
      !! Sigma fractions of the layers, zoomed towards bottom and surface (GOTM's and MBW's
      !! formula, from Antoine Garapon); equal if neither `ddl` nor `ddu` is positive
      integer,  intent(in) :: nz
         !! number of layers
      real(rk), intent(in) :: ddl, ddu
         !! zooming towards bottom and surface (0: none, 2: strong)
      real(rk) :: d(nz)
      real(rk) :: ga(0:nz)
      if (ddl <= 0._rk .and. ddu <= 0._rk) then
         d = 1._rk/nz
         return
      end if
      ga = zoomed_interfaces(nz, ddl, ddu)
      d = ga(1:nz) - ga(0:nz-1)
   end function zoomed_sigma

   pure subroutine s_levels(nz, vstretching, at, s, ierr)
      !! The s coordinate of ROMS and CROCO, from \(-1\) (bottom) to 0 (surface): equidistant,
      !! except with `vstretching` 5 (Souza et al. 2015: quadratic, as ROMS's `set_scoord`)
      integer,  intent(in)  :: nz
         !! number of layers
      integer,  intent(in)  :: vstretching
         !! stretching function (1, 2, 4 or 5)
      integer,  intent(in)  :: at
         !! `S_AT_W`: the `nz+1` interfaces (in `s(0:nz)`); `S_AT_R`: the `nz` layer
         !! centres (in `s(1:nz)`, `s(0)` is then not set)
      real(rk), intent(inout) :: s(0:nz)
         !! the s levels
      integer,  intent(out) :: ierr
         !! `S_OK`, or `S_BAD_VSTRETCHING`, `S_TOO_FEW_LAYERS`
      real(rk) :: n, k
      integer  :: i, i0
      ierr = S_OK
      if (all(vstretching /= (/1, 2, 4, 5/))) then
         ierr = S_BAD_VSTRETCHING
         return
      end if
      if (vstretching == 5 .and. nz < 2) then
         ierr = S_TOO_FEW_LAYERS
         return
      end if
      n = real(nz, rk)
      i0 = merge(0, 1, at == S_AT_W)
      do i=i0,nz
         k = real(i, rk)
         if (at /= S_AT_W) k = k - 0.5_rk
         if (vstretching /= 5) then
            s(i) = (k - n)/n
         else
            s(i) = -(k*k - 2._rk*k*n + k + n*n - n)/(n*n - n) - 0.01_rk*(k*k - k*n)/(1._rk - n)
         end if
      end do
      if (vstretching == 5 .and. at == S_AT_W) then
         s(0) = -1._rk
         s(nz) = 0._rk
      end if
   end subroutine s_levels

   elemental function s_stretching(s, theta_s, theta_b, vstretching) result(c)
      !! The stretching function \(C(s)\) of ROMS and CROCO, from \(-1\) (bottom) to 0
      !! (surface), as ROMS's `set_scoord`; `vstretching` 1 (Song and Haidvogel 1994),
      !! 2 (Shchepetkin 2005), 4 (Shchepetkin 2010, CROCO's `NEW_S_COORD`) or 5 (Souza et al.
      !! 2015: the function of 4 on the quadratic s levels of [[s_levels]]). Any other value
      !! gives \(C = s\): check `vstretching` first ([[s_levels]] does).
      real(rk), intent(in) :: s
         !! s coordinate, between \(-1\) and 0
      real(rk), intent(in) :: theta_s
         !! surface control parameter (0-10 with `vstretching` 2, 4, 5)
      real(rk), intent(in) :: theta_b
         !! bottom control parameter (0-1 with `vstretching` 1, 0-4 with 4, 5)
      integer,  intent(in) :: vstretching
         !! stretching function
      real(rk) :: c
      real(rk) :: ptheta, rtheta, csur, cbot, cweight
      select case (vstretching)
      case (1)
         if (theta_s == 0._rk) then
            c = s
         else
            ptheta = sinh(theta_s*s)/sinh(theta_s)
            rtheta = tanh(theta_s*(s + 0.5_rk))/(2._rk*tanh(0.5_rk*theta_s)) - 0.5_rk
            c = (1._rk - theta_b)*ptheta + theta_b*rtheta
         end if
      case (2)
         if (theta_s <= 0._rk) then
            c = s
         else
            csur = (1._rk - cosh(theta_s*s))/(cosh(theta_s) - 1._rk)
            if (theta_b <= 0._rk) then
               c = csur
            else
               cbot = -1._rk + sinh(theta_b*(s + 1._rk))/sinh(theta_b)
               cweight = (s + 1._rk)*(1._rk + (1._rk - (s + 1._rk)))   ! Aweight = Bweight = 1
               c = cweight*csur + (1._rk - cweight)*cbot
            end if
         end if
      case (4, 5)
         if (theta_s > 0._rk) then
            csur = (1._rk - cosh(theta_s*s))/(cosh(theta_s) - 1._rk)
         else
            csur = -s*s
         end if
         if (theta_b <= 0._rk) then
            c = csur
         else
            c = (exp(theta_b*csur) - 1._rk)/(1._rk - exp(-theta_b))
         end if
      case default
         c = s
      end select
   end function s_stretching

   pure subroutine s_interfaces(nz, ncol, h, hc, theta_s, theta_b, vtransform, vstretching, &
                                sw, ierr)
      !! The scaled interface positions \(S\) of ROMS's and CROCO's s-coordinates (\(-1\) at
      !! the bottom, 0 at the surface) for `ncol` bathymetric depths: \(z_w = \zeta + (\zeta + h) S\).
      !! Where \(h \le 0\) (dry land that can flood), \(S = s\).
      integer,  intent(in)  :: nz
         !! number of layers
      integer,  intent(in)  :: ncol
         !! number of columns
      real(rk), intent(in)  :: h(ncol)
         !! bathymetric depth (m)
      real(rk), intent(in)  :: hc
         !! critical depth (m): above it the layers are close to equidistant in z
      real(rk), intent(in)  :: theta_s, theta_b
         !! surface and bottom control parameters
      integer,  intent(in)  :: vtransform
         !! transformation equation (1 or 2)
      integer,  intent(in)  :: vstretching
         !! stretching function (1, 2, 4 or 5)
      real(rk), intent(out) :: sw(0:nz, ncol)
         !! \(S\) at the interfaces
      integer,  intent(out) :: ierr
         !! `S_OK` or an error code ([[s_error_message]]); with vtransform 1 `hc` must not
         !! exceed any positive `h`, and the layers must have positive thicknesses
      real(rk) :: s(0:nz), c(0:nz)
      integer  :: i
      sw = 0._rk
      if (vtransform /= 1 .and. vtransform /= 2) then
         ierr = S_BAD_VTRANSFORM
         return
      end if
      if (hc < 0._rk .or. (vtransform == 1 .and. hc == 0._rk)) then
         ierr = S_BAD_HC
         return
      end if
      call s_levels(nz, vstretching, S_AT_W, s, ierr)
      if (ierr /= S_OK) return
      c = s_stretching(s, theta_s, theta_b, vstretching)
      if (any(c(1:nz) - c(0:nz-1) <= 0._rk)) then
         ierr = S_NOT_MONOTONIC
         return
      end if
      do i=1,ncol
         if (h(i) <= 0._rk) then
            sw(:,i) = s
         else if (vtransform == 1) then
            sw(:,i) = (hc*s + (h(i) - hc)*c)/h(i)
         else
            sw(:,i) = (hc*s + h(i)*c)/(hc + h(i))
         end if
         if (any(sw(1:nz,i) - sw(0:nz-1,i) <= 0._rk)) ierr = S_NEGATIVE_LAYER
      end do
   end subroutine s_interfaces

   pure subroutine s_fractions(nz, ncol, h, hc, theta_s, theta_b, vtransform, vstretching, &
                               dsw, ierr)
      !! The layers of ROMS's and CROCO's s-coordinates as fractions of the water depth (bottom
      !! first, summing to 1), for `ncol` bathymetric depths ([[s_interfaces]])
      integer,  intent(in)  :: nz, ncol
         !! number of layers and of columns
      real(rk), intent(in)  :: h(ncol)
         !! bathymetric depth (m)
      real(rk), intent(in)  :: hc, theta_s, theta_b
         !! critical depth (m), surface and bottom control parameters
      integer,  intent(in)  :: vtransform, vstretching
         !! transformation equation (1, 2) and stretching function (1, 2, 4, 5)
      real(rk), intent(out) :: dsw(nz, ncol)
         !! the fractions
      integer,  intent(out) :: ierr
         !! `S_OK` or an error code ([[s_error_message]])
      real(rk) :: sw(0:nz, ncol)
      call s_interfaces(nz, ncol, h, hc, theta_s, theta_b, vtransform, vstretching, sw, ierr)
      dsw = sw(1:nz,:) - sw(0:nz-1,:)
   end subroutine s_fractions

   pure function s_error_message(ierr) result(message)
      !! The meaning of an error code of the s-coordinate kernels
      integer, intent(in) :: ierr
         !! the error code
      character(len=128) :: message
      select case (ierr)
      case (S_OK)
         message = ''
      case (S_BAD_VTRANSFORM)
         message = 'vtransform must be 1 or 2'
      case (S_BAD_VSTRETCHING)
         message = 'vstretching must be 1, 2, 4 or 5'
      case (S_NOT_MONOTONIC)
         message = 'the stretching (theta_s, theta_b) is not monotonic (vstretching 1 needs theta_b <= 1)'
      case (S_NEGATIVE_LAYER)
         message = 'layers of zero or negative thickness: with vtransform 1, hc must not exceed the depth'
      case (S_BAD_HC)
         message = 'hc must be positive (vtransform 1) or zero or positive (vtransform 2)'
      case (S_TOO_FEW_LAYERS)
         message = 'vstretching 5 needs at least 2 layers'
      case default
         message = 'unknown error'
      end select
   end function s_error_message

end module vertical_grids

! SPDX-FileCopyrightText: 2026 Bolding & Bruggeman ApS
! SPDX-License-Identifier: EUPL-1.2
