module vertical_grids_c
   !! C interface to the kernels of [[vertical_grids]], for Python hosts: the package
   !! `vertical_grids` of this repository, and GOTM's `gotm.grids`. The kernels keep no state,
   !! so they may be called at any time. Reals are of kind [[vertical_grids_kinds]]: C's
   !! double for Python (`VERTICAL_GRIDS_REAL_KIND real64`).
   use, intrinsic :: iso_c_binding, only: c_int, c_char, c_null_char
   use vertical_grids_kinds, only: rk
   use vertical_grids

   implicit none
   private

contains

   subroutine vertical_grids_c_sigma_interfaces(nz, ddl, ddu, ga) bind(c)
      !! The interfaces (0 at the bed, 1 at the surface) of sigma layers, zoomed with `ddl`,
      !! `ddu` ([[sigma_interfaces]])
      integer(c_int), value, intent(in) :: nz
         !! number of layers
      real(rk), value, intent(in)       :: ddl, ddu
         !! zooming towards bottom and surface
      real(rk), intent(out)             :: ga(0:nz)
         !! the interfaces
      ga = sigma_interfaces(nz, ddl, ddu)
   end subroutine

   subroutine vertical_grids_c_zoomed_sigma(nz, ddl, ddu, d) bind(c)
      !! The fractions of sigma layers zoomed with `ddl`, `ddu`, exactly `1/nz` without zooming
      !! ([[zoomed_sigma]], the background of the adaptive coordinates)
      integer(c_int), value, intent(in) :: nz
         !! number of layers
      real(rk), value, intent(in)       :: ddl, ddu
         !! zooming towards bottom and surface
      real(rk), intent(out)             :: d(nz)
         !! the fractions
      d = zoomed_sigma(nz, ddl, ddu)
   end subroutine

   function vertical_grids_c_s_levels(nz, vstretching, at, s) result(ierr) bind(c)
      !! The s levels of ROMS and CROCO ([[s_levels]]); `at` 0: the `nz+1` interfaces,
      !! 1: the `nz` layer centres (in `s(1:nz)`)
      integer(c_int), value, intent(in) :: nz, vstretching, at
         !! number of layers, stretching function, where
      real(rk), intent(inout)           :: s(0:nz)
         !! the s levels
      integer(c_int) :: ierr
      integer :: ierr_
      call s_levels(nz, vstretching, at, s, ierr_)
      ierr = ierr_
   end function

   function vertical_grids_c_s_stretching(n, s, theta_s, theta_b, vstretching, c) result(ierr) bind(c)
      !! The stretching function \(C(s)\) of ROMS and CROCO ([[s_stretching]])
      integer(c_int), value, intent(in) :: n
         !! number of values
      real(rk), intent(in)              :: s(n)
         !! s coordinates
      real(rk), value, intent(in)       :: theta_s, theta_b
         !! surface and bottom control parameters
      integer(c_int), value, intent(in) :: vstretching
         !! stretching function
      real(rk), intent(out)             :: c(n)
         !! \(C(s)\)
      integer(c_int) :: ierr
      ierr = S_OK
      if (all(vstretching /= (/1, 2, 4, 5/))) then
         ierr = S_BAD_VSTRETCHING
         c = 0._rk
         return
      end if
      c = s_stretching(s, theta_s, theta_b, vstretching)
   end function

   function vertical_grids_c_s_interfaces(nz, ncol, h, hc, theta_s, theta_b, vtransform, vstretching, sw) &
            result(ierr) bind(c)
      !! The scaled interface positions \(S\) (\(-1\) at the bottom, 0 at the surface) of
      !! ROMS's and CROCO's s-coordinates for `ncol` bathymetric depths ([[s_interfaces]]);
      !! `sw` is (ncol, nz+1) in C order
      integer(c_int), value, intent(in) :: nz, ncol
         !! number of layers and columns
      real(rk), intent(in)              :: h(ncol)
         !! bathymetric depths (m)
      real(rk), value, intent(in)       :: hc, theta_s, theta_b
         !! critical depth (m), surface and bottom control parameters
      integer(c_int), value, intent(in) :: vtransform, vstretching
         !! transformation equation, stretching function
      real(rk), intent(out)             :: sw(0:nz, ncol)
         !! \(S\)
      integer(c_int) :: ierr
      integer :: ierr_
      call s_interfaces(nz, ncol, h, hc, theta_s, theta_b, vtransform, vstretching, sw, ierr_)
      ierr = ierr_
   end function

   subroutine vertical_grids_c_error_message(ierr, message, nstr) bind(c)
      !! The meaning of an error code of the s-coordinate kernels ([[s_error_message]])
      integer(c_int), value, intent(in)   :: ierr, nstr
         !! error code; length of `message`
      character(kind=c_char), intent(out) :: message(nstr)
         !! the message, null-terminated
      character(len=128) :: m
      integer :: i, n
      m = s_error_message(ierr)
      n = min(len_trim(m), nstr - 1)
      do i=1,n
         message(i) = m(i:i)
      end do
      message(n+1) = c_null_char
   end subroutine

end module vertical_grids_c

! SPDX-FileCopyrightText: 2026 Bolding & Bruggeman ApS
! SPDX-License-Identifier: EUPL-1.2
