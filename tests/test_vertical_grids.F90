program test_vertical_grids
   !! Unit tests (run with the model's tests: ctest -L vertical_grids). Seconds, no data from
   !! outside the repository: CROCO's stretching of its Benguela test case, CROCO's interfaces
   !! written out independently, sums, limits and the error codes.
   use vertical_grids
   use vertical_grids_kinds, only: rk
   implicit none
   integer :: failures = 0

   call test_sigma()
   call test_croco_benguela()
   call test_fractions_and_errors()
   if (failures > 0) then
      write (*, '(i0, a)') failures, ' test(s) FAILED'
      error stop 1
   end if
   write (*, '(a)') 'all tests passed'

contains

   subroutine check(ok, what)
      logical,          intent(in) :: ok
      character(len=*), intent(in) :: what
      if (ok) then
         write (*, '(a, a)') '  ok    ', what
      else
         write (*, '(a, a)') '  FAIL  ', what
         failures = failures + 1
      end if
   end subroutine check

   subroutine test_sigma()
      real(rk) :: ga(0:30), d(30)
      integer  :: k
      ga = sigma_interfaces(30, 0._rk, 0._rk)
      call check(ga(0) == 0._rk .and. abs(ga(30) - 1._rk) < 1e-12_rk, 'equal sigma: 0 to 1')
      call check(all(abs(ga(1:30) - ga(0:29) - 1._rk/30) < 1e-14_rk), 'equal sigma: equal layers')
      ga = sigma_interfaces(30, 0.5_rk, 1.5_rk)
      call check(abs(ga(30) - 1._rk) < 1e-14_rk .and. all(ga(1:30) > ga(0:29)), 'zoomed sigma: 0 to 1, increasing')
      call check(ga(30) - ga(29) < ga(1) - ga(0), 'zoomed sigma: ddu > ddl thins the surface layer more')
      d = zoomed_sigma(30, 0.5_rk, 1.5_rk)
      call check(abs(sum(d) - 1._rk) < 1e-14_rk, 'zoomed_sigma sums to 1')
      do k=1,30
         if (abs(d(k) - (ga(k) - ga(k-1))) > 1e-14_rk) exit
      end do
      call check(k == 31, 'zoomed_sigma = differences of sigma_interfaces')
   end subroutine test_sigma

   subroutine test_croco_benguela()
      ! CROCO's Cs_r of its Benguela test case (croco_ini.nc: 32 levels, theta_s 7, theta_b 2,
      ! hc 200 m, Vtransform 2, Vstretching 4 = NEW_S_COORD); from MBW's tests
      real(rk), parameter :: cs_r(32) = (/ &
         -0.9638900885393871_rk, -0.8823762954873249_rk, -0.7925026950592067_rk, -0.6993572097738946_rk, &
         -0.6075122741282495_rk, -0.5205092289425975_rk, -0.4407093721583079_rk, -0.3693914575862339_rk, &
         -0.30697055929697653_rk, -0.25324621220472276_rk, -0.20762683587554862_rk, -0.16930805737659363_rk, &
         -0.13740156932727746_rk, -0.11102067428950442_rk, -0.089331997223513_rk, -0.07158282001634893_rk, &
         -0.057112000850029605_rk, -0.045350565508661914_rk, -0.03581631859651637_rk, -0.02810541343860699_rk, &
         -0.021882765878924654_rk, -0.016872453078725216_rk, -0.012848736486390061_rk, -0.009628023689836862_rk, &
         -0.0070618834890457905_rk, -0.005031111728484579_rk, -0.0034407830853980343_rk, &
         -0.0022161960030393055_rk, -0.0012996108384935201_rk, -0.0006476863396893722_rk, &
         -0.00022953129704983072_rk, -2.5303324553926907e-05_rk /)
      real(rk) :: s(0:32), c(32), sw(0:32, 3), h(3), sc, csrf, cs, ref
      integer  :: ierr, k, i
      logical  :: ok
      call s_levels(32, 4, S_AT_R, s, ierr)
      c = s_stretching(s(1:32), 7._rk, 2._rk, 4)
      call check(ierr == S_OK .and. maxval(abs(c - cs_r)) < 1e-15_rk, 'CROCO Benguela: Cs_r')
      h = (/10._rk, 200._rk, 5000._rk/)
      call s_interfaces(32, 3, h, 200._rk, 7._rk, 2._rk, 2, 4, sw, ierr)
      ok = ierr == S_OK
      do i=1,3            ! CROCO's set_depth with NEW_S_COORD, written out (zeta = 0)
         do k=0,32
            sc = real(k - 32, rk)/32
            csrf = (1._rk - cosh(7._rk*sc))/(cosh(7._rk) - 1._rk)
            cs = (exp(2._rk*csrf) - 1._rk)/(1._rk - exp(-2._rk))
            ref = h(i)*(200._rk*sc + h(i)*cs)/(200._rk + h(i))
            ok = ok .and. abs(h(i)*sw(k,i) - ref) < 1e-12_rk*5000
         end do
      end do
      call check(ok, 'CROCO Benguela: z_w')
   end subroutine test_croco_benguela

   subroutine test_fractions_and_errors()
      real(rk) :: h(7), dsw(20, 7), sw(0:10, 1), s(0:10)
      integer  :: ierr, vt, vs, i
      logical  :: ok
      h = (/(5._rk + 16.5_rk*i, i=0,6)/)
      ok = .true.
      do vt=1,2
         do vs=1,5
            if (vs == 3) cycle
            call s_fractions(20, 7, h, 5._rk, 5._rk, merge(0.4_rk, 2._rk, vs == 1), vt, vs, dsw, ierr)
            ok = ok .and. ierr == S_OK .and. all(dsw > 0._rk) .and. all(abs(sum(dsw, 1) - 1._rk) < 1e-13_rk)
         end do
      end do
      call check(ok, 's_fractions: positive, summing to 1 (vtransform 1, 2; vstretching 1, 2, 4, 5)')
      call s_interfaces(10, 1, (/20._rk/), 10._rk, 7._rk, 2._rk, 2, 1, sw, ierr)
      call check(ierr == S_NOT_MONOTONIC, 'vstretching 1 with theta_b > 1: not monotonic')
      call s_interfaces(10, 1, (/20._rk/), 10._rk, 7._rk, 2._rk, 2, 3, sw, ierr)
      call check(ierr == S_BAD_VSTRETCHING, 'vstretching 3: an error')
      call s_interfaces(10, 1, (/20._rk/), 10._rk, 7._rk, 2._rk, 3, 4, sw, ierr)
      call check(ierr == S_BAD_VTRANSFORM, 'vtransform 3: an error')
      call s_interfaces(10, 1, (/20._rk/), 50._rk, 7._rk, 0._rk, 1, 4, sw, ierr)
      call check(ierr == S_NEGATIVE_LAYER, 'vtransform 1 with hc > h: negative layers')
      call s_interfaces(10, 1, (/0._rk/), 5._rk, 7._rk, 2._rk, 2, 4, sw, ierr)
      call s_levels(10, 4, S_AT_W, s, ierr)
      call check(all(sw(:,1) == s), 'dry column (h <= 0): S = s')
      call s_levels(10, 5, S_AT_W, s, ierr)
      call check(s(0) == -1._rk .and. s(10) == 0._rk .and. all(s(1:10) > s(0:9)), 'vstretching 5: s levels -1 to 0')
   end subroutine test_fractions_and_errors

end program test_vertical_grids

! SPDX-FileCopyrightText: 2026 Bolding & Bruggeman ApS
! SPDX-License-Identifier: EUPL-1.2
