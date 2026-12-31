program test_xc
use, intrinsic :: ieee_arithmetic, only: ieee_value, ieee_quiet_nan
use types, only: dp
use constants, only: pi
use xc, only: xc_vwn3, xc_vwn2, xc_pz, xc_pz2
implicit none

real(dp), parameter :: c_light = 137.0359895_dp

call check_nonpositive_guards()
call check_rlda_small_beta()
call check_rlda_continuity()
call check_rlda_thermodynamics()

contains

subroutine check_nonpositive_guards()
real(dp) :: bad(5), exc(5), vxc(5), nan_val
integer :: i

nan_val = ieee_value(0.0_dp, ieee_quiet_nan)
bad = [0.0_dp, -1.0_dp, tiny(1.0_dp), 0.5_dp * tiny(1.0_dp), nan_val]

exc = 1.0_dp
vxc = 1.0_dp
call xc_vwn3(5, bad, .false., c_light, exc, vxc)
if (any(.not. (abs(exc) <= 0.0_dp)) .or. any(.not. (abs(vxc) <= 0.0_dp))) &
    error stop "xc_vwn3 nonrel guard failed"

exc = 1.0_dp
vxc = 1.0_dp
call xc_vwn3(5, bad, .true., c_light, exc, vxc)
if (any(.not. (abs(exc) <= 0.0_dp)) .or. any(.not. (abs(vxc) <= 0.0_dp))) &
    error stop "xc_vwn3 rel guard failed"

do i = 1, 5
    exc(i) = 1.0_dp
    vxc(i) = 1.0_dp
    call xc_vwn2(bad(i), exc(i), vxc(i))
    if (.not. (abs(exc(i)) <= 0.0_dp) .or. .not. (abs(vxc(i)) <= 0.0_dp)) &
        error stop "xc_vwn2 guard failed"

    exc(i) = 1.0_dp
    vxc(i) = 1.0_dp
    call xc_pz(bad(i), exc(i), vxc(i))
    if (.not. (abs(exc(i)) <= 0.0_dp) .or. .not. (abs(vxc(i)) <= 0.0_dp)) &
        error stop "xc_pz guard failed"

    vxc(i) = 1.0_dp
    call xc_pz2(bad(i), vxc(i))
    if (.not. (abs(vxc(i)) <= 0.0_dp)) &
        error stop "xc_pz2 guard failed"
end do
end subroutine check_nonpositive_guards

subroutine check_rlda_small_beta()
! Very small densities give tiny beta where the direct formula cancels.
! In the limit beta -> 0, RLDA must smoothly approach non-relativistic LDA:
!   exc_rel - exc_nr = ex * (R - 1) ~ - (2/3) * beta^2 * ex
!   vxc_rel - vxc_nr = Vx * (S - 1) ~ - beta^2 * Vx
real(dp) :: rho(3), exc_rel(3), vxc_rel(3), exc_nr(3), vxc_nr(3)
real(dp) :: ex, vx, beta, b2, r_ser, s_ser, d_exc, d_vxc, tol_e, tol_v
integer :: i

rho = [1.0e-30_dp, 1.0e-18_dp, 1.0e-6_dp]
call xc_vwn3(3, rho, .true., c_light, exc_rel, vxc_rel)
call xc_vwn3(3, rho, .false., c_light, exc_nr, vxc_nr)

do i = 1, 3
    if (.not. (abs(exc_rel(i)) <= huge(1.0_dp)) .or. &
            .not. (abs(vxc_rel(i)) <= huge(1.0_dp)) .or. &
            .not. (abs(exc_nr(i)) <= huge(1.0_dp)) .or. &
            .not. (abs(vxc_nr(i)) <= huge(1.0_dp))) &
        error stop "rlda small beta non-finite"
    ex = -3.0_dp / (4.0_dp * pi) * (3.0_dp * pi**2 * rho(i))**(1.0_dp / 3.0_dp)
    vx = 4.0_dp * ex / 3.0_dp
    beta = -4.0_dp * pi * ex / (3.0_dp * c_light)
    b2 = beta * beta
    r_ser = -(2.0_dp / 3.0_dp) * b2 + (2.0_dp / 5.0_dp) * b2**2
    s_ser = -b2 + (4.0_dp / 5.0_dp) * b2**2
    d_exc = exc_rel(i) - exc_nr(i)
    d_vxc = vxc_rel(i) - vxc_nr(i)
    tol_e = max(1.0e-12_dp * abs(ex * r_ser), 1.0e-14_dp * abs(exc_nr(i)))
    tol_v = max(1.0e-12_dp * abs(vx * s_ser), 1.0e-14_dp * abs(vxc_nr(i)))
    if (.not. (abs(d_exc - ex * r_ser) <= tol_e)) &
        error stop "rlda small beta exc mismatch"
    if (.not. (abs(d_vxc - vx * s_ser) <= tol_v)) &
        error stop "rlda small beta vxc mismatch"
end do
end subroutine check_rlda_small_beta

subroutine check_rlda_continuity()
! Check tight continuity of exc and vxc across the beta = 1e-2 crossover.
real(dp) :: beta_c, rho_c, rho(2), exc(2), vxc(2)

beta_c = 1.0e-2_dp
! beta = (3*pi^2*n)^(1/3) / c_light  =>  n = (beta * c_light)^3 / (3*pi^2)
rho_c = (beta_c * c_light)**3 / (3.0_dp * pi**2)
rho(1) = rho_c * (1.0_dp - 1.0e-13_dp)
rho(2) = rho_c * (1.0_dp + 1.0e-13_dp)

call xc_vwn3(2, rho, .true., c_light, exc, vxc)
if (.not. (abs(exc(2) - exc(1)) <= 1.0e-12_dp * abs(exc(1)))) &
    error stop "rlda exc discontinuity at beta=1e-2"
if (.not. (abs(vxc(2) - vxc(1)) <= 1.0e-12_dp * abs(vxc(1)))) &
    error stop "rlda vxc discontinuity at beta=1e-2"
end subroutine check_rlda_continuity

subroutine check_rlda_thermodynamics()
! Check Vxc = d(n * exc)/dn via central finite differences both below and above beta = 1e-2.
real(dp) :: rhos(3), r_pair(2), e_pair(2), v_pair(2), r0, h, e0(1), v0(1), v_num
integer :: i

rhos = [1.0e-3_dp, 0.1_dp, 1.0e4_dp]
do i = 1, 3
    r0 = rhos(i)
    h = 1.0e-6_dp * r0
    r_pair = [r0 - h, r0 + h]
    call xc_vwn3(1, [r0], .true., c_light, e0, v0)
    call xc_vwn3(2, r_pair, .true., c_light, e_pair, v_pair)
    v_num = ((r0 + h) * e_pair(2) - (r0 - h) * e_pair(1)) / (2.0_dp * h)
    if (.not. (abs(v0(1) - v_num) <= 1.0e-8_dp * abs(v0(1)))) &
        error stop "rlda thermodynamic consistency failed"
end do
end subroutine check_rlda_thermodynamics

end program test_xc
