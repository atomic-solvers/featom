program test_mesh
use types, only: dp
use mesh, only: meshexp, meshexp_der, meshexp_der2, get_meshexp_pars, linspace
implicit none

real(dp), parameter :: tol = 1.0e-12_dp

call check_case(0.0_dp, 50.0_dp, 1.0e9_dp, 20)
call check_case(0.0_dp, 50.0_dp, 1.0e-9_dp, 20)
call check_case(0.0_dp, 50.0_dp, 1.0_dp, 20)
call check_case(1.0_dp, 10.0_dp, 1.0_dp + 1.0e-12_dp, 15)
call check_case(1.0_dp, 10.0_dp, 1.0_dp - 1.0e-12_dp, 15)
call check_case(0.0_dp, 50.0_dp, 1.0001_dp, 100)
call check_case(0.0_dp, 50.0_dp, 0.9999_dp, 100)
call check_case(0.0_dp, 50.0_dp, 1.0e200_dp, 10)
call check_extreme_small_a(0.0_dp, 50.0_dp, 1.0e-200_dp, 10)
call check_symmetry(0.0_dp, 50.0_dp, 1.0001_dp, 100)
call check_symmetry(0.0_dp, 50.0_dp, 1.0e9_dp, 20)
call check_n1()
call check_linspace()

contains

subroutine check_case(r0, r1, a, n)
real(dp), intent(in) :: r0, r1, a
integer, intent(in) :: n
real(dp) :: r(n + 1), rp(n + 1), rpp(n + 1)
real(dp) :: rmin, rmax, a_out, ratio, h, beta, b, factor, dr_expected, dr_actual, err
integer :: i, n_out

r = meshexp(r0, r1, a, n)
rp = meshexp_der(r0, r1, a, n)
rpp = meshexp_der2(r0, r1, a, n)

if (abs(r(1) - r0) > 0.0_dp .or. abs(r(n + 1) - r1) > 0.0_dp) &
    error stop "meshexp endpoints"
if (any(.not. (abs(r) <= huge(1.0_dp))) .or. &
        any(.not. (abs(rp) <= huge(1.0_dp))) .or. &
        any(.not. (abs(rpp) <= huge(1.0_dp)))) &
    error stop "meshexp non-finite value"
do i = 1, n
    if (.not. (r(i + 1) > r(i))) error stop "meshexp not strictly increasing"
end do
if (any(.not. (rp > 0.0_dp))) error stop "meshexp_der not positive"

call get_meshexp_pars(r, rmin, rmax, a_out, n_out)
if (abs(rmin - r0) > 0.0_dp .or. abs(rmax - r1) > 0.0_dp .or. n_out /= n) &
    error stop "get_meshexp_pars mismatch"
if (a < 1.0e12_dp .and. a > 1.0e-12_dp) then
    ratio = (r(n + 1) - r(n)) / (r(2) - r(1))
    if (abs(ratio - a) > 1.0e-9_dp * max(1.0_dp, a)) error stop "meshexp ratio mismatch"
    if (abs(a_out - ratio) > tol * max(1.0_dp, ratio)) error stop "get_meshexp_pars ratio"
end if

if (abs(a - 1.0_dp) < 1.0e-15_dp) then
    h = (r1 - r0) / real(n, dp)
    if (maxval(abs(rp - h)) > tol) error stop "uniform meshexp_der"
    if (maxval(abs(rpp)) > tol) error stop "uniform meshexp_der2"
else
    beta = log(a) / real(n - 1, dp)
    b = abs(beta)
    if (b < 0.7_dp) then
        factor = 2.0_dp * sinh(0.5_dp * b) * exp(-0.5_dp * b) / b
    else
        factor = (1.0_dp - exp(-b)) / b
    end if
    ! Exact exponential step identity:
    !   a > 1: R(i+1) - R(i) = R'(i+1) * (1 - exp(-beta)) / beta
    !   a < 1: R(i+1) - R(i) = R'(i)   * (1 - exp(beta))  / (-beta)
    do i = 1, n
        dr_actual = r(i + 1) - r(i)
        if (a > 1.0_dp) then
            dr_expected = rp(i + 1) * factor
        else
            dr_expected = rp(i) * factor
        end if
        err = abs(dr_actual - dr_expected)
        if (err > max(1.0e-12_dp * abs(dr_expected), &
                100.0_dp * epsilon(1.0_dp) * max(abs(r(i)), abs(r(i + 1))))) then
            error stop "meshexp_der step identity mismatch"
        end if
    end do
    ! Exact identity: R''(t) = beta * R'(t) with relative tolerance on each point
    do i = 1, n + 1
        if (abs(rpp(i) - beta * rp(i)) > 1.0e-13_dp * abs(beta * rp(i))) then
            error stop "meshexp_der2 != beta * meshexp_der"
        end if
    end do
end if
end subroutine check_case

subroutine check_symmetry(r0, r1, a, n)
! Reversing a -> 1/a reverses the mesh on [r0, r1]
real(dp), intent(in) :: r0, r1, a
integer, intent(in) :: n
real(dp) :: r_fwd(n + 1), r_rev(n + 1), rp_fwd(n + 1), rp_rev(n + 1)
integer :: i

r_fwd = meshexp(r0, r1, a, n)
r_rev = meshexp(r0, r1, 1.0_dp / a, n)
rp_fwd = meshexp_der(r0, r1, a, n)
rp_rev = meshexp_der(r0, r1, 1.0_dp / a, n)
do i = 1, n + 1
    if (abs((r_fwd(i) - r0) - (r1 - r_rev(n + 2 - i))) > 1.0e-13_dp * (r1 - r0)) then
        error stop "meshexp a <-> 1/a symmetry"
    end if
    if (abs(rp_fwd(i) - rp_rev(n + 2 - i)) > 1.0e-13_dp * max(rp_fwd(i), rp_rev(n + 2 - i))) then
        error stop "meshexp_der a <-> 1/a symmetry"
    end if
end do
end subroutine check_symmetry

subroutine check_extreme_small_a(r0, r1, a, n)
! For extreme a << 1, r(i) saturates at r1 in binary64, so check finiteness,
! non-decreasing order, and exact derivative relation R'' = beta * R'.
real(dp), intent(in) :: r0, r1, a
integer, intent(in) :: n
real(dp) :: r(n + 1), rp(n + 1), rpp(n + 1), beta
integer :: i

r = meshexp(r0, r1, a, n)
rp = meshexp_der(r0, r1, a, n)
rpp = meshexp_der2(r0, r1, a, n)
if (abs(r(1) - r0) > 0.0_dp .or. abs(r(n + 1) - r1) > 0.0_dp) &
    error stop "extreme small a endpoints"
if (any(.not. (abs(r) <= huge(1.0_dp))) .or. &
        any(.not. (abs(rp) <= huge(1.0_dp))) .or. &
        any(.not. (abs(rpp) <= huge(1.0_dp)))) &
    error stop "extreme small a non-finite"
do i = 1, n
    if (r(i + 1) < r(i)) error stop "extreme small a decreasing"
end do
beta = log(a) / real(n - 1, dp)
do i = 1, n + 1
    if (rp(i) < 0.0_dp) error stop "extreme small a negative der"
    if (abs(rpp(i) - beta * rp(i)) > 1.0e-13_dp * max(abs(beta * rp(i)), tiny(1.0_dp))) &
        error stop "extreme small a der2 mismatch"
end do
end subroutine check_extreme_small_a

subroutine check_n1()
real(dp) :: r(2)
r = meshexp(2.0_dp, 7.0_dp, 10.0_dp, 1)
if (abs(r(1) - 2.0_dp) > 0.0_dp .or. abs(r(2) - 7.0_dp) > 0.0_dp) &
    error stop "meshexp N=1"
end subroutine check_n1

subroutine check_linspace()
real(dp) :: s1(1), s5(5)
s1 = linspace(3.0_dp, 9.0_dp, 1)
if (abs(s1(1) - 3.0_dp) > 0.0_dp) error stop "linspace n=1"
s5 = linspace(0.0_dp, 4.0_dp, 5)
if (maxval(abs(s5 - [0.0_dp, 1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp])) > tol) &
    error stop "linspace n=5"
end subroutine check_linspace

end program test_mesh
