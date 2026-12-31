program test_mesh
use types, only: dp
use mesh, only: meshexp, meshexp_der, meshexp_der2, get_meshexp_pars, linspace
implicit none

real(dp), parameter :: tol = 1.0e-12_dp
real(dp) :: rmin, rmax, a_out
integer :: n_out

call check_case(0.0_dp, 50.0_dp, 1.0e9_dp, 20)
call check_case(0.0_dp, 50.0_dp, 1.0e-9_dp, 20)
call check_case(0.0_dp, 50.0_dp, 1.0_dp, 20)
call check_case(1.0_dp, 10.0_dp, 1.0_dp + 1.0e-12_dp, 15)
call check_case(0.0_dp, 50.0_dp, 1.0e200_dp, 10)
call check_n1()
call check_linspace()

contains

subroutine check_case(r0, r1, a, n)
real(dp), intent(in) :: r0, r1, a
integer, intent(in) :: n
real(dp) :: r(n + 1), rp(n + 1), rpp(n + 1), ratio, dr_num, dr2_num, h
integer :: i

r = meshexp(r0, r1, a, n)
rp = meshexp_der(r0, r1, a, n)
rpp = meshexp_der2(r0, r1, a, n)

if (r(1) /= r0 .or. r(n + 1) /= r1) error stop "meshexp endpoints"
do i = 1, n
    if (.not. (r(i + 1) > r(i))) error stop "meshexp not strictly increasing"
end do
if (any(r /= r) .or. any(rp /= rp) .or. any(rpp /= rpp)) error stop "meshexp NaN"

call get_meshexp_pars(r, rmin, rmax, a_out, n_out)
if (rmin /= r0 .or. rmax /= r1 .or. n_out /= n) error stop "get_meshexp_pars mismatch"
if (a < 1.0e12_dp .and. a > 1.0e-12_dp) then
    ratio = (r(n + 1) - r(n)) / (r(2) - r(1))
    if (abs(ratio - a) > 1.0e-9_dp * max(1.0_dp, a)) error stop "meshexp ratio mismatch"
    if (abs(a_out - ratio) > tol * max(1.0_dp, ratio)) error stop "get_meshexp_pars ratio"
end if

if (abs(a - 1.0_dp) < 1.0e-15_dp) then
    h = (r1 - r0) / real(n, dp)
    if (maxval(abs(rp - h)) > tol) error stop "uniform meshexp_der"
    if (maxval(abs(rpp)) > tol) error stop "uniform meshexp_der2"
else if (a < 1.0e10_dp .and. a > 1.0e-10_dp) then
    ! Check derivatives against finite differences in t on interior points
    do i = 2, n
        dr_num = 0.5_dp * (r(i + 1) - r(i - 1))
        dr2_num = r(i + 1) - 2.0_dp * r(i) + r(i - 1)
        if (abs(a - 1.0_dp) < 1.0e-8_dp) then
            if (abs(rp(i) - dr_num) > 1.0e-8_dp * max(1.0_dp, abs(rp(i)))) &
                error stop "near-uniform meshexp_der"
            if (abs(rpp(i) - dr2_num) > 1.0e-8_dp * max(1.0_dp, abs(rpp(i)))) &
                error stop "near-uniform meshexp_der2"
        end if
    end do
    ! Exact identity: R''(t) = beta * R'(t)
    if (maxval(abs(rpp - (log(a) / real(n - 1, dp)) * rp)) > &
            1.0e-12_dp * max(1.0_dp, maxval(abs(rpp)))) then
        error stop "meshexp_der2 != beta * meshexp_der"
    end if
end if
end subroutine check_case

subroutine check_n1()
real(dp) :: r(2)
r = meshexp(2.0_dp, 7.0_dp, 10.0_dp, 1)
if (r(1) /= 2.0_dp .or. r(2) /= 7.0_dp) error stop "meshexp N=1"
end subroutine check_n1

subroutine check_linspace()
real(dp) :: s1(1), s5(5)
s1 = linspace(3.0_dp, 9.0_dp, 1)
if (s1(1) /= 3.0_dp) error stop "linspace n=1"
s5 = linspace(0.0_dp, 4.0_dp, 5)
if (maxval(abs(s5 - [0.0_dp, 1.0_dp, 2.0_dp, 3.0_dp, 4.0_dp])) > tol) &
    error stop "linspace n=5"
end subroutine check_linspace

end program test_mesh
