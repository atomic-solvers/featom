module quadrature
! Gauss and Lobatto rules on [-1, 1] via GaussJacobiQuad.
use types, only: dp
use GaussJacobiQuad, only: gauss_jacobi_rule, gauss_lobatto_rule
implicit none
private
public :: gauss_pts, gauss_wts, gauss_pts_wts, max_gauss_pts, &
    lobatto_pts, lobatto_wts, lobatto_pts_wts, max_lobatto_pts

integer, parameter :: max_gauss_pts = 1000000, max_lobatto_pts = 1000000

contains

subroutine gauss_pts_wts(n, x, w)
! Legendre nodes and weights. gauss_jacobi_rule stops on failure.
integer, intent(in) :: n
real(dp), intent(out) :: x(n), w(n)
if (n < 1) error stop "gauss_pts_wts: n < 1"
if (n > max_gauss_pts) error stop "gauss_pts_wts: n > max_gauss_pts"
call gauss_jacobi_rule(n, 0.0_dp, 0.0_dp, x, w)
end subroutine gauss_pts_wts

function gauss_pts(n) result(x)
integer, intent(in) :: n
real(dp) :: x(n)
real(dp) :: w(n)
call gauss_pts_wts(n, x, w)
end function gauss_pts

function gauss_wts(n) result(w)
integer, intent(in) :: n
real(dp) :: w(n)
real(dp) :: x(n)
call gauss_pts_wts(n, x, w)
end function gauss_wts

subroutine lobatto_pts_wts(n, x, w)
integer, intent(in) :: n
real(dp), intent(out) :: x(n), w(n)
integer :: ierr
if (n < 2) error stop "lobatto_pts_wts: n < 2"
if (n > max_lobatto_pts) error stop "lobatto_pts_wts: n > max_lobatto_pts"
call gauss_lobatto_rule(n, x, w, ierr=ierr)
if (ierr /= 0) error stop "lobatto_pts_wts: gauss_lobatto_rule failed"
end subroutine lobatto_pts_wts

function lobatto_pts(n) result(x)
integer, intent(in) :: n
real(dp) :: x(n)
real(dp) :: w(n)
call lobatto_pts_wts(n, x, w)
end function lobatto_pts

function lobatto_wts(n) result(w)
integer, intent(in) :: n
real(dp) :: w(n)
real(dp) :: x(n)
call lobatto_pts_wts(n, x, w)
end function lobatto_wts

end module quadrature
