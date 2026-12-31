program test_poisson_green
! Regression tests for the spectral Green's-function radial Poisson solver
! (singular Dirac element-1 and smooth rmin=0) and banded FE Poisson solver.
use types, only: dp
use mesh, only: meshexp
use GaussJacobiQuad, only: gauss_jacobi_rule
use feutils, only: get_parent_quad_pts_wts, get_parent_nodes, define_connect, &
    get_quad_pts, integrate, integrate2, phih_array, dphih_array
use hartree_screening, only: poisson_gj_cache_t, poisson_gj_setup, &
    hartree_potential_gj_cached, assemble_poisson_A, hartree_potential3, &
    assemble_poisson_A_band, hartree_potential3_band
use solvers, only: solve_sym_setup, solve_spd_band_setup
implicit none

call check_dirac_poisson_green(64)
call check_dirac_poisson_green(96)
call check_smooth_poisson_green(48)
call check_banded_poisson_matches_dense()

contains

subroutine check_dirac_poisson_green(nq_in)
! Exact radial Poisson solution for singular Dirac-like density r**(2*alpha-2):
!   u(r) = r**(2*alpha+1) * exp(-lam*r),  V(r) = u(r)/r = r**(2*alpha)*exp(-lam*r).
integer, intent(in) :: nq_in
integer, parameter :: ne_p = 6
real(dp), parameter :: lam = 180.0_dp, scale = 1.0e5_dp
real(dp) :: c_p, alpha_p, zeta_p, g_p, xe_p(ne_p + 1), e_ex, e_num, v_err
real(dp), allocatable :: xiq_p(:), wtq_p(:), xiq1_p(:), wtq1_p(:)
real(dp), allocatable :: xq_p(:, :), f_p(:, :), v_ex(:, :), v_num(:, :)
type(poisson_gj_cache_t) :: pcache

c_p = 137.0359895_dp
alpha_p = sqrt(1.0_dp - (92.0_dp/c_p)**2)
zeta_p = 2.0_dp*alpha_p - 2.0_dp
g_p = 2.0_dp*alpha_p + 1.0_dp
xe_p(1) = 0.0_dp
xe_p(2:) = meshexp(0.005_dp, 30.0_dp, 600.0_dp, ne_p - 1)

allocate(xiq_p(nq_in), wtq_p(nq_in), xiq1_p(nq_in), wtq1_p(nq_in))
allocate(xq_p(nq_in, ne_p), f_p(nq_in, ne_p), v_ex(nq_in, ne_p), v_num(nq_in, ne_p))
call get_parent_quad_pts_wts(1, nq_in, xiq_p, wtq_p)
call gauss_jacobi_rule(nq_in, 0.0_dp, zeta_p, xiq1_p, wtq1_p)
call get_quad_pts(xe_p, xiq_p, xq_p)
call get_quad_pts(xe_p(1:2), xiq1_p, xq_p(:, 1:1))

v_ex = scale*xq_p**(2.0_dp*alpha_p)*exp(-lam*xq_p)
f_p = -scale*(g_p*(g_p - 1.0_dp)*xq_p**(g_p - 3.0_dp) &
    - 2.0_dp*g_p*lam*xq_p**(g_p - 2.0_dp) &
    + lam**2*xq_p**(g_p - 1.0_dp))*exp(-lam*xq_p)

call poisson_gj_setup(xe_p, xiq_p, wtq_p, xiq1_p, wtq1_p, zeta_p, pcache)
v_num = hartree_potential_gj_cached(pcache, f_p)
e_ex = 0.5_dp*integrate2(xe_p, xiq_p, xiq1_p, wtq_p, wtq1_p, zeta_p, v_ex*f_p*xq_p**2)
e_num = 0.5_dp*integrate2(xe_p, xiq_p, xiq1_p, wtq_p, wtq1_p, zeta_p, v_num*f_p*xq_p**2)
v_err = maxval(abs(v_num - v_ex))
write(*,*) "Dirac Poisson Green Nq=", nq_in, " |dE|=", abs(e_num - e_ex), " max|dV|=", v_err
if (.not. (abs(e_num - e_ex) < 1.0e-12_dp)) error stop "Dirac Poisson Green energy error"
if (.not. (v_err < 1.0e-10_dp)) error stop "Dirac Poisson Green potential error"
end subroutine check_dirac_poisson_green

subroutine check_smooth_poisson_green(nq_in)
! Exact smooth hydrogen-like density f(r) = 4*exp(-2*r):
!   V(r) = (1 - (1 + r)*exp(-2*r)) / r  (total charge N = 1).
integer, intent(in) :: nq_in
integer, parameter :: ne_p = 6
real(dp) :: xe_p(ne_p + 1), v_err, e_ex, e_num
real(dp), allocatable :: xiq_p(:), wtq_p(:), xq_p(:, :), f_p(:, :), v_ex(:, :), v_num(:, :)
type(poisson_gj_cache_t) :: pcache

xe_p = meshexp(0.0_dp, 30.0_dp, 500.0_dp, ne_p)
allocate(xiq_p(nq_in), wtq_p(nq_in))
allocate(xq_p(nq_in, ne_p), f_p(nq_in, ne_p), v_ex(nq_in, ne_p), v_num(nq_in, ne_p))
call get_parent_quad_pts_wts(1, nq_in, xiq_p, wtq_p)
call get_quad_pts(xe_p, xiq_p, xq_p)

f_p = 4.0_dp * exp(-2.0_dp * xq_p)
where (xq_p < 1.0_dp)
    v_ex = 2.0_dp * sinh(xq_p) * exp(-xq_p) / xq_p - exp(-2.0_dp * xq_p)
elsewhere
    v_ex = (1.0_dp - (1.0_dp + xq_p) * exp(-2.0_dp * xq_p)) / xq_p
end where

call poisson_gj_setup(xe_p, xiq_p, wtq_p, xiq_p, wtq_p, -2.0_dp, pcache)
v_num = hartree_potential_gj_cached(pcache, f_p)
e_ex = 0.5_dp * integrate(xe_p, wtq_p, v_ex * f_p * xq_p**2)
e_num = 0.5_dp * integrate(xe_p, wtq_p, v_num * f_p * xq_p**2)
v_err = maxval(abs(v_num - v_ex))
write(*,*) "Smooth Poisson Green Nq=", nq_in, " |dE|=", abs(e_num - e_ex), " max|dV|=", v_err
if (.not. (abs(e_num - e_ex) < 1.0e-13_dp)) error stop "Smooth Poisson Green energy error"
if (.not. (v_err < 1.0e-12_dp)) error stop "Smooth Poisson Green potential error"
end subroutine check_smooth_poisson_green

subroutine check_banded_poisson_matches_dense()
! Verify hartree_potential3_band matches dense hartree_potential3 on rmin > 0.
integer, parameter :: ne_p = 4, pp = 12, nq_p = 20
real(dp) :: xe_p(ne_p + 1), xiq_p(nq_p), wtq_p(nq_p), xin_p(pp + 1)
integer :: in_p(pp + 1, ne_p), ib_p(pp + 1, ne_p), nb_p, al
real(dp) :: xq_p(nq_p, ne_p), phihq_p(nq_p, pp + 1), dphihq_p(nq_p, pp + 1)
real(dp) :: f_p(nq_p, ne_p), v_dense(nq_p, ne_p), v_band(nq_p, ne_p), diff
real(dp), allocatable :: Am_p(:, :), AB_p(:, :)
integer, allocatable :: ipiv(:)

xe_p = meshexp(0.1_dp, 15.0_dp, 50.0_dp, ne_p)
call get_parent_quad_pts_wts(1, nq_p, xiq_p, wtq_p)
call get_parent_nodes(2, pp, xin_p)
call define_connect(2, 1, ne_p, pp, in_p, ib_p)
nb_p = maxval(ib_p)
call get_quad_pts(xe_p, xiq_p, xq_p)
do al = 1, pp + 1
    call phih_array(xin_p, al, xiq_p, phihq_p(:, al))
    call dphih_array(xin_p, al, xiq_p, dphihq_p(:, al))
end do

f_p = 4.0_dp * exp(-2.0_dp * xq_p)
allocate(Am_p(nb_p, nb_p), ipiv(nb_p), AB_p(pp + 1, nb_p))
Am_p = 0.0_dp
call assemble_poisson_A(xin_p, xe_p, ib_p, xiq_p, wtq_p, dphihq_p, Am_p)
call solve_sym_setup(Am_p, ipiv)
v_dense = hartree_potential3(1.0_dp, pp, xe_p, xin_p, in_p, ib_p, xiq_p, wtq_p, &
    phihq_p, Am_p, ipiv, f_p)

call assemble_poisson_A_band(xin_p, xe_p, ib_p, xiq_p, wtq_p, dphihq_p, AB_p)
call solve_spd_band_setup(AB_p, pp)
v_band = hartree_potential3_band(1.0_dp, pp, xe_p, xin_p, in_p, ib_p, xiq_p, wtq_p, &
    xq_p, phihq_p, AB_p, f_p)

diff = maxval(abs(v_band - v_dense))
write(*,*) "Banded vs dense Poisson max|dV|=", diff
if (.not. (diff < 1.0e-12_dp)) error stop "Banded Poisson differs from dense"
end subroutine check_banded_poisson_matches_dense

end program test_poisson_green
