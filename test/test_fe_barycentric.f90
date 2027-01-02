program test_fe_barycentric
! Unit tests for barycentric Lagrange tabulation, BLAS-3 proj_fn_setup,
! and cached +/-kappa BLAS-3 Dirac FE assembly.
use types, only: dp
use mesh, only: meshexp
use GaussJacobiQuad, only: gauss_jacobi_rule
use feutils, only: get_parent_nodes, get_parent_quad_pts_wts, define_connect, &
    get_quad_pts, phih_array, dphih_array, tabulate_phih, tabulate_phih_dphih, &
    proj_fn, proj_fn_setup
use fe, only: dirac_geom_t, dirac_geom_setup, assemble_radial_dirac_setup, &
    assemble_radial_dirac_H_update, assemble_radial_dirac_setup_cached, &
    assemble_radial_dirac_H_pair_cached
implicit none

call check_barycentric_interior_and_nodes()
call check_barycentric_log_fallback()
call check_proj_fn_setup()
call check_dirac_cached_assembly(.true.)
call check_dirac_cached_assembly(.false.)

contains

subroutine check_barycentric_interior_and_nodes()
! Verify tabulate_phih and tabulate_phih_dphih against phih_array / dphih_array
! at interior Gauss points, exact Lobatto nodes (dm == 0), and near-node points.
integer, parameter :: p = 20, p1 = p + 1, nq = 28
real(dp) :: xin(p1), xiq(nq), wtq(nq), pts_near(p1)
real(dp) :: ph_b(nq, p1), ph_ref(nq, p1), dph_b(nq, p1), dph_ref(nq, p1)
real(dp) :: ph_n(p1, p1), dph_n(p1, p1), dph_n_ref(p1, p1), eye(p1, p1)
real(dp) :: ph_nr(p1, p1), dph_nr(p1, p1), ph_nr_ref(p1, p1), dph_nr_ref(p1, p1)
real(dp) :: err_p, err_d
integer :: j

call get_parent_nodes(2, p, xin)
call get_parent_quad_pts_wts(1, nq, xiq, wtq)

! 1) Interior quadrature points
call tabulate_phih(xin, xiq, ph_b)
do j = 1, p1
    call phih_array(xin, j, xiq, ph_ref(:, j))
    call dphih_array(xin, j, xiq, dph_ref(:, j))
end do
err_p = maxval(abs(ph_b - ph_ref))
if (.not. (err_p < 1.0e-13_dp)) error stop "tabulate_phih interior mismatch"

call tabulate_phih_dphih(xin, xiq, ph_b, dph_b)
err_p = maxval(abs(ph_b - ph_ref))
err_d = maxval(abs(dph_b - dph_ref))
if (.not. (err_p < 1.0e-13_dp)) error stop "tabulate_phih_dphih interior phih mismatch"
if (.not. (err_d < 1.0e-11_dp * max(1.0_dp, maxval(abs(dph_ref))))) &
    error stop "tabulate_phih_dphih interior dphih mismatch"

! 2) Exact node hits (dm == 0): phih must be exact identity, dphih must match dphih_array
eye = 0.0_dp
do j = 1, p1
    eye(j, j) = 1.0_dp
    call dphih_array(xin, j, xin, dph_n_ref(:, j))
end do
call tabulate_phih_dphih(xin, xin, ph_n, dph_n)
if (.not. (maxval(abs(ph_n - eye)) <= 1.0e-15_dp)) &
    error stop "tabulate_phih_dphih exact node Kronecker delta"
if (.not. (maxval(abs(dph_n - dph_n_ref)) < 1.0e-11_dp * maxval(abs(dph_n_ref)))) &
    error stop "tabulate_phih_dphih exact node derivative"

! 3) Near-node points (dm ~ 1e-14)
pts_near = xin
pts_near(1) = xin(1) + 1.0e-14_dp
pts_near(2:p) = xin(2:p) + 1.0e-14_dp
pts_near(p1) = xin(p1) - 1.0e-14_dp
do j = 1, p1
    call phih_array(xin, j, pts_near, ph_nr_ref(:, j))
    call dphih_array(xin, j, pts_near, dph_nr_ref(:, j))
end do
call tabulate_phih_dphih(xin, pts_near, ph_nr, dph_nr)
if (.not. (maxval(abs(ph_nr - ph_nr_ref)) < 1.0e-13_dp)) &
    error stop "tabulate_phih_dphih near-node phih mismatch"
if (.not. (maxval(abs(dph_nr - dph_nr_ref)) < 1.0e-10_dp * maxval(abs(dph_nr_ref)))) &
    error stop "tabulate_phih_dphih near-node dphih mismatch"
end subroutine check_barycentric_interior_and_nodes

subroutine check_barycentric_log_fallback()
! High order p = 180 Lobatto nodes scaled to narrow (s = 1e-2, prod ~ 1e-360 -> underflow)
! and wide (s = 1e2, prod ~ 1e360 -> overflow) intervals genuinely trigger the
! barycentric_weights log-sum fallback (|prod| < 1e-100 or > 1e100 or Inf).
! Verify scale invariance ph(s*xin, s*xiq) == ph(xin, xiq),
! dph(s*xin, s*xiq) == dph(xin, xiq)/s, partition of unity, and quadratic reproduction.
integer, parameter :: p = 180, p1 = p + 1, nq = 24
real(dp), parameter :: scales(2) = [1.0e-2_dp, 1.0e2_dp]
real(dp) :: xin(p1), xiq(nq), wtq(nq)
real(dp) :: ph_ref(nq, p1), dph_ref(nq, p1), ph(nq, p1), dph(nq, p1)
real(dp) :: xs(p1), xqs(nq), f_nod(p1), f_val(nq), df_val(nq), f_ex(nq), df_ex(nq)
real(dp) :: sum_ph(nq), sum_dph(nq), s
integer :: k

call get_parent_nodes(2, p, xin)
call get_parent_quad_pts_wts(1, nq, xiq, wtq)
call tabulate_phih_dphih(xin, xiq, ph_ref, dph_ref)

do k = 1, size(scales)
    s = scales(k)
    xs = s * xin
    xqs = s * xiq
    call tabulate_phih_dphih(xs, xqs, ph, dph)

    if (.not. (maxval(abs(ph - ph_ref)) < 1.0e-12_dp)) &
        error stop "barycentric log-fallback scale invariance ph"
    if (.not. (maxval(abs(s * dph - dph_ref)) < 1.0e-10_dp * maxval(abs(dph_ref)))) &
        error stop "barycentric log-fallback scale invariance dph"

    sum_ph = sum(ph, dim=2)
    sum_dph = sum(dph, dim=2)
    if (.not. (maxval(abs(sum_ph - 1.0_dp)) < 1.0e-12_dp)) &
        error stop "barycentric log-fallback partition of unity"
    if (.not. (maxval(abs(s * sum_dph)) < 1.0e-10_dp)) &
        error stop "barycentric log-fallback zero derivative sum"

    ! Reproduce f(t) = (t/s)^2 - 0.3*(t/s) + 0.7 and f'(t) = (2*(t/s) - 0.3)/s
    f_nod = xin**2 - 0.3_dp * xin + 0.7_dp
    f_ex = xiq**2 - 0.3_dp * xiq + 0.7_dp
    df_ex = (2.0_dp * xiq - 0.3_dp) / s
    f_val = matmul(ph, f_nod)
    df_val = matmul(dph, f_nod)
    if (.not. (maxval(abs(f_val - f_ex)) < 1.0e-12_dp)) &
        error stop "barycentric log-fallback quadratic value"
    if (.not. (maxval(abs(s * (df_val - df_ex))) < 1.0e-9_dp)) &
        error stop "barycentric log-fallback quadratic derivative"
end do
end subroutine check_barycentric_log_fallback

subroutine check_proj_fn_setup()
! Verify BLAS-3 proj_fn_setup matches proj_fn on a single element.
integer, parameter :: nq = 24, p = nq - 1
real(dp) :: xe(2), xiq1(nq), wtq1(nq), xiq2(nq), wtq2(nq)
real(dp) :: P_mat(nq, nq), uq(nq, 1), uq_ref(nq, 1), uq_fast(nq)
real(dp) :: alpha_j1, alpha_j2, c_light

c_light = 137.0359895_dp
alpha_j1 = 2.0_dp * sqrt(1.0_dp - (92.0_dp / c_light)**2) - 2.0_dp
alpha_j2 = 2.0_dp * sqrt(4.0_dp - (92.0_dp / c_light)**2) - 2.0_dp
xe = [0.0_dp, 0.005_dp]
call gauss_jacobi_rule(nq, 0.0_dp, alpha_j1, xiq1, wtq1)
call gauss_jacobi_rule(nq, 0.0_dp, alpha_j2, xiq2, wtq2)

uq(:, 1) = exp(-50.0_dp * (0.5_dp * (xiq1 + 1.0_dp) * xe(2)))
call proj_fn(p, xe, xiq1, wtq1, xiq2, uq, uq_ref)
call proj_fn_setup(p, xe, xiq1, wtq1, xiq2, P_mat)
uq_fast = matmul(P_mat, uq(:, 1))

if (.not. (maxval(abs(uq_fast - uq_ref(:, 1))) < 1.0e-12_dp)) &
    error stop "proj_fn_setup mismatch with proj_fn"
end subroutine check_proj_fn_setup

subroutine check_dirac_cached_assembly(use_gj)
! Verify assemble_radial_dirac_setup_cached + assemble_radial_dirac_H_pair_cached
! match assemble_radial_dirac_setup + assemble_radial_dirac_H_update for both
! kappa = -k_abs and kappa = +k_abs.
logical, intent(in) :: use_gj
integer, parameter :: ne = 4, p = 8, p1 = p + 1, nq = 16, k_abs = 2
real(dp), parameter :: c_light = 137.0359895_dp
real(dp) :: xe(ne + 1), xin(p1), xiq(nq), wtq(nq), xiq1(nq), wtq1(nq)
real(dp) :: phihq(nq, p1), dphihq(nq, p1), phihq1(nq, p1), dphihq1(nq, p1)
real(dp) :: xq(nq, ne), V(nq, ne), alpha_k, alpha_j
integer :: in_c(p1, ne), ib_c(p1, ne), nb
real(dp), allocatable :: S_c(:,:), H0_11_c(:,:), H0_22_c(:,:)
real(dp), allocatable :: S_neg(:,:), H0_11_neg(:,:), H0_22_neg(:,:)
real(dp), allocatable :: S_pos(:,:), H0_11_pos(:,:), H0_22_pos(:,:)
real(dp), allocatable :: H_neg_c(:,:), H_pos_c(:,:), H_neg_r(:,:), H_pos_r(:,:)
type(dirac_geom_t) :: geom

xe(1) = 0.0_dp
xe(2:) = meshexp(0.01_dp, 10.0_dp, 50.0_dp, ne - 1)
call get_parent_nodes(2, p, xin)
call get_parent_quad_pts_wts(1, nq, xiq, wtq)
call define_connect(2, 1, ne, p, in_c, ib_c)
nb = maxval(ib_c)

if (use_gj) then
    alpha_k = sqrt(real(k_abs, dp)**2 - (92.0_dp / c_light)**2)
    alpha_j = 2.0_dp * alpha_k - 2.0_dp
    call gauss_jacobi_rule(nq, 0.0_dp, alpha_j, xiq1, wtq1)
else
    alpha_k = 0.0_dp
    alpha_j = -2.0_dp
    xiq1 = xiq
    wtq1 = wtq
end if

call tabulate_phih_dphih(xin, xiq, phihq, dphihq)
call tabulate_phih_dphih(xin, xiq1, phihq1, dphihq1)
call get_quad_pts(xe, xiq, xq)
if (use_gj) call get_quad_pts(xe(1:2), xiq1, xq(:, 1:1))
V = -92.0_dp / xq + 5.0_dp * exp(-0.5_dp * xq)

allocate(S_c(nb, nb), H0_11_c(nb, nb), H0_22_c(nb, nb))
allocate(S_neg(nb, nb), H0_11_neg(nb, nb), H0_22_neg(nb, nb))
allocate(S_pos(nb, nb), H0_11_pos(nb, nb), H0_22_pos(nb, nb))
allocate(H_neg_c(2*nb, 2*nb), H_pos_c(2*nb, 2*nb))
allocate(H_neg_r(2*nb, 2*nb), H_pos_r(2*nb, 2*nb))

call dirac_geom_setup(xin, xe, xiq, wtq, xiq1, wtq1, phihq, dphihq, &
    phihq1, dphihq1, alpha_k, alpha_j, geom)
call assemble_radial_dirac_setup_cached(k_abs, ib_c, geom, c_light, &
    S_c, H0_11_c, H0_22_c)
call assemble_radial_dirac_H_pair_cached(V, k_abs, ib_c, geom, c_light, &
    H0_11_c, H0_22_c, .true., H_neg_c, .true., H_pos_c)

call assemble_radial_dirac_setup(-k_abs, xin, xe, ib_c, xiq, wtq, xiq1, wtq1, &
    phihq, dphihq, phihq1, dphihq1, alpha_k, alpha_j, c_light, &
    S_neg, H0_11_neg, H0_22_neg)
call assemble_radial_dirac_H_update(V, -k_abs, xin, xe, ib_c, xiq, wtq, xiq1, wtq1, &
    phihq, dphihq, phihq1, dphihq1, alpha_k, alpha_j, c_light, &
    H0_11_neg, H0_22_neg, H_neg_r)

call assemble_radial_dirac_setup(k_abs, xin, xe, ib_c, xiq, wtq, xiq1, wtq1, &
    phihq, dphihq, phihq1, dphihq1, alpha_k, alpha_j, c_light, &
    S_pos, H0_11_pos, H0_22_pos)
call assemble_radial_dirac_H_update(V, k_abs, xin, xe, ib_c, xiq, wtq, xiq1, wtq1, &
    phihq, dphihq, phihq1, dphihq1, alpha_k, alpha_j, c_light, &
    H0_11_pos, H0_22_pos, H_pos_r)

if (.not. (maxval(abs(S_c - S_neg)) <= 1.0e-13_dp * maxval(abs(S_neg)))) &
    error stop "S_c vs S_neg mismatch"
if (.not. (maxval(abs(S_c - S_pos)) <= 1.0e-13_dp * maxval(abs(S_pos)))) &
    error stop "S_c vs S_pos mismatch"
if (.not. (maxval(abs(H0_11_c - H0_11_neg)) <= 1.0e-13_dp * maxval(abs(H0_11_neg)))) &
    error stop "H0_11_c vs H0_11_neg mismatch"
if (.not. (maxval(abs(H0_22_c - H0_22_neg)) <= 1.0e-13_dp * maxval(abs(H0_22_neg)))) &
    error stop "H0_22_c vs H0_22_neg mismatch"
if (.not. (maxval(abs(H0_22_c - H0_11_pos)) <= 1.0e-13_dp * maxval(abs(H0_11_pos)))) &
    error stop "H0_22_c vs H0_11_pos symmetry mismatch"
if (.not. (maxval(abs(H0_11_c - H0_22_pos)) <= 1.0e-13_dp * maxval(abs(H0_22_pos)))) &
    error stop "H0_11_c vs H0_22_pos symmetry mismatch"
if (.not. (maxval(abs(H_neg_c - H_neg_r)) <= 1.0e-13_dp * maxval(abs(H_neg_r)))) &
    error stop "H_neg_c vs H_neg_r mismatch"
if (.not. (maxval(abs(H_pos_c - H_pos_r)) <= 1.0e-13_dp * maxval(abs(H_pos_r)))) &
    error stop "H_pos_c vs H_pos_r mismatch"
end subroutine check_dirac_cached_assembly

end program test_fe_barycentric
