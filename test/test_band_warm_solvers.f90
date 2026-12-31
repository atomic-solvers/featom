program test_band_warm_solvers
! Unit tests for lower-band radial Hamiltonian assembly and banded warm-start
! eigensolvers (Schroedinger and shifted Dirac pencils), including Sylvester
! inertia certification and dense fallback paths.
use types, only: dp
use mesh, only: meshexp
use GaussJacobiQuad, only: gauss_jacobi_rule
use feutils, only: get_parent_nodes, get_parent_quad_pts_wts, define_connect, &
    get_quad_pts, tabulate_phih_dphih
use fe, only: assemble_radial_S, assemble_radial_H_setup, &
    assemble_radial_H_complete, assemble_radial_H_setup_band, &
    assemble_radial_H_V_band, dirac_geom_t, dirac_geom_setup, &
    assemble_radial_dirac_setup_cached, assemble_radial_dirac_H_pair_cached
use solvers, only: solve_eig_irange, eig_band_cache_t, solve_eig_band_warm, &
    dirac_overlap_factor, solve_dirac_irange_factored, &
    dirac_band_cache_t, solve_dirac_band_warm
implicit none

call check_schroed_band_assembly_and_warm()
call check_dirac_band_warm()

contains

subroutine check_schroed_band_assembly_and_warm()
integer, parameter :: ne = 6, p = 8, p1 = p + 1, nq = 16, lmax = 2, m_req = 4
real(dp) :: xe(ne + 1), xin(p1), xiq(nq), wtq(nq), xiq_lob(p1), wtq_lob(p1)
real(dp) :: phihq(nq, p1), dphihq(nq, p1), xq(nq, ne), V1(nq, ne), V2(nq, ne)
integer :: in_c(p1, ne), ib_c(p1, ne), nb, l, i, j
real(dp), allocatable :: S(:), S_band(:,:), Hl(:,:,:), H_dense(:,:)
real(dp), allocatable :: H_kin_b(:,:), H_cent_b(:,:), H_V_b(:,:), H_b(:,:)
real(dp), allocatable :: lam_ref(:), D_ref(:,:), lam_w(:), D_w(:,:)
real(dp), allocatable :: lam_bad(:), D_bad(:,:)
type(eig_band_cache_t) :: cache
real(dp) :: max_err, max_ref

xe = meshexp(0.0_dp, 30.0_dp, 100.0_dp, ne)
call get_parent_nodes(2, p, xin)
call get_parent_quad_pts_wts(1, nq, xiq, wtq)
call get_parent_quad_pts_wts(2, p1, xiq_lob, wtq_lob)
call tabulate_phih_dphih(xin, xiq, phihq, dphihq)
call get_quad_pts(xe, xiq, xq)
call define_connect(1, 1, ne, p, in_c, ib_c)
nb = maxval(ib_c)

V1 = -18.0_dp / xq + 2.0_dp * exp(-0.4_dp * xq)
V2 = -18.0_dp / xq + 2.02_dp * exp(-0.4_dp * xq) + 1.0e-3_dp * exp(-0.15_dp * xq)

allocate(S(nb), S_band(p + 1, nb), Hl(nb, nb, 0:lmax), H_dense(nb, nb))
allocate(H_kin_b(p + 1, nb), H_cent_b(p + 1, nb), H_V_b(p + 1, nb), H_b(p + 1, nb))
allocate(lam_ref(nb), D_ref(nb, nb), lam_w(m_req), D_w(nb, m_req))
allocate(lam_bad(m_req), D_bad(nb, m_req))

call assemble_radial_S(xin, xe, ib_c, wtq_lob, S)
do i = 1, nb
    S(i) = 1.0_dp / sqrt(S(i))
end do
S_band = 0.0_dp
do j = 1, nb
    do i = j, min(nb, j + p)
        S_band(1 + i - j, j) = S(i) * S(j)
    end do
end do

call assemble_radial_H_setup(0, lmax, xin, xe, ib_c, xiq, wtq, phihq, dphihq, Hl)
call assemble_radial_H_setup_band(xin, xe, ib_c, xiq, wtq, phihq, dphihq, &
    H_kin_b, H_cent_b)
call assemble_radial_H_V_band(V1, xin, xe, ib_c, xiq, wtq, phihq, H_V_b)

! 1) Compare lower-band assembly against dense assembly for l = 0..lmax
do l = 0, lmax
    call assemble_radial_H_complete(V1, xin, xe, ib_c, xiq, wtq, phihq, &
        Hl(:, :, l), H_dense)
    H_b = H_kin_b + real(l * (l + 1), dp) * H_cent_b + H_V_b
    max_err = 0.0_dp
    max_ref = 0.0_dp
    do j = 1, nb
        do i = j, nb
            max_ref = max(max_ref, abs(H_dense(i, j)))
            if (i - j <= p) then
                max_err = max(max_err, abs(H_b(1 + i - j, j) - H_dense(i, j)))
            else
                if (abs(H_dense(i, j)) > 1.0e-14_dp) &
                    error stop "dense Hamiltonian unexpectedly non-zero outside band"
            end if
        end do
    end do
    if (.not. (max_err <= 1.0e-13_dp * max_ref)) &
        error stop "assemble_radial_H_setup_band / V_band mismatch with dense"
end do

! 2) Cold start + warm start (perturbed potential) + cache reuse for l = 0
H_b = (H_kin_b + H_V_b) * S_band
lam_w = 0.0_dp
D_w = 0.0_dp
call solve_eig_band_warm(H_b, p, m_req, lam_w, D_w, .false., cache=cache)

! Perturb potential -> warm sweep (factorizes & caches)
call assemble_radial_H_V_band(V2, xin, xe, ib_c, xiq, wtq, phihq, H_V_b)
H_b = (H_kin_b + H_V_b) * S_band
call solve_eig_band_warm(H_b, p, m_req, lam_w, D_w, .true., cache=cache)

! Tiny second perturbation -> frozen-factor Olsen reuse path
call assemble_radial_H_V_band(V2 + 1.0e-5_dp * exp(-0.3_dp * xq), &
    xin, xe, ib_c, xiq, wtq, phihq, H_V_b)
H_b = (H_kin_b + H_V_b) * S_band
call solve_eig_band_warm(H_b, p, m_req, lam_w, D_w, .true., cache=cache)

! Reference dense solve on the final potential
call assemble_radial_H_complete(V2 + 1.0e-5_dp * exp(-0.3_dp * xq), &
    xin, xe, ib_c, xiq, wtq, phihq, Hl(:, :, 0), H_dense)
do j = 1, nb
    do i = j, nb
        H_dense(i, j) = H_dense(i, j) * S(i) * S(j)
    end do
end do
call solve_eig_irange(H_dense, 1, m_req + 1, lam_ref, D_ref)

if (.not. (maxval(abs(lam_w - lam_ref(1:m_req))) <= &
        1.0e-11_dp * max(1.0_dp, maxval(abs(lam_ref(1:m_req)))))) &
    error stop "solve_eig_band_warm eigenvalues mismatch dense reference"

! 3) Missing-lowest-eigenvalue guard: supply exact eigenpairs 2..m_req+1 as guess.
!    Residuals are ~0, so ONLY Sylvester inertia certification detects the missing
!    ground state and forces dense fallback to recover 1..m_req.
lam_bad = lam_ref(2:m_req + 1)
D_bad = D_ref(:, 2:m_req + 1)
call solve_eig_band_warm(H_b, p, m_req, lam_bad, D_bad, .true.)
if (.not. (maxval(abs(lam_bad - lam_ref(1:m_req))) <= &
        1.0e-11_dp * max(1.0_dp, maxval(abs(lam_ref(1:m_req)))))) &
    error stop "solve_eig_band_warm failed inertia guard on missing ground state"
end subroutine check_schroed_band_assembly_and_warm

subroutine check_dirac_band_warm()
integer, parameter :: ne = 5, p = 8, p1 = p + 1, nq = 16, k_abs = 1, m_req = 3
real(dp), parameter :: c_light = 137.0359895_dp, Z = 36.0_dp
real(dp) :: xe(ne + 1), xin(p1), xiq(nq), wtq(nq), xiq1(nq), wtq1(nq)
real(dp) :: phihq(nq, p1), dphihq(nq, p1), phihq1(nq, p1), dphihq1(nq, p1)
real(dp) :: xq(nq, ne), V1(nq, ne), V2(nq, ne), alpha_k, alpha_j
integer :: in_c(p1, ne), ib_c(p1, ne), nb, n
real(dp), allocatable :: S11(:,:), L11(:,:), d_scale(:)
real(dp), allocatable :: H0_11(:,:), H0_22(:,:), H1(:,:), H2(:,:), H_dummy(:,:)
real(dp), allocatable :: lam_ref(:), D_ref(:,:), lam_w(:), D_w(:,:)
real(dp), allocatable :: lam_bad(:), D_bad(:,:)
type(dirac_geom_t) :: geom
type(dirac_band_cache_t) :: cache
logical :: ok

xe(1) = 0.0_dp
xe(2:) = meshexp(0.01_dp, 20.0_dp, 80.0_dp, ne - 1)
call get_parent_nodes(2, p, xin)
call get_parent_quad_pts_wts(1, nq, xiq, wtq)
call define_connect(2, 1, ne, p, in_c, ib_c)
nb = maxval(ib_c)
n = 2 * nb

alpha_k = sqrt(real(k_abs, dp)**2 - (Z / c_light)**2)
alpha_j = 2.0_dp * alpha_k - 2.0_dp
call gauss_jacobi_rule(nq, 0.0_dp, alpha_j, xiq1, wtq1)
call tabulate_phih_dphih(xin, xiq, phihq, dphihq)
call tabulate_phih_dphih(xin, xiq1, phihq1, dphihq1)
call get_quad_pts(xe, xiq, xq)
call get_quad_pts(xe(1:2), xiq1, xq(:, 1:1))

V1 = -Z / xq + 3.0_dp * exp(-0.5_dp * xq)
V2 = -Z / xq + 3.005_dp * exp(-0.5_dp * xq)

allocate(S11(nb, nb), L11(nb, nb), d_scale(nb))
allocate(H0_11(nb, nb), H0_22(nb, nb), H1(n, n), H2(n, n), H_dummy(n, n))
allocate(lam_ref(m_req + 1), D_ref(n, m_req + 1), lam_w(m_req), D_w(n, m_req))
allocate(lam_bad(m_req), D_bad(n, m_req))

call dirac_geom_setup(xin, xe, xiq, wtq, xiq1, wtq1, phihq, dphihq, &
    phihq1, dphihq1, alpha_k, alpha_j, geom)
call assemble_radial_dirac_setup_cached(k_abs, ib_c, geom, c_light, &
    S11, H0_11, H0_22)
call dirac_overlap_factor(S11, L11, d_scale)

call assemble_radial_dirac_H_pair_cached(V1, k_abs, ib_c, geom, c_light, &
    H0_11, H0_22, .true., H1, .false., H_dummy)
call assemble_radial_dirac_H_pair_cached(V2, k_abs, ib_c, geom, c_light, &
    H0_11, H0_22, .true., H2, .false., H_dummy)

! Solve H1 for warm-start initial guess (exercises kd_band RQI path in factored solver)
call solve_dirac_irange_factored(H1, S11, L11, d_scale, 1, m_req, &
    lam_w, D_w, refine_iters=2, kd_band=p)

! Warm-start sweep on perturbed H2 (both refine=.false. and refine=.true.)
call solve_dirac_band_warm(H2, S11, d_scale, p, m_req, lam_w, D_w, &
    .false., ok, cache=cache)
if (.not. ok) error stop "solve_dirac_band_warm (refine=.false.) failed to converge"

call solve_dirac_band_warm(H2, S11, d_scale, p, m_req, lam_w, D_w, &
    .true., ok, cache=cache)
if (.not. ok) error stop "solve_dirac_band_warm (refine=.true.) failed to converge"

! Reference factored solve on H2 for 1..m_req+1
call solve_dirac_irange_factored(H2, S11, L11, d_scale, 1, m_req + 1, &
    lam_ref, D_ref, refine_iters=2, kd_band=p)

if (.not. (maxval(abs(lam_w - lam_ref(1:m_req))) <= &
        1.0e-10_dp * max(1.0_dp, maxval(abs(lam_ref(1:m_req)))))) &
    error stop "solve_dirac_band_warm eigenvalues mismatch reference"

! Missing-lowest-eigenvalue guard: supply exact eigenpairs 2..m_req+1 as guess.
! Inertia certification must reject (ok == .false.) and leave lam_bad unchanged.
lam_bad = lam_ref(2:m_req + 1)
D_bad = D_ref(:, 2:m_req + 1)
call solve_dirac_band_warm(H2, S11, d_scale, p, m_req, lam_bad, D_bad, &
    .true., ok)
if (ok) error stop "solve_dirac_band_warm accepted missing ground state"
end subroutine check_dirac_band_warm

end program test_band_warm_solvers
