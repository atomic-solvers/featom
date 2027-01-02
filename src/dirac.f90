module dirac

use types, only: dp
use feutils, only: define_connect, get_quad_pts, get_parent_nodes, &
    c2fullc2, fe2quad_core, fe2quad_gj_core, get_nodes, &
    tabulate_phih, tabulate_phih_dphih, proj_fn_setup, integrate2
use GaussJacobiQuad, only: gauss_jacobi_rule
use fe, only: dirac_geom_t, dirac_geom_setup, assemble_radial_dirac_setup_cached, &
    assemble_radial_dirac_H_pair_cached
use constants, only: pi, c => c_1986
use hartree_screening, only: poisson_gj_cache_t, poisson_gj_setup, &
    hartree_potential_gj_cached
use xc, only: xc_vwn3
use mixings, only: mixing_linear, mixing_pulay
use states, only: get_atomic_states_rel_focc, nlsf2focc, get_atomic_states_rel
use energies, only: thomas_fermi_potential
use iso_c_binding, only: c_double, c_int
use rgsafemath, only: repro_sum
use solvers, only: dirac_overlap_factor, solve_dirac_irange_factored, &
    dirac_band_cache_t, solve_dirac_band_warm
implicit none
private
public solve_dirac, csolve_dirac, solve_dirac_eigenproblem

contains

subroutine solve_dirac_eigenproblem(Nb, Nq, Lmin, Lmax, alpha, alpha_j, xe, xiq_gj, &
    xq, xq1, wtq_gj, V, Z, Vin, D, H, lam, rho0, rho1, fullc, &
    ib, in, idx, uq, wtq, xin, xiq, focc, focc_idx, eng, xq2, E_dirac_shift)
integer, intent(in) :: Lmin, Lmax, Z, Nb, Nq
real(dp), intent(in) :: alpha_j(Lmin:), alpha(Lmin:), Vin(:,:), xq(:,:)
real(dp), intent(in) :: xe(:), xiq_gj(:,Lmin:), wtq_gj(:,Lmin:)
real(dp), intent(in) :: wtq(:), xin(:)
real(dp), intent(in) :: xiq(:), focc(:,Lmin:), xq2(:,:)
real(dp), intent(inout) :: xq1(:,:), fullc(:), uq(:,:), rho0(:,:), rho1(:,:)
integer, intent(in) :: ib(:,:), in(:,:), focc_idx(:,Lmin:)
real(dp), intent(inout) :: D(:,:), lam(:), eng(:)
real(dp), intent(inout), target :: H(:,:)
real(dp), intent(out) :: V(:,:)
integer, intent(out) :: idx
real(dp), intent(in) :: E_dirac_shift
integer :: kappa, i, p, k_abs, Kmax, kap_rep, m_req, isign
integer :: eimax_neg, eimax_pos
logical :: have_leg, reuse_leg, has_neg, has_pos
real(dp) :: leg_alpha, aj, ak, cent11, cent22
real(dp) :: uq1(Nq)
type(dirac_geom_t), target :: geom, geom_leg
type(dirac_geom_t), pointer :: geom_use
real(dp), pointer :: H_cur(:, :)
real(dp), allocatable, target :: H_pos(:, :)
real(dp), allocatable :: phihq(:,:), dphihq(:,:), phihq_m1(:,:)
real(dp), allocatable :: phihq1(:,:), dphihq1(:,:)
real(dp), allocatable :: xq_gj1(:), P_proj(:,:)
real(dp), allocatable :: S11(:,:), L11(:,:), d_scale(:)
real(dp), allocatable :: S11_leg(:,:), L11_leg(:,:), d_leg(:)
real(dp), allocatable :: K_kin_leg(:,:), K_cent_leg(:,:)
real(dp), allocatable :: H0_11_neg(:,:), H0_22_neg(:,:)
real(dp), allocatable :: xq_pow(:,:,:), xq2_pow1(:,:)
integer, allocatable :: eimax_k(:)

p = size(xin) - 1
Kmax = max(abs(Lmin), abs(Lmax))
allocate(phihq(Nq, p + 1), dphihq(Nq, p + 1), phihq_m1(Nq, p + 1))
allocate(phihq1(Nq, p + 1), dphihq1(Nq, p + 1))
allocate(xq_gj1(Nq), P_proj(Nq, Nq))
allocate(S11(Nb, Nb), L11(Nb, Nb), d_scale(Nb))
allocate(S11_leg(Nb, Nb), L11_leg(Nb, Nb), d_leg(Nb))
allocate(K_kin_leg(Nb, Nb), K_cent_leg(Nb, Nb))
allocate(H0_11_neg(Nb, Nb), H0_22_neg(Nb, Nb))
allocate(H_pos(size(H, 1), size(H, 2)))
allocate(xq_pow(Nq, size(xq, 2), Lmin:Lmax), xq2_pow1(Nq, Lmin:Lmax))
allocate(eimax_k(Lmin:Lmax))
have_leg = .false.
leg_alpha = 0.0_dp
H_cur => H
geom_use => geom

call tabulate_phih_dphih(xin, xiq, phihq, dphihq)
phihq_m1 = phihq
if (-1 >= Lmin .and. -1 <= Lmax) then
    if (alpha_j(-1) > -1.0_dp) then
        call tabulate_phih(xin, xiq_gj(:, -1), phihq_m1)
    end if
end if

eimax_k = 0
do kappa = Lmin, Lmax
    if (kappa == 0) cycle
    do i = 1, size(focc, 1)
        if (focc(i, kappa) > tiny(1._dp)) eimax_k(kappa) = i
    end do
    xq_pow(:, :, kappa) = xq**alpha_j(kappa)
    xq2_pow1(:, kappa) = xq2(:, 1)**alpha_j(kappa)
end do

V = Vin - Z/xq - E_dirac_shift
idx = 0
xq1(:, 1) = xq(:, 1)
do k_abs = 1, Kmax
    has_neg = -k_abs >= Lmin .and. -k_abs <= Lmax
    has_pos = k_abs >= Lmin .and. k_abs <= Lmax
    eimax_neg = 0
    eimax_pos = 0
    if (has_neg) eimax_neg = eimax_k(-k_abs)
    if (has_pos) eimax_pos = eimax_k(k_abs)
    if (eimax_neg <= 0 .and. eimax_pos <= 0) cycle
    if (eimax_neg > 0) then
        kap_rep = -k_abs
    else
        kap_rep = k_abs
    end if
    if (eimax_neg > 0 .and. eimax_pos > 0) then
        if (abs(alpha(-k_abs) - alpha(k_abs)) > 1.0e-15_dp .or. &
                abs(alpha_j(-k_abs) - alpha_j(k_abs)) > 1.0e-15_dp) then
            error stop "solve_dirac_eigenproblem: asymmetric +/-kappa alpha parameters"
        end if
        if (alpha_j(-k_abs) > -1.0_dp) then
            if (maxval(abs(xiq_gj(:, -k_abs) - xiq_gj(:, k_abs))) > 1.0e-14_dp .or. &
                    maxval(abs(wtq_gj(:, -k_abs) - wtq_gj(:, k_abs))) > 1.0e-14_dp) then
                error stop "solve_dirac_eigenproblem: asymmetric +/-kappa Gauss-Jacobi rules"
            end if
        end if
    end if
    aj = alpha_j(kap_rep)
    ak = alpha(kap_rep)
    reuse_leg = aj <= -1.0_dp .and. have_leg .and. abs(ak - leg_alpha) <= 1.0e-15_dp
    if (reuse_leg) then
        xq1(:, 1) = xq(:, 1)
        S11 = S11_leg
        L11 = L11_leg
        d_scale = d_leg
        ! kappa = -k_abs. Same centrifugal split as assemble_radial_dirac_setup_cached.
        cent11 = c*c*((-k_abs)*(-k_abs + 1) - leg_alpha*(leg_alpha - 1.0_dp))
        cent22 = c*c*((-k_abs)*(-k_abs - 1) - leg_alpha*(leg_alpha - 1.0_dp))
        H0_11_neg = K_kin_leg + cent11*K_cent_leg
        H0_22_neg = K_kin_leg + cent22*K_cent_leg
        geom_use => geom_leg
    else
        if (aj > -1.0_dp) then
            call tabulate_phih_dphih(xin, xiq_gj(:, kap_rep), phihq1, dphihq1)
            xq_gj1 = (xe(2) - xe(1))/2*xiq_gj(:, kap_rep) + (xe(2) + xe(1))/2
            xq1(:, 1) = xq_gj1
            if (k_abs /= 1) then
                call proj_fn_setup(Nq - 1, xe(:2), xiq_gj(:, -1), wtq_gj(:, -1), &
                    xiq_gj(:, kap_rep), P_proj)
            end if
            call dirac_geom_setup(xin, xe, xiq, wtq, xiq_gj(:, kap_rep), &
                wtq_gj(:, kap_rep), phihq, dphihq, phihq1, dphihq1, ak, aj, geom)
        else
            xq1(:, 1) = xq(:, 1)
            call dirac_geom_setup(xin, xe, xiq, wtq, xiq, wtq, phihq, dphihq, &
                phihq, dphihq, ak, aj, geom)
        end if
        if (aj <= -1.0_dp) then
            call assemble_radial_dirac_setup_cached(k_abs, ib, geom, c, S11, &
                H0_11_neg, H0_22_neg, K_kin_leg, K_cent_leg)
        else
            call assemble_radial_dirac_setup_cached(k_abs, ib, geom, c, S11, &
                H0_11_neg, H0_22_neg)
        end if
        call dirac_overlap_factor(S11, L11, d_scale)
        if (aj <= -1.0_dp) then
            geom_leg = geom
            S11_leg = S11
            L11_leg = L11
            d_leg = d_scale
            have_leg = .true.
            leg_alpha = ak
            geom_use => geom_leg
        else
            geom_use => geom
        end if
    end if
    if (aj > -1.0_dp) then
        if (k_abs == 1) then
            V(:, 1) = Vin(:, 1) - Z/xq_gj1 - E_dirac_shift
        else
            V(:, 1) = matmul(P_proj, Vin(:, 1)) - Z/xq_gj1 - E_dirac_shift
        end if
        V(:, 2:) = Vin(:, 2:) - Z/xq(:, 2:) - E_dirac_shift
    else
        V = Vin - Z/xq - E_dirac_shift
    end if
    call assemble_radial_dirac_H_pair_cached(V, k_abs, ib, geom_use, c, &
        H0_11_neg, H0_22_neg, eimax_neg > 0, H, eimax_pos > 0, H_pos)
    do isign = 1, 2
        if (isign == 1) then
            kappa = -k_abs
            m_req = eimax_neg
            if (m_req <= 0) cycle
            H_cur => H
        else
            kappa = k_abs
            m_req = eimax_pos
            if (m_req <= 0) cycle
            H_cur => H_pos
        end if
        call solve_dirac_irange_factored(H_cur, S11, L11, d_scale, 1, m_req, &
            lam, D, refine_iters=2, kd_band=p)
        do i = 1, m_req
            if (focc(i, kappa) < tiny(1._dp)) cycle

            call c2fullc2(in, ib, D(:Nb, i), fullc)
            call fe2quad_core(xe, xin, in, fullc, phihq, uq)
            rho0 = rho0 - focc(i, kappa)*uq**2*xq_pow(:, :, kappa)
            call fe2quad_gj_core(xe(:2), xin, in(:, 1:1), fullc, phihq, &
                phihq_m1, uq(:, :1))
            uq1 = uq(:, 1)
            rho1(:, 1) = rho1(:, 1) - focc(i, kappa)*uq1**2*xq2_pow1(:, kappa)

            call c2fullc2(in, ib, D(Nb + 1:, i), fullc)
            call fe2quad_core(xe, xin, in, fullc, phihq, uq)
            rho0 = rho0 - focc(i, kappa)*uq**2*xq_pow(:, :, kappa)
            call fe2quad_gj_core(xe(:2), xin, in(:, 1:1), fullc, phihq, &
                phihq_m1, uq(:, :1))
            uq1 = uq(:, 1)
            rho1(:, 1) = rho1(:, 1) - focc(i, kappa)*uq1**2*xq2_pow1(:, kappa)

            idx = idx + 1
            eng(focc_idx(i, kappa)) = lam(i)/(sqrt(c**4 + lam(i)) + c**2) &
                + E_dirac_shift
        end do
    end do
end do
end subroutine


subroutine solve_dirac(Z, p, xiq, wtq, xe, eps, energies, Etot, V, DOFs)
integer, intent(in) :: Z, p
real(dp), intent(in) :: xe(:)        ! element coordinates
real(dp), intent(in) :: xiq(:)       ! quadrature points
real(dp), intent(in) :: wtq(:)       ! quadrature weights
real(dp), intent(in) :: eps
real(dp), allocatable, intent(out) :: energies(:)
real(dp), intent(out) :: Etot
real(dp), intent(out) :: V(:,:)       ! SCF potential
integer, intent(out) :: DOFs

integer :: n, Nq
real(dp), allocatable :: D(:,:), lam(:)
real(dp), allocatable, target :: H_neg(:,:), H_pos(:,:)
real(dp), allocatable :: D_prev(:,:,:), lam_prev(:,:)
logical, allocatable :: has_prev(:)
type(dirac_band_cache_t), allocatable :: dirac_cache(:)
real(dp), allocatable :: xiq_gj(:,:)      ! quadrature points first element
real(dp), allocatable :: wtq_gj(:,:)      ! quadrature weights first element
real(dp), allocatable :: xin(:)       ! parent basis nodes
integer, allocatable :: ib(:, :)
integer, allocatable :: in(:, :)
real(dp), allocatable :: xq(:, :), fullc(:), uq(:,:), rho(:,:), Vee(:,:), &
    Vxc(:,:), exc(:,:), Vin(:,:), Vout(:,:), xn(:), xq2(:,:), rho0(:,:), rho1(:,:)
real(dp), allocatable :: phihq(:,:), dphihq(:,:), phihq_m1(:,:)
real(dp), allocatable :: phihq1(:,:), dphihq1(:,:)
type(dirac_geom_t), allocatable :: geom(:)
real(dp), allocatable :: xq_gj1(:,:), P_proj(:,:,:)
real(dp), allocatable :: S11(:,:,:), L11(:,:,:), d_scale(:,:)
real(dp), allocatable :: H0_11_neg(:,:,:), H0_22_neg(:,:,:)
real(dp), allocatable :: xq_pow(:,:,:), xq2_pow1(:,:)
integer, allocatable :: eimax_k(:)
type(poisson_gj_cache_t) :: pcache
integer :: Ne, Nb, Nn
real(dp), allocatable :: alpha_j(:), alpha(:)
integer :: kappa, i, Lmin, Lmax, Kmax, k_abs, kap_rep, max_m
logical :: has_neg, has_pos
real(dp), allocatable :: focc(:,:), focc_idx_r(:,:), tmp(:)
real(dp) :: scf_alpha, scf_L2_eps, scf_eig_eps
integer, parameter :: mixing_scheme_linear = 1, mixing_scheme_pulay = 3
integer :: mixing_scheme
integer, allocatable :: no(:), lo(:), so(:), focc_idx(:,:)
real(dp), allocatable :: fo_idx(:), fo(:)
real(dp) :: T_s, E_ee, E_en, EE_xc, prev_scf_err, cur_scf_err
integer :: nband, scf_max_iter, iter
real(dp), allocatable :: prev_eng(:)
logical :: refine_active

Nq = size(xiq)
Ne = size(xe) - 1
mixing_scheme = mixing_scheme_pulay

call get_atomic_states_rel_focc(Z, focc)
call get_atomic_states_rel(Z, no, lo, so, fo)
allocate(fo_idx(size(fo)))
do i = 1, size(fo_idx)
    fo_idx(i) = i
end do
call nlsf2focc(no, lo, so, fo_idx, focc_idx_r)
allocate(focc_idx(size(focc_idx_r, 1), lbound(focc, 2):ubound(focc, 2)))
focc_idx = int(focc_idx_r)

Lmax = ubound(focc, 2)
Lmin = lbound(focc, 2)

allocate(alpha(Lmin:Lmax), alpha_j(Lmin:Lmax))
! kappa = 0 is not a Dirac channel. -2 selects Gauss-Legendre.
alpha = 0.0_dp
alpha_j = -2.0_dp

do kappa = Lmin, Lmax
    if (kappa == 0) cycle
    alpha(kappa) = sqrt(kappa**2 - Z**2/c**2)
    alpha_j(kappa) = 2*alpha(kappa) - 2
end do

Nn = Ne*p + 1
allocate(xin(p + 1))
call get_parent_nodes(2, p, xin)
allocate(in(p + 1, Ne), ib(p + 1, Ne))
call define_connect(2, 1, Ne, p, in, ib)
Nb = maxval(ib)
if (.not. (Nn == maxval(in))) error stop 'Size mismatch'
allocate(xq(Nq, Ne), xn(Nn))
call get_quad_pts(xe, xiq, xq)
call get_nodes(xe, xin, xn)

allocate(xiq_gj(Nq, Lmin:Lmax), wtq_gj(Nq, Lmin:Lmax))
do kappa = Lmin, Lmax
    if (kappa == 0) cycle
    if (alpha_j(kappa) > -1.0_dp) then
        if (kappa > 0 .and. -kappa >= Lmin) then
            if (alpha_j(-kappa) > -1.0_dp .and. &
                    abs(alpha_j(kappa) - alpha_j(-kappa)) <= 1.0e-15_dp) then
                xiq_gj(:, kappa) = xiq_gj(:, -kappa)
                wtq_gj(:, kappa) = wtq_gj(:, -kappa)
            else
                call gauss_jacobi_rule(Nq, 0.0_dp, alpha_j(kappa), &
                    xiq_gj(:, kappa), wtq_gj(:, kappa))
            end if
        else
            call gauss_jacobi_rule(Nq, 0.0_dp, alpha_j(kappa), &
                xiq_gj(:, kappa), wtq_gj(:, kappa))
        end if
    else
        xiq_gj(:, kappa) = xiq
        wtq_gj(:, kappa) = wtq
    end if
end do

allocate(phihq(Nq, p + 1), dphihq(Nq, p + 1), phihq_m1(Nq, p + 1))
call tabulate_phih_dphih(xin, xiq, phihq, dphihq)
if (alpha_j(-1) > -1.0_dp) then
    call tabulate_phih(xin, xiq_gj(:, -1), phihq_m1)
else
    phihq_m1 = phihq
end if

n = Nb*2
DOFs = n
Kmax = max(abs(Lmin), abs(Lmax))
allocate(D(n, n), lam(n), fullc(Nn), uq(Nq, Ne), rho(Nq, Ne))
allocate(H_neg(n, n), H_pos(n, n))
allocate(Vee(Nq, Ne), Vxc(Nq, Ne), exc(Nq, Ne), Vin(Nq, Ne), Vout(Nq, Ne))
allocate(xq2(Nq, Ne), rho0(Nq, Ne), rho1(Nq, Ne))
allocate(geom(Kmax))
allocate(S11(Nb, Nb, Kmax), L11(Nb, Nb, Kmax), d_scale(Nb, Kmax))
allocate(H0_11_neg(Nb, Nb, Kmax), H0_22_neg(Nb, Nb, Kmax))
allocate(P_proj(Nq, Nq, Kmax), xq_gj1(Nq, Kmax))
allocate(xq_pow(Nq, Ne, Kmax), xq2_pow1(Nq, Kmax), eimax_k(Lmin:Lmax))
allocate(phihq1(Nq, p + 1), dphihq1(Nq, p + 1))

nband = count(focc > 0)
scf_max_iter = 100
scf_alpha = 0.4_dp
scf_L2_eps = 1e-4_dp
scf_eig_eps = eps

allocate(tmp(Nq*Ne))
allocate(energies(nband), prev_eng(nband))
prev_eng = 1.0e12_dp
prev_scf_err = 1.0e12_dp
refine_active = .false.
xq2 = xq
call get_quad_pts(xe(:2), xiq_gj(:, -1), xq2(:, 1:1))
Vin = reshape(thomas_fermi_potential(reshape(xq2, [Nq*Ne]), Z), [Nq, Ne]) + Z/xq2

eimax_k = 0
do kappa = Lmin, Lmax
    if (kappa == 0) cycle
    do i = 1, size(focc, 1)
        if (focc(i, kappa) > tiny(1._dp)) eimax_k(kappa) = i
    end do
end do
max_m = max(1, maxval(eimax_k))
allocate(D_prev(n, max_m, Lmin:Lmax), lam_prev(max_m, Lmin:Lmax))
allocate(has_prev(Lmin:Lmax), dirac_cache(Lmin:Lmax))
D_prev = 0
lam_prev = 0
has_prev = .false.
do k_abs = 1, Kmax
    has_neg = -k_abs >= Lmin .and. -k_abs <= Lmax
    has_pos = k_abs >= Lmin .and. k_abs <= Lmax
    if (.not. (has_neg .or. has_pos)) cycle
    if (has_neg) then
        kap_rep = -k_abs
    else
        kap_rep = k_abs
    end if
    xq_pow(:, :, k_abs) = xq**alpha_j(kap_rep)
    xq2_pow1(:, k_abs) = xq2(:, 1)**alpha_j(kap_rep)
    if (alpha_j(kap_rep) > -1.0_dp) then
        call tabulate_phih_dphih(xin, xiq_gj(:, kap_rep), phihq1, dphihq1)
        xq_gj1(:, k_abs) = (xe(2) - xe(1))/2*xiq_gj(:, kap_rep) &
            + (xe(2) + xe(1))/2
        if (k_abs == 1) then
            P_proj(:, :, k_abs) = 0.0_dp
            do i = 1, Nq
                P_proj(i, i, k_abs) = 1.0_dp
            end do
        else
            call proj_fn_setup(Nq - 1, xe(:2), xiq_gj(:, -1), wtq_gj(:, -1), &
                xiq_gj(:, kap_rep), P_proj(:, :, k_abs))
        end if
        call dirac_geom_setup(xin, xe, xiq, wtq, xiq_gj(:, kap_rep), &
            wtq_gj(:, kap_rep), phihq, dphihq, phihq1, dphihq1, &
            alpha(kap_rep), alpha_j(kap_rep), geom(k_abs))
    else
        xq_gj1(:, k_abs) = xq(:, 1)
        P_proj(:, :, k_abs) = 0.0_dp
        do i = 1, Nq
            P_proj(i, i, k_abs) = 1.0_dp
        end do
        call dirac_geom_setup(xin, xe, xiq, wtq, xiq, wtq, phihq, dphihq, &
            phihq, dphihq, alpha(kap_rep), alpha_j(kap_rep), geom(k_abs))
    end if
    call assemble_radial_dirac_setup_cached(k_abs, ib, geom(k_abs), c, &
        S11(:, :, k_abs), H0_11_neg(:, :, k_abs), H0_22_neg(:, :, k_abs))
    call dirac_overlap_factor(S11(:, :, k_abs), L11(:, :, k_abs), &
        d_scale(:, k_abs))
end do
call poisson_gj_setup(xe, xiq, wtq, xiq_gj(:, -1), wtq_gj(:, -1), &
    alpha_j(-1), pcache)

iter = 0
select case (mixing_scheme)
    case (mixing_scheme_linear)
        call mixing_linear(Ffunc, integral, reshape(Vin, [Nq*Ne]), &
            nband, scf_max_iter, scf_alpha, scf_L2_eps, scf_eig_eps, tmp)
    case (mixing_scheme_pulay)
        call mixing_pulay(Ffunc, integral, matvec, matmat, reshape(Vin, [Nq*Ne]), &
            nband, scf_max_iter, scf_alpha, scf_L2_eps, scf_eig_eps, tmp, 5, 1)
    case default
        error stop "Type of mixing not implemented."
end select

contains

    subroutine Ffunc(x, y, eng)
    ! Converge Vee+Vxc only (the other components are constant)
    real(dp), intent(in) :: x(:)
    real(dp), intent(out) :: y(:), eng(:)
    integer :: idx, k_abs, kappa, m_req, isign, eimax_neg, eimax_pos
    logical :: has_neg, has_pos, ok
    real(dp) :: uq1(Nq), aj
    real(dp), pointer :: H_cur(:, :)
    iter = iter + 1
    print *, "SCF iteration:", iter
    Vin = reshape(x, shape(Vin))
    rho = 0
    idx = 0
    rho0 = 0
    rho1 = 0
    V = Vin - Z/xq
    do k_abs = 1, Kmax
        has_neg = -k_abs >= Lmin .and. -k_abs <= Lmax
        has_pos = k_abs >= Lmin .and. k_abs <= Lmax
        eimax_neg = 0
        eimax_pos = 0
        if (has_neg) eimax_neg = eimax_k(-k_abs)
        if (has_pos) eimax_pos = eimax_k(k_abs)
        if (eimax_neg <= 0 .and. eimax_pos <= 0) cycle
        if (has_neg) then
            aj = alpha_j(-k_abs)
        else
            aj = alpha_j(k_abs)
        end if
        if (aj > -1.0_dp) then
            if (k_abs == 1) then
                V(:, 1) = Vin(:, 1) - Z/xq_gj1(:, k_abs)
            else
                V(:, 1) = matmul(P_proj(:, :, k_abs), Vin(:, 1)) - Z/xq_gj1(:, k_abs)
            end if
            V(:, 2:) = Vin(:, 2:) - Z/xq(:, 2:)
        else
            V = Vin - Z/xq
        end if
        call assemble_radial_dirac_H_pair_cached(V, k_abs, ib, geom(k_abs), c, &
            H0_11_neg(:, :, k_abs), H0_22_neg(:, :, k_abs), &
            eimax_neg > 0, H_neg, eimax_pos > 0, H_pos)
        do isign = 1, 2
            if (isign == 1) then
                kappa = -k_abs
                m_req = eimax_neg
                if (m_req <= 0) cycle
                H_cur => H_neg
            else
                kappa = k_abs
                m_req = eimax_pos
                if (m_req <= 0) cycle
                H_cur => H_pos
            end if
            ok = .false.
            if (has_prev(kappa) .and. iter >= 2) then
                call solve_dirac_band_warm(H_cur, S11(:, :, k_abs), &
                    d_scale(:, k_abs), p, m_req, lam_prev(:, kappa), &
                    D_prev(:, :, kappa), refine_active, ok, &
                    cache=dirac_cache(kappa))
            end if
            if (.not. ok) then
                call solve_dirac_irange_factored(H_cur, S11(:, :, k_abs), &
                    L11(:, :, k_abs), d_scale(:, k_abs), 1, m_req, lam, D, &
                    refine_iters=merge(2, 0, refine_active), kd_band=p)
                lam_prev(1:m_req, kappa) = lam(1:m_req)
                D_prev(:, 1:m_req, kappa) = D(:, 1:m_req)
                has_prev(kappa) = .true.
            end if
            do i = 1, m_req
                if (focc(i, kappa) < tiny(1._dp)) cycle

                call c2fullc2(in, ib, D_prev(:Nb, i, kappa), fullc)
                call fe2quad_core(xe, xin, in, fullc, phihq, uq)
                rho0 = rho0 - focc(i, kappa)*uq**2*xq_pow(:, :, k_abs)
                call fe2quad_gj_core(xe(:2), xin, in(:, 1:1), fullc, phihq, &
                    phihq_m1, uq(:, 1:1))
                uq1 = uq(:, 1)
                rho1(:, 1) = rho1(:, 1) - focc(i, kappa)*uq1**2*xq2_pow1(:, k_abs)

                call c2fullc2(in, ib, D_prev(Nb + 1:, i, kappa), fullc)
                call fe2quad_core(xe, xin, in, fullc, phihq, uq)
                rho0 = rho0 - focc(i, kappa)*uq**2*xq_pow(:, :, k_abs)
                call fe2quad_gj_core(xe(:2), xin, in(:, 1:1), fullc, phihq, &
                    phihq_m1, uq(:, 1:1))
                uq1 = uq(:, 1)
                rho1(:, 1) = rho1(:, 1) - focc(i, kappa)*uq1**2*xq2_pow1(:, k_abs)

                idx = idx + 1
                eng(focc_idx(i, kappa)) = lam_prev(i, kappa) &
                    /(sqrt(c**4 + lam_prev(i, kappa)) + c**2)
            end do
        end do
    end do
    if (.not. (size(eng) == idx)) error stop 'Size mismatch in energy array'
    cur_scf_err = maxval(abs(eng - prev_eng))
    if (.not. refine_active .and. iter >= 2) then
        if (eps <= 1.0e-6_dp) then
            if (cur_scf_err < max(1.0e-6_dp, 100.0_dp*eps) &
                    .or. (cur_scf_err < 1.0e-5_dp .and. cur_scf_err > prev_scf_err) &
                    .or. iter >= 18) then
                refine_active = .true.
            end if
        else if (iter >= 25) then
            refine_active = .true.
        end if
    end if
    prev_scf_err = cur_scf_err
    prev_eng = eng
    energies = eng

    ! Element 1 of the density lives on the kappa = -1 Gauss-Jacobi grid.
    rho0(:, 1) = rho1(:, 1)
    rho = rho0/(4*pi)
    Vee = hartree_potential_gj_cached(pcache, -rho0)

    call xc_vwn3(size(rho), -rho, .true., c, exc, Vxc)
    Vout = Vee + Vxc
    y = reshape(Vout, shape(y))

    call total_energy(xe, xiq, wtq, xiq_gj(:, -1), wtq_gj(:, -1), alpha_j(-1), fo, energies, &
        Vin - Z/xq2, Vee, -Z/xq2, exc, xq2, -rho, T_s, E_ee, E_en, EE_xc, Etot)
    end subroutine

    real(dp) function integral(x)
    real(dp), intent(in) :: x(:)
    integral = integrate2(xe, xiq, xiq_gj(:, -1), wtq, wtq_gj(:, -1), alpha_j(-1), &
        reshape(x, shape(uq)))
    end function

    function matvec(A, b) result(r)
    real(dp), intent(in) :: A(:,:), b(:)
    real(dp) :: r(size(A, 1))
    r = matmul(A, b)
    end function

    function matmat(A, B) result(r)
    real(dp), intent(in) :: A(:,:), B(:,:)
    real(dp) :: r(size(A, 1), size(B, 2))
    r = matmul(A, B)
    end function

    subroutine total_energy(xe, xiq, wtq, xiq1, wtq1, alpha, fo, ks_energies, V_in, V_h, &
        V_coulomb, e_xc, R, n, T_s, E_ee, E_en, EE_xc, Etot)
    real(dp), intent(in) :: xe(:), xiq(:), xiq1(:), wtq(:), wtq1(:), alpha
    real(dp), intent(in) :: R(:,:)
    real(dp), intent(in) :: fo(:), ks_energies(:)
    real(dp), intent(in) :: V_in(:,:)
    real(dp), intent(in) :: V_h(:,:)
    real(dp), intent(in) :: V_coulomb(:,:)
    real(dp), intent(in) :: e_xc(:,:)
    real(dp), intent(in) :: n(:,:)
    real(dp), intent(out) :: Etot
    real(dp), intent(out) :: T_s, E_ee, E_en, EE_xc
    real(dp) :: rho(size(n, 1), size(n, 2))
    real(dp) :: E_c, E_band
    rho = -n
    E_band = repro_sum(fo*ks_energies)
    T_s = E_band + 4*pi*integrate2(xe, xiq, xiq1, wtq, wtq1, alpha, V_in*rho*R**2)
    E_ee = -2*pi*integrate2(xe, xiq, xiq1, wtq, wtq1, alpha, V_h*rho*R**2)
    E_en = 4*pi*integrate2(xe, xiq, xiq1, wtq, wtq1, alpha, (-V_coulomb)*rho*R**2)
    E_c = E_ee + E_en
    EE_xc = -4*pi*integrate2(xe, xiq, xiq1, wtq, wtq1, alpha, e_xc*rho*R**2)
    Etot = T_s + E_c + EE_xc
    end subroutine

end subroutine

subroutine csolve_dirac(Z, p, xiq, wtq, xe, eps, Nq, Ne, nenergies, energies, &
        Etot, V) bind(c)
integer(c_int), intent(in) :: Z, p, Nq, Ne, nenergies
real(c_double), intent(in) :: xe(Ne)
real(c_double), intent(in) :: xiq(Nq)
real(c_double), intent(in) :: wtq(Nq)
real(c_double), intent(in) :: eps
real(c_double), intent(out) :: energies(nenergies)
real(c_double), intent(out) :: Etot
real(c_double), intent(out) :: V(size(xiq), size(xe) - 1)
integer :: DOFs
real(dp), allocatable :: energies2(:)

call solve_dirac(Z, p, xiq, wtq, xe, eps, energies2, Etot, V, DOFs)
energies = energies2
end subroutine

end module
