module dirac

use types, only: dp
use feutils, only: define_connect, get_quad_pts, get_parent_nodes, &
    c2fullc2, fe2quad_core, fe2quad_gj_core, get_nodes, &
    phih_array, dphih_array, proj_fn_setup, integrate2
use GaussJacobiQuad, only: gauss_jacobi_rule
use fe, only: assemble_radial_dirac_setup, assemble_radial_dirac_H_update
use constants, only: pi, c => c_1986
use hartree_screening, only: poisson_gj_cache_t, poisson_gj_setup, &
    hartree_potential_gj_cached
use xc, only: xc_vwn3
use mixings, only: mixing_linear, mixing_pulay
use states, only: get_atomic_states_rel_focc, nlsf2focc, get_atomic_states_rel
use energies, only: thomas_fermi_potential
use iso_c_binding, only: c_double, c_int
use rgsafemath, only: repro_sum
use solvers, only: dirac_overlap_factor, solve_dirac_irange_factored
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
real(dp), intent(inout) :: D(:,:), H(:,:), lam(:), eng(:)
real(dp), intent(out) :: V(:,:)
integer, intent(out) :: idx
real(dp), intent(in) :: E_dirac_shift
integer :: kappa, i, al, p
real(dp) :: uq1(Nq)
real(dp), allocatable :: phihq(:,:), dphihq(:,:)
real(dp), allocatable :: phihq_gj(:,:,:), dphihq_gj(:,:,:)
real(dp), allocatable :: xq_gj1(:,:), P_proj(:,:,:)
real(dp), allocatable :: S11(:,:,:), L11(:,:,:), d_scale(:,:), H0_11(:,:,:), H0_22(:,:,:)
real(dp), allocatable :: xq_pow(:,:,:), xq2_pow1(:,:)
integer, allocatable :: eimax_k(:)

p = size(xin) - 1
allocate(phihq(Nq, p+1), dphihq(Nq, p+1))
allocate(phihq_gj(Nq, p+1, Lmin:Lmax), dphihq_gj(Nq, p+1, Lmin:Lmax))
allocate(xq_gj1(Nq, Lmin:Lmax), P_proj(Nq, Nq, Lmin:Lmax))
allocate(S11(Nb, Nb, Lmin:Lmax), L11(Nb, Nb, Lmin:Lmax), d_scale(Nb, Lmin:Lmax))
allocate(H0_11(Nb, Nb, Lmin:Lmax), H0_22(Nb, Nb, Lmin:Lmax))
allocate(xq_pow(Nq, size(xq, 2), Lmin:Lmax), xq2_pow1(Nq, Lmin:Lmax))
allocate(eimax_k(Lmin:Lmax))

do al = 1, p+1
    call phih_array(xin, al, xiq, phihq(:, al))
    call dphih_array(xin, al, xiq, dphihq(:, al))
end do

eimax_k = 0
do kappa = Lmin, Lmax
    if (kappa == 0) cycle
    if (alpha_j(kappa) > -1.0_dp) then
        do al = 1, p+1
            call phih_array(xin, al, xiq_gj(:, kappa), phihq_gj(:, al, kappa))
            call dphih_array(xin, al, xiq_gj(:, kappa), dphihq_gj(:, al, kappa))
        end do
        xq_gj1(:, kappa) = (xe(2) - xe(1))/2*xiq_gj(:, kappa) + (xe(2) + xe(1))/2
        xq1(:, 1) = xq_gj1(:, kappa)
        if (kappa == -1) then
            P_proj(:, :, kappa) = 0.0_dp
            do i = 1, Nq
                P_proj(i, i, kappa) = 1.0_dp
            end do
        else
            call proj_fn_setup(Nq - 1, xe(:2), xiq_gj(:, -1), wtq_gj(:, -1), &
                xiq_gj(:, kappa), P_proj(:, :, kappa))
        end if
        call assemble_radial_dirac_setup(kappa, xin, xe, ib, xiq, wtq, &
            xiq_gj(:, kappa), wtq_gj(:, kappa), phihq, dphihq, &
            phihq_gj(:, :, kappa), dphihq_gj(:, :, kappa), &
            alpha(kappa), alpha_j(kappa), c, S11(:, :, kappa), &
            H0_11(:, :, kappa), H0_22(:, :, kappa))
    else
        phihq_gj(:, :, kappa) = phihq
        dphihq_gj(:, :, kappa) = dphihq
        xq_gj1(:, kappa) = xq(:, 1)
        call assemble_radial_dirac_setup(kappa, xin, xe, ib, xiq, wtq, &
            xiq, wtq, phihq, dphihq, phihq, dphihq, &
            alpha(kappa), alpha_j(kappa), c, S11(:, :, kappa), &
            H0_11(:, :, kappa), H0_22(:, :, kappa))
    end if
    call dirac_overlap_factor(S11(:, :, kappa), L11(:, :, kappa), d_scale(:, kappa))
    do i = 1, size(focc, 1)
        if (focc(i, kappa) > tiny(1._dp)) eimax_k(kappa) = i
    end do
    xq_pow(:, :, kappa) = xq**alpha_j(kappa)
    xq2_pow1(:, kappa) = xq2(:, 1)**alpha_j(kappa)
end do

V = Vin - Z/xq - E_dirac_shift
idx = 0
do kappa = Lmin, Lmax
    if (kappa == 0) cycle
    if (eimax_k(kappa) == 0) cycle
    if (alpha_j(kappa) > -1.0_dp) then
        if (kappa == -1) then
            V(:, 1) = Vin(:, 1) - Z/xq_gj1(:, kappa) - E_dirac_shift
        else
            V(:, 1) = matmul(P_proj(:, :, kappa), Vin(:, 1)) &
                - Z/xq_gj1(:, kappa) - E_dirac_shift
        end if
        V(:, 2:) = Vin(:, 2:) - Z/xq(:, 2:) - E_dirac_shift
        call assemble_radial_dirac_H_update(V, kappa, xin, xe, ib, xiq, wtq, &
            xiq_gj(:, kappa), wtq_gj(:, kappa), phihq, dphihq, &
            phihq_gj(:, :, kappa), dphihq_gj(:, :, kappa), &
            alpha(kappa), alpha_j(kappa), c, &
            H0_11(:, :, kappa), H0_22(:, :, kappa), H)
    else
        V = Vin - Z/xq - E_dirac_shift
        call assemble_radial_dirac_H_update(V, kappa, xin, xe, ib, xiq, wtq, &
            xiq, wtq, phihq, dphihq, phihq, dphihq, &
            alpha(kappa), alpha_j(kappa), c, &
            H0_11(:, :, kappa), H0_22(:, :, kappa), H)
    end if
    call solve_dirac_irange_factored(H, S11(:, :, kappa), L11(:, :, kappa), &
        d_scale(:, kappa), 1, eimax_k(kappa), lam, D)
    do i = 1, eimax_k(kappa)
        if (focc(i, kappa) < tiny(1._dp)) cycle

        call c2fullc2(in, ib, D(:Nb, i), fullc)
        call fe2quad_core(xe, xin, in, fullc, phihq, uq)
        rho0 = rho0 - focc(i, kappa)*uq**2*xq_pow(:, :, kappa)
        call fe2quad_gj_core(xe(:2), xin, in(:, 1:1), fullc, phihq, &
            phihq_gj(:, :, -1), uq(:, :1))
        uq1 = uq(:, 1)
        rho1(:, 1) = rho1(:, 1) - focc(i, kappa)*uq1**2*xq2_pow1(:, kappa)

        call c2fullc2(in, ib, D(Nb + 1:, i), fullc)
        call fe2quad_core(xe, xin, in, fullc, phihq, uq)
        rho0 = rho0 - focc(i, kappa)*uq**2*xq_pow(:, :, kappa)
        call fe2quad_gj_core(xe(:2), xin, in(:, 1:1), fullc, phihq, &
            phihq_gj(:, :, -1), uq(:, :1))
        uq1 = uq(:, 1)
        rho1(:, 1) = rho1(:, 1) - focc(i, kappa)*uq1**2*xq2_pow1(:, kappa)

        idx = idx + 1
        eng(focc_idx(i, kappa)) = lam(i)/(sqrt(c**4 + lam(i)) + c**2) + E_dirac_shift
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
real(dp), allocatable :: H(:,:), D(:,:), lam(:)
real(dp), allocatable :: xiq_gj(:,:)      ! quadrature points first element
real(dp), allocatable :: wtq_gj(:,:)      ! quadrature weights first element
real(dp), allocatable :: xin(:)       ! parent basis nodes
integer, allocatable :: ib(:, :)
integer, allocatable :: in(:, :)
real(dp), allocatable :: xq(:, :), fullc(:), uq(:,:), rho(:,:), Vee(:,:), &
    Vxc(:,:), exc(:,:), Vin(:,:), Vout(:,:), xn(:), xq2(:,:), rho0(:,:), rho1(:,:)
real(dp), allocatable :: phihq(:,:), dphihq(:,:)
real(dp), allocatable :: phihq_gj(:,:,:), dphihq_gj(:,:,:)
real(dp), allocatable :: xq_gj1(:,:), P_proj(:,:,:)
real(dp), allocatable :: S11(:,:,:), L11(:,:,:), d_scale(:,:), H0_11(:,:,:), H0_22(:,:,:)
real(dp), allocatable :: xq_pow(:,:,:), xq2_pow1(:,:)
integer, allocatable :: eimax_k(:)
type(poisson_gj_cache_t) :: pcache
integer :: Ne, Nb, Nn
real(dp), allocatable :: alpha_j(:), alpha(:)
integer :: kappa, i, Lmin, Lmax, al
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
        call gauss_jacobi_rule(Nq, 0.0_dp, alpha_j(kappa), &
            xiq_gj(:, kappa), wtq_gj(:, kappa))
    else
        xiq_gj(:, kappa) = xiq
        wtq_gj(:, kappa) = wtq
    end if
end do

allocate(phihq(Nq, p + 1), dphihq(Nq, p + 1))
allocate(phihq_gj(Nq, p + 1, Lmin:Lmax), dphihq_gj(Nq, p + 1, Lmin:Lmax))
allocate(xq_gj1(Nq, Lmin:Lmax), P_proj(Nq, Nq, Lmin:Lmax))
do al = 1, p + 1
    call phih_array(xin, al, xiq, phihq(:, al))
    call dphih_array(xin, al, xiq, dphihq(:, al))
end do
do kappa = Lmin, Lmax
    if (kappa == 0) cycle
    if (alpha_j(kappa) > -1.0_dp) then
        do al = 1, p + 1
            call phih_array(xin, al, xiq_gj(:, kappa), phihq_gj(:, al, kappa))
            call dphih_array(xin, al, xiq_gj(:, kappa), dphihq_gj(:, al, kappa))
        end do
        xq_gj1(:, kappa) = (xe(2) - xe(1))/2*xiq_gj(:, kappa) + (xe(2) + xe(1))/2
        if (kappa == -1) then
            P_proj(:, :, kappa) = 0.0_dp
            do i = 1, Nq
                P_proj(i, i, kappa) = 1.0_dp
            end do
        else
            call proj_fn_setup(Nq - 1, xe(:2), xiq_gj(:, -1), wtq_gj(:, -1), &
                xiq_gj(:, kappa), P_proj(:, :, kappa))
        end if
    else
        phihq_gj(:, :, kappa) = phihq
        dphihq_gj(:, :, kappa) = dphihq
        xq_gj1(:, kappa) = xq(:, 1)
    end if
end do

n = Nb*2
DOFs = n
allocate(H(n, n), D(n, n), lam(n), fullc(Nn), uq(Nq, Ne), rho(Nq, Ne))
allocate(Vee(Nq, Ne), Vxc(Nq, Ne), exc(Nq, Ne), Vin(Nq, Ne), Vout(Nq, Ne))
allocate(xq2(Nq, Ne), rho0(Nq, Ne), rho1(Nq, Ne))
allocate(S11(Nb, Nb, Lmin:Lmax), L11(Nb, Nb, Lmin:Lmax), d_scale(Nb, Lmin:Lmax))
allocate(H0_11(Nb, Nb, Lmin:Lmax), H0_22(Nb, Nb, Lmin:Lmax))
allocate(xq_pow(Nq, Ne, Lmin:Lmax), xq2_pow1(Nq, Lmin:Lmax), eimax_k(Lmin:Lmax))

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
    xq_pow(:, :, kappa) = xq**alpha_j(kappa)
    xq2_pow1(:, kappa) = xq2(:, 1)**alpha_j(kappa)
    if (alpha_j(kappa) > -1.0_dp) then
        call assemble_radial_dirac_setup(kappa, xin, xe, ib, xiq, wtq, &
            xiq_gj(:, kappa), wtq_gj(:, kappa), phihq, dphihq, &
            phihq_gj(:, :, kappa), dphihq_gj(:, :, kappa), &
            alpha(kappa), alpha_j(kappa), c, S11(:, :, kappa), &
            H0_11(:, :, kappa), H0_22(:, :, kappa))
    else
        call assemble_radial_dirac_setup(kappa, xin, xe, ib, xiq, wtq, &
            xiq, wtq, phihq, dphihq, phihq, dphihq, &
            alpha(kappa), alpha_j(kappa), c, S11(:, :, kappa), &
            H0_11(:, :, kappa), H0_22(:, :, kappa))
    end if
    call dirac_overlap_factor(S11(:, :, kappa), L11(:, :, kappa), d_scale(:, kappa))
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
    integer :: idx
    real(dp) :: uq1(Nq)
    iter = iter + 1
    print *, "SCF iteration:", iter
    Vin = reshape(x, shape(Vin))
    rho = 0
    idx = 0
    rho0 = 0
    rho1 = 0
    V = Vin - Z/xq
    do kappa = Lmin, Lmax
        if (kappa == 0) cycle
        if (eimax_k(kappa) == 0) cycle
        if (alpha_j(kappa) > -1.0_dp) then
            if (kappa == -1) then
                V(:, 1) = Vin(:, 1) - Z/xq_gj1(:, kappa)
            else
                V(:, 1) = matmul(P_proj(:, :, kappa), Vin(:, 1)) - Z/xq_gj1(:, kappa)
            end if
            V(:, 2:) = Vin(:, 2:) - Z/xq(:, 2:)
            call assemble_radial_dirac_H_update(V, kappa, xin, xe, ib, xiq, wtq, &
                xiq_gj(:, kappa), wtq_gj(:, kappa), phihq, dphihq, &
                phihq_gj(:, :, kappa), dphihq_gj(:, :, kappa), &
                alpha(kappa), alpha_j(kappa), c, &
                H0_11(:, :, kappa), H0_22(:, :, kappa), H)
        else
            V = Vin - Z/xq
            call assemble_radial_dirac_H_update(V, kappa, xin, xe, ib, xiq, wtq, &
                xiq, wtq, phihq, dphihq, phihq, dphihq, &
                alpha(kappa), alpha_j(kappa), c, &
                H0_11(:, :, kappa), H0_22(:, :, kappa), H)
        end if
        call solve_dirac_irange_factored(H, S11(:, :, kappa), L11(:, :, kappa), &
            d_scale(:, kappa), 1, eimax_k(kappa), lam, D, &
            refine_iters=merge(2, 0, refine_active))
        do i = 1, eimax_k(kappa)
            if (focc(i, kappa) < tiny(1._dp)) cycle

            call c2fullc2(in, ib, D(:Nb, i), fullc)
            call fe2quad_core(xe, xin, in, fullc, phihq, uq)
            rho0 = rho0 - focc(i, kappa)*uq**2*xq_pow(:, :, kappa)
            call fe2quad_gj_core(xe(:2), xin, in(:, 1:1), fullc, phihq, &
                phihq_gj(:, :, -1), uq(:, 1:1))
            uq1 = uq(:, 1)
            rho1(:, 1) = rho1(:, 1) - focc(i, kappa)*uq1**2*xq2_pow1(:, kappa)

            call c2fullc2(in, ib, D(Nb + 1:, i), fullc)
            call fe2quad_core(xe, xin, in, fullc, phihq, uq)
            rho0 = rho0 - focc(i, kappa)*uq**2*xq_pow(:, :, kappa)
            call fe2quad_gj_core(xe(:2), xin, in(:, 1:1), fullc, phihq, &
                phihq_gj(:, :, -1), uq(:, 1:1))
            uq1 = uq(:, 1)
            rho1(:, 1) = rho1(:, 1) - focc(i, kappa)*uq1**2*xq2_pow1(:, kappa)

            idx = idx + 1
            eng(focc_idx(i, kappa)) = lam(i)/(sqrt(c**4 + lam(i)) + c**2)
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
