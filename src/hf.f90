module hf

use types, only: dp
use feutils, only: define_connect, get_quad_pts, get_parent_quad_pts_wts, &
                   get_parent_nodes, c2fullc2, fe2quad_core, get_nodes, &
                   integrate, tabulate_phih_dphih
use fe,     only: assemble_radial_S, assemble_radial_H_setup_band, &
                   assemble_radial_H_V_band
use constants, only: pi
use hartree_screening, only: assemble_poisson_A_band, hartree_potential3_band, &
                   poisson_gj_cache_t, poisson_gj_setup, hartree_potential_gj_cached
use mixings, only: mixing_anderson
use states,  only: get_atomic_states_nonrel_focc, nlf2focc, get_atomic_states_nonrel
use energies, only: thomas_fermi_potential
use solvers, only: solve_spd_band_setup, eig_band_cache_t, solve_eig_band_warm
use rgsafemath, only: repro_sum
implicit none
private
public solve_hf_schroed

contains

subroutine solve_hf_schroed(Z, p, xiq, wtq, xe, eps, energies, Etot, V, DOFs)
    integer, intent(in) :: Z, p
    real(dp), intent(in) :: xe(:), xiq(:), wtq(:)
    real(dp), intent(in) :: eps
    real(dp), allocatable, intent(out) :: energies(:)
    real(dp), intent(out) :: Etot
    real(dp), allocatable, intent(out) :: V(:,:)
    integer, intent(out) :: DOFs

    integer :: Nq, Ne, Nb, Nn, pp, Nb_p, Nn_p
    real(dp), allocatable :: xin(:), xn(:), xin_p(:), xn_p(:)
    integer, allocatable :: in(:, :), ib(:, :), in_p(:, :), ib_p(:, :)
    real(dp), allocatable :: xq(:, :), phihq(:,:), dphihq(:,:)
    real(dp), allocatable :: phihq_p(:,:), dphihq_p(:,:)

    integer :: n, Lmax, l, i, j, eimax, iter
    integer, allocatable :: no(:), lo(:), focc_idx(:,:)
    real(dp), allocatable :: focc(:,:), fo(:), fo_idx(:), focc_idx_r(:,:)

    real(dp), allocatable :: S(:), fullc(:)
    real(dp), allocatable :: AB_p(:,:)
    real(dp), allocatable :: H_kin_b(:,:), H_cent_b(:,:), H_V_b(:,:), H_b(:,:)
    real(dp), allocatable :: S_band(:,:), D_scaled(:,:), D_prev(:,:,:), lam_prev(:,:)
    logical, allocatable :: has_prev(:)
    type(eig_band_cache_t), allocatable :: eig_cache(:)
    type(poisson_gj_cache_t) :: pcache
    logical :: use_green_poisson

    real(dp), allocatable :: uq(:,:), rho(:,:), n_r(:,:), Vee(:,:), Vx(:,:), Vin(:,:), Vout(:,:), Veff(:,:)
    real(dp), allocatable :: orbitals(:,:,:), orbital_densities(:,:,:)

    real(dp) :: scf_alpha, scf_L2_eps, scf_eig_eps
    integer :: nband, scf_max_iter
    real(dp), allocatable :: tmp(:)
    real(dp) :: Etot_Slater, Etot_old
    real(dp) :: E_x_LDA, E_H, E_band, En_coupling, E_x_exact

    real(dp) :: xiq_lob(p+1), wtq_lob(p+1)

    Nq = size(xiq)
    Ne = size(xe) - 1

    call get_parent_quad_pts_wts(2, p+1, xiq_lob, wtq_lob)

    call get_atomic_states_nonrel_focc(Z, focc)
    call get_atomic_states_nonrel(Z, no, lo, fo)
    Lmax = ubound(focc, 2)

    Nn = Ne*p + 1
    allocate(xin(p+1));  call get_parent_nodes(2, p, xin)
    allocate(in(p+1,Ne), ib(p+1,Ne)); call define_connect(1, 1, Ne, p, in, ib)
    Nb = maxval(ib)
    if (Nn /= maxval(in)) error stop 'Wrong size for Nn'
    DOFs = Nb

    allocate(xq(Nq,Ne)); call get_quad_pts(xe, xiq, xq)
    allocate(xn(Nn));    call get_nodes(xe, xin, xn)

    allocate(phihq(Nq,p+1), dphihq(Nq,p+1))
    call tabulate_phih_dphih(xin, xiq, phihq, dphihq)

    use_green_poisson = (abs(xe(1)) <= tiny(1.0_dp))
    if (use_green_poisson) then
        call poisson_gj_setup(xe, xiq, wtq, xiq, wtq, -2.0_dp, pcache)
    else
        pp = 2*p
        Nn_p = Ne*pp + 1
        allocate(xin_p(pp+1));  call get_parent_nodes(2, pp, xin_p)
        allocate(in_p(pp+1,Ne), ib_p(pp+1,Ne)); call define_connect(2, 1, Ne, pp, in_p, ib_p)
        Nb_p = maxval(ib_p)
        if (Nn_p /= maxval(in_p)) error stop 'Wrong size for Nn_p'
        allocate(xn_p(Nn_p));   call get_nodes(xe, xin_p, xn_p)
        allocate(phihq_p(Nq,pp+1), dphihq_p(Nq,pp+1))
        call tabulate_phih_dphih(xin_p, xiq, phihq_p, dphihq_p)
        allocate(AB_p(pp + 1, Nb_p))
        call assemble_poisson_A_band(xin_p, xe, ib_p, xiq, wtq, dphihq_p, AB_p)
        call solve_spd_band_setup(AB_p, pp)
    end if

    n = Nb
    allocate(S(n), fullc(Nn))
    allocate(uq(Nq,Ne), rho(Nq,Ne), n_r(Nq,Ne))
    allocate(Vee(Nq,Ne), Vx(Nq,Ne), Vin(Nq,Ne), Vout(Nq,Ne), Veff(Nq,Ne))

    nband        = count(focc > 0.0_dp)
    scf_max_iter = 400
    scf_alpha    = 0.20_dp
    scf_L2_eps   = 1.0e-9_dp
    scf_eig_eps  = eps*0.001
    allocate(tmp(Nq*Ne), energies(nband))

    Vin  = reshape(thomas_fermi_potential(reshape(xq, [Nq*Ne]), Z), [Nq,Ne]) + real(Z,dp) / xq
    iter = 0
    Etot = 0.0_dp

    print *, "=============================================================="
    print *, "Restricted Hartree-Fock: Slater-SCF + exact exchange (all l via multipoles)"
    print *, "=============================================================="
    print *, "Iter |   E_Slater (Ha)  |  dE      |  ||dV||_L2"

    call assemble_radial_S(xin, xe, ib, wtq_lob, S)
    do i=1, size(S)
        S(i) = 1.0_dp/sqrt(S(i))
    end do

    allocate(H_kin_b(p + 1, n), H_cent_b(p + 1, n), H_V_b(p + 1, n), H_b(p + 1, n))
    allocate(S_band(p + 1, n))
    call assemble_radial_H_setup_band(xin, xe, ib, xiq, wtq, phihq, dphihq, &
        H_kin_b, H_cent_b)
    S_band = 0.0_dp
    do j = 1, n
        do i = j, min(n, j + p)
            S_band(1 + i - j, j) = S(i)*S(j)
        end do
    end do
    allocate(D_prev(n, size(focc, 1), 0:Lmax), lam_prev(size(focc, 1), 0:Lmax))
    allocate(D_scaled(n, size(focc, 1)), has_prev(0:Lmax), eig_cache(0:Lmax))
    D_prev = 0
    lam_prev = 0
    has_prev = .false.

    allocate(fo_idx(size(fo)))
    do i = 1, size(fo)
        fo_idx(i) = real(i, dp)
    end do
    call nlf2focc(no, lo, fo_idx, focc_idx_r)
    allocate(focc_idx(size(focc_idx_r, 1), lbound(focc_idx_r, 2):ubound(focc_idx_r, 2)))
    focc_idx = int(focc_idx_r)

    allocate(orbitals(Nq,Ne,nband), orbital_densities(Nq,Ne,nband))

    call mixing_anderson(Ffunc, integral, reshape(Vin, [Nq*Ne]), &
                         nband, scf_max_iter, scf_alpha, scf_L2_eps, scf_eig_eps, tmp)

    call compute_exact_hf_exchange_all_l(xe, wtq, xq, orbitals, focc_idx, focc, E_x_exact)

    E_band      = repro_sum(fo*energies)
    n_r         = -rho
    En_coupling = 4.0_dp*pi * integrate(xe, wtq, n_r * (Vee + Vx) * xq**2)
    E_H         = 0.5_dp * 4.0_dp*pi * integrate(xe, wtq, n_r * Vee * xq**2)
    Etot        = E_band - En_coupling + E_H + E_x_exact
    V           = -real(Z,dp)/xq + Vee + Vx

    print *, ""
    print '(a, f16.10, a)', "Post-SCF exact exchange (all l): ", E_x_exact, " Ha"
    print '(a, f16.10, a)', "Final RHF total energy:         ", Etot,      " Ha"
    print *, "=============================================================="

contains

    subroutine Ffunc(x, y, eng)
        real(dp), intent(in)  :: x(:)
        real(dp), intent(out) :: y(:), eng(:)
        integer :: i_local, idx

        Etot_old = Etot
        iter     = iter + 1
        Vin      = reshape(x, shape(Vin))
        rho      = 0.0_dp
        idx      = 0

        Veff = Vin - real(Z,dp)/xq
        call assemble_radial_H_V_band(Veff, xin, xe, ib, xiq, wtq, phihq, H_V_b)

        do l=0, Lmax
            eimax = 0
            do i_local=1, size(focc,1)
                if (focc(i_local,l) > 0.0_dp) eimax = i_local
            end do
            if (eimax == 0) cycle

            H_b = (H_kin_b + real(l*(l + 1), dp)*H_cent_b + H_V_b)*S_band
            call solve_eig_band_warm(H_b, p, eimax, lam_prev(:, l), &
                D_prev(:, :, l), has_prev(l), cache=eig_cache(l))
            has_prev(l) = .true.

            do i_local=1, eimax
                D_scaled(:, i_local) = D_prev(:, i_local, l)*S(:)
            end do

            do i_local=1, eimax
                if (focc(i_local,l) <= tiny(1.0_dp)) cycle

                call c2fullc2(in, ib, D_scaled(:Nb, i_local), fullc)
                call fe2quad_core(xe, xin, in, fullc, phihq, uq)

                idx = focc_idx(i_local,l)
                eng(idx)                  = lam_prev(i_local, l)
                orbitals(:,:,idx)         = uq
                orbital_densities(:,:,idx)= (uq/xq)**2 / (4.0_dp*pi)

                rho = rho - focc(i_local,l) * orbital_densities(:,:,idx)
            end do
        end do
        energies = eng

        if (use_green_poisson) then
            Vee = hartree_potential_gj_cached(pcache, -4.0_dp*pi*rho)
        else
            Vee = hartree_potential3_band(sum(fo), pp, xe, xin_p, in_p, ib_p, xiq, wtq, &
                xq, phihq_p, AB_p, -4.0_dp*pi*rho)
        end if

        call slater_exchange_potential(-rho, Vx)
        Vout = Vee + Vx

        E_x_LDA     = 0.75_dp * 4.0_dp*pi * integrate(xe, wtq, (-rho) * Vx  * xq**2)
        E_band      = repro_sum(fo*energies)
        E_H         = 0.5_dp * 4.0_dp*pi * integrate(xe, wtq, (-rho) * Vee * xq**2)
        En_coupling = 4.0_dp*pi * integrate(xe, wtq, (-rho) * (Vee + Vx) * xq**2)
        Etot_Slater = E_band - En_coupling + E_H + E_x_LDA

        if (iter > 1) then
            print '(i4, " | ", f16.8, " | ", es9.2, " | ", es9.2)', &
                   iter, Etot_Slater, Etot_Slater-Etot_old, &
                   sqrt(integrate(xe, wtq, (Vout - (Vin - real(Z,dp)/xq))**2))
        else
            print '(i4, " | ", f16.8, " | ", a9, " | ", a9)', iter, Etot_Slater, '---', '---'
        end if

        y   = reshape(Vout, shape(y))
        Etot= Etot_Slater
    end subroutine Ffunc

    real(dp) function integral(x)
        real(dp), intent(in) :: x(:)
        integral = integrate(xe, wtq, reshape(x, [size(xq,1), size(xq,2)]))
    end function integral

end subroutine solve_hf_schroed


subroutine slater_exchange_potential(n, Vx)
    real(dp), intent(in)  :: n(:,:)
    real(dp), intent(out) :: Vx(:,:)
    real(dp), parameter :: Cx = - (3.0_dp/pi)**(1.0_dp/3.0_dp)

    Vx = 0.0_dp
    where (n > 1.0e-18_dp)
        Vx = Cx * n**(1.0_dp/3.0_dp)
    end where
end subroutine slater_exchange_potential


subroutine compute_exact_hf_exchange_all_l(xe, wtq, xq, orbitals, focc_idx, focc, E_x)
    ! Exact HF exchange for all occupied (n,l) pairs via multipole expansion.
    ! Angular factor: (2*l_i+1)*(2*l_j+1) * (3j(l_i, k, l_j; 0, 0, 0))**2
    ! Radial integral R_k uses P(r) = u(r) with integral u**2 dr = 1 (no r**2 factor).
    ! R_k(a,b) = R_k(b,a), so each unordered pair is accumulated once with weight 2.

    real(dp), intent(in) :: xe(:), wtq(:), xq(:,:)
    real(dp), intent(in) :: orbitals(:,:,:)
    integer,  intent(in) :: focc_idx(:,0:)
    real(dp), intent(in) :: focc(:,0:)
    real(dp), intent(out):: E_x

    integer :: Nq, Ne, M, nbocc, a, b, n_i, l_i, l_j, k, kmin, kmax
    integer :: e, q, ofs, m_idx, nterm, nterm_max
    integer, allocatable :: bands(:), llist(:), ord_global(:)
    real(dp) :: threej, angfac, Rk, symfac, he, rr, wq
    real(dp) :: tinyr
    real(dp), allocatable :: A_t(:,:), r(:), wJ(:), rS(:), wJS(:)
    real(dp), allocatable :: Avals(:), AS(:), rpk(:), rpn(:)
    real(dp), allocatable :: prefix(:), suffix(:), terms(:), ex_terms(:)

    Nq = size(xq, 1)
    Ne = size(xq, 2)
    M = Nq*Ne
    tinyr = 1.0e-24_dp

    nbocc = 0
    do l_i = 0, ubound(focc, 2)
        do n_i = 1, size(focc, 1)
            if (focc(n_i, l_i) > 0.0_dp) nbocc = nbocc + 1
        end do
    end do
    if (nbocc == 0) then
        E_x = 0.0_dp
        return
    end if
    allocate(bands(nbocc), llist(nbocc))
    nbocc = 0
    do l_i = 0, ubound(focc, 2)
        do n_i = 1, size(focc, 1)
            if (focc(n_i, l_i) > 0.0_dp) then
                nbocc = nbocc + 1
                bands(nbocc) = focc_idx(n_i, l_i)
                llist(nbocc) = l_i
            end if
        end do
    end do

    allocate(A_t(Nq, Ne))
    allocate(r(M), wJ(M), rS(M), wJS(M), ord_global(M))
    allocate(Avals(M), AS(M), rpk(M), rpn(M), prefix(M), suffix(M), terms(2*M))
    nterm_max = (nbocc*(nbocc + 1))/2*(2*maxval(llist) + 1)
    allocate(ex_terms(nterm_max))

    ! Radii and angular weights do not depend on the orbital pair or on k.
    ofs = 0
    do e = 1, Ne
        he = 0.5_dp*(xe(e + 1) - xe(e))
        do q = 1, Nq
            ofs = ofs + 1
            rr = max(xq(q, e), tinyr)
            wq = wtq(q)*he
            r(ofs) = rr
            wJ(ofs) = wq
        end do
    end do
    call argsort_ascending_global(r, ord_global)
    do m_idx = 1, M
        rS(m_idx) = r(ord_global(m_idx))
        wJS(m_idx) = wJ(ord_global(m_idx))
    end do

    nterm = 0
    do a = 1, nbocc
        l_i = llist(a)
        do b = a, nbocc
            l_j = llist(b)
            if (b == a) then
                symfac = 1.0_dp
            else
                symfac = 2.0_dp
            end if
            A_t = orbitals(:, :, bands(a))*orbitals(:, :, bands(b))
            kmin = abs(l_i - l_j)
            kmax = l_i + l_j
            do k = kmin, kmax
                if (mod(l_i + l_j + k, 2) /= 0) cycle
                threej = wigner3j_000(l_i, k, l_j)
                if (abs(threej) < 1.0e-30_dp) cycle
                angfac = real((2*l_i + 1)*(2*l_j + 1), dp)*(threej*threej)
                call radial_slater_integral_k(A_t, k, ord_global, rS, wJS, &
                    Avals, AS, rpk, rpn, prefix, suffix, terms, Rk)
                nterm = nterm + 1
                ex_terms(nterm) = -symfac*angfac*Rk
            end do
        end do
    end do
    if (nterm == 0) then
        E_x = 0.0_dp
    else
        E_x = repro_sum(ex_terms(1:nterm))
    end if
end subroutine compute_exact_hf_exchange_all_l


subroutine radial_slater_integral_k(A, k, ord_global, rS, wJS, Avals, AS, &
        rpk, rpn, prefix, suffix, terms, Rk)
    ! R_k = double integral A(r) A(r') (r_<**k / r_>**(k+1)) dr dr'.
    ! rS, wJS, and ord_global are sorted once by the caller.
    ! Prefix and suffix are ordered scans. The pair sum plus the diagonal
    ! is reduced with repro_sum.
    integer, intent(in) :: k
    real(dp), intent(in) :: A(:,:)
    integer, intent(in) :: ord_global(:)
    real(dp), intent(in) :: rS(:), wJS(:)
    real(dp), intent(out) :: Avals(:), AS(:), rpk(:), rpn(:)
    real(dp), intent(out) :: prefix(:), suffix(:), terms(:)
    real(dp), intent(out) :: Rk
    integer :: Nq, Ne, M, e, q, m_idx, ofs
    real(dp) :: s, c, y, t, self_pk, self_pn

    Nq = size(A, 1)
    Ne = size(A, 2)
    M = Nq*Ne
    ofs = 0
    do e = 1, Ne
        do q = 1, Nq
            ofs = ofs + 1
            Avals(ofs) = A(q, e)
        end do
    end do
    do m_idx = 1, M
        AS(m_idx) = Avals(ord_global(m_idx))
        rpk(m_idx) = rS(m_idx)**k
        rpn(m_idx) = rS(m_idx)**(-k - 1)
    end do

    s = 0.0_dp
    c = 0.0_dp
    do m_idx = 1, M
        y = AS(m_idx)*rpk(m_idx)*wJS(m_idx) - c
        t = s + y
        c = (t - s) - y
        s = t
        prefix(m_idx) = s
    end do

    s = 0.0_dp
    c = 0.0_dp
    do m_idx = M, 1, -1
        y = AS(m_idx)*rpn(m_idx)*wJS(m_idx) - c
        t = s + y
        c = (t - s) - y
        s = t
        suffix(m_idx) = s
    end do

    do m_idx = 1, M
        self_pk = AS(m_idx)*rpk(m_idx)*wJS(m_idx)
        self_pn = AS(m_idx)*rpn(m_idx)*wJS(m_idx)
        terms(m_idx) = wJS(m_idx)*AS(m_idx)*( &
            rpn(m_idx)*(prefix(m_idx) - self_pk) + &
            rpk(m_idx)*(suffix(m_idx) - self_pn))
        terms(M + m_idx) = (wJS(m_idx)*wJS(m_idx))*(AS(m_idx)*AS(m_idx))/rS(m_idx)
    end do
    Rk = repro_sum(terms(1:2*M))
end subroutine radial_slater_integral_k


subroutine argsort_ascending_global(v, idx)
    ! Global argsort by ascending v(:)
    real(dp), intent(in)  :: v(:)
    integer, intent(out)  :: idx(:)
    integer :: n, i, j, imin, tmp

    n = size(v)
    do i = 1, n
        idx(i) = i
    end do
    ! Simple selection sort is fine for typical M (<= a few thousand)
    do i = 1, n-1
        imin = i
        do j = i+1, n
            if (v(idx(j)) < v(idx(imin))) imin = j
        end do
        if (imin /= i) then
            tmp     = idx(i)
            idx(i)  = idx(imin)
            idx(imin) = tmp
        end if
    end do
end subroutine argsort_ascending_global


pure real(dp) function wigner3j_000(l1, l2, l3) result(val)
    integer, intent(in) :: l1, l2, l3
    integer :: L, sgn
    real(dp) :: lnval

    if ( (abs(l1-l2) > l3) .or. (l1 + l2 < l3) ) then
        val = 0.0_dp; return
    end if
    L = l1 + l2 + l3
    if (mod(L,2) /= 0) then
        val = 0.0_dp; return
    end if

    sgn = 1
    if (mod(L/2,2) /= 0) sgn = -1

    lnval = 0.5_dp*( lnfac(L - 2*l1) + lnfac(L - 2*l2) + lnfac(L - 2*l3) - lnfac(L + 1) ) &
            + lnfac(L/2) - ( lnfac(L/2 - l1) + lnfac(L/2 - l2) + lnfac(L/2 - l3) )

    val = sgn * exp(lnval)
end function wigner3j_000


pure real(dp) function lnfac(n) result(l)
    integer, intent(in) :: n
    if (n < 0) then
        l = -huge(1.0_dp)
    else
        l = log_gamma(real(n+1, dp))
    end if
end function lnfac

end module
