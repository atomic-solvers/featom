module solvers
use types, only: dp
use lapack, only: dlamch, dsysv, dsyevx, dsytrf, dsytrs, dsyevr, dpotrf, &
    dtrsm, dsygst, dsymm, dsbmv, dpbtrf, dpbtrs, dgbtrf, dgbtrs, &
    dsygv
use rgsafemath, only: sym_gev_subset_refine_block2
implicit none
private
public solve_sym, solve_eig_irange, solve_sym2, solve_sym_setup, &
    dirac_overlap_factor, solve_dirac_irange_factored, &
    solve_spd_band_setup, solve_spd_band_solve, &
    eig_band_cache_t, solve_eig_band_warm, &
    dirac_band_cache_t, solve_dirac_band_warm

type :: eig_band_cache_t
    integer :: n = 0
    integer :: kd = -1
    integer :: m_cap = 0
    logical, allocatable :: has_fac(:)
    real(dp), allocatable :: sigma(:)
    real(dp), allocatable :: w(:, :)
    real(dp), allocatable :: GB(:, :, :)
    integer, allocatable :: ipiv(:, :)
end type

type :: dirac_band_cache_t
    integer :: nb = 0
    integer :: p_band = -1
    integer :: m_cap = 0
    logical :: has_s11_b = .false.
    real(dp), allocatable :: S11_b(:, :)
    logical, allocatable :: has_fac(:)
    real(dp), allocatable :: sigma(:)
    real(dp), allocatable :: w(:, :)
    real(dp), allocatable :: GB(:, :, :)
    integer, allocatable :: ipiv(:, :)
end type

contains

subroutine solve_eig_irange(Am, l, h, lam, c)
! solve standard eigenvalue problem and return l-th to h-th eigenvalues
! and eigenvectors
real(dp), intent(in) :: Am(:,:)   ! LHS matrix: Am c = lam c
integer, intent(in) :: l, h
real(dp), intent(out) :: lam(:)   ! eigenvalues: Am c = lam c
real(dp), intent(out) :: c(:,:)   ! eigenvectors: Am c = lam c; c(i,j) = ith component of jth vec.
integer n
! lapack variables
integer lwork, liwork, info, m
integer, allocatable:: iwork(:), ifail(:), isuppz(:)
real(dp) abstol
real(dp) :: a_query(1)
real(dp), allocatable:: Amt(:,:), work(:)

! solve
n=size(Am,1)
if ( .not. (h >= l) ) then
   error stop 'h must be greater than l'
end if
if ( .not. (size(c,1) == n) ) then
   error stop 'Wrong size for the first eigenvector'
end if
if ( .not. (size(c,2) >= h-l+1) ) then
   error stop 'Wrong size for the second eigenvector'
end if
if ( .not. (size(lam) == n) ) then
   error stop 'Wrong size for the eigenvalues'
end if
allocate(isuppz(2*max(1, n)))
! Query on a 1-element dummy so Am is copied once, immediately before DSYEVR.
! Use 1e-13 absolute tolerance rather than 0 (EPS*||T|| loses digits when
! ||T|| ~ 10^8) or 2*dlamch('S') (over-bisects near-zero eigenvalues).
allocate(work(1), iwork(1))
lwork = -1
liwork = -1
m = 0
abstol = 1.0e-13_dp
a_query = 0.0_dp
call dsyevr('V', 'I', 'L', n, a_query, n, 0.0_dp, 0.0_dp, l, h, abstol, m, &
    lam, c, n, isuppz, work, lwork, iwork, liwork, info)
if (info == 0) then
    lwork = max(1, int(work(1)))
    liwork = max(1, iwork(1))
    deallocate(work, iwork)
    allocate(Amt(n, n), work(lwork), iwork(liwork))
    Amt = Am
    call dsyevr('V', 'I', 'L', n, Amt, n, 0.0_dp, 0.0_dp, l, h, abstol, m, &
        lam, c, n, isuppz, work, lwork, iwork, liwork, info)
end if
if (info /= 0) then
    deallocate(work, iwork)
    lwork = 8*n
    allocate(work(lwork), iwork(5*n), ifail(n))
    if (.not. allocated(Amt)) allocate(Amt(n, n))
    Amt = Am
    abstol = 2*dlamch('S')
    call dsyevx('V', 'I', 'L', n, Amt, n, 0.0_dp, 0.0_dp, l, h, abstol, m, &
        lam, c, n, work, lwork, iwork, ifail, info)
    if (info /= 0) then
        print *, "dsyevx returned info =", info
        if (info > 0) then
            print *, info, " eigenvectors failed to converge in dsyevx (see ifail)"
        else
            print *, -info, "-th argument had an illegal value"
        end if
        error stop 'DSYEVX ERROR'
    end if
end if
if ( .not. (m == h-l+1) ) then
   error stop 'Wrong size for the lapack helper'
end if
end subroutine

function solve_sym(Am, bv) result(c)
! solves symmetric dense system of equations
real(dp), intent(in) :: Am(:,:)   ! system matrix: Am c = bv
real(dp), intent(in) :: bv(:)     ! source vector: Am c = bv
real(dp) :: c(size(bv))     ! solution vector: Am c = bv
integer :: n
! lapack variables
integer :: lwork, info
integer, allocatable :: ipiv(:)
real(dp) :: work_query(1)
real(dp), allocatable :: Amt(:,:), bm(:,:), work(:)

n = size(c)
allocate(Amt(n, n), bm(n, 1), ipiv(n))
Amt = Am
bm(:, 1) = bv
lwork = -1
call dsysv('L', n, 1, Amt, n, ipiv, bm, n, work_query, lwork, info)
if (info == 0) then
    lwork = max(n, int(work_query(1)))
else
    lwork = n
end if
allocate(work(lwork))
Amt = Am
bm(:, 1) = bv
call dsysv('L', n, 1, Amt, n, ipiv, bm, n, work, lwork, info)
if (info < 0) then
    print *, "The", -info, "-th argument had illegal value"
    error stop 'DSYSV ERROR.'
end if
if (info > 0) then
    print *, "D(", info, ",", info, ") is exactly zero."
    print *, "The factorization has been completed, but the block diagonal"
    print *, "matrix D is exactly singular, so the solution could not be"
    print *, "computed."
    error stop 'DSYSV ERROR.'
end if
c = bm(:, 1)
end function

subroutine solve_sym_setup(Am, ipiv)
! factorizes symmetric matrix Am, such that solve_sym2 can use the factorization
real(dp), intent(inout) :: Am(:,:)   ! system matrix: Am c = bv
integer, intent(out) :: ipiv(size(Am, 1))   ! internal details
integer :: n
! lapack variables
integer :: lwork, info
real(dp) :: work_query(1)
real(dp), allocatable :: work(:)

n = size(Am, 1)
lwork = -1
call dsytrf('L', n, Am, n, ipiv, work_query, lwork, info)
if (info == 0) then
    lwork = max(n, int(work_query(1)))
else
    lwork = n
end if
allocate(work(lwork))
call dsytrf('L', n, Am, n, ipiv, work, lwork, info)
if (info < 0) then
    print *, "The", -info, "-th argument had illegal value"
    error stop 'DSYTRF ERROR.'
end if
if (info > 0) then
    print *, "D(", info, ",", info, ") is exactly zero."
    print *, "The factorization has been completed, but the block diagonal"
    print *, "matrix D is exactly singular, and division by zero will occur"
    print *, "if it is used to solve a system of equations."
    error stop 'DSYTRF ERROR.'
end if
end subroutine

function solve_sym2(Am, bv, ipiv) result(c)
! Uses factorization of Am from solve_sym_setup to solve a symmetric system
real(dp), intent(in) :: Am(:,:)   ! system matrix: Am c = bv
real(dp), intent(in) :: bv(:)     ! source vector: Am c = bv
integer, intent(in) :: ipiv(size(Am, 1))   ! internal details
real(dp) :: c(size(bv))     ! solution vector: Am c = bv
integer :: n
! lapack variables
integer :: info

n = size(Am, 1)
c = bv
call dsytrs('L', n, 1, Am, n, ipiv, c, n, info)
if (info < 0) then
    print *, "The", -info, "-th argument had illegal value"
    error stop 'DSYTRS ERROR.'
end if
end function

subroutine dirac_overlap_factor(S11, L11, d_scale)
! Symmetric diagonal equilibration S_eq = D * S11 * D (unit diagonal),
! followed by lower Cholesky factorization S_eq = L11 * L11^T.
real(dp), intent(in) :: S11(:,:)
real(dp), intent(out) :: L11(:,:)
real(dp), intent(out) :: d_scale(:)
integer :: nb, i, j, info

nb = size(S11, 1)
if (nb < 1) error stop 'dirac_overlap_factor: nb < 1'
if (size(S11, 2) /= nb .or. size(L11, 1) /= nb .or. size(L11, 2) /= nb &
        .or. size(d_scale) /= nb) then
    error stop 'L11 or d_scale has the wrong shape'
end if
do i = 1, nb
    if (.not. (S11(i, i) > 0.0_dp)) error stop 'S11 diagonal is non-positive'
    d_scale(i) = 1.0_dp / sqrt(S11(i, i))
end do
L11 = 0
do j = 1, nb
    do i = j, nb
        L11(i, j) = d_scale(i) * S11(i, j) * d_scale(j)
    end do
end do
call dpotrf('L', nb, L11, nb, info)
if (info /= 0) error stop 'DPOTRF ERROR'
end subroutine

subroutine solve_dirac_irange_factored(H, S11, L11, d_scale, eimin, eimax, lam, D, &
        refine_iters, kd_band)
! Eigenpairs of the shifted Dirac pencil H c = lam diag(S11, S11) c.
! L11 is the lower Cholesky factor of D_s * S11 * D_s where D_s = diag(d_scale).
! Eigenvectors are S-normalized, matching dsygvd(1, 'V', 'L', ...).
! When refine_iters > 0, a fast banded (or DSYMM) screen returns if every
! equilibrated residual is already below 1e-10. An optional kd_band then runs
! interleaved banded RQI (requires full symmetric storage of H and S11).
! sym_gev_subset_refine_block2 is the certified fallback.
real(dp), intent(in) :: H(:,:), S11(:,:), L11(:,:), d_scale(:)
integer, intent(in) :: eimin, eimax
real(dp), intent(out) :: lam(:), D(:,:)
integer, intent(in), optional :: refine_iters, kd_band
integer :: nb, n, m_req, m, info, lwork, i, j, n_ref, iters_used, ierr
integer :: k, kd_use, info_rqi
logical :: use_band, rqi_ok
real(dp) :: abstol, work_query(1), max_rel_res, rel_old, rel_new, lam_try, bnorm_k
real(dp) :: ortho_err
integer, allocatable :: iwork(:), ifail(:), ipiv_gb(:)
real(dp), allocatable :: A(:,:), work(:), w(:), Y1(:,:), Y2(:,:)
real(dp), allocatable :: weyl_b(:), kato_b(:)
real(dp), allocatable :: HX(:,:), BX(:,:), rel_res(:), S11_b(:,:)
real(dp), allocatable :: GB(:,:), y(:), by(:), hx_try(:)

nb = size(L11, 1)
n = 2*nb
m_req = eimax - eimin + 1
if (m_req < 1) error stop 'eimax must be >= eimin'
if (size(S11, 1) /= nb .or. size(S11, 2) /= nb) error stop 'S11 shape'
if (size(L11, 2) /= nb .or. size(d_scale) /= nb) error stop 'L11/d_scale shape'
if (size(H, 1) /= n .or. size(H, 2) /= n) error stop 'H must be 2*Nb by 2*Nb'
if (size(D, 1) /= n .or. size(D, 2) < m_req) error stop 'D has the wrong shape'
if (size(lam) < m_req) error stop 'lam is too small'
if (eimin < 1 .or. eimax > n) error stop 'eigenvalue range is outside 1..2*Nb'

allocate(A(n, n))
A = 0
do j = 1, nb
    do i = j, nb
        A(i, j) = d_scale(i) * H(i, j) * d_scale(j)
        A(nb + i, nb + j) = d_scale(i) * H(nb + i, nb + j) * d_scale(j)
    end do
    do i = 1, nb
        A(nb + i, j) = d_scale(i) * H(nb + i, j) * d_scale(j)
    end do
end do

! L^{-1} (D H11 D) L^{-T} and L^{-1} (D H22 D) L^{-T} in place (lda = n).
call dsygst(1, 'L', nb, A(1, 1), n, L11, nb, info)
if (info /= 0) error stop 'DSYGST ERROR'
call dsygst(1, 'L', nb, A(nb+1, nb+1), n, L11, nb, info)
if (info /= 0) error stop 'DSYGST ERROR'
! L^{-1} * (D A21 D) * L^{-T}
call dtrsm('L', 'L', 'N', 'N', nb, nb, 1.0_dp, L11, nb, A(nb+1, 1), n)
call dtrsm('R', 'L', 'T', 'N', nb, nb, 1.0_dp, L11, nb, A(nb+1, 1), n)

! Use DSYEVX (bisection + inverse iteration) rather than DSYEVR (MRRR) because
! the shifted squared Dirac operator is indefinite with extreme dynamic range
! (~10^16 kinetic ceiling vs ~10^4..10^8 bound states). When refining (n_ref > 0),
! abstol = 1e-7 avoids excess bisection while the double-double Rayleigh quotient
! restores full precision; for n_ref <= 0 keep full bisection accuracy.
n_ref = 2
if (present(refine_iters)) n_ref = refine_iters
if (n_ref > 0) then
    abstol = 1.0e-7_dp
else
    abstol = 2*dlamch('S')
end if
allocate(w(n), iwork(5*n), ifail(n))
lwork = -1
m = 0
call dsyevx('V', 'I', 'L', n, A, n, 0.0_dp, 0.0_dp, eimin, eimax, abstol, &
    m, w, D, n, work_query, lwork, iwork, ifail, info)
if (info == 0) then
    lwork = max(8*n, int(work_query(1)))
else
    lwork = 8*n
end if
allocate(work(lwork))
call dsyevx('V', 'I', 'L', n, A, n, 0.0_dp, 0.0_dp, eimin, eimax, abstol, &
    m, w, D, n, work, lwork, iwork, ifail, info)
if (info /= 0) error stop 'DSYEVX ERROR'
if (m /= m_req) error stop 'DSYEVX returned the wrong number of eigenvalues'

! c = D_s * L^{-T} y on each Nb-block. Copies keep DTRSM on contiguous columns.
allocate(Y1(nb, m), Y2(nb, m))
Y1 = D(1:nb, 1:m)
Y2 = D(nb+1:n, 1:m)
call dtrsm('L', 'L', 'T', 'N', nb, m, 1.0_dp, L11, nb, Y1, nb)
call dtrsm('L', 'L', 'T', 'N', nb, m, 1.0_dp, L11, nb, Y2, nb)
do j = 1, m
    D(1:nb, j) = d_scale * Y1(:, j)
    D(nb+1:n, j) = d_scale * Y2(:, j)
end do

! Residual screen, optional interleaved banded RQI, then certified refinement.
! B = blkdiag(S11, S11). refine_iters=0 keeps the equilibrated DSYEVX pairs.
lam(1:m) = w(1:m)
deallocate(A, work, w, Y1, Y2, iwork, ifail)
if (n_ref <= 0) return

use_band = .false.
if (present(kd_band)) then
    if (kd_band >= 0 .and. kd_band < nb) use_band = .true.
end if

allocate(HX(n, m), BX(n, m), rel_res(m))
if (use_band) then
    allocate(S11_b(kd_band + 1, nb))
    call pack_sym_band(S11, kd_band, S11_b)
    do k = 1, m
        call dirac_band_hx(H, D(:, k), kd_band, HX(:, k), lam_try)
        call dirac_apply_b_band(S11_b, kd_band, D(:, k), BX(:, k))
        bnorm_k = dd_dot(D(:, k), BX(:, k))
        if (bnorm_k > 0.0_dp .and. bnorm_k < huge(1.0_dp)) lam(k) = lam_try / bnorm_k
        rel_res(k) = equil_rel_res(HX(:, k), BX(:, k), lam(k), d_scale)
    end do
else
    call dsymm('L', 'L', n, m, 1.0_dp, H, n, D, n, 0.0_dp, HX, n)
    call apply_block_s(S11, D(:, 1:m), BX)
    do k = 1, m
        bnorm_k = dd_dot(D(:, k), BX(:, k))
        if (bnorm_k > 0.0_dp .and. bnorm_k < huge(1.0_dp)) then
            lam(k) = dd_dot(D(:, k), HX(:, k)) / bnorm_k
        end if
        rel_res(k) = equil_rel_res(HX(:, k), BX(:, k), lam(k), d_scale)
    end do
end if
if (all(rel_res < 1.0e-10_dp)) return

if (use_band) then
    kd_use = 2*kd_band + 1
    allocate(GB(3*kd_use + 1, n), ipiv_gb(n), y(n), by(n), hx_try(n))
    do k = 1, m
        if (rel_res(k) < 1.0e-10_dp) cycle
        rel_old = rel_res(k)
        call dirac_shifted_rqi_band(H, S11, S11_b, d_scale, lam(k), kd_band, &
            BX(:, k), 1.0e-10_dp, .true., GB, ipiv_gb, y, by, hx_try, &
            lam_try, rel_new, info_rqi)
        if (info_rqi /= 0) cycle
        if (rel_new <= rel_old &
                .and. abs(dot_product(y, BX(:, k))) > 0.5_dp &
                .and. abs(lam_try - lam(k)) <= 0.5_dp*max(abs(lam(k)), 1.0_dp)) then
            D(:, k) = y
            BX(:, k) = by
            HX(:, k) = hx_try
            lam(k) = lam_try
            rel_res(k) = rel_new
        end if
    end do
    if (all(rel_res < 1.0e-9_dp)) then
        rqi_ok = .true.
        do k = 2, m
            if (.not. (lam(k) >= lam(k - 1))) rqi_ok = .false.
        end do
        if (rqi_ok) then
            ortho_err = 0.0_dp
            do j = 1, m
                do i = 1, j
                    if (i == j) then
                        ortho_err = max(ortho_err, abs(dot_product(D(:, i), BX(:, j)) - 1.0_dp))
                    else
                        ortho_err = max(ortho_err, abs(dot_product(D(:, i), BX(:, j))))
                    end if
                end do
            end do
            if (.not. (ortho_err < 1.0e-6_dp)) rqi_ok = .false.
        end if
        if (rqi_ok) return
    end if
end if

allocate(weyl_b(m), kato_b(m))
call sym_gev_subset_refine_block2(H, S11, L11, d_scale, D(:, 1:m), &
    lam(1:m), n_ref, 1.0e-10_dp, weyl_b, kato_b, max_rel_res, &
    iters_used, ierr)
if (ierr /= 0) error stop 'sym_gev_subset_refine_block2 failed'
if (.not. (max_rel_res <= 1.0e-8_dp)) error stop &
    'sym_gev_subset_refine_block2 did not meet residual tolerance'
end subroutine

subroutine solve_spd_band_setup(AB, kd)
! Factor a symmetric positive-definite band matrix in lower band storage.
! AB(1+i-j, j) = A(i, j) for j <= i <= min(n, j+kd).
real(dp), intent(inout) :: AB(:, :)
integer, intent(in) :: kd
integer :: n, ldab, info
n = size(AB, 2)
ldab = size(AB, 1)
if (kd < 0 .or. ldab <= kd) error stop 'solve_spd_band_setup: bad shape'
call dpbtrf('L', n, kd, AB, ldab, info)
if (info /= 0) error stop 'DPBTRF ERROR'
end subroutine

subroutine solve_spd_band_solve(AB, kd, b, x)
! Solve A x = b using the factor from solve_spd_band_setup. AB is not modified.
real(dp), intent(in) :: AB(:, :), b(:)
integer, intent(in) :: kd
real(dp), intent(out) :: x(:)
integer :: n, ldab, info
n = size(AB, 2)
ldab = size(AB, 1)
if (kd < 0 .or. ldab <= kd .or. size(b) /= n .or. size(x) /= n) &
    error stop 'solve_spd_band_solve: bad shape'
x = b
if (n == 0) return
call dpbtrs('L', n, kd, 1, AB, ldab, x, n, info)
if (info /= 0) error stop 'DPBTRS ERROR'
end subroutine

subroutine ensure_eig_band_cache(cache, n, kd, m_req)
type(eig_band_cache_t), intent(inout) :: cache
integer, intent(in) :: n, kd, m_req
if (cache%n /= n .or. cache%kd /= kd .or. cache%m_cap < m_req) then
    if (allocated(cache%has_fac)) deallocate(cache%has_fac)
    if (allocated(cache%sigma)) deallocate(cache%sigma)
    if (allocated(cache%w)) deallocate(cache%w)
    if (allocated(cache%GB)) deallocate(cache%GB)
    if (allocated(cache%ipiv)) deallocate(cache%ipiv)
    cache%n = n
    cache%kd = kd
    cache%m_cap = m_req
    allocate(cache%has_fac(m_req), cache%sigma(m_req), cache%w(n, m_req))
    allocate(cache%GB(3*kd + 1, n, m_req), cache%ipiv(n, m_req))
    cache%has_fac = .false.
    cache%sigma = 0.0_dp
    cache%w = 0.0_dp
end if
end subroutine

subroutine ensure_dirac_band_cache(cache, S11, nb, p_band, m_req)
type(dirac_band_cache_t), intent(inout) :: cache
real(dp), intent(in) :: S11(:, :)
integer, intent(in) :: nb, p_band, m_req
integer :: kd
real(dp), allocatable :: S11_b_new(:, :)
kd = 2*p_band + 1
if (cache%nb /= nb .or. cache%p_band /= p_band .or. cache%m_cap < m_req) then
    if (allocated(cache%S11_b)) deallocate(cache%S11_b)
    if (allocated(cache%has_fac)) deallocate(cache%has_fac)
    if (allocated(cache%sigma)) deallocate(cache%sigma)
    if (allocated(cache%w)) deallocate(cache%w)
    if (allocated(cache%GB)) deallocate(cache%GB)
    if (allocated(cache%ipiv)) deallocate(cache%ipiv)
    cache%nb = nb
    cache%p_band = p_band
    cache%m_cap = m_req
    allocate(cache%S11_b(p_band + 1, nb))
    allocate(cache%has_fac(m_req), cache%sigma(m_req), cache%w(2*nb, m_req))
    allocate(cache%GB(3*kd + 1, 2*nb, m_req), cache%ipiv(2*nb, m_req))
    cache%has_s11_b = .false.
    cache%has_fac = .false.
    cache%sigma = 0.0_dp
    cache%w = 0.0_dp
end if
allocate(S11_b_new(p_band + 1, nb))
call pack_sym_band(S11, p_band, S11_b_new)
if (.not. cache%has_s11_b) then
    cache%S11_b = S11_b_new
    cache%has_s11_b = .true.
else if (.not. all(cache%S11_b == S11_b_new)) then
    cache%S11_b = S11_b_new
    cache%has_fac = .false.
end if
end subroutine

subroutine solve_eig_band_warm(AB, kd, m_req, lam, X, has_guess, tol, cache)
! Lowest m_req eigenpairs of a symmetric band matrix.
! Without a guess, or when the band is full, use dense DSYEVR.
! With a guess, compute exact Rayleigh quotients on AB, skip already-converged
! columns, apply frozen-factor Olsen defect correction when cache holds a good
! LU factor (refreshing via DGBTRF only when stale), then project via m x m
! Rayleigh-Ritz (DSYGV). Any failed guard falls back to dense DSYEVR.
real(dp), intent(in) :: AB(:, :)
integer, intent(in) :: kd, m_req
real(dp), intent(inout) :: lam(:)
real(dp), intent(inout) :: X(:, :)
logical, intent(in) :: has_guess
real(dp), intent(in), optional :: tol
type(eig_band_cache_t), intent(inout), optional :: cache
integer :: n, ldab, ldgb, k, i_o, j_o, step, reshift, info_fac, info_trs, info_rr, lrr
integer, allocatable :: ipiv_loc(:)
real(dp) :: tol_use, tol_floor, tol_accept, norm_ab, sigma, muk, ynrm, rel
real(dp) :: res_prev, res_now, rel_now, rel_best, rel_prev_b
real(dp) :: aproj, denom, res_m, ortho_err
real(dp) :: a_dummy(1), b_dummy(1), rr_query(1)
logical :: need_dense, accept, col_ok, use_cache, inertia_ok, early_ok
real(dp), allocatable :: lam_old(:), mu(:), X_old(:, :), HX(:, :), rel_res(:)
real(dp), allocatable :: Y(:, :), HY(:, :), yv(:), hyk(:), rk(:), delta(:)
real(dp), allocatable :: y_best(:), hy_best(:)
real(dp), allocatable :: GB_loc(:, :), H_sub(:, :), S_sub(:, :), lam_new(:)
real(dp), allocatable :: X_new(:, :), rr_work(:)

if (kd < 0 .or. size(AB, 1) <= kd) error stop 'solve_eig_band_warm: AB shape'
n = size(AB, 2)
if (m_req < 1 .or. m_req > n) error stop 'solve_eig_band_warm: m_req'
if (size(lam) < m_req) error stop 'solve_eig_band_warm: lam'
if (size(X, 1) /= n .or. size(X, 2) < m_req) &
    error stop 'solve_eig_band_warm: X'
tol_use = 1.0e-13_dp
if (present(tol)) tol_use = tol
tol_floor = max(10.0_dp*tol_use, 1.0e-11_dp)
tol_accept = max(100.0_dp*tol_use, 1.0e-9_dp)
if (.not. has_guess .or. kd >= n - 1) then
    call solve_band_dense_fallback(AB, kd, n, m_req, lam, X)
    return
end if

use_cache = present(cache)
if (use_cache) call ensure_eig_band_cache(cache, n, kd, m_req)

ldab = size(AB, 1)
ldgb = 3*kd + 1
norm_ab = max(maxval(abs(AB(1, :))), 1.0_dp)
allocate(lam_old(m_req), mu(m_req), X_old(n, m_req), HX(n, m_req), rel_res(m_req))
lam_old = lam(1:m_req)
X_old = X(:, 1:m_req)
do k = 1, m_req
    ynrm = norm2(X_old(:, k))
    if (.not. (ynrm > 0.0_dp .and. ynrm < huge(1.0_dp))) then
        if (use_cache) cache%has_fac = .false.
        call solve_band_dense_fallback(AB, kd, n, m_req, lam, X)
        return
    end if
    X_old(:, k) = X_old(:, k) / ynrm
    call dsbmv('L', n, kd, 1.0_dp, AB, ldab, X_old(:, k), 1, 0.0_dp, &
        HX(:, k), 1)
    mu(k) = dot_product(X_old(:, k), HX(:, k))
    denom = max(norm2(HX(:, k)), abs(mu(k)), 1.0e-12_dp*norm_ab, 1.0_dp)
    rel_res(k) = norm2(HX(:, k) - mu(k)*X_old(:, k)) / denom
end do
if (all(rel_res < tol_use)) then
    early_ok = .true.
    do k = 2, m_req
        if (.not. (mu(k) >= mu(k - 1))) early_ok = .false.
    end do
    if (early_ok) then
        ortho_err = 0.0_dp
        do j_o = 2, m_req
            do i_o = 1, j_o - 1
                ortho_err = max(ortho_err, abs(dot_product(X_old(:, i_o), X_old(:, j_o))))
            end do
        end do
        if (.not. (ortho_err < 1.0e-6_dp)) early_ok = .false.
    end if
    if (early_ok) then
        res_m = norm2(HX(:, m_req) - mu(m_req)*X_old(:, m_req))
        call check_lowest_inertia(mu, res_m, inertia_ok)
        if (inertia_ok) then
            lam(1:m_req) = mu
            X(:, 1:m_req) = X_old
            return
        end if
    end if
    if (use_cache) cache%has_fac = .false.
    call solve_band_dense_fallback(AB, kd, n, m_req, lam, X)
    return
end if
if (.not. all(rel_res <= 0.1_dp)) then
    if (use_cache) cache%has_fac = .false.
    call solve_band_dense_fallback(AB, kd, n, m_req, lam, X)
    return
end if

allocate(Y(n, m_req), HY(n, m_req), yv(n), hyk(n), rk(n), delta(n))
allocate(y_best(n), hy_best(n))
if (.not. use_cache) allocate(GB_loc(ldgb, n), ipiv_loc(n))
need_dense = .false.
do k = 1, m_req
    if (rel_res(k) < tol_use) then
        Y(:, k) = X_old(:, k)
        HY(:, k) = HX(:, k)
        cycle
    end if

    col_ok = .false.
    ! Path A: frozen-factor Olsen defect correction (1 DGBTRS/step, zero DGBTRF).
    ! cache%w(:, k) stores M^{-1} v_0 from the last factorization.
    if (use_cache) then
        if (cache%has_fac(k)) then
            yv = X_old(:, k)
            hyk = HX(:, k)
            muk = mu(k)
            rk = hyk - muk*yv
            res_prev = norm2(rk)
            y_best = yv
            hy_best = hyk
            rel_best = rel_res(k)
            do step = 1, 6
                delta = rk
                call dgbtrs('N', n, kd, kd, 1, cache%GB(:, :, k), ldgb, &
                    cache%ipiv(:, k), delta, n, info_trs)
                if (info_trs /= 0) exit
                denom = dot_product(cache%w(:, k), yv)
                if (abs(denom) <= tiny(1.0_dp) .or. .not. (abs(denom) < huge(1.0_dp))) exit
                aproj = dot_product(delta, yv) / denom
                if (.not. (abs(aproj) < huge(1.0_dp))) exit
                delta = delta - aproj*cache%w(:, k)
                yv = yv - delta
                ynrm = norm2(yv)
                if (.not. (ynrm > 0.0_dp) .or. ynrm > huge(1.0_dp)) exit
                yv = yv/ynrm
                call dsbmv('L', n, kd, 1.0_dp, AB, ldab, yv, 1, 0.0_dp, hyk, 1)
                muk = dot_product(yv, hyk)
                rk = hyk - muk*yv
                res_now = norm2(rk)
                denom = max(norm2(hyk), abs(muk), 1.0e-12_dp*norm_ab, 1.0_dp)
                rel_now = res_now / denom
                if (rel_now < rel_best) then
                    y_best = yv
                    hy_best = hyk
                    rel_best = rel_now
                end if
                if (rel_now < tol_use) then
                    col_ok = .true.
                    exit
                end if
                if ((step == 1 .and. res_now > 0.65_dp*res_prev) .or. &
                        (step >= 2 .and. res_now > 0.85_dp*res_prev)) then
                    if (rel_best < tol_floor) then
                        yv = y_best
                        hyk = hy_best
                        col_ok = .true.
                    end if
                    exit
                end if
                res_prev = res_now
            end do
            if (.not. col_ok .and. rel_best < tol_floor) then
                yv = y_best
                hyk = hy_best
                col_ok = .true.
            end if
            if (col_ok) then
                Y(:, k) = yv
                HY(:, k) = hyk
                cycle
            end if
        end if
    end if

    ! Path B: factor AB - sigma*I (and cache it), with one RQI reshift if needed.
    sigma = mu(k)
    yv = X_old(:, k)
    rel_now = rel_res(k)
    do reshift = 1, 2
        if (reshift == 2) then
            if (rel_now < tol_use) exit
            if (rel_now < tol_floor .and. rel_now < 0.25_dp*rel_res(k)) exit
            sigma = muk
        end if
        if (use_cache) then
            cache%has_fac(k) = .false.
            call pack_and_factor_into(sigma, cache%GB(:, :, k), &
                cache%ipiv(:, k), info_fac)
            if (info_fac /= 0) then
                sigma = sigma + 1.0e-7_dp*max(abs(sigma), 1.0_dp)
                call pack_and_factor_into(sigma, cache%GB(:, :, k), &
                    cache%ipiv(:, k), info_fac)
            end if
            if (info_fac /= 0) then
                need_dense = .true.
                exit
            end if
            cache%sigma(k) = sigma
        else
            call pack_and_factor_into(sigma, GB_loc, ipiv_loc, info_fac)
            if (info_fac /= 0) then
                sigma = sigma + 1.0e-7_dp*max(abs(sigma), 1.0_dp)
                call pack_and_factor_into(sigma, GB_loc, ipiv_loc, info_fac)
            end if
            if (info_fac /= 0) then
                need_dense = .true.
                exit
            end if
        end if

        rel_prev_b = rel_now
        do step = 1, 3
            if (use_cache) then
                call dgbtrs('N', n, kd, kd, 1, cache%GB(:, :, k), ldgb, &
                    cache%ipiv(:, k), yv, n, info_trs)
            else
                call dgbtrs('N', n, kd, kd, 1, GB_loc, ldgb, ipiv_loc, yv, n, &
                    info_trs)
            end if
            if (info_trs /= 0) then
                need_dense = .true.
                exit
            end if
            ynrm = norm2(yv)
            if (.not. (ynrm > 0.0_dp) .or. ynrm > huge(1.0_dp)) then
                need_dense = .true.
                exit
            end if
            yv = yv/ynrm
            if (use_cache .and. step == 1) then
                cache%w(:, k) = yv
                cache%has_fac(k) = .true.
            end if
            call dsbmv('L', n, kd, 1.0_dp, AB, ldab, yv, 1, 0.0_dp, hyk, 1)
            muk = dot_product(yv, hyk)
            denom = max(norm2(hyk), abs(muk), 1.0e-12_dp*norm_ab, 1.0_dp)
            rel_now = norm2(hyk - muk*yv) / denom
            if (rel_now < tol_use) exit
            if (step >= 2 .and. rel_now < tol_floor &
                    .and. rel_now > 0.85_dp*rel_prev_b) exit
            rel_prev_b = rel_now
        end do
        if (need_dense .or. rel_now < tol_use) exit
    end do
    if (need_dense) exit
    Y(:, k) = yv
    HY(:, k) = hyk
end do
if (need_dense) then
    if (use_cache) cache%has_fac = .false.
    call solve_band_dense_fallback(AB, kd, n, m_req, lam, X)
    return
end if

allocate(H_sub(m_req, m_req), S_sub(m_req, m_req), lam_new(m_req), X_new(n, m_req))
H_sub = matmul(transpose(Y), HY)
S_sub = matmul(transpose(Y), Y)
call symmetrize_lower(H_sub)
call symmetrize_lower(S_sub)
a_dummy = 0.0_dp
b_dummy = 0.0_dp
rr_query = 0.0_dp
lrr = -1
call dsygv(1, 'V', 'L', m_req, a_dummy, m_req, b_dummy, m_req, lam_new, &
    rr_query, lrr, info_rr)
if (info_rr == 0) then
    lrr = max(1, int(rr_query(1)))
else
    lrr = max(1, 3*m_req - 1)
end if
allocate(rr_work(lrr))
call dsygv(1, 'V', 'L', m_req, H_sub, m_req, S_sub, m_req, lam_new, &
    rr_work, lrr, info_rr)
if (info_rr /= 0) then
    if (use_cache) cache%has_fac = .false.
    call solve_band_dense_fallback(AB, kd, n, m_req, lam, X)
    return
end if
X_new = matmul(Y, H_sub)
HX = matmul(HY, H_sub)
accept = .true.
res_m = 0.0_dp
do k = 1, m_req
    denom = max(norm2(HX(:, k)), abs(lam_new(k)), 1.0e-12_dp*norm_ab, 1.0_dp)
    res_now = norm2(HX(:, k) - lam_new(k)*X_new(:, k))
    rel = res_now / denom
    if (k == m_req) res_m = res_now
    if (.not. (rel < tol_accept)) accept = .false.
    if (.not. (abs(dot_product(X_new(:, k), X_old(:, k))) > 0.5_dp)) &
        accept = .false.
    if (.not. (abs(lam_new(k) - lam_old(k)) &
            <= 0.50_dp*max(abs(lam_old(k)), 1.0_dp))) accept = .false.
end do
if (accept) then
    call check_lowest_inertia(lam_new, res_m, inertia_ok)
    if (.not. inertia_ok) accept = .false.
end if
! DSYGV returns lam_new in non-decreasing order.
if (accept) then
    lam(1:m_req) = lam_new
    X(:, 1:m_req) = X_new
else
    if (use_cache) cache%has_fac = .false.
    call solve_band_dense_fallback(AB, kd, n, m_req, lam, X)
end if

contains

subroutine check_lowest_inertia(eigs, res_top, ok_out)
! Certify via Sylvester band LDL^T inertia that exactly m_req - 1 eigenvalues
! of AB lie strictly below eigs(m_req) - delta, proving no lower root was skipped.
real(dp), intent(in) :: eigs(:), res_top
logical, intent(out) :: ok_out
real(dp) :: delta_in, gap_m, sigma_chk, piv_tol, d_piv, inv_d, v_col, f_mul
real(dp) :: upd_term, upd_val
real(dp), allocatable :: Lmat(:, :), scale_row(:)
integer :: j, c, r, m_bw, neg_count
ok_out = .false.
delta_in = max(1.0e-5_dp*max(abs(eigs(m_req)), 1.0e-3_dp), 100.0_dp*res_top)
if (m_req > 1) then
    gap_m = eigs(m_req) - eigs(m_req - 1)
    if (.not. (gap_m > 1.0e-7_dp)) return
    delta_in = min(0.25_dp*gap_m, delta_in)
end if
if (.not. (delta_in > 10.0_dp*res_top)) return
sigma_chk = eigs(m_req) - delta_in
allocate(Lmat(kd + 1, n), scale_row(n))
Lmat = AB(1:kd + 1, 1:n)
do j = 1, n
    Lmat(1, j) = Lmat(1, j) - sigma_chk
    scale_row(j) = max(abs(Lmat(1, j)), 1.0_dp)
end do
neg_count = 0
do j = 1, n
    d_piv = Lmat(1, j)
    piv_tol = 1.0e-11_dp*scale_row(j)
    if (.not. (abs(d_piv) > piv_tol) .or. .not. (abs(d_piv) < huge(1.0_dp))) return
    if (d_piv < 0.0_dp) then
        neg_count = neg_count + 1
        if (neg_count >= m_req) return
    end if
    m_bw = min(kd, n - j)
    if (m_bw == 0) cycle
    inv_d = 1.0_dp/d_piv
    do c = 1, m_bw
        v_col = Lmat(1 + c, j)
        if (abs(v_col) <= tiny(1.0_dp)) cycle
        f_mul = v_col*inv_d
        if (.not. (abs(f_mul) <= 1.0e6_dp)) return
        do r = c, m_bw
            upd_term = f_mul*Lmat(1 + r, j)
            upd_val = Lmat(1 + r - c, j + c) - upd_term
            Lmat(1 + r - c, j + c) = upd_val
            if (r == c) then
                scale_row(j + c) = max(scale_row(j + c), abs(upd_val), abs(upd_term))
            end if
        end do
    end do
end do
ok_out = (neg_count == m_req - 1)
end subroutine

subroutine pack_and_factor_into(sigma_in, GB_out, ipiv_out, info_out)
! Pack A - sigma*I into general band storage and LU-factor it.
real(dp), intent(in) :: sigma_in
real(dp), intent(out) :: GB_out(:, :)
integer, intent(out) :: ipiv_out(:), info_out
integer :: j, d, diag
real(dp) :: val
diag = 2*kd + 1
GB_out = 0.0_dp
do j = 1, n
    GB_out(diag, j) = AB(1, j) - sigma_in
    do d = 1, min(kd, n - j)
        val = AB(1 + d, j)
        GB_out(diag + d, j) = val
        GB_out(diag - d, j + d) = val
    end do
end do
call dgbtrf(n, n, kd, kd, GB_out, ldgb, ipiv_out, info_out)
end subroutine

subroutine solve_band_dense_fallback(AB, kd, n, m_req, lam, X)
real(dp), intent(in) :: AB(:, :)
integer, intent(in) :: kd, n, m_req
real(dp), intent(inout) :: lam(:)
real(dp), intent(inout) :: X(:, :)
integer :: lwork, liwork, info, m, j, d
integer :: isuppz_query(2)
integer, allocatable :: iwork(:), ifail(:), isuppz(:)
real(dp) :: abstol
real(dp) :: a_query(1), z_query(1), w_query(1)
real(dp), allocatable :: Amt(:, :), work(:), lam_w(:)

allocate(Amt(n, n), lam_w(n), isuppz(2*max(1, n)))
Amt = 0.0_dp
do j = 1, n
    Amt(j, j) = AB(1, j)
    do d = 1, min(kd, n - j)
        Amt(j + d, j) = AB(1 + d, j)
    end do
end do
a_query = 0.0_dp
z_query = 0.0_dp
w_query = 0.0_dp
allocate(work(1), iwork(1))
lwork = -1
liwork = -1
m = 0
abstol = 1.0e-13_dp
call dsyevr('V', 'I', 'L', n, a_query, n, 0.0_dp, 0.0_dp, 1, m_req, &
    abstol, m, w_query, z_query, n, isuppz_query, work, lwork, iwork, &
    liwork, info)
if (info == 0) then
    lwork = max(1, int(work(1)))
    liwork = max(1, iwork(1))
    deallocate(work, iwork)
    allocate(work(lwork), iwork(liwork))
    m = 0
    call dsyevr('V', 'I', 'L', n, Amt, n, 0.0_dp, 0.0_dp, 1, m_req, &
        abstol, m, lam_w, X, n, isuppz, work, lwork, iwork, liwork, info)
end if
if (info /= 0 .or. m /= m_req) then
    if (allocated(work)) deallocate(work)
    if (allocated(iwork)) deallocate(iwork)
    Amt = 0.0_dp
    do j = 1, n
        Amt(j, j) = AB(1, j)
        do d = 1, min(kd, n - j)
            Amt(j + d, j) = AB(1 + d, j)
        end do
    end do
    lwork = max(1, 8*n)
    allocate(work(lwork), iwork(5*n), ifail(n))
    abstol = 2*dlamch('S')
    m = 0
    call dsyevx('V', 'I', 'L', n, Amt, n, 0.0_dp, 0.0_dp, 1, m_req, &
        abstol, m, lam_w, X, n, work, lwork, iwork, ifail, info)
    if (info /= 0 .or. m /= m_req) &
        error stop 'solve_eig_band_warm: dense eigensolve failed'
end if
lam(1:m_req) = lam_w(1:m_req)
end subroutine

end subroutine

subroutine solve_dirac_band_warm(H, S11, d_scale, p_band, m_req, lam, D, &
        refine_flag, converged, cache)
! Warm sweep for the shifted Dirac pencil H c = lam diag(S11, S11) c.
! Requires full symmetric storage of H and S11.
! Uses banded S11 (DSBMV), unit-stride banded H*x, exact Rayleigh-quotient
! shifts, per-column early skip, and frozen-factor Olsen defect correction
! when cache is supplied. On failure lam and D are left unchanged.
real(dp), intent(in) :: H(:, :), S11(:, :), d_scale(:)
integer, intent(in) :: p_band, m_req
real(dp), intent(inout) :: lam(:), D(:, :)
logical, intent(in) :: refine_flag
logical, intent(out) :: converged
type(dirac_band_cache_t), intent(inout), optional :: cache
integer :: nb, n, k, i, i_o, j_o, kd, ldgb, step, info, lrr
integer, allocatable :: ipiv_loc(:)
logical :: use_cache, col_ok, inertia_ok, early_ok
real(dp) :: tol_col, tol_floor, tol_res, rel, rel_m, muk, rel_prev, rel_now, rel_best
real(dp) :: aproj, bnorm, inv, denom, ortho_err
real(dp) :: a_dummy(1), b_dummy(1), rr_query(1)
real(dp), allocatable :: lam_old(:), mu(:), D_old(:, :), HX(:, :), BX_old(:, :)
real(dp), allocatable :: rel_res(:), Y(:, :), BY(:, :), HY(:, :)
real(dp), allocatable :: H_sub(:, :), B_sub(:, :), lam_new(:)
real(dp), allocatable :: D_new(:, :), BX_new(:, :), rr_work(:)
real(dp), allocatable :: S11_b_loc(:, :), GB_loc(:, :)
real(dp), allocatable :: yv(:), byv(:), hyk(:), rk(:), z(:), delta(:)
real(dp), allocatable :: y_best(:), by_best(:), hy_best(:)

converged = .false.
nb = size(S11, 1)
n = 2*nb
if (m_req < 1 .or. p_band < 0 .or. p_band >= nb) return
if (size(S11, 2) /= nb .or. size(d_scale) /= nb) return
if (size(H, 1) /= n .or. size(H, 2) /= n) return
if (size(D, 1) /= n .or. size(D, 2) < m_req) return
if (size(lam) < m_req) return

use_cache = present(cache)
if (use_cache) then
    call ensure_dirac_band_cache(cache, S11, nb, p_band, m_req)
else
    allocate(S11_b_loc(p_band + 1, nb))
    call pack_sym_band(S11, p_band, S11_b_loc)
end if

allocate(lam_old(m_req), mu(m_req), D_old(n, m_req), HX(n, m_req), &
    BX_old(n, m_req), rel_res(m_req))
lam_old = lam(1:m_req)
D_old = D(:, 1:m_req)
do k = 1, m_req
    if (use_cache) then
        call dirac_apply_b_band(cache%S11_b, p_band, D_old(:, k), BX_old(:, k))
    else
        call dirac_apply_b_band(S11_b_loc, p_band, D_old(:, k), BX_old(:, k))
    end if
    bnorm = dd_dot(D_old(:, k), BX_old(:, k))
    if (.not. (bnorm > 0.0_dp .and. bnorm < huge(1.0_dp))) then
        if (use_cache) cache%has_fac = .false.
        return
    end if
    inv = 1.0_dp / sqrt(bnorm)
    D_old(:, k) = inv * D_old(:, k)
    BX_old(:, k) = inv * BX_old(:, k)
    call dirac_band_hx_fast(H, D_old(:, k), p_band, HX(:, k))
    mu(k) = dot_product(D_old(:, k), HX(:, k))
    rel_res(k) = equil_rel_res(HX(:, k), BX_old(:, k), mu(k), d_scale)
    if (refine_flag .and. rel_res(k) < 1.0e-6_dp) then
        call dirac_band_hx(H, D_old(:, k), p_band, HX(:, k), mu(k))
        bnorm = dd_dot(D_old(:, k), BX_old(:, k))
        if (bnorm > 0.0_dp .and. bnorm < huge(1.0_dp)) mu(k) = mu(k) / bnorm
        rel_res(k) = equil_rel_res(HX(:, k), BX_old(:, k), mu(k), d_scale)
    end if
end do
tol_col = merge(1.0e-12_dp, 1.0e-11_dp, refine_flag)
tol_floor = merge(5.0e-10_dp, 1.0e-9_dp, refine_flag)
if (all(rel_res < tol_col)) then
    early_ok = .true.
    do k = 2, m_req
        if (.not. (mu(k) >= mu(k - 1))) early_ok = .false.
    end do
    if (early_ok) then
        ortho_err = 0.0_dp
        do j_o = 2, m_req
            do i_o = 1, j_o - 1
                ortho_err = max(ortho_err, abs(dot_product(D_old(:, i_o), BX_old(:, j_o))))
            end do
        end do
        if (.not. (ortho_err < 1.0e-6_dp)) early_ok = .false.
    end if
    if (early_ok) then
        call check_dirac_lowest_inertia(mu, rel_res(m_req), inertia_ok)
        if (inertia_ok) then
            lam(1:m_req) = mu
            D(:, 1:m_req) = D_old
            converged = .true.
            return
        end if
    end if
    if (use_cache) cache%has_fac = .false.
    return
end if
if (.not. all(rel_res <= 0.1_dp)) then
    if (use_cache) cache%has_fac = .false.
    return
end if

kd = 2*p_band + 1
ldgb = 3*kd + 1
allocate(yv(n), byv(n), hyk(n), rk(n), z(n), delta(n))
allocate(y_best(n), by_best(n), hy_best(n))
allocate(Y(n, m_req), BY(n, m_req), HY(n, m_req))
if (.not. use_cache) allocate(GB_loc(ldgb, n), ipiv_loc(n))

do k = 1, m_req
    if (rel_res(k) < tol_col) then
        Y(:, k) = D_old(:, k)
        BY(:, k) = BX_old(:, k)
        HY(:, k) = HX(:, k)
        cycle
    end if

    col_ok = .false.
    ! Path A: frozen-factor Olsen defect correction (zero DGBTRF).
    if (use_cache) then
        if (cache%has_fac(k)) then
            yv = D_old(:, k)
            byv = BX_old(:, k)
            hyk = HX(:, k)
            muk = mu(k)
            rel_prev = rel_res(k)
            y_best = yv
            by_best = byv
            hy_best = hyk
            rel_best = rel_prev
            do step = 1, 6
                rk = hyk - muk*byv
                do i = 1, nb
                    z(2*i - 1) = d_scale(i)*rk(i)
                    z(2*i) = d_scale(i)*rk(nb + i)
                end do
                call dgbtrs('N', n, kd, kd, 1, cache%GB(:, :, k), ldgb, &
                    cache%ipiv(:, k), z, n, info)
                if (info /= 0) exit
                do i = 1, nb
                    delta(i) = d_scale(i)*z(2*i - 1)
                    delta(nb + i) = d_scale(i)*z(2*i)
                end do
                denom = dot_product(cache%w(:, k), byv)
                if (abs(denom) <= tiny(1.0_dp) .or. .not. (abs(denom) < huge(1.0_dp))) exit
                aproj = dot_product(delta, byv) / denom
                if (.not. (abs(aproj) < huge(1.0_dp))) exit
                delta = delta - aproj*cache%w(:, k)
                yv = yv - delta
                call dirac_apply_b_band(cache%S11_b, p_band, yv, byv)
                if (refine_flag) then
                    bnorm = dd_dot(yv, byv)
                else
                    bnorm = dot_product(yv, byv)
                end if
                if (.not. (bnorm > 0.0_dp) .or. bnorm > huge(1.0_dp)) exit
                inv = 1.0_dp/sqrt(bnorm)
                yv = inv*yv
                byv = inv*byv
                if (refine_flag .and. rel_prev < 1.0e-6_dp) then
                    call dirac_band_hx(H, yv, p_band, hyk, muk)
                else
                    call dirac_band_hx_fast(H, yv, p_band, hyk)
                    muk = dot_product(yv, hyk)
                end if
                rel_now = equil_rel_res(hyk, byv, muk, d_scale)
                if (refine_flag .and. rel_prev >= 1.0e-6_dp .and. rel_now < 1.0e-6_dp) then
                    call dirac_band_hx(H, yv, p_band, hyk, muk)
                    rel_now = equil_rel_res(hyk, byv, muk, d_scale)
                end if
                if (rel_now < rel_best) then
                    y_best = yv
                    by_best = byv
                    hy_best = hyk
                    rel_best = rel_now
                end if
                if (rel_now < tol_col) then
                    col_ok = .true.
                    exit
                end if
                if ((step == 1 .and. rel_now > 0.65_dp*rel_prev) .or. &
                        (step >= 2 .and. rel_now > 0.85_dp*rel_prev)) then
                    if (rel_best < tol_floor) then
                        yv = y_best
                        byv = by_best
                        hyk = hy_best
                        col_ok = .true.
                    end if
                    exit
                end if
                rel_prev = rel_now
            end do
            if (.not. col_ok .and. rel_best < tol_floor) then
                yv = y_best
                byv = by_best
                hyk = hy_best
                col_ok = .true.
            end if
            if (col_ok) then
                Y(:, k) = yv
                BY(:, k) = byv
                HY(:, k) = hyk
                cycle
            end if
        end if
    end if

    ! Path B: factor D*(H - mu(k)*B)*D (and cache it), then shifted RQI steps.
    if (use_cache) then
        call dirac_shifted_rqi_band(H, S11, cache%S11_b, d_scale, mu(k), &
            p_band, BX_old(:, k), tol_col, refine_flag, cache%GB(:, :, k), &
            cache%ipiv(:, k), yv, byv, hyk, muk, rel_now, info, &
            w_out=cache%w(:, k), sigma_out=cache%sigma(k))
        if (info /= 0) then
            cache%has_fac = .false.
            return
        end if
        cache%has_fac(k) = .true.
    else
        call dirac_shifted_rqi_band(H, S11, S11_b_loc, d_scale, mu(k), &
            p_band, BX_old(:, k), tol_col, refine_flag, GB_loc, ipiv_loc, &
            yv, byv, hyk, muk, rel_now, info)
        if (info /= 0) return
    end if
    Y(:, k) = yv
    BY(:, k) = byv
    HY(:, k) = hyk
end do

allocate(H_sub(m_req, m_req), B_sub(m_req, m_req), lam_new(m_req))
H_sub = matmul(transpose(Y), HY)
B_sub = matmul(transpose(Y), BY)
call symmetrize_lower(H_sub)
call symmetrize_lower(B_sub)
a_dummy = 0.0_dp
b_dummy = 0.0_dp
rr_query = 0.0_dp
lrr = -1
call dsygv(1, 'V', 'L', m_req, a_dummy, m_req, b_dummy, m_req, lam_new, &
    rr_query, lrr, info)
if (info == 0) then
    lrr = max(1, int(rr_query(1)))
else
    lrr = max(1, 3*m_req - 1)
end if
allocate(rr_work(lrr))
call dsygv(1, 'V', 'L', m_req, H_sub, m_req, B_sub, m_req, lam_new, &
    rr_work, lrr, info)
if (info /= 0) then
    if (use_cache) cache%has_fac = .false.
    return
end if

allocate(D_new(n, m_req), BX_new(n, m_req))
D_new = matmul(Y, H_sub)
if (refine_flag) then
    do k = 1, m_req
        if (use_cache) then
            call dirac_apply_b_band(cache%S11_b, p_band, D_new(:, k), BX_new(:, k))
        else
            call dirac_apply_b_band(S11_b_loc, p_band, D_new(:, k), BX_new(:, k))
        end if
        bnorm = dd_dot(D_new(:, k), BX_new(:, k))
        if (.not. (bnorm > 0.0_dp .and. bnorm < huge(1.0_dp))) then
            if (use_cache) cache%has_fac = .false.
            return
        end if
        inv = 1.0_dp / sqrt(bnorm)
        D_new(:, k) = inv * D_new(:, k)
        BX_new(:, k) = inv * BX_new(:, k)
        call dirac_band_hx(H, D_new(:, k), p_band, HX(:, k), lam_new(k))
        bnorm = dd_dot(D_new(:, k), BX_new(:, k))
        if (bnorm > 0.0_dp .and. bnorm < huge(1.0_dp)) lam_new(k) = lam_new(k) / bnorm
    end do
else
    BX_new = matmul(BY, H_sub)
    HX = matmul(HY, H_sub)
    do k = 1, m_req
        bnorm = dot_product(D_new(:, k), BX_new(:, k))
        if (.not. (bnorm > 0.0_dp .and. bnorm < huge(1.0_dp))) then
            if (use_cache) cache%has_fac = .false.
            return
        end if
        inv = 1.0_dp / sqrt(bnorm)
        D_new(:, k) = inv * D_new(:, k)
        BX_new(:, k) = inv * BX_new(:, k)
        HX(:, k) = inv * HX(:, k)
    end do
end if

tol_res = merge(1.0e-9_dp, 1.0e-8_dp, refine_flag)
rel_m = 0.0_dp
do k = 1, m_req
    rel = equil_rel_res(HX(:, k), BX_new(:, k), lam_new(k), d_scale)
    if (k == m_req) rel_m = rel
    if (.not. (rel < tol_res)) then
        if (use_cache) cache%has_fac = .false.
        return
    end if
    if (.not. (abs(dot_product(D_new(:, k), BX_old(:, k))) > 0.5_dp)) then
        if (use_cache) cache%has_fac = .false.
        return
    end if
    if (.not. (abs(lam_new(k) - lam_old(k)) &
            <= 0.50_dp*max(abs(lam_old(k)), 1.0_dp))) then
        if (use_cache) cache%has_fac = .false.
        return
    end if
end do
call check_dirac_lowest_inertia(lam_new, rel_m, inertia_ok)
if (.not. inertia_ok) then
    if (use_cache) cache%has_fac = .false.
    return
end if
lam(1:m_req) = lam_new
D(:, 1:m_req) = D_new
converged = .true.

contains

subroutine check_dirac_lowest_inertia(eigs, rel_top, ok_out)
! Certify via Sylvester band LDL^T inertia of D*(H - sigma_chk*B)*D that
! exactly m_req - 1 eigenvalues of (H, B) lie strictly below eigs(m_req) - delta,
! proving no lower bound state was skipped.
real(dp), intent(in) :: eigs(:), rel_top
logical, intent(out) :: ok_out
integer :: kd_in, j, ii, di, col_l, col_s, c_idx, r_idx, m_bw, neg_count
real(dp) :: delta_in, gap_m, sigma_chk, ds, d_piv, inv_d, v_col, f_mul, piv_tol
real(dp) :: upd_term, upd_val
real(dp), allocatable :: Lmat(:, :), scale_row(:)
ok_out = .false.
delta_in = max(1.0e-5_dp*max(abs(eigs(m_req)), 1.0_dp), &
    1.0e4_dp*rel_top*max(abs(eigs(m_req)), 1.0_dp))
if (m_req > 1) then
    gap_m = eigs(m_req) - eigs(m_req - 1)
    if (.not. (gap_m > 1.0e-5_dp)) return
    delta_in = min(0.25_dp*gap_m, delta_in)
end if
if (.not. (delta_in > 1.0e-8_dp*max(abs(eigs(m_req)), 1.0_dp))) return
sigma_chk = eigs(m_req) - delta_in
kd_in = 2*p_band + 1
allocate(Lmat(kd_in + 1, n), scale_row(n))
Lmat = 0.0_dp
do j = 1, nb
    col_l = 2*j - 1
    col_s = 2*j
    ds = d_scale(j)*d_scale(j)
    Lmat(1, col_l) = ds*(H(j, j) - sigma_chk*S11(j, j))
    Lmat(2, col_l) = ds*H(nb + j, j)
    Lmat(1, col_s) = ds*(H(nb + j, nb + j) - sigma_chk*S11(j, j))
    do ii = j + 1, min(nb, j + p_band)
        di = ii - j
        ds = d_scale(ii)*d_scale(j)
        Lmat(1 + 2*di, col_l) = ds*(H(ii, j) - sigma_chk*S11(ii, j))
        Lmat(1 + 2*di + 1, col_l) = ds*H(nb + ii, j)
        Lmat(1 + 2*di - 1, col_s) = ds*H(ii, nb + j)
        Lmat(1 + 2*di, col_s) = ds*(H(nb + ii, nb + j) - sigma_chk*S11(ii, j))
    end do
end do
scale_row = max(abs(Lmat(1, :)), 1.0_dp)
neg_count = 0
do j = 1, n
    d_piv = Lmat(1, j)
    piv_tol = 1.0e-11_dp*scale_row(j)
    if (.not. (abs(d_piv) > piv_tol) .or. .not. (abs(d_piv) < huge(1.0_dp))) return
    if (d_piv < 0.0_dp) then
        neg_count = neg_count + 1
        if (neg_count >= m_req) return
    end if
    m_bw = min(kd_in, n - j)
    if (m_bw == 0) cycle
    inv_d = 1.0_dp/d_piv
    do c_idx = 1, m_bw
        v_col = Lmat(1 + c_idx, j)
        if (abs(v_col) <= tiny(1.0_dp)) cycle
        f_mul = v_col*inv_d
        if (.not. (abs(f_mul) <= 1.0e6_dp)) return
        do r_idx = c_idx, m_bw
            upd_term = f_mul*Lmat(1 + r_idx, j)
            upd_val = Lmat(1 + r_idx - c_idx, j + c_idx) - upd_term
            Lmat(1 + r_idx - c_idx, j + c_idx) = upd_val
            if (r_idx == c_idx) then
                scale_row(j + c_idx) = max(scale_row(j + c_idx), abs(upd_val), abs(upd_term))
            end if
        end do
    end do
end do
ok_out = (neg_count == m_req - 1)
end subroutine
end subroutine

subroutine pack_sym_band(A, kd, AB)
! Pack lower triangle of symmetric band matrix A into LAPACK lower band AB.
real(dp), intent(in) :: A(:, :)
integer, intent(in) :: kd
real(dp), intent(out) :: AB(:, :)
integer :: n, j, d
n = size(A, 1)
AB = 0.0_dp
do j = 1, n
    AB(1, j) = A(j, j)
    do d = 1, min(kd, n - j)
        AB(1 + d, j) = A(j + d, j)
    end do
end do
end subroutine

subroutine apply_block_s(S11, X, BX)
! BX = blkdiag(S11, S11) * X, with both blocks applied by DSYMM.
real(dp), intent(in) :: S11(:, :), X(:, :)
real(dp), intent(out) :: BX(:, :)
integer :: nb, m
real(dp), allocatable :: XT(:, :), XB(:, :), BT(:, :), BB(:, :)
nb = size(S11, 1)
m = size(X, 2)
if (size(S11, 2) /= nb .or. size(X, 1) /= 2*nb .or. size(BX, 1) /= 2*nb &
        .or. size(BX, 2) < m) error stop 'apply_block_s: shape'
allocate(XT(nb, m), XB(nb, m), BT(nb, m), BB(nb, m))
XT = X(1:nb, :)
XB = X(nb + 1:2*nb, :)
call dsymm('L', 'L', nb, m, 1.0_dp, S11, nb, XT, nb, 0.0_dp, BT, nb)
call dsymm('L', 'L', nb, m, 1.0_dp, S11, nb, XB, nb, 0.0_dp, BB, nb)
BX(1:nb, 1:m) = BT
BX(nb + 1:2*nb, 1:m) = BB
end subroutine

subroutine dirac_apply_b_band(S11_b, kd, y, by)
! Banded block overlap application: by = blkdiag(S11, S11) * y via DSBMV.
real(dp), intent(in) :: S11_b(:, :), y(:)
integer, intent(in) :: kd
real(dp), intent(out) :: by(:)
integer :: nb, ldab
nb = size(S11_b, 2)
ldab = size(S11_b, 1)
call dsbmv('L', nb, kd, 1.0_dp, S11_b, ldab, y(1:nb), 1, 0.0_dp, by(1:nb), 1)
call dsbmv('L', nb, kd, 1.0_dp, S11_b, ldab, y(nb + 1:2*nb), 1, 0.0_dp, &
    by(nb + 1:2*nb), 1)
end subroutine

pure function equil_rel_res(hx, bx, lamk, d_scale) result(rel)
! ||D R|| / max(||D Hx|| + |lam| ||D Bx||, tiny), D = diag(d_scale, d_scale).
real(dp), intent(in) :: hx(:), bx(:), d_scale(:)
real(dp), intent(in) :: lamk
real(dp) :: rel
integer :: nb
real(dp) :: nrm_r, nrm_hx, nrm_bx
nb = size(d_scale)
nrm_r = hypot(norm2(d_scale*(hx(1:nb) - lamk*bx(1:nb))), &
    norm2(d_scale*(hx(nb + 1:2*nb) - lamk*bx(nb + 1:2*nb))))
nrm_hx = hypot(norm2(d_scale*hx(1:nb)), norm2(d_scale*hx(nb + 1:2*nb)))
nrm_bx = hypot(norm2(d_scale*bx(1:nb)), norm2(d_scale*bx(nb + 1:2*nb)))
rel = nrm_r / max(nrm_hx + abs(lamk)*nrm_bx, tiny(1.0_dp))
end function

pure subroutine symmetrize_lower(A)
! Average the two triangles into the lower triangle read by UPLO='L'.
real(dp), intent(inout) :: A(:, :)
integer :: i, j, m
real(dp) :: s
m = min(size(A, 1), size(A, 2))
do j = 1, m
    do i = j + 1, m
        s = 0.5_dp*(A(i, j) + A(j, i))
        A(i, j) = s
    end do
end do
end subroutine

subroutine dirac_pack_gb(H, S11, d_scale, sigma, p_band, GB)
! General band storage of D*(H - sigma*B)*D, B = blkdiag(S11, S11).
! Interleaved radial index i -> rows 2*i-1 (large) and 2*i (small).
real(dp), intent(in) :: H(:, :), S11(:, :), d_scale(:), sigma
integer, intent(in) :: p_band
real(dp), intent(out) :: GB(:, :)
integer :: nb, kd, diag, i, j, di, col_l, col_s
real(dp) :: ds
nb = size(d_scale)
kd = 2*p_band + 1
diag = 2*kd + 1
if (p_band < 0 .or. size(GB, 1) < 3*kd + 1 .or. size(GB, 2) < 2*nb) &
    error stop 'dirac_pack_gb: shape'
GB = 0.0_dp
do j = 1, nb
    col_l = 2*j - 1
    col_s = 2*j
    do i = max(1, j - p_band), min(nb, j + p_band)
        di = i - j
        ds = d_scale(i)*d_scale(j)
        GB(diag + 2*di, col_l) = ds*(H(i, j) - sigma*S11(i, j))
        GB(diag + 2*di + 1, col_l) = ds*H(nb + i, j)
        GB(diag + 2*di - 1, col_s) = ds*H(i, nb + j)
        GB(diag + 2*di, col_s) = ds*(H(nb + i, nb + j) - sigma*S11(i, j))
    end do
end do
end subroutine

subroutine dirac_band_hx_fast(H, x, p_band, hx)
! Unit-stride column-major banded block matvec: hx = H * x.
real(dp), intent(in) :: H(:, :), x(:)
integer, intent(in) :: p_band
real(dp), intent(out) :: hx(:)
integer :: nb, j, i0, i1
real(dp) :: xj1, xj2
nb = size(x) / 2
hx = 0.0_dp
do j = 1, nb
    i0 = max(1, j - p_band)
    i1 = min(nb, j + p_band)
    xj1 = x(j)
    xj2 = x(nb + j)
    hx(i0:i1) = hx(i0:i1) + H(i0:i1, j)*xj1 + H(i0:i1, nb + j)*xj2
    hx(nb + i0:nb + i1) = hx(nb + i0:nb + i1) + H(nb + i0:nb + i1, j)*xj1 &
        + H(nb + i0:nb + i1, nb + j)*xj2
end do
end subroutine

real(dp) pure function dd_dot(u, v) result(res)
! Dekker-Veltkamp product and Knuth two-sum dot product.
real(dp), intent(in) :: u(:), v(:)
real(dp), parameter :: split = 134217729.0_dp
integer :: i
real(dp) :: a, b, ca, ah, al, cb, bh, bl, p, e, s, ve, shi, slo
shi = 0.0_dp
slo = 0.0_dp
do i = 1, size(u)
    a = u(i)
    b = v(i)
    p = a*b
    ca = split*a
    ah = ca - (ca - a)
    al = a - ah
    cb = split*b
    bh = cb - (cb - b)
    bl = b - bh
    e = ((ah*bh - p) + ah*bl + al*bh) + al*bl
    s = shi + p
    ve = s - shi
    slo = slo + ((shi - (s - ve)) + (p - ve)) + e
    shi = s
end do
res = shi + slo
end function

subroutine dirac_band_hx(H, x, p_band, hx, rq_opt)
! Column-wise double-double banded block matvec. Optional rq_opt = x^T hx.
real(dp), intent(in) :: H(:, :), x(:)
integer, intent(in) :: p_band
real(dp), intent(out) :: hx(:)
real(dp), intent(out), optional :: rq_opt
real(dp), parameter :: split = 134217729.0_dp
integer :: nb, n, j, i, i0, i1
real(dp), allocatable :: hx_hi(:), hx_lo(:)
real(dp) :: x1, x2, c1, c2, x1h, x1l, x2h, x2l
real(dp) :: a, p, ca, ah, al, e, s, ve
real(dp) :: cb, bh, bl, rq_hi, rq_lo
n = size(x)
if (mod(n, 2) /= 0) error stop 'dirac_band_hx: shape'
nb = n/2
if (p_band < 0 .or. size(hx) /= n .or. size(H, 1) /= n &
        .or. size(H, 2) /= n) error stop 'dirac_band_hx: shape'
allocate(hx_hi(n), hx_lo(n))
hx_hi = 0.0_dp
hx_lo = 0.0_dp
do j = 1, nb
    x1 = x(j)
    c1 = split*x1
    x1h = c1 - (c1 - x1)
    x1l = x1 - x1h
    x2 = x(nb + j)
    c2 = split*x2
    x2h = c2 - (c2 - x2)
    x2l = x2 - x2h
    i0 = max(1, j - p_band)
    i1 = min(nb, j + p_band)
    do i = i0, i1
        a = H(i, j)
        p = a*x1
        ca = split*a
        ah = ca - (ca - a)
        al = a - ah
        e = ((ah*x1h - p) + ah*x1l + al*x1h) + al*x1l
        s = hx_hi(i) + p
        ve = s - hx_hi(i)
        hx_lo(i) = hx_lo(i) + ((hx_hi(i) - (s - ve)) + (p - ve)) + e
        hx_hi(i) = s
        a = H(i, nb + j)
        p = a*x2
        ca = split*a
        ah = ca - (ca - a)
        al = a - ah
        e = ((ah*x2h - p) + ah*x2l + al*x2h) + al*x2l
        s = hx_hi(i) + p
        ve = s - hx_hi(i)
        hx_lo(i) = hx_lo(i) + ((hx_hi(i) - (s - ve)) + (p - ve)) + e
        hx_hi(i) = s
    end do
    do i = i0, i1
        a = H(nb + i, j)
        p = a*x1
        ca = split*a
        ah = ca - (ca - a)
        al = a - ah
        e = ((ah*x1h - p) + ah*x1l + al*x1h) + al*x1l
        s = hx_hi(nb + i) + p
        ve = s - hx_hi(nb + i)
        hx_lo(nb + i) = hx_lo(nb + i) + ((hx_hi(nb + i) - (s - ve)) + (p - ve)) + e
        hx_hi(nb + i) = s
        a = H(nb + i, nb + j)
        p = a*x2
        ca = split*a
        ah = ca - (ca - a)
        al = a - ah
        e = ((ah*x2h - p) + ah*x2l + al*x2h) + al*x2l
        s = hx_hi(nb + i) + p
        ve = s - hx_hi(nb + i)
        hx_lo(nb + i) = hx_lo(nb + i) + ((hx_hi(nb + i) - (s - ve)) + (p - ve)) + e
        hx_hi(nb + i) = s
    end do
end do
hx = hx_hi + hx_lo
if (present(rq_opt)) then
    rq_hi = 0.0_dp
    rq_lo = 0.0_dp
    do i = 1, n
        a = x(i)
        p = a*hx_hi(i)
        ca = split*a
        ah = ca - (ca - a)
        al = a - ah
        cb = split*hx_hi(i)
        bh = cb - (cb - hx_hi(i))
        bl = hx_hi(i) - bh
        e = ((ah*bh - p) + ah*bl + al*bh) + al*bl
        s = rq_hi + p
        ve = s - rq_hi
        rq_lo = rq_lo + ((rq_hi - (s - ve)) + (p - ve)) + e + a*hx_lo(i)
        rq_hi = s
    end do
    rq_opt = rq_hi + rq_lo
end if
end subroutine

subroutine dirac_shifted_rqi_band(H, S11, S11_b, d_scale, sigma, p_band, bx, &
        tol_stop, use_repro, GB, ipiv, y, by, hy, mu_out, rel_out, info, &
        w_out, sigma_out)
! Factor A_eq = D*(H - sigma*B)*D in interleaved band storage and apply up to
! 3 shifted inverse-iteration steps (with one optional RQI reshift if the first
! shift stalls above tol_floor), stopping early once residual < tol_stop.
! use_repro accumulates Hx and the Rayleigh quotient in double-double.
! Optional w_out and sigma_out receive the first B-normalized solve and shift
! matching the final LU factor left in GB/ipiv.
real(dp), intent(in) :: H(:, :), S11(:, :), S11_b(:, :), d_scale(:), sigma, bx(:)
real(dp), intent(in) :: tol_stop
logical, intent(in) :: use_repro
integer, intent(in) :: p_band
real(dp), intent(inout) :: GB(:, :)
integer, intent(inout) :: ipiv(:)
real(dp), intent(out) :: y(:), by(:), hy(:), mu_out, rel_out
integer, intent(out) :: info
real(dp), intent(out), optional :: w_out(:), sigma_out
integer :: nb, n, kd, ldab, i, step, reshift
real(dp) :: sigma_use, bnorm, inv, tol_floor, rel_prev, rel_best, mu_best
real(dp), allocatable :: z(:), y_best(:), by_best(:), hy_best(:)
nb = size(d_scale)
n = 2*nb
kd = 2*p_band + 1
ldab = 3*kd + 1
if (p_band < 0 .or. size(bx) /= n .or. size(y) /= n .or. size(by) /= n &
        .or. size(hy) /= n .or. size(ipiv) < n .or. size(GB, 1) < ldab &
        .or. size(GB, 2) < n) error stop 'dirac_shifted_rqi_band: shape'
if (present(w_out)) then
    if (size(w_out) /= n) error stop 'dirac_shifted_rqi_band: shape'
    w_out = 0.0_dp
end if
if (present(sigma_out)) sigma_out = sigma
y = 0.0_dp
by = 0.0_dp
hy = 0.0_dp
mu_out = sigma
rel_out = huge(1.0_dp)
rel_best = huge(1.0_dp)
mu_best = sigma
tol_floor = max(tol_stop, merge(5.0e-10_dp, 1.0e-9_dp, use_repro))
allocate(z(n), y_best(n), by_best(n), hy_best(n))
y_best = 0.0_dp
by_best = 0.0_dp
hy_best = 0.0_dp

sigma_use = sigma
do reshift = 1, 2
    if (reshift == 2) then
        if (rel_best < tol_floor) exit
        if (.not. (abs(dot_product(y_best, bx)) > 0.5_dp)) exit
        if (.not. (abs(mu_best - sigma) <= 0.5_dp*max(abs(sigma), 1.0_dp))) exit
        sigma_use = mu_best
    end if
    call dirac_pack_gb(H, S11, d_scale, sigma_use, p_band, GB)
    call dgbtrf(n, n, kd, kd, GB, size(GB, 1), ipiv, info)
    if (info /= 0) then
        sigma_use = sigma_use + 1.0e-7_dp*max(abs(sigma_use), 1.0_dp)
        call dirac_pack_gb(H, S11, d_scale, sigma_use, p_band, GB)
        call dgbtrf(n, n, kd, kd, GB, size(GB, 1), ipiv, info)
        if (info /= 0) return
    end if
    if (present(sigma_out)) sigma_out = sigma_use
    if (reshift == 1) then
        do i = 1, nb
            z(2*i - 1) = d_scale(i)*bx(i)
            z(2*i) = d_scale(i)*bx(nb + i)
        end do
    else
        do i = 1, nb
            z(2*i - 1) = d_scale(i)*by_best(i)
            z(2*i) = d_scale(i)*by_best(nb + i)
        end do
    end if
    rel_prev = rel_best
    do step = 1, 3
        call dgbtrs('N', n, kd, kd, 1, GB, size(GB, 1), ipiv, z, n, info)
        if (info /= 0) return
        do i = 1, nb
            y(i) = d_scale(i)*z(2*i - 1)
            y(nb + i) = d_scale(i)*z(2*i)
        end do
        call dirac_apply_b_band(S11_b, p_band, y, by)
        if (use_repro) then
            bnorm = dd_dot(y, by)
        else
            bnorm = dot_product(y, by)
        end if
        if (.not. (bnorm > 0.0_dp) .or. bnorm > huge(1.0_dp)) then
            info = 1
            return
        end if
        inv = 1.0_dp/sqrt(bnorm)
        y = inv*y
        by = inv*by
        if (step == 1) then
            if (present(w_out)) w_out = y
        end if
        if (use_repro) then
            call dirac_band_hx(H, y, p_band, hy, mu_out)
        else
            call dirac_band_hx_fast(H, y, p_band, hy)
            mu_out = dot_product(y, hy)
        end if
        rel_out = equil_rel_res(hy, by, mu_out, d_scale)
        if (rel_out < rel_best) then
            y_best = y
            by_best = by
            hy_best = hy
            mu_best = mu_out
            rel_best = rel_out
        end if
        if (rel_out < tol_stop) exit
        if (step >= 2 .and. rel_out < tol_floor &
                .and. rel_out > 0.85_dp*rel_prev) exit
        rel_prev = rel_out
        if (step < 3) then
            do i = 1, nb
                z(2*i - 1) = d_scale(i)*by(i)
                z(2*i) = d_scale(i)*by(nb + i)
            end do
        end if
    end do
    if (rel_best < tol_floor) exit
end do
y = y_best
by = by_best
hy = hy_best
mu_out = mu_best
rel_out = rel_best
info = 0
end subroutine

end module
