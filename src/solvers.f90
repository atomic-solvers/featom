module solvers
use types, only: dp
use lapack, only: dlamch, dsysv, dsyevx, dsytrf, dsytrs, dsyevr, dpotrf, &
    dtrsm, dsygst, dpbtrf, dpbtrs
use rgsafemath, only: sym_gev_subset_refine_block2
implicit none
private
public solve_sym, solve_eig_irange, solve_sym2, solve_sym_setup, &
    dirac_overlap_factor, solve_dirac_irange_factored, &
    solve_spd_band_setup, solve_spd_band_solve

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
allocate(Amt(n,n), isuppz(2*max(1, n)))
Amt = Am
abstol = 2*dlamch('S')
! Workspace query, then blocked DSYEVR. dsyevx is the fallback.
allocate(work(1), iwork(1))
lwork = -1
liwork = -1
m = 0
call dsyevr('V', 'I', 'L', n, Amt, n, 0.0_dp, 0.0_dp, l, h, abstol, m, &
    lam, c, n, isuppz, work, lwork, iwork, liwork, info)
if (info == 0) then
    lwork = max(1, int(work(1)))
    liwork = max(1, iwork(1))
    deallocate(work, iwork)
    allocate(work(lwork), iwork(liwork))
    Amt = Am
    call dsyevr('V', 'I', 'L', n, Amt, n, 0.0_dp, 0.0_dp, l, h, abstol, m, &
        lam, c, n, isuppz, work, lwork, iwork, liwork, info)
end if
if (info /= 0) then
    deallocate(work, iwork)
    lwork = 8*n
    allocate(work(lwork), iwork(5*n), ifail(n))
    Amt = Am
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
        refine_iters)
! Eigenpairs of the shifted Dirac pencil H c = lam diag(S11, S11) c.
! L11 is the lower Cholesky factor of D_s * S11 * D_s where D_s = diag(d_scale).
! Eigenvectors are S-normalized, matching dsygvd(1, 'V', 'L', ...).
! Eigenpairs (both eigenvalues and eigenvectors) are refined with rgsafemath's
! certified block-diagonal residual refinement (sym_gev_subset_refine_block2)
! on H c = lam diag(S11, S11) c, eliminating binary64 DSYTRD/DSYEVX
! eigenpair perturbation on the high-dynamic-range shifted squared Dirac pencil.
real(dp), intent(in) :: H(:,:), S11(:,:), L11(:,:), d_scale(:)
integer, intent(in) :: eimin, eimax
real(dp), intent(out) :: lam(:), D(:,:)
integer, intent(in), optional :: refine_iters
integer :: nb, n, m_req, m, info, lwork, i, j, n_ref, iters_used, ierr
real(dp) :: abstol, work_query(1), max_rel_res
integer, allocatable :: iwork(:), ifail(:)
real(dp), allocatable :: B11(:,:), B22(:,:), B21(:,:), A(:,:), work(:), w(:)
real(dp), allocatable :: Y1(:,:), Y2(:,:), weyl_b(:), kato_b(:)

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

allocate(B11(nb, nb), B22(nb, nb), B21(nb, nb), A(n, n))
B11 = 0
B22 = 0
do j = 1, nb
    do i = j, nb
        B11(i, j) = d_scale(i) * H(i, j) * d_scale(j)
        B22(i, j) = d_scale(i) * H(nb + i, nb + j) * d_scale(j)
    end do
    do i = 1, nb
        B21(i, j) = d_scale(i) * H(nb + i, j) * d_scale(j)
    end do
end do

! L^{-1} (D H11 D) L^{-T} and L^{-1} (D H22 D) L^{-T} on contiguous blocks.
call dsygst(1, 'L', nb, B11, nb, L11, nb, info)
if (info /= 0) error stop 'DSYGST ERROR'
call dsygst(1, 'L', nb, B22, nb, L11, nb, info)
if (info /= 0) error stop 'DSYGST ERROR'
! L^{-1} * (D A21 D) * L^{-T}
call dtrsm('L', 'L', 'N', 'N', nb, nb, 1.0_dp, L11, nb, B21, nb)
call dtrsm('R', 'L', 'T', 'N', nb, nb, 1.0_dp, L11, nb, B21, nb)

A = 0
A(1:nb, 1:nb) = B11
A(nb+1:n, 1:nb) = B21
A(nb+1:n, nb+1:n) = B22

! Use DSYEVX (bisection + inverse iteration) rather than DSYEVR (MRRR) because
! the shifted squared Dirac operator is indefinite with extreme dynamic range
! (~10^16 kinetic ceiling vs ~10^4..10^8 bound states).
abstol = 2*dlamch('S')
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

! Certified block-diagonal refinement. B = blkdiag(S11, S11).
! On the shifted squared Dirac operator, ||D A x|| / |lambda| ~ 10^5 sets a
! binary64 residual representation floor near 10^-11 (while the certified Weyl
! energy bound weyl_b / (2 c^2) is ~10^-12..10^-9 Ha). Target tol = 10^-10 so
! converged pairs stop after one Newton sweep; callers that pass refine_iters=0
! (such as early SCF iterations) keep the equilibrated DSYEVX eigenpairs directly.
n_ref = 2
if (present(refine_iters)) n_ref = refine_iters
lam(1:m) = w(1:m)
if (n_ref > 0) then
    allocate(weyl_b(m), kato_b(m))
    call sym_gev_subset_refine_block2(H, S11, L11, d_scale, D(:, 1:m), lam(1:m), &
        n_ref, 1.0e-10_dp, weyl_b, kato_b, max_rel_res, iters_used, ierr)
    if (ierr /= 0) error stop 'sym_gev_subset_refine_block2 failed'
    if (.not. (max_rel_res <= 1.0e-8_dp)) error stop &
        'sym_gev_subset_refine_block2 did not meet residual tolerance'
end if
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

end module
