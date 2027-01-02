module hartree_screening
! Hartree screening function
use types, only: dp
use rgsafemath, only: repro_sum
use lapack, only: dgemm
use feutils, only: define_connect, c2fullc2, fe2quad, get_parent_nodes, &
        phih, dphih, phih_array, dphih_array, get_quad_pts, &
        fe2quad_core, fe2quad_gj
use solvers, only: solve_sym, solve_sym2, solve_spd_band_solve
implicit none
private
public assemble_poisson_A, hartree_potential3, hartree_potential_gj, &
    poisson_gj_cache_t, poisson_gj_setup, hartree_potential_gj_cached, &
    assemble_poisson_A_band, hartree_potential3_band

type :: poisson_gj_cache_t
    real(dp), allocatable :: xe(:)
    real(dp), allocatable :: xiq(:)
    real(dp), allocatable :: wtq(:)
    real(dp), allocatable :: xiq1(:)
    real(dp), allocatable :: wtq1(:)
    real(dp), allocatable :: xq(:, :)
    real(dp), allocatable :: L1_m2(:, :)
    real(dp), allocatable :: R1_m1(:, :)
    real(dp), allocatable :: tot1_m2(:)
    real(dp), allocatable :: tot1_m1(:)
    real(dp), allocatable :: IL(:, :)
    real(dp), allocatable :: IR(:, :)
    real(dp) :: zeta
    integer :: Ne
    integer :: Nq
end type

contains

subroutine assemble_poisson_A(xin, xe, ib, xiq, wtq, dphihq, Am)
! forms system equation matrices corresponding to the problem
! -u''(r) = f(x)*r
! subject to boundary conditions consistent with basis specified by ib
! The weak formulation is:
! \int u'(r)*v'(r) \d r = \int f(x) * r * v(x) \d r
real(dp), intent(in) :: xin(:)       ! parent basis nodes
real(dp), intent(in) :: xe(:)        ! element coordinates
integer, intent(in) :: ib(:,:)       ! basis connectivity: ib(i,j) = index of
    ! basis function associated with local basis function i of element j.
    ! 0 = no associated basis fn.
real(dp), intent(in) :: xiq(:)       ! quadrature points
real(dp), intent(in) :: wtq(:)       ! quadrature weights
real(dp), intent(in) :: dphihq(:,:)  ! parent basis derivative at quadrature points
real(dp), intent(out) :: Am(:,:)     ! system matrix: Am c = bv
integer :: Ne, Nb                ! number of elements, basis functions
integer :: p                     ! order of FE/SE basis
integer :: e                     ! element index
integer :: i,j                   ! basis fn indices
integer :: al,be                 ! "alpha", "beta": local basis fn indices
real(dp) :: xa,xb                ! element boundary node coordinates
real(dp) :: jac                  ! Jacobian of transformation from parent
    ! coords xi in [-1,1] to coords x in [xa,xb]: x = (xb-xa)/2 xi + (xb+xa)/2
real(dp), dimension(size(xiq)) :: intq, xq, m

! initializations
Ne = size(ib, 2)
Nb = maxval(ib)
p = size(xin)-1
if (size(xin) /= size(ib,1)) &
    error stop "Error: inconsistent parent node and connectivity dimensions."
if (size(Am,1) /= Nb) &
    error stop "Error: size of Am inconsistent with Nb."
! accumulate Am matrix and bv vector
! compute lower triangle
Am = 0
do e = 1, Ne
    xa = xe(e)
    xb = xe(e+1)
    jac = (xb - xa)/2  ! affine mapping
    xq = (xiq+1)/2*(xb-xa)+xa
    m = wtq*xq**2/jac
    ! compute matrix/vector elements (integrals transformed to [-1,1])
    do al = 1, p+1
        i = ib(al, e)
        if (i == 0) cycle              ! omit boundary basis fns for Dirichlet BCs
        do be = 1, p+1
            j = ib(be, e)
            if (j == 0) cycle           ! omit boundary basis fns for Dirichlet BCs
            if (j > i) cycle            ! compute only lower triangles
            intq = dphihq(:, al) * dphihq(:, be)
            Am(i, j) = Am(i, j) + sum(m*intq)
        end do
    end do
end do
! fill in upper triangle
do j = 1, Nb
    do i = 1, j-1
        Am(i, j) = Am(j, i)
    end do
end do
end subroutine

subroutine assemble_poisson_b(f_vals, xin, xe, ib, xiq, wtq, phihq, bv)
! forms system equation matrices corresponding to the problem
! -u''(r) = f(x)*r
! subject to boundary conditions consistent with basis specified by ib
! The weak formulation is:
! \int u'(r)*v'(r) \d r = \int f(x) * r * v(x) \d r
real(dp), intent(in) :: f_vals(:,:)   ! f(x) at quadrature points:
   ! f_vals(i,j) = value at ith point in jth element
real(dp), intent(in) :: xin(:)       ! parent basis nodes
real(dp), intent(in) :: xe(:)        ! element coordinates
integer, intent(in) :: ib(:,:)       ! basis connectivity: ib(i,j) = index of
    ! basis function associated with local basis function i of element j.
    ! 0 = no associated basis fn.
real(dp), intent(in) :: xiq(:)       ! quadrature points
real(dp), intent(in) :: wtq(:)       ! quadrature weights
real(dp), intent(in) :: phihq(:,:)   ! parent basis at quadrature points
real(dp), intent(out) :: bv(:)       ! source vector: Am c = bv
integer :: Ne, Nb                ! number of elements, basis functions
integer :: p                     ! order of FE/SE basis
integer :: e                     ! element index
integer :: i                     ! basis fn indices
integer :: al                    ! "alpha", local basis fn indices
real(dp) :: xa,xb                ! element boundary node coordinates
real(dp) :: jac                  ! Jacobian of transformation from parent
    ! coords xi in [-1,1] to coords x in [xa,xb]: x = (xb-xa)/2 xi + (xb+xa)/2
real(dp), dimension(size(xiq)) :: xq, bq, m

! initializations
Ne = size(ib, 2)
Nb = maxval(ib)
p = size(xin)-1
if (size(xin) /= size(ib,1)) &
    error stop "Error: inconsistent parent node and connectivity dimensions."
if (size(bv,1) /= Nb) &
    error stop "Error: size of bv inconsistent with Nb."
! accumulate Am matrix and bv vector
! compute lower triangle
bv = 0
do e = 1, Ne
    xa = xe(e)
    xb = xe(e+1)
    jac = (xb - xa)/2  ! affine mapping
    xq = (xiq+1)/2*(xb-xa)+xa
    m = wtq*xq**2*jac
    ! compute matrix/vector elements (integrals transformed to [-1,1])
    do al = 1, p+1
        i = ib(al, e)
        if (i == 0) cycle              ! omit boundary basis fns for Dirichlet BCs
        bq = f_vals(:,e)*phihq(:,al)
        bv(i) = bv(i) + sum(m * bq)
    end do
end do
end subroutine

function hartree_potential3(N, p, xe, xin, in, ib, xiq, wtq, phihq, Am, ipiv, f) result(uq)
! Equivalently, the V(r) is the solution of the radial Poisson equation:
!   V''(r) + (2/r)*V'(r) = -f(r)
! Note that in DFT, f(r) = 4*pi*n(r)
! We rewrite the equation as:
!   -u''(r) = f(r)*r
! where u(r) = V(r)*r.
! The weak form is:
!   \int u'(r)*v'(r) \d r = \int f(x) * r * v(x) \d r
! And the boundary conditions are u(0) = 0 and u'(rmax) = 0. Finally, the
! potential is calculated as V(r) = u(r) / r.
!
! The input f is the function f(r) defined on Gauss-Legendre (GL) quadrature
! grid.
!
! The V(r) is returned on the GL grid.
!
real(dp), intent(in) :: N ! electron count; V(rmax) = N/rmax (N = Z if neutral)
integer, intent(in) :: p ! polynomial order to use for Y^k
real(dp), intent(in) :: xe(:), xin(:), xiq(:), wtq(:), f(:,:), phihq(:,:), Am(:,:)
integer, intent(in) :: in(:,:), ib(:,:), ipiv(:)
real(dp), dimension(size(xiq), size(xe)-1) :: uq, xq
integer :: Ne
real(dp) :: fullc((size(xe-1)-1)*p+1)
real(dp), allocatable :: bv(:), u(:)
integer :: Nb
Ne = size(xe)-1
! Make sure the fullc has the right size:
if ( .not. (size(fullc) == maxval(in)) ) then
   error stop 'Wrong size for fullc'
end if
call get_quad_pts(xe, xiq, xq)

Nb = maxval(ib)
allocate(bv(Nb), u(Nb))
call assemble_poisson_b(f, xin, xe, ib, xiq, wtq, phihq, bv)
! solve
u = solve_sym2(Am, bv, ipiv)
! Transform solution from FE coefficient vector to full coefficient vector
call c2fullc2(in, ib, u, fullc)
! transform solution to quadrature grid
call fe2quad_core(xe, xin, in, fullc, phihq, uq)
! Dirichlet solve gives V(rmax) = 0. The physical Hartree tail is N/r, so shift
! by the electron count. The Dirac solver gets the same tail from u'(rmax) = 0
! on u = r*V, which integrates to N without using Z.
uq = uq + N/xe(Ne+1)
end function


subroutine assemble_poisson_gj(f_vals, xin, xe, ib, xiq, wtq, xiq1, wtq1, &
        zeta, Am, bv)
! forms system equation matrices corresponding to the problem
! -u''(r) = f(x)*r
! subject to boundary conditions consistent with basis specified by ib
! The weak formulation is:
! \int u'(r)*v'(r) \d r = \int f(x) * r * v(x) \d r
! Gauss-Jacobi weights for beta = zeta already include (1+xi)**zeta.
! Element 1 therefore integrates f(r)*r*v(r) with
! bq = r * jac * wt / (1+xi)**zeta. That equals the r**(-zeta) form
! when xe(1) = 0, and it remains the Jacobi weight when xe(1) /= 0.
! zeta and xiq1/wtq1 must be the same Gauss-Jacobi rule.
real(dp), intent(in) :: f_vals(:,:)   ! f(x) at quadrature points:
   ! f_vals(i,j) = value at ith point in jth element
real(dp), intent(in) :: xin(:)       ! parent basis nodes
real(dp), intent(in) :: xe(:)        ! element coordinates
integer, intent(in) :: ib(:,:)       ! basis connectivity: ib(i,j) = index of
    ! basis function associated with local basis function i of element j.
    ! 0 = no associated basis fn.
real(dp), intent(in) :: xiq(:), xiq1(:)       ! quadrature points
real(dp), intent(in) :: wtq(:), wtq1(:)       ! quadrature weights
real(dp), intent(in) :: zeta
real(dp), intent(out) :: Am(:,:)     ! system matrix: Am c = bv
real(dp), intent(out) :: bv(:)       ! source vector: Am c = bv
integer :: Ne, Nb                ! number of elements, basis functions
integer :: p                     ! order of FE/SE basis
integer :: e                     ! element index
integer :: i,j                   ! basis fn indices
integer :: al,be                 ! "alpha", "beta": local basis fn indices
integer :: iq                    ! quadrature point index
real(dp) :: xa,xb                ! element boundary node coordinates
real(dp) :: jac                  ! Jacobian of transformation from parent
    ! coords xi in [-1,1] to coords x in [xa,xb]: x = (xb-xa)/2 xi + (xb+xa)/2
real(dp), dimension(size(xiq),size(xin)) :: phihq, dphihq, phihq1   ! parent
    ! basis fns and derivs at quadrature points:
    ! phihq(i,j) = value of jth function at ith quadrature point
real(dp), dimension(size(xiq)) :: intq, bq, xq

! initializations
Ne = size(ib, 2)
Nb = maxval(ib)
p = size(xin)-1
if (size(xin) /= size(ib,1)) &
    error stop "Error: inconsistent parent node and connectivity dimensions."
if (size(Am,1) /= Nb .or. size(bv,1) /= Nb) &
    error stop "Error: size of Am and/or bv inconsistent with Nb."
! tabulate parent basis and derivatives at quadrature points
do al = 1, p+1
    do iq = 1, size(xiq)
        phihq(iq, al) = phih(xin, al, xiq(iq))
        phihq1(iq, al) = phih(xin, al, xiq1(iq))
        dphihq(iq, al) = dphih(xin, al, xiq(iq))
    end do
end do
! accumulate Am matrix and bv vector
! compute lower triangle
Am = 0; bv = 0
do e = 1, Ne
    xa = xe(e)
    xb = xe(e+1)
    jac = (xb - xa)/2  ! affine mapping
    if (e == 1 .and. zeta > -1) then
        xq = (xiq1+1)/2*(xb-xa)+xa
        bq = xq * jac**(zeta) * jac*wtq1 / xq**(zeta)
    else
        xq = (xiq+1)/2*(xb-xa)+xa
        bq = xq * jac*wtq
    end if
    ! compute matrix/vector elements (integrals transformed to [-1,1])
    do al = 1, p+1
        i = ib(al, e)
        if (i == 0) cycle              ! omit boundary basis fns for Dirichlet BCs
        if (e == 1 .and. zeta > -1) then
            bv(i) = bv(i) + repro_sum(bq*f_vals(:, e)*phihq1(:,al))
        else
            bv(i) = bv(i) + repro_sum(bq*f_vals(:, e)*phihq(:,al))
        end if
        do be = 1, p+1
            j = ib(be, e)
            if (j == 0) cycle           ! omit boundary basis fns for Dirichlet BCs
            if (j > i) cycle            ! compute only lower triangles
            intq = dphihq(:, al) * dphihq(:, be) / jac**2
            Am(i, j) = Am(i, j) + repro_sum(wtq*intq*jac)
        end do
    end do
end do
! fill in upper triangle
do j = 1, Nb
    do i = 1, j-1
        Am(i, j) = Am(j, i)
    end do
end do
end subroutine

function hartree_potential_gj(p, xe, xiq, wtq, xiq1, wtq1, zeta, f0) result(uq)
! Equivalently, the V(r) is the solution of the radial Poisson equation:
!   V''(r) + (2/r)*V'(r) = -f(r)
! Note that in DFT, f(r) = 4*pi*n(r)
! We rewrite the equation as:
!   -u''(r) = f(r)*r
! where u(r) = V(r)*r.
! The weak form is:
!   \int u'(r)*v'(r) \d r = \int f(x) * r * v(x) \d r
! And the boundary conditions are u(0) = 0 and u'(rmax) = 0. Finally, the
! potential is calculated as V(r) = u(r) / r.
!
! The input f0 is the function f(r) defined on Gauss-Legendre (GL) quadrature
! grid for all the elements except for the first element where f(r) is defined
! on a Gauss-Jacobi (GJ) quadrature grid with exponent zeta at the origin.
!
! The solution V(r) is returned on the same grid.
!
integer, intent(in) :: p ! polynomial order to use for Y^k
real(dp), intent(in) :: xe(:), xiq(:), wtq(:), xiq1(:), wtq1(:), f0(:,:)
real(dp), dimension(size(xiq), size(xe)-1) :: uq, xq
real(dp), intent(in) :: zeta
real(dp) :: Yq(size(xiq), size(xe)-1)
!real(dp) :: xn(p+1, size(xe)-1)
real(dp), allocatable :: xin(:)
integer, allocatable :: ib(:, :), in(:, :)
integer :: Ne
real(dp) :: fullc((size(xe-1)-1)*p+1)
real(dp), allocatable :: Am(:, :), bv(:), u(:)
integer :: Nb
Ne = size(xe)-1
allocate(xin(p+1))
call get_parent_nodes(2, p, xin)
allocate(in(p+1, Ne), ib(p+1, Ne))
call define_connect(1, 2, Ne, p, in, ib)
! Make sure the fullc has the right size:
if ( .not. (size(fullc) == maxval(in)) ) then
   error stop 'Wrong size for fullc'
end if

call get_quad_pts(xe, xiq, xq)

!print *, "Poisson: zeta =", zeta
!print *, "Poisson: using GJ"

Nb = maxval(ib)
allocate(Am(Nb, Nb), bv(Nb), u(Nb))
call assemble_poisson_gj(f0, xin, xe, ib, xiq, wtq, xiq1, wtq1, zeta, Am, bv)

! solve
u = solve_sym(Am, bv)
! Transform solution from FE coefficient vector to full coefficient vector
call c2fullc2(in, ib, u, fullc)
! transform solution to quadrature grid
call fe2quad(xe, xin, xiq, in, fullc, Yq)

call get_quad_pts(xe(:2), xiq1, xq(:,:1))
call fe2quad_gj(xe, xin, xiq, xiq1, in, fullc, Yq)
uq = Yq/xq
end function

subroutine eval_jacobi_table(nmax, a, b, x, P)
! Evaluate Jacobi polynomials P_k^{(a,b)}(x(q)) for k = 0..nmax as P(q, k+1).
integer, intent(in) :: nmax
real(dp), intent(in) :: a, b, x(:)
real(dp), intent(out) :: P(:, :)
integer :: k
real(dp) :: c1, c2, c3, c4, s

P(:, 1) = 1.0_dp
if (nmax == 0) return
P(:, 2) = 0.5_dp*((a - b) + (a + b + 2.0_dp)*x)
do k = 1, nmax - 1
    s = 2.0_dp*real(k, dp) + a + b
    c1 = 2.0_dp*real(k + 1, dp)*(real(k + 1, dp) + a + b)*s
    c2 = (s + 1.0_dp)*(a*a - b*b)
    c3 = s*(s + 1.0_dp)*(s + 2.0_dp)
    c4 = 2.0_dp*(real(k, dp) + a)*(real(k, dp) + b)*(s + 2.0_dp)
    P(:, k + 2) = ((c2 + c3*x)*P(:, k + 1) - c4*P(:, k))/c1
end do
end subroutine

subroutine mult_1pt_jacobi_mat(m_in, b, A_mat)
! Build the (m_in + 1) x m_in operator mapping P_k^{(0,b)} coefficients to
! (1 + t) * sum_k c_k P_k^{(0,b)}(t) via the 3-term Jacobi recurrence.
integer, intent(in) :: m_in
real(dp), intent(in) :: b
real(dp), intent(out) :: A_mat(m_in + 1, m_in)
integer :: k
real(dp) :: s, ak, bk, ck

A_mat = 0.0_dp
if (m_in >= 1) then
    A_mat(2, 1) = 2.0_dp/(b + 2.0_dp)
    A_mat(1, 1) = 1.0_dp + b/(b + 2.0_dp)
end if
do k = 1, m_in - 1
    s = 2.0_dp*real(k, dp) + b
    ak = 2.0_dp*real(k + 1, dp)*(real(k + 1, dp) + b)/((s + 1.0_dp)*(s + 2.0_dp))
    bk = (b*b)/(s*(s + 2.0_dp))
    ck = 2.0_dp*real(k, dp)*(real(k, dp) + b)/(s*(s + 1.0_dp))
    A_mat(k + 2, k + 1) = ak
    A_mat(k + 1, k + 1) = 1.0_dp + bk
    A_mat(k, k + 1) = ck
end do
end subroutine

subroutine poisson_gj_setup(xe, xiq, wtq, xiq1, wtq1, zeta, cache)
! Precompute the exact 1D radial Poisson Green's function on the element grid:
!   -u''(r) = r * f(r),  u(r0) = 0,  u'(rmax) = 0,  V(r) = u(r) / r
!   u(r) = int_{r0}^r (s - r0) s f(s) ds + (r - r0) int_r^{rmax} s f(s) ds.
! Element 1 with zeta > -1 integrates (1 + t)**zeta * smooth(t) analytically
! via the Jacobi(0, zeta) Rodrigues antiderivative (DLMF 18.9.16), capturing
! the relativistic r**(2*alpha + 1) potential term without O(p^4) stiffness
! conditioning or matrix inversion. Elements 2..Ne use Legendre spectral
! integration matrices on [-1, 1].
real(dp), intent(in) :: xe(:), xiq(:), wtq(:), xiq1(:), wtq1(:)
real(dp), intent(in) :: zeta
type(poisson_gj_cache_t), intent(out) :: cache
integer :: Ne, Nq, e, k, q
real(dp) :: jac, jac0, r0, hk, c0
real(dp), allocatable :: P0(:, :), T0(:, :), A0(:, :)
real(dp), allocatable :: P1(:, :), P1_ant(:, :), T1(:, :), inv_w1(:)
real(dp), allocatable :: M1(:, :), M2(:, :), M21(:, :), I1(:, :), R1(:, :)
real(dp), allocatable :: M1_T1(:, :), M21_T1(:, :)

Ne = size(xe) - 1
Nq = size(xiq)
r0 = xe(1)
cache%Ne = Ne
cache%Nq = Nq
cache%zeta = zeta
cache%xe = xe
cache%xiq = xiq
cache%wtq = wtq
cache%xiq1 = xiq1
cache%wtq1 = wtq1

allocate(cache%xq(Nq, Ne))
do e = 1, Ne
    jac = (xe(e + 1) - xe(e))/2.0_dp
    if (e == 1 .and. zeta > -1.0_dp) then
        cache%xq(:, e) = (xiq1 + 1.0_dp)*jac + xe(e)
    else
        cache%xq(:, e) = (xiq + 1.0_dp)*jac + xe(e)
    end if
end do

! Legendre spectral integration matrices on [-1, 1] for elements 2..Ne.
allocate(P0(Nq, Nq + 1), T0(Nq, Nq), A0(Nq, Nq))
allocate(cache%IL(Nq, Nq), cache%IR(Nq, Nq))
call eval_jacobi_table(Nq, 0.0_dp, 0.0_dp, xiq, P0)
do k = 0, Nq - 1
    hk = 2.0_dp/real(2*k + 1, dp)
    T0(k + 1, :) = P0(:, k + 1)*wtq/hk
end do
A0(:, 1) = xiq + 1.0_dp
do k = 1, Nq - 1
    A0(:, k + 1) = (P0(:, k + 2) - P0(:, k))/real(2*k + 1, dp)
end do
cache%IL = matmul(A0, T0)
do q = 1, Nq
    cache%IR(q, :) = wtq - cache%IL(q, :)
end do

! Element 1 exact Gauss-Jacobi(0, zeta) Green's function operators.
allocate(cache%L1_m2(Nq, Nq), cache%R1_m1(Nq, Nq))
allocate(cache%tot1_m2(Nq), cache%tot1_m1(Nq))
jac0 = (xe(2) - xe(1))/2.0_dp
if (zeta > -1.0_dp) then
    allocate(P1(Nq, Nq), P1_ant(Nq, Nq + 1), T1(Nq, Nq), inv_w1(Nq))
    allocate(M1(Nq + 1, Nq), M2(Nq + 2, Nq + 1), M21(Nq + 2, Nq))
    allocate(I1(Nq, Nq + 2), R1(Nq, Nq + 1))
    allocate(M1_T1(Nq + 1, Nq), M21_T1(Nq + 2, Nq))
    call eval_jacobi_table(Nq - 1, 0.0_dp, zeta, xiq1, P1)
    call eval_jacobi_table(Nq, 1.0_dp, zeta + 1.0_dp, xiq1, P1_ant)
    inv_w1 = (1.0_dp + xiq1)**(-zeta)
    do k = 0, Nq - 1
        hk = (2.0_dp**(zeta + 1.0_dp))/(real(2*k, dp) + zeta + 1.0_dp)
        T1(k + 1, :) = P1(:, k + 1)*wtq1*inv_w1/hk
    end do
    call mult_1pt_jacobi_mat(Nq, zeta, M1)
    call mult_1pt_jacobi_mat(Nq + 1, zeta, M2)
    M21 = matmul(M2, M1)
    M1_T1 = matmul(M1, T1)
    M21_T1 = matmul(M21, T1)

    ! I1(q, k+1) = int_{-1}^{xiq1(q)} (1 + t)**zeta P_k^{(0,zeta)}(t) dt.
    c0 = (2.0_dp**(zeta + 1.0_dp))/(zeta + 1.0_dp)
    I1(:, 1) = ((1.0_dp + xiq1)**(zeta + 1.0_dp))/(zeta + 1.0_dp)
    do k = 1, Nq + 1
        I1(:, k + 1) = -(1.0_dp - xiq1)*((1.0_dp + xiq1)**(zeta + 1.0_dp)) &
            /real(2*k, dp)*P1_ant(:, k)
    end do
    ! R1(q, k+1) = int_{xiq1(q)}^{1} (1 + t)**zeta P_k^{(0,zeta)}(t) dt.
    R1(:, 1) = c0 - I1(:, 1)
    do k = 1, Nq
        R1(:, k + 1) = -I1(:, k + 1)
    end do

    ! s = r0 + jac0*(1 + t), (s - r0) = jac0*(1 + t), ds = jac0 dt.
    cache%L1_m2 = (jac0**3)*matmul(I1, M21_T1) &
        + (jac0**2*r0)*matmul(I1(:, 1:Nq + 1), M1_T1)
    cache%R1_m1 = (jac0**2)*matmul(R1, M1_T1) &
        + (jac0*r0)*matmul(R1(:, 1:Nq), T1)
    cache%tot1_m2 = (jac0**3*c0)*M21_T1(1, :) + (jac0**2*r0*c0)*M1_T1(1, :)
    cache%tot1_m1 = (jac0**2*c0)*M1_T1(1, :) + (jac0*r0*c0)*T1(1, :)
else
    do q = 1, Nq
        cache%L1_m2(q, :) = jac0*cache%IL(q, :)*(cache%xq(:, 1) - r0)*cache%xq(:, 1)
        cache%R1_m1(q, :) = jac0*cache%IR(q, :)*cache%xq(:, 1)
    end do
    cache%tot1_m2 = jac0*wtq*(cache%xq(:, 1) - r0)*cache%xq(:, 1)
    cache%tot1_m1 = jac0*wtq*cache%xq(:, 1)
end if
end subroutine

function hartree_potential_gj_cached(cache, f0) result(uq)
type(poisson_gj_cache_t), intent(in) :: cache
real(dp), intent(in) :: f0(:, :)
real(dp) :: uq(cache%Nq, cache%Ne)
real(dp) :: elem_Q(cache%Ne), elem_M(cache%Ne)
real(dp) :: Q_loc(cache%Nq), M_loc(cache%Nq), f1(cache%Nq)
real(dp) :: Q_before, M_after, jac, r0
integer :: e

r0 = cache%xe(1)
f1 = f0(:, 1)
elem_Q(1) = repro_sum(cache%tot1_m2*f1)
elem_M(1) = repro_sum(cache%tot1_m1*f1)
do e = 2, cache%Ne
    jac = (cache%xe(e + 1) - cache%xe(e))/2.0_dp
    elem_Q(e) = jac*repro_sum(cache%wtq*(cache%xq(:, e) - r0)*cache%xq(:, e)*f0(:, e))
    elem_M(e) = jac*repro_sum(cache%wtq*cache%xq(:, e)*f0(:, e))
end do

! Element 1.
if (cache%Ne > 1) then
    M_after = repro_sum(elem_M(2:cache%Ne))
else
    M_after = 0.0_dp
end if
Q_loc = matmul(cache%L1_m2, f1)
M_loc = matmul(cache%R1_m1, f1)
uq(:, 1) = (Q_loc + (cache%xq(:, 1) - r0)*(M_loc + M_after))/cache%xq(:, 1)

! Elements 2..Ne.
Q_before = elem_Q(1)
do e = 2, cache%Ne
    jac = (cache%xe(e + 1) - cache%xe(e))/2.0_dp
    if (e < cache%Ne) then
        M_after = repro_sum(elem_M(e + 1:cache%Ne))
    else
        M_after = 0.0_dp
    end if
    Q_loc = jac*matmul(cache%IL, (cache%xq(:, e) - r0)*cache%xq(:, e)*f0(:, e))
    M_loc = jac*matmul(cache%IR, cache%xq(:, e)*f0(:, e))
    uq(:, e) = (Q_before + Q_loc + (cache%xq(:, e) - r0)*(M_loc + M_after)) &
        /cache%xq(:, e)
    Q_before = Q_before + elem_Q(e)
end do
end function

subroutine assemble_poisson_A_band(xin, xe, ib, xiq, wtq, dphihq, AB_p)
! Lower symmetric band of the radial Poisson matrix.
! AB(1 + i - j, j) = A(i, j) for j <= i <= min(Nb, j + p).
real(dp), intent(in) :: xin(:)
real(dp), intent(in) :: xe(:)
integer, intent(in) :: ib(:, :)
real(dp), intent(in) :: xiq(:), wtq(:)
real(dp), intent(in) :: dphihq(:, :)
real(dp), intent(out) :: AB_p(:, :)
integer :: Ne, Nb, p, p1, Nq, e, al, be, i, j
real(dp) :: xa, xb, jac
real(dp), allocatable :: x(:), m(:), Bscal(:, :), Ke(:, :)

Ne = size(ib, 2)
Nb = maxval(ib)
p = size(xin) - 1
p1 = p + 1
Nq = size(xiq)
if (size(xin) /= size(ib, 1)) &
    error stop "Error: inconsistent parent node and connectivity dimensions."
if (size(AB_p, 1) < p + 1) &
    error stop "assemble_poisson_A_band: band leading dimension"
if (size(AB_p, 2) /= Nb) &
    error stop "assemble_poisson_A_band: Nb mismatch"
AB_p = 0
allocate(x(Nq), m(Nq), Bscal(Nq, p1), Ke(p1, p1))
do e = 1, Ne
    xa = xe(e)
    xb = xe(e + 1)
    jac = (xb - xa)/2
    x = (xiq + 1)/2*(xb - xa) + xa
    m = wtq*x**2/jac
    do al = 1, p1
        Bscal(:, al) = m*dphihq(:, al)
    end do
    call dgemm('T', 'N', p1, p1, Nq, 1.0_dp, dphihq, Nq, Bscal, Nq, &
        0.0_dp, Ke, p1)
    do be = 1, p1
        j = ib(be, e)
        if (j == 0) cycle
        do al = 1, p1
            i = ib(al, e)
            if (i == 0) cycle
            if (i < j) cycle
            if (i - j + 1 > size(AB_p, 1)) &
                error stop "assemble_poisson_A_band: band index"
            AB_p(1 + i - j, j) = AB_p(1 + i - j, j) + Ke(al, be)
        end do
    end do
end do
end subroutine

function hartree_potential3_band(N, p, xe, xin, in, ib, xiq, wtq, xq, phihq, &
        AB_p, f) result(uq)
! Band form of hartree_potential3. AB_p is already factored by
! solve_spd_band_setup(AB_p, p).
real(dp), intent(in) :: N
integer, intent(in) :: p
real(dp), intent(in) :: xe(:), xin(:), xiq(:), wtq(:)
real(dp), intent(in) :: xq(:, :), phihq(:, :), AB_p(:, :), f(:, :)
integer, intent(in) :: in(:, :), ib(:, :)
real(dp) :: uq(size(xiq), size(xe)-1)
integer :: Ne, Nb, Nq, p1, e, al, i
real(dp) :: fullc((size(xe)-1)*p + 1)
real(dp), allocatable :: W_f(:, :), F_loc(:, :), bv(:), u(:)

Ne = size(xe) - 1
Nq = size(xiq)
p1 = p + 1
if (size(xin) /= p1 .or. size(ib, 1) /= p1) &
    error stop "hartree_potential3_band: p does not match xin or ib"
if (.not. (size(fullc) == maxval(in))) error stop "Wrong size for fullc"
Nb = maxval(ib)
allocate(W_f(Nq, Ne), F_loc(p1, Ne), bv(Nb), u(Nb))
do e = 1, Ne
    W_f(:, e) = (wtq*xq(:, e)**2*((xe(e + 1) - xe(e))/2.0_dp))*f(:, e)
end do
call dgemm('T', 'N', p1, Ne, Nq, 1.0_dp, phihq, Nq, W_f, Nq, 0.0_dp, &
    F_loc, p1)
bv = 0
do e = 1, Ne
    do al = 1, p1
        i = ib(al, e)
        if (i == 0) cycle
        bv(i) = bv(i) + F_loc(al, e)
    end do
end do
call solve_spd_band_solve(AB_p, p, bv, u)
call c2fullc2(in, ib, u, fullc)
call fe2quad_core(xe, xin, in, fullc, phihq, uq)
uq = uq + N/xe(Ne + 1)
end function

end module
