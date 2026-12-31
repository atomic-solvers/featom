program test_high_order_quadrature
! Nodes past the old 64-point table, plus a high-order Coulomb solve.
use types, only: dp
use quadrature, only: gauss_pts_wts, lobatto_pts_wts
use GaussJacobiQuad, only: gauss_jacobi_rule
use schroed_dirac_solver, only: total_energy
implicit none

integer, parameter :: orders(*) = [2, 3, 16, 64, 65, 96, 128, 256]
real(dp), parameter :: tol = 1.0e-13_dp
integer :: i, k, n, p, ne, nq, z, dofs, lmin, lmax, kappa
integer :: alpha_int, dirac_int, potential_type
real(dp) :: rmax, a, c, asympt, etot, err, etot_ref, h7, beta, acc, exact
real(dp), allocatable :: x(:), w(:), alpha_j(:), alpha(:), energies(:), xq(:,:), eigfn(:,:,:)

do i = 1, size(orders)
    n = orders(i)
    allocate(x(n), w(n))
    call gauss_pts_wts(n, x, w)
    call check_rule(n, x, w, .false.)
    call lobatto_pts_wts(n, x, w)
    call check_rule(n, x, w, .true.)
    deallocate(x, w)
end do

! Uranium |kappa|=1 Gauss-Jacobi weight (1+x)^beta.
! Exact for (1+x)^k, k = 0 .. 2*n-1:
! int_{-1}^{1} (1+x)^(beta+k) dx = 2^(beta+k+1)/(beta+k+1).
n = 32
c = 137.0359895_dp
beta = 2.0_dp*sqrt(1.0_dp - (92.0_dp/c)**2) - 2.0_dp
allocate(x(n), w(n))
call gauss_jacobi_rule(n, 0.0_dp, beta, x, w)
do k = 0, 2*n - 1
    acc = 0.0_dp
    do i = 1, n
        acc = acc + w(i)*(1.0_dp + x(i))**k
    end do
    exact = 2.0_dp**(beta + real(k, dp) + 1.0_dp) &
        /(beta + real(k, dp) + 1.0_dp)
    err = abs(acc - exact)/abs(exact)
    if (.not. (err < 1.0e-12_dp)) then
        write(*,*) "uranium jacobi k=", k, " rel=", err
        error stop "uranium jacobi weight"
    end if
end do
deallocate(x, w)

z = 92
rmax = 50.0_dp
a = 100.0_dp
ne = 7
nq = 80
p = 32
alpha_int = -1
dirac_int = 0
potential_type = 0
c = 137.0359895_dp
lmin = -7
lmax = 6
allocate(alpha(lmin:lmax), alpha_j(lmin:lmax))
alpha = 0.0_dp
alpha_j = -2.0_dp
do kappa = lmin, lmax
    if (kappa == 0) cycle
    asympt = sqrt(real(kappa, dp)**2 - real(z, dp)**2 / c**2)
    alpha(kappa) = asympt
    alpha_j(kappa) = 2.0_dp*asympt - 2.0_dp
end do
allocate(xq(nq, ne))
call total_energy(z, rmax, ne, a, p, nq, dofs, alpha_int, dirac_int, &
    c, potential_type, lmin, alpha_j, alpha, energies, eigfn, xq)
etot = sum(energies)
! Unweighted Schrodinger shells n=1..7: E = -(Z^2/2) * H_7 = -384054/35.
h7 = 0.0_dp
do n = 1, 7
    h7 = h7 + 1.0_dp/real(n, dp)
end do
etot_ref = -0.5_dp*real(z*z, dp)*h7
err = abs(etot - etot_ref)
write(*,*) "high-order Coulomb Etot ", etot, " error ", err, " DOFs ", dofs
if (.not. (err < 1.0e-9_dp)) error stop "Coulomb total energy error >= 1e-9"
if (dofs /= ne*p - 1) error stop "Coulomb DOFs"
if (size(xq, 1) /= nq .or. size(eigfn, 1) /= nq) error stop "Coulomb shape"
if (size(energies) /= 28) error stop "Coulomb energies"

contains

subroutine check_rule(n, x, w, is_lobatto)
integer, intent(in) :: n
real(dp), intent(in) :: x(n), w(n)
logical, intent(in) :: is_lobatto
integer :: k, m, mmax
real(dp) :: acc, exact
character(len=8) :: rule
if (is_lobatto) then
    rule = "lobatto"
    ! Exact through degree 2*n-3. Last even monomial inside that is x**(2*(n-2)).
    mmax = n - 2
    if (.not. (abs(x(1) + 1.0_dp) <= tol .and. abs(x(n) - 1.0_dp) <= tol)) then
        write(*,*) rule, " endpoints n=", n, x(1), x(n)
        error stop "lobatto endpoints"
    end if
else
    rule = "gauss"
    ! Exact through degree 2*n-1. Last even monomial inside that is x**(2*(n-1)).
    mmax = n - 1
    if (.not. (x(1) > -1.0_dp .and. x(n) < 1.0_dp)) then
        write(*,*) rule, " endpoints n=", n, x(1), x(n)
        error stop "gauss endpoints"
    end if
end if
do k = 1, n - 1
    if (.not. (x(k) < x(k + 1))) then
        write(*,*) rule, " order n=", n
        error stop "nodes not ascending"
    end if
end do
do k = 1, n
    if (.not. (abs(x(k) + x(n + 1 - k)) <= tol .and. abs(w(k) - w(n + 1 - k)) <= tol)) then
        write(*,*) rule, " symmetry n=", n, " k=", k
        error stop "node or weight symmetry"
    end if
    if (.not. (w(k) > 0.0_dp)) then
        write(*,*) rule, " weight n=", n, " k=", k
        error stop "non-positive weight"
    end if
end do
do m = 0, mmax
    acc = 0.0_dp
    do k = 1, n
        acc = acc + w(k)*x(k)**(2*m)
    end do
    exact = 2.0_dp/real(2*m + 1, dp)
    if (.not. (abs(acc - exact) < tol)) then
        write(*,*) rule, " monomial n=", n, " m=", m, abs(acc - exact)
        error stop "even monomial integral"
    end if
end do
end subroutine check_rule

end program test_high_order_quadrature
