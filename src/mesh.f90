!> @brief This module is used to generate meshes and derivatives
!> @details The supported meshes are currently:
!>   - Linearly spaced
!>   - Exponential meshes
!> The time step used for derivatives is a uniformly spaced series of integers from 1 to N+1.
module mesh

use types, only: dp

implicit none

private
public meshexp, meshexp_der, get_meshexp_pars, meshexp_der2, &
    linspace, meshgrid

contains

pure real(dp) function one_m_exp_neg(y) result(z)
    ! 1 - exp(-y) for y >= 0 without subtractive cancellation near y = 0.
    real(dp), intent(in) :: y
    if (y < 0.7_dp) then
        z = 2.0_dp * sinh(0.5_dp * y) * exp(-0.5_dp * y)
    else
        z = 1.0_dp - exp(-y)
    end if
end function

pure subroutine mesh_uniform(rmin, rmax, n, mesh)
    real(dp), intent(in) :: rmin, rmax
    integer, intent(in) :: n
    real(dp), intent(out) :: mesh(:)
    integer :: i
    real(dp) :: h
    h = (rmax - rmin) / real(n, dp)
    mesh(1) = rmin
    mesh(n + 1) = rmax
    do i = 2, n
        mesh(i) = rmin + h * real(i - 1, dp)
    end do
end subroutine

pure subroutine mesh_geom(rmin, rmax, a, n, mesh)
    real(dp), intent(in) :: rmin, rmax, a
    integer, intent(in) :: n
    real(dp), intent(out) :: mesh(:)
    integer :: i, k
    real(dp) :: beta, span, frac, denom
    beta = log(a) / real(n - 1, dp)
    span = rmax - rmin
    if (.not. (beta > 0.0_dp .or. beta < 0.0_dp)) then
        call mesh_uniform(rmin, rmax, n, mesh)
        return
    end if
    if (a > 1.0_dp) then
        denom = one_m_exp_neg(beta * real(n, dp))
        if (.not. (denom > 0.0_dp)) then
            call mesh_uniform(rmin, rmax, n, mesh)
            return
        end if
        mesh(1) = rmin
        mesh(n + 1) = rmax
        do i = 2, n
            k = i - 1
            frac = exp(beta * real(k - n, dp)) * one_m_exp_neg(beta * real(k, dp)) / denom
            mesh(i) = rmin + span * frac
        end do
    else
        beta = -beta
        denom = one_m_exp_neg(beta * real(n, dp))
        if (.not. (denom > 0.0_dp)) then
            call mesh_uniform(rmin, rmax, n, mesh)
            return
        end if
        mesh(1) = rmin
        mesh(n + 1) = rmax
        do i = 2, n
            k = i - 1
            frac = one_m_exp_neg(beta * real(k, dp)) / denom
            mesh(i) = rmin + span * frac
        end do
    end if
end subroutine


!> @brief This function generates an exponential mesh of N elements on @f$ [r_{\mathrm{min}}, r_{\mathrm{max}}] @f$
!> @param[in] rmin Inclusive endpoint
!> @param[in] rmax Inclusive endpoint
!> @param[in] a Ratio of the rightmost and leftmost elements in the mesh,
!>  controls the mesh spacing. Must satisfy @f$ a > 0 @f$. For @f$ a == 1 @f$ a uniform mesh is
!>  returned. For @f$ a > 1 @f$ this is the largest/smallest ratio.
!> @param[in] N The number of elements in the mesh.
!> @returns mesh The generated mesh as an array of N+1 points
!>
!> @details Every exponential mesh is fully determined by the set of parameters
!> `(rmin, rmax, a, N)`. Use the @ref get_meshexp_pars() subroutine to obtain them
!> from the given mesh.
!>
!> @b Example:
!>
!>     real(dp) :: r(11)
!>     r = meshexp(0._dp, 50._dp, 1e9_dp, 10)
function meshexp(rmin, rmax, a, N) result(mesh)
! The domain [rmin, rmax], the mesh will contain both endpoints.
real(dp), intent(in) :: rmin, rmax
! The ratio of the rightmost to leftmost element lengths in the mesh
real(dp), intent(in) :: a
! The number of elements in the mesh:
integer, intent(in) :: N
! The generated mesh:
real(dp) :: mesh(N+1)

if (.not. (a > 0.0_dp .and. a <= huge(1.0_dp))) error stop "meshexp: finite a > 0 required"
if (N < 1) error stop "meshexp: N >= 1 required"
if (N == 1) then
    mesh(1) = rmin
    mesh(2) = rmax
    return
end if
if (.not. (a > 1.0_dp .or. a < 1.0_dp)) then
    call mesh_uniform(rmin, rmax, N, mesh)
    return
end if
call mesh_geom(rmin, rmax, a, N, mesh)
end function

!> @brief Generates the first derivative dR/dt where R(t) is the mesh returned by @ref meshexp()
!> @param[in] rmin Inclusive endpoint
!> @param[in] rmax Inclusive endpoint
!> @param[in] a Ratio of the rightmost and leftmost elements in the mesh,
!>  controls the mesh spacing. Must satisfy @f$ a > 0 @f$. For @f$ a == 1 @f$ a uniform mesh is
!>  returned. For @f$ a > 1 @f$ this is the largest/smallest ratio.
!> @param[in] N The number of elements in the mesh.
!> @returns Rp(N+1) The first derivative w.r.t time for the mesh as an array of N+1 points
!>
!> @details The input parameters are the same as for @ref meshexp().
!> The variable "t" is defined by:
!> t = 1, 2, ..., N+1
!> So it describes a uniform mesh, with a step size 1, and the corresponding
!> physical points are given by the R(t) array.
function meshexp_der(rmin, rmax, a, N) result(Rp)
real(dp), intent(in) :: rmin
real(dp), intent(in) :: rmax
real(dp), intent(in) :: a
integer, intent(in) :: N
real(dp) :: Rp(N+1)

integer :: i, k
real(dp) :: beta, span, denom, scale
if (.not. (a > 0.0_dp .and. a <= huge(1.0_dp))) error stop "meshexp_der: finite a > 0 required"
if (N < 2) error stop "meshexp_der: N > 1 required"
span = rmax - rmin
if (.not. (a > 1.0_dp .or. a < 1.0_dp)) then
    Rp = span / real(N, dp)
    return
end if
beta = log(a) / real(N - 1, dp)
if (.not. (beta > 0.0_dp .or. beta < 0.0_dp)) then
    Rp = span / real(N, dp)
    return
end if
if (a > 1.0_dp) then
    denom = one_m_exp_neg(beta * real(N, dp))
    if (.not. (denom > 0.0_dp)) then
        Rp = span / real(N, dp)
        return
    end if
    scale = span * (beta / denom)
    do i = 1, N + 1
        k = i - 1
        Rp(i) = scale * exp(beta * real(k - N, dp))
    end do
else
    denom = one_m_exp_neg(-beta * real(N, dp))
    if (.not. (denom > 0.0_dp)) then
        Rp = span / real(N, dp)
        return
    end if
    scale = span * ((-beta) / denom)
    do i = 1, N + 1
        k = i - 1
        Rp(i) = scale * exp(beta * real(k, dp))
    end do
end if
end function

!> @brief Generates the second derivative d^2R/dt^2 where R(t) is the mesh returned by @ref meshexp()
!> @param[in] rmin Inclusive endpoint
!> @param[in] rmax Inclusive endpoint
!> @param[in] a Ratio of the rightmost and leftmost elements in the mesh,
!>  controls the mesh spacing. Must satisfy @f$ a > 0 @f$. For @f$ a == 1 @f$ a uniform mesh is
!>  returned. For @f$ a > 1 @f$ this is the largest/smallest ratio.
!> @param[in] N The number of elements in the mesh.
!> @returns Rpp(N+1) The second derivative w.r.t time for the mesh as an array of N+1 points
!>
!> @details The input parameters are the same as for @ref meshexp().
!> The variable "t" is defined by:
!> t = 1, 2, ..., N+1
!> So it describes a uniform mesh, with a step size 1, and the corresponding
!> physical points are given by the R(t) array.
function meshexp_der2(rmin, rmax, a, N) result(Rpp)
real(dp), intent(in) :: rmin
real(dp), intent(in) :: rmax
real(dp), intent(in) :: a
integer, intent(in) :: N
real(dp) :: Rpp(N+1)

integer :: i, k
real(dp) :: beta, span, denom, scale
if (.not. (a > 0.0_dp .and. a <= huge(1.0_dp))) error stop "meshexp_der2: finite a > 0 required"
if (N < 2) error stop "meshexp_der2: N > 1 required"
span = rmax - rmin
if (.not. (a > 1.0_dp .or. a < 1.0_dp)) then
    Rpp = 0.0_dp
    return
end if
beta = log(a) / real(N - 1, dp)
if (.not. (beta > 0.0_dp .or. beta < 0.0_dp)) then
    Rpp = 0.0_dp
    return
end if
if (a > 1.0_dp) then
    denom = one_m_exp_neg(beta * real(N, dp))
    if (.not. (denom > 0.0_dp)) then
        Rpp = 0.0_dp
        return
    end if
    scale = span * (beta / denom) * beta
    do i = 1, N + 1
        k = i - 1
        Rpp(i) = scale * exp(beta * real(k - N, dp))
    end do
else
    denom = one_m_exp_neg(-beta * real(N, dp))
    if (.not. (denom > 0.0_dp)) then
        Rpp = 0.0_dp
        return
    end if
    scale = -span * ((-beta) / denom) * (-beta)
    do i = 1, N + 1
        k = i - 1
        Rpp(i) = scale * exp(beta * real(k, dp))
    end do
end if
end function

!> @brief Given any exponential mesh R, it determines the parameters
!> @param[in] R The input mesh array
!> @param[out] rmin Inclusive endpoint
!> @param[out] rmax Inclusive endpoint
!> @param[out] a Ratio of the rightmost and leftmost elements in the mesh,
!>  controls the mesh spacing. Must satisfy @f$ a > 0 @f$. For @f$ a == 1 @f$ a uniform mesh is
!>  returned. For @f$ a > 1 @f$ this is the largest/smallest ratio.
!> @param[out] N The number of elements in the mesh.
!>
!> @details This only looks at the number of elements, the leftmost and the rightmost
!>  elements (so the middle elements are not checked/taken into account).
subroutine get_meshexp_pars(R, rmin, rmax, a, N)
real(dp), intent(in) :: R(:)
real(dp), intent(out) :: rmin, rmax, a
integer, intent(out) :: N
if (size(R) < 2) error stop "get_meshexp_pars: size(R) >= 2 required"
if (.not. (R(2) > R(1) .or. R(2) < R(1))) &
    error stop "get_meshexp_pars: R(2) == R(1)"
rmin = R(1)
rmax = R(size(R))
a = (R(size(R)) - R(size(R) - 1)) / (R(2) - R(1))
N = size(R) - 1
end subroutine

!> @brief A helper function to generate a linearly spaced mesh
!> @param[in] a Inclusive endpoint
!> @param[in] b Inclusive endpoint
!> @param[in] n The number of points in the mesh.
!> @returns s(n) The generated mesh as an array of n points
!> @see meshexp()
!>
!> @details This calls @ref meshexp()
function linspace(a, b, n) result(s)
real(dp), intent(in) :: a, b
integer, intent(in) :: n
real(dp) :: s(n)
if (n < 1) error stop "linspace: n >= 1 required"
if (n == 1) then
    s(1) = a
    return
end if
s = meshexp(a, b, 1.0_dp, n - 1)
end function

!> @brief A helper subroutine to generate a two dimensional mesh
!> @param[in] x Mesh along dimension 1
!> @param[in] y Mesh along dimension 2
!> @param[out] x2 Mesh elements replicated y times along dimension 1
!> @param[out] y2 Mesh elements replicated x times along dimension 2
subroutine meshgrid(x, y, x2, y2)
real(dp), intent(in) :: x(:), y(:)
real(dp), intent(out) :: x2(:, :), y2(:, :)
x2 = spread(x, 1, size(y))
y2 = spread(y, 2, size(x))
end subroutine

end module
