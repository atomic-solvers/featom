module fe
use types, only: dp
use feutils, only: phih_array, dphih_array
use rgsafemath, only: repro_sum
use rgsafemath_ffi, only: rgsafemath_gemm_dot2
use iso_c_binding, only: c_size_t, c_int32_t
use lapack, only: dgemm
implicit none
private
public assemble_radial_SH, &
    assemble_radial_S, assemble_radial_H, &
    assemble_radial_H_setup, assemble_radial_H_complete, &
    assemble_radial_dirac_setup, assemble_radial_dirac_H_update

contains

subroutine assemble_radial_SH(V, l, xin, xe, ib, xiq, wtq, alpha, S, H)
real(dp), intent(in) :: V(:,:) ! V(:,e) potential at quadrature grid for
                               ! element `e`
integer, intent(in) :: l
real(dp), intent(in) :: xin(:)       ! parent basis nodes
real(dp), intent(in) :: xe(:)        ! element coordinates
integer, intent(in) :: ib(:, :)       ! basis connectivity: ib(i,j) = index of
   ! basis function associated with local basis function i of element j. 0 = no
   ! associated basis fn.
real(dp), intent(in) :: xiq(:)       ! quadrature points
real(dp), intent(in) :: wtq(:)       ! quadrature weights
real(dp), intent(in) :: alpha
real(dp), intent(out) :: S(:,:), H(:,:)
integer Ne, Nb, p, e, i, j, al, be
real(dp) xa, xb, jac
real(dp), dimension(size(xiq), size(xin)) :: phihq, dphihq
real(dp), dimension(size(xiq)) :: hq, x, Bi, Bj, Bip, Bjp, m

Ne = size(xe)-1
Nb = maxval(ib)
p = size(xin)-1
! tabulate parent basis and derivatives at quadrature points
do al = 1, p+1
    call phih_array(xin, al, xiq, phihq(:, al))
    call dphih_array(xin, al, xiq, dphihq(:, al))
end do
S = 0
H = 0
do e = 1, Ne
    xa = xe(e)
    xb = xe(e+1)
    jac = (xb-xa)/2  ! affine mapping
    x = (xiq+1)/2*(xb-xa)+xa
    m = x**(2*alpha) * jac*wtq
    do be = 1, p+1
        j = ib(be, e)
        if (j==0) cycle              ! omit boundary basis fns for Dirichlet BCs
        do al = 1, p+1
            i = ib(al, e)
            if (i==0) cycle          ! omit boundary basis fns for Dirichlet BCs
            if (j>i) cycle           ! compute only lower triangles

            Bi = phihq(:,al)
            Bj = phihq(:,be)
            Bip = dphihq(:,al)/jac
            Bjp = dphihq(:,be)/jac

            hq = Bi * Bj
            S(i,j) = S(i,j) + sum(hq*m)
            hq = 0.5_dp * Bip*Bjp &
                + Bi * (l*(l+1) - alpha*(alpha-1))/(2*x**2) * Bj &
                + Bi * V(:,e) * Bj
            H(i,j) = H(i,j) + sum(hq*m)
        end do
    end do
end do
! fill in upper triangles
do j = 1, Nb
    do i = 1, j-1
        S(i,j) = S(j,i)
        H(i,j) = H(j,i)
    end do
end do
end subroutine

subroutine assemble_radial_H_setup(Lmin, Lmax, xin, xe, ib, xiq, wtq, phihq, dphihq, H)
integer, intent(in) :: Lmax, Lmin
real(dp), intent(in) :: xin(:)       ! parent basis nodes
real(dp), intent(in) :: xe(:)        ! element coordinates
integer, intent(in) :: ib(:, :)       ! basis connectivity: ib(i,j) = index of
   ! basis function associated with local basis function i of element j. 0 = no
   ! associated basis fn.
real(dp), intent(in) :: xiq(:)       ! quadrature points
real(dp), intent(in) :: wtq(:)       ! quadrature weights
real(dp), intent(in) :: phihq(:,:)   ! parent basis at quadrature points
real(dp), intent(in) :: dphihq(:,:)  ! parent basis derivative at quadrature points
real(dp), intent(out) :: H(maxval(ib),maxval(ib),Lmin:Lmax)
integer Ne, Nb, p, e, i, j, al, be, l
real(dp) xa, xb, jac, h0
real(dp), dimension(size(xiq)) :: x, Bi, Bj, Bip, Bjp, m, m2

Ne = size(xe)-1
Nb = maxval(ib)
p = size(xin)-1
H = 0
do e = 1, Ne
    xa = xe(e)
    xb = xe(e+1)
    jac = (xb-xa)/2  ! affine mapping
    x = (xiq+1)/2*(xb-xa)+xa
    m  = jac*wtq * 0.5_dp / x**2
    m2 = jac*wtq * 0.5_dp / jac**2
    do be = 1, p+1
        j = ib(be, e)
        if (j==0) cycle              ! omit boundary basis fns for Dirichlet BCs
        do al = 1, p+1
            i = ib(al, e)
            if (i==0) cycle          ! omit boundary basis fns for Dirichlet BCs
            if (j>i) cycle           ! compute only lower triangles

            Bi = phihq(:,al)
            Bj = phihq(:,be)
            Bip = dphihq(:,al)
            Bjp = dphihq(:,be)

            h0 = sum(m2*Bip*Bjp)
            do l = Lmin, Lmax
                H(i, j, l) = H(i, j, l) + l*(l+1)*sum(Bi*Bj*m) + h0
            end do
        end do
    end do
end do

end subroutine

subroutine assemble_radial_H_complete(V, xin, xe, ib, xiq, wtq, phihq, H0, H)
real(dp), intent(in) :: V(:,:) ! V(:,e) potential at quadrature grid for
                               ! element `e`
real(dp), intent(in) :: xin(:)       ! parent basis nodes
real(dp), intent(in) :: xe(:)        ! element coordinates
integer, intent(in) :: ib(:, :)       ! basis connectivity: ib(i,j) = index of
   ! basis function associated with local basis function i of element j. 0 = no
   ! associated basis fn.
real(dp), intent(in) :: xiq(:)       ! quadrature points
real(dp), intent(in) :: wtq(:)       ! quadrature weights
real(dp), intent(in) :: phihq(:,:)   ! parent basis at quadrature points
real(dp), intent(in) :: H0(:,:)
real(dp), intent(out) :: H(maxval(ib),maxval(ib))
integer :: Ne, Nb, p, p1, Nq, e, i, j, al, be
real(dp) :: jac
real(dp), allocatable :: m(:), B_scaled(:,:), Ke(:,:)

Ne = size(xe)-1
Nb = maxval(ib)
p = size(xin)-1
p1 = p + 1
Nq = size(xiq)
H = 0
allocate(m(Nq), B_scaled(Nq, p1), Ke(p1, p1))
do e = 1, Ne
    jac = (xe(e+1) - xe(e))/2
    m = jac*wtq*V(:, e)
    do al = 1, p1
        B_scaled(:, al) = m*phihq(:, al)
    end do
    ! Ke = Phi^T * diag(m) * Phi, lower triangle scattered below.
    call dgemm('T', 'N', p1, p1, Nq, 1.0_dp, phihq, Nq, B_scaled, Nq, &
        0.0_dp, Ke, p1)
    do be = 1, p1
        j = ib(be, e)
        if (j == 0) cycle
        do al = 1, p1
            i = ib(al, e)
            if (i == 0) cycle
            if (i < j) cycle
            H(i, j) = H(i, j) + Ke(al, be)
        end do
    end do
end do

do i = 1, Nb
    do j = 1, i
        H(i, j) = H(i, j) + H0(i, j)
    end do
end do

end subroutine


subroutine assemble_radial_H(V, l, xin, xe, ib, xiq, wtq, phihq, dphihq, H)
real(dp), intent(in) :: V(:,:) ! V(:,e) potential at quadrature grid for
                               ! element `e`
integer, intent(in) :: l
real(dp), intent(in) :: xin(:)       ! parent basis nodes
real(dp), intent(in) :: xe(:)        ! element coordinates
integer, intent(in) :: ib(:, :)       ! basis connectivity: ib(i,j) = index of
   ! basis function associated with local basis function i of element j. 0 = no
   ! associated basis fn.
real(dp), intent(in) :: xiq(:)       ! quadrature points
real(dp), intent(in) :: wtq(:)       ! quadrature weights
real(dp), intent(in) :: phihq(:,:)   ! parent basis at quadrature points
real(dp), intent(in) :: dphihq(:,:)  ! parent basis derivative at quadrature points
real(dp), intent(out) :: H(:,:)
integer Ne, Nb, p, e, i, j, al, be
real(dp) xa, xb, jac
real(dp), dimension(size(xiq)) :: hq, x, Bi, Bj, Bip, Bjp, m

Ne = size(xe)-1
Nb = maxval(ib)
p = size(xin)-1
H = 0
do e = 1, Ne
    xa = xe(e)
    xb = xe(e+1)
    jac = (xb-xa)/2  ! affine mapping
    x = (xiq+1)/2*(xb-xa)+xa
    m = jac*wtq
    do be = 1, p+1
        j = ib(be, e)
        if (j==0) cycle              ! omit boundary basis fns for Dirichlet BCs
        do al = 1, p+1
            i = ib(al, e)
            if (i==0) cycle          ! omit boundary basis fns for Dirichlet BCs
            if (j>i) cycle           ! compute only lower triangles

            Bi = phihq(:,al)
            Bj = phihq(:,be)
            Bip = dphihq(:,al)/jac
            Bjp = dphihq(:,be)/jac
            hq = 0.5_dp * Bip*Bjp &
                + Bi * (l*(l+1))/(2*x**2) * Bj &
                + Bi * V(:,e) * Bj
            H(i,j) = H(i,j) + sum(hq*m)
        end do
    end do
end do
end subroutine

subroutine assemble_radial_S(xin, xe, ib, wtq, S)
real(dp), intent(in) :: xin(:)       ! parent basis nodes
real(dp), intent(in) :: xe(:)        ! element coordinates
integer, intent(in) :: ib(:, :)       ! basis connectivity: ib(i,j) = index of
   ! basis function associated with local basis function i of element j. 0 = no
   ! associated basis fn.
real(dp), intent(in) :: wtq(:)       ! quadrature weights
real(dp), intent(out) :: S(:)
integer Ne, p, e, j, be
real(dp) xa, xb, jac

Ne = size(xe)-1
p = size(xin)-1
S = 0
do e = 1, Ne
    xa = xe(e)
    xb = xe(e+1)
    jac = (xb-xa)/2  ! affine mapping
    do be = 1, p+1
        j = ib(be, e)
        if (j==0) cycle              ! omit boundary basis fns for Dirichlet BCs
        S(j) = S(j) + jac*wtq(be)
    end do
end do
end subroutine

subroutine assemble_radial_dirac_setup(kappa, xin, xe, ib, xiq, wtq, xiq1, &
        wtq1, phihq, dphihq, phihq1, dphihq1, alpha, alpha_j, c, S11, &
        H0_11, H0_22)
! Invariant blocks of the shifted radial Dirac operator.
! S11 is the overlap. H0_11 and H0_22 are kinetic plus centrifugal, with
! no c**4 * S term. SCF updates add V*(V +- 2*c**2).
integer, intent(in) :: kappa
real(dp), intent(in) :: xin(:)
real(dp), intent(in) :: xe(:)
integer, intent(in) :: ib(:, :)
real(dp), intent(in) :: xiq(:), wtq(:), xiq1(:), wtq1(:)
real(dp), intent(in) :: phihq(:, :), dphihq(:, :)
real(dp), intent(in) :: phihq1(:, :), dphihq1(:, :)
real(dp), intent(in) :: alpha, alpha_j, c
real(dp), intent(out) :: S11(:, :), H0_11(:, :), H0_22(:, :)
integer :: Ne, Nb, p, p1, Nq, e, i, j, al, be
real(dp) :: xa, xb, jac, c2, cent11, cent22
real(dp), allocatable :: x(:), m(:), Phi(:, :), dPhi_jac(:, :), term(:)

Ne = size(xe) - 1
Nb = maxval(ib)
p = size(xin) - 1
p1 = p + 1
Nq = size(xiq)
c2 = c*c
cent11 = c2*(kappa*(kappa + 1) - alpha*(alpha - 1))
cent22 = c2*(kappa*(kappa - 1) - alpha*(alpha - 1))
S11 = 0
H0_11 = 0
H0_22 = 0
allocate(x(Nq), m(Nq), Phi(Nq, p1), dPhi_jac(Nq, p1), term(Nq))
do e = 1, Ne
    xa = xe(e)
    xb = xe(e + 1)
    jac = (xb - xa)/2
    if (e == 1 .and. alpha_j > -1) then
        ! wtq1 embeds (1+xi)**alpha_j = (x/jac)**alpha_j only when xe(1) == 0.
        if (abs(xe(1)) > 0.0_dp) &
            error stop "Dirac Gauss-Jacobi assembly requires xe(1) == 0"
        x = (xiq1 + 1)/2*(xb - xa) + xa
        m = x**(2*alpha - alpha_j)*jac**(alpha_j)*jac*wtq1
        Phi = phihq1
        dPhi_jac = dphihq1/jac
    else
        x = (xiq + 1)/2*(xb - xa) + xa
        m = x**(2*alpha - alpha_j)*x**(alpha_j)*jac*wtq
        Phi = phihq
        dPhi_jac = dphihq/jac
    end if
    do be = 1, p1
        j = ib(be, e)
        if (j == 0) cycle
        do al = 1, p1
            i = ib(al, e)
            if (i == 0) cycle
            if (j > i) cycle
            term = m*Phi(:, al)*Phi(:, be)
            S11(i, j) = S11(i, j) + repro_sum(term)
            term = m*(c2*dPhi_jac(:, al)*dPhi_jac(:, be) &
                + cent11/(x**2)*Phi(:, al)*Phi(:, be))
            H0_11(i, j) = H0_11(i, j) + repro_sum(term)
            term = m*(c2*dPhi_jac(:, al)*dPhi_jac(:, be) &
                + cent22/(x**2)*Phi(:, al)*Phi(:, be))
            H0_22(i, j) = H0_22(i, j) + repro_sum(term)
        end do
    end do
end do
do j = 1, Nb
    do i = 1, j - 1
        S11(i, j) = S11(j, i)
        H0_11(i, j) = H0_11(j, i)
        H0_22(i, j) = H0_22(j, i)
    end do
end do
end subroutine

subroutine assemble_radial_dirac_H_update(V, kappa, xin, xe, ib, xiq, wtq, &
        xiq1, wtq1, phihq, dphihq, phihq1, dphihq1, alpha, alpha_j, c, &
        H0_11, H0_22, H)
! Full shifted Dirac matrix. Diagonal blocks start from H0 and gain
! V*(V +- 2*c**2). The off-diagonal satisfies A12 = A21^T to the last bit.
real(dp), intent(in) :: V(:, :)
integer, intent(in) :: kappa
real(dp), intent(in) :: xin(:)
real(dp), intent(in) :: xe(:)
integer, intent(in) :: ib(:, :)
real(dp), intent(in) :: xiq(:), wtq(:), xiq1(:), wtq1(:)
real(dp), intent(in) :: phihq(:, :), dphihq(:, :)
real(dp), intent(in) :: phihq1(:, :), dphihq1(:, :)
real(dp), intent(in) :: alpha, alpha_j, c
real(dp), intent(in) :: H0_11(:, :), H0_22(:, :)
real(dp), intent(out) :: H(:, :)
integer :: Ne, Nb, p, p1, Nq, e, i, j, al, be
real(dp) :: xa, xb, jac, ke21
real(dp), allocatable :: Phi(:, :), dPhi_jac(:, :), Bscal(:, :)
real(dp), allocatable :: Ke11(:, :), Ke22(:, :), M1(:, :), M2(:, :)
real(dp), allocatable :: x(:), m(:), Vq(:), w11(:), w22(:), wc(:), wk(:)
real(dp), allocatable :: Ac(:, :), bt(:, :), ctmp(:, :)

Ne = size(xe) - 1
Nb = maxval(ib)
p = size(xin) - 1
p1 = p + 1
Nq = size(xiq)
allocate(Phi(Nq, p1), dPhi_jac(Nq, p1), Bscal(Nq, p1))
allocate(Ke11(p1, p1), Ke22(p1, p1), M1(p1, p1), M2(p1, p1))
allocate(x(Nq), m(Nq), Vq(Nq), w11(Nq), w22(Nq), wc(Nq), wk(Nq))
allocate(Ac(Nq, p1), bt(p1, Nq), ctmp(p1, p1))
H = 0
H(1:Nb, 1:Nb) = H0_11
H(Nb + 1:2*Nb, Nb + 1:2*Nb) = H0_22
do e = 1, Ne
    xa = xe(e)
    xb = xe(e + 1)
    jac = (xb - xa)/2
    if (e == 1 .and. alpha_j > -1) then
        ! wtq1 embeds (1+xi)**alpha_j = (x/jac)**alpha_j only when xe(1) == 0.
        if (abs(xe(1)) > 0.0_dp) &
            error stop "Dirac Gauss-Jacobi assembly requires xe(1) == 0"
        x = (xiq1 + 1)/2*(xb - xa) + xa
        m = x**(2*alpha - alpha_j)*jac**(alpha_j)*jac*wtq1
        Phi = phihq1
        dPhi_jac = dphihq1/jac
    else
        x = (xiq + 1)/2*(xb - xa) + xa
        m = x**(2*alpha - alpha_j)*x**(alpha_j)*jac*wtq
        Phi = phihq
        dPhi_jac = dphihq/jac
    end if
    Vq = V(:, e)
    w11 = m*Vq*(Vq + 2.0_dp*c**2)
    w22 = m*Vq*(Vq - 2.0_dp*c**2)
    wc = m*c*Vq
    wk = wc*(2.0_dp*real(kappa, dp)/x)
    do al = 1, p1
        Bscal(:, al) = w11*Phi(:, al)
    end do
    call matmul_dot2_tn(Phi, Bscal, Ke11)
    do al = 1, p1
        Bscal(:, al) = w22*Phi(:, al)
    end do
    call matmul_dot2_tn(Phi, Bscal, Ke22)
    do al = 1, p1
        Bscal(:, al) = wc*dPhi_jac(:, al)
    end do
    call matmul_dot2_tn(Phi, Bscal, M1)
    do al = 1, p1
        Bscal(:, al) = wk*Phi(:, al)
    end do
    call matmul_dot2_tn(Phi, Bscal, M2)
    do be = 1, p1
        j = ib(be, e)
        if (j == 0) cycle
        do al = 1, p1
            i = ib(al, e)
            if (i == 0) cycle
            if (i >= j) then
                H(i, j) = H(i, j) + Ke11(al, be)
                H(i + Nb, j + Nb) = H(i + Nb, j + Nb) + Ke22(al, be)
            end if
            ! A21(al,be) = sum wc*(Bi*Bjp - Bip*Bj) + wk*Bi*Bj
            ke21 = M1(al, be) - M1(be, al) + M2(al, be)
            H(i + Nb, j) = H(i + Nb, j) + ke21
            H(j, i + Nb) = H(j, i + Nb) + ke21
        end do
    end do
end do
do j = 1, Nb
    do i = 1, j - 1
        H(i, j) = H(j, i)
        H(i + Nb, j + Nb) = H(j + Nb, i + Nb)
    end do
end do

contains

    subroutine matmul_dot2_tn(A, B, C)
        ! C = A^T * B. A and B are Fortran (Nq, p1). gemm_dot2 is row-major,
        ! and the column-major product buffer satisfies C = transpose(ctmp).
        implicit none
        real(dp), intent(in) :: A(:, :), B(:, :)
        real(dp), intent(out) :: C(:, :)
        integer :: nqb, p1b, col
        integer(c_int32_t) :: rc
        nqb = size(A, 1)
        p1b = size(A, 2)
        Ac(1:nqb, 1:p1b) = A
        do col = 1, p1b
            bt(col, 1:nqb) = B(1:nqb, col)
        end do
        rc = rgsafemath_gemm_dot2(Ac, bt, int(p1b, c_size_t), &
            int(nqb, c_size_t), int(p1b, c_size_t), ctmp)
        if (rc /= 0_c_int32_t) error stop "rgsafemath_gemm_dot2 failed"
        C(1:p1b, 1:p1b) = transpose(ctmp(1:p1b, 1:p1b))
    end subroutine matmul_dot2_tn

end subroutine


end module
