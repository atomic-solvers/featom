module fe
use types, only: dp
use feutils, only: phih_array, dphih_array
use lapack, only: dgemm
use rgsafemath, only: dot2
implicit none
private
public assemble_radial_SH, &
    assemble_radial_S, assemble_radial_H, &
    assemble_radial_H_setup, assemble_radial_H_complete, &
    assemble_radial_H_setup_band, assemble_radial_H_V_band, &
    assemble_radial_dirac_setup, assemble_radial_dirac_H_update, &
    dirac_geom_t, dirac_geom_setup, &
    assemble_radial_dirac_setup_cached, assemble_radial_dirac_H_pair_cached

type :: dirac_geom_t
    integer :: Ne
    integer :: Nq
    integer :: p1
    logical :: use_gj1
    real(dp) :: alpha
    real(dp) :: alpha_j
    real(dp), allocatable :: x(:, :)
    real(dp), allocatable :: inv_x(:, :)
    real(dp), allocatable :: m(:, :)
    real(dp), allocatable :: Phi(:, :)
    real(dp), allocatable :: Phi1(:, :)
    real(dp), allocatable :: dPhi_jac(:, :, :)
end type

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
! H0_11 = K_kin + cent11*K_cent and H0_22 = K_kin + cent22*K_cent.
integer, intent(in) :: kappa
real(dp), intent(in) :: xin(:)
real(dp), intent(in) :: xe(:)
integer, intent(in) :: ib(:, :)
real(dp), intent(in) :: xiq(:), wtq(:), xiq1(:), wtq1(:)
real(dp), intent(in) :: phihq(:, :), dphihq(:, :)
real(dp), intent(in) :: phihq1(:, :), dphihq1(:, :)
real(dp), intent(in) :: alpha, alpha_j, c
real(dp), intent(out) :: S11(:, :), H0_11(:, :), H0_22(:, :)
integer :: Ne, Nb, p, p1, Nq, e, i, j
real(dp) :: xa, xb, jac, c2, cent11, cent22
real(dp), allocatable :: x(:), m(:), dPhi_jac(:, :)
real(dp), allocatable :: Bscal(:, :), Ke_s(:, :), Ke_kin(:, :), Ke_cent(:, :)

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
allocate(x(Nq), m(Nq), dPhi_jac(Nq, p1))
allocate(Bscal(Nq, p1), Ke_s(p1, p1), Ke_kin(p1, p1), Ke_cent(p1, p1))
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
        dPhi_jac = dphihq1/jac
        call dirac_blocks(phihq1)
    else
        x = (xiq + 1)/2*(xb - xa) + xa
        ! x**(2*alpha - alpha_j)*x**(alpha_j) = x**(2*alpha).
        m = x**(2*alpha)*jac*wtq
        dPhi_jac = dphihq/jac
        call dirac_blocks(phihq)
    end if
end do
do j = 1, Nb
    do i = 1, j - 1
        S11(i, j) = S11(j, i)
        H0_11(i, j) = H0_11(j, i)
        H0_22(i, j) = H0_22(j, i)
    end do
end do

contains

    subroutine dirac_blocks(Phi)
        ! S = Phi^T diag(m) Phi, K_kin = dPhi^T diag(m*c2) dPhi,
        ! K_cent = Phi^T diag(m/x^2) Phi.
        implicit none
        real(dp), intent(in), contiguous :: Phi(:, :)
        integer :: al, be, ii, jj
        do al = 1, p1
            Bscal(:, al) = m*Phi(:, al)
        end do
        call dgemm('T', 'N', p1, p1, Nq, 1.0_dp, Phi, Nq, Bscal, Nq, &
            0.0_dp, Ke_s, p1)
        do al = 1, p1
            Bscal(:, al) = (m*c2)*dPhi_jac(:, al)
        end do
        ! Compensated product: rounding in the kinetic block shifts the Dirac
        ! 1s level by ~1e-9 Ha across BLAS kernels if computed with plain dgemm.
        do be = 1, p1
            do al = be, p1
                Ke_kin(al, be) = dot2(dPhi_jac(:, al), Bscal(:, be))
                Ke_kin(be, al) = Ke_kin(al, be)
            end do
        end do
        do al = 1, p1
            Bscal(:, al) = (m/(x*x))*Phi(:, al)
        end do
        call dgemm('T', 'N', p1, p1, Nq, 1.0_dp, Phi, Nq, Bscal, Nq, &
            0.0_dp, Ke_cent, p1)
        do be = 1, p1
            jj = ib(be, e)
            if (jj == 0) cycle
            do al = 1, p1
                ii = ib(al, e)
                if (ii == 0) cycle
                if (ii < jj) cycle
                S11(ii, jj) = S11(ii, jj) + Ke_s(al, be)
                H0_11(ii, jj) = H0_11(ii, jj) + Ke_kin(al, be) &
                    + cent11*Ke_cent(al, be)
                H0_22(ii, jj) = H0_22(ii, jj) + Ke_kin(al, be) &
                    + cent22*Ke_cent(al, be)
            end do
        end do
    end subroutine dirac_blocks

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
integer :: Ne, Nb, p, p1, Nq, e, i, j
real(dp) :: xa, xb, jac
real(dp), allocatable :: dPhi_jac(:, :), Bscal(:, :)
real(dp), allocatable :: Ke11(:, :), Ke22(:, :), M1(:, :), M2(:, :)
real(dp), allocatable :: x(:), m(:), Vq(:), w11(:), w22(:), wc(:), wk(:)

Ne = size(xe) - 1
Nb = maxval(ib)
p = size(xin) - 1
p1 = p + 1
Nq = size(xiq)
allocate(dPhi_jac(Nq, p1), Bscal(Nq, p1))
allocate(Ke11(p1, p1), Ke22(p1, p1), M1(p1, p1), M2(p1, p1))
allocate(x(Nq), m(Nq), Vq(Nq), w11(Nq), w22(Nq), wc(Nq), wk(Nq))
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
        dPhi_jac = dphihq1/jac
        call dirac_update_element(phihq1)
    else
        x = (xiq + 1)/2*(xb - xa) + xa
        m = x**(2*alpha)*jac*wtq
        dPhi_jac = dphihq/jac
        call dirac_update_element(phihq)
    end if
end do
do j = 1, Nb
    do i = 1, j - 1
        H(i, j) = H(j, i)
        H(i + Nb, j + Nb) = H(j + Nb, i + Nb)
    end do
end do

contains

    subroutine dirac_update_element(Phi)
        implicit none
        real(dp), intent(in), contiguous :: Phi(:, :)
        integer :: al, be, ii, jj
        real(dp) :: ke21
        Vq = V(:, e)
        w11 = m*Vq*(Vq + 2.0_dp*c**2)
        w22 = m*Vq*(Vq - 2.0_dp*c**2)
        wc = m*c*Vq
        wk = wc*(2.0_dp*real(kappa, dp)/x)
        do al = 1, p1
            Bscal(:, al) = w11*Phi(:, al)
        end do
        call dgemm('T', 'N', p1, p1, Nq, 1.0_dp, Phi, Nq, Bscal, Nq, &
            0.0_dp, Ke11, p1)
        do al = 1, p1
            Bscal(:, al) = w22*Phi(:, al)
        end do
        call dgemm('T', 'N', p1, p1, Nq, 1.0_dp, Phi, Nq, Bscal, Nq, &
            0.0_dp, Ke22, p1)
        do al = 1, p1
            Bscal(:, al) = wc*dPhi_jac(:, al)
        end do
        call dgemm('T', 'N', p1, p1, Nq, 1.0_dp, Phi, Nq, Bscal, Nq, &
            0.0_dp, M1, p1)
        do al = 1, p1
            Bscal(:, al) = wk*Phi(:, al)
        end do
        call dgemm('T', 'N', p1, p1, Nq, 1.0_dp, Phi, Nq, Bscal, Nq, &
            0.0_dp, M2, p1)
        do be = 1, p1
            jj = ib(be, e)
            if (jj == 0) cycle
            do al = 1, p1
                ii = ib(al, e)
                if (ii == 0) cycle
                if (ii >= jj) then
                    H(ii, jj) = H(ii, jj) + Ke11(al, be)
                    H(ii + Nb, jj + Nb) = H(ii + Nb, jj + Nb) + Ke22(al, be)
                end if
                ! A21(al,be) = sum wc*(Bi*Bjp - Bip*Bj) + wk*Bi*Bj
                ke21 = M1(al, be) - M1(be, al) + M2(al, be)
                H(ii + Nb, jj) = H(ii + Nb, jj) + ke21
                H(jj, ii + Nb) = H(jj, ii + Nb) + ke21
            end do
        end do
    end subroutine dirac_update_element

end subroutine

subroutine assemble_radial_H_setup_band(xin, xe, ib, xiq, wtq, phihq, dphihq, &
        H_kin_b, H_cent_b)
! Lower symmetric band of the radial kinetic and centrifugal matrices.
! AB(1 + i - j, j) = H(i, j) for j <= i <= min(Nb, j + p).
! H_kin holds 0.5 * int (dphi_i/dr)(dphi_j/dr) dr.
! H_cent holds 0.5 * int phi_i phi_j / r^2 dr, so
! H0(l) = H_kin + l*(l+1)*H_cent.
real(dp), intent(in) :: xin(:)
real(dp), intent(in) :: xe(:)
integer, intent(in) :: ib(:, :)
real(dp), intent(in) :: xiq(:), wtq(:)
real(dp), intent(in) :: phihq(:, :), dphihq(:, :)
real(dp), intent(out) :: H_kin_b(:, :), H_cent_b(:, :)
integer :: Ne, p1, Nq, e, al
real(dp) :: xa, xb, jac
real(dp), allocatable :: x(:), Bscal(:, :), Ke(:, :)

Ne = size(xe) - 1
p1 = size(xin)
Nq = size(xiq)
H_kin_b = 0
H_cent_b = 0
allocate(x(Nq), Bscal(Nq, p1), Ke(p1, p1))
do e = 1, Ne
    xa = xe(e)
    xb = xe(e + 1)
    jac = (xb - xa)/2
    x = (xiq + 1)/2*(xb - xa) + xa
    do al = 1, p1
        Bscal(:, al) = (0.5_dp*wtq/jac)*dphihq(:, al)
    end do
    call dgemm('T', 'N', p1, p1, Nq, 1.0_dp, dphihq, Nq, Bscal, Nq, &
        0.0_dp, Ke, p1)
    call add_lower_band(Ke, ib(:, e), H_kin_b)
    do al = 1, p1
        Bscal(:, al) = (0.5_dp*jac*wtq/(x*x))*phihq(:, al)
    end do
    call dgemm('T', 'N', p1, p1, Nq, 1.0_dp, phihq, Nq, Bscal, Nq, &
        0.0_dp, Ke, p1)
    call add_lower_band(Ke, ib(:, e), H_cent_b)
end do
end subroutine

subroutine assemble_radial_H_V_band(V, xin, xe, ib, xiq, wtq, phihq, H_V_b)
! Lower symmetric band of the potential matrix Phi^T diag(jac*wtq*V) Phi.
real(dp), intent(in) :: V(:, :)
real(dp), intent(in) :: xin(:)
real(dp), intent(in) :: xe(:)
integer, intent(in) :: ib(:, :)
real(dp), intent(in) :: xiq(:), wtq(:)
real(dp), intent(in) :: phihq(:, :)
real(dp), intent(out) :: H_V_b(:, :)
integer :: Ne, p1, Nq, e, al
real(dp) :: jac
real(dp), allocatable :: w(:), Bscal(:, :), Ke(:, :)

Ne = size(xe) - 1
p1 = size(xin)
Nq = size(xiq)
H_V_b = 0
allocate(w(Nq), Bscal(Nq, p1), Ke(p1, p1))
do e = 1, Ne
    jac = (xe(e + 1) - xe(e))/2
    w = jac*wtq*V(:, e)
    do al = 1, p1
        Bscal(:, al) = w*phihq(:, al)
    end do
    call dgemm('T', 'N', p1, p1, Nq, 1.0_dp, phihq, Nq, Bscal, Nq, &
        0.0_dp, Ke, p1)
    call add_lower_band(Ke, ib(:, e), H_V_b)
end do
end subroutine

subroutine dirac_geom_setup(xin, xe, xiq, wtq, xiq1, wtq1, phihq, dphihq, &
        phihq1, dphihq1, alpha, alpha_j, geom)
real(dp), intent(in) :: xin(:)
real(dp), intent(in) :: xe(:)
real(dp), intent(in) :: xiq(:), wtq(:), xiq1(:), wtq1(:)
real(dp), intent(in) :: phihq(:, :), dphihq(:, :)
real(dp), intent(in) :: phihq1(:, :), dphihq1(:, :)
real(dp), intent(in) :: alpha, alpha_j
type(dirac_geom_t), intent(out) :: geom
integer :: e
real(dp) :: xa, jac

geom%Ne = size(xe) - 1
geom%Nq = size(xiq)
geom%p1 = size(xin)
geom%alpha = alpha
geom%alpha_j = alpha_j
geom%use_gj1 = alpha_j > -1.0_dp
allocate(geom%x(geom%Nq, geom%Ne), geom%inv_x(geom%Nq, geom%Ne))
allocate(geom%m(geom%Nq, geom%Ne))
allocate(geom%Phi(geom%Nq, geom%p1), geom%Phi1(geom%Nq, geom%p1))
allocate(geom%dPhi_jac(geom%Nq, geom%p1, geom%Ne))
geom%Phi = phihq
geom%Phi1 = phihq1
do e = 1, geom%Ne
    xa = xe(e)
    jac = (xe(e + 1) - xa)/2.0_dp
    if (e == 1 .and. geom%use_gj1) then
        ! wtq1 embeds (1+xi)**alpha_j = (x/jac)**alpha_j only when xe(1) == 0.
        if (abs(xe(1)) > 0.0_dp) &
            error stop "dirac_geom_setup: xe(1) == 0 required for Gauss-Jacobi weight"
        geom%x(:, 1) = (xiq1 + 1.0_dp)*jac + xa
        geom%m(:, 1) = geom%x(:, 1)**(2.0_dp*alpha - alpha_j) &
            *jac**(alpha_j)*jac*wtq1
        geom%dPhi_jac(:, :, 1) = dphihq1/jac
    else
        geom%x(:, e) = (xiq + 1.0_dp)*jac + xa
        geom%m(:, e) = geom%x(:, e)**(2.0_dp*alpha)*jac*wtq
        geom%dPhi_jac(:, :, e) = dphihq/jac
    end if
    geom%inv_x(:, e) = 1.0_dp/geom%x(:, e)
end do
end subroutine

subroutine assemble_radial_dirac_setup_cached(kappa_abs, ib, geom, c, S11, &
        H0_11_neg, H0_22_neg, K_kin_out, K_cent_out)
! Blocks for kappa = -kappa_abs. H0_11(+k) = H0_22_neg and
! H0_22(+k) = H0_11_neg, with the same S11.
integer, intent(in) :: kappa_abs
integer, intent(in) :: ib(:, :)
type(dirac_geom_t), intent(in) :: geom
real(dp), intent(in) :: c
real(dp), intent(out) :: S11(:, :), H0_11_neg(:, :), H0_22_neg(:, :)
real(dp), intent(out), optional :: K_kin_out(:, :), K_cent_out(:, :)
integer :: Nb, p1, Nq, e, i, j, kappa
real(dp) :: c2, cent11, cent22
logical :: save_kc
real(dp), allocatable :: Bscal(:, :), Ke_s(:, :), Ke_kin(:, :), Ke_cent(:, :)

Nb = maxval(ib)
p1 = geom%p1
Nq = geom%Nq
if (kappa_abs <= 0) error stop "assemble_radial_dirac_setup_cached: kappa_abs must be > 0"
if (present(K_kin_out) .neqv. present(K_cent_out)) &
    error stop "assemble_radial_dirac_setup_cached: K_kin_out and K_cent_out must both be present or both absent"
kappa = -kappa_abs
c2 = c*c
cent11 = c2*(kappa*(kappa + 1) - geom%alpha*(geom%alpha - 1))
cent22 = c2*(kappa*(kappa - 1) - geom%alpha*(geom%alpha - 1))
save_kc = present(K_kin_out)
S11 = 0
H0_11_neg = 0
H0_22_neg = 0
if (save_kc) then
    K_kin_out = 0
    K_cent_out = 0
end if
allocate(Bscal(Nq, p1), Ke_s(p1, p1), Ke_kin(p1, p1), Ke_cent(p1, p1))
do e = 1, geom%Ne
    if (e == 1 .and. geom%use_gj1) then
        call cached_blocks(geom%Phi1, geom%dPhi_jac(:, :, e))
    else
        call cached_blocks(geom%Phi, geom%dPhi_jac(:, :, e))
    end if
end do
do j = 1, Nb
    do i = 1, j - 1
        S11(i, j) = S11(j, i)
        H0_11_neg(i, j) = H0_11_neg(j, i)
        H0_22_neg(i, j) = H0_22_neg(j, i)
        if (save_kc) then
            K_kin_out(i, j) = K_kin_out(j, i)
            K_cent_out(i, j) = K_cent_out(j, i)
        end if
    end do
end do

contains

    subroutine cached_blocks(Phi, dPhi)
        implicit none
        real(dp), intent(in), contiguous :: Phi(:, :), dPhi(:, :)
        integer :: al, be, ii, jj
        do al = 1, p1
            Bscal(:, al) = geom%m(:, e)*Phi(:, al)
        end do
        call dgemm('T', 'N', p1, p1, Nq, 1.0_dp, Phi, Nq, Bscal, Nq, &
            0.0_dp, Ke_s, p1)
        do al = 1, p1
            Bscal(:, al) = (geom%m(:, e)*c2)*dPhi(:, al)
        end do
        ! Compensated product: rounding in the kinetic block shifts the Dirac
        ! 1s level by ~1e-9 Ha across BLAS kernels if computed with plain dgemm.
        do be = 1, p1
            do al = be, p1
                Ke_kin(al, be) = dot2(dPhi(:, al), Bscal(:, be))
                Ke_kin(be, al) = Ke_kin(al, be)
            end do
        end do
        do al = 1, p1
            Bscal(:, al) = (geom%m(:, e)*geom%inv_x(:, e)*geom%inv_x(:, e)) &
                *Phi(:, al)
        end do
        call dgemm('T', 'N', p1, p1, Nq, 1.0_dp, Phi, Nq, Bscal, Nq, &
            0.0_dp, Ke_cent, p1)
        do be = 1, p1
            jj = ib(be, e)
            if (jj == 0) cycle
            do al = 1, p1
                ii = ib(al, e)
                if (ii == 0) cycle
                if (ii < jj) cycle
                S11(ii, jj) = S11(ii, jj) + Ke_s(al, be)
                H0_11_neg(ii, jj) = H0_11_neg(ii, jj) + Ke_kin(al, be) &
                    + cent11*Ke_cent(al, be)
                H0_22_neg(ii, jj) = H0_22_neg(ii, jj) + Ke_kin(al, be) &
                    + cent22*Ke_cent(al, be)
                if (save_kc) then
                    K_kin_out(ii, jj) = K_kin_out(ii, jj) + Ke_kin(al, be)
                    K_cent_out(ii, jj) = K_cent_out(ii, jj) + Ke_cent(al, be)
                end if
            end do
        end do
    end subroutine cached_blocks

end subroutine

subroutine assemble_radial_dirac_H_pair_cached(V, kappa_abs, ib, geom, c, &
        H0_11_neg, H0_22_neg, has_neg, H_neg, has_pos, H_pos)
! One element sweep fills kappa = -kappa_abs and/or kappa = +kappa_abs.
! H0_11(+k) = H0_22_neg, H0_22(+k) = H0_11_neg.
! ke21_neg = M1(al,be) - M1(be,al) + M2_neg(al,be)
! ke21_pos = M1(al,be) - M1(be,al) - M2_neg(al,be)
real(dp), intent(in) :: V(:, :)
integer, intent(in) :: kappa_abs
integer, intent(in) :: ib(:, :)
type(dirac_geom_t), intent(in) :: geom
real(dp), intent(in) :: c
real(dp), intent(in) :: H0_11_neg(:, :), H0_22_neg(:, :)
logical, intent(in) :: has_neg, has_pos
real(dp), intent(out) :: H_neg(:, :), H_pos(:, :)
integer :: Nb, p1, Nq, e, i, j
real(dp), allocatable :: Bscal(:, :), Ke11(:, :), Ke22(:, :)
real(dp), allocatable :: M1(:, :), M2(:, :)
real(dp), allocatable :: Vq(:), w11(:), w22(:), wc(:), wk(:)

if (.not. (has_neg .or. has_pos)) return
Nb = maxval(ib)
p1 = geom%p1
Nq = geom%Nq
allocate(Bscal(Nq, p1), Ke11(p1, p1), Ke22(p1, p1), M1(p1, p1), M2(p1, p1))
allocate(Vq(Nq), w11(Nq), w22(Nq), wc(Nq), wk(Nq))
if (has_neg) then
    H_neg = 0
    H_neg(1:Nb, 1:Nb) = H0_11_neg
    H_neg(Nb + 1:2*Nb, Nb + 1:2*Nb) = H0_22_neg
end if
if (has_pos) then
    H_pos = 0
    H_pos(1:Nb, 1:Nb) = H0_22_neg
    H_pos(Nb + 1:2*Nb, Nb + 1:2*Nb) = H0_11_neg
end if
do e = 1, geom%Ne
    if (e == 1 .and. geom%use_gj1) then
        call pair_element(geom%Phi1, geom%dPhi_jac(:, :, e))
    else
        call pair_element(geom%Phi, geom%dPhi_jac(:, :, e))
    end if
end do
if (has_neg) then
    do j = 1, Nb
        do i = 1, j - 1
            H_neg(i, j) = H_neg(j, i)
            H_neg(i + Nb, j + Nb) = H_neg(j + Nb, i + Nb)
        end do
    end do
end if
if (has_pos) then
    do j = 1, Nb
        do i = 1, j - 1
            H_pos(i, j) = H_pos(j, i)
            H_pos(i + Nb, j + Nb) = H_pos(j + Nb, i + Nb)
        end do
    end do
end if

contains

    subroutine pair_element(Phi, dPhi)
        implicit none
        real(dp), intent(in), contiguous :: Phi(:, :), dPhi(:, :)
        integer :: al, be, ii, jj
        real(dp) :: ke21_neg, ke21_pos
        Vq = V(:, e)
        w11 = geom%m(:, e)*Vq*(Vq + 2.0_dp*c**2)
        w22 = geom%m(:, e)*Vq*(Vq - 2.0_dp*c**2)
        wc = geom%m(:, e)*c*Vq
        ! wk for kappa = -kappa_abs. The positive kappa weight is -wk.
        wk = wc*(2.0_dp*real(-kappa_abs, dp))*geom%inv_x(:, e)
        do al = 1, p1
            Bscal(:, al) = w11*Phi(:, al)
        end do
        call dgemm('T', 'N', p1, p1, Nq, 1.0_dp, Phi, Nq, Bscal, Nq, &
            0.0_dp, Ke11, p1)
        do al = 1, p1
            Bscal(:, al) = w22*Phi(:, al)
        end do
        call dgemm('T', 'N', p1, p1, Nq, 1.0_dp, Phi, Nq, Bscal, Nq, &
            0.0_dp, Ke22, p1)
        do al = 1, p1
            Bscal(:, al) = wc*dPhi(:, al)
        end do
        call dgemm('T', 'N', p1, p1, Nq, 1.0_dp, Phi, Nq, Bscal, Nq, &
            0.0_dp, M1, p1)
        do al = 1, p1
            Bscal(:, al) = wk*Phi(:, al)
        end do
        call dgemm('T', 'N', p1, p1, Nq, 1.0_dp, Phi, Nq, Bscal, Nq, &
            0.0_dp, M2, p1)
        do be = 1, p1
            jj = ib(be, e)
            if (jj == 0) cycle
            do al = 1, p1
                ii = ib(al, e)
                if (ii == 0) cycle
                if (ii >= jj) then
                    if (has_neg) then
                        H_neg(ii, jj) = H_neg(ii, jj) + Ke11(al, be)
                        H_neg(ii + Nb, jj + Nb) = H_neg(ii + Nb, jj + Nb) &
                            + Ke22(al, be)
                    end if
                    if (has_pos) then
                        H_pos(ii, jj) = H_pos(ii, jj) + Ke11(al, be)
                        H_pos(ii + Nb, jj + Nb) = H_pos(ii + Nb, jj + Nb) &
                            + Ke22(al, be)
                    end if
                end if
                if (has_neg) then
                    ke21_neg = M1(al, be) - M1(be, al) + M2(al, be)
                    H_neg(ii + Nb, jj) = H_neg(ii + Nb, jj) + ke21_neg
                    H_neg(jj, ii + Nb) = H_neg(jj, ii + Nb) + ke21_neg
                end if
                if (has_pos) then
                    ke21_pos = M1(al, be) - M1(be, al) - M2(al, be)
                    H_pos(ii + Nb, jj) = H_pos(ii + Nb, jj) + ke21_pos
                    H_pos(jj, ii + Nb) = H_pos(jj, ii + Nb) + ke21_pos
                end if
            end do
        end do
    end subroutine pair_element

end subroutine

subroutine add_lower_band(Ke, ibe, AB)
! AB(1 + i - j, j) += Ke(al, be) for global i = ibe(al) >= j = ibe(be).
real(dp), intent(in) :: Ke(:, :)
integer, intent(in) :: ibe(:)
real(dp), intent(inout) :: AB(:, :)
integer :: al, be, i, j, p1, ld
p1 = size(Ke, 1)
ld = size(AB, 1)
do be = 1, p1
    j = ibe(be)
    if (j == 0) cycle
    do al = 1, p1
        i = ibe(al)
        if (i == 0) cycle
        if (i < j) cycle
        if (i - j + 1 > ld) error stop "band index exceeds leading dimension"
        AB(1 + i - j, j) = AB(1 + i - j, j) + Ke(al, be)
    end do
end do
end subroutine

end module
