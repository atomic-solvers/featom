module feutils
! Various Finite Element (FE) utilities
! Based on code written by John E. Pask, LLNL.
use types
use quadrature, only: gauss_pts_wts, lobatto_pts, lobatto_pts_wts
use rgsafemath, only: repro_sum
use lapack, only: dgemm, dsytrs
use solvers, only: solve_sym, solve_sym_setup
implicit none
private
public get_nodes, define_connect, get_quad_pts, define_connect_n, &
    define_connect_np, get_parent_quad_pts_wts, &
    fe2quad, fe2quad_core, fe2quad_gj_core, c2fullc, c2fullc2, fe_evaluate, &
    calc_proj_error, get_parent_nodes, phih, dphih, dphih_array, phih_array, &
    tabulate_phih, tabulate_phih_dphih, &
    ddphih, quad_gauss, quad_lobatto, integrate, proj_fn, proj_fn_setup, &
    integrate2, fe2quad_gj, sum_neumaier

integer, parameter :: quad_gauss = 1, quad_lobatto = 2

contains

subroutine get_parent_quad_pts_wts(qtype, Nq, xiq, wtq)
! Quadrature points and weights
integer, intent(in) :: qtype      ! type of quadrature: 1= Gauss, 2= Lobatto
integer, intent(in) :: Nq         ! number or quadrature points/weights
real(dp), intent(out) :: xiq(:)   ! quadrature points
real(dp), intent(out) :: wtq(:)   ! quadrature weights
if (size(xiq) /= Nq .or. size(wtq) /= Nq) then
    error stop "get_parent_quad_pts_wts: output array length must equal Nq"
end if
select case(qtype)
    case(1)  ! Gauss
        call gauss_pts_wts(Nq, xiq, wtq)
    case(2)  ! Lobatto
        call lobatto_pts_wts(Nq, xiq, wtq)
    case default
        error stop "Invalid quadrature type."
end select
end subroutine

subroutine get_nodes(xe,xin,xn)
! generates basis nodes xn via affine mapping of parent nodes xin to elements xe
real(dp), intent(in) :: xe(:)     ! elements: xe(i/i+1) = coord of left/right boundary of ith element
real(dp), intent(in) :: xin(:)    ! parent basis nodes: xin(i) = coord of ith parent basis fn node
real(dp), intent(out) :: xn(:)    ! basis nodes: xn(i) = coordinate of ith basis fn node
real(dp) :: xa,xb                ! left and right element boundaries
integer Ne,p,i,j
Ne=size(xe)-1
p=size(xin)-1
xn(1)=xe(1) ! left-most node
do i=1,Ne   ! for each element ...
    xa=xe(i); xb=xe(i+1)
    xn(i*p+1)=xb   ! right-end node
    do j=2,p
        xn((i-1)*p+j)=(xin(j)+1)/2*(xb-xa)+xa ! internal nodes: affine mapping
    end do
end do
end subroutine

!-------------------------------------------------------------------------------------------------!

subroutine define_connect(bca,bcb,Ne,p,in,ib)
! constructs connectivity matrices in and ib defining local-global node and basis
! correspondence, respectively
integer, intent(in):: bca        ! boundary condition at x=a: 1=Dirichlet, 2=Neumann,
   ! 3=periodic, 4=antiperiodic. If bca=3 or 4, bcb must be set correspondingly
integer, intent(in):: bcb        ! boundary condition at x=b: 1=Dirichlet, 2=Neumann,
   ! 3=periodic, 4=antiperiodic. If bcb = 3 or 4, bca must be set correspondingly
integer, intent(in):: Ne         ! number of elements
integer, intent(in):: p          ! order of FE/SE basis
integer, intent(out):: in(:,:)   ! nodal connectivity: in(i,j) = index of basis node
                                 ! corresponding to local node i of element j
integer, intent(out):: ib(:,:)  ! basis connectivity: ib(i,j) = index of basis function
   ! associated with local basis function i of element j. 0 = no associated basis fn.
   ! -1 = associated with antiperiodic basis fn, with negative multiplier
integer i,e
! check boundary condition consistency
if ((bca>2 .or. bcb>2) .and. bcb/=bca) then
   write(*,'(1x,a,i0,a,i0)') "Error: bca = ", bca, " /= bcb = ", bcb
   error stop "stop"
end if
! construct nodal connectivity matrix
do e=1,Ne
   do i=1,p+1
      in(i,e)=(e-1)*p+i
   end do
end do
! construct basis connectivity matrix
   ! construct for natural BCs
ib=in
   ! modify for other BCs
if (bca==1) ib=ib-1        ! Dirichlet at x=a -> omit basis fn at node 1
select case(bcb)           ! x=b....
   case(1); ib(p+1,Ne)=0     ! Dirichlet
   case(3); ib(p+1,Ne)=1     ! periodic
   case(4); ib(p+1,Ne)=-1    ! antiperiodic
end select
end subroutine

subroutine define_connect_n(bca, bcb, Ne, p, Nm, in, ib)
! constructs connectivity matrices in and ib defining local-global node and
! basis correspondence, respectively. Works for arbitrary number of meshes
integer, intent(in):: bca(:)        ! bca(m) boundary condition at x=a for mesh
    ! m: 1=Dirichlet, 2=Neumann
integer, intent(in):: bcb(:)        ! bca(m) boundary condition at x=b for mesh
    ! m: 1=Dirichlet, 2=Neumann
integer, intent(in):: Ne         ! number of elements
integer, intent(in):: p          ! order of FE/SE basis
integer, intent(in):: Nm         ! number of meshes
integer, intent(out):: in(:,:,:)   ! nodal connectivity: in(i,j,k) = index of
    ! basis node corresponding to local node i of element j of mesh k
integer, intent(out):: ib(:,:,:)  ! basis connectivity: ib(i,j,k) = index of
    ! basis function associated with local basis function i of element j of
    ! mesh k.  0 = no associated basis fn
integer :: i, e, m, dofs
! construct nodal connectivity matrix
dofs = 0
do m = 1, Nm
    do e = 1, Ne
        do i = 1, p+1
            dofs = dofs + 1
            in(i, e, m) = dofs
        end do
        dofs = dofs - 1 ! connect the shape functions across the element
    end do
    dofs = dofs + 1 ! don't connect the shape functions across meshes
end do
! construct basis connectivity matrix
dofs = 0
do m = 1, Nm
    do e = 1, Ne
        do i = 1, p+1
            if (i == 1   .and. e == 1  .and. bca(m) == 1) then
                ib(i, e, m) = 0 ! Dirichlet
                cycle
            end if
            if (i == p+1 .and. e == Ne .and. bcb(m) == 1) then
                ib(i, e, m) = 0 ! Dirichlet
                cycle
            end if
            dofs = dofs + 1
            ib(i, e, m) = dofs
        end do
        dofs = dofs - 1 ! connect the shape functions across the element
    end do
    dofs = dofs + 1 ! don't connect the shape functions across meshes
end do
end subroutine

subroutine define_connect_np(bca, bcb, Ne, p, Nm, in, ib)
! constructs connectivity matrices in and ib defining local-global node and
! basis correspondence, respectively. Works for arbitrary number of meshes
integer, intent(in):: bca(:)        ! bca(m) boundary condition at x=a for mesh
    ! m: 1=Dirichlet, 2=Neumann
integer, intent(in):: bcb(:)        ! bca(m) boundary condition at x=b for mesh
    ! m: 1=Dirichlet, 2=Neumann
integer, intent(in):: Ne         ! number of elements
integer, intent(in):: p(:)          ! order of FE/SE basis
integer, intent(in):: Nm         ! number of meshes
integer, intent(out):: in(:,:,:)   ! nodal connectivity: in(i,j,k) = index of
    ! basis node corresponding to local node i of element j of mesh k
integer, intent(out):: ib(:,:,:)  ! basis connectivity: ib(i,j,k) = index of
    ! basis function associated with local basis function i of element j of
    ! mesh k.  0 = no associated basis fn
integer :: i, e, m, dofs
! Initialize the arrays to -1
in = -1
ib = -1
! construct nodal connectivity matrix
dofs = 0
do m = 1, Nm
    do e = 1, Ne
        do i = 1, p(m)+1
            dofs = dofs + 1
            in(i, e, m) = dofs
        end do
        dofs = dofs - 1 ! connect the shape functions across the element
    end do
    dofs = dofs + 1 ! don't connect the shape functions across meshes
end do
! construct basis connectivity matrix
dofs = 0
do m = 1, Nm
    do e = 1, Ne
        do i = 1, p(m)+1
            if (i == 1   .and. e == 1  .and. bca(m) == 1) then
                ib(i, e, m) = 0 ! Dirichlet
                cycle
            end if
            if (i == p(m)+1 .and. e == Ne .and. bcb(m) == 1) then
                ib(i, e, m) = 0 ! Dirichlet
                cycle
            end if
            dofs = dofs + 1
            ib(i, e, m) = dofs
        end do
        dofs = dofs - 1 ! connect the shape functions across the element
    end do
    dofs = dofs + 1 ! don't connect the shape functions across meshes
end do
end subroutine

subroutine get_quad_pts(xe,xiq,xq)
! generates quadrature points xq via affine mapping of parent quad points xiq to elements xe
real(dp), intent(in):: xe(:)     ! elements: xe(i/i+1) = coord of left/right boundary of ith element
real(dp), intent(in):: xiq(:)    ! parent quad pts
real(dp), intent(out):: xq(:,:)  ! quad pts: xq(i,j) = coordinate of ith point in jth element
real(dp) xa,xb                ! left and right element boundaries
integer ie
do ie=1,size(xe)-1
   xa=xe(ie); xb=xe(ie+1)
   xq(:,ie)=(xb-xa)/2*xiq+(xb+xa)/2 ! affine transformation
end do
end subroutine

subroutine fe2quad(xe, xin, xiq, in, fullu, uq)
! transforms fullu from FE-coefficient to quadrature-grid representation.
! fullu is a full FE coefficient vector, having values for all nodes in the mesh,
! including domain-boundary nodes.
real(dp), intent(in) :: xe(:)     ! elements: xe(i/i+1) = coord of left/right boundary of ith element
real(dp), intent(in) :: xin(:)    ! parent basis nodes: xin(i) = coordinate of ith parent basis node
real(dp), intent(in) :: xiq(:)    ! quadrature points
integer, intent(in) :: in(:,:)    ! nodal connectivity: in(i,j) = index of basis node
                                 ! corresponding to local node i of element j
real(dp), intent(in) :: fullu(:)  ! FE coefficient representation of fullu: full vector, including
   ! values for domain-boundary nodes / basis functions
real(dp), intent(out) :: uq(:,:)  ! quadrature-grid representation of fullu
   ! uq(i,j) = value at ith quadrature point of jth element
real(dp) :: phihq(size(xiq), size(xin)) ! parent basis fn values at quadrature points:
   ! phihq(i,j) = value of jth function at ith quadrature point

! tabulate parent basis at quadrature points
call tabulate_phih(xin, xiq, phihq)
! call the core method after calculating phihq
call fe2quad_core(xe, xin, in, fullu, phihq, uq)
end subroutine

subroutine fe2quad_core(xe, xin, in, fullu, phihq, uq)
! transforms fullu from FE-coefficient to quadrature-grid representation.
! fullu is a full FE coefficient vector, having values for all nodes in the mesh,
! including domain-boundary nodes.
real(dp), intent(in) :: xe(:)     ! elements: xe(i/i+1) = coord of left/right boundary of ith element
real(dp), intent(in) :: xin(:)    ! parent basis nodes: xin(i) = coordinate of ith parent basis node
integer, intent(in) :: in(:,:)    ! nodal connectivity: in(i,j) = index of basis node
                                 ! corresponding to local node i of element j
real(dp), intent(in) :: fullu(:)  ! FE coefficient representatin of fullu: full vector, including
   ! values for domain-boundary nodes / basis functions
real(dp), intent(in) :: phihq(:, :)  ! parent basis at quadrature points
real(dp), intent(out) :: uq(:,:)  ! quadrature-grid representatin of fullu
   ! uq(i,j) = value at ith quadrature point of jth element
integer :: ne, nq, p1, ie, iln
real(dp) :: coeff(size(xin), size(xe)-1)

ne = size(xe) - 1
nq = size(phihq, 1)
p1 = size(xin)
do ie = 1, ne
    do iln = 1, p1
        coeff(iln, ie) = fullu(in(iln, ie))
    end do
end do
call dgemm('N', 'N', nq, ne, p1, 1.0_dp, phihq, nq, coeff, p1, 0.0_dp, &
    uq, nq)
end subroutine


subroutine fe2quad_gj(xe, xin, xiq, xiq1, in, fullu, uq)
! transforms fullu from FE-coefficient to quadrature-grid representation.
! fullu is a full FE coefficient vector, having values for all nodes in the mesh,
! including domain-boundary nodes.
real(dp), intent(in) :: xe(:)     ! elements: xe(i/i+1) = coord of left/right boundary of ith element
real(dp), intent(in) :: xin(:)    ! parent basis nodes: xin(i) = coordinate of ith parent basis node
real(dp), intent(in) :: xiq(:)    ! quadrature points
real(dp), intent(in) :: xiq1(:)    ! quadrature points for first element
integer, intent(in) :: in(:,:)    ! nodal connectivity: in(i,j) = index of basis node
                                 ! corresponding to local node i of element j
real(dp), intent(in) :: fullu(:)  ! FE coefficient representatin of fullu: full vector, including
   ! values for domain-boundary nodes / basis functions
real(dp), intent(out) :: uq(:,:)  ! quadrature-grid representatin of fullu
   ! uq(i,j) = value at ith quadrature point of jth element
real(dp) :: phihq(size(xiq), size(xin)) ! parent basis fn values at quadrature points:
   ! phihq(i,j) = value of jth function at ith quadrature point
real(dp) :: phihq1(size(xiq), size(xin)) ! parent basis fn values at quadrature points:
   ! phihq(i,j) = value of jth function at ith quadrature point

! tabulate parent basis at quadrature points
call tabulate_phih(xin, xiq, phihq)
call tabulate_phih(xin, xiq1, phihq1)
call fe2quad_gj_core(xe, xin, in, fullu, phihq, phihq1, uq)
end subroutine

subroutine fe2quad_gj_core(xe, xin, in, fullu, phihq, phihq1, uq)
! Element 1 uses the Gauss-Jacobi parent table phihq1. Later elements share phihq.
real(dp), intent(in) :: xe(:)
real(dp), intent(in) :: xin(:)
integer, intent(in) :: in(:,:)
real(dp), intent(in) :: fullu(:)
real(dp), intent(in) :: phihq(:, :)
real(dp), intent(in) :: phihq1(:, :)
real(dp), intent(out) :: uq(:,:)
integer :: ne, nq, p1, ie, iln
real(dp), allocatable :: coeff(:,:), uloc(:,:)

ne = size(xe) - 1
nq = size(phihq, 1)
p1 = size(xin)
if (ne < 1) return
uq(:, 1) = matmul(phihq1, fullu(in(:, 1)))
if (ne >= 2) then
    allocate(coeff(p1, ne - 1), uloc(nq, ne - 1))
    do ie = 2, ne
        do iln = 1, p1
            coeff(iln, ie - 1) = fullu(in(iln, ie))
        end do
    end do
    call dgemm('N', 'N', nq, ne - 1, p1, 1.0_dp, phihq, nq, coeff, p1, &
        0.0_dp, uloc, nq)
    uq(:, 2:ne) = uloc
end if
end subroutine

subroutine c2fullc(in, ib, c, fullc)
! Converts FE coefficient vector to full coefficient vector
integer, intent(in) :: in(:,:,:)   ! nodal connectivity: in(i,j) = index of basis
   ! node
                                 ! corresponding to local node i of element j
integer, intent(in) :: ib(:,:,:)   ! basis connectivity: ib(i,j) = index of basis
   ! function associated with local basis function i of element j. 0 = no
   ! associated basis fn.
real(dp), intent(in) :: c(:) ! coefficient vector with regards to ib
real(dp), intent(out) :: fullc(:) ! full coefficients vector with regards to in
integer :: m, e, i
do m = 1, size(in, 3)
    do e = 1, size(in, 2)
        do i = 1, size(in, 1)
            if (in(i, e, m) == -1) cycle
            if (ib(i, e, m) == 0) then
                fullc(in(i, e, m)) = 0 ! Dirichlet
            else
                fullc(in(i, e, m)) = c(ib(i, e, m))
            end if
        end do
    end do
end do
end subroutine

subroutine c2fullc2(in, ib, c, fullc)
! Converts FE coefficient vector to full coefficient vector
! It puts 0 for Dirichlet boundary conditions (ib==0), otherwise it just copies
! the coefficients.
integer, intent(in) :: in(:,:)   ! nodal connectivity: in(i,j) = index of basis
   ! node
                                 ! corresponding to local node i of element j
integer, intent(in) :: ib(:,:)   ! basis connectivity: ib(i,j) = index of basis
   ! function associated with local basis function i of element j. 0 = no
   ! associated basis fn.
real(dp), intent(in) :: c(:) ! coefficient vector with regards to ib
real(dp), intent(out) :: fullc(:) ! full coefficients vector with regards to in
integer :: e, i
do e = 1, size(in, 2)
    do i = 1, size(in, 1)
        if (ib(i, e) == 0) then
            fullc(in(i, e)) = 0 ! Dirichlet
        else
            fullc(in(i, e)) = c(ib(i, e))
        end if
    end do
end do
end subroutine

subroutine fe_evaluate(xe, xin, xn, in, fullu, xout, yout)
! Evaluates the FE solution (fullu) on a grid.
! fullu is a full FE coefficient vector, having values for all nodes in the mesh,
! including domain-boundary nodes.
real(dp), intent(in):: xe(:)     ! elements: xe(i/i+1) = coord of left/right boundary of ith element
real(dp), intent(in):: xin(:)    ! parent basis nodes: xin(i) = coordinate of ith parent basis node
real(dp), intent(in):: xn(:)     ! basis nodes: xn(i) = coordinate of ith basis node
integer, intent(in):: in(:,:)    ! nodal connectivity: in(i,j) = index of basis node
                                 ! corresponding to local node i of element j
real(dp), intent(in):: fullu(:, :)  ! FE coefficient representatin of fullu: full vector, including
   ! values for domain-boundary nodes / basis functions
real(dp), intent(in):: xout(:)   ! grid points to evaluate the solution at
real(dp), intent(out):: yout(:, :)  ! values of the solution at 'xout'
real(dp) :: phihx(size(xin)) ! parent basis fn values at a point
integer :: p, n, e, i, j
real(dp) :: x, xa, xb, xi

p = size(xin) - 1
e = 1
do i = 1, size(xout)
    ! get x and element containing x
    x = xout(i)
    call getElement(xn, p, x, e)
    ! get parent coordinates xi
    xa = xe(e)
    xb = xe(e+1)
    xi = (x-xa)/(xb-xa)*2-1
    ! get parent basis values at xi
    do n= 1, p+1
        phihx(n) = phih(xin, n, xi)
    end do
    ! get eigenfunction value at x
    do j = 1, size(fullu, 2)
        yout(i, j) = sum(fullu(in(:,e), j) * phihx)
    end do
end do
end subroutine

subroutine getElement(xn,p,x,e)
! returns element containing point x, at or after element e
real(dp), intent(in):: xn(:)  ! basis nodes: xn(i) = coordinate of ith basis node
integer, intent(in):: p       ! order of FE/SE basis
real(dp), intent(in):: x      ! point x
integer, intent(inout):: e    ! input: index of element to start search
                              ! output: index of element containing x, at or after element e
integer Ne                 ! number of elements
Ne=(size(xn)-1)/p
if (e<1 .or. e>Ne) e=1
do
   if (x>=xn((e-1)*p+1) .and. x<=xn(e*p+1)) exit
   e=e+1
   if (e>Ne) error stop "getElement error: x not in mesh."
end do
end subroutine

subroutine proj_fn(p, xe, xiq, wtq, xiq2, uq, uq2)
! L2 projects a function `uq` defined on a quadrature onto the FE basis.
! Then it evaluates the values of the result on a new quadrature grid xiq2.
integer, intent(in) :: p
real(dp), intent(in) :: xe(:)     ! elements: xe(i/i+1) = coord of left/right boundary of ith element
real(dp), intent(in) :: xiq(:), wtq(:)    ! quadrature points and weights
real(dp), intent(in) :: xiq2(:)
real(dp), intent(in) :: uq(:,:)  ! FE coefficient representatin of fullu: full vector, including
real(dp), intent(out) :: uq2(:,:)
real(dp) phihq(size(xiq),p+1) ! parent basis fn values at quadrature points:
   ! phihq(i,j) = value of jth function at ith quadrature point
integer :: ie
integer :: i, j, Ne, dofs
real(dp) :: xin(p+1), al, jac, xa, xb
real(dp), allocatable :: A(:, :), f(:), x(:)
integer, allocatable :: in(:, :), ib(:, :)

if (.not. p >= 1) error stop "p >= 1 required"

! define parent basis
call get_parent_nodes(2, p, xin)

Ne = size(xe) - 1

allocate(in(p+1,Ne),ib(p+1,Ne))
call define_connect(2, 2, Ne, p, in, ib)

! tabulate parent basis at quadrature points
call tabulate_phih(xin, xiq, phihq)

dofs = maxval(in)
allocate(A(dofs, dofs), f(dofs), x(dofs))

A = 0
f = 0
do ie = 1, Ne ! sum over elements
    xa=xe(ie); xb=xe(ie+1)
    al=(xb-xa)/2
    jac=al
    do i = 1, p+1
        do j = 1, p+1
            A(in(i,ie), in(j,ie)) = A(in(i,ie), in(j,ie)) + &
                repro_sum(wtq*phihq(:, i)*phihq(:, j)*jac)
        end do
        f(in(i,ie)) = f(in(i,ie)) + repro_sum(wtq*phihq(:, i)*uq(:, ie)*jac)
    end do
end do
! Solve A x = f
x = solve_sym(A, f)
call fe2quad(xe,xin,xiq2,in,x,uq2)
end subroutine

subroutine proj_fn_setup(p, xe, xiq, wtq, xiq2, P_mat)
! L2 projection matrix on one element: uq2(:,1) = matmul(P_mat, uq(:,1))
! matches proj_fn for xe(1:2).
integer, intent(in) :: p
real(dp), intent(in) :: xe(:)
real(dp), intent(in) :: xiq(:), wtq(:), xiq2(:)
real(dp), intent(out) :: P_mat(:,:)
integer :: nq, nq2, p1, j, info
real(dp) :: xin(p+1), jac
real(dp), allocatable :: phihq(:,:), phihq2(:,:), A(:,:), X(:,:), &
    Bscal(:,:)
integer, allocatable :: ipiv(:)

if (.not. p >= 1) error stop "p >= 1 required"
if (size(xe) /= 2) error stop "proj_fn_setup requires one element"
nq = size(xiq)
nq2 = size(xiq2)
p1 = p + 1
if (size(wtq) /= nq) error stop "proj_fn_setup: wtq length"
if (size(P_mat, 1) /= nq2 .or. size(P_mat, 2) /= nq) &
    error stop "proj_fn_setup: P_mat shape"

call get_parent_nodes(2, p, xin)
allocate(phihq(nq, p1), phihq2(nq2, p1))
call tabulate_phih(xin, xiq, phihq)
call tabulate_phih(xin, xiq2, phihq2)
jac = (xe(2) - xe(1))/2
allocate(A(p1, p1), X(p1, nq), ipiv(p1), Bscal(nq, p1))
do j = 1, p1
    Bscal(:, j) = wtq*jac*phihq(:, j)
    X(j, :) = Bscal(:, j)
end do
call dgemm('T', 'N', p1, p1, nq, 1.0_dp, phihq, nq, Bscal, nq, 0.0_dp, A, p1)
call solve_sym_setup(A, ipiv)
call dsytrs('L', p1, nq, A, p1, ipiv, X, p1, info)
if (info /= 0) error stop "proj_fn_setup: dsytrs failed"
call dgemm('N', 'N', nq2, nq, p1, 1.0_dp, phihq2, nq2, X, p1, 0.0_dp, &
    P_mat, nq2)
end subroutine

function calc_proj_error(p, xe, xiq, wtq, uq) result(error)
! Calculates the L2 error of the projected solution on the mesh "p"
integer, intent(in) :: p
real(dp), intent(in):: xe(:)     ! elements: xe(i/i+1) = coord of left/right boundary of ith element
real(dp), intent(in):: xiq(:), wtq(:)    ! quadrature points and weights
real(dp), intent(in):: uq(:,:)  ! FE coefficient representatin of fullu: full vector, including
real(dp) :: error(size(xe)-1) ! errors for each element
   ! values for domain-boundary nodes / basis functions
real(dp) phihq(size(xiq),p+1) ! parent basis fn values at quadrature points: 
   ! phihq(i,j) = value of jth function at ith quadrature point
integer :: ie
integer :: i, j, Ne, dofs
real(dp) :: xin(p+1), al, jac, xa, xb, norm
real(dp), allocatable :: A(:, :), f(:), x(:), xn(:)
integer, allocatable :: in(:, :), ib(:, :)
real(dp) :: projq(size(uq, 1), size(uq, 2))

if (.not. p >= 1) error stop "p >= 1 required"

! define parent basis
call get_parent_nodes(2, p, xin)

Ne = size(xe) - 1

! define basis
allocate(xn(Ne*p+1))
call get_nodes(xe, xin, xn)

allocate(in(p+1,Ne),ib(p+1,Ne))
call define_connect(2, 2, Ne, p, in, ib)

! tabulate parent basis at quadrature points
call tabulate_phih(xin, xiq, phihq)

dofs = maxval(in)
!print *, "DOFS=", dofs
allocate(A(dofs, dofs), f(dofs), x(dofs))

A = 0
f = 0
do ie = 1, Ne ! sum over elements
    xa=xe(ie); xb=xe(ie+1)
    al=(xb-xa)/2
    jac=al
    do i = 1, p+1
        do j = 1, p+1
            A(in(i,ie), in(j,ie)) = A(in(i,ie), in(j,ie)) + &
                sum(wtq*phihq(:, i)*phihq(:, j)*jac)
        end do
        f(in(i,ie)) = f(in(i,ie)) + sum(wtq*phihq(:, i)*uq(:, ie)*jac)
    end do
end do
! Solve A x = f
x = solve_sym(A, f)
call fe2quad(xe,xin,xiq,in,x,projq)
norm = 0
do ie = 1, Ne ! sum over elements
    xa=xe(ie); xb=xe(ie+1)
    al=(xb-xa)/2
    jac=al
    !print *, "el =", ie, sqrt(sum(wtq * abs(uq(:, ie)-projq(:, ie))**2 * jac))
    error(ie) = sum(wtq * abs(uq(:, ie)-projq(:, ie))**2 * jac)
    norm = norm + sum(wtq * abs(uq(:, ie))**2 * jac)
end do
norm = sqrt(norm)
if (norm <= 0.0_dp) then
    error = 0
    return
end if
error = sqrt(error)/norm
!open(newunit=ff, file="proj.dat", status="replace")
!write(ff, *) xn
!write(ff, *) x
!close(ff)
end function

subroutine get_parent_nodes(btype, p, xin)
integer, intent(in):: btype    ! type of basis: 1=uniform node, 2=Lobatto node
integer, intent(in):: p        ! order of FE/SE basis
! parent basis nodes: xin(i) = coordinate of ith parent basis node:
real(dp), intent(out):: xin(:)
integer i
if (p < 1) error stop "Error: p < 1."
if (size(xin) /= p+1) error stop "Error: size(xin) /= p+1"
select case (btype)
    case(1)  ! uniform
        do i = 1, p+1
            xin(i) = real(i-1, dp)/p*2-1
        end do
    case(2)  ! Lobatto
        xin=lobatto_pts(p+1)
    case default
        error stop "Error: invalid basis type."
end select
end subroutine

real(dp) pure function phih(xin, n, xi)
! "phi hat": nth Lagrange polynomial with nodes xin at point xi.
! Value equals to 1 for xi=xin(n) and zero for all other nodes.
real(dp), intent(in) :: xin(:) ! polynomial nodes
integer, intent(in) :: n       ! polynomial index
real(dp), intent(in) :: xi     ! point at which to evaluate phih
integer :: i
! compute nth polynomial: 1 at node n, 0 at all others
phih = 1
do i = 1, size(xin)
    if (i == n) cycle
    phih = phih * (xi-xin(i))/(xin(n)-xin(i))
end do
end function

real(dp) pure function dphih(xin, n, xi)
! "d phi hat": derivative of nth Lagrange polynomial with nodes 'xin' at point
! 'xi'.
real(dp), intent(in) :: xin(:) ! polynomial nodes
integer, intent(in) :: n       ! polynomial index
real(dp), intent(in) :: xi     ! point at which to evaluate dphih
real(dp) :: term
real(dp) :: tmp(size(xin))
integer :: i, j
do i = 1, size(xin)
    if (i==n) cycle
    tmp(i) = (xi-xin(i))/(xin(n)-xin(i))
end do
! compute derivative of nth polynomial
dphih = 0
do j = 1, size(xin)
    if (j == n) cycle
    term = 1 / (xin(n)-xin(j))
    do i = 1, size(xin)
        if (i==n .or. i==j) cycle
        term = term * tmp(i)
    end do
    dphih = dphih + term
end do
end function

subroutine phih_array(xin, n, xi, xo)
! "phi hat": nth Lagrange polynomial with nodes xin at point xi.
! Value equals to 1 for xi=xin(n) and zero for all other nodes.
real(dp), intent(in) :: xin(:) ! polynomial nodes
integer, intent(in) :: n       ! polynomial index
real(dp), intent(in) :: xi(:)  ! point at which to evaluate phih
real(dp), intent(out) :: xo(:) ! output
integer :: i
! compute nth polynomial: 1 at node n, 0 at all others
xo = 1
do i = 1, size(xin)
    if (i == n) cycle
    xo = xo * (xi-xin(i))/(xin(n)-xin(i))
end do
end subroutine

subroutine dphih_array(xin, n, xi, xo)
! "d phi hat": derivative of nth Lagrange polynomial with nodes 'xin' at point
! 'xi'.
real(dp), intent(in) :: xin(:) ! polynomial nodes
integer, intent(in) :: n       ! polynomial index
real(dp), intent(in) :: xi(:)  ! points at which to evaluate dphih
real(dp), intent(out) :: xo(:) ! output
real(dp) :: prod(size(xi), size(xin)), prod2(size(xi), size(xin))
real(dp) :: tmp(size(xi), size(xin))
integer :: i, j
do i = 1, size(xin)
    if (i==n) then
        tmp(:,i) = 1
    else
        tmp(:,i) = (xi-xin(i))/(xin(n)-xin(i))
    end if
    if (i==1) then
        prod(:, i) = 1
    else
        prod(:, i) = prod(:, i-1) * tmp(:, i-1)
    end if
end do

prod2(:, size(xin)) = 1
do i = size(xin)-1, 1, -1
    prod2(:, i) = prod2(:, i+1) * tmp(:, i+1)
end do

! compute derivative of nth polynomial
xo = 0
do j = 1, size(xin)
    if (j == n) cycle
    xo = xo + prod(:, j)*prod2(:,j)/ (xin(n)-xin(j))
end do
end subroutine

subroutine barycentric_weights(xin, w)
! Scaled barycentric weights
! w(j) = 1 / prod_{k /= j} (2*(xin(j) - xin(k))).
! The factor 2 matches the logarithmic capacity of [-1, 1], so the product
! stays O(1) for Lobatto nodes even when p > 100. A common scale cancels in
! the barycentric ratio. If any product leaves [1e-100, 1e100], recompute
! by a shifted log-sum so w neither overflows nor underflows.
real(dp), intent(in) :: xin(:)
real(dp), intent(out) :: w(:)
integer :: j, k, p1
real(dp) :: prod, diff, shift
real(dp) :: log_abs(size(xin)), sgn(size(xin))
logical :: direct_ok

p1 = size(xin)
if (p1 == 1) then
    w(1) = 1.0_dp
    return
end if
direct_ok = .true.
do j = 1, p1
    prod = 1.0_dp
    do k = 1, p1
        if (k == j) cycle
        prod = prod*(2.0_dp*(xin(j) - xin(k)))
    end do
    if (.not. (abs(prod) >= 1.0e-100_dp .and. abs(prod) <= 1.0e100_dp)) then
        direct_ok = .false.
        exit
    end if
    w(j) = 1.0_dp/prod
end do
if (direct_ok) return
do j = 1, p1
    log_abs(j) = 0.0_dp
    sgn(j) = 1.0_dp
    do k = 1, p1
        if (k == j) cycle
        diff = xin(j) - xin(k)
        log_abs(j) = log_abs(j) + log(abs(2.0_dp*diff))
        if (diff < 0.0_dp) sgn(j) = -sgn(j)
    end do
    log_abs(j) = -log_abs(j)
end do
shift = maxval(log_abs)
do j = 1, p1
    w(j) = sgn(j)*exp(log_abs(j) - shift)
end do
end subroutine

subroutine tabulate_phih(xin, xiq, phihq)
! Lagrange basis at xiq. phihq(q, j) = phi_j(xiq(q)).
real(dp), intent(in) :: xin(:)
real(dp), intent(in) :: xiq(:)
real(dp), intent(out) :: phihq(:, :)
integer :: nq, p1, q, j, m
real(dp) :: dm, dist, best, s0, inv_d, wm
real(dp) :: w(size(xin)), t(size(xin))

nq = size(xiq)
p1 = size(xin)
if (p1 < 1) error stop "tabulate_phih: empty xin"
if (size(phihq, 1) /= nq .or. size(phihq, 2) /= p1) &
    error stop "tabulate_phih: phihq shape"
if (p1 == 1) then
    phihq(:, 1) = 1.0_dp
    return
end if
call barycentric_weights(xin, w)
do q = 1, nq
    m = 1
    best = abs(xiq(q) - xin(1))
    do j = 2, p1
        dist = abs(xiq(q) - xin(j))
        if (dist < best) then
            best = dist
            m = j
        end if
    end do
    dm = xiq(q) - xin(m)
    s0 = 0.0_dp
    do j = 1, p1
        if (j == m) cycle
        t(j) = w(j)/(xiq(q) - xin(j))
        s0 = s0 + t(j)
    end do
    wm = w(m)
    inv_d = 1.0_dp/(wm + dm*s0)
    do j = 1, p1
        if (j == m) then
            phihq(q, j) = wm*inv_d
        else
            phihq(q, j) = (dm*t(j))*inv_d
        end if
    end do
end do
end subroutine

subroutine tabulate_phih_dphih(xin, xiq, phihq, dphihq)
! Lagrange basis and its derivative at xiq.
! The rewritten barycentric form is exact for dm = 0 and dm /= 0:
! no division by dm and no cancellation of the node term.
real(dp), intent(in) :: xin(:)
real(dp), intent(in) :: xiq(:)
real(dp), intent(out) :: phihq(:, :)
real(dp), intent(out) :: dphihq(:, :)
integer :: nq, p1, q, j, m
real(dp) :: dm, dm2, dist, best, s0, s1, inv_d, inv_d2, wm
real(dp) :: inv_dx, tj, uj
real(dp) :: w(size(xin)), t(size(xin)), u(size(xin))

nq = size(xiq)
p1 = size(xin)
if (p1 < 1) error stop "tabulate_phih_dphih: empty xin"
if (size(phihq, 1) /= nq .or. size(phihq, 2) /= p1 .or. &
        size(dphihq, 1) /= nq .or. size(dphihq, 2) /= p1) &
    error stop "tabulate_phih_dphih: shape"
if (p1 == 1) then
    phihq(:, 1) = 1.0_dp
    dphihq(:, 1) = 0.0_dp
    return
end if
call barycentric_weights(xin, w)
do q = 1, nq
    m = 1
    best = abs(xiq(q) - xin(1))
    do j = 2, p1
        dist = abs(xiq(q) - xin(j))
        if (dist < best) then
            best = dist
            m = j
        end if
    end do
    dm = xiq(q) - xin(m)
    s0 = 0.0_dp
    s1 = 0.0_dp
    do j = 1, p1
        if (j == m) cycle
        inv_dx = 1.0_dp/(xiq(q) - xin(j))
        tj = w(j)*inv_dx
        uj = tj*inv_dx
        t(j) = tj
        u(j) = uj
        s0 = s0 + tj
        s1 = s1 + uj
    end do
    wm = w(m)
    inv_d = 1.0_dp/(wm + dm*s0)
    inv_d2 = inv_d*inv_d
    dm2 = dm*dm
    do j = 1, p1
        if (j == m) then
            phihq(q, j) = wm*inv_d
            dphihq(q, j) = -wm*(s0 - dm*s1)*inv_d2
        else
            phihq(q, j) = (dm*t(j))*inv_d
            dphihq(q, j) = (wm*(t(j) - dm*u(j)) &
                + dm2*(t(j)*s1 - u(j)*s0))*inv_d2
        end if
    end do
end do
end subroutine

real(dp) pure function ddphih(xin, n, xi)
! For debugging purposes only
! "d^2 phi hat": 2nd derivative of nth Lagrange polynomial with nodes 'xin' at
! point 'xi'. 2nd derivates have delta functions at element boundaries and cannot
! be used in Finite Element basis.
real(dp), intent(in) :: xin(:) ! polynomial nodes
integer, intent(in) :: n       ! polynomial index
real(dp), intent(in) :: xi     ! point at which to evaluate dphih
real(dp) :: term
real(dp) :: tmp(size(xin))
integer :: i, j, k
do i = 1, size(xin)
    if (i==n) cycle
    tmp(i) = (xi-xin(i))/(xin(n)-xin(i))
end do
! compute derivative of nth polynomial
ddphih = 0
do k = 1, size(xin)
    if (k == n) cycle
    do j = 1, size(xin)
        if (j == k .or. j == n) cycle
        term = 1 / ((xin(n)-xin(j))*(xin(n)-xin(k)))
        do i = 1, size(xin)
            if (i==n .or. i==j .or. i==k) cycle
            term = term * tmp(i)
        end do
        ddphih = ddphih + term
    end do
end do
end function

real(dp) function sum_neumaier(a) result(s)
! Bit-for-bit reproducible compensated sum. repro_sum is bind(C), so this
! wrapper is not pure.
real(dp), intent(in) :: a(:)
s = repro_sum(a)
end function

real(dp) function integrate(xe, wtq, uq) result(r)
! Computes the integral of the function 'uq' given at quadrature points
real(dp), intent(in) :: xe(:), wtq(:), uq(:,:)
real(dp) :: jac
real(dp) :: elem(size(xe)-1)
integer :: e, ne
ne = size(xe) - 1
do e = 1, ne
    jac = (xe(e+1) - xe(e))/2
    elem(e) = repro_sum(uq(:, e)*wtq*jac)
end do
r = repro_sum(elem)
end function

real(dp) function integrate2(xe, xiq, xiq_gj, wtq, wtq_gj, zeta, uq) result(r)
! Computes the integral of the function 'uq' given at quadrature points
! xiq_gj are Gauss-Jacobi quadrature points for the first element
! xiq are Gauss-Legendre quadrature points for the rest
real(dp), intent(in) :: xe(:), xiq(:), xiq_gj(:), wtq(:), wtq_gj(:), uq(:,:), zeta
real(dp) :: jac
real(dp) :: elem(size(xe)-1)
real(dp) :: term(size(uq, 1))
integer :: e, ne, nq
ne = size(xe) - 1
nq = size(uq, 1)
if (size(xiq) /= nq .or. size(wtq) /= nq) &
    error stop "integrate2: quadrature length does not match uq"
do e = 1, ne
    jac = (xe(e+1) - xe(e))/2
    if (e == 1 .and. zeta > -1) then
        term = uq(:, e)*((xiq_gj + 1)*jac)**(-zeta)*jac**zeta*wtq_gj*jac
    else
        term = uq(:, e)*wtq*jac
    end if
    elem(e) = repro_sum(term)
end do
r = repro_sum(elem)
end function

end module
