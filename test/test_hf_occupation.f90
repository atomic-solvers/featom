program test_hf_occupation
! In Mg the 3s state comes after 2p in the list of occupations but has a lower l.
! The energies must be in the same order as the occupations they are summed with.
use types, only: dp
use mesh, only: meshexp
use hf, only: solve_hf_schroed
use feutils, only: get_parent_quad_pts_wts
implicit none

integer, parameter :: Z = 12, p = 16, Ne = 8, Nq = 64
! Roothaan-Hartree-Fock energy, Bunge et al., At. Data Nucl. Data Tables 53, 113
real(dp), parameter :: Etot_ref = -199.6146361_dp
real(dp) :: xiq(Nq), wtq(Nq), Etot
real(dp), allocatable :: energies(:), V(:, :)
integer :: DOFs

call get_parent_quad_pts_wts(1, Nq, xiq, wtq)
allocate(V(Nq, Ne))
call solve_hf_schroed(Z, p, xiq, wtq, meshexp(0._dp, 40._dp, 200._dp, Ne), &
    1e-8_dp, energies, Etot, V, DOFs)
print "(a,2f14.6)", "Mg total energy, reference: ", Etot, Etot_ref
print "(a,4f12.6)", "1s, 2s, 2p, 3s: ", energies
if (.not. (energies(3) < energies(4))) error stop "2p and 3s are swapped"
! The density comes from Slater exchange, so the energies only agree roughly
if (.not. (abs(Etot - Etot_ref) < 0.1_dp)) error stop "total energy"
end program
