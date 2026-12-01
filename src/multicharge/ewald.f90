! This file is part of multicharge.
! SPDX-Identifier: Apache-2.0
!
! Licensed under the Apache License, Version 2.0 (the "License");
! you may not use this file except in compliance with the License.
! You may obtain a copy of the License at
!
!     http://www.apache.org/licenses/LICENSE-2.0
!
! Unless required by applicable law or agreed to in writing, software
! distributed under the License is distributed on an "AS IS" BASIS,
! WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
! See the License for the specific language governing permissions and
! limitations under the License.

!> @dir multicharge/ewald
!> Contains the 1D, 2D, and 3D periodic Ewald summation implementations
!>
!> The 1D and 2D Ewald decompositions follow:
!> - F. Nestler and D. Potts, *Fast Ewald summation under 2d- and 1d-periodic
!>   boundary conditions based on NFFTs*, Proc. Sampling Theory and Applications
!>   (SampTA), 329-332 (2013).
!> - F. Nestler, M. Pippig, and D. Potts, *Fast Ewald summation based on NFFT with
!>   mixed periodicity*, J. Comput. Phys. **285**, 280-315 (2015),
!>   DOI: [10.1016/j.jcp.2014.12.052](https://dx.doi.org/10.1016/j.jcp.2014.12.052).
!> This implementation evaluates their 1D and 2D Ewald formulations by direct
!> lattice summation within tolerance-derived cutoff spheres.

!> @file multicharge/ewald.f90
!> Provides the periodic Ewald summation interface

!> Ewald splitting parameter, lattice translations and reciprocal-space kernels
!> for 1D, 2D, and 3D periodic boundary conditions
module multicharge_ewald
   use mctc_env, only : error_type, wp
   use mctc_io, only : structure_type
   use mctc_wignerseitz, only : wignerseitz_cell
   use multicharge_ewald_cutoff, only : build_ewald_trans, compute_alpha, &
      & get_alpha, get_ewald_geometry
   use multicharge_ewald_pbc1d, only : get_amat_rec_1d, get_damat_rec_1d, &
      & get_hess_rec_1d
   use multicharge_ewald_pbc2d, only : get_amat_rec_2d, get_damat_rec_2d, &
      & get_hess_rec_2d
   use multicharge_ewald_pbc3d, only : get_rec_weights, get_amat_rec_3d, &
      & get_damat_rec_3d, get_hess_rec_3d
   implicit none
   private

   public :: ewald_data, ewald_work, get_alpha, get_ewald_setup
   public :: prepare_amat_rec, prepare_damat_rec, prepare_hess_rec
   public :: get_amat_rec, get_damat_rec, get_hess_rec

   !> Geometry and translations, valid until the next structure update.
   type :: ewald_data

      !> Number of active periodic dimensions; zero for nonperiodic structures
      integer :: ndim = 0

      !> Length (1D), area (2D), or volume (3D)
      real(wp) :: measure = 0.0_wp

      !> Unit wire direction (1D) or slab normal (2D)
      real(wp) :: axis_vec(3) = 0.0_wp

      !> Ewald splitting parameter
      real(wp) :: alpha = 0.0_wp

      !> Direct-space lattice translations
      real(wp), allocatable :: dtrans(:, :)

      !> Half-space reciprocal lattice vectors
      real(wp), allocatable :: rtrans(:, :)

   end type ewald_data

   !> Per-evaluation reciprocal-space workspace
   type :: ewald_work
      private

      !> Scalar 3D reciprocal-space weights
      real(wp), allocatable :: weight(:)

      !> 3D reciprocal-space strain tensors
      real(wp), allocatable :: strain(:, :, :)

      !> 3D reciprocal-space Hessian tensors
      real(wp), allocatable :: hess(:, :, :)

   end type ewald_work

   real(wp), parameter :: zero(3) = 0.0_wp


contains


!> Prepare periodic Ewald geometry, splitting parameter, and converged lattice translations
subroutine get_ewald_setup(mol, wsc, gam, ewald, error)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Wigner-Seitz cell images of all pairs
   type(wignerseitz_cell), intent(in) :: wsc

   !> Smallest Gaussian charge exponent of all pairs
   real(wp), intent(in) :: gam

   !> Prepared periodic Ewald geometry and lattice translations
   type(ewald_data), intent(out) :: ewald

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   logical :: mask(3)
   integer :: iat, jat, img
   real(wp) :: red_lat(3, 3), rec_lat(3, 3), vec(3), v_par(3), r2, rmax2

   call get_ewald_geometry(mol%lattice, mask, ewald%ndim, ewald%measure, &
      & ewald%axis_vec, red_lat, rec_lat, error, mol%periodic)
   if (allocated(error)) return

   ewald%alpha = compute_alpha(ewald%ndim, ewald%measure)

   ! Longest pair displacement projected onto the periodic subspace.
   ! Perpendicular separation is orthogonal to every lattice translation T,
   ! so |v + T| <= rcut implies |T| <= rcut + |v_par|.
   rmax2 = 0.0_wp
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(mol, wsc, ewald) private(iat, jat, img, vec, v_par, r2) &
   !$omp reduction(max:rmax2)
   do iat = 1, mol%nat
      do jat = 1, mol%nat
         do img = 1, wsc%nimg(jat, iat)
            vec = mol%xyz(:, jat) - mol%xyz(:, iat) &
               & + wsc%trans(:, wsc%tridx(img, jat, iat))
            select case (ewald%ndim)
            case (1)
               r2 = dot_product(vec, ewald%axis_vec)**2
            case (2)
               v_par = vec - dot_product(vec, ewald%axis_vec) * ewald%axis_vec
               r2 = dot_product(v_par, v_par)
            case default
               r2 = dot_product(vec, vec)
            end select
            rmax2 = max(rmax2, r2)
         end do
      end do
   end do
   !$omp end parallel do

   call build_ewald_trans(mask, ewald%ndim, ewald%measure, red_lat, rec_lat, &
      & ewald%alpha, gam, sqrt(rmax2), ewald%dtrans, ewald%rtrans, error)

end subroutine get_ewald_setup


!> Prepare reciprocal workspace and self-potential for Coulomb matrix assembly
pure subroutine prepare_amat_rec(ewald, work, rself)

   !> Prepared periodic Ewald geometry and lattice translations
   type(ewald_data), intent(in) :: ewald

   !> Per-evaluation reciprocal-space workspace
   type(ewald_work), intent(out) :: work

   !> Reciprocal-space self-potential at zero displacement
   real(wp), intent(out) :: rself

   if (ewald%ndim == 3) then
      call get_rec_weights(ewald%measure, ewald%alpha, ewald%rtrans, &
         & weight=work%weight)
      rself = sum(work%weight)
   else
      call get_amat_rec(ewald, work, zero, rself)
   end if

end subroutine prepare_amat_rec


!> Prepare reciprocal workspace and self-strain for derivative assembly
pure subroutine prepare_damat_rec(ewald, work, ds_self)

   !> Prepared periodic Ewald geometry and lattice translations
   type(ewald_data), intent(in) :: ewald

   !> Per-evaluation reciprocal-space workspace
   type(ewald_work), intent(out) :: work

   !> Reciprocal-space self-strain tensor at zero displacement
   real(wp), intent(out) :: ds_self(3, 3)

   real(wp) :: dg(3)

   if (ewald%ndim == 3) then
      call get_rec_weights(ewald%measure, ewald%alpha, ewald%rtrans, &
         & weight=work%weight, strain=work%strain)
      ds_self = sum(work%strain, dim=3)
   else
      call get_damat_rec(ewald, work, zero, dg, ds_self)
   end if

end subroutine prepare_damat_rec


!> Prepare reciprocal workspace for Hessian assembly
pure subroutine prepare_hess_rec(ewald, work)

   !> Prepared periodic Ewald geometry and lattice translations
   type(ewald_data), intent(in) :: ewald

   !> Per-evaluation reciprocal-space workspace
   type(ewald_work), intent(out) :: work

   if (ewald%ndim == 3) then
      call get_rec_weights(ewald%measure, ewald%alpha, ewald%rtrans, &
         & hess=work%hess)
   end if

end subroutine prepare_hess_rec


!> Reciprocal-space Coulomb matrix element contribution
pure subroutine get_amat_rec(ewald, work, rij, amat)

   !> Prepared periodic Ewald geometry and lattice translations
   type(ewald_data), intent(in) :: ewald

   !> Prepared reciprocal-space workspace
   type(ewald_work), intent(in) :: work

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Reciprocal-space Coulomb matrix element contribution
   real(wp), intent(out) :: amat

   select case (ewald%ndim)
   case (1)
      call get_amat_rec_1d(rij, ewald%alpha, ewald%measure, ewald%axis_vec, &
         & ewald%rtrans, amat)
   case (2)
      call get_amat_rec_2d(rij, ewald%alpha, ewald%measure, ewald%axis_vec, &
         & ewald%rtrans, amat)
   case (3)
      call get_amat_rec_3d(rij, ewald%rtrans, work%weight, amat)
   case default
      amat = 0.0_wp
   end select

end subroutine get_amat_rec


!> Reciprocal-space position and strain derivative contributions
pure subroutine get_damat_rec(ewald, work, rij, dg, ds)

   !> Prepared periodic Ewald geometry and lattice translations
   type(ewald_data), intent(in) :: ewald

   !> Prepared reciprocal-space workspace
   type(ewald_work), intent(in) :: work

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Position derivative contribution
   real(wp), intent(out) :: dg(3)

   !> Strain derivative contribution
   real(wp), intent(out) :: ds(3, 3)

   select case (ewald%ndim)
   case (1)
      call get_damat_rec_1d(rij, ewald%alpha, ewald%measure, ewald%axis_vec, &
         & ewald%rtrans, dg, ds)
   case (2)
      call get_damat_rec_2d(rij, ewald%alpha, ewald%measure, ewald%axis_vec, &
         & ewald%rtrans, dg, ds)
   case (3)
      call get_damat_rec_3d(rij, ewald%rtrans, work%weight, work%strain, dg, ds)
   case default
      dg = 0.0_wp
      ds = 0.0_wp
   end select

end subroutine get_damat_rec


!> Reciprocal-space pair Hessian block contribution
pure subroutine get_hess_rec(ewald, work, rij, rbox)

   !> Prepared periodic Ewald geometry and lattice translations
   type(ewald_data), intent(in) :: ewald

   !> Prepared reciprocal-space workspace
   type(ewald_work), intent(in) :: work

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Reciprocal-space Hessian block
   real(wp), intent(out) :: rbox(3, 3)

   select case (ewald%ndim)
   case (1)
      call get_hess_rec_1d(rij, ewald%alpha, ewald%measure, ewald%axis_vec, &
         & ewald%rtrans, rbox)
   case (2)
      call get_hess_rec_2d(rij, ewald%alpha, ewald%measure, ewald%axis_vec, &
         & ewald%rtrans, rbox)
   case (3)
      call get_hess_rec_3d(rij, ewald%rtrans, work%hess, rbox)
   case default
      rbox = 0.0_wp
   end select

end subroutine get_hess_rec


end module multicharge_ewald
