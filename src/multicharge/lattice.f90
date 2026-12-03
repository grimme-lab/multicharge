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

!> @file multicharge/lattice.f90
!> Provides cutoff-based lattice translations for pair lattice sums

!> Lattice translations covering all periodic images of a pair within a cutoff
module multicharge_lattice
   use mctc_cutoff, only : get_inverse_metric, get_lattice_points, reduce_basis
   use mctc_env, only : error_type, wp
   use mctc_io, only : structure_type
   implicit none
   private

   public :: get_pair_extent, get_cutoff_trans


contains


!> Longest pair displacement projected onto the periodic subspace.
!> The perpendicular part of a pair vector v is orthogonal to every lattice
!> translation T, so |v + T| <= rcut implies |T| <= rcut + |v_par|.
subroutine get_pair_extent(mol, rmax, error)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Longest projected pair displacement
   real(wp), intent(out) :: rmax

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer :: iat, jat
   real(wp) :: lat(3, 3), ginv(3, 3), proj(3, 3), vec(3), rmax2

   rmax = 0.0_wp
   call get_inverse_metric(mol%periodic, mol%lattice, lat, ginv, error)
   if (allocated(error)) return

   ! Orthogonal projector onto the span of the periodic lattice vectors
   proj(:, :) = matmul(lat, matmul(ginv, transpose(lat)))

   rmax2 = 0.0_wp
   !$omp parallel do default(none) schedule(runtime) &
   !$omp shared(mol, proj) private(iat, jat, vec) &
   !$omp reduction(max:rmax2)
   do iat = 1, mol%nat
      do jat = 1, iat - 1
         vec = matmul(proj, mol%xyz(:, jat) - mol%xyz(:, iat))
         rmax2 = max(rmax2, dot_product(vec, vec))
      end do
   end do
   !$omp end parallel do
   rmax = sqrt(rmax2)

end subroutine get_pair_extent


!> Lattice translations within a cutoff sphere, generated from the reduced basis
pure subroutine get_cutoff_trans(periodic, lattice, rcut, trans, error)

   !> Periodicity mask along each lattice axis (1-element or 3-element)
   logical, intent(in) :: periodic(:)

   !> Lattice vectors
   real(wp), intent(in) :: lattice(:, :)

   !> Cutoff radius of the translations
   real(wp), intent(in) :: rcut

   !> Lattice translations within the cutoff, including the origin
   real(wp), allocatable, intent(out) :: trans(:, :)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer :: itr
   real(wp) :: lat(3, 3), ginv(3, 3)
   real(wp), allocatable :: tmp(:, :)

   call get_inverse_metric(periodic, lattice(:3, :3), lat, ginv, error)
   if (allocated(error)) return

   ! A shorter, more orthogonal basis gives a tighter box around the sphere
   call reduce_basis(lat)
   call get_lattice_points(periodic, lat, rcut, tmp, error)
   if (allocated(error)) return

   trans = tmp(:, pack([(itr, itr = 1, size(tmp, 2))], norm2(tmp, dim=1) <= rcut))

end subroutine get_cutoff_trans


end module multicharge_lattice
