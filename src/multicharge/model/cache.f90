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

!> @file multicharge/model/cache.f90
!> Contains the cache container for mutable data of the charge models

!> Cache for charge models
module multicharge_model_cache
   use mctc_env, only : wp
   use mctc_wignerseitz, only : wignerseitz_cell
   use multicharge_ewald, only : ewald_data
   implicit none
   private

   public :: mchrg_cache


   !> Cache for the charge model
   type :: mchrg_cache

      !> Coordination number array
      real(wp), allocatable :: cn(:)

      !> Wigner-Seitz cell
      type(wignerseitz_cell) :: wsc

      !> Geometry and lattice translations for periodic Ewald summation (EEQ)
      type(ewald_data) :: ewald

      !> Lattice translations within the coordination number cutoff, from update (EEQ-BC)
      real(wp), allocatable :: dtrans(:, :)

      !> Local charges
      real(wp), allocatable :: qloc(:)

      !> Full Maxwell capacitance matrix
      real(wp), allocatable :: cmat(:, :)

      !> Store tmp array from xvec calculation for reuse
      real(wp), allocatable :: xtmp(:)

      !> Coulomb matrix
      real(wp), allocatable :: amat(:, :)

      !> Inverse of amat
      real(wp), allocatable :: ainv(:, :)

      !> Solution of the ES equation
      real(wp), allocatable :: vrhs(:)

      !> Coordination number gradient w.r.t the positions
      real(wp), allocatable :: dcndr(:, :, :)

      !> Coordination number gradient w.r.t the lattice vectors
      real(wp), allocatable :: dcndL(:, :, :)

      !> Local charge derivatives w.r.t positions
      real(wp), allocatable :: dqlocdr(:, :, :)

      !> Local charge derivatives w.r.t lattice vectors
      real(wp), allocatable :: dqlocdL(:, :, :)

      !> Derivative of Maxwell capacitance matrix w.r.t positions
      real(wp), allocatable :: dcdr(:, :, :)

      !> Derivative of Maxwell capacitance matrix w.r.t lattice vectors
      real(wp), allocatable :: dcdL(:, :, :)

      !> Charge derivatives w.r.t positions retained for the charge Hessian
      real(wp), allocatable :: dqdr(:, :, :)

      !> Logical flag for gradient calculation
      logical :: grad = .false.

   end type mchrg_cache

end module multicharge_model_cache
