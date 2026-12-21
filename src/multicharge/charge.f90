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

!> @file multicharge/charge.f90
!> Contains functions to calculate the partial charges with and without
!> separate charge model setup

!> Interface to the charge models
module multicharge_charge
   use, intrinsic :: iso_fortran_env, only : output_unit
   use mctc_cutoff, only : get_lattice_points
   use mctc_env, only : error_type, fatal_error, wp
   use mctc_io, only : structure_type
   use multicharge_model_cache, only : mchrg_cache
   use multicharge_model_type, only : mchrg_model_type
   use multicharge_param, only : new_eeq2019_model, new_eeqbc2025_model
   use multicharge_solver_direct, only : direct_solver, new_direct_solver, &
      & direct_input
   implicit none
   private

   public :: get_charges, get_eeq_charges, get_eeqbc_charges, &
      & add_charge_gradient, add_charge_hessian


contains


!> Classical electronegativity equilibration charges
subroutine get_charges(mchrg_model, mol, error, qvec, dqdr, dqdL, cache, hessian)

   !> Multicharge model
   class(mchrg_model_type), intent(in) :: mchrg_model

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Atomic partial charges
   real(wp), intent(out), contiguous :: qvec(:)

   !> Derivative of the partial charges w.r.t. the Cartesian coordinates
   real(wp), intent(out), contiguous, optional :: dqdr(:, :, :)

   !> Derivative of the partial charges w.r.t. strain deformations
   real(wp), intent(out), contiguous, optional :: dqdL(:, :, :)

   !> Cache for add_charge_gradient and add_charge_hessian, discarded on entry
   type(mchrg_cache), intent(inout), optional, target :: cache

   !> Keep the charge response in the cache for add_charge_hessian, default false
   logical, intent(in), optional :: hessian

   type(mchrg_cache), target :: local_cache
   type(mchrg_cache), pointer :: ptr
   logical :: keep_response, qcp
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: dqdr_resp(:, :, :), dqdL_resp(:, :, :)
   type(direct_solver) :: solver

   if (present(dqdr) .neqv. present(dqdL)) then
      call fatal_error(error, "Charge derivatives require both dqdr and dqdL")
      return
   end if

   keep_response = .false.
   if (present(hessian)) keep_response = hessian
   if (keep_response .and. .not. present(cache)) then
      call fatal_error(error, "Charge Hessian requires a cache to keep the response")
      return
   end if

   call new_direct_solver(solver, direct_input())

   if (present(cache)) then
      ! Discard state retained from an earlier call
      call cache%reset()
      ptr => cache
   else
      ptr => local_cache
   end if

   ! The charge gradient only needs the solved charges, the charge Hessian
   ! needs the full inverse and the Cartesian response
   qcp = keep_response .or. present(dqdr)

   call get_lattice_points(mol%periodic, mol%lattice, &
      & mchrg_model%ncoord%cutoff, trans, error)
   if (allocated(error)) return

   call mchrg_model%update(mol, error, ptr, trans, qcp=qcp)
   if (allocated(error)) return

   call mchrg_model%solve(mol, solver, ptr, error, qvec=qvec, unit=output_unit)
   if (allocated(error)) return

   if (qcp) then
      allocate(dqdr_resp(3, mol%nat, mol%nat), dqdL_resp(3, 3, mol%nat))
      call mchrg_model%get_charge_response(mol, solver, ptr, error, &
         & dqdr_resp, dqdL_resp)
      if (allocated(error)) return

      if (present(dqdr)) then
         dqdr(:, :, :) = dqdr_resp
         dqdL(:, :, :) = dqdL_resp
      end if
      if (keep_response) call move_alloc(dqdr_resp, cache%dqdr)
   end if

end subroutine get_charges


!> Add sum_i weights(i) dq_i/dR and dq_i/dL using the cache from get_charges
subroutine add_charge_gradient(mchrg_model, mol, error, weights, gradient, &
   & sigma, cache)

   !> Multicharge model
   class(mchrg_model_type), intent(in) :: mchrg_model

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Atomic weights contracted with the first charge response
   real(wp), intent(in) :: weights(:)

   !> Cartesian gradient, the weighted first response is added to it
   real(wp), intent(inout) :: gradient(:, :)

   !> Strain derivative, the weighted first response is added to it
   real(wp), intent(inout) :: sigma(:, :)

   !> Cache retained by get_charges
   type(mchrg_cache), intent(inout) :: cache

   type(direct_solver) :: solver

   call new_direct_solver(solver, direct_input())

   call mchrg_model%get_external_gradient(mol, solver, cache, error, &
      & weights, gradient, sigma)

end subroutine add_charge_gradient


!> Add sum_i weights(i) d2q_i/dR2 using the cache from get_charges with hessian
subroutine add_charge_hessian(mchrg_model, mol, error, weights, hessian, cache)

   !> Multicharge model
   class(mchrg_model_type), intent(in) :: mchrg_model

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Atomic weights contracted with the second charge response
   real(wp), intent(in) :: weights(:)

   !> Cartesian Hessian matrix
   real(wp), intent(inout) :: hessian(:, :)

   !> Cache retained by get_charges with hessian
   type(mchrg_cache), intent(inout) :: cache

   call mchrg_model%add_charge_hessian(mol, error, weights, hessian, cache)

end subroutine add_charge_hessian


!> Obtain charges from electronegativity equilibration model
subroutine get_eeq_charges(mol, error, qvec, dqdr, dqdL)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Atomic partial charges
   real(wp), intent(out), contiguous :: qvec(:)

   !> Derivative of the partial charges w.r.t. the Cartesian coordinates
   real(wp), intent(out), contiguous, optional :: dqdr(:, :, :)

   !> Derivative of the partial charges w.r.t. strain deformations
   real(wp), intent(out), contiguous, optional :: dqdL(:, :, :)

   class(mchrg_model_type), allocatable :: eeq_model

   call new_eeq2019_model(mol, eeq_model, error)
   if (allocated(error)) return

   call get_charges(eeq_model, mol, error, qvec, dqdr, dqdL)

end subroutine get_eeq_charges


!> Obtain charges from bond capacity electronegativity equilibration model
subroutine get_eeqbc_charges(mol, error, qvec, dqdr, dqdL)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Atomic partial charges
   real(wp), intent(out), contiguous :: qvec(:)

   !> Derivative of the partial charges w.r.t. the Cartesian coordinates
   real(wp), intent(out), contiguous, optional :: dqdr(:, :, :)

   !> Derivative of the partial charges w.r.t. strain deformations
   real(wp), intent(out), contiguous, optional :: dqdL(:, :, :)

   class(mchrg_model_type), allocatable :: eeqbc_model

   call new_eeqbc2025_model(mol, eeqbc_model, error)
   if (allocated(error)) return

   call get_charges(eeqbc_model, mol, error, qvec, dqdr, dqdL)

end subroutine get_eeqbc_charges


end module multicharge_charge
