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

!> @file multicharge/solver/type.f90
!> Provides a general base class for the linear system solvers

!> Base types for the linear system solvers
module multicharge_solver_type
   use mctc_env, only : error_type, wp
   implicit none
   private

   public :: mchrg_solver_type, mchrg_solver_input


   !> Abstract base type for multicharge solvers
   type, abstract :: mchrg_solver_type
      !> Whether the solver requires the unconstrained systems instead of the bordered one
      logical :: need_uncons = .false.
      !> Output verbosity
      integer :: verbosity
      !> Output unit
      integer :: unit
   contains
      !> Solve the linear system
      procedure(solve), deferred :: solve
   end type mchrg_solver_type


   abstract interface
      !> Solve the linear system of equations
      subroutine solve(self, amat, xvec, vrhs, error, ainv)
         import :: mchrg_solver_type, error_type, wp

         !> Solver instance
         class(mchrg_solver_type), intent(in) :: self

         !> Coefficient matrix, its leading size(xvec) block is solved
         real(wp), intent(in), contiguous :: amat(:, :)

         !> Right-hand side vector
         real(wp), intent(in) :: xvec(:)

         !> Solution vector
         real(wp), intent(out), contiguous :: vrhs(:)

         !> Error handling
         type(error_type), allocatable, intent(out) :: error

         !> Inverse matrix
         real(wp), intent(out), optional :: ainv(:, :)
      end subroutine solve
   end interface


   !> Abstract base type for solver configuration
   type, abstract :: mchrg_solver_input
      !> Output verbosity
      integer, allocatable :: verbosity
      !> Output unit
      integer, allocatable :: unit
   end type mchrg_solver_input


end module multicharge_solver_type
