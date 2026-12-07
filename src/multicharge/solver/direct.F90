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

!> @file multicharge/solver/direct.F90
!> Provides implementation of the direct solver using LAPACK
!> for symmetric indefinite systems

#ifndef IK
#define IK i4
#endif

!> Direct linear system solver
module multicharge_solver_direct
   use, intrinsic :: iso_fortran_env, only : output_unit
   use mctc_env, only : error_type, fatal_error, wp, ik => IK
   use multicharge_blas, only : symv
   use multicharge_lapack, only : sytrf, sytri, sytrs
   use multicharge_solver_type, only : mchrg_solver_input, mchrg_solver_type
   implicit none
   private

   public :: direct_solver, direct_input, new_direct_solver


   !> Input configuration for the direct solver
   type, extends(mchrg_solver_input) :: direct_input
      !> Output verbosity
      integer, allocatable :: verbosity
      !> Output unit
      integer, allocatable :: unit
   end type direct_input

   !> Direct LAPACK solver for symmetric indefinite systems
   type, extends(mchrg_solver_type) :: direct_solver
      !> Output verbosity
      integer :: verbosity
      !> Output unit
      integer :: unit
   contains
      !> Solve the linear system directly
      procedure :: solve
   end type direct_solver

   !> Default verbosity level
   integer, parameter :: verbosity_def = 0


contains


!> Construct a direct solver from its input configuration
subroutine new_direct_solver(self, input)

   !> Direct solver instance
   class(direct_solver), intent(out) :: self

   !> Direct solver configuration
   type(direct_input), intent(in) :: input

   self%need_pos_def = .false.

   if (allocated(input%verbosity)) then
      self%verbosity = input%verbosity
   else
      self%verbosity = verbosity_def
   end if

   if (allocated(input%unit)) then
      self%unit = input%unit
   else
      self%unit = output_unit
   end if

end subroutine new_direct_solver


!> Solve a dense symmetric linear system using LAPACK
subroutine solve(self, amat, xvec, vrhs, error, ainv)

   !> Direct solver instance
   class(direct_solver), intent(in) :: self

   !> Symmetric coefficient matrix
   real(wp), intent(in) :: amat(:, :)

   !> Right-hand side vector
   real(wp), intent(in) :: xvec(:)

   !> Solution vector
   real(wp), intent(out), contiguous :: vrhs(:)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Inverse coefficient matrix
   real(wp), intent(out), optional :: ainv(:, :)

   integer :: ic, jc, ndim
   integer(ik) :: info
   integer(ik), allocatable :: ipiv(:)
   real(wp), allocatable :: invmat(:, :)

   if (self%verbosity > 0) then
      write(self%unit, "(a)") "Using Direct Solver"
      write(self%unit, "(a)")
   end if

   ndim = size(amat, 1)
   allocate(ipiv(ndim))
   invmat = amat
   vrhs(:) = xvec

   ! Factorize the coefficient matrix
   call sytrf(invmat, ipiv, info=info, uplo="l")
   if (info /= 0) then
      call fatal_error(error, "Bunch-Kaufman factorization failed.")
      return
   end if

   if (present(ainv)) then
      ! Inverted matrix is needed for coupled-perturbed equations
      call sytri(invmat, ipiv, info=info, uplo="l")
      if (info /= 0) then
         call fatal_error(error, "Inversion of factorized matrix failed.")
         return
      end if
      ! Solve the linear system
      call symv(invmat, xvec, vrhs, uplo="l")
      do ic = 1, ndim
         do jc = ic + 1, ndim
            invmat(ic, jc) = invmat(jc, ic)
         end do
      end do
      ainv(:, :) = invmat
   else
      ! Solve the linear system
      call sytrs(invmat, vrhs, ipiv, info=info, uplo="l")
      if (info /= 0) then
         call fatal_error(error, "Solution of linear system failed.")
         return
      end if
   end if

end subroutine solve


end module multicharge_solver_direct
