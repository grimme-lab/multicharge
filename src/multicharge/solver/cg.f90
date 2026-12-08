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

!> @file multicharge/solver/cg.f90
!> Provides implementation of the preconditioned conjugate gradient solver
!> for linear systems of equations

!> Preconditioned conjugate gradient solver
module multicharge_solver_cg
   use, intrinsic :: iso_fortran_env, only : output_unit
   use mctc_env, only : error_type, fatal_error, wp
   use multicharge_blas, only : axpy, dot, scal, symv
   use multicharge_solver_type, only : mchrg_solver_input, mchrg_solver_type
   implicit none
   private

   public :: cg_solver, new_cg_solver, cg_input


   !> Input configuration for the preconditioned conjugate gradient solver
   type, extends(mchrg_solver_input) :: cg_input
      !> Maximum number of iterations
      integer, allocatable :: cgmiter
      !> Convergence tolerance
      real(wp), allocatable :: cgtol
      !> Accuracy scaling the default tolerance
      real(wp), allocatable :: accuracy
      !> Output verbosity
      integer, allocatable :: verbosity
      !> Output unit
      integer, allocatable :: unit
   end type cg_input

   !> Conjugate gradient solver with a Jacobi preconditioner
   type, extends(mchrg_solver_type) :: cg_solver
      !> Maximum number of iterations
      integer :: cgmiter
      !> Convergence tolerance
      real(wp) :: cgtol
      !> Output verbosity
      integer :: verbosity
      !> Output unit
      integer :: unit
   contains
      !> Solve the linear system iteratively
      procedure :: solve
   end type cg_solver

   !> Default maximum number of iterations
   integer, parameter :: cgmiter_def = 1000

   !> Default convergence tolerance
   real(wp), parameter :: cgtol_def = 1.0e-12_wp

   !> Default output verbosity
   integer, parameter :: verbosity_def = 0


contains


!> Construct a conjugate gradient solver from its input configuration
subroutine new_cg_solver(self, input, error)

   !> Conjugate gradient solver instance
   class(cg_solver), intent(out) :: self

   !> Conjugate gradient solver configuration
   type(cg_input), intent(in) :: input

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   self%need_pos_def = .true.

   if (allocated(input%cgmiter)) then
      self%cgmiter = input%cgmiter
   else
      self%cgmiter = cgmiter_def
   end if
   if (self%cgmiter <= 0) then
      call fatal_error(error, "Maximal number of CG iterations must be positive.")
      return
   end if

   if (allocated(input%cgtol)) then
      self%cgtol = input%cgtol
   else if (allocated(input%accuracy)) then
      self%cgtol = cgtol_def * input%accuracy
   else
      self%cgtol = cgtol_def
   end if
   if (.not. self%cgtol > 0.0_wp) then
      call fatal_error(error, "CG convergence tolerance must be positive.")
      return
   end if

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

end subroutine new_cg_solver


!> Solve a linear system with the Jacobi-preconditioned CG method
subroutine solve(self, amat, xvec, vrhs, error, ainv)

   !> Conjugate gradient solver instance
   class(cg_solver), intent(in) :: self

   !> Symmetric positive-definite coefficient matrix
   real(wp), intent(in) :: amat(:, :)

   !> Right-hand side vector
   real(wp), intent(in) :: xvec(:)

   !> Solution vector
   real(wp), intent(out), contiguous :: vrhs(:)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Inverse matrix, not available for the iterative solver
   real(wp), intent(out), optional :: ainv(:, :)

   integer :: it, ic, ndim
   logical :: converged
   real(wp) :: tol_square, xvecnorm, resnorm, rel_resnorm
   real(wp) :: denom, step, updfact, resdot_old, resdot_new
   real(wp), allocatable :: prec(:), dir(:), res(:), precres(:), adir(:)

   if (present(ainv)) then
      call fatal_error(error, &
         & "The inverse matrix cannot be calculated using an iterative solver.")
      return
   end if

   ndim = size(xvec)
   allocate(prec(ndim), res(ndim), dir(ndim), precres(ndim), adir(ndim))

   ! Jacobi preconditioner
   do ic = 1, ndim
      prec(ic) = 1.0_wp / (amat(ic, ic) + tiny(1.0_wp))
   end do

   ! Jacobi initial guess
   vrhs(:) = prec * xvec

   ! Initial residual and preconditioned residual
   call symv(amat, vrhs, adir)
   res(:) = xvec - adir
   precres(:) = prec * res
   dir(:) = precres

   ! Converge the residual relative to the right-hand side
   xvecnorm = norm2(xvec)
   resnorm = norm2(res)

   if (xvecnorm > 0.0_wp) then
      rel_resnorm = resnorm / xvecnorm
      converged = resnorm / xvecnorm <= self%cgtol
   else
      ! Exactly zero RHS: the zero initial guess is already a solution
      converged = resnorm == 0.0_wp
      rel_resnorm = resnorm
   end if

   resdot_old = dot(res, precres)
   call print_cg_header(self%unit, self%verbosity, self%cgmiter, self%cgtol)

   it = 0
   do while (.not. converged)
      it = it + 1
      if (it > self%cgmiter) then
         call fatal_error(error, "CG did not converge within max iterations.")
         return
      end if

      call symv(amat, dir, adir)

      ! Non-positive curvature breaks down the iteration
      denom = dot(dir, adir)
      if (.not. denom > 0.0_wp) then
         call fatal_error(error, "CG breakdown: non-positive curvature, "//&
            & "the coefficient matrix is not positive definite.")
         return
      end if

      ! Update solution and residual along the search direction
      step = resdot_old / denom
      call axpy(xvec=dir, yvec=vrhs, alpha=step)
      call axpy(xvec=adir, yvec=res, alpha=-step)

      resnorm = norm2(res)
      if (xvecnorm > 0.0_wp) then
         rel_resnorm = resnorm / xvecnorm
         converged = rel_resnorm <= self%cgtol
      else
         converged = resnorm == 0.0_wp
         rel_resnorm = resnorm
      end if
      call print_cg_iteration(self%unit, self%verbosity, it, resnorm, step, &
         & rel_resnorm)
      if (converged) exit

      ! Update the search direction with the preconditioned residual
      precres(:) = prec * res
      resdot_new = dot(res, precres)
      updfact = resdot_new / (resdot_old + tiny(1.0_wp))
      resdot_old = resdot_new
      call scal(alpha=updfact, xvec=dir)
      call axpy(xvec=precres, yvec=dir, alpha=1.0_wp)
   end do

   call print_cg_convergence(self%unit, self%verbosity, it, sqrt(resnorm))

end subroutine solve


!> Print the header of the CG iterations
subroutine print_cg_header(unit, verbosity, maxit, tol)

   !> Output unit
   integer, intent(in) :: unit

   !> Verbosity level
   integer, intent(in) :: verbosity

   !> Maximum number of iterations
   integer, intent(in) :: maxit

   !> Convergence tolerance
   real(wp), intent(in) :: tol

   if (verbosity > 0) then
      write(unit, "(a)") "Using Preconditioned Conjugate Gradient Solver"
      write(unit, "(a)")
      write(unit, "(a, 1x, i6)") "Max iterations : ", maxit
      write(unit, "(a, 1x, es10.2)") "Tolerance      : ", tol
      write(unit, "(a)") "Preconditioner : Jacobi (Diagonal)"
      write(unit, "(a)") ""
      write(unit, "(2x, a, 6x, a, 8x, a, 6x, a)") &
         & "iter", "|residual|", "step", "relative residual"
   end if

end subroutine print_cg_header


!> Print the progress of a CG iteration
subroutine print_cg_iteration(unit, verbosity, iter, res_norm, step, rel_resnorm)

   !> Output unit
   integer, intent(in) :: unit

   !> Verbosity level
   integer, intent(in) :: verbosity

   !> Current iteration number
   integer, intent(in) :: iter

   !> Current residual norm
   real(wp), intent(in) :: res_norm

   !> Current step length
   real(wp), intent(in) :: step

   !> Current relative residual norm
   real(wp), intent(in) :: rel_resnorm

   if (verbosity > 0) then
      write(unit, "(i6, *(1x, es15.5))") iter, res_norm, step, rel_resnorm
   end if

end subroutine print_cg_iteration


!> Print the CG convergence message
subroutine print_cg_convergence(unit, verbosity, iter, res_norm)

   !> Output unit
   integer, intent(in) :: unit

   !> Verbosity level
   integer, intent(in) :: verbosity

   !> Iteration at which convergence was reached
   integer, intent(in) :: iter

   !> Converged residual norm
   real(wp), intent(in) :: res_norm

   if (verbosity > 0) then
      write(unit, "(a)") ""
      write(unit, "(a, i0, a, es15.5)") &
         & "CG converged in ", iter, " iterations with residual norm ", res_norm
      write(unit, "(a)") ""
   end if

end subroutine print_cg_convergence


end module multicharge_solver_cg
