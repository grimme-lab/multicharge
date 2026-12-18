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

!> @file multicharge/model/type.f90
!> Provides a general base class for the charge models

#ifndef IK
#define IK i4
#endif

!> General charge model
module multicharge_model_type

   use, intrinsic :: iso_fortran_env, only : output_unit
   use mctc_env, only : timer_type, format_time, error_type, fatal_error, wp, ik => IK
   use mctc_io, only: structure_type
   use mctc_ncoord, only: ncoord_type
   use multicharge_blas, only: gemv, symv, gemm
   use multicharge_model_cache, only : mchrg_cache
   use multicharge_model_hessian, only : add_symmetric_product
   use multicharge_solver_type, only : mchrg_solver_type
   implicit none
   private

   public :: mchrg_model_type

   !> Abstract multicharge model type
   type, abstract :: mchrg_model_type
      !> Label identifying this charge model
      character(len=:), allocatable :: label
      !> Electronegativity
      real(wp), allocatable :: chi(:)
      !> Charge width
      real(wp), allocatable :: rad(:)
      !> Chemical hardness
      real(wp), allocatable :: eta(:)
      !> CN scaling factor for electronegativity
      real(wp), allocatable :: kcnchi(:)
      !> Local charge scaling factor for electronegativity
      real(wp), allocatable :: kqchi(:)
      !> Local charge scaling factor for chemical hardness
      real(wp), allocatable :: kqeta(:)
      !> CN scaling factor for charge width
      real(wp), allocatable :: kcnrad
      !> Coordination number
      class(ncoord_type), allocatable :: ncoord
      !> Electronegativity weighted CN for local charge
      class(ncoord_type), allocatable :: ncoord_en
   contains
      !> Solve linear equations for the charge model
      procedure :: solve
      !> Gradient of the model energy at the charges of a solve
      procedure :: get_gradient
      !> Charge response, derivatives of the charges w.r.t. positions and strain
      procedure :: get_charge_response
      !> Adjoint gradient of an external function of the charges
      procedure :: get_external_gradient
      !> Contract the second charge response with fixed atomic weights
      procedure :: add_charge_hessian
      !> Model-specific explicit Hessian
      procedure :: add_model_hessian
      !> Calculate local charges from electronegativity weighted CN
      procedure :: local_charge
      !> Update cache
      procedure(update), deferred :: update
      !> Calculate right-hand side (electronegativity)
      procedure(get_xvec), deferred :: get_xvec
      !> Calculate xvec Gradients
      procedure(get_xvec_derivs), deferred :: get_xvec_derivs
      !> Calculate Coulomb matrix
      procedure(get_coulomb_matrix), deferred :: get_coulomb_matrix
      !> Calculate Coulomb matrix derivatives
      procedure(get_coulomb_derivs), deferred :: get_coulomb_derivs
      !> Contract the explicit system derivatives with a charge-like vector
      procedure(add_model_gradient), deferred :: add_model_gradient
   end type mchrg_model_type


   abstract interface

      !> Update the cache for a structure, derivatives are only formed with qcp and
      !> those of a previous structure are discarded otherwise
      subroutine update(self, mol, error, cache, trans, qcp)
         import :: mchrg_model_type, structure_type, error_type, mchrg_cache, wp

         !> Multicharge model type
         class(mchrg_model_type), intent(in) :: self

         !> Structure type
         type(structure_type), intent(in) :: mol

         !> Error handling
         type(error_type), allocatable, intent(out) :: error

         !> Multicharge cache with CN, local charges, and Wigner-Seitz cell
         type(mchrg_cache), intent(inout) :: cache

         !> Lattice vectors
         real(wp), intent(in) :: trans(:, :)

         !> Prepare the charge response, dq/dR and the charge Hessian
         logical, intent(in), optional :: qcp
      end subroutine update

      !> Coulomb interaction matrix (A-matrix) construction
      subroutine get_coulomb_matrix(self, mol, cache)
         import :: mchrg_model_type, structure_type, mchrg_cache, wp

         !> Multicharge model type
         class(mchrg_model_type), intent(in) :: self

         !> Structure type
         type(structure_type), intent(in) :: mol

         !> Multicharge cache holding the Coulomb matrix, bordered by the charge constraint
         type(mchrg_cache), intent(inout) :: cache
      end subroutine get_coulomb_matrix

      !> Coulomb matrix derivatives contracted with charges
      subroutine get_coulomb_derivs(self, mol, cache, qvec, dadr, dadL)
         import :: mchrg_model_type, structure_type, mchrg_cache, wp

         !> Multicharge model type
         class(mchrg_model_type), intent(in) :: self

         !> Structure type
         type(structure_type), intent(in) :: mol

         !> Multicharge cache with CN, local charges, and capacitance data
         type(mchrg_cache), intent(inout) :: cache

         !> Charges contracted with the Coulomb-matrix derivatives
         real(wp), intent(in) :: qvec(:)

         !> Coulomb matrix derivatives w.r.t positions
         real(wp), intent(out), contiguous :: dadr(:, :, :)

         !> Coulomb matrix derivatives w.r.t lattice vectors
         real(wp), intent(out), contiguous :: dadL(:, :, :)
      end subroutine get_coulomb_derivs

      !> Electronegativity vector construction
      subroutine get_xvec(self, mol, cache, xvec)
         import :: mchrg_model_type, mchrg_cache, structure_type, wp

         !> Multicharge model type
         class(mchrg_model_type), intent(in) :: self

         !> Structure type
         type(structure_type), intent(in) :: mol

         !> Multicharge cache with CN, local charges, and capacitance data
         type(mchrg_cache), intent(inout) :: cache

         !> Electronegativity vector, total charge in the last entry
         real(wp), intent(out) :: xvec(:)
      end subroutine get_xvec

      !> Derivatives of electronegativity vector
      subroutine get_xvec_derivs(self, mol, cache, dxdr, dxdL)
         import :: mchrg_model_type, structure_type, mchrg_cache, wp

         !> Multicharge model type
         class(mchrg_model_type), intent(in) :: self

         !> Structure type
         type(structure_type), intent(in) :: mol

         !> Multicharge cache with CN, local charges, and capacitance data
         type(mchrg_cache), intent(inout) :: cache

         !> Electronegativity derivatives w.r.t positions
         real(wp), intent(out), contiguous :: dxdr(:, :, :)

         !> Electronegativity derivatives w.r.t lattice vectors
         real(wp), intent(out), contiguous :: dxdL(:, :, :)
      end subroutine get_xvec_derivs

      !> Add alpha p^T (dA/dR q) + beta p^T dx/dR at the cached charges q
      subroutine add_model_gradient(self, mol, cache, pvec, alpha, beta, &
         & gradient, sigma)
         import :: mchrg_model_type, structure_type, mchrg_cache, wp

         !> Multicharge model type
         class(mchrg_model_type), intent(in) :: self

         !> Structure type
         type(structure_type), intent(in) :: mol

         !> Multicharge cache with the charges and the derivative data
         type(mchrg_cache), intent(in) :: cache

         !> Charge-like contraction vector
         real(wp), intent(in) :: pvec(:)

         !> Scaling factor of the Coulomb matrix derivatives
         real(wp), intent(in) :: alpha

         !> Scaling factor of the electronegativity derivatives
         real(wp), intent(in) :: beta

         !> Cartesian gradient, the contraction is added to it
         real(wp), intent(inout) :: gradient(:, :)

         !> Strain derivative, the contraction is added to it
         real(wp), intent(inout) :: sigma(:, :)
      end subroutine add_model_gradient
   end interface

contains

!> Solve the charge model equations for the system prepared in the cache
subroutine solve(self, mol, solver, cache, error, energy, qvec, verbosity, unit)

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Linear system solver
   class(mchrg_solver_type), intent(in) :: solver

   !> Cache prepared by the model update
   type(mchrg_cache), intent(inout) :: cache

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Optional electrostatic energy result
   real(wp), intent(inout), contiguous, optional :: energy(:)

   !> Optional atomic partial charges result
   real(wp), intent(out), contiguous, optional :: qvec(:)

   !> Optional print verbosity level
   integer, intent(in), optional :: verbosity

   !> Optional output unit
   integer, intent(in), optional :: unit

   integer :: print_level, print_unit
   real(wp) :: lambda
   real(wp), allocatable :: xvec(:), ones(:), qchi(:)
   type(timer_type) :: tmr

   print_level = 0
   if (present(verbosity)) print_level = verbosity
   print_unit = output_unit
   if (present(unit)) print_unit = unit

   ! New matrices and charges invalidate their inverse
   if (allocated(cache%ainv)) deallocate(cache%ainv)

   call tmr%push("total")

   ! Setup the linear system
   call tmr%push("setup")
   call self%get_coulomb_matrix(mol, cache)
   allocate(xvec(mol%nat + 1))
   call self%get_xvec(mol, cache, xvec)
   call tmr%pop

   call tmr%push("solve")
   if (solver%need_uncons) then
      ! Solvers of the unconstrained systems apply the charge constraint afterwards
      allocate(ones(mol%nat), qchi(mol%nat))
      ones(:) = 1.0_wp

      ! Response to a uniform unit potential, kept for the adjoint: A*uvec = 1
      if (allocated(cache%uvec)) then
         if (size(cache%uvec) /= mol%nat) deallocate(cache%uvec)
      end if
      if (.not. allocated(cache%uvec)) allocate(cache%uvec(mol%nat))
      call solver%solve(cache%amat, ones, cache%uvec, error)
      if (allocated(error)) return

      ! Response to the electronegativities: A*qchi = x
      call solver%solve(cache%amat, xvec(:mol%nat), qchi, error)
      if (allocated(error)) return

      ! Lagrange multiplier enforcing the total charge
      lambda = (sum(qchi) - mol%charge) / (sum(cache%uvec) + tiny(1.0_wp))
      cache%vrhs(:mol%nat) = qchi - lambda * cache%uvec
      cache%vrhs(mol%nat + 1) = lambda
   else
      if (allocated(cache%uvec)) deallocate(cache%uvec)
      call solver%solve(cache%amat, xvec, cache%vrhs, error)
      if (allocated(error)) return
   end if
   call tmr%pop

   ! Partial charges if present
   if (present(qvec)) then
      qvec(:) = cache%vrhs(:mol%nat)
   end if

   ! Electrostatic energy
   if (present(energy)) then
      call tmr%push("energy")
      call symv(cache%amat, cache%vrhs, xvec, alpha=0.5_wp, beta=-1.0_wp, &
         & uplo="l", n=mol%nat)
      energy(:) = energy(:) + cache%vrhs(:mol%nat) * xvec(:mol%nat)
      call tmr%pop
   end if

   call tmr%pop
   if (print_level > 1) call write_timings(print_unit, tmr)

end subroutine solve


!> Add the gradient and virial of the model energy at the charges of a solve,
!> q^T (dA/dR q / 2 - dx/dR)
subroutine get_gradient(self, mol, cache, error, gradient, sigma)

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache from a previous solve
   type(mchrg_cache), intent(inout) :: cache

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Cartesian gradient of the model energy, added to
   real(wp), intent(inout), contiguous :: gradient(:, :)

   !> Strain derivative of the model energy, added to
   real(wp), intent(inout), contiguous :: sigma(:, :)

   call self%add_model_gradient(mol, cache, cache%vrhs(:mol%nat), 0.5_wp, &
      & -1.0_wp, gradient, sigma)

end subroutine get_gradient


!> Derivatives of the charges w.r.t. atomic positions and lattice vectors,
!> dq/dR = (dx/dR - dA/dR q) A^-1
subroutine get_charge_response(self, mol, solver, cache, error, dqdr, dqdL)

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Linear system solver, a direct solver provides the inverse
   class(mchrg_solver_type), intent(in) :: solver

   !> Cache from a previous solve, updated with qcp
   type(mchrg_cache), intent(inout) :: cache

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Derivative of the atomic partial charges w.r.t. atomic positions
   real(wp), intent(out), contiguous, optional :: dqdr(:, :, :)

   !> Derivative of the atomic partial charges w.r.t. lattice vectors
   real(wp), intent(out), contiguous, optional :: dqdL(:, :, :)

   integer :: iat, ndim
   real(wp), allocatable :: rhs(:), vtmp(:)
   real(wp), allocatable :: dxdr(:, :, :), dxdL(:, :, :), dadr(:, :, :), dadL(:, :, :)

   if (.not. allocated(cache%dcndr)) then
      call fatal_error(error, "Charge derivatives require the CN derivatives, "//&
         & "update the cache with qcp")
      return
   end if
   ndim = mol%nat + 1

   ! Inverse of the bordered matrix, kept until the next solve
   if (.not. allocated(cache%ainv)) then
      allocate(cache%ainv(ndim, ndim), rhs(ndim), vtmp(ndim))
      rhs(:) = 0.0_wp
      call solver%solve(cache%amat, rhs, vtmp, error, cache%ainv)
      if (allocated(error)) then
         deallocate(cache%ainv)
         return
      end if
   end if

   ! Right-hand sides of the response equations, dx/dR - dA/dR q
   allocate(dxdr(3, mol%nat, ndim), dxdL(3, 3, ndim))
   call self%get_xvec_derivs(mol, cache, dxdr, dxdL)
   allocate(dadr(3, mol%nat, ndim), dadL(3, 3, ndim))
   call self%get_coulomb_derivs(mol, cache, cache%vrhs, dadr, dadL)
   !$omp parallel do default(none) schedule(static) &
   !$omp shared(mol, dxdr, dxdL, dadr, dadL) private(iat)
   do iat = 1, mol%nat
      dxdr(:, :, iat) = dxdr(:, :, iat) - dadr(:, :, iat)
      dxdL(:, :, iat) = dxdL(:, :, iat) - dadL(:, :, iat)
   end do
   !$omp end parallel do
   dxdr(:, :, ndim) = 0.0_wp
   dxdL(:, :, ndim) = 0.0_wp

   if (present(dqdr)) call gemm(dxdr, cache%ainv(:, :mol%nat), dqdr)
   if (present(dqdL)) call gemm(dxdL, cache%ainv(:, :mol%nat), dqdL)

end subroutine get_charge_response


!> Add the adjoint gradient of an external function f(q) of the cached charges:
!> A^T p = (df/dq, 0) and df/dR = p^T (dx/dR - dA/dR q)
subroutine get_external_gradient(self, mol, solver, cache, error, &
   & dfdq, dfdr, dfdL)

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Linear system solver for the adjoint system
   class(mchrg_solver_type), intent(in) :: solver

   !> Cache from a previous solve
   type(mchrg_cache), intent(inout) :: cache

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Derivative of the external function w.r.t. the atomic partial charges
   real(wp), intent(in) :: dfdq(:)

   !> Cartesian gradient, the external contribution is added to it
   real(wp), intent(inout) :: dfdr(:, :)

   !> Strain derivative, the external contribution is added to it
   real(wp), intent(inout) :: dfdL(:, :)

   real(wp), allocatable :: adjoint(:)

   allocate(adjoint(mol%nat + 1))
   call get_adjoint(mol, solver, cache, error, dfdq, adjoint)
   if (allocated(error)) return

   call self%add_model_gradient(mol, cache, adjoint(:mol%nat), -1.0_wp, 1.0_wp, &
      & dfdr, dfdL)

end subroutine get_external_gradient


!> Solve the adjoint system A^T p = (df/dq, 0) with the cached Coulomb matrix
subroutine get_adjoint(mol, solver, cache, error, dfdq, padj)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Linear system solver for the adjoint system
   class(mchrg_solver_type), intent(in) :: solver

   !> Cache from a previous solve
   type(mchrg_cache), intent(inout) :: cache

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Derivative of the external function w.r.t. the atomic partial charges
   real(wp), intent(in) :: dfdq(:)

   !> Adjoint vector and Lagrange multiplier
   real(wp), intent(out), contiguous :: padj(:)

   real(wp), allocatable :: rhs(:), yvec(:), ones(:)

   ! The bordered inverse acts on (df/dq, 0) through its atomic block only
   if (allocated(cache%ainv)) then
      call gemv(cache%ainv(:, :mol%nat), dfdq, padj)
      return
   end if

   ! One bordered solve, the atomic block alone may be singular
   if (.not. solver%need_uncons) then
      allocate(rhs(mol%nat + 1))
      rhs(:mol%nat) = dfdq
      rhs(mol%nat + 1) = 0.0_wp
      call solver%solve(cache%amat, rhs, padj, error)
      return
   end if

   ! Unconstrained system on the atomic block: A*y = df/dq
   allocate(yvec(mol%nat))
   call solver%solve(cache%amat, dfdq, yvec, error)
   if (allocated(error)) return

   ! Response to a uniform unit potential, A*u = 1, unless kept by the solve
   if (.not. allocated(cache%uvec)) then
      allocate(cache%uvec(mol%nat), ones(mol%nat))
      ones(:) = 1.0_wp
      call solver%solve(cache%amat, ones, cache%uvec, error)
      if (allocated(error)) then
         deallocate(cache%uvec)
         return
      end if
   end if

   ! Project out the total charge constraint
   padj(mol%nat + 1) = sum(yvec) / (sum(cache%uvec) + tiny(1.0_wp))
   padj(:mol%nat) = yvec - padj(mol%nat + 1) * cache%uvec

end subroutine get_adjoint


!> Add H_ab = u^T (x_ab - A_ab q - A_a q_b - A_b q_a) with A^T u = (weights, 0)
subroutine add_charge_hessian(self, mol, error, weights, hessian, cache)

   !> Multicharge model type
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Atomic weights contracted with the second charge response
   real(wp), intent(in) :: weights(:)

   !> Cartesian Hessian matrix
   real(wp), intent(inout) :: hessian(:, :)

   !> Response cache retained by get_charges
   type(mchrg_cache), intent(inout) :: cache

   integer :: nat
   real(wp), allocatable :: adj(:)
   real(wp), allocatable :: dadr(:, :, :), dadL(:, :, :)

   if (.not. (allocated(cache%ainv) .and. allocated(cache%dqdr))) then
      call fatal_error(error, "Charge Hessian requires the inverse and dq/dR "//&
         & "in the cache, request them with hessian in get_charges")
      return
   end if

   nat = mol%nat
   allocate(adj(nat))
   call symv(cache%ainv, weights, adj, uplo="l", n=nat)
   ! Explicit Hessian: second derivatives of x and A at fixed adjoint and charges
   call self%add_model_hessian(mol, error, cache, adj, hessian)
   if (allocated(error)) return

   ! Implicit Hessian: response of the charges to the geometry, dq/dr,
   ! contracted with the adjoint derivative
   allocate(dadr(3, nat, nat + 1), dadL(3, 3, nat + 1))
   call self%get_coulomb_derivs(mol, cache, adj, dadr, dadL)
   call add_symmetric_product(reshape(dadr(:, :, :nat), [3 * nat, nat]), &
      & reshape(cache%dqdr, [3 * nat, nat]), hessian, alpha=-1.0_wp)

end subroutine add_charge_hessian


!> Model-specific explicit Hessian, unsupported by default
subroutine add_model_hessian(self, mol, error, cache, adj, hessian)

   !> Multicharge model type
   class(mchrg_model_type), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Response cache retained by get_charges
   type(mchrg_cache), intent(inout) :: cache

   !> Adjoint vector
   real(wp), intent(in) :: adj(:)

   !> Cartesian Hessian matrix
   real(wp), intent(inout) :: hessian(:, :)

   call fatal_error(error, &
      & "Analytical charge Hessian is not implemented for this model")

end subroutine add_model_hessian


subroutine local_charge(self, mol, trans, qloc, dqlocdr, dqlocdL)
   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: self
   !> Molecular structure data
   type(structure_type), intent(in) :: mol
   !> Lattice points
   real(wp), intent(in) :: trans(:, :)
   !> Local atomic partial charges
   real(wp), intent(out) :: qloc(:)
   !> Optional derivative of local atomic partial charges w.r.t. atomic positions
   real(wp), intent(out), optional :: dqlocdr(:, :, :)
   !> Optional derivative of local atomic partial charges w.r.t. lattice vectors
   real(wp), intent(out), optional :: dqlocdL(:, :, :)

   qloc = 0.0_wp
   if (present(dqlocdr) .and. present(dqlocdL)) then
      dqlocdr = 0.0_wp
      dqlocdL = 0.0_wp
   end if
   ! Get the electronegativity weighted CN for local charge
   ! Derivatives depend only in this CN
   if (allocated(self%ncoord_en)) then
      call self%ncoord_en%get_coordination_number(mol, trans, qloc, dqlocdr, dqlocdL)
   end if

   ! Distribute the total charge equally
   qloc = qloc + mol%charge / real(mol%nat, wp)

end subroutine local_charge


!> Write the timings of the charge model solve
subroutine write_timings(unit, timer)

   !> Output unit
   integer, intent(in) :: unit

   !> Timer holding the accumulated times of all steps
   type(timer_type), intent(in) :: timer

   character(len=*), parameter :: labels(*) = [character(len=20) :: &
      & "setup", "solve", "energy", "derivatives", "gradient", "charge derivatives"]
   integer :: it
   real(wp) :: ttime, stime

   ttime = timer%get("total")
   write(unit, "(a)") "Timings"
   write(unit, "(1x, a, 16x, a)") "total:", format_time(ttime)
   do it = 1, size(labels)
      stime = timer%get(trim(labels(it)))
      if (stime <= epsilon(0.0_wp)) cycle
      write(unit, "(1x, '- ', a, a, ' (', i3, '%)')") labels(it), format_time(stime), &
         & int(stime / ttime * 100)
   end do
   write(unit, "(a)")

end subroutine write_timings

end module multicharge_model_type
