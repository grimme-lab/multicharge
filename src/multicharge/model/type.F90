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

   public :: mchrg_model_type, write_timings

   !> Abstract multicharge model type
   type, abstract :: mchrg_model_type
      !> Model type identifier
      integer :: id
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
   end type mchrg_model_type


   abstract interface

      !> Update model-dependent quantities and cache
      subroutine update(self, mol, error, cache, trans, grad)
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

         !> Flag to compute derivatives (dcndr, dcndL, dqlocdr, dqlocdL)
         logical, intent(in) :: grad
      end subroutine update

      !> Coulomb interaction matrix (A-matrix) construction
      subroutine get_coulomb_matrix(self, mol, cache, qcons)
         import :: mchrg_model_type, structure_type, mchrg_cache, wp

         !> Multicharge model type
         class(mchrg_model_type), intent(in) :: self

         !> Structure type
         type(structure_type), intent(in) :: mol

         !> Multicharge cache holding the Coulomb matrix
         type(mchrg_cache), intent(inout) :: cache

         !> Include the total charge constraint
         logical, intent(in) :: qcons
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
      subroutine get_xvec(self, mol, cache, xvec, qcons)
         import :: mchrg_model_type, mchrg_cache, structure_type, wp

         !> Multicharge model type
         class(mchrg_model_type), intent(in) :: self

         !> Structure type
         type(structure_type), intent(in) :: mol

         !> Multicharge cache with CN, local charges, and capacitance data
         type(mchrg_cache), intent(inout) :: cache

         !> Electronegativity vector
         real(wp), intent(out) :: xvec(:)

         !> Include the total charge constraint
         logical, intent(in) :: qcons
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
   end interface

contains

!> Solve the charge model equations for the system prepared in the cache
subroutine solve(self, mol, solver, cache, error, &
   & energy, gradient, sigma, qvec, dqdr, dqdL, verbosity, unit, timer)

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

   !> Optional gradient for electrostatic energy
   real(wp), intent(inout), contiguous, optional :: gradient(:, :)

   !> Optional stress tensor for electrostatic energy
   real(wp), intent(inout), contiguous, optional :: sigma(:, :)

   !> Optional atomic partial charges result
   real(wp), intent(out), contiguous, optional :: qvec(:)

   !> Optional derivative of the atomic partial charges w.r.t. atomic positions
   real(wp), intent(out), contiguous, optional :: dqdr(:, :, :)

   !> Optional derivative of the atomic partial charges w.r.t. lattice vectors
   real(wp), intent(out), contiguous, optional :: dqdL(:, :, :)

   !> Optional print verbosity level
   integer, intent(in), optional :: verbosity

   !> Optional output unit
   integer, intent(in), optional :: unit

   !> Optional timer taking the timings; its caller writes the timing section
   type(timer_type), intent(out), optional, target :: timer

   integer :: iat, ndim, print_level, print_unit
   logical :: grad, cpq, qcons
   real(wp) :: lambda
   real(wp), allocatable :: xvec(:), ones(:), qunit(:), qchi(:)
   real(wp), allocatable :: dxdr(:, :, :), dxdL(:, :, :), dadr(:, :, :), dadL(:, :, :)
   real(wp), allocatable :: daqxdr(:, :, :), daqxdL(:, :, :)
   type(timer_type), target :: local_timer
   type(timer_type), pointer :: tmr

   ! Calculate gradient if the respective arrays are present
   grad = present(gradient) .and. present(sigma)
   cpq = present(dqdr) .and. present(dqdL)

   ! Derivatives need a cache updated with CN and local charge derivatives
   if ((grad .or. cpq) .and. .not. cache%grad) then
      call fatal_error(error, "Gradients and charge derivatives require "//&
         & "a cache updated with derivatives (grad=.true.)")
      return
   end if

   print_level = 0
   if (present(verbosity)) print_level = verbosity
   print_unit = output_unit
   if (present(unit)) print_unit = unit

   if (present(timer)) then
      tmr => timer
   else
      tmr => local_timer
   end if

   ! Solvers of the unconstrained systems apply the charge constraint afterwards
   qcons = .not. solver%need_uncons
   if (cpq .and. .not. qcons) then
      call fatal_error(error, "Charge derivatives require the inverse "//&
         & "matrix, which is not available with an iterative solver")
      return
   end if
   ndim = mol%nat
   if (qcons) ndim = mol%nat + 1

   call tmr%push("total")

   ! The size of the linear system depends on the solver
   if (allocated(cache%amat)) then
      if (size(cache%amat, 1) /= ndim) deallocate(cache%amat)
   end if
   if (.not. allocated(cache%amat)) allocate(cache%amat(ndim, ndim))

   ! Setup the linear system
   call tmr%push("setup")
   call self%get_coulomb_matrix(mol, cache, qcons)
   allocate(xvec(ndim))
   call self%get_xvec(mol, cache, xvec, qcons)
   call tmr%pop

   call tmr%push("solve")
   if (qcons) then
      if (cpq) then
         ! The inverse matrix is needed for the charge derivatives
         if (.not. allocated(cache%ainv)) allocate(cache%ainv(ndim, ndim))
         call solver%solve(cache%amat, xvec, cache%vrhs, error, cache%ainv)
      else
         if (allocated(cache%ainv)) deallocate(cache%ainv)
         call solver%solve(cache%amat, xvec, cache%vrhs, error)
      end if
      if (allocated(error)) return
   else
      if (allocated(cache%ainv)) deallocate(cache%ainv)
      allocate(ones(mol%nat), qunit(mol%nat), qchi(mol%nat))
      ones(:) = 1.0_wp

      ! Response to a uniform unit potential: A*qunit = 1
      call solver%solve(cache%amat, ones, qunit, error)
      if (allocated(error)) return

      ! Response to the electronegativities: A*qchi = x
      call solver%solve(cache%amat, xvec, qchi, error)
      if (allocated(error)) return

      ! Lagrange multiplier enforcing the total charge
      lambda = (sum(qchi) - mol%charge) / (sum(qunit) + tiny(1.0_wp))
      cache%vrhs(:mol%nat) = qchi - lambda * qunit
      cache%vrhs(mol%nat + 1) = lambda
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

   ! Allocate and get amat and xvec derivatives
   if (grad .or. cpq) then
      call tmr%push("derivatives")
      allocate(dxdr(3, mol%nat, ndim), dxdL(3, 3, ndim))
      call self%get_xvec_derivs(mol, cache, dxdr, dxdL)
      allocate(dadr(3, mol%nat, ndim), dadL(3, 3, ndim))
      call self%get_coulomb_derivs(mol, cache, cache%vrhs, dadr, dadL)
      call tmr%pop
   end if

   ! Calculate gradients if requested
   if (grad) then
      call tmr%push("gradient")
      gradient = 0.0_wp
      call gemv(dadr(:, :, :mol%nat), cache%vrhs(:mol%nat), gradient, &
         & beta=1.0_wp, alpha=0.5_wp)
      call gemv(dxdr(:, :, :mol%nat), cache%vrhs(:mol%nat), gradient, &
         & beta=1.0_wp, alpha=-1.0_wp)
      call gemv(dadL(:, :, :mol%nat), cache%vrhs(:mol%nat), sigma, &
         & beta=1.0_wp, alpha=0.5_wp)
      call gemv(dxdL(:, :, :mol%nat), cache%vrhs(:mol%nat), sigma, &
         & beta=1.0_wp, alpha=-1.0_wp)
      call tmr%pop
   end if

   ! Calculate charge derivatives if requested
   if (cpq) then
      call tmr%push("charge derivatives")
      allocate(daqxdr(3, mol%nat, ndim), daqxdL(3, 3, ndim), source=0.0_wp)
      do iat = 1, mol%nat
         daqxdr(:, :, iat) = dxdr(:, :, iat) - dadr(:, :, iat)
         daqxdL(:, :, iat) = dxdL(:, :, iat) - dadL(:, :, iat)
      end do
      call gemm(daqxdr, cache%ainv(:, :mol%nat), dqdr, alpha=1.0_wp)
      call gemm(daqxdL, cache%ainv(:, :mol%nat), dqdL, alpha=1.0_wp)
      call tmr%pop
   end if

   call tmr%pop
   if (.not. present(timer) .and. print_level > 1) then
      call write_timings(print_unit, tmr)
   end if

end subroutine solve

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
   real(wp), allocatable :: adj(:), rhs(:)
   real(wp), allocatable :: dadr(:, :, :), dadL(:, :, :)

   nat = mol%nat
   if (size(weights) /= nat .or. any(shape(hessian) /= 3 * nat)) then
      call fatal_error(error, &
         & "Invalid dimensions for charge Hessian contraction")
      return
   end if
   if (.not. allocated(cache%vrhs) .or. .not. allocated(cache%ainv) &
      & .or. .not. allocated(cache%dqdr) .or. .not. allocated(cache%cn)) then
      call fatal_error(error, &
         & "Charge Hessian requires a response cache from get_charges")
      return
   end if
   if (size(cache%vrhs) /= nat + 1 .or. any(shape(cache%ainv) /= nat + 1) &
      & .or. any(shape(cache%dqdr) /= [3, nat, nat])) then
      call fatal_error(error, &
         & "Charge response cache has incompatible dimensions")
      return
   end if

   allocate(adj(nat + 1), rhs(nat + 1))
   rhs(:nat) = weights
   rhs(nat + 1) = 0.0_wp
   call symv(cache%ainv, rhs, adj, uplo="l")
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
