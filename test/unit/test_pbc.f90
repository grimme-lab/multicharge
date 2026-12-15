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

module test_pbc
   use, intrinsic :: iso_fortran_env, only : output_unit
   use mctc_cutoff, only: get_lattice_points
   use mctc_env, only: wp
   use mctc_env_testing, only: new_unittest, unittest_type, error_type, &
      & test_failed
   use mctc_io_convert, only: aatoau
   use mctc_io_structure, only: structure_type, new
   use mstore, only: get_structure
   use multicharge_blas, only: gemv
   use multicharge, only: get_charges, add_charge_gradient, add_charge_hessian
   use multicharge_model_cache, only : mchrg_cache
   use multicharge_model_eeqbc, only: eeqbc_model
   use multicharge_model_type, only : mchrg_model_type
   use multicharge_param, only: mchrg_model, new_eeq2019_model, new_eeqbc2025_model
   use multicharge_solver, only : new_mchrg_solver
   use multicharge_solver_cg, only : cg_input, cg_solver, new_cg_solver
   use multicharge_solver_direct, only : direct_input, direct_solver, &
      & new_direct_solver
   use multicharge_solver_type, only : mchrg_solver_type, mchrg_solver_input
   implicit none
   private

   public :: collect_pbc

   real(wp), parameter :: thr = 1000 * epsilon(1.0_wp)
   real(wp), parameter :: thr1 = 1.0e5_wp * epsilon(1.0_wp)
   real(wp), parameter :: thr2 = 10 * sqrt(epsilon(1.0_wp))

   integer, parameter :: znoh_num(3) = [30, 8, 1]
   real(wp), parameter :: znoh_xyz(3, 3) = reshape([ &
      & 0.0_wp, 0.0_wp, 0.0_wp, &
      & 3.0_wp, 0.1_wp, 0.2_wp, &
      & 0.5_wp, 2.0_wp, 0.3_wp], [3, 3])
   real(wp), parameter :: znoh_lat(3, 3) = reshape([ &
      & 5.1_wp, 0.0_wp, 0.0_wp, &
      & 0.4_wp, 6.2_wp, 0.0_wp, &
      & 0.2_wp, 0.7_wp, 7.1_wp], [3, 3])

   real(wp), parameter :: a_wire(3) = [5.3_wp, 0.6_wp, -0.5_wp]
   real(wp), parameter :: xyz_wire(3, 3) = reshape([ &
      & 0.0_wp, 0.0_wp, 0.0_wp, &
      & 0.42_wp * a_wire(1), 0.42_wp * a_wire(2), 0.42_wp * a_wire(3), &
      & 1.1_wp, 1.8_wp, 0.7_wp], [3, 3])
   real(wp), parameter :: a1_slab(3) = [5.2_wp, 0.3_wp, 0.1_wp]
   real(wp), parameter :: a2_slab(3) = [0.5_wp, 6.1_wp, -0.2_wp]
   real(wp), parameter :: xyz_slab(3, 3) = reshape([ &
      & 0.0_wp, 0.0_wp, -0.3_wp, &
      & 2.5_wp, 0.2_wp,  0.5_wp, &
      & 0.6_wp, 2.1_wp,  0.4_wp], [3, 3])

   !> Skew wire and slab lattices of the charge gradient tests
   real(wp), parameter :: wire_lat(3, 3) = reshape([ &
      & a_wire, 0.0_wp, 20.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 20.0_wp], [3, 3])
   real(wp), parameter :: slab_lat(3, 3) = reshape([ &
      & a1_slab, a2_slab, 0.0_wp, 0.0_wp, 25.0_wp], [3, 3])

   integer, parameter :: slab285_num(3) = [8, 1, 1]
   real(wp), parameter :: slab285_xyz(3, 3) = reshape([ &
      & -0.3910542064024872_wp,  0.3976645623910747_wp, 2.977929077294636_wp, &
      & -0.3542054272959850_wp,  1.0567259314317760_wp, 2.610987477729398_wp, &
      & -0.9445722089116435_wp, -0.0304014548863456_wp, 3.370602014356701_wp], [3, 3]) * aatoau
   real(wp), parameter :: slab285_a1(3) = [2.794646093662685_wp, 0.0_wp, 0.0_wp] * aatoau
   real(wp), parameter :: slab285_a2(3) = [-1.397323046831344_wp, 2.420234511698831_wp, 0.0_wp] * aatoau

contains

!> Collect all exported unit tests
subroutine collect_pbc(testsuite)

   !> Collection of tests
   type(unittest_type), allocatable, intent(out) :: testsuite(:)

   testsuite = [ &
      & new_unittest("eeq-charges-cyanamide", test_eeq_q_cyanamide), &
      & new_unittest("eeq-energy-formamide", test_eeq_e_formamide), &
      & new_unittest("eeq-dbdr-co2", test_eeq_dbdr_co2), &
      & new_unittest("eeq-dbdL-co2", test_eeq_dbdL_co2), &
      & new_unittest("eeq-dadr-co2", test_eeq_dadr_co2), &
      & new_unittest("eeq-dadL-co2", test_eeq_dadL_co2), &
      & new_unittest("eeq-gradient-co2", test_eeq_g_co2), &
      & new_unittest("eeq-sigma-ice", test_eeq_s_ice), &
      & new_unittest("eeq-dqdr-urea", test_eeq_dqdr_urea), &
      & new_unittest("eeq-dqdL-oxacb", test_eeq_dqdL_oxacb), &
      & new_unittest("eeqbc-dbdr-co2", test_eeqbc_dbdr_co2), &
      & new_unittest("eeqbc-dbdL-co2", test_eeqbc_dbdL_co2), &
      & new_unittest("eeqbc-dadr-co2", test_eeqbc_dadr_co2), &
      & new_unittest("eeqbc-response-znoh", test_eeqbc_response_znoh), &
      & new_unittest("eeqbc-dadL-co2", test_eeqbc_dadL_co2), &
      & new_unittest("eeqbc-gradient-co2", test_eeqbc_g_co2), &
      & new_unittest("eeqbc-sigma-ice", test_eeqbc_s_ice), &
      & new_unittest("eeqbc-dqdr-urea", test_eeqbc_dqdr_urea), &
      & new_unittest("eeqbc-dqdL-oxacb", test_eeqbc_dqdL_oxacb), &
      & new_unittest("eeq-dfdr-urea", test_eeq_dfdr_urea), &
      & new_unittest("eeqbc-dfdr-urea", test_eeqbc_dfdr_urea), &
      & new_unittest("eeq-1d", test_eeq_1d), &
      & new_unittest("eeq-2d", test_eeq_2d), &
      & new_unittest("eeqbc-1d", test_eeqbc_1d), &
      & new_unittest("eeqbc-2d", test_eeqbc_2d), &
      & new_unittest("anisotropic-skewed-pbc", test_anisotropic_skewed_pbc), &
      & new_unittest("cache-invalidation", test_cache_invalidation), &
      & new_unittest("eeq-slab-285", test_eeq_slab_285), &
      & new_unittest("eeq-slab-3d-limit", test_eeq_slab_3d_limit), &
      & new_unittest("supercell-1d", test_supercell_1d), &
      & new_unittest("supercell-2d", test_supercell_2d), &
      & new_unittest("supercell-3d", test_supercell_3d), &
      & new_unittest("eeq-charge-gradient-urea", test_eeq_charge_gradient_urea), &
      & new_unittest("eeqbc-charge-gradient-urea", test_eeqbc_charge_gradient_urea), &
      & new_unittest("eeq-charge-numgrad-3d", test_eeq_charge_numgrad_3d), &
      & new_unittest("eeqbc-charge-numgrad-3d", test_eeqbc_charge_numgrad_3d), &
      & new_unittest("eeq-charge-numgrad-1d", test_eeq_charge_numgrad_1d), &
      & new_unittest("eeqbc-charge-numgrad-1d", test_eeqbc_charge_numgrad_1d), &
      & new_unittest("eeq-charge-numgrad-2d", test_eeq_charge_numgrad_2d), &
      & new_unittest("eeqbc-charge-numgrad-2d", test_eeqbc_charge_numgrad_2d), &
      & new_unittest("eeqbc-charge-numgrad-unwrapped", test_eeqbc_charge_numgrad_unwrapped), &
      & new_unittest("charge-conservation", test_charge_conservation) &
      & ]

end subroutine collect_pbc


subroutine gen_test(error, mol, model, qref, eref)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Reference charges
   real(wp), intent(in), optional :: qref(:)

   !> Reference energies
   real(wp), intent(in), optional :: eref(:)

   type(mchrg_cache), allocatable :: cache

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   real(wp), parameter :: tol = 1.0e-15_wp
   integer, parameter :: maxiter = 1000
   integer, parameter :: verbosity = 0

   integer :: ndim
   real(wp), parameter :: cutoff = 25.0_wp
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: energy(:)
   real(wp), allocatable :: qvec(:)

   ndim = mol%nat
   call new_cg_test_solver(mol, model, tol, maxiter, verbosity, solver, error)
   if (allocated(error)) return

   allocate(cache)

   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans, error)
   if (allocated(error)) return

   if (present(eref)) then
      allocate(energy(mol%nat))
      energy(:) = 0.0_wp
   end if
   if (present(qref)) then
      allocate(qvec(mol%nat))
   end if

   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, energy=energy, qvec=qvec, unit=output_unit)
   if (allocated(error)) return

   if (present(qref)) then
      if (any(abs(qvec - qref) > thr)) then
         call test_failed(error, "Partial charges do not match")
         print"(a)", "Charges:"
         print"(3es21.14)", qvec
         print"(a)", "diff:"
         print"(3es21.14)", qvec - qref
      end if
   end if
   if (allocated(error)) return

   if (present(eref)) then
      if (any(abs(energy - eref) > thr)) then
         call test_failed(error, "Energies do not match")
         print"(a)", "Energy:"
         print"(3es21.14)", energy
         print"(a)", "diff:"
         print"(3es21.14)", energy - eref
      end if
   end if

end subroutine gen_test

subroutine test_numgrad(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   type(mchrg_cache), allocatable :: cache

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   real(wp), parameter :: tol = 1.0e-15_wp
   integer, parameter :: maxiter = 1000
   integer, parameter :: verbosity = 0

   integer :: iat, ic, ndim
   real(wp), parameter :: cutoff = 25.0_wp
   real(wp), parameter :: step = 1.0e-6_wp
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: energy(:), gradient(:, :), sigma(:, :)
   real(wp), allocatable :: numgrad(:, :)
   real(wp) :: er, el

   ndim = mol%nat
   call new_cg_test_solver(mol, model, tol, maxiter, verbosity, solver, error)
   if (allocated(error)) return

   allocate(cache)

   allocate (energy(mol%nat), gradient(3, mol%nat), sigma(3, 3), numgrad(3, mol%nat))
   energy(:) = 0.0_wp
   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp

   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans, error)
   if (allocated(error)) return

   lp: do iat = 1, mol%nat
      do ic = 1, 3
         energy(:) = 0.0_wp
         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%solve(mol, solver, cache, error,energy=energy, unit=output_unit)
         if (allocated(error)) exit lp
         er = sum(energy)

         energy(:) = 0.0_wp
         mol%xyz(ic, iat) = mol%xyz(ic, iat) - 2 * step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%solve(mol, solver, cache, error, energy=energy, unit=output_unit)
         if (allocated(error)) exit lp
         el = sum(energy)

         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         numgrad(ic, iat) = 0.5_wp * (er - el) / step
      end do
   end do lp
   if (allocated(error)) return

   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, unit=output_unit)
   if (allocated(error)) return
   call model%get_electrostatic_gradient(mol, cache, error, gradient, sigma)
   if (allocated(error)) return

   if (any(abs(gradient(:, :) - numgrad(:, :)) > thr2)) then
      call test_failed(error, "Derivative of energy does not match")
      print"(a)", "Energy gradient:"
      print"(3es21.14)", gradient
      print"(a)", "numgrad:"
      print"(3es21.14)", numgrad
      print"(a)", "diff:"
      print"(3es21.14)", gradient - numgrad
   end if

end subroutine test_numgrad

subroutine test_numsigma(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   type(mchrg_cache), allocatable :: cache

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   integer, parameter :: verbosity = 0

   integer :: ic, jc, ndim
   real(wp), parameter :: cutoff = 25.0_wp
   real(wp), parameter :: step = 1.0e-6_wp, unity(3, 3) = reshape(&
      & [1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: energy(:), gradient(:, :), lattr(:, :)
   real(wp), allocatable :: xyz(:, :), lattice(:, :)
   real(wp) :: er, el, eps(3, 3), numsigma(3, 3), sigma(3, 3)

   allocate(direct_input :: solver_input)
   select type (solver_input)
   type is (direct_input)
      solver_input%verbosity = verbosity
      ndim = mol%nat + 1
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   allocate(cache)

   allocate (energy(mol%nat), gradient(3, mol%nat), xyz(3, mol%nat), lattice(3, 3))
   energy(:) = 0.0_wp
   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp

   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans, error)
   if (allocated(error)) return

   eps(:, :) = unity
   xyz(:, :) = mol%xyz
   lattice(:, :) = mol%lattice
   allocate(lattr(3, size(trans,2)), source=0.0_wp)
   lp: do ic = 1, 3
      do jc = 1, 3
         energy(:) = 0.0_wp
         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = matmul(eps, xyz)
         mol%lattice(:, :) = matmul(eps, lattice)
         lattr(:, :) = matmul(eps, trans)
         call model%update(mol, error, cache, lattr)
         if (allocated(error)) return
         call model%solve(mol, solver, cache, error, energy=energy, unit=output_unit)
         if (allocated(error)) exit lp
         er = sum(energy)

         energy(:) = 0.0_wp
         eps(jc, ic) = eps(jc, ic) - 2 * step
         mol%xyz(:, :) = matmul(eps, xyz)
         mol%lattice(:, :) = matmul(eps, lattice)
         lattr(:, :) = matmul(eps, trans)
         call model%update(mol, error, cache, lattr)
         if (allocated(error)) return
         call model%solve(mol, solver, cache, error, energy=energy, unit=output_unit)
         if (allocated(error)) exit lp
         el = sum(energy)

         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = xyz
         mol%lattice(:, :) = lattice
         lattr(:, :) = trans
         numsigma(jc, ic) = 0.5_wp * (er - el) / step
      end do
   end do lp
   if (allocated(error)) return

   energy(:) = 0.0_wp
   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, unit=output_unit)
   if (allocated(error)) return
   call model%get_electrostatic_gradient(mol, cache, error, gradient, sigma)
   if (allocated(error)) return

   if (any(abs(sigma(:, :) - numsigma(:, :)) > thr2)) then
      call test_failed(error, "Derivative of energy does not match")
      print"(a)", "Energy strain:"
      print"(3es21.14)", sigma
      print"(a)", "numsigma:"
      print"(3es21.14)", numsigma
      print"(a)", "diff:"
      print"(3es21.14)", sigma - numsigma
   end if

end subroutine test_numsigma

subroutine test_dbdr(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   real(wp), parameter :: tol = 1.0e-15_wp
   integer, parameter :: maxiter = 1000
   integer, parameter :: verbosity = 0

   integer :: iat, ic
   real(wp), parameter :: cutoff = 25.0_wp
   real(wp), parameter :: step = 1.0e-6_wp
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: dbdr(:, :, :), dbdL(:, :, :)
   real(wp), allocatable :: numgrad(:, :, :), xvecr(:), xvecl(:)
   type(mchrg_cache), allocatable :: cache

   call new_cg_test_solver(mol, model, tol, maxiter, verbosity, solver, error)
   if (allocated(error)) return

   allocate(cache)

   allocate (xvecr(mol%nat + 1), xvecl(mol%nat + 1), &
      & numgrad(3, mol%nat, mol%nat), &
      & dbdr(3, mol%nat, mol%nat), dbdL(3, 3, mol%nat))

   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans, error)
   if (allocated(error)) return

   lp: do iat = 1, mol%nat
      do ic = 1, 3
         ! Right-hand side
         xvecr(:) = 0.0_wp
         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%get_xvec(mol, cache, xvecr)

         ! Left-hand side
         xvecl(:) = 0.0_wp
         mol%xyz(ic, iat) = mol%xyz(ic, iat) - 2 * step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%get_xvec(mol, cache, xvecl)

         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         numgrad(ic, iat, :) = 0.5_wp * (xvecr(:mol%nat) - xvecl(:mol%nat)) / step
      end do
   end do lp

   ! Analytical gradient
   call model%update(mol, error, cache, trans, qcp=.true.)
   if (allocated(error)) return
   call model%get_xvec(mol, cache, xvecl) ! need to call this for xtmp in cache (eeqbc)
   call model%get_xvec_derivs(mol, cache, dbdr, dbdL)

   if (any(abs(dbdr(:, :, :) - numgrad(:, :, :)) > thr2)) then
      call test_failed(error, "Derivative of the b vector does not match")
      print"(a)", "dbdr:"
      print"(3es21.14)", dbdr
      print"(a)", "numgrad:"
      print"(3es21.14)", numgrad
      print"(a)", "diff:"
      print"(3es21.14)", dbdr - numgrad
   end if

end subroutine test_dbdr

subroutine test_dbdL(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   real(wp), parameter :: tol = 1.0e-15_wp
   integer, parameter :: maxiter = 1000
   integer, parameter :: verbosity = 0

   integer :: iat, ic, jc
   real(wp), parameter :: cutoff = 25.0_wp
   real(wp), parameter :: step = 1.0e-6_wp, unity(3, 3) = reshape(&
   & [1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: dbdr(:, :, :), dbdL(:, :, :)
   real(wp), allocatable :: numsigma(:, :, :), xvecr(:), xvecl(:)
   real(wp), allocatable :: xyz(:, :), lattice(:, :), lattr(:, :)
   real(wp) :: eps(3, 3)
   type(mchrg_cache), allocatable :: cache

   call new_cg_test_solver(mol, model, tol, maxiter, verbosity, solver, error)
   if (allocated(error)) return

   allocate(cache)

   allocate (xvecr(mol%nat + 1), xvecl(mol%nat + 1), &
      & numsigma(3, 3, mol%nat), &
      & dbdr(3, mol%nat, mol%nat), dbdL(3, 3, mol%nat), xyz(3, mol%nat), lattice(3, 3))

   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans, error)
   if (allocated(error)) return

   numsigma = 0.0_wp

   eps(:, :) = unity
   xyz(:, :) = mol%xyz
   lattice(:, :) = mol%lattice
   allocate(lattr(3, size(trans,2)), source=0.0_wp)
   lp: do ic = 1, 3
      do jc = 1, 3
         ! Right-hand side
         xvecr(:) = 0.0_wp
         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = matmul(eps, xyz)
         mol%lattice(:, :) = matmul(eps, lattice)
         lattr(:, :) = matmul(eps, trans)
         call model%update(mol, error, cache, lattr)
         if (allocated(error)) return
         call model%get_xvec(mol, cache, xvecr)

         ! Left-hand side
         xvecl(:) = 0.0_wp
         eps(jc, ic) = eps(jc, ic) - 2 * step
         mol%xyz(:, :) = matmul(eps, xyz)
         mol%lattice(:, :) = matmul(eps, lattice)
         lattr(:, :) = matmul(eps, trans)
         call model%update(mol, error, cache, lattr)
         if (allocated(error)) return
         call model%get_xvec(mol, cache, xvecl)

         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = xyz
         mol%lattice(:, :) = lattice
         lattr(:, :) = trans
         do iat = 1, mol%nat
            numsigma(jc, ic, iat) = 0.5_wp * (xvecr(iat) - xvecl(iat)) / step
         end do
      end do
   end do lp

   ! Analytical gradient
   call model%update(mol, error, cache, trans, qcp=.true.)
   if (allocated(error)) return
   call model%get_xvec(mol, cache, xvecl) ! need to call this for xtmp in cache (eeqbc)
   call model%get_xvec_derivs(mol, cache, dbdr, dbdL)

   if (any(abs(dbdL(:, :, :) - numsigma(:, :, :)) > thr2)) then
      call test_failed(error, "Derivative of the b vector does not match")
      print"(a)", "dbdL:"
      print"(3es21.14)", dbdL
      print"(a)", "numsigma:"
      print"(3es21.14)", numsigma
      print"(a)", "diff:"
      print"(3es21.14)", dbdL - numsigma
   end if

end subroutine test_dbdL

subroutine test_dadr(error, mol, model)

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   real(wp), parameter :: tol = 1.0e-15_wp
   integer, parameter :: maxiter = 1000
   integer, parameter :: verbosity = 0

   integer :: iat, ic, jat, kat, ndim
   real(wp), parameter :: cutoff = 25.0_wp
   real(wp), parameter :: step = 1.0e-6_wp
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: qvec(:), numgrad(:, :, :),  numtrace(:, :)
   real(wp), allocatable :: amatr1(:, :), amatr2(:, :), amatl1(:, :), amatl2(:, :)
   type(mchrg_cache), allocatable :: cache
   real(wp), allocatable :: dadr(:, :, :), dadL(:, :, :)

   ! The Coulomb matrix is always bordered by the charge constraint
   ndim = mol%nat + 1
   call new_cg_test_solver(mol, model, tol, maxiter, verbosity, solver, error)
   if (allocated(error)) return

   allocate(cache)

   allocate (amatr1(ndim, ndim), amatl1(ndim, ndim), amatr2(ndim, ndim), &
      & amatl2(ndim, ndim), numtrace(3, mol%nat), numgrad(3, mol%nat, ndim), &
      & qvec(mol%nat))

   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans, error)
   if (allocated(error)) return

   ! Obtain the vector of charges
   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, qvec=qvec, unit=output_unit)
   if (allocated(error)) return

   numgrad = 0.0_wp

   lp: do iat = 1, mol%nat
      do ic = 1, 3
         amatr1(:, :) = 0.0_wp
         amatr2(:, :) = 0.0_wp
         amatl1(:, :) = 0.0_wp
         amatl2(:, :) = 0.0_wp

         ! First right-hand side (x+h)
         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%get_coulomb_matrix(mol, cache)
         amatr1 = cache%amat

         ! Second right-hand side (x+2h)
         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%get_coulomb_matrix(mol, cache)
         amatr2 = cache%amat

         ! Return to original position before calculating left sides
         mol%xyz(ic, iat) = mol%xyz(ic, iat) - 2 * step

         ! First left-hand side (x-h)
         mol%xyz(ic, iat) = mol%xyz(ic, iat) - step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%get_coulomb_matrix(mol, cache)
         amatl1 = cache%amat

         ! Second left-hand side (x-2h)
         mol%xyz(ic, iat) = mol%xyz(ic, iat) - step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%get_coulomb_matrix(mol, cache)
         amatl2 = cache%amat

         ! Return to original position
         mol%xyz(ic, iat) = mol%xyz(ic, iat) + 2*step

         do kat = 1, mol%nat
            do jat = 1, mol%nat
               ! Numerical gradient using 4-step central difference formula
               ! f'(x) ≈ [f(x-2h) - 8f(x-h) + 8f(x+h) - f(x+2h)]/(12h)
               numgrad(ic, iat, kat) = numgrad(ic, iat, kat) + &
                  & qvec(jat)*(amatl2(kat, jat) - 8.0_wp*amatl1(kat, jat) + &
                  & 8.0_wp*amatr1(kat, jat) - amatr2(kat, jat))/(12.0_wp*step)
            end do
         end do
      end do
   end do lp

   ! Analytical gradient
   call model%update(mol, error, cache, trans, qcp=.true.)
   if (allocated(error)) return
   allocate(dadr(3, mol%nat, ndim), dadL(3, 3, ndim))
   call model%get_coulomb_derivs(mol, cache, qvec, dadr, dadL)

   if (any(abs(dadr(:, :, :) - numgrad(:, :, :)) > thr2)) then
      call test_failed(error, "Derivative of the A matrix does not match")
      print"(a)", "dadr:"
      print"(3es21.12)", dadr
      print"(a)", "numgrad:"
      print"(3es21.12)", numgrad
      print"(a)", "diff:"
      print"(3es21.12)", dadr - numgrad
   end if

end subroutine test_dadr

subroutine test_dadL(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   real(wp), parameter :: tol = 1.0e-118_wp
   integer, parameter :: maxiter = 1000
   integer, parameter :: verbosity = 0

   integer :: ic, jc, iat, ndim
   real(wp) :: thr2_local
   real(wp), parameter :: cutoff = 25.0_wp
   real(wp), parameter :: step = 1.0e-6_wp, unity(3, 3) = reshape(&
   & [1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: xyz(:, :), lattice(:, :), lattr(:, :)
   real(wp), allocatable :: qvec(:), numsigma(:, :, :), amatr(:, :), amatl(:, :)
   real(wp) :: eps(3, 3)
   type(mchrg_cache), allocatable :: cache
   real(wp), allocatable :: dadr(:, :, :), dadL(:, :, :)

   ! The Coulomb matrix is always bordered by the charge constraint
   ndim = mol%nat + 1
   call new_cg_test_solver(mol, model, tol, maxiter, verbosity, solver, error)
   if (allocated(error)) return

   allocate(cache)

   allocate (amatr(ndim, ndim), amatl(ndim, ndim), xyz(3, mol%nat), &
      & numsigma(3, 3, ndim), qvec(mol%nat), lattice(3, 3))

   ! Set tolerance higher if testing eeqbc model
   select type (model)
   type is (eeqbc_model)
      thr2_local = 3.0_wp*thr2
   class default
      thr2_local = thr2
   end select

   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans, error)
   if (allocated(error)) return

   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, qvec=qvec, unit=output_unit)
   if (allocated(error)) return

   numsigma = 0.0_wp

   eps(:, :) = unity
   xyz(:, :) = mol%xyz
   lattice(:, :) = mol%lattice
   allocate(lattr(3, size(trans,2)), source=0.0_wp)
   lp: do ic = 1, 3
      do jc = 1, 3
         amatr(:, :) = 0.0_wp
         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = matmul(eps, xyz)
         mol%lattice(:, :) = matmul(eps, lattice)
         lattr(:, :) = matmul(eps, trans)
         call model%update(mol, error, cache, lattr)
         if (allocated(error)) return
         call model%get_coulomb_matrix(mol, cache)
         if (allocated(error)) exit lp
         amatr = cache%amat

         amatl(:, :) = 0.0_wp
         eps(jc, ic) = eps(jc, ic) - 2 * step
         mol%xyz(:, :) = matmul(eps, xyz)
         mol%lattice(:, :) = matmul(eps, lattice)
         lattr(:, :) = matmul(eps, trans)
         call model%update(mol, error, cache, lattr)
         if (allocated(error)) return
         call model%get_coulomb_matrix(mol, cache)
         if (allocated(error)) exit lp
         amatl = cache%amat

         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = xyz
         mol%lattice(:, :) = lattice
         lattr(:, :) = trans
         do iat = 1, mol%nat
            ! Numerical sigma of the a matrix
            numsigma(jc, ic, :) = numsigma(jc, ic, :) + &
               & 0.5_wp*qvec(iat)*(amatr(iat, :) - amatl(iat, :))/step
         end do
      end do
   end do lp
   if (allocated(error)) return

   call model%update(mol, error, cache, trans, qcp=.true.)
   if (allocated(error)) return
   allocate(dadr(3, mol%nat, ndim), dadL(3, 3, ndim))
   call model%get_coulomb_derivs(mol, cache, qvec, dadr, dadL)
   if (allocated(error)) return

   if (any(abs(dadL(:, :, :) - numsigma(:, :, :)) > thr2_local)) then
      call test_failed(error, "Derivative of the A matrix does not match")
      print"(a)", "dadL:"
      print"(3es21.12)", dadL
      print"(a)", "numsigma:"
      print"(3es21.12)", numsigma
      print"(a)", "diff:"
      print"(3es21.12)", dadL - numsigma
   end if

end subroutine test_dadL

subroutine test_numdqdr(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   type(mchrg_cache), allocatable :: cache

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   integer, parameter :: verbosity = 0

   integer :: iat, ic, ndim
   real(wp), parameter :: cutoff = 25.0_wp
   real(wp), parameter :: step = 1.0e-6_wp
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: ql(:), qr(:), dqdr(:, :, :), dqdL(:, :, :)
   real(wp), allocatable :: numdr(:, :, :)

   allocate(direct_input :: solver_input)
   select type (solver_input)
   type is (direct_input)
      solver_input%verbosity = verbosity
      ndim = mol%nat+1
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   allocate (cache)

   allocate (ql(mol%nat), qr(mol%nat), dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat), &
      & numdr(3, mol%nat, mol%nat))

   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans, error)
   if (allocated(error)) return

   lp: do iat = 1, mol%nat
      do ic = 1, 3
         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%solve(mol, solver, cache, error, qvec=qr, unit=output_unit)
         if (allocated(error)) exit lp

         mol%xyz(ic, iat) = mol%xyz(ic, iat) - 2 * step
         call model%update(mol, error, cache, trans)
         if (allocated(error)) return
         call model%solve(mol, solver, cache, error, qvec=ql, unit=output_unit)
         if (allocated(error)) exit lp

         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         numdr(ic, iat, :) = 0.5_wp * (qr - ql) / step
      end do
   end do lp
   if (allocated(error)) return

   call model%update(mol, error, cache, trans, qcp=.true.)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, unit=output_unit)
   if (allocated(error)) return
   call model%get_charge_derivs(mol, solver, cache, error, dqdr=dqdr, dqdL=dqdL)
   if (allocated(error)) return

   if (any(abs(dqdr(:, :, :) - numdr(:, :, :)) > thr2)) then
      call test_failed(error, "Derivative of charges does not match")
      print"(a)", "Charge gradient:"
      print"(3es21.14)", dqdr
      print"(a)", "numgrad:"
      print"(3es21.14)", numdr
      print"(a)", "diff:"
      print"(3es21.14)", dqdr - numdr
   end if

end subroutine test_numdqdr

subroutine test_numdqdL(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   type(mchrg_cache), allocatable :: cache

   ! Solver variables
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   integer, parameter :: verbosity = 0

   integer :: ic, jc, ndim
   real(wp), parameter :: cutoff = 25.0_wp
   real(wp), parameter :: step = 1.0e-6_wp, unity(3, 3) = reshape(&
      & [1, 0, 0, 0, 1, 0, 0, 0, 1], [3, 3])
   real(wp), allocatable :: trans(:, :)
   real(wp), allocatable :: qr(:), ql(:), dqdr(:, :, :), dqdL(:, :, :)
   real(wp), allocatable :: lattr(:, :), xyz(:, :), lattice(:, :), numdL(:, :, :)
   real(wp) :: eps(3, 3)

   allocate(direct_input :: solver_input)
   select type (solver_input)
   type is (direct_input)
      solver_input%verbosity = verbosity
      ndim = mol%nat + 1
   end select
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   allocate (cache)

   allocate (qr(mol%nat), ql(mol%nat), dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat), &
      & xyz(3, mol%nat), lattice(3, 3), numdL(3, 3, mol%nat))

   call get_lattice_points(mol%periodic, mol%lattice, cutoff, trans, error)
   if (allocated(error)) return

   eps(:, :) = unity
   xyz(:, :) = mol%xyz
   lattice(:, :) = mol%lattice
   allocate(lattr(3, size(trans,2)), source=0.0_wp)
   lp: do ic = 1, 3
      do jc = 1, 3
         qr = 0.0_wp
         ql = 0.0_wp
         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = matmul(eps, xyz)
         mol%lattice(:, :) = matmul(eps, lattice)
         lattr(:, :) = matmul(eps, trans)
         call model%update(mol, error, cache, lattr)
         if (allocated(error)) return
         call model%solve(mol, solver, cache, error, qvec=qr, unit=output_unit)
         if (allocated(error)) exit lp

         eps(jc, ic) = eps(jc, ic) - 2 * step
         mol%xyz(:, :) = matmul(eps, xyz)
         mol%lattice(:, :) = matmul(eps, lattice)
         lattr(:, :) = matmul(eps, trans)
         call model%update(mol, error, cache, lattr)
         if (allocated(error)) return
         call model%solve(mol, solver, cache, error, qvec=ql, unit=output_unit)
         if (allocated(error)) exit lp

         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = xyz
         mol%lattice(:, :) = lattice
         lattr(:, :) = trans
         numdL(jc, ic, :) = 0.5_wp * (qr - ql) / step
      end do
   end do lp
   if (allocated(error)) return

   call model%update(mol, error, cache, trans, qcp=.true.)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, unit=output_unit)
   if (allocated(error)) return
   call model%get_charge_derivs(mol, solver, cache, error, dqdr=dqdr, dqdL=dqdL)
   if (allocated(error)) return

   if (any(abs(dqdL(:, :, :) - numdL(:, :, :)) > thr2)) then
      call test_failed(error, "Derivative of charges does not match")
      print"(a)", "dqdL:"
      print"(3es21.14)", dqdL
      print"(a)", "numdL:"
      print"(3es21.14)", numdL
      print"(a)", "diff:"
      print"(3es21.14)", dqdL - numdL
   end if

end subroutine test_numdqdL


subroutine test_eeq_q_cyanamide(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), parameter :: ref(40) = [&
      & 3.47273696479028E-1_wp, 3.47272705640278E-1_wp, 3.47276492903757E-1_wp, &
      & 3.47266922178372E-1_wp, 3.47288439460222E-1_wp, 3.47296528581104E-1_wp, &
      & 3.47299555433954E-1_wp, 3.47299047247052E-1_wp, 3.45885448217350E-1_wp, &
      & 3.45873984082493E-1_wp, 3.45887979518354E-1_wp, 3.45877189683509E-1_wp, &
      & 3.45902103370717E-1_wp, 3.45901899732055E-1_wp, 3.45900074770728E-1_wp, &
      & 3.45903507923264E-1_wp, 3.58994427905607E-1_wp, 3.58985684782732E-1_wp, &
      & 3.58998551488422E-1_wp, 3.58988652945658E-1_wp, 3.58988114752453E-1_wp, &
      & 3.58995533629615E-1_wp, 3.58994816858005E-1_wp, 3.58999419102355E-1_wp, &
      &-5.86636852376127E-1_wp, -5.86601030236743E-1_wp, -5.86624269538247E-1_wp, &
      &-5.86579192001341E-1_wp, -5.86653588719858E-1_wp, -5.86668553721632E-1_wp, &
      &-5.86666673919406E-1_wp, -5.86674064898724E-1_wp, -4.65527015747563E-1_wp, &
      &-4.65525637708556E-1_wp, -4.65544375954505E-1_wp, -4.65538830945940E-1_wp, &
      &-4.65527785578439E-1_wp, -4.65531681382055E-1_wp, -4.65525608429872E-1_wp, &
      &-4.65525615528058E-1_wp]

   call get_structure(mol, "X23", "cyanamide")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call gen_test(error, mol, model, qref=ref)

end subroutine test_eeq_q_cyanamide

subroutine test_eeq_e_formamide(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), parameter :: ref(24) = [&
      & 4.01820317641654E-1_wp, 4.01826970293720E-1_wp, 4.01778618929479E-1_wp, &
      & 4.01801620737470E-1_wp, 4.30133215169721E-1_wp, 4.30106241841606E-1_wp, &
      & 4.30086201257569E-1_wp, 4.30109482177700E-1_wp, 1.90391275024117E-1_wp, &
      & 1.90392904370205E-1_wp, 1.90395221896776E-1_wp, 1.90398527506004E-1_wp, &
      & 3.33798778194706E-1_wp, 3.33779134873342E-1_wp, 3.33806406791101E-1_wp, &
      & 3.33823483957318E-1_wp, -8.35501801552089E-1_wp, -8.35481140201114E-1_wp, &
      &-8.35408885793269E-1_wp, -8.35455735270754E-1_wp, -6.31069087329033E-1_wp, &
      &-6.31049654240399E-1_wp, -6.31075181828650E-1_wp, -6.31071707101107E-1_wp]

   call get_structure(mol, "X23", "formamide")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call gen_test(error, mol, model, eref=ref)

end subroutine test_eeq_e_formamide

subroutine test_eeq_dbdr_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "CO2")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_dbdr(error, mol, model)

end subroutine test_eeq_dbdr_co2

subroutine test_eeq_dbdL_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "CO2")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_dbdL(error, mol, model)

end subroutine test_eeq_dbdL_co2

subroutine test_eeq_dadr_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "CO2")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_dadr(error, mol, model)

end subroutine test_eeq_dadr_co2

subroutine test_eeq_dadL_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "CO2")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_dadL(error, mol, model)

end subroutine test_eeq_dadL_co2

subroutine test_eeq_g_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "CO2")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numgrad(error, mol, model)

end subroutine test_eeq_g_co2

subroutine test_eeq_s_ice(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "ICE10", "vi")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numsigma(error, mol, model)

end subroutine test_eeq_s_ice

subroutine test_eeq_dqdr_urea(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "urea")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdr(error, mol, model)

end subroutine test_eeq_dqdr_urea

subroutine test_eeq_dqdL_oxacb(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "oxacb")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdL(error, mol, model)

end subroutine test_eeq_dqdL_oxacb


subroutine test_eeqbc_dbdr_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "CO2")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_dbdr(error, mol, model)

end subroutine test_eeqbc_dbdr_co2

subroutine test_eeqbc_dbdL_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "CO2")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_dbdL(error, mol, model)

end subroutine test_eeqbc_dbdL_co2

subroutine test_eeqbc_dadr_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "CO2")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_dadr(error, mol, model)

end subroutine test_eeqbc_dadr_co2


!> Compact skew cell probes nonlocal widths and their periodic self images
subroutine test_eeqbc_response_znoh(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call new(mol, [30, 8, 1], reshape([ &
      & 0.0_wp, 0.0_wp, 0.0_wp, 3.0_wp, 0.1_wp, 0.2_wp, &
      & 0.5_wp, 2.0_wp, 0.3_wp], [3, 3]), charge=1.0_wp, &
      & lattice=reshape([5.1_wp, 0.0_wp, 0.0_wp, 0.4_wp, 6.2_wp, 0.0_wp, &
      & 0.2_wp, 0.7_wp, 7.1_wp], [3, 3]), periodic=[.true., .true., .true.])
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_dadr(error, mol, model)
   if (allocated(error)) return
   call test_dadL(error, mol, model)
   if (allocated(error)) return
   call test_numdqdr(error, mol, model)

end subroutine test_eeqbc_response_znoh

subroutine test_eeqbc_dadL_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "CO2")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_dadL(error, mol, model)

end subroutine test_eeqbc_dadL_co2

subroutine test_eeqbc_g_co2(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "CO2")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_numgrad(error, mol, model)

end subroutine test_eeqbc_g_co2

subroutine test_eeqbc_s_ice(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "ICE10", "vi")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_numsigma(error, mol, model)

end subroutine test_eeqbc_s_ice

subroutine test_eeqbc_dqdr_urea(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "urea")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdr(error, mol, model)

end subroutine test_eeqbc_dqdr_urea

subroutine test_eeqbc_dqdL_oxacb(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "oxacb")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call test_numdqdL(error, mol, model)

end subroutine test_eeqbc_dqdL_oxacb


!> Run all finite-difference derivative checks for a given structure and model
subroutine check_all_derivs(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   call test_dbdr(error, mol, model)
   if (allocated(error)) return

   call test_dbdL(error, mol, model)
   if (allocated(error)) return

   call test_dadr(error, mol, model)
   if (allocated(error)) return

   call test_dadL(error, mol, model)
   if (allocated(error)) return

   call test_numgrad(error, mol, model)
   if (allocated(error)) return

   call test_numsigma(error, mol, model)
   if (allocated(error)) return

   call test_numdqdr(error, mol, model)
   if (allocated(error)) return

   call test_numdqdL(error, mol, model)

end subroutine check_all_derivs


!> Test 1D periodic EEQ across all mask orientations, nonperiodic columns, and charge check
subroutine test_eeq_1d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   real(wp), parameter :: lat_act(3, 1) = reshape(a_wire, [3, 1])

   call check_reduced_pbc(error, 1, mchrg_model%eeq2019, xyz_wire, lat_act, &
      & charge=0.0_wp, reject_charge=1.0_wp)

end subroutine test_eeq_1d


!> Test 2D periodic EEQ across all mask orientations, nonperiodic column, and charge check
subroutine test_eeq_2d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   real(wp), parameter :: lat_act(3, 2) = reshape([a1_slab, a2_slab], [3, 2])

   call check_reduced_pbc(error, 2, mchrg_model%eeq2019, xyz_slab, lat_act, &
      & charge=0.0_wp, reject_charge=-1.0_wp)

end subroutine test_eeq_2d


!> Test 1D periodic EEQBC across all mask orientations, nonperiodic columns, and derivatives
subroutine test_eeqbc_1d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   real(wp), parameter :: lat_act(3, 1) = reshape(a_wire, [3, 1])

   call check_reduced_pbc(error, 1, mchrg_model%eeqbc2025, xyz_wire, lat_act, &
      & charge=1.0_wp)

end subroutine test_eeqbc_1d


!> Test 2D periodic EEQBC across all mask orientations, nonperiodic column, and derivatives
subroutine test_eeqbc_2d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   real(wp), parameter :: lat_act(3, 2) = reshape([a1_slab, a2_slab], [3, 2])

   call check_reduced_pbc(error, 2, mchrg_model%eeqbc2025, xyz_slab, lat_act, &
      & charge=-1.0_wp)

end subroutine test_eeqbc_2d


!> Verify mask-orientation invariance, nonperiodic-column independence, optional
!> charged-cell rejection, and analytical derivatives for 1D or 2D periodicity
subroutine check_reduced_pbc(error, ndim, model_id, xyz, lat_active, charge, &
   & reject_charge)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Periodic dimensionality (1 or 2)
   integer, intent(in) :: ndim

   !> Charge model selector from mchrg_model
   integer, intent(in) :: model_id

   !> Cartesian coordinates for znoh_num (3, 3)
   real(wp), intent(in) :: xyz(3, 3)

   !> Active periodic lattice vectors (3, ndim)
   real(wp), intent(in) :: lat_active(:, :)

   !> Total molecular charge
   real(wp), intent(in) :: charge

   !> Optional nonzero charge expected to be rejected
   real(wp), intent(in), optional :: reject_charge

   logical, parameter :: masks_1d(3, 3) = reshape([ &
      & .true., .false., .false., &
      & .false., .true., .false., &
      & .false., .false., .true.], [3, 3])
   logical, parameter :: masks_2d(3, 3) = reshape([ &
      & .true., .true., .false., &
      & .true., .false., .true., &
      & .false., .true., .true.], [3, 3])
   integer, parameter :: p1_2d(3) = [1, 1, 2]
   integer, parameter :: p2_2d(3) = [2, 3, 3]
   integer, parameter :: np_2d(3) = [3, 2, 1]
   real(wp), parameter :: weights(3) = [0.5_wp, -0.8_wp, 0.3_wp]

   type(error_type), allocatable :: expected
   type(structure_type) :: mol, mol_big
   class(mchrg_model_type), allocatable :: model
   type(mchrg_cache) :: c1, c2
   logical :: mask(3)
   real(wp) :: lat1(3, 3), lat2(3, 3)
   real(wp) :: q1(3), q2(3), q_ref(3), dqdr1(3, 3, 3), dqdr2(3, 3, 3), dqdr_ref(3, 3, 3)
   real(wp) :: dqdL1(3, 3, 3), dqdL2(3, 3, 3), h1(9, 9), h2(9, 9), h_ref(9, 9)
   integer :: imask

   do imask = 1, 3
      lat1 = 0.0_wp
      lat2 = 0.0_wp
      if (ndim == 1) then
         mask = masks_1d(:, imask)
         lat1(:, imask) = lat_active(:, 1)
         lat1(:, mod(imask, 3) + 1) = [0.0_wp, 20.0_wp, 0.0_wp]
         lat1(:, mod(imask + 1, 3) + 1) = [0.0_wp, 0.0_wp, 20.0_wp]
         lat2(:, imask) = lat_active(:, 1)
         lat2(:, mod(imask, 3) + 1) = [15.0_wp, 200.0_wp, -30.0_wp]
         lat2(:, mod(imask + 1, 3) + 1) = [-40.0_wp, 10.0_wp, 250.0_wp]
      else
         mask = masks_2d(:, imask)
         lat1(:, p1_2d(imask)) = lat_active(:, 1)
         lat1(:, p2_2d(imask)) = lat_active(:, 2)
         lat1(:, np_2d(imask)) = [0.0_wp, 0.0_wp, 20.0_wp]
         lat2(:, p1_2d(imask)) = lat_active(:, 1)
         lat2(:, p2_2d(imask)) = lat_active(:, 2)
         lat2(:, np_2d(imask)) = [35.0_wp, -70.0_wp, 200.0_wp]
      end if

      call new(mol, znoh_num, xyz, charge=charge, lattice=lat1, periodic=mask)
      call new(mol_big, znoh_num, xyz, charge=charge, lattice=lat2, periodic=mask)

      call new_test_model(mol, model_id, model, error)
      if (allocated(error)) return

      call get_charges(model, mol, error, q1, dqdr1, dqdL1, cache=c1)
      if (allocated(error)) return

      call get_charges(model, mol_big, error, q2, dqdr2, dqdL2, cache=c2)
      if (allocated(error)) return

      h1 = 0.0_wp
      call add_charge_hessian(model, mol, error, weights, h1, c1)
      if (allocated(error)) return

      h2 = 0.0_wp
      call add_charge_hessian(model, mol_big, error, weights, h2, c2)
      if (allocated(error)) return

      if (abs(sum(q1) - charge) > thr) then
         call test_failed(error, "Reduced-PBC total charge constraint violated")
         return
      end if
      if (maxval(abs(q1 - q2)) > thr .or. maxval(abs(dqdr1 - dqdr2)) > thr &
         & .or. maxval(abs(dqdL1 - dqdL2)) > thr &
         & .or. maxval(abs(h1 - h2)) > 1.0e-11_wp) then
         call test_failed(error, "Reduced-PBC results depend on nonperiodic lattice vectors")
         return
      end if
      if (imask == 1) then
         q_ref = q1
         dqdr_ref = dqdr1
         h_ref = h1
      else if (maxval(abs(q1 - q_ref)) > thr &
         & .or. maxval(abs(dqdr1 - dqdr_ref)) > thr &
         & .or. maxval(abs(h1 - h_ref)) > 1.0e-11_wp) then
         call test_failed(error, "Reduced-PBC results depend on periodic mask index")
         return
      end if
   end do

   if (present(reject_charge)) then
      mol_big%charge = reject_charge
      call get_charges(model, mol_big, expected, q2)
      if (.not. allocated(expected)) then
         call test_failed(error, "Charged reduced-PBC EEQ cell was not rejected")
         return
      end if
   end if

   call check_all_derivs(error, mol, model)

end subroutine check_reduced_pbc


!> Validate analytical gradients, strain derivatives, and response on strongly
!> anisotropic and skewed cells in 1D, 2D, and 3D
subroutine test_anisotropic_skewed_pbc(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   real(wp), parameter :: xyz_1d(3, 3) = reshape([ &
      & 0.0_wp,  0.0_wp,  0.0_wp, &
      & 3.8_wp, -2.5_wp,  1.2_wp, &
      & -2.1_wp, 3.4_wp,  2.1_wp], [3, 3])
   real(wp), parameter :: lat_1d(3, 3) = reshape([ &
      & 0.0_wp, 0.0_wp,  0.0_wp, &
      & 0.0_wp, 0.0_wp,  0.0_wp, &
      & 1.4_wp, -0.9_wp, 4.6_wp], [3, 3])
   real(wp), parameter :: xyz_2d(3, 3) = reshape([ &
      & 0.0_wp, 0.0_wp, -0.5_wp, &
      & 2.1_wp, 5.2_wp,  0.9_wp, &
      & 4.3_wp, 9.8_wp, -1.1_wp], [3, 3])
   real(wp), parameter :: lat_2d(3, 3) = reshape([ &
      & 4.5_wp,  0.2_wp,  0.1_wp, &
      & 6.8_wp, 17.5_wp, -0.6_wp, &
      & 0.0_wp,  0.0_wp,  0.0_wp], [3, 3])
   real(wp), parameter :: lat_3d(3, 3) = reshape([ &
      & 4.6_wp,  0.1_wp,  0.0_wp, &
      & 3.9_wp,  5.1_wp,  0.2_wp, &
      & 0.4_wp, -0.5_wp, 24.0_wp], [3, 3])

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call new(mol, znoh_num, xyz_1d, lattice=lat_1d, periodic=[.false., .false., .true.])
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return

   call test_numgrad(error, mol, model)
   if (allocated(error)) return

   call test_numsigma(error, mol, model)
   if (allocated(error)) return

   call new(mol, znoh_num, xyz_2d, lattice=lat_2d, periodic=[.true., .true., .false.])
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return

   call test_numgrad(error, mol, model)
   if (allocated(error)) return

   call test_numsigma(error, mol, model)
   if (allocated(error)) return

   call test_numdqdL(error, mol, model)
   if (allocated(error)) return

   call new(mol, znoh_num, znoh_xyz, lattice=lat_3d, periodic=[.true., .true., .true.])
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return

   call test_numgrad(error, mol, model)
   if (allocated(error)) return

   call test_numsigma(error, mol, model)

end subroutine test_anisotropic_skewed_pbc


!> Verify that cached calculations match fresh calculations and that repeated
!> geometry/dimensionality/model updates invalidate and regenerate the cache
subroutine test_cache_invalidation(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   real(wp), parameter :: zero(3) = 0.0_wp
   real(wp), parameter :: lat_1d(3, 3) = reshape([a_wire, zero, zero], [3, 3])
   real(wp), parameter :: lat_2d(3, 3) = reshape([a1_slab, zero, a2_slab], [3, 3])

   type(structure_type) :: mol
   type(mchrg_cache) :: shared_cache

   ! Step 1: 3D periodic EEQ
   call new(mol, znoh_num, znoh_xyz, lattice=znoh_lat, periodic=[.true., .true., .true.])
   call check_shared_vs_fresh(error, mol, mchrg_model%eeq2019, shared_cache)
   if (allocated(error)) return

   ! Step 2: 1D periodic EEQ on the same cache
   call new(mol, znoh_num, znoh_xyz, lattice=lat_1d, periodic=[.true., .false., .false.])
   call check_shared_vs_fresh(error, mol, mchrg_model%eeq2019, shared_cache)
   if (allocated(error)) return

   ! Step 3: 2D periodic EEQ with perturbed geometry on the same cache
   call new(mol, znoh_num, 1.08_wp * znoh_xyz, lattice=lat_2d, &
      & periodic=[.true., .false., .true.])
   call check_shared_vs_fresh(error, mol, mchrg_model%eeq2019, shared_cache)
   if (allocated(error)) return

   ! Step 4: 0D molecular EEQ on the same cache
   call new(mol, znoh_num, znoh_xyz)
   call check_shared_vs_fresh(error, mol, mchrg_model%eeq2019, shared_cache)
   if (allocated(error)) return

   ! Step 5: Switch model type to charged 1D EEQBC on the same cache
   call new(mol, znoh_num, znoh_xyz, charge=1.0_wp, lattice=lat_1d, &
      & periodic=[.true., .false., .false.])
   call check_shared_vs_fresh(error, mol, mchrg_model%eeqbc2025, shared_cache)
   if (allocated(error)) return

   ! Step 6: Switch back to 2D EEQ with scaled lattice on the same cache
   call new(mol, znoh_num, znoh_xyz, lattice=1.25_wp * lat_2d, &
      & periodic=[.true., .false., .true.])
   call check_shared_vs_fresh(error, mol, mchrg_model%eeq2019, shared_cache)

end subroutine test_cache_invalidation


!> Compare a calculation reusing shared_cache against a freshly initialized cache
subroutine check_shared_vs_fresh(error, mol, model_id, shared_cache)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure
   type(structure_type), intent(in) :: mol

   !> Charge model selector from mchrg_model
   integer, intent(in) :: model_id

   !> Persistent cache reused across geometry/model updates
   type(mchrg_cache), intent(inout) :: shared_cache

   class(mchrg_model_type), allocatable :: model
   type(mchrg_cache) :: fresh_cache
   real(wp), allocatable :: q_s(:), q_f(:), dqdr_s(:, :, :), dqdr_f(:, :, :)
   real(wp), allocatable :: dqdL_s(:, :, :), dqdL_f(:, :, :), w(:), h_s(:, :), h_f(:, :)
   integer :: n, i

   n = mol%nat
   allocate(q_s(n), q_f(n), dqdr_s(3, n, n), dqdr_f(3, n, n))
   allocate(dqdL_s(3, 3, n), dqdL_f(3, 3, n), w(n), h_s(3 * n, 3 * n), h_f(3 * n, 3 * n))
   w = [(sin(1.9_wp * real(i, wp)), i = 1, n)]

   call new_test_model(mol, model_id, model, error)
   if (allocated(error)) return

   call get_charges(model, mol, error, q_s, dqdr_s, dqdL_s, cache=shared_cache)
   if (allocated(error)) return

   call get_charges(model, mol, error, q_f, dqdr_f, dqdL_f, cache=fresh_cache)
   if (allocated(error)) return

   h_s = 0.0_wp
   call add_charge_hessian(model, mol, error, w, h_s, shared_cache)
   if (allocated(error)) return

   h_f = 0.0_wp
   call add_charge_hessian(model, mol, error, w, h_f, fresh_cache)
   if (allocated(error)) return

   if (maxval(abs(q_s - q_f)) > 1.0e-13_wp &
      & .or. maxval(abs(dqdr_s - dqdr_f)) > 1.0e-13_wp &
      & .or. maxval(abs(dqdL_s - dqdL_f)) > 1.0e-13_wp &
      & .or. maxval(abs(h_s - h_f)) > 1.0e-12_wp) then
      call test_failed(error, "Reused cache disagrees with freshly initialized cache")
   end if

end subroutine check_shared_vs_fresh


!> Regression test for DFT-D4 issue #285: 2D slab reference charges across cell shapes
subroutine test_eeq_slab_285(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   real(wp), parameter :: q2d_hex_ref(3) = [ &
      & -1.06091408_wp, 0.54516560_wp, 0.51574848_wp]
   real(wp), parameter :: q2d_ahex_ref(3) = [ &
      & -1.06069500_wp, 0.54509370_wp, 0.51560131_wp]
   real(wp), parameter :: q2d_orth_ref(3) = [ &
      & -1.06073102_wp, 0.54653780_wp, 0.51419322_wp]

   real(wp) :: lat(3, 3)

   lat = 0.0_wp
   lat(:, 1) = slab285_a1
   lat(:, 2) = slab285_a2
   call check_slab_charges(error, slab285_num, slab285_xyz, lat, q2d_hex_ref, "hexagonal")
   if (allocated(error)) return

   lat(:, 1) = [2.8_wp, 0.0_wp, 0.0_wp] * aatoau
   call check_slab_charges(error, slab285_num, slab285_xyz, lat, q2d_ahex_ref, "almost-hexagonal")
   if (allocated(error)) return

   lat(:, 2) = [0.0_wp, 2.8_wp, 0.0_wp] * aatoau
   call check_slab_charges(error, slab285_num, slab285_xyz, lat, q2d_orth_ref, "orthorhombic")

end subroutine test_eeq_slab_285


!> Check 2D slab EEQ charges against a reference vector
subroutine check_slab_charges(error, num, xyz, lat, q_ref, label)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Atomic numbers
   integer, intent(in) :: num(:)

   !> Cartesian coordinates in Bohr
   real(wp), intent(in) :: xyz(:, :)

   !> Lattice vectors in Bohr
   real(wp), intent(in) :: lat(3, 3)

   !> Reference partial charges
   real(wp), intent(in) :: q_ref(:)

   !> Cell shape label
   character(len=*), intent(in) :: label

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp) :: q(size(num))

   call new(mol, num, xyz, lattice=lat, periodic=[.true., .true., .false.])
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return

   call get_charges(model, mol, error, q)
   if (allocated(error)) return

   if (maxval(abs(q - q_ref)) > 1.0e-7_wp) then
      call test_failed(error, "2D " // label // " #285 slab charges deviate from reference")
   end if

end subroutine check_slab_charges


!> Verify 3D large-vacuum slab convergence (1/Lz dipole-sheet scaling) toward 2D EEQ
subroutine test_eeq_slab_3d_limit(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol2d, mol3d
   class(mchrg_model_type), allocatable :: model
   real(wp) :: lat(3, 3), q2d(3), q_z50(3), q_z100(3)

   lat = 0.0_wp
   lat(:, 1) = slab285_a1
   lat(:, 2) = slab285_a2
   lat(:, 3) = [0.0_wp, 0.0_wp, 50.0_wp] * aatoau

   call new(mol2d, slab285_num, slab285_xyz, lattice=lat, periodic=[.true., .true., .false.])
   call new_eeq2019_model(mol2d, model, error)
   if (allocated(error)) return

   call get_charges(model, mol2d, error, q2d)
   if (allocated(error)) return

   call new(mol3d, slab285_num, slab285_xyz, lattice=lat, periodic=[.true., .true., .true.])
   call get_charges(model, mol3d, error, q_z50)
   if (allocated(error)) return

   lat(:, 3) = [0.0_wp, 0.0_wp, 100.0_wp] * aatoau
   call new(mol3d, slab285_num, slab285_xyz, lattice=lat, periodic=[.true., .true., .true.])
   call get_charges(model, mol3d, error, q_z100)
   if (allocated(error)) return

   if (maxval(abs(q_z50 - q2d)) > 3.0e-5_wp &
      & .or. maxval(abs(q_z100 - q2d)) > 1.5e-5_wp &
      & .or. maxval(abs(50.0_wp * (q_z50 - q2d) - 100.0_wp * (q_z100 - q2d))) > 1.0e-5_wp) then
      call test_failed(error, "3D slab charges failed to converge toward 2D EEQ limit")
   end if

end subroutine test_eeq_slab_3d_limit


!> Verify linear energy scaling and charge invariance for 1D elongated supercells
subroutine test_supercell_1d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   real(wp), parameter :: lat_1d(3, 3) = reshape([ &
      & a_wire, &
      & [0.0_wp, 20.0_wp, 0.0_wp], &
      & [0.0_wp, 0.0_wp, 20.0_wp]], [3, 3])
   integer, parameter :: reps_eeq(3, 1) = reshape([4, 1, 1], [3, 1])
   integer, parameter :: reps_bc(3, 1) = reshape([3, 1, 1], [3, 1])

   type(structure_type) :: mol

   call new(mol, znoh_num, znoh_xyz, charge=0.0_wp, lattice=lat_1d, &
      & periodic=[.true., .false., .false.])

   call check_supercell_scaling(error, mol, mchrg_model%eeq2019, reps_eeq, thr)
   if (allocated(error)) return

   mol%charge = 1.0_wp
   call check_supercell_scaling(error, mol, mchrg_model%eeqbc2025, reps_bc, thr)

end subroutine test_supercell_1d


!> Verify linear energy scaling and charge invariance for 2D elongated supercells
subroutine test_supercell_2d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   real(wp), parameter :: lat_2d(3, 3) = reshape([ &
      & a1_slab, &
      & a2_slab, &
      & [0.0_wp, 0.0_wp, 25.0_wp]], [3, 3])
   integer, parameter :: reps_eeq(3, 2) = reshape([ &
      & 4, 1, 1, &
      & 2, 3, 1], [3, 2])
   integer, parameter :: reps_bc(3, 1) = reshape([2, 2, 1], [3, 1])

   type(structure_type) :: mol

   call new(mol, znoh_num, znoh_xyz, charge=0.0_wp, lattice=lat_2d, &
      & periodic=[.true., .true., .false.])

   call check_supercell_scaling(error, mol, mchrg_model%eeq2019, reps_eeq, thr)
   if (allocated(error)) return

   mol%charge = -1.0_wp
   call check_supercell_scaling(error, mol, mchrg_model%eeqbc2025, reps_bc, thr)

end subroutine test_supercell_2d


!> Verify linear energy scaling and charge invariance for 3D elongated supercells
subroutine test_supercell_3d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   integer, parameter :: reps_eeq(3, 2) = reshape([ &
      & 1, 1, 4, &
      & 2, 3, 1], [3, 2])
   integer, parameter :: reps_bc(3, 1) = reshape([2, 2, 1], [3, 1])

   type(structure_type) :: mol

   call new(mol, znoh_num, znoh_xyz, charge=0.0_wp, lattice=znoh_lat, &
      & periodic=[.true., .true., .true.])

   call check_supercell_scaling(error, mol, mchrg_model%eeq2019, reps_eeq, thr)
   if (allocated(error)) return

   mol%charge = 1.0_wp
   call check_supercell_scaling(error, mol, mchrg_model%eeqbc2025, reps_bc, thr)

end subroutine test_supercell_3d


!> Check linear extensivity of total energy and invariance of atomic energies/charges
subroutine check_supercell_scaling(error, mol, model_id, reps, tol)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Unit-cell structure
   type(structure_type), intent(in) :: mol

   !> Charge model selector from mchrg_model
   integer, intent(in) :: model_id

   !> Supercell replication factors (3, ncases)
   integer, intent(in) :: reps(:, :)

   !> Per-unit-cell comparison tolerance
   real(wp), intent(in) :: tol

   type(structure_type) :: sc
   real(wp), allocatable :: e_unit(:), q_unit(:), e_sc(:), q_sc(:)
   real(wp) :: etot_unit, etot_sc
   integer :: icase, ntot, nat, irep, offset

   call solve_cell(mol, model_id, e_unit, q_unit, error)
   if (allocated(error)) return

   nat = mol%nat
   etot_unit = sum(e_unit)

   do icase = 1, size(reps, 2)
      call make_supercell(mol, reps(1, icase), reps(2, icase), reps(3, icase), sc)
      call solve_cell(sc, model_id, e_sc, q_sc, error)
      if (allocated(error)) return

      ntot = product(reps(:, icase))
      etot_sc = sum(e_sc)

      if (abs(etot_sc - real(ntot, wp) * etot_unit) > real(ntot, wp) * tol) then
         call test_failed(error, "Supercell total energy does not scale linearly")
         return
      end if

      do irep = 0, ntot - 1
         offset = irep * nat
         if (any(abs(e_sc(offset + 1:offset + nat) - e_unit) > tol) &
            & .or. any(abs(q_sc(offset + 1:offset + nat) - q_unit) > tol)) then
            call test_failed(error, &
               & "Supercell atomic energies or charges differ from unit cell")
            return
         end if
      end do
   end do

end subroutine check_supercell_scaling


!> Replicate a periodic structure into an (n1 x n2 x n3) supercell
subroutine make_supercell(mol, n1, n2, n3, sc)

   !> Unit-cell structure
   type(structure_type), intent(in) :: mol

   !> Replication factor along lattice vector 1
   integer, intent(in) :: n1

   !> Replication factor along lattice vector 2
   integer, intent(in) :: n2

   !> Replication factor along lattice vector 3
   integer, intent(in) :: n3

   !> Replicated supercell structure
   type(structure_type), intent(out) :: sc

   integer :: ntot, nat_sc, i1, i2, i3, ia, idx
   integer, allocatable :: num_sc(:)
   real(wp), allocatable :: xyz_sc(:, :)
   real(wp) :: lat_sc(3, 3), shift(3)

   ntot = n1 * n2 * n3
   nat_sc = mol%nat * ntot
   allocate(num_sc(nat_sc), xyz_sc(3, nat_sc))

   idx = 0
   do i1 = 0, n1 - 1
      do i2 = 0, n2 - 1
         do i3 = 0, n3 - 1
            shift = real(i1, wp) * mol%lattice(:, 1) &
               & + real(i2, wp) * mol%lattice(:, 2) &
               & + real(i3, wp) * mol%lattice(:, 3)
            do ia = 1, mol%nat
               idx = idx + 1
               num_sc(idx) = mol%num(mol%id(ia))
               xyz_sc(:, idx) = mol%xyz(:, ia) + shift
            end do
         end do
      end do
   end do

   lat_sc(:, 1) = real(n1, wp) * mol%lattice(:, 1)
   lat_sc(:, 2) = real(n2, wp) * mol%lattice(:, 2)
   lat_sc(:, 3) = real(n3, wp) * mol%lattice(:, 3)

   call new(sc, num_sc, xyz_sc, charge=real(ntot, wp) * mol%charge, &
      & lattice=lat_sc, periodic=mol%periodic)

end subroutine make_supercell


!> Evaluate atomic energies and partial charges for a structure
subroutine solve_cell(mol, model_id, energy, qvec, error)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Charge model selector from mchrg_model
   integer, intent(in) :: model_id

   !> Atomic electrostatic energies
   real(wp), allocatable, intent(out) :: energy(:)

   !> Atomic partial charges
   real(wp), allocatable, intent(out) :: qvec(:)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   class(mchrg_model_type), allocatable :: model
   class(mchrg_solver_type), allocatable :: solver
   class(mchrg_solver_input), allocatable :: solver_input
   type(mchrg_cache) :: cache
   real(wp), allocatable :: trans(:, :)

   call new_test_model(mol, model_id, model, error)
   if (allocated(error)) return

   allocate(direct_input :: solver_input)
   call new_mchrg_solver(solver, solver_input, error)
   if (allocated(error)) return

   call get_lattice_points(mol%periodic, mol%lattice, model%ncoord%cutoff, &
      & trans, error)
   if (allocated(error)) return

   allocate(energy(mol%nat), qvec(mol%nat))
   energy = 0.0_wp
   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, energy=energy, qvec=qvec)

end subroutine solve_cell


!> Instantiate EEQ2019 or EEQBC2025 from an mchrg_model enumerator value
subroutine new_test_model(mol, model_id, model, error)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Charge model selector from mchrg_model
   integer, intent(in) :: model_id

   !> Allocated charge model
   class(mchrg_model_type), allocatable, intent(out) :: model

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   select case (model_id)
   case (mchrg_model%eeq2019)
      call new_eeq2019_model(mol, model, error)
   case (mchrg_model%eeqbc2025)
      call new_eeqbc2025_model(mol, model, error)
   case default
      call test_failed(error, "Unknown charge model selector")
   end select

end subroutine new_test_model


!> Create the CG solver for the finite-difference checks, or the direct solver
!> where CG does not apply: the 1D and 2D periodic EEQ Coulomb matrix is only

!> Compare the adjoint gradient of f(q) from a CG solve with the contraction
!> of the charge derivatives from a direct solve
subroutine test_dfdr(error, mol, dfdq, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Derivative of the external function w.r.t. the partial charges
   real(wp), intent(in) :: dfdq(:)

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   type(mchrg_cache) :: cache
   type(direct_solver) :: direct
   type(cg_solver) :: cg
   type(cg_input) :: input
   real(wp), parameter :: tol = 1.0e-15_wp
   integer, parameter :: maxiter = 1000
   real(wp), allocatable :: trans(:, :)
   real(wp) :: sigma(3, 3), sigma_ref(3, 3)
   real(wp), allocatable :: dqdr(:, :, :), dqdL(:, :, :)
   real(wp), allocatable :: gradient(:, :), gradient_ref(:, :)

   allocate(dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat), &
      & gradient(3, mol%nat), gradient_ref(3, mol%nat))

   call get_lattice_points(mol%periodic, mol%lattice, model%ncoord%cutoff, trans)

   ! Reference: contract the charge derivatives of the direct solver
   call new_direct_solver(direct, direct_input())
   call model%update(mol, error, cache, trans, qcp=.true.)
   if (allocated(error)) return
   call model%solve(mol, direct, cache, error)
   if (allocated(error)) return
   call model%get_charge_derivs(mol, direct, cache, error, dqdr=dqdr, dqdL=dqdL)
   if (allocated(error)) return
   call gemv(dqdr, dfdq, gradient_ref)
   call gemv(dqdL, dfdq, sigma_ref)

   ! Adjoint gradient from the unconstrained CG systems
   input%cgtol = tol
   input%cgmiter = maxiter
   call new_cg_solver(cg, input, error)
   if (allocated(error)) return
   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%solve(mol, cg, cache, error)
   if (allocated(error)) return
   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp
   call model%get_external_gradient(mol, cg, cache, error, dfdq, &
      & gradient, sigma)
   if (allocated(error)) return

   if (any(abs(gradient - gradient_ref) > thr2)) then
      call test_failed(error, "Adjoint CG gradient does not match dq/dR")
      print"(a)", "CG gradient:"
      print"(3es21.14)", gradient
      print"(a)", "dq/dR contraction:"
      print"(3es21.14)", gradient_ref
      print"(a)", "Difference:"
      print"(3es21.14)", gradient - gradient_ref
      return
   end if
   if (any(abs(sigma - sigma_ref) > thr2)) then
      call test_failed(error, "Adjoint CG strain derivative does not match dq/dL")
      print"(a)", "CG sigma:"
      print"(3es21.14)", sigma
      print"(a)", "dq/dL contraction:"
      print"(3es21.14)", sigma_ref
      print"(a)", "Difference:"
      print"(3es21.14)", sigma - sigma_ref
   end if

end subroutine test_dfdr


subroutine test_eeq_dfdr_urea(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), allocatable :: dfdq(:)
   integer :: iat

   call get_structure(mol, "X23", "urea")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   allocate(dfdq(mol%nat))
   do iat = 1, mol%nat
      dfdq(iat) = sum(mol%xyz(:, iat))
   end do
   call test_dfdr(error, mol, dfdq, model)

end subroutine test_eeq_dfdr_urea

subroutine test_eeqbc_dfdr_urea(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   real(wp), allocatable :: dfdq(:)
   integer :: iat

   call get_structure(mol, "X23", "urea")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   allocate(dfdq(mol%nat))
   do iat = 1, mol%nat
      dfdq(iat) = sum(mol%xyz(:, iat))
   end do
   call test_dfdr(error, mol, dfdq, model)

end subroutine test_eeqbc_dfdr_urea

!> positive definite for charge-neutral vectors.
subroutine new_cg_test_solver(mol, model, tol, maxiter, verbosity, solver, error)

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Charge model
   class(mchrg_model_type), intent(in) :: model

   !> CG convergence tolerance
   real(wp), intent(in) :: tol

   !> Maximum number of CG iterations
   integer, intent(in) :: maxiter

   !> Output verbosity
   integer, intent(in) :: verbosity

   !> Allocated linear solver
   class(mchrg_solver_type), allocatable, intent(out) :: solver

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   class(mchrg_solver_input), allocatable :: solver_input
   logical :: use_direct

   use_direct = any(mol%periodic) .and. .not. all(mol%periodic)
   select type (model)
   type is (eeqbc_model)
      use_direct = .false.
   end select

   if (use_direct) then
      allocate(direct_input :: solver_input)
      select type (solver_input)
      type is (direct_input)
         solver_input%verbosity = verbosity
      end select
   else
      allocate(cg_input :: solver_input)
      select type (solver_input)
      type is (cg_input)
         solver_input%cgtol = tol
         solver_input%cgmiter = maxiter
         solver_input%verbosity = verbosity
      end select
   end if
   call new_mchrg_solver(solver, solver_input, error)

end subroutine new_cg_test_solver


!> Fixed, non-uniform weights for the atomic charges
pure function get_weights(nat) result(weights)

   !> Number of atoms
   integer, intent(in) :: nat

   !> Weights of the atomic partial charges
   real(wp) :: weights(nat)

   integer :: iat

   weights = [(sin(real(2 * iat, wp)), iat = 1, nat)]

end function get_weights


!> Compare the weighted charge response, added to non-zero arrays, with the
!> contraction of dq/dR and dq/dL
subroutine check_charge_gradient(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Charge model
   class(mchrg_model_type), intent(in) :: model

   integer :: iat
   type(mchrg_cache) :: cache
   real(wp) :: sigma(3, 3), sigma_ref(3, 3)
   real(wp), allocatable :: qvec(:), dqdr(:, :, :), dqdL(:, :, :), weights(:)
   real(wp), allocatable :: gradient(:, :), gradient_ref(:, :)

   allocate(qvec(mol%nat), dqdr(3, mol%nat, mol%nat), dqdL(3, 3, mol%nat), &
      & gradient(3, mol%nat), gradient_ref(3, mol%nat))
   weights = get_weights(mol%nat)

   call get_charges(model, mol, error, qvec, dqdr, dqdL, cache=cache)
   if (allocated(error)) return

   ! The response is added to the arrays
   gradient_ref(:, :) = 0.25_wp
   sigma_ref(:, :) = -0.5_wp
   gradient(:, :) = gradient_ref
   sigma(:, :) = sigma_ref
   do iat = 1, mol%nat
      gradient_ref(:, :) = gradient_ref + weights(iat) * dqdr(:, :, iat)
      sigma_ref(:, :) = sigma_ref + weights(iat) * dqdL(:, :, iat)
   end do

   call add_charge_gradient(model, mol, error, weights, gradient, sigma, cache)
   if (allocated(error)) return

   if (any(abs(gradient - gradient_ref) > thr1) &
      & .or. any(abs(sigma - sigma_ref) > thr1)) then
      call test_failed(error, "Weighted charge gradient does not match dq/dR and dq/dL")
      print "(a)", "Gradient difference:"
      print "(3es21.12)", gradient - gradient_ref
      print "(a)", "Sigma difference:"
      print "(3es21.12)", sigma - sigma_ref
   end if

end subroutine check_charge_gradient


!> Compare the weighted charge response with central differences, the strain
!> derivative with strained lattice translations of the coordination number
subroutine check_charge_numgrad(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Charge model
   class(mchrg_model_type), intent(in) :: model

   real(wp), parameter :: step = 1.0e-5_wp
   real(wp), parameter :: unity(3, 3) = reshape([ &
      & 1.0_wp, 0.0_wp, 0.0_wp, 0.0_wp, 1.0_wp, 0.0_wp, &
      & 0.0_wp, 0.0_wp, 1.0_wp], [3, 3])

   integer :: iat, ic, jc
   type(mchrg_cache) :: cache
   real(wp) :: sigma(3, 3), numsigma(3, 3), eps(3, 3), lattice(3, 3), qr, ql
   real(wp), allocatable :: qvec(:), weights(:), gradient(:, :), numgrad(:, :)
   real(wp), allocatable :: trans(:, :), xyz(:, :)

   allocate(qvec(mol%nat), gradient(3, mol%nat), numgrad(3, mol%nat))
   weights = get_weights(mol%nat)
   call get_lattice_points(mol%periodic, mol%lattice, model%ncoord%cutoff, trans)

   do iat = 1, mol%nat
      do ic = 1, 3
         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         call get_weighted_charge(error, mol, model, trans, weights, qr)
         if (allocated(error)) return

         mol%xyz(ic, iat) = mol%xyz(ic, iat) - 2 * step
         call get_weighted_charge(error, mol, model, trans, weights, ql)
         if (allocated(error)) return

         mol%xyz(ic, iat) = mol%xyz(ic, iat) + step
         numgrad(ic, iat) = 0.5_wp * (qr - ql) / step
      end do
   end do

   xyz = mol%xyz
   lattice(:, :) = mol%lattice
   eps(:, :) = unity
   do ic = 1, 3
      do jc = 1, 3
         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = matmul(eps, xyz)
         mol%lattice(:, :) = matmul(eps, lattice)
         call get_weighted_charge(error, mol, model, matmul(eps, trans), weights, qr)
         if (allocated(error)) return

         eps(jc, ic) = eps(jc, ic) - 2 * step
         mol%xyz(:, :) = matmul(eps, xyz)
         mol%lattice(:, :) = matmul(eps, lattice)
         call get_weighted_charge(error, mol, model, matmul(eps, trans), weights, ql)
         if (allocated(error)) return

         eps(jc, ic) = eps(jc, ic) + step
         mol%xyz(:, :) = xyz
         mol%lattice(:, :) = lattice
         numsigma(jc, ic) = 0.5_wp * (qr - ql) / step
      end do
   end do

   call get_charges(model, mol, error, qvec, cache=cache)
   if (allocated(error)) return
   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp
   call add_charge_gradient(model, mol, error, weights, gradient, sigma, cache)
   if (allocated(error)) return

   if (any(abs(gradient - numgrad) > thr2) .or. any(abs(sigma - numsigma) > thr2)) then
      call test_failed(error, "Weighted charge gradient differs from finite differences")
      print "(a)", "Gradient difference:"
      print "(3es21.12)", gradient - numgrad
      print "(a)", "Sigma difference:"
      print "(3es21.12)", sigma - numsigma
   end if

end subroutine check_charge_numgrad


!> Weighted sum of the charges with fixed lattice translations
subroutine get_weighted_charge(error, mol, model, trans, weights, wq)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Charge model
   class(mchrg_model_type), intent(in) :: model

   !> Lattice translations
   real(wp), intent(in) :: trans(:, :)

   !> Weights of the atomic partial charges
   real(wp), intent(in) :: weights(:)

   !> Weighted sum of the atomic partial charges
   real(wp), intent(out) :: wq

   type(mchrg_cache) :: cache
   type(direct_input) :: solver_input
   type(direct_solver) :: solver
   real(wp), allocatable :: qvec(:)

   allocate(qvec(mol%nat))
   call new_direct_solver(solver, solver_input)

   call model%update(mol, error, cache, trans)
   if (allocated(error)) return
   call model%solve(mol, solver, cache, error, qvec=qvec)
   if (allocated(error)) return
   wq = dot_product(weights, qvec)

end subroutine get_weighted_charge


subroutine test_eeq_charge_gradient_urea(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "urea")
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call check_charge_gradient(error, mol, model)

end subroutine test_eeq_charge_gradient_urea


subroutine test_eeqbc_charge_gradient_urea(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call get_structure(mol, "X23", "urea")
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call check_charge_gradient(error, mol, model)

end subroutine test_eeqbc_charge_gradient_urea


subroutine test_eeq_charge_numgrad_3d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call new(mol, znoh_num, znoh_xyz, charge=1.0_wp, lattice=znoh_lat, &
      & periodic=[.true., .true., .true.])
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call check_charge_numgrad(error, mol, model)

end subroutine test_eeq_charge_numgrad_3d


subroutine test_eeqbc_charge_numgrad_3d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call new(mol, znoh_num, znoh_xyz, charge=1.0_wp, lattice=znoh_lat, &
      & periodic=[.true., .true., .true.])
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call check_charge_numgrad(error, mol, model)

end subroutine test_eeqbc_charge_numgrad_3d


subroutine test_eeq_charge_numgrad_1d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   ! Charged 1D and 2D periodic systems are not supported by EEQ
   call new(mol, znoh_num, znoh_xyz, lattice=wire_lat, &
      & periodic=[.true., .false., .false.])
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call check_charge_numgrad(error, mol, model)

end subroutine test_eeq_charge_numgrad_1d


subroutine test_eeqbc_charge_numgrad_1d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call new(mol, znoh_num, znoh_xyz, charge=1.0_wp, lattice=wire_lat, &
      & periodic=[.true., .false., .false.])
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call check_charge_numgrad(error, mol, model)

end subroutine test_eeqbc_charge_numgrad_1d


subroutine test_eeq_charge_numgrad_2d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   ! Charged 1D and 2D periodic systems are not supported by EEQ
   call new(mol, znoh_num, znoh_xyz, lattice=slab_lat, &
      & periodic=[.true., .true., .false.])
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return
   call check_charge_numgrad(error, mol, model)

end subroutine test_eeq_charge_numgrad_2d


subroutine test_eeqbc_charge_numgrad_2d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call new(mol, znoh_num, znoh_xyz, charge=-1.0_wp, lattice=slab_lat, &
      & periodic=[.true., .true., .false.])
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call check_charge_numgrad(error, mol, model)

end subroutine test_eeqbc_charge_numgrad_2d


!> An atom beyond the translations of the coordination number is still reached by
!> the capacitance translations, both must keep to their own set in the gradient
subroutine test_eeqbc_charge_numgrad_unwrapped(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model

   call new(mol, znoh_num, znoh_xyz, charge=1.0_wp, lattice=znoh_lat, &
      & periodic=[.true., .true., .true.])
   mol%xyz(:, 1) = mol%xyz(:, 1) + 8 * mol%lattice(:, 1)
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   call check_charge_numgrad(error, mol, model)

end subroutine test_eeqbc_charge_numgrad_unwrapped


!> Uniform weights measure the total charge, which does not respond
subroutine test_charge_conservation(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   class(mchrg_model_type), allocatable :: model
   type(mchrg_cache) :: cache
   real(wp) :: sigma(3, 3)
   real(wp), allocatable :: qvec(:), weights(:), gradient(:, :)

   call new(mol, znoh_num, znoh_xyz, charge=1.0_wp, lattice=znoh_lat, &
      & periodic=[.true., .true., .true.])
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return
   allocate(qvec(mol%nat), weights(mol%nat), gradient(3, mol%nat))
   weights(:) = 1.0_wp

   call get_charges(model, mol, error, qvec, cache=cache)
   if (allocated(error)) return
   gradient(:, :) = 0.0_wp
   sigma(:, :) = 0.0_wp
   call add_charge_gradient(model, mol, error, weights, gradient, sigma, cache)
   if (allocated(error)) return

   if (any(abs(gradient) > thr1) .or. any(abs(sigma) > thr1)) then
      call test_failed(error, "First response violates total charge conservation")
      print "(a)", "Gradient:"
      print "(3es21.12)", gradient
      print "(a)", "Sigma:"
      print "(3es21.12)", sigma
   end if

end subroutine test_charge_conservation


end module test_pbc
