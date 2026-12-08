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

module test_hessian
   use, intrinsic :: ieee_arithmetic, only : ieee_is_nan
   use mctc_env, only : wp
   use mctc_env_testing, only : new_unittest, unittest_type, error_type, &
      & test_failed
   use mctc_io, only : structure_type, new
   use mstore, only : get_structure
   use multicharge, only : get_charges, add_charge_hessian, mchrg_cache
   use multicharge_model, only : mchrg_model_type
   use multicharge_param, only : mchrg_model, new_eeq2019_model, &
      & new_eeqbc2025_model
   implicit none
   private

   public :: collect_hessian

   integer, parameter :: num_atom(1) = [8]
   real(wp), parameter :: xyz_atom(3, 1) = reshape([0.0_wp, 0.0_wp, 0.0_wp], [3, 1])

   integer, parameter :: num_di(2) = [8, 1]
   real(wp), parameter :: xyz_half(3, 2) = reshape([ &
      & 0.0_wp, 0.0_wp, -0.2_wp, &
      & 3.0_wp, 0.2_wp,  0.3_wp], [3, 2])
   real(wp), parameter :: xyz_coinc(3, 2) = reshape([ &
      & 0.0_wp, 0.0_wp, 0.0_wp, &
      & 6.0_wp, 0.0_wp, 0.0_wp], [3, 2])

   integer, parameter :: num_tri(3) = [30, 8, 1]
   real(wp), parameter :: xyz_tri(3, 3) = reshape([ &
      & 0.0_wp, 0.0_wp, 0.0_wp, &
      & 3.0_wp, 0.1_wp, 0.2_wp, &
      & 0.5_wp, 2.0_wp, 0.3_wp], [3, 3])
   real(wp), parameter :: xyz_wire(3, 3) = reshape([ &
      &  0.00_wp, 0.00_wp,  0.00_wp, &
      &  0.16_wp, 2.12_wp, -0.12_wp, &
      & -0.40_wp, 1.10_wp,  1.50_wp], [3, 3])
   real(wp), parameter :: xyz_slab(3, 3) = reshape([ &
      & 0.0_wp, -0.3_wp, 0.0_wp, &
      & 2.5_wp,  0.4_wp, 0.2_wp, &
      & 0.6_wp,  0.5_wp, 2.1_wp], [3, 3])

   real(wp), parameter :: lat_3d(3, 3) = reshape([ &
      & 5.1_wp, 0.0_wp, 0.0_wp, &
      & 0.4_wp, 6.2_wp, 0.0_wp, &
      & 0.2_wp, 0.7_wp, 7.1_wp], [3, 3])
   real(wp), parameter :: lat_orth(3, 3) = reshape([ &
      & 6.0_wp, 0.0_wp, 0.0_wp, &
      & 0.0_wp, 7.0_wp, 0.0_wp, &
      & 0.0_wp, 0.0_wp, 8.0_wp], [3, 3])
   real(wp), parameter :: lat_wire(3, 3) = reshape([ &
      & 0.0_wp, 0.0_wp,  0.0_wp, &
      & 0.4_wp, 5.3_wp, -0.3_wp, &
      & 0.0_wp, 0.0_wp,  0.0_wp], [3, 3])
   real(wp), parameter :: lat_slab(3, 3) = reshape([ &
      & 5.2_wp,  0.1_wp, 0.3_wp, &
      & 0.0_wp,  0.0_wp, 0.0_wp, &
      & 0.5_wp, -0.2_wp, 6.1_wp], [3, 3])


contains


!> Collect all exported unit tests
subroutine collect_hessian(testsuite)

   !> Collection of tests
   type(unittest_type), allocatable, intent(out) :: testsuite(:)

   testsuite = [ &
      & new_unittest("eeq-molecule", test_eeq_molecule), &
      & new_unittest("eeqbc-molecule", test_eeqbc_molecule), &
      & new_unittest("eeq-cn-cap", test_eeq_cn_cap), &
      & new_unittest("eeqbc-cn-cap", test_eeqbc_cn_cap), &
      & new_unittest("eeq-charged", test_eeq_charged), &
      & new_unittest("eeqbc-charged", test_eeqbc_charged), &
      & new_unittest("eeq-atom", test_eeq_atom), &
      & new_unittest("eeqbc-atom", test_eeqbc_atom), &
      & new_unittest("eeq-1d", test_eeq_1d), &
      & new_unittest("eeq-1d-wsc", test_eeq_1d_wsc), &
      & new_unittest("eeqbc-1d", test_eeqbc_1d), &
      & new_unittest("eeq-2d", test_eeq_2d), &
      & new_unittest("eeq-2d-wsc", test_eeq_2d_wsc), &
      & new_unittest("eeqbc-2d", test_eeqbc_2d), &
      & new_unittest("eeq-3d", test_eeq_3d), &
      & new_unittest("eeqbc-3d", test_eeqbc_3d), &
      & new_unittest("eeq-3d-cn-cap", test_eeq_3d_cn_cap), &
      & new_unittest("eeqbc-3d-cn-cap", test_eeqbc_3d_cn_cap), &
      & new_unittest("eeq-3d-urea", test_eeq_3d_urea), &
      & new_unittest("eeqbc-3d-urea", test_eeqbc_3d_urea), &
      & new_unittest("eeq-3d-atom", test_eeq_3d_atom), &
      & new_unittest("eeqbc-3d-atom", test_eeqbc_3d_atom), &
      & new_unittest("eeq-3d-wsc", test_eeq_3d_wsc), &
      & new_unittest("eeqbc-3d-wsc", test_eeqbc_3d_wsc), &
      & new_unittest("eeq-3d-coincident", test_eeq_3d_coincident), &
      & new_unittest("response-cache", test_response_cache), &
      & new_unittest("invalid-response", test_invalid_response) &
      & ]

end subroutine collect_hessian


!> EEQ charge Hessian for a neutral molecule
subroutine test_eeq_molecule(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "MB16-43", "01")
   call check_hessian(error, mol, mchrg_model%eeq2019)

end subroutine test_eeq_molecule


!> EEQBC charge Hessian for a neutral molecule
subroutine test_eeqbc_molecule(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "MB16-43", "01")
   call check_hessian(error, mol, mchrg_model%eeqbc2025)

end subroutine test_eeqbc_molecule


!> EEQ charge Hessian with a reduced coordination-number cap
subroutine test_eeq_cn_cap(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "MB16-43", "01")
   call check_hessian(error, mol, mchrg_model%eeq2019, cn_cut=2.5_wp)

end subroutine test_eeq_cn_cap


!> EEQBC charge Hessian with a reduced coordination-number cap
subroutine test_eeqbc_cn_cap(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "MB16-43", "01")
   call check_hessian(error, mol, mchrg_model%eeqbc2025, cn_cut=2.5_wp)

end subroutine test_eeqbc_cn_cap


!> EEQ charge Hessian for a charged molecule
subroutine test_eeq_charged(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call new(mol, num_tri, xyz_tri, charge=1.0_wp)
   call check_hessian(error, mol, mchrg_model%eeq2019)

end subroutine test_eeq_charged


!> EEQBC charge Hessian for a charged molecule
subroutine test_eeqbc_charged(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call new(mol, num_tri, xyz_tri, charge=1.0_wp)
   call check_hessian(error, mol, mchrg_model%eeqbc2025)

end subroutine test_eeqbc_charged


!> EEQ charge Hessian for a single charged atom
subroutine test_eeq_atom(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call new(mol, num_atom, xyz_atom, charge=-1.0_wp)
   call check_hessian(error, mol, mchrg_model%eeq2019)

end subroutine test_eeq_atom


!> EEQBC charge Hessian for a single charged atom
subroutine test_eeqbc_atom(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call new(mol, num_atom, xyz_atom, charge=-1.0_wp)
   call check_hessian(error, mol, mchrg_model%eeqbc2025)

end subroutine test_eeqbc_atom


!> EEQ charge Hessian for a 1D periodic wire
subroutine test_eeq_1d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call new(mol, num_tri, xyz_wire, lattice=lat_wire, &
      & periodic=[.false., .true., .false.])
   call check_hessian(error, mol, mchrg_model%eeq2019)

end subroutine test_eeq_1d


!> Half-cell displacement along the 1D wire has two equivalent WS images.
subroutine test_eeq_1d_wsc(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call new(mol, num_di, xyz_half, lattice=lat_orth, &
      & periodic=[.true., .false., .false.])
   call check_hessian(error, mol, mchrg_model%eeq2019)

end subroutine test_eeq_1d_wsc


!> EEQBC charge Hessian for a charged 1D periodic wire
subroutine test_eeqbc_1d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call new(mol, num_tri, xyz_wire, charge=1.0_wp, lattice=lat_wire, &
      & periodic=[.false., .true., .false.])
   call check_hessian(error, mol, mchrg_model%eeqbc2025)

end subroutine test_eeqbc_1d


!> EEQ charge Hessian for a 2D periodic slab
subroutine test_eeq_2d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call new(mol, num_tri, xyz_slab, lattice=lat_slab, &
      & periodic=[.true., .false., .true.])
   call check_hessian(error, mol, mchrg_model%eeq2019)

end subroutine test_eeq_2d


!> Half-cell displacement in the 2D slab has two equivalent WS images.
subroutine test_eeq_2d_wsc(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call new(mol, num_di, xyz_half, lattice=lat_orth, &
      & periodic=[.true., .true., .false.])
   call check_hessian(error, mol, mchrg_model%eeq2019)

end subroutine test_eeq_2d_wsc


!> EEQBC charge Hessian for a charged 2D periodic slab
subroutine test_eeqbc_2d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call new(mol, num_tri, xyz_slab, charge=-1.0_wp, lattice=lat_slab, &
      & periodic=[.true., .false., .true.])
   call check_hessian(error, mol, mchrg_model%eeqbc2025)

end subroutine test_eeqbc_2d


!> EEQ charge Hessian for a charged 3D periodic cell
subroutine test_eeq_3d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call new(mol, num_tri, xyz_tri, charge=1.0_wp, lattice=lat_3d, &
      & periodic=[.true., .true., .true.])
   call check_hessian(error, mol, mchrg_model%eeq2019)

end subroutine test_eeq_3d


!> EEQBC charge Hessian for a charged 3D periodic cell
subroutine test_eeqbc_3d(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call new(mol, num_tri, xyz_tri, charge=1.0_wp, lattice=lat_3d, &
      & periodic=[.true., .true., .true.])
   call check_hessian(error, mol, mchrg_model%eeqbc2025)

end subroutine test_eeqbc_3d


!> EEQ charge Hessian in 3D with a reduced coordination-number cap
subroutine test_eeq_3d_cn_cap(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call new(mol, num_tri, xyz_tri, charge=1.0_wp, lattice=lat_3d, &
      & periodic=[.true., .true., .true.])
   call check_hessian(error, mol, mchrg_model%eeq2019, cn_cut=2.5_wp)

end subroutine test_eeq_3d_cn_cap


!> EEQBC charge Hessian in 3D with a reduced coordination-number cap
subroutine test_eeqbc_3d_cn_cap(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call new(mol, num_tri, xyz_tri, charge=1.0_wp, lattice=lat_3d, &
      & periodic=[.true., .true., .true.])
   call check_hessian(error, mol, mchrg_model%eeqbc2025, cn_cut=2.5_wp)

end subroutine test_eeqbc_3d_cn_cap


!> EEQ charge Hessian for the urea molecular crystal
subroutine test_eeq_3d_urea(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "X23", "urea")
   call check_hessian(error, mol, mchrg_model%eeq2019)

end subroutine test_eeq_3d_urea


!> EEQBC charge Hessian for the urea molecular crystal
subroutine test_eeqbc_3d_urea(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call get_structure(mol, "X23", "urea")
   call check_hessian(error, mol, mchrg_model%eeqbc2025)

end subroutine test_eeqbc_3d_urea


!> EEQ charge Hessian for a single charged atom in a 3D cell
subroutine test_eeq_3d_atom(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call new(mol, num_atom, xyz_atom, charge=-1.0_wp, lattice=lat_3d, &
      & periodic=[.true., .true., .true.])
   call check_hessian(error, mol, mchrg_model%eeq2019)

end subroutine test_eeq_3d_atom


!> EEQBC charge Hessian for a single charged atom in a 3D cell
subroutine test_eeqbc_3d_atom(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call new(mol, num_atom, xyz_atom, charge=-1.0_wp, lattice=lat_3d, &
      & periodic=[.true., .true., .true.])
   call check_hessian(error, mol, mchrg_model%eeqbc2025)

end subroutine test_eeqbc_3d_atom


!> Half-cell displacement in 3D has two equivalent WS images.
subroutine test_eeq_3d_wsc(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call new(mol, num_di, xyz_half, lattice=lat_orth, &
      & periodic=[.true., .true., .true.])
   call check_hessian(error, mol, mchrg_model%eeq2019)

end subroutine test_eeq_3d_wsc


!> Half-cell displacement in 3D has two equivalent WS images.
subroutine test_eeqbc_3d_wsc(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol

   call new(mol, num_di, xyz_half, lattice=lat_orth, &
      & periodic=[.true., .true., .true.])
   call check_hessian(error, mol, mchrg_model%eeqbc2025)

end subroutine test_eeqbc_3d_wsc


!> Instantiate the requested charge model and verify its second response.
subroutine check_hessian(error, mol, model_id, cn_cut)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Charge model selector from mchrg_model
   integer, intent(in) :: model_id

   !> Optional coordination-number cutoff override to probe smooth-cap curvature
   real(wp), intent(in), optional :: cn_cut

   class(mchrg_model_type), allocatable :: model

   select case (model_id)
   case (mchrg_model%eeq2019)
      call new_eeq2019_model(mol, model, error)
   case (mchrg_model%eeqbc2025)
      call new_eeqbc2025_model(mol, model, error)
   case default
      call test_failed(error, "Unknown charge model selector")
      return
   end select
   if (allocated(error)) return

   if (present(cn_cut)) model%ncoord%cut = cn_cut
   call check_response(error, mol, model)

end subroutine check_hessian


!> Independent reference: central differences of the weighted first response.
subroutine check_response(error, mol, model)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Molecular structure data
   type(structure_type), intent(inout) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   type(mchrg_cache) :: cache
   real(wp), parameter :: step = 1.0e-4_wp
   real(wp) :: xyz, delta, scale
   real(wp), allocatable :: q(:), weights(:), hess(:, :), numeric(:, :), again(:, :)
   real(wp), allocatable :: dqdr(:, :, :), dqdL(:, :, :), plus(:)
   integer :: n, i, j, a, col
   character(len=100) :: message

   n = mol%nat
   allocate(q(n), weights(n), hess(3 * n, 3 * n), numeric(3 * n, 3 * n), &
      & again(3 * n, 3 * n), dqdr(3, n, n), dqdL(3, 3, n), plus(3 * n))
   weights = [(sin(real(2 * i, wp)), i = 1, n)]

   call get_charges(model, mol, error, q, cache=cache)
   if (allocated(error)) return

   hess = 0.0_wp
   call add_charge_hessian(model, mol, error, weights, hess, cache)
   if (allocated(error)) return

   do j = 1, n
      do a = 1, 3
         col = 3 * (j - 1) + a
         xyz = mol%xyz(a, j)
         mol%xyz(a, j) = xyz + step
         call get_charges(model, mol, error, q, dqdr, dqdL)
         if (allocated(error)) return

         plus = matmul(reshape(dqdr, [3 * n, n]), weights)
         mol%xyz(a, j) = xyz - step
         call get_charges(model, mol, error, q, dqdr, dqdL)
         if (allocated(error)) return

         numeric(:, col) = (plus - matmul(reshape(dqdr, [3 * n, n]), weights)) &
            & / (2.0_wp * step)
         mol%xyz(a, j) = xyz
      end do
   end do

   delta = maxval(abs(hess - numeric))
   if (delta > 1.0e-6_wp) then
      write(message, "(a, es12.4)") &
         & "Weighted charge Hessian differs from finite differences: ", delta
      call test_failed(error, trim(message))
      return
   end if

   scale = max(1.0_wp, maxval(abs(hess)))
   call check_hessian_invariants(error, hess, scale)
   if (allocated(error)) return

   ! The same response cache may serve several weight vectors and accumulations.
   do j = 1, 3 * n
      do i = 1, 3 * n
         numeric(i, j) = 0.125_wp + real(i + 2 * j, wp) * 1.0e-6_wp
      end do
   end do
   again = numeric
   call add_charge_hessian(model, mol, error, weights, again, cache)
   if (allocated(error)) return

   if (maxval(abs(again - hess - numeric)) > 1.0e-11_wp * scale) then
      call test_failed(error, "Charge Hessian does not accumulate")
      return
   end if

   again = 0.0_wp
   weights = 1.0_wp
   call add_charge_hessian(model, mol, error, weights, again, cache)
   if (allocated(error)) return

   if (maxval(abs(again)) > 1.0e-10_wp * scale) then
      call test_failed(error, "Second response violates total charge conservation")
   end if

end subroutine check_response


!> Verify symmetry and translational invariance of a Cartesian charge Hessian.
subroutine check_hessian_invariants(error, hess, scale)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Cartesian charge Hessian (3N, 3N)
   real(wp), intent(in) :: hess(:, :)

   !> Characteristic magnitude for relative tolerances
   real(wp), intent(in) :: scale

   integer :: a, dim

   dim = size(hess, 1)
   if (maxval(abs(hess - transpose(hess))) > 1.0e-11_wp * scale) then
      call test_failed(error, "Charge Hessian is not symmetric")
      return
   end if

   do a = 1, 3
      if (maxval(abs(sum(hess(:, a:dim:3), dim=2))) > 1.0e-10_wp * scale) then
         call test_failed(error, "Charge Hessian violates translation invariance")
         return
      end if
   end do

end subroutine check_hessian_invariants


!> Refresh a cache for a different model and atom count without strain output
subroutine test_response_cache(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   type(mchrg_cache) :: cache, fresh
   class(mchrg_model_type), allocatable :: model
   real(wp) :: q1(1), q(3), refq(3), dqdr(3, 3, 3), refdr(3, 3, 3), dqdL(3, 3, 3)
   real(wp) :: hess(9, 9), refhess(9, 9), weights(3)

   call new(mol, num_atom, xyz_atom)
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return

   call get_charges(model, mol, error, q1, cache=cache)
   if (allocated(error)) return

   call new(mol, num_tri, xyz_tri, charge=1.0_wp)
   call new_eeqbc2025_model(mol, model, error)
   if (allocated(error)) return

   call get_charges(model, mol, error, q, dqdr=dqdr, cache=cache)
   if (allocated(error)) return

   call get_charges(model, mol, error, refq, refdr, dqdL, fresh)
   if (allocated(error)) return

   if (maxval(abs(q - refq)) > 1.0e-12_wp .or. &
      & maxval(abs(dqdr - refdr)) > 1.0e-12_wp) then
      call test_failed(error, &
         & "Refreshing the response cache changed charges or first response")
      return
   end if

   weights = [0.3_wp, -0.7_wp, 0.5_wp]
   hess = 0.0_wp
   refhess = 0.0_wp
   call add_charge_hessian(model, mol, error, weights, hess, cache)
   if (allocated(error)) return

   call add_charge_hessian(model, mol, error, weights, refhess, fresh)
   if (allocated(error)) return

   if (maxval(abs(hess - refhess)) > 1.0e-12_wp) then
      call test_failed(error, "Refreshing the response cache changed second response")
   end if

end subroutine test_response_cache


!> Lattice-equivalent atoms (r = 0 under a lattice shift) must not produce NaN.
subroutine test_eeq_3d_coincident(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol
   type(mchrg_cache) :: cache
   class(mchrg_model_type), allocatable :: model
   real(wp) :: q(2), weights(2), hess(6, 6), scale

   call new(mol, num_di, xyz_coinc, lattice=lat_orth, &
      & periodic=[.true., .true., .true.])
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return

   call get_charges(model, mol, error, q, cache=cache)
   if (allocated(error)) return

   weights = [0.4_wp, -0.9_wp]
   hess = 0.0_wp
   call add_charge_hessian(model, mol, error, weights, hess, cache)
   if (allocated(error)) return

   if (any(ieee_is_nan(hess))) then
      call test_failed(error, &
         & "Lattice-equivalent pair produced NaN in periodic Hessian")
      return
   end if

   scale = max(1.0_wp, maxval(abs(hess)))
   call check_hessian_invariants(error, hess, scale)

end subroutine test_eeq_3d_coincident


!> Unprepared caches and mismatched weight dimensions must be rejected cleanly.
subroutine test_invalid_response(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(error_type), allocatable :: expected
   type(structure_type) :: mol
   type(mchrg_cache) :: cache
   class(mchrg_model_type), allocatable :: model
   real(wp) :: hess(3, 3), q(1)

   call new(mol, num_atom, xyz_atom)
   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return

   hess = 0.125_wp
   call add_charge_hessian(model, mol, expected, [1.0_wp], hess, cache)
   if (.not. allocated(expected)) then
      call test_failed(error, "An unprepared response cache must be rejected")
      return
   end if

   call get_charges(model, mol, error, q, cache=cache)
   if (allocated(error)) return

   call add_charge_hessian(model, mol, expected, [1.0_wp, 2.0_wp], hess, cache)
   if (.not. allocated(expected)) then
      call test_failed(error, "Mismatched weight dimensions must be rejected")
      return
   end if

   if (any(hess /= 0.125_wp)) then
      call test_failed(error, "Rejected calls changed the Hessian")
   end if

end subroutine test_invalid_response


end module test_hessian
