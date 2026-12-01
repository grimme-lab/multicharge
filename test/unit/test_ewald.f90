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

!> Unit tests for periodic Ewald summation, cutoffs, invariants, and special functions
module test_ewald
   use mctc_cutoff, only : get_inverse_metric, get_lattice_points
   use mctc_env, only : wp
   use mctc_env_testing, only : new_unittest, unittest_type, error_type, &
      & test_failed
   use mctc_io_constants, only : pi
   use mctc_io_structure, only : structure_type, new
   use multicharge, only : get_charges, add_charge_hessian
   use multicharge_ewald, only : get_alpha
   use multicharge_ewald_cutoff, only : get_ewald_trans
   use multicharge_ewald_special, only : erfc_exp_2d, expint_e1, fast_f012_1d, &
      & fast_k012_1d
   use multicharge_model, only : mchrg_model_type
   use multicharge_model_cache, only : cache_container
   use multicharge_model_eeq, only : eeq_cache
   use multicharge_param, only : new_eeq2019_model
   implicit none
   private

   public :: collect_ewald

   real(wp), parameter :: thr = 1000 * epsilon(1.0_wp)

   integer, parameter :: num_h2o(3) = [8, 1, 1]
   real(wp), parameter :: xyz_h2o(3, 3) = reshape([ &
      & 0.1_wp, 0.2_wp, -0.1_wp, &
      & 1.7_wp, 0.6_wp,  0.3_wp, &
      & 0.3_wp, 1.8_wp,  0.5_wp], [3, 3])
   real(wp), parameter :: a1_2d(3) = [5.5_wp, 0.0_wp, 0.0_wp]
   real(wp), parameter :: a2_2d(3) = [0.5_wp, 6.0_wp, 2.0_wp]

   integer, parameter :: num_znoh(3) = [30, 8, 1]
   real(wp), parameter :: xyz_znoh(3, 3) = reshape([ &
      & 0.0_wp, 0.0_wp, 0.0_wp, &
      & 3.0_wp, 0.1_wp, 0.2_wp, &
      & 0.5_wp, 2.0_wp, 0.3_wp], [3, 3])
   real(wp), parameter :: lat_znoh(3, 3) = reshape([ &
      & 5.1_wp, 0.0_wp, 0.0_wp, &
      & 0.4_wp, 6.2_wp, 0.0_wp, &
      & 0.2_wp, 0.7_wp, 7.1_wp], [3, 3])


contains


!> Collect all exported unit tests
subroutine collect_ewald(testsuite)

   !> Collection of tests
   type(unittest_type), allocatable, intent(out) :: testsuite(:)

   testsuite = [ &
      & new_unittest("setup", test_setup), &
      & new_unittest("special-functions", test_special_functions), &
      & new_unittest("alpha-invariance", test_alpha_invariance), &
      & new_unittest("cutoff-convergence", test_cutoff_convergence), &
      & new_unittest("lattice-invariance", test_lattice_invariance) &
      & ]

end subroutine collect_ewald


!> Verify closed-form alpha, subspace translation filtering, projected rmax, and error handling
subroutine test_setup(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   real(wp), parameter :: lat_ref(3, 3) = reshape([ &
      & 4.0_wp, 0.0_wp, 0.0_wp, &
      & 0.0_wp, 5.0_wp, 0.0_wp, &
      & 0.0_wp, 0.0_wp, 8.0_wp], [3, 3])
   integer, parameter :: num_2(2) = [5, 7]

   type(error_type), allocatable :: expected
   type(structure_type) :: mol_near, mol_far
   class(mchrg_model_type), allocatable :: model
   type(cache_container) :: c_near, c_far
   real(wp), allocatable :: dtrans(:, :), rtrans(:, :)
   real(wp) :: lat_deg(3, 3), xyz_2(3, 2), q(2)
   real(wp) :: a_1, a_3, a_1d, a_2d
   integer :: ndir_near, nrec_near, ndir_far, nrec_far

   ! 1-element [.true.] and 3-element [.true., .true., .true.] agree
   call get_alpha([.true.], lat_ref, a_1, error)
   if (allocated(error)) return

   call get_alpha([.true., .true., .true.], lat_ref, a_3, error)
   if (allocated(error)) return

   if (abs(a_1 - a_3) > thr &
      & .or. abs(a_3 - 1.25_wp * sqrt(pi) / 160.0_wp**(1.0_wp / 3.0_wp)) > thr) then
      call test_failed(error, "3D closed-form alpha mismatch")
      return
   end if

   ! Closed-form 1D and 2D alpha and subspace-restricted translations
   call get_alpha([.false., .true., .false.], lat_ref, a_1d, error)
   if (allocated(error)) return

   call get_alpha([.true., .false., .true.], lat_ref, a_2d, error)
   if (allocated(error)) return

   if (abs(a_1d - 0.5_wp * sqrt(pi) / 5.0_wp) > thr &
      & .or. abs(a_2d - 1.0_wp * sqrt(pi) / sqrt(32.0_wp)) > thr) then
      call test_failed(error, "1D or 2D closed-form alpha mismatch")
      return
   end if

   call get_ewald_trans([.true., .false., .true.], lat_ref, a_2d, 0.25_wp, &
      & 2.0_wp, dtrans, rtrans, error)
   if (allocated(error)) return

   if (maxval(abs(dtrans(2, :))) > 0.0_wp .or. maxval(abs(rtrans(2, :))) > 0.0_wp) then
      call test_failed(error, "Inactive axis has nonzero translations")
      return
   end if

   ! Projected rmax: large perpendicular separation must not expand 2D dtrans
   xyz_2 = reshape([0.0_wp, 0.0_wp, 0.0_wp, 1.4_wp, 0.8_wp, 1.5_wp], [3, 2])
   call new(mol_near, num_2, xyz_2, lattice=lat_ref, periodic=[.true., .true., .false.])
   xyz_2(3, 2) = 80.0_wp
   call new(mol_far, num_2, xyz_2, lattice=lat_ref, periodic=[.true., .true., .false.])
   call new_eeq2019_model(mol_near, model, error)
   if (allocated(error)) return

   call get_charges(model, mol_near, error, q, cache=c_near)
   if (allocated(error)) return

   call get_charges(model, mol_far, error, q, cache=c_far)
   if (allocated(error)) return

   select type (raw => c_near%raw)
   type is (eeq_cache)
      ndir_near = size(raw%ewald%dtrans, 2)
      nrec_near = size(raw%ewald%rtrans, 2)
   class default
      call test_failed(error, "Unexpected cache type for near slab")
      return
   end select
   select type (raw => c_far%raw)
   type is (eeq_cache)
      ndir_far = size(raw%ewald%dtrans, 2)
      nrec_far = size(raw%ewald%rtrans, 2)
   class default
      call test_failed(error, "Unexpected cache type for far slab")
      return
   end select
   if (ndir_near /= ndir_far .or. nrec_near /= nrec_far) then
      call test_failed(error, "Perpendicular pair separation inflated 2D Ewald translations")
      return
   end if

   ! Degenerate zero lattice
   lat_deg = 0.0_wp
   call get_alpha([.true., .true., .true.], lat_deg, a_1, expected)
   if (.not. allocated(expected)) then
      call test_failed(error, "get_alpha did not report error for zero lattice")
      return
   end if

   ! Linearly dependent (collinear) 2D active lattice vectors
   lat_deg = 0.0_wp
   lat_deg(:, 1) = [4.0_wp, 1.0_wp, 0.0_wp]
   lat_deg(:, 3) = [8.0_wp, 2.0_wp, 0.0_wp]
   call get_alpha([.true., .false., .true.], lat_deg, a_1, expected)
   if (.not. allocated(expected)) then
      call test_failed(error, "get_alpha did not reject collinear 2D lattice vectors")
      return
   end if

   call get_ewald_trans([.true., .false., .true.], lat_deg, 0.25_wp, 0.2_wp, &
      & 1.0_wp, dtrans, rtrans, expected)
   if (.not. allocated(expected)) then
      call test_failed(error, "get_ewald_trans did not reject collinear 2D lattice vectors")
      return
   end if

   ! Nonperiodic mask
   call get_alpha([.false., .false., .false.], lat_ref, a_1, expected)
   if (.not. allocated(expected)) then
      call test_failed(error, "get_alpha did not reject nonperiodic mask")
      return
   end if

   ! Invalid cutoff parameters and reciprocal-box integer overflow
   call get_ewald_trans([.true., .true., .true.], lat_ref, -0.2_wp, 0.2_wp, &
      & 0.0_wp, dtrans, rtrans, expected)
   if (.not. allocated(expected)) then
      call test_failed(error, "get_ewald_trans did not reject nonpositive alpha")
      return
   end if

   call get_ewald_trans([.true., .true., .true.], lat_ref, 1.0e8_wp, 0.2_wp, &
      & 0.0_wp, dtrans, rtrans, expected)
   if (.not. allocated(expected)) then
      call test_failed(error, "get_ewald_trans did not reject reciprocal overflow")
   end if

end subroutine test_setup


!> Verify 1D and 2D Ewald special-function accuracy against 50-digit references
subroutine test_special_functions(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   real(wp), parameter :: e1_pts(7) = [ &
      & 1.0e-8_wp, 0.25_wp, 1.0_wp, 1.000001_wp, 4.0_wp, 4.000001_wp, 15.0_wp]
   real(wp), parameter :: e1_ref(7) = [ &
      & 17.843465089050832587_wp, 1.0442826344437381945_wp, &
      & 0.21938393439552027368_wp, 0.21938356651644698137_wp, &
      & 3.7793524098489064789e-3_wp, 3.7793478309420461127e-3_wp, &
      & 1.9186278921478669771e-8_wp]

   real(wp), parameter :: u_pts(6) = [ &
      & 0.0_wp, 1.0e-8_wp, 0.5_wp, 4.0_wp, 4.000001_wp, 25.0_wp]
   real(wp), parameter :: f0_ref(6) = [ &
      & 0.0_wp, 9.9999999750000000556e-9_wp, 0.44384207911774836294_wp, &
      & 1.9672893784312723859_wp, 1.9672896238523342756_wp, 3.7960914897702684998_wp]
   real(wp), parameter :: f1_ref(6) = [ &
      & 1.0_wp, 0.99999999500000001667_wp, 0.78693868057473315279_wp, &
      & 0.24542109027781645493_wp, 0.24542103350146551229_wp, 0.039999999999444482245_wp]
   real(wp), parameter :: f2_ref(6) = [ &
      & -0.5_wp, -0.49999999666666667917_wp, -0.36081604172419945838_wp, &
      & -0.056776362847270568658_wp, -0.056776339038005506227_wp, -0.0015999999994222615352_wp]

   real(wp), parameter :: x_pts(5) = [1.0e-8_wp, 1.0e-4_wp, 0.5_wp, 2.0_wp, 10.0_wp]
   real(wp), parameter :: y_pts(5) = [0.0_wp, 1.0e-2_wp, 0.5_wp, 0.1_wp, 25.0_wp]
   real(wp), parameter :: k0_ref(5) = [ &
      & 17.843465089050832587_wp, 8.6232592773087082697_wp, 0.42102443824070833334_wp, &
      & 0.045293668272415987242_wp, 8.1625283072617411727e-15_wp]
   real(wp), parameter :: k1_ref(5) = [ &
      & 0.99999981156534915949_wp, 0.99405430461170725993_wp, 0.23402778902579225314_wp, &
      & 0.034642560210863181845_wp, 5.2280069047533075135e-15_wp]
   real(wp), parameter :: k2_ref(5) = [ &
      & 0.49999999000000096717_wp, 0.49657968235608294261_wp, 0.15332113394940819643_wp, &
      & 0.027734685027132461108_wp, 3.4489111320542408121e-15_wp]

   real(wp), parameter :: g_2d(3) = [2.0_wp, 0.5_wp, 5.0_wp]
   real(wp), parameter :: s_2d(3) = [-1.0_wp, -5.0_wp, 20.0_wp]
   real(wp), parameter :: v2d_ref(3) = [ &
      & 0.00005300645451857405009_wp, &
      & 0.15243208859081749745_wp, &
      & 1.4504329021329886148e-45_wp]

   real(wp) :: e1, f0, f1, f2, k0, k1, k2, v_2d
   integer :: i

   do i = 1, size(e1_pts)
      e1 = expint_e1(e1_pts(i))
      if (abs(e1 - e1_ref(i)) > 1.0e-14_wp * e1_ref(i)) then
         call test_failed(error, "expint_e1 deviates from 50-digit reference")
         return
      end if
   end do

   do i = 1, size(u_pts)
      call fast_f012_1d(u_pts(i), f0, f1, f2)
      if (abs(f0 - f0_ref(i)) > 1.0e-14_wp * max(1.0_wp, abs(f0_ref(i))) &
         & .or. abs(f1 - f1_ref(i)) > 1.0e-14_wp * max(1.0_wp, abs(f1_ref(i))) &
         & .or. abs(f2 - f2_ref(i)) > 1.0e-14_wp * max(1.0_wp, abs(f2_ref(i)))) then
         call test_failed(error, "fast_f012_1d deviates from 50-digit reference")
         return
      end if
   end do

   do i = 1, size(x_pts)
      call fast_k012_1d(x_pts(i), y_pts(i), k0, k1, k2)
      if (abs(k0 - k0_ref(i)) > 2.0e-14_wp * max(1.0e-15_wp, abs(k0_ref(i))) &
         & .or. abs(k1 - k1_ref(i)) > 2.0e-14_wp * max(1.0e-15_wp, abs(k1_ref(i))) &
         & .or. abs(k2 - k2_ref(i)) > 2.0e-14_wp * max(1.0e-15_wp, abs(k2_ref(i)))) then
         call test_failed(error, "fast_k012_1d deviates from 50-digit reference")
         return
      end if
   end do

   do i = 1, size(g_2d)
      v_2d = erfc_exp_2d(g_2d(i), s_2d(i), 0.35_wp)
      if (abs(v_2d - v2d_ref(i)) > 5.0e-14_wp * v2d_ref(i)) then
         call test_failed(error, "erfc_exp_2d deviates from 50-digit reference")
         return
      end if
   end do

end subroutine test_special_functions


!> Verify Ewald alpha-splitting invariance across 1D, 2D, and 3D periodic systems
subroutine test_alpha_invariance(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   real(wp), parameter :: xyz_1d(3, 3) = reshape([ &
      & 0.0_wp,  0.0_wp,  0.0_wp, &
      & 1.1_wp,  0.8_wp, -0.3_wp, &
      & 0.5_wp, -0.9_wp,  0.6_wp], [3, 3])
   real(wp), parameter :: lat_1d(3, 3) = reshape([ &
      & 3.6_wp,  0.0_wp,  0.0_wp, &
      & 0.0_wp, 20.0_wp,  0.0_wp, &
      & 0.0_wp,  0.0_wp, 20.0_wp], [3, 3])
   real(wp), parameter :: zero(3) = 0.0_wp
   real(wp), parameter :: lat_2d(3, 3) = reshape([a1_2d, zero, a2_2d], [3, 3])

   type(structure_type) :: mol

   call new(mol, [8, 1, 6], xyz_1d, charge=0.0_wp, lattice=lat_1d, &
      & periodic=[.true., .false., .false.])
   call check_alpha_invariance(error, mol, "1D")
   if (allocated(error)) return

   call new(mol, num_h2o, xyz_h2o, charge=0.0_wp, lattice=lat_2d, &
      & periodic=[.true., .false., .true.])
   call check_alpha_invariance(error, mol, "2D")
   if (allocated(error)) return

   call new(mol, num_znoh, xyz_znoh, charge=0.0_wp, lattice=lat_znoh, &
      & periodic=[.true., .true., .true.])
   call check_alpha_invariance(error, mol, "3D")

end subroutine test_alpha_invariance


!> Check Ewald alpha-splitting invariance of Coulomb matrix, first derivatives, and Hessian
subroutine check_alpha_invariance(error, mol, label)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Periodic structure (3 atoms)
   type(structure_type), intent(in) :: mol

   !> Dimensionality label
   character(len=*), intent(in) :: label

   real(wp), parameter :: alphas(3) = [0.16_wp, 0.26_wp, 0.40_wp]
   real(wp), parameter :: qvec(4) = [0.35_wp, -0.55_wp, 0.20_wp, 0.05_wp]
   real(wp), parameter :: adj(4) = [-0.40_wp, 0.25_wp, 0.15_wp, 0.0_wp]

   class(mchrg_model_type), allocatable :: model
   type(cache_container) :: cache
   real(wp) :: amat_ref(4, 4), amat_cur(4, 4)
   real(wp) :: dadr_ref(3, 3, 4), dadL_ref(3, 3, 4), atrace_ref(3, 3)
   real(wp) :: dadr_cur(3, 3, 4), dadL_cur(3, 3, 4), atrace_cur(3, 3)
   real(wp) :: hess_ref(9, 9), hess_cur(9, 9)
   real(wp) :: gam_min, rmax, vec(3), bg_shift
   integer :: ia, iat, jat, img, nat

   nat = mol%nat
   call prepare_ewald_cache(mol, model, cache, qvec, error)
   if (allocated(error)) return

   gam_min = 1.0_wp / (sqrt(2.0_wp) * maxval(model%rad))

   rmax = 0.0_wp
   select type (raw => cache%raw)
   type is (eeq_cache)
      do iat = 1, nat
         do jat = 1, iat
            do img = 1, raw%wsc%nimg(jat, iat)
               vec = mol%xyz(:, jat) - mol%xyz(:, iat) &
                  & + raw%wsc%trans(:, raw%wsc%tridx(img, jat, iat))
               rmax = max(rmax, norm2(vec))
            end do
         end do
      end do
   class default
      call test_failed(error, label // ": unexpected cache type")
      return
   end select

   bg_shift = 0.0_wp
   do ia = 1, size(alphas)
      select type (raw => cache%raw)
      type is (eeq_cache)
         raw%ewald%alpha = alphas(ia)
         call get_ewald_trans(mol%periodic, mol%lattice, alphas(ia), gam_min, &
            & rmax, raw%ewald%dtrans, raw%ewald%rtrans, error)
         if (allocated(error)) return
         if (raw%ewald%ndim == 3) then
            bg_shift = pi / (alphas(ia)**2 * raw%ewald%covolume)
         else
            bg_shift = 0.0_wp
         end if
      end select

      call eval_ewald_terms(model, mol, cache, qvec, adj, amat_cur, dadr_cur, &
         & dadL_cur, atrace_cur, hess_cur, error)
      if (allocated(error)) return

      ! 3D Ewald omits the uniform -pi/(alpha^2*V) neutralizing background shift
      amat_cur(:nat, :nat) = amat_cur(:nat, :nat) - bg_shift

      if (ia == 1) then
         amat_ref = amat_cur
         dadr_ref = dadr_cur
         dadL_ref = dadL_cur
         atrace_ref = atrace_cur
         hess_ref = hess_cur
      else if (maxval(abs(amat_cur - amat_ref)) > 1.0e-11_wp &
         & .or. maxval(abs(dadr_cur - dadr_ref)) > 1.0e-11_wp &
         & .or. maxval(abs(dadL_cur - dadL_ref)) > 1.0e-11_wp &
         & .or. maxval(abs(atrace_cur - atrace_ref)) > 1.0e-11_wp &
         & .or. maxval(abs(hess_cur - hess_ref)) > 1.0e-10_wp) then
         call test_failed(error, label // " Ewald sum is not invariant to alpha")
         return
      end if
   end do

end subroutine check_alpha_invariance


!> Verify that potential-based cutoffs at machine epsilon converge 1D, 2D, and 3D
!> Coulomb matrices, derivatives, and Hessians against 2x-radius cutoffs
subroutine test_cutoff_convergence(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   real(wp), parameter :: xyz_wire(3, 4) = reshape([ &
      &  0.00_wp,  0.00_wp,  0.00_wp, &
      &  0.35_wp,  1.95_wp, -0.25_wp, &
      & -0.60_wp,  3.10_wp,  1.45_wp, &
      &  0.80_wp, -0.45_wp, -1.30_wp], [3, 4])
   real(wp), parameter :: lat_wire(3, 3) = reshape([ &
      & 0.0_wp,  0.0_wp,  0.0_wp, &
      & 0.5_wp,  5.6_wp, -0.4_wp, &
      & 0.0_wp,  0.0_wp,  0.0_wp], [3, 3])
   real(wp), parameter :: xyz_slab(3, 4) = reshape([ &
      & 0.00_wp, -0.40_wp, 0.00_wp, &
      & 2.35_wp,  0.65_wp, 0.30_wp, &
      & 0.85_wp,  2.10_wp, 2.25_wp, &
      & 3.10_wp, -1.55_wp, 3.80_wp], [3, 4])
   real(wp), parameter :: lat_slab(3, 3) = reshape([ &
      & 5.10_wp,  0.20_wp, 0.35_wp, &
      & 0.00_wp,  0.00_wp, 0.00_wp, &
      & 1.40_wp, -0.30_wp, 6.40_wp], [3, 3])
   real(wp), parameter :: qvec_4(5) = [0.42_wp, -0.61_wp, 0.33_wp, -0.14_wp, 0.0_wp]
   real(wp), parameter :: adj_4(5) = [-0.30_wp, 0.50_wp, -0.45_wp, 0.25_wp, 0.0_wp]
   real(wp), parameter :: qvec_3(4) = [0.35_wp, -0.55_wp, 0.20_wp, 0.0_wp]
   real(wp), parameter :: adj_3(4) = [-0.40_wp, 0.25_wp, 0.15_wp, 0.0_wp]

   type(structure_type) :: mol

   call new(mol, [30, 8, 6, 1], xyz_wire, lattice=lat_wire, &
      & periodic=[.false., .true., .false.])
   call check_enlarged_cutoff(error, mol, qvec_4, adj_4, "1D wire")
   if (allocated(error)) return

   call new(mol, [5, 7, 5, 7], xyz_slab, lattice=lat_slab, &
      & periodic=[.true., .false., .true.])
   call check_enlarged_cutoff(error, mol, qvec_4, adj_4, "2D buckled slab")
   if (allocated(error)) return

   call new(mol, num_znoh, xyz_znoh, lattice=lat_znoh, &
      & periodic=[.true., .true., .true.])
   call check_enlarged_cutoff(error, mol, qvec_3, adj_3, "3D skew cell")

end subroutine test_cutoff_convergence


!> Compare default machine-epsilon Ewald cutoffs against 2x-radius direct/reciprocal cutoffs
subroutine check_enlarged_cutoff(error, mol, qvec, adj, label)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Periodic structure
   type(structure_type), intent(in) :: mol

   !> Neutral trial charge vector (nat + 1)
   real(wp), intent(in) :: qvec(:)

   !> Neutral adjoint weight vector (nat + 1)
   real(wp), intent(in) :: adj(:)

   !> Diagnostic label
   character(len=*), intent(in) :: label

   real(wp), parameter :: gt_tol = 1.0e-12_wp

   class(mchrg_model_type), allocatable :: model
   type(cache_container) :: cache
   real(wp), allocatable :: all_g(:, :)
   logical, allocatable :: keep(:)
   real(wp), allocatable :: amat_def(:, :), amat_big(:, :)
   real(wp), allocatable :: dadr_def(:, :, :), dadL_def(:, :, :), atrace_def(:, :), hess_def(:, :)
   real(wp), allocatable :: dadr_big(:, :, :), dadL_big(:, :, :), atrace_big(:, :), hess_big(:, :)
   real(wp) :: lat_act(3, 3), ginv(3, 3), rec_lat(3, 3), rcut_big, gcut_big, g(3)
   integer :: nat, ndir_def, nrec_def, ndir_big, nrec_big, itr

   nat = mol%nat
   allocate(amat_def(nat + 1, nat + 1), amat_big(nat + 1, nat + 1), &
      & dadr_def(3, nat, nat + 1), dadr_big(3, nat, nat + 1), &
      & dadL_def(3, 3, nat + 1), dadL_big(3, 3, nat + 1), &
      & atrace_def(3, nat), atrace_big(3, nat), &
      & hess_def(3 * nat, 3 * nat), hess_big(3 * nat, 3 * nat))

   call prepare_ewald_cache(mol, model, cache, qvec, error)
   if (allocated(error)) return

   call eval_ewald_terms(model, mol, cache, qvec, adj, amat_def, dadr_def, &
      & dadL_def, atrace_def, hess_def, error)
   if (allocated(error)) return

   select type (raw => cache%raw)
   type is (eeq_cache)
      ndir_def = size(raw%ewald%dtrans, 2)
      nrec_def = size(raw%ewald%rtrans, 2)
      rcut_big = 2.0_wp * maxval(norm2(raw%ewald%dtrans, dim=1))
      gcut_big = 2.0_wp * maxval(norm2(raw%ewald%rtrans, dim=1))

      call get_lattice_points(mol%periodic, mol%lattice, rcut_big, &
         & raw%ewald%dtrans, error)
      if (allocated(error)) return

      call get_inverse_metric(mol%periodic, mol%lattice, lat_act, ginv, error)
      if (allocated(error)) return

      rec_lat = 2.0_wp * pi * matmul(lat_act, ginv)
      call get_lattice_points(mol%periodic, rec_lat, gcut_big, all_g, error)
      if (allocated(error)) return

      allocate(keep(size(all_g, 2)))
      do itr = 1, size(all_g, 2)
         g = all_g(:, itr)
         keep(itr) = g(1) > gt_tol .or. (abs(g(1)) <= gt_tol .and. (g(2) > gt_tol &
            & .or. (abs(g(2)) <= gt_tol .and. g(3) > gt_tol)))
      end do
      raw%ewald%rtrans = all_g(:, pack([(itr, itr = 1, size(all_g, 2))], keep))
      ndir_big = size(raw%ewald%dtrans, 2)
      nrec_big = size(raw%ewald%rtrans, 2)
   class default
      call test_failed(error, label // ": unexpected cache type")
      return
   end select

   if (ndir_big <= ndir_def .and. nrec_big <= nrec_def) then
      call test_failed(error, label // ": enlarged cutoff did not add lattice vectors")
      return
   end if

   call eval_ewald_terms(model, mol, cache, qvec, adj, amat_big, dadr_big, &
      & dadL_big, atrace_big, hess_big, error)
   if (allocated(error)) return

   if (maxval(abs(amat_def(:nat, :nat) - amat_big(:nat, :nat))) > 1.0e-13_wp &
      & .or. maxval(abs(dadr_def - dadr_big)) > 1.0e-13_wp &
      & .or. maxval(abs(atrace_def - atrace_big)) > 1.0e-13_wp &
      & .or. maxval(abs(dadL_def - dadL_big)) > 1.0e-12_wp &
      & .or. maxval(abs(hess_def - hess_big)) > 1.0e-12_wp) then
      call test_failed(error, label // ": potential-based Ewald cutoff is not converged")
   end if

end subroutine check_enlarged_cutoff


!> Verify invariance under unimodular basis transforms and multi-cell shifts in 1D, 2D, and 3D
subroutine test_lattice_invariance(error)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(structure_type) :: mol, mol_shift
   real(wp) :: lat_ref(3, 3), lat_skew(3, 3), xyz_shift(3, 3)

   ! 1D: axis inversion (unimodular U = [-1]) + multi-cell shift
   lat_ref = 0.0_wp
   lat_ref(:, 2) = [0.6_wp, 5.4_wp, -0.4_wp]
   lat_skew = 0.0_wp
   lat_skew(:, 2) = -lat_ref(:, 2)
   xyz_shift = xyz_h2o
   xyz_shift(:, 1) = xyz_h2o(:, 1) + 2.0_wp * lat_ref(:, 2)
   xyz_shift(:, 3) = xyz_h2o(:, 3) - 3.0_wp * lat_ref(:, 2)
   call new(mol, num_h2o, xyz_h2o, lattice=lat_ref, periodic=[.false., .true., .false.])
   call new(mol_shift, num_h2o, xyz_shift, lattice=lat_skew, &
      & periodic=[.false., .true., .false.])
   call check_lattice_equiv(error, mol, mol_shift, "1D")
   if (allocated(error)) return

   ! 2D: unimodular shear (a2' = a2 + 2*a1) + multi-cell shift
   lat_ref = 0.0_wp
   lat_ref(:, 1) = a1_2d
   lat_ref(:, 3) = a2_2d
   lat_skew = 0.0_wp
   lat_skew(:, 1) = a1_2d
   lat_skew(:, 3) = a2_2d + 2.0_wp * a1_2d
   xyz_shift = xyz_h2o
   xyz_shift(:, 2) = xyz_h2o(:, 2) + a1_2d
   xyz_shift(:, 3) = xyz_h2o(:, 3) - a2_2d
   call new(mol, num_h2o, xyz_h2o, lattice=lat_ref, periodic=[.true., .false., .true.])
   call new(mol_shift, num_h2o, xyz_shift, lattice=lat_skew, &
      & periodic=[.true., .false., .true.])
   call check_lattice_equiv(error, mol, mol_shift, "2D")
   if (allocated(error)) return

   ! 3D: unimodular SL(3, Z) shear (a1' = a1 + a2, a3' = a3 - a1, det U = 1) + shifts
   lat_ref = lat_znoh
   lat_skew(:, 1) = lat_znoh(:, 1) + lat_znoh(:, 2)
   lat_skew(:, 2) = lat_znoh(:, 2)
   lat_skew(:, 3) = lat_znoh(:, 3) - lat_znoh(:, 1)
   xyz_shift = xyz_znoh
   xyz_shift(:, 1) = xyz_znoh(:, 1) + lat_znoh(:, 1) - lat_znoh(:, 3)
   xyz_shift(:, 2) = xyz_znoh(:, 2) - 2.0_wp * lat_znoh(:, 2)
   xyz_shift(:, 3) = xyz_znoh(:, 3) + lat_znoh(:, 3)
   call new(mol, num_znoh, xyz_znoh, lattice=lat_ref, periodic=[.true., .true., .true.])
   call new(mol_shift, num_znoh, xyz_shift, lattice=lat_skew, &
      & periodic=[.true., .true., .true.])
   call check_lattice_equiv(error, mol, mol_shift, "3D")

end subroutine test_lattice_invariance


!> Compare energy, gradient, stress, charges, response, and Hessian of two equivalent cells
subroutine check_lattice_equiv(error, mol1, mol2, label)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Reference representation
   type(structure_type), intent(in) :: mol1

   !> Sheared/shifted equivalent representation
   type(structure_type), intent(in) :: mol2

   !> Dimensionality label
   character(len=*), intent(in) :: label

   real(wp), parameter :: weights(3) = [0.6_wp, -0.4_wp, 0.25_wp]

   class(mchrg_model_type), allocatable :: model
   real(wp) :: e1(3), e2(3), g1(3, 3), g2(3, 3), s1(3, 3), s2(3, 3)
   real(wp) :: q1(3), q2(3), dqdr1(3, 3, 3), dqdr2(3, 3, 3), dqdL1(3, 3, 3), dqdL2(3, 3, 3)
   real(wp) :: h1(9, 9), h2(9, 9)

   call new_eeq2019_model(mol1, model, error)
   if (allocated(error)) return

   call eval_equiv_cell(model, mol1, weights, e1, g1, s1, q1, dqdr1, dqdL1, h1, error)
   if (allocated(error)) return

   call eval_equiv_cell(model, mol2, weights, e2, g2, s2, q2, dqdr2, dqdL2, h2, error)
   if (allocated(error)) return

   if (maxval(abs(e1 - e2)) > 1.0e-11_wp &
      & .or. maxval(abs(q1 - q2)) > 1.0e-11_wp &
      & .or. maxval(abs(g1 - g2)) > 1.0e-11_wp &
      & .or. maxval(abs(s1 - s2)) > 1.0e-10_wp &
      & .or. maxval(abs(dqdr1 - dqdr2)) > 1.0e-10_wp &
      & .or. maxval(abs(dqdL1 - dqdL2)) > 1.0e-10_wp &
      & .or. maxval(abs(h1 - h2)) > 1.0e-9_wp) then
      call test_failed(error, label // " EEQ not invariant under unimodular transform and shift")
   end if

end subroutine check_lattice_equiv


!> Evaluate energy, gradient, stress, charges, first response, and weighted Hessian
subroutine eval_equiv_cell(model, mol, weights, energy, grad, sigma, qvec, &
   & dqdr, dqdL, hess, error)

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Periodic 3-atom structure
   type(structure_type), intent(in) :: mol

   !> Charge weights for second response
   real(wp), intent(in) :: weights(3)

   !> Atomic electrostatic energies
   real(wp), intent(out) :: energy(3)

   !> Cartesian energy gradient
   real(wp), intent(out) :: grad(3, 3)

   !> Strain tensor derivative
   real(wp), intent(out) :: sigma(3, 3)

   !> Atomic partial charges
   real(wp), intent(out) :: qvec(3)

   !> Cartesian charge response
   real(wp), intent(out) :: dqdr(3, 3, 3)

   !> Strain charge response
   real(wp), intent(out) :: dqdL(3, 3, 3)

   !> Weighted Cartesian charge Hessian
   real(wp), intent(out) :: hess(9, 9)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   type(cache_container) :: cache
   real(wp), allocatable :: trans(:, :)
   real(wp) :: cn(3), qloc(3), dcndr(3, 3, 3), dcndL(3, 3, 3)
   real(wp) :: dqlr(3, 3, 3), dqlL(3, 3, 3)

   call get_lattice_points(mol%periodic, mol%lattice, model%ncoord%cutoff, &
      & trans, error)
   if (allocated(error)) return

   energy = 0.0_wp
   grad = 0.0_wp
   sigma = 0.0_wp
   call model%ncoord%get_coordination_number(mol, trans, cn, dcndr, dcndL)
   call model%local_charge(mol, trans, qloc, dqlr, dqlL)
   call model%solve(mol, error, cn, qloc, dcndr, dcndL, dqlr, dqlL, &
      & energy=energy, gradient=grad, sigma=sigma, qvec=qvec, &
      & dqdr=dqdr, dqdL=dqdL, response=cache)
   if (allocated(error)) return

   hess = 0.0_wp
   call add_charge_hessian(model, mol, error, weights, hess, cache)

end subroutine eval_equiv_cell


!> Initialize an EEQ2019 model and populated cache for direct Ewald kernel tests
subroutine prepare_ewald_cache(mol, model, cache, qvec, error)

   !> Periodic structure
   type(structure_type), intent(in) :: mol

   !> Allocated EEQ2019 charge model
   class(mchrg_model_type), allocatable, intent(out) :: model

   !> Populated model cache with Ewald setup and trial charges
   type(cache_container), intent(out) :: cache

   !> Trial charge vector (nat + 1)
   real(wp), intent(in) :: qvec(:)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   real(wp), allocatable :: trans(:, :), cn(:), qloc(:), dcndr(:, :, :), dcndL(:, :, :)

   call new_eeq2019_model(mol, model, error)
   if (allocated(error)) return

   call get_lattice_points(mol%periodic, mol%lattice, model%ncoord%cutoff, &
      & trans, error)
   if (allocated(error)) return

   allocate(cn(mol%nat), qloc(mol%nat), dcndr(3, mol%nat, mol%nat), &
      & dcndL(3, 3, mol%nat))
   call model%ncoord%get_coordination_number(mol, trans, cn, dcndr, dcndL)
   call model%local_charge(mol, trans, qloc)
   call model%update(mol, error, cache, cn, qloc, dcndr, dcndL)
   if (allocated(error)) return

   allocate(cache%qvec(size(qvec)), source=qvec)

end subroutine prepare_ewald_cache


!> Evaluate Coulomb matrix, first derivatives, and model Hessian from a prepared cache
subroutine eval_ewald_terms(model, mol, cache, qvec, adj, amat, dadr, dadL, &
   & atrace, hess, error)

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Periodic structure
   type(structure_type), intent(in) :: mol

   !> Prepared model cache containing Ewald state
   type(cache_container), intent(inout) :: cache

   !> Trial charge vector (nat + 1)
   real(wp), intent(in) :: qvec(:)

   !> Adjoint weight vector (nat + 1)
   real(wp), intent(in) :: adj(:)

   !> Coulomb matrix (nat + 1, nat + 1)
   real(wp), intent(out) :: amat(:, :)

   !> Cartesian derivative of A*q (3, nat, nat + 1)
   real(wp), intent(out) :: dadr(:, :, :)

   !> Strain derivative of A*q (3, 3, nat + 1)
   real(wp), intent(out) :: dadL(:, :, :)

   !> Diagonal trace term of Cartesian derivative (3, nat)
   real(wp), intent(out) :: atrace(:, :)

   !> Adjoint-weighted model Hessian (3*nat, 3*nat)
   real(wp), intent(out) :: hess(:, :)

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   call model%get_coulomb_matrix(mol, cache, amat)
   call model%get_coulomb_derivs(mol, cache, qvec, dadr, dadL, atrace)
   hess = 0.0_wp
   call model%add_model_hessian(mol, error, cache, adj, hess)

end subroutine eval_ewald_terms


end module test_ewald
