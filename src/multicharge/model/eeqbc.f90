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

!> @file multicharge/model/eeqbc.f90
!> Provides the bond capacitor electronegativity equilibration model (EEQ_BC)

!> Bond capacitor electronegativity equilibration charge model published in
!>
!> Thomas Froitzheim, Marcel Müller, Andreas Hansen, and Stefan Grimme,
!> *J. Chem. Phys.*, **2025**, 162, 214109.
!> DOI: [10.1063/5.0268978](https://dx.doi.org/10.1063/5.0268978)
module multicharge_model_eeqbc
   use mctc_cutoff, only: get_lattice_points
   use mctc_env, only: error_type, wp
   use mctc_io, only: structure_type
   use mctc_io_constants, only: pi
   use mctc_io_math, only: outerprod
   use mctc_ncoord, only: new_ncoord, cn_count
   use multicharge_blas, only: gemv, gemm, symv
   use multicharge_lattice, only: get_cutoff_trans, get_pair_extent
   use multicharge_model_cache, only: mchrg_cache
   use multicharge_model_hessian, only: coulomb_kernel, add_pair_hessian, &
      & add_chain_hessian
   use multicharge_model_type, only: mchrg_model_type
   implicit none
   private

   public :: eeqbc_model, new_eeqbc_model


   !> Bond capacitor electronegativity equilibration model
   type, extends(mchrg_model_type) :: eeqbc_model

      !> Bond capacitance
      real(wp), allocatable :: cap(:)

      !> Average coordination number
      real(wp), allocatable :: avg_cn(:)

      !> Exponent of error function in bond capacitance
      real(wp) :: kbc

      !> Exponent of the distance/CN normalization
      real(wp) :: norm_exp

      !> vdW radii
      real(wp), allocatable :: rvdw(:, :)
   contains

      !> Update and allocate cache
      procedure :: update

      !> Calculate Coulomb matrix
      procedure :: get_coulomb_matrix

      !> Calculate derivatives of Coulomb matrix
      procedure :: get_coulomb_derivs

      !> Calculate right-hand side (electronegativity vector)
      procedure :: get_xvec

      !> Calculate derivatives of EN vector
      procedure :: get_xvec_derivs

      !> Contract the explicit derivatives with a charge-like vector
      procedure :: add_model_gradient

      !> Add the explicit Hessian at fixed lattice
      procedure :: add_model_hessian

      !> Calculate constraint matrix (molecular)
      procedure :: get_cmat_0d

      !> Calculate full constraint matrix (periodic)
      procedure :: get_cmat_3d

      !> Calculate constraint matrix derivatives (molecular)
      procedure :: get_dcmat_0d

      !> Calculate constraint matrix derivatives (periodic)
      procedure :: get_dcmat_3d

   end type eeqbc_model


   real(wp), parameter :: sqrtpi = sqrt(pi)
   real(wp), parameter :: sqrt2pi = sqrt(2.0_wp / pi)

   !> Threshold for skipping the self-image in direct-space lattice sums
   real(wp), parameter :: eps = sqrt(epsilon(0.0_wp))

   !> Origin, the displacement of an atom from its own periodic images
   real(wp), parameter :: zero(3) = 0.0_wp

   !> Default exponent of distance/CN normalization
   real(wp), parameter :: default_norm_exp = 1.0_wp

   !> Default exponent of error function in bond capacitance
   real(wp), parameter :: default_kbc = 0.65_wp

   !> Bond capacitance cutoff in units of kbc*(r - rvdw)/rvdw, 0.5*erfc(6) < 0.05*epsilon
   real(wp), parameter :: cap_cutoff = 6.0_wp

   !> Label of the bond capacitor electronegativity equilibration model
   character(len=*), parameter :: label_eeqbc = "EEQBC-2025"


contains


!> Create a new bond capacitor electronegativity equilibration model
subroutine new_eeqbc_model(self, mol, error, chi, rad, &
   & eta, kcnchi, kqchi, kqeta, kcnrad, cap, avg_cn, rvdw, &
   & kbc, cutoff, cn_exp, rcov, en, cn_max, norm_exp)

   !> Bond capacitor electronegativity equilibration model
   type(eeqbc_model), intent(out) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Electronegativity
   real(wp), intent(in) :: chi(:)

   !> Exponent gaussian charge
   real(wp), intent(in) :: rad(:)

   !> Chemical hardness
   real(wp), intent(in) :: eta(:)

   !> CN scaling factor for electronegativity
   real(wp), intent(in) :: kcnchi(:)

   !> Local charge scaling factor for electronegativity
   real(wp), intent(in) :: kqchi(:)

   !> Local charge scaling factor for chemical hardness
   real(wp), intent(in) :: kqeta(:)

   !> CN scaling factor for charge width
   real(wp), intent(in) :: kcnrad

   !> Bond capacitance
   real(wp), intent(in) :: cap(:)

   !> Average coordination number
   real(wp), intent(in) :: avg_cn(:)

   !> Van-der-Waals radii
   real(wp), intent(in) :: rvdw(:, :)

   !> Exponent of error function in bond capacitance
   real(wp), intent(in), optional :: kbc

   !> Cutoff radius for coordination number
   real(wp), intent(in), optional :: cutoff

   !> Steepness of the CN counting function
   real(wp), intent(in), optional :: cn_exp

   !> Covalent radii for CN
   real(wp), intent(in), optional :: rcov(:)

   !> Pauling electronegativities normalized to fluorine
   real(wp), intent(in), optional :: en(:)

   !> Maximum CN cutoff for CN
   real(wp), intent(in), optional :: cn_max

   !> Exponent of the distance normalization
   real(wp), intent(in), optional :: norm_exp

   self%label = label_eeqbc
   self%chi = chi
   self%rad = rad
   self%eta = eta
   self%kcnchi = kcnchi
   self%kqchi = kqchi
   self%kqeta = kqeta
   self%kcnrad = kcnrad
   self%cap = cap
   self%avg_cn = avg_cn
   self%rvdw = rvdw

   if (present(kbc)) then
      self%kbc = kbc
   else
      self%kbc = default_kbc
   end if

   if (present(norm_exp)) then
      self%norm_exp = norm_exp
   else
      self%norm_exp = default_norm_exp
   end if

   ! Coordination number
   call new_ncoord(self%ncoord, mol, cn_count%erf, error, &
      & cutoff=cutoff, kcn=cn_exp, rcov=rcov, cut=cn_max, &
      & norm_exp=self%norm_exp)
   if (allocated(error)) return

   ! Electronegativity weighted coordination number for local charge
   call new_ncoord(self%ncoord_en, mol, cn_count%erf_en, error, &
      & cutoff=cutoff, kcn=cn_exp, rcov=rcov, en=en, cut=cn_max, &
      & norm_exp=self%norm_exp)

end subroutine new_eeqbc_model


!> Update the model cache
subroutine update(self, mol, error, cache, trans, qcp)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Lattice translations within the coordination number cutoff
   real(wp), intent(in) :: trans(:, :)

   !> Prepare the charge response with the CN, local charge and capacitance derivatives
   logical, intent(in), optional :: qcp

   logical :: deriv
   real(wp) :: rmax, rcut

   deriv = .false.
   if (present(qcp)) deriv = qcp

   ! Allocate CN and local charge arrays in cache
   if (.not. allocated(cache%cn)) allocate(cache%cn(mol%nat))
   if (.not. allocated(cache%qloc)) allocate(cache%qloc(mol%nat))
   if (.not. allocated(cache%vrhs)) allocate(cache%vrhs(mol%nat + 1))

   if (deriv) then
      if (.not. allocated(cache%dcndr)) allocate(cache%dcndr(3, mol%nat, mol%nat))
      if (.not. allocated(cache%dcndL)) allocate(cache%dcndL(3, 3, mol%nat))
      if (.not. allocated(cache%dqlocdr)) allocate(cache%dqlocdr(3, mol%nat, mol%nat))
      if (.not. allocated(cache%dqlocdL)) allocate(cache%dqlocdL(3, 3, mol%nat))
      call self%ncoord%get_coordination_number(mol, trans, cache%cn, &
         & cache%dcndr, cache%dcndL)
      call self%local_charge(mol, trans, cache%qloc, cache%dqlocdr, cache%dqlocdL)
   else
      call self%ncoord%get_coordination_number(mol, trans, cache%cn)
      call self%local_charge(mol, trans, cache%qloc)
   end if

   ! Keep the lattice points of the coordination number for the gradient
   cache%cntrans = trans

   ! Allocate electronegativity vector
   if (.not. allocated(cache%xtmp)) then
      allocate(cache%xtmp(mol%nat))
   end if

   ! Allocate cmat (leave uninitialized for first-touch locality)
   if (.not. allocated(cache%cmat)) then
      allocate(cache%cmat(mol%nat, mol%nat))
   end if

   if (any(mol%periodic)) then
      ! Bond capacitances decay as erfc beyond the largest vdW distance;
      ! translations cover every pair image within this cutoff
      call get_pair_extent(mol, rmax, error)
      if (allocated(error)) return
      rcut = maxval(self%rvdw) * (1.0_wp + cap_cutoff / self%kbc)
      call get_cutoff_trans(mol%periodic, mol%lattice, rcut + rmax, cache%dtrans, error)
      if (allocated(error)) return

      ! Get full cmat lattice sum (for get_xvec and xvec_derivs)
      call get_cmat_3d(self, mol, cache%dtrans, cache%cmat)
   else
      cache%dtrans = trans
      call get_cmat_0d(self, mol, cache%cmat)
   end if

   if (deriv) then
      ! Leave dcdr uninitialized for first-touch locality
      if (.not. allocated(cache%dcdr)) allocate(cache%dcdr(3, mol%nat, mol%nat))
      if (.not. allocated(cache%dcdL)) allocate(cache%dcdL(3, 3, mol%nat))
      if (any(mol%periodic)) then
         call get_dcmat_3d(self, mol, cache%dtrans, cache%dcdL, cache%dcdr)
      else
         call get_dcmat_0d(self, mol, cache%dcdL, cache%dcdr)
      end if
   else
      ! Derivatives of an earlier structure must not reach the charge response
      if (allocated(cache%dcndr)) deallocate(cache%dcndr)
      if (allocated(cache%dcndL)) deallocate(cache%dcndL)
      if (allocated(cache%dqlocdr)) deallocate(cache%dqlocdr)
      if (allocated(cache%dqlocdL)) deallocate(cache%dqlocdL)
      if (allocated(cache%dcdr)) deallocate(cache%dcdr)
      if (allocated(cache%dcdL)) deallocate(cache%dcdL)
   end if

end subroutine update


!> Evaluate the electronegativity vector
subroutine get_xvec(self, mol, cache, xvec)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Electronegativity vector, total charge in the last entry
   real(wp), intent(out) :: xvec(:)

   integer :: iat, izp
   real(wp) :: ctmp, rvdw, capi

   xvec(:) = 0.0_wp
   !$omp parallel do default(none) schedule(static) &
   !$omp& shared(mol, self, cache) private(iat, izp)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      cache%xtmp(iat) = -self%chi(izp) + self%kcnchi(izp) * cache%cn(iat) &
         & + self%kqchi(izp) * cache%qloc(iat)
   end do
   !$omp end parallel do

   call gemv(cache%cmat, cache%xtmp, xvec(:mol%nat))
   xvec(mol%nat + 1) = mol%charge

   if (any(mol%periodic)) then
      !$omp parallel do default(none) schedule(static) &
      !$omp& shared(mol, self, cache, xvec) &
      !$omp& private(iat, izp, capi, rvdw, ctmp)
      do iat = 1, mol%nat
         izp = mol%id(iat)
         capi = self%cap(izp)
         ! Eliminate self-interaction (quasi off-diagonal)
         rvdw = self%rvdw(izp, izp)
         call get_cpair_dir(self%kbc, zero, cache%dtrans, rvdw, capi, capi, ctmp)
         xvec(iat) = xvec(iat) - ctmp * cache%xtmp(iat)
      end do
      !$omp end parallel do
   end if

end subroutine get_xvec


!> Evaluate the derivatives of the electronegativity vector
subroutine get_xvec_derivs(self, mol, cache, dxdr, dxdL)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Derivative of the EN vector w.r.t. atomic positions
   real(wp), intent(out), contiguous :: dxdr(:, :, :)

   !> Derivative of the EN vector w.r.t. lattice strain
   real(wp), intent(out), contiguous :: dxdL(:, :, :)

   integer :: iat, izp, jat, jzp
   real(wp) :: capi, capj, rij(3), vec(3), csum, rvdw, xij
   real(wp) :: dG(3), dS(3, 3)
   real(wp), allocatable :: dtmpdr(:, :, :), dtmpdL(:, :, :)
   real(wp), allocatable :: dxdiag_local(:, :), dxdL_local(:, :, :)

   ! Leave uninitialized for first-touch locality; the parallel loop sets all slices
   allocate(dtmpdr(3, mol%nat, mol%nat), dtmpdL(3, 3, mol%nat))
   dtmpdr = 0.0_wp
   dtmpdL = 0.0_wp
   dxdL = 0.0_wp
   dxdr = 0.0_wp

   !$omp parallel do default(none) schedule(static) &
   !$omp& shared(mol, self, cache, dxdr, dxdL, dtmpdr, dtmpdL) &
   !$omp& private(iat, izp)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ! CN and effective charge derivative
      dtmpdr(:, :, iat) = self%kcnchi(izp) * cache%dcndr(:, :, iat) &
         & + self%kqchi(izp) * cache%dqlocdr(:, :, iat)
      dtmpdL(:, :, iat) = self%kcnchi(izp) * cache%dcndL(:, :, iat) &
         & + self%kqchi(izp) * cache%dqlocdL(:, :, iat)
   end do
   !$omp end parallel do

   call gemm(dtmpdr, cache%cmat, dxdr(:, :, :mol%nat))
   call gemm(dtmpdL, cache%cmat, dxdL(:, :, :mol%nat))

   if (any(mol%periodic)) then
      !$omp parallel default(none) &
      !$omp& shared(mol, self, cache, dtmpdr, dtmpdL, dxdr, dxdL) &
      !$omp& private(iat, izp, jat, jzp, capi, capj, rvdw, rij, csum, dG, dS, xij) &
      !$omp& private(dxdiag_local, dxdL_local)
      allocate(dxdiag_local(3, mol%nat), dxdL_local(3, 3, mol%nat), source=0.0_wp)
      ! Capacitance terms for i = j, T != 0
      !$omp do schedule(static)
      do iat = 1, mol%nat
         izp = mol%id(iat)
         capi = self%cap(izp)
         rvdw = self%rvdw(izp, izp)
         call get_cpair_dir(self%kbc, zero, cache%dtrans, rvdw, capi, capi, csum)
         ! EN derivative
         dxdr(:, :, iat) = dxdr(:, :, iat) - csum * dtmpdr(:, :, iat)
         dxdL(:, :, iat) = dxdL(:, :, iat) - csum * dtmpdL(:, :, iat)
      end do
      !$omp end do

      ! Off-diagonal pairs (jat < iat) have unique owners; accumulate only O(N) terms
      !$omp do schedule(dynamic)
      do iat = 1, mol%nat
         izp = mol%id(iat)
         capi = self%cap(izp)
         do jat = 1, iat - 1
            jzp = mol%id(jat)
            capj = self%cap(jzp)
            rvdw = self%rvdw(izp, jzp)
            xij = cache%xtmp(iat) - cache%xtmp(jat)

            ! Diagonal elements
            dxdiag_local(:, iat) = dxdiag_local(:, iat) &
               & + cache%xtmp(jat) * cache%dcdr(:, iat, jat)
            dxdiag_local(:, jat) = dxdiag_local(:, jat) &
               & + cache%xtmp(iat) * cache%dcdr(:, jat, iat)

            ! Derivative of capacitance matrix
            dxdr(:, iat, jat) = dxdr(:, iat, jat) + xij * cache%dcdr(:, iat, jat)
            dxdr(:, jat, iat) = dxdr(:, jat, iat) - xij * cache%dcdr(:, jat, iat)

            rij = mol%xyz(:, jat) - mol%xyz(:, iat)
            call get_dcpair_dir(self%kbc, rij, cache%dtrans, rvdw, capi, capj, dG, dS)
            dxdL_local(:, :, iat) = dxdL_local(:, :, iat) + xij * dS
            dxdL_local(:, :, jat) = dxdL_local(:, :, jat) - xij * dS
         end do
         dxdiag_local(:, iat) = dxdiag_local(:, iat) &
            & + cache%xtmp(iat) * cache%dcdr(:, iat, iat)
      end do
      !$omp end do
      ! After the barrier no thread writes dxdr, the diagonal can be added safely
      !$omp critical (eeqbc_get_xvec_derivs_)
      do iat = 1, mol%nat
         dxdr(:, iat, iat) = dxdr(:, iat, iat) + dxdiag_local(:, iat)
      end do
      dxdL(:, :, :mol%nat) = dxdL(:, :, :mol%nat) + dxdL_local
      !$omp end critical (eeqbc_get_xvec_derivs_)
      deallocate(dxdiag_local, dxdL_local)
      !$omp end parallel
   else
      !$omp parallel default(none) &
      !$omp& shared(mol, cache, dxdr, dxdL) &
      !$omp& private(iat, jat, vec, xij, dxdiag_local, dxdL_local)
      allocate(dxdiag_local(3, mol%nat), dxdL_local(3, 3, mol%nat), source=0.0_wp)
      ! Off-diagonal pairs (jat < iat) have unique owners; accumulate only O(N) terms
      !$omp do schedule(dynamic)
      do iat = 1, mol%nat
         do jat = 1, iat - 1
            xij = cache%xtmp(iat) - cache%xtmp(jat)

            ! Diagonal elements
            dxdiag_local(:, iat) = dxdiag_local(:, iat) &
               & + cache%xtmp(jat) * cache%dcdr(:, iat, jat)
            dxdiag_local(:, jat) = dxdiag_local(:, jat) &
               & + cache%xtmp(iat) * cache%dcdr(:, jat, iat)

            ! Derivative of capacitance matrix
            dxdr(:, iat, jat) = dxdr(:, iat, jat) + xij * cache%dcdr(:, iat, jat)
            dxdr(:, jat, iat) = dxdr(:, jat, iat) - xij * cache%dcdr(:, jat, iat)

            vec = mol%xyz(:, iat) - mol%xyz(:, jat)
            dxdL_local(:, :, iat) = dxdL_local(:, :, iat) &
               & + cache%xtmp(jat) * outerprod(vec, cache%dcdr(:, iat, jat))
            dxdL_local(:, :, jat) = dxdL_local(:, :, jat) &
               & + cache%xtmp(iat) * outerprod(-vec, cache%dcdr(:, jat, iat))
         end do
         dxdiag_local(:, iat) = dxdiag_local(:, iat) &
            & + cache%xtmp(iat) * cache%dcdr(:, iat, iat)
         dxdL_local(:, :, iat) = dxdL_local(:, :, iat) &
            & + cache%xtmp(iat) * cache%dcdL(:, :, iat)
      end do
      !$omp end do
      ! After the barrier no thread writes dxdr, the diagonal can be added safely
      !$omp critical (eeqbc_get_xvec_derivs_)
      do iat = 1, mol%nat
         dxdr(:, iat, iat) = dxdr(:, iat, iat) + dxdiag_local(:, iat)
      end do
      dxdL(:, :, :mol%nat) = dxdL(:, :, :mol%nat) + dxdL_local
      !$omp end critical (eeqbc_get_xvec_derivs_)
      deallocate(dxdiag_local, dxdL_local)
      !$omp end parallel
   end if

end subroutine get_xvec_derivs


!> Add the explicit Hessian at fixed adjoint, charges and lattice
subroutine add_model_hessian(self, mol, error, cache, adj, hessian)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Adjoint vector
   real(wp), intent(in) :: adj(:)

   !> Cartesian Hessian matrix
   real(wp), intent(inout) :: hessian(:, :)

   integer :: nat, iat, jat, izp, jzp, itr, ii
   logical :: periodic
   real(wp) :: rij(3), vec(3), uvec(3), r, gam, gi, gj, gii, gjj, gij, wpair
   real(wp) :: val, dr, drr, dg, drg, dgg, cap, dcap, ddcap, k, t
   real(wp) :: udiff, piq, pjq, cross, term, ti, tj, li, lj, ri, rj, cij
   real(wp), allocatable :: width(:), dw(:), v(:), hard(:), dh(:), ddh(:)
   real(wp), allocatable :: dEdcn(:), dEdqloc(:), second(:, :), second_diag(:)
   real(wp), allocatable :: mixed(:, :, :), mixed_loc(:, :, :), trans(:, :)
   real(wp), allocatable :: mixed_diag(:, :), mixed_loc_diag(:, :)
   real(wp), allocatable :: diagonal(:, :, :)
   real(wp), allocatable :: dEdcn_local(:), dEdqloc_local(:), second_diag_local(:)
   real(wp), allocatable :: mixed_diag_local(:, :), mixed_loc_diag_local(:, :)
   real(wp), allocatable :: diagonal_local(:, :, :)

   nat = mol%nat
   periodic = any(mol%periodic)
   allocate(width(nat), dw(nat), v(nat), hard(nat), dh(nat), ddh(nat))
   allocate(dEdcn(nat), dEdqloc(nat), second(nat, nat), second_diag(nat))
   allocate(mixed(3, nat, nat), mixed_loc(3, nat, nat))
   allocate(mixed_diag(3, nat), mixed_loc_diag(3, nat), diagonal(3, 3, nat))
   dEdcn = 0.0_wp
   dEdqloc = 0.0_wp
   second = 0.0_wp
   second_diag = 0.0_wp
   mixed = 0.0_wp
   mixed_loc = 0.0_wp
   mixed_diag = 0.0_wp
   mixed_loc_diag = 0.0_wp
   diagonal = 0.0_wp

   do iat = 1, nat
      izp = mol%id(iat)
      dw(iat) = -self%rad(izp) * self%kcnrad / self%avg_cn(izp)**self%norm_exp
      width(iat) = self%rad(izp) + dw(iat) * cache%cn(iat)
      v(iat) = -self%chi(izp) + self%kcnchi(izp) * cache%cn(iat) &
         & + self%kqchi(izp) * cache%qloc(iat)
      hard(iat) = self%eta(izp) + self%kqeta(izp) * cache%qloc(iat) &
         & + sqrt2pi / width(iat)
      dh(iat) = -sqrt2pi * dw(iat) / width(iat)**2
      ddh(iat) = 2.0_wp * sqrt2pi * dw(iat)**2 / width(iat)**3
   end do

   ! Pairs own their off-diagonal entries, the O(N) diagonals are summed per thread
   !$omp parallel default(none) &
   !$omp shared(self, mol, cache, adj, hessian, periodic, width, dw, v, &
   !$omp& hard, dh, ddh, second, mixed, mixed_loc, nat) &
   !$omp shared(dEdcn, dEdqloc, second_diag, mixed_diag, mixed_loc_diag, diagonal) &
   !$omp private(iat, jat, izp, jzp, itr, rij, vec, uvec, r, gam, ii, &
   !$omp& gi, gj, gii, gjj, gij, wpair, val, dr, drr, dg, drg, dgg, cap, dcap, &
   !$omp& ddcap, k, t, udiff, piq, pjq, cross, term, ti, tj, li, lj, ri, rj, cij) &
   !$omp private(dEdcn_local, dEdqloc_local, second_diag_local, mixed_diag_local, &
   !$omp& mixed_loc_diag_local, diagonal_local)
   allocate(dEdcn_local(nat), dEdqloc_local(nat), second_diag_local(nat), &
      & mixed_diag_local(3, nat), mixed_loc_diag_local(3, nat), &
      & diagonal_local(3, 3, nat), source=0.0_wp)
   !$omp do schedule(dynamic)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      do jat = 1, iat
         if (iat == jat .and. .not. periodic) cycle
         jzp = mol%id(jat)
         gam = 1.0_wp / sqrt(width(iat)**2 + width(jat)**2)
         gi = -width(iat) * dw(iat) * gam**3
         gj = -width(jat) * dw(jat) * gam**3
         gii = -dw(iat)**2 * gam**3 + 3.0_wp * (width(iat) * dw(iat))**2 * gam**5
         gjj = -dw(jat)**2 * gam**3 + 3.0_wp * (width(jat) * dw(jat))**2 * gam**5
         gij = 3.0_wp * width(iat) * width(jat) * dw(iat) * dw(jat) * gam**5
         udiff = adj(iat) - adj(jat)
         piq = adj(iat) * cache%vrhs(iat)
         pjq = adj(jat) * cache%vrhs(jat)
         cross = adj(iat) * cache%vrhs(jat) + adj(jat) * cache%vrhs(iat)
         li = udiff * self%kqchi(izp) - piq * self%kqeta(izp)
         lj = -udiff * self%kqchi(jzp) - pjq * self%kqeta(jzp)
         k = self%kbc / self%rvdw(izp, jzp)
         wpair = 1.0_wp
         if (iat == jat) wpair = 0.5_wp
         rij = mol%xyz(:, iat) - mol%xyz(:, jat)
         do itr = 1, size(cache%dtrans, 2)
            vec = rij + cache%dtrans(:, itr)
            r = norm2(vec)
            if (r < eps) cycle
            call coulomb_kernel(r, gam, val, dr, drr, dg, drg, dgg)
            t = -k * (r - self%rvdw(izp, jzp))
            cap = wpair * sqrt(self%cap(izp) * self%cap(jzp))
            dcap = -cap * k / sqrtpi * exp(-t * t)
            ddcap = 2.0_wp * k * t * dcap
            cap = 0.5_wp * cap * (1.0_wp + erf(t))

            ti = udiff * self%kcnchi(izp) - piq * dh(iat) + cross * dg * gi
            tj = -udiff * self%kcnchi(jzp) - pjq * dh(jat) + cross * dg * gj
            dEdcn_local(iat) = dEdcn_local(iat) + cap * ti
            dEdcn_local(jat) = dEdcn_local(jat) + cap * tj
            dEdqloc_local(iat) = dEdqloc_local(iat) + cap * li
            dEdqloc_local(jat) = dEdqloc_local(jat) + cap * lj
            second_diag_local(iat) = second_diag_local(iat) &
               & + cap * (-piq * ddh(iat) + cross * (dgg * gi * gi + dg * gii))
            second_diag_local(jat) = second_diag_local(jat) &
               & + cap * (-pjq * ddh(jat) + cross * (dgg * gj * gj + dg * gjj))
            cij = cap * cross * (dgg * gi * gj + dg * gij)

            ! Self images contribute through CN and local charge only
            if (iat == jat) then
               second_diag_local(iat) = second_diag_local(iat) + 2.0_wp * cij
               cycle
            end if
            second(iat, jat) = second(iat, jat) + cij
            second(jat, iat) = second(jat, iat) + cij

            term = udiff * (v(iat) - v(jat)) - piq * hard(iat) - pjq * hard(jat) &
               & + cross * val
            call add_pair_hessian(iat, jat, vec, dcap * term + cap * cross * dr, &
               & ddcap * term + 2.0_wp * dcap * cross * dr + cap * cross * drr, &
               & hessian, diagonal_local)
            uvec = vec / r
            ri = dcap * ti + cap * cross * drg * gi
            rj = dcap * tj + cap * cross * drg * gj
            mixed_diag_local(:, iat) = mixed_diag_local(:, iat) + uvec * ri
            mixed(:, jat, iat) = mixed(:, jat, iat) - uvec * ri
            mixed(:, iat, jat) = mixed(:, iat, jat) + uvec * rj
            mixed_diag_local(:, jat) = mixed_diag_local(:, jat) - uvec * rj
            mixed_loc_diag_local(:, iat) = mixed_loc_diag_local(:, iat) + uvec * dcap * li
            mixed_loc(:, jat, iat) = mixed_loc(:, jat, iat) - uvec * dcap * li
            mixed_loc(:, iat, jat) = mixed_loc(:, iat, jat) + uvec * dcap * lj
            mixed_loc_diag_local(:, jat) = mixed_loc_diag_local(:, jat) - uvec * dcap * lj
         end do
      end do
   end do
   !$omp end do
   !$omp critical (eeqbc_add_model_hessian_)
   dEdcn(:) = dEdcn + dEdcn_local
   dEdqloc(:) = dEdqloc + dEdqloc_local
   second_diag(:) = second_diag + second_diag_local
   mixed_diag(:, :) = mixed_diag + mixed_diag_local
   mixed_loc_diag(:, :) = mixed_loc_diag + mixed_loc_diag_local
   diagonal(:, :, :) = diagonal + diagonal_local
   !$omp end critical (eeqbc_add_model_hessian_)
   deallocate(dEdcn_local, dEdqloc_local, second_diag_local, mixed_diag_local, &
      & mixed_loc_diag_local, diagonal_local)

   ! Fold the diagonals in once every thread has added its share
   !$omp barrier
   !$omp do schedule(static)
   do iat = 1, nat
      ii = 3 * (iat - 1)
      hessian(ii + 1:ii + 3, ii + 1:ii + 3) = &
         & hessian(ii + 1:ii + 3, ii + 1:ii + 3) + diagonal(:, :, iat)
      second(iat, iat) = second(iat, iat) + second_diag(iat)
      mixed(:, iat, iat) = mixed(:, iat, iat) + mixed_diag(:, iat)
      mixed_loc(:, iat, iat) = mixed_loc(:, iat, iat) + mixed_loc_diag(:, iat)
   end do
   !$omp end do
   !$omp end parallel

   ! The coordination numbers use their own cutoff, not the capacitance cutoff
   call get_lattice_points(mol%periodic, mol%lattice, self%ncoord%cutoff, trans, &
      & error)
   if (allocated(error)) return

   call self%ncoord%add_coordination_number_hessian(mol, trans, dEdcn, hessian)
   call self%ncoord_en%add_coordination_number_hessian(mol, trans, dEdqloc, &
      & hessian)
   call add_chain_hessian(cache%dcndr, mixed, hessian, second)
   call add_chain_hessian(cache%dqlocdr, mixed_loc, hessian)

end subroutine add_model_hessian


!> Evaluate the Coulomb matrix
subroutine get_coulomb_matrix(self, mol, cache)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   ! Bordered by the total charge constraint
   if (.not. allocated(cache%amat)) then
      allocate(cache%amat(mol%nat + 1, mol%nat + 1))
   end if

   if (any(mol%periodic)) then
      call get_amat_3d(self, mol, cache%dtrans, cache%cn, cache%qloc, &
         & cache%cmat, cache%amat)
   else
      call get_amat_0d(self, mol, cache%cn, cache%qloc, cache%cmat, cache%amat)
   end if

   ! Border the matrix with the total charge constraint
   cache%amat(mol%nat + 1, 1:mol%nat + 1) = 1.0_wp
   cache%amat(1:mol%nat + 1, mol%nat + 1) = 1.0_wp
   cache%amat(mol%nat + 1, mol%nat + 1) = 0.0_wp

end subroutine get_coulomb_matrix


!> Coulomb matrix of Gaussian charges for a molecular structure
subroutine get_amat_0d(self, mol, cn, qloc, cmat, amat)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Coordination numbers
   real(wp), intent(in) :: cn(:)

   !> Local charges
   real(wp), intent(in) :: qloc(:)

   !> Capacitance matrix
   real(wp), intent(in) :: cmat(:, :)

   !> Coulomb matrix
   real(wp), intent(out) :: amat(:, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: vec(3), r2, gam2, tmp, norm_cn, radi, radj

   !$omp parallel do default(none) schedule(dynamic) &
   !$omp& shared(amat, mol, self, cn, qloc, cmat) &
   !$omp& private(iat, izp, jat, jzp, gam2, vec, r2, tmp, norm_cn, radi, radj)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ! Effective charge width of i
      norm_cn = 1.0_wp / self%avg_cn(izp)**self%norm_exp
      radi = self%rad(izp) * (1.0_wp - self%kcnrad * cn(iat) * norm_cn)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
         ! Effective charge width of j
         norm_cn = cn(jat) / self%avg_cn(jzp)**self%norm_exp
         radj = self%rad(jzp) * (1.0_wp - self%kcnrad * norm_cn)
         ! Coulomb interaction of Gaussian charges
         gam2 = 1.0_wp / (radi**2 + radj**2)
         tmp = erf(sqrt(r2 * gam2)) / sqrt(r2) * cmat(jat, iat)
         amat(jat, iat) = tmp
         amat(iat, jat) = tmp
      end do
      ! Effective hardness
      tmp = self%eta(izp) + self%kqeta(izp) * qloc(iat) + sqrt2pi / radi
      amat(iat, iat) = tmp * cmat(iat, iat) + 1.0_wp
   end do
   !$omp end parallel do

end subroutine get_amat_0d


!> Coulomb matrix of Gaussian charges for a periodic structure
subroutine get_amat_3d(self, mol, dtrans, cn, qloc, cmat, amat)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Lattice translations for the capacitance sums
   real(wp), intent(in) :: dtrans(:, :)

   !> Coordination numbers
   real(wp), intent(in) :: cn(:)

   !> Local charges
   real(wp), intent(in) :: qloc(:)

   !> Capacitance matrix
   real(wp), intent(in) :: cmat(:, :)

   !> Coulomb matrix
   real(wp), intent(out) :: amat(:, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: rij(3), gam, dtmp, tmp, capi, capj, radi, radj, norm_cn
   real(wp) :: rvdw

   !$omp parallel do default(none) schedule(dynamic) &
   !$omp& shared(amat, cmat, mol, cn, qloc, self, dtrans) &
   !$omp& private(iat, izp, jat, jzp, gam, rij, dtmp, tmp, norm_cn) &
   !$omp& private(radi, radj, capi, capj, rvdw)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ! Effective charge width of i
      norm_cn = 1.0_wp / self%avg_cn(izp)**self%norm_exp
      radi = self%rad(izp) * (1.0_wp - self%kcnrad * cn(iat) * norm_cn)
      capi = self%cap(izp)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         ! Van-der-Waals distance in Angstrom (approximate factor 2)
         rvdw = self%rvdw(izp, jzp)
         ! Effective charge width of j
         norm_cn = cn(jat) / self%avg_cn(jzp)**self%norm_exp
         radj = self%rad(jzp) * (1.0_wp - self%kcnrad * norm_cn)
         capj = self%cap(jzp)
         ! Coulomb interaction of Gaussian charges
         gam = 1.0_wp / sqrt(radi**2 + radj**2)
         rij = mol%xyz(:, jat) - mol%xyz(:, iat)
         call get_amat_dir_3d(rij, gam, dtrans, self%kbc, rvdw, capi, capj, tmp)
         amat(jat, iat) = tmp
         amat(iat, jat) = tmp
      end do

      ! Diagonal Coulomb interaction terms
      gam = 1.0_wp / sqrt(2.0_wp * radi**2)
      rvdw = self%rvdw(izp, izp)
      call get_amat_dir_3d(zero, gam, dtrans, self%kbc, rvdw, capi, capi, tmp)

      ! Effective hardness
      dtmp = self%eta(izp) + self%kqeta(izp) * qloc(iat) + sqrt2pi / radi
      amat(iat, iat) = tmp + cmat(iat, iat) * dtmp + 1.0_wp
   end do
   !$omp end parallel do

end subroutine get_amat_3d


!> Lattice-summed Coulomb matrix element of a capacitance-weighted pair
subroutine get_amat_dir_3d(rij, gam, trans, kbc, rvdw, capi, capj, amat)

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Effective Gaussian charge width parameter
   real(wp), intent(in) :: gam

   !> Lattice translation vectors
   real(wp), intent(in) :: trans(:, :)

   !> Exponent of error function in bond capacitance
   real(wp), intent(in) :: kbc

   !> Van-der-Waals radius of the pair
   real(wp), intent(in) :: rvdw

   !> Bond capacitance of atom i
   real(wp), intent(in) :: capi

   !> Bond capacitance of atom j
   real(wp), intent(in) :: capj

   !> Coulomb matrix element
   real(wp), intent(out) :: amat

   integer :: itr
   real(wp) :: vec(3), r1, tmp, ctmp

   amat = 0.0_wp

   do itr = 1, size(trans, 2)
      vec(:) = rij + trans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle
      call get_cpair(kbc, ctmp, r1, rvdw, capi, capj)
      tmp = -ctmp * erf(gam * r1) / r1
      amat = amat + tmp
   end do

end subroutine get_amat_dir_3d


!> Evaluate the derivatives of the Coulomb matrix contracted with a charge vector
subroutine get_coulomb_derivs(self, mol, cache, qvec, dadr, dadL)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Partial charge vector
   real(wp), intent(in) :: qvec(:)

   !> Derivative of the Coulomb matrix w.r.t. atomic positions
   real(wp), intent(out), contiguous :: dadr(:, :, :)

   !> Derivative of the Coulomb matrix w.r.t. lattice strain
   real(wp), intent(out), contiguous :: dadL(:, :, :)

   if (any(mol%periodic)) then
      call get_damat_3d(self, mol, cache%dtrans, cache%cn, &
         & cache%qloc, qvec, cache%dcndr, cache%dcndL, cache%dqlocdr, &
         & cache%dqlocdL, cache%cmat, cache%dcdr, cache%dcdL, dadr, dadL)
   else
      call get_damat_0d(self, mol, cache%cn, &
         & cache%qloc, qvec, cache%dcndr, cache%dcndL, cache%dqlocdr, &
         & cache%dqlocdL, cache%cmat, cache%dcdr, cache%dcdL, dadr, dadL)
   end if

end subroutine get_coulomb_derivs


!> Coulomb matrix derivatives for a molecular structure
subroutine get_damat_0d(self, mol, cn, qloc, qvec, dcndr, dcndL, &
   & dqlocdr, dqlocdL, cmat, dcdr, dcdL, dadr, dadL)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Coordination numbers
   real(wp), intent(in) :: cn(:)

   !> Local charges
   real(wp), intent(in) :: qloc(:)

   !> Partial charge vector
   real(wp), intent(in) :: qvec(:)

   !> Derivative of the coordination numbers w.r.t. atomic positions
   real(wp), intent(in) :: dcndr(:, :, :)

   !> Derivative of the coordination numbers w.r.t. lattice strain
   real(wp), intent(in) :: dcndL(:, :, :)

   !> Derivative of the local charges w.r.t. atomic positions
   real(wp), intent(in) :: dqlocdr(:, :, :)

   !> Derivative of the local charges w.r.t. lattice strain
   real(wp), intent(in) :: dqlocdL(:, :, :)

   !> Capacitance matrix
   real(wp), intent(in) :: cmat(:, :)

   !> Derivative of the capacitance matrix w.r.t. atomic positions
   real(wp), intent(in) :: dcdr(:, :, :)

   !> Derivative of the capacitance matrix w.r.t. lattice strain
   real(wp), intent(in) :: dcdL(:, :, :)

   !> Derivative of the Coulomb matrix w.r.t. atomic positions
   real(wp), intent(out) :: dadr(:, :, :)

   !> Derivative of the Coulomb matrix w.r.t. lattice strain
   real(wp), intent(out) :: dadL(:, :, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: vec(3), r2, gam, arg, dtmp, norm_cn
   real(wp) :: radi, radj, dradi, dradj, dG(3), dS(3, 3), dgamdL(3, 3)
   real(wp), allocatable :: dgamdr(:, :)

   ! Thread-private arrays for reduction
   real(wp), allocatable :: dadr_local(:, :, :), dadL_local(:, :, :)

   allocate(dgamdr(3, mol%nat))

   dadr(:, :, :) = 0.0_wp
   dadL(:, :, :) = 0.0_wp

   !$omp parallel default(none) &
   !$omp& shared(dadr, dadL, mol, self, cn, qloc, qvec) &
   !$omp& shared(cmat, dcdr, dcdL, dcndr, dcndL, dqlocdr, dqlocdL) &
   !$omp& private(iat, izp, jat, jzp, gam, vec, r2, dtmp, norm_cn, arg) &
   !$omp& private(radi, radj, dradi, dradj, dgamdr, dgamdL, dG, dS) &
   !$omp& private(dadr_local, dadL_local)
   allocate(dadr_local, source=dadr)
   allocate(dadL_local, source=dadL)
   !$omp do schedule(dynamic)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ! Effective charge width of i
      norm_cn = 1.0_wp / self%avg_cn(izp)**self%norm_exp
      radi = self%rad(izp) * (1.0_wp - self%kcnrad * cn(iat) * norm_cn)
      dradi = -self%rad(izp) * self%kcnrad * norm_cn
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
         ! Effective charge width of j
         norm_cn = 1.0_wp / self%avg_cn(jzp)**self%norm_exp
         radj = self%rad(jzp) * (1.0_wp - self%kcnrad * cn(jat) * norm_cn)
         dradj = -self%rad(jzp) * self%kcnrad * norm_cn

         ! Coulomb interaction of Gaussian charges
         gam = 1.0_wp / sqrt(radi**2 + radj**2)
         dgamdr(:, :) = -(radi * dradi * dcndr(:, :, iat) &
            & + radj * dradj * dcndr(:, :, jat)) * gam**3.0_wp
         dgamdL(:, :) = -(radi * dradi * dcndL(:, :, iat) &
            & + radj * dradj * dcndL(:, :, jat)) * gam**3.0_wp

         ! Explicit derivative
         arg = gam * gam * r2
         dtmp = 2.0_wp * gam * exp(-arg) / (sqrtpi * r2) &
            & - erf(sqrt(arg)) / (r2 * sqrt(r2))
         dG(:) = dtmp * vec
         dS(:, :) = outerprod(vec, dG)
         dadr_local(:, iat, iat) = -dG * qvec(jat) * cmat(jat, iat) &
            & + dadr_local(:, iat, iat)
         dadr_local(:, jat, jat) = +dG * qvec(iat) * cmat(iat, jat) &
            & + dadr_local(:, jat, jat)
         dadr_local(:, iat, jat) = -dG * qvec(iat) * cmat(iat, jat) &
            & + dadr_local(:, iat, jat)
         dadr_local(:, jat, iat) = +dG * qvec(jat) * cmat(jat, iat) &
            & + dadr_local(:, jat, iat)
         dadL_local(:, :, iat) = +dS * qvec(jat) * cmat(jat, iat) + dadL_local(:, :, iat)
         dadL_local(:, :, jat) = +dS * qvec(iat) * cmat(iat, jat) + dadL_local(:, :, jat)

         ! Effective charge width derivative
         dtmp = 2.0_wp * exp(-arg) / (sqrtpi)
         ! The widths depend on CN, so every atom can contribute to this pair
         dadr_local(:, :, iat) = dadr_local(:, :, iat) &
            & + dtmp * qvec(jat) * cmat(jat, iat) * dgamdr
         dadr_local(:, :, jat) = dadr_local(:, :, jat) &
            & + dtmp * qvec(iat) * cmat(iat, jat) * dgamdr
         dadL_local(:, :, iat) = +dtmp * qvec(jat) * dgamdL(:, :) * cmat(jat, iat) &
            & + dadL_local(:, :, iat)
         dadL_local(:, :, jat) = +dtmp * qvec(iat) * dgamdL(:, :) * cmat(iat, jat) &
            & + dadL_local(:, :, jat)

         ! Capacitance derivative off-diagonal
         dtmp = erf(sqrt(r2) * gam) / (sqrt(r2))
         dS(:, :) = outerprod(dcdr(:, iat, jat), vec)
         dadr_local(:, iat, iat) = -dtmp * qvec(jat) * dcdr(:, jat, iat) &
            & + dadr_local(:, iat, iat)
         dadr_local(:, jat, jat) = -dtmp * qvec(iat) * dcdr(:, iat, jat) &
            & + dadr_local(:, jat, jat)
         dadr_local(:, iat, jat) = +dtmp * qvec(iat) * dcdr(:, iat, jat) &
            & + dadr_local(:, iat, jat)
         dadr_local(:, jat, iat) = +dtmp * qvec(jat) * dcdr(:, jat, iat) &
            & + dadr_local(:, jat, iat)
         dadL_local(:, :, iat) = -dtmp * qvec(jat) * dS + dadL_local(:, :, iat)
         dadL_local(:, :, jat) = -dtmp * qvec(iat) * dS + dadL_local(:, :, jat)

         ! Capacitance derivative diagonal
         dtmp = (self%eta(izp) + self%kqeta(izp) * qloc(iat) + sqrt2pi / radi) &
            & * qvec(iat)
         dadr_local(:, jat, iat) = -dtmp * dcdr(:, jat, iat) + dadr_local(:, jat, iat)

         dtmp = (self%eta(jzp) + self%kqeta(jzp) * qloc(jat) + sqrt2pi / radj) &
            & * qvec(jat)
         dadr_local(:, iat, jat) = -dtmp * dcdr(:, iat, jat) + dadr_local(:, iat, jat)
      end do

      ! Hardness derivative
      dtmp = self%kqeta(izp) * qvec(iat) * cmat(iat, iat)
      dadr_local(:, :, iat) = +dtmp * dqlocdr(:, :, iat) + dadr_local(:, :, iat)
      dadL_local(:, :, iat) = +dtmp * dqlocdL(:, :, iat) + dadL_local(:, :, iat)

      ! Effective charge width derivative
      dtmp = -sqrt2pi * dradi / (radi**2) * qvec(iat) * cmat(iat, iat)
      dadr_local(:, :, iat) = +dtmp * dcndr(:, :, iat) + dadr_local(:, :, iat)
      dadL_local(:, :, iat) = +dtmp * dcndL(:, :, iat) + dadL_local(:, :, iat)

      ! Capacitance derivative
      dtmp = (self%eta(izp) + self%kqeta(izp) * qloc(iat) + sqrt2pi / radi) &
         & * qvec(iat)
      dadr_local(:, iat, iat) = +dtmp * dcdr(:, iat, iat) + dadr_local(:, iat, iat)
      dadL_local(:, :, iat) = +dtmp * dcdL(:, :, iat) + dadL_local(:, :, iat)

   end do
   !$omp end do
   !$omp critical (get_damat_0d_)
   dadr(:, :, :) = dadr + dadr_local
   dadL(:, :, :) = dadL + dadL_local
   !$omp end critical (get_damat_0d_)
   deallocate(dadL_local, dadr_local)
   !$omp end parallel

end subroutine get_damat_0d


!> Coulomb matrix derivatives for a periodic structure
subroutine get_damat_3d(self, mol, dtrans, cn, qloc, qvec, dcndr, dcndL, &
   & dqlocdr, dqlocdL, cmat, dcdr, dcdL, dadr, dadL)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Lattice translations for the capacitance sums
   real(wp), intent(in) :: dtrans(:, :)

   !> Coordination numbers
   real(wp), intent(in) :: cn(:)

   !> Local charges
   real(wp), intent(in) :: qloc(:)

   !> Partial charge vector
   real(wp), intent(in) :: qvec(:)

   !> Derivative of the coordination numbers w.r.t. atomic positions
   real(wp), intent(in) :: dcndr(:, :, :)

   !> Derivative of the coordination numbers w.r.t. lattice strain
   real(wp), intent(in) :: dcndL(:, :, :)

   !> Derivative of the local charges w.r.t. atomic positions
   real(wp), intent(in) :: dqlocdr(:, :, :)

   !> Derivative of the local charges w.r.t. lattice strain
   real(wp), intent(in) :: dqlocdL(:, :, :)

   !> Capacitance matrix
   real(wp), intent(in) :: cmat(:, :)

   !> Derivative of the capacitance matrix w.r.t. atomic positions
   real(wp), intent(in) :: dcdr(:, :, :)

   !> Derivative of the capacitance matrix w.r.t. lattice strain
   real(wp), intent(in) :: dcdL(:, :, :)

   !> Derivative of the Coulomb matrix w.r.t. atomic positions
   real(wp), intent(out) :: dadr(:, :, :)

   !> Derivative of the Coulomb matrix w.r.t. lattice strain
   real(wp), intent(out) :: dadL(:, :, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: rij(3), gam, dtmp, norm_cn, rvdw, dgam
   real(wp) :: radi, radj, dradi, dradj, dG(3), dS(3, 3)
   real(wp) :: dgamdL(3, 3), capi, capj
   real(wp), allocatable :: dgamdr(:, :)

   ! Thread-private arrays for reduction
   real(wp), allocatable :: dadr_local(:, :, :), dadL_local(:, :, :)

   allocate(dgamdr(3, mol%nat))

   dadr(:, :, :) = 0.0_wp
   dadL(:, :, :) = 0.0_wp

   !$omp parallel default(none) &
   !$omp& shared(self, mol, cn, qloc, qvec, dadr, dadL) &
   !$omp& shared(cmat, dcdr, dcdL, dcndr, dcndL, dqlocdr, dqlocdL, dtrans) &
   !$omp& private(iat, izp, jat, jzp, gam, rij, dtmp, norm_cn) &
   !$omp& private(rvdw, radi, radj, dradi, dradj, capi, capj, dgamdr, dgamdL) &
   !$omp& private(dG, dS, dgam, dadr_local, dadL_local)
   allocate(dadr_local, source=dadr)
   allocate(dadL_local, source=dadL)
   !$omp do schedule(dynamic)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ! Effective charge width of i
      norm_cn = 1.0_wp / self%avg_cn(izp)**self%norm_exp
      radi = self%rad(izp) * (1.0_wp - self%kcnrad * cn(iat) * norm_cn)
      dradi = -self%rad(izp) * self%kcnrad * norm_cn
      capi = self%cap(izp)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)

         ! Effective charge width of j
         norm_cn = 1.0_wp / self%avg_cn(jzp)**self%norm_exp
         radj = self%rad(jzp) * (1.0_wp - self%kcnrad * cn(jat) * norm_cn)
         dradj = -self%rad(jzp) * self%kcnrad * norm_cn

         ! Coulomb interaction of Gaussian charges
         gam = 1.0_wp / sqrt(radi**2 + radj**2)
         dgamdr(:, :) = -(radi * dradi * dcndr(:, :, iat) &
            & + radj * dradj * dcndr(:, :, jat)) * gam**3.0_wp
         dgamdL(:, :) = -(radi * dradi * dcndL(:, :, iat) &
            & + radj * dradj * dcndL(:, :, jat)) * gam**3.0_wp

         rij = mol%xyz(:, jat) - mol%xyz(:, iat)
         call get_damat_dir(rij, dtrans, capi, capj, rvdw, self%kbc, gam, dG, dS, &
            & dgam)

         ! Explicit derivative
         dadr_local(:, iat, iat) = -dG * qvec(jat) + dadr_local(:, iat, iat)
         dadr_local(:, jat, jat) = +dG * qvec(iat) + dadr_local(:, jat, jat)
         dadr_local(:, iat, jat) = -dG * qvec(iat) + dadr_local(:, iat, jat)
         dadr_local(:, jat, iat) = +dG * qvec(jat) + dadr_local(:, jat, iat)
         dadL_local(:, :, jat) = +dS * qvec(iat) + dadL_local(:, :, jat)
         dadL_local(:, :, iat) = +dS * qvec(jat) + dadL_local(:, :, iat)

         ! CN-dependent widths respond to every atom, including third atoms
         dadr_local(:, :, iat) = dadr_local(:, :, iat) - dgam * qvec(jat) * dgamdr
         dadr_local(:, :, jat) = dadr_local(:, :, jat) - dgam * qvec(iat) * dgamdr
         dadL_local(:, :, iat) = -dgam * qvec(jat) * dgamdL(:, :) &
            & + dadL_local(:, :, iat)
         dadL_local(:, :, jat) = -dgam * qvec(iat) * dgamdL(:, :) &
            & + dadL_local(:, :, jat)

         call get_damat_dc_dir(rij, dtrans, capi, capj, rvdw, self%kbc, gam, dG, dS)

         ! Capacitance derivative off-diagonal
         dadr_local(:, iat, iat) = +qvec(jat) * dG(:) + dadr_local(:, iat, iat)
         dadr_local(:, jat, jat) = -qvec(iat) * dG(:) + dadr_local(:, jat, jat)
         dadr_local(:, jat, iat) = -qvec(jat) * dG(:) + dadr_local(:, jat, iat)
         dadr_local(:, iat, jat) = +qvec(iat) * dG(:) + dadr_local(:, iat, jat)
         dadL_local(:, :, jat) = -qvec(iat) * dS(:, :) + dadL_local(:, :, jat)
         dadL_local(:, :, iat) = -qvec(jat) * dS(:, :) + dadL_local(:, :, iat)

         call get_dcpair_dir(self%kbc, rij, dtrans, rvdw, capi, capj, dG, dS)

         ! Capacitance derivative diagonal
         dtmp = (self%eta(izp) + self%kqeta(izp) * qloc(iat) + sqrt2pi / radi) &
            & * qvec(iat)
         dadr_local(:, jat, iat) = +dtmp * dG(:) + dadr_local(:, jat, iat)
         dtmp = (self%eta(jzp) + self%kqeta(jzp) * qloc(jat) + sqrt2pi / radj) &
            & * qvec(jat)
         dadr_local(:, iat, jat) = -dtmp * dG(:) + dadr_local(:, iat, jat)
      end do

      ! Diagonal explicit, charge width, and capacitance derivative terms
      gam = 1.0_wp / sqrt(2.0_wp * radi**2)
      dgamdr = -2.0_wp * radi * dradi * gam**3 * dcndr(:, :, iat)
      dgamdL = -2.0_wp * radi * dradi * gam**3 * dcndL(:, :, iat)
      rvdw = self%rvdw(izp, izp)
      call get_damat_dir(zero, dtrans, capi, capi, rvdw, self%kbc, gam, dG, dS, dgam)

      ! Explicit derivative
      dadL_local(:, :, iat) = +dS * qvec(iat) + dadL_local(:, :, iat)

      ! Self-image distances are fixed, but their width changes with the CN
      dadr_local(:, :, iat) = dadr_local(:, :, iat) - dgam * qvec(iat) * dgamdr
      dadL_local(:, :, iat) = dadL_local(:, :, iat) - dgam * qvec(iat) * dgamdL

      ! Capacitance derivative
      call get_damat_dc_dir(zero, dtrans, capi, capi, rvdw, self%kbc, gam, dG, dS)
      dadL_local(:, :, iat) = -qvec(iat) * dS + dadL_local(:, :, iat)

      ! Hardness derivative
      dtmp = self%kqeta(izp) * qvec(iat) * cmat(iat, iat)
      dadr_local(:, :, iat) = +dtmp * dqlocdr(:, :, iat) + dadr_local(:, :, iat)
      dadL_local(:, :, iat) = +dtmp * dqlocdL(:, :, iat) + dadL_local(:, :, iat)

      ! Effective charge width derivative
      dtmp = -sqrt2pi * dradi / (radi**2) * qvec(iat) * cmat(iat, iat)
      dadr_local(:, :, iat) = +dtmp * dcndr(:, :, iat) + dadr_local(:, :, iat)
      dadL_local(:, :, iat) = +dtmp * dcndL(:, :, iat) + dadL_local(:, :, iat)

      ! Capacitance derivative
      dtmp = (self%eta(izp) + self%kqeta(izp) * qloc(iat) + sqrt2pi / radi) &
         & * qvec(iat)
      dadr_local(:, iat, iat) = +dtmp * dcdr(:, iat, iat) + dadr_local(:, iat, iat)
      dadL_local(:, :, iat) = +dtmp * dcdL(:, :, iat) + dadL_local(:, :, iat)

   end do
   !$omp end do
   !$omp critical (get_damat_3d_)
   dadr(:, :, :) = dadr + dadr_local
   dadL(:, :, :) = dadL + dadL_local
   !$omp end critical (get_damat_3d_)
   deallocate(dadL_local, dadr_local)
   !$omp end parallel

end subroutine get_damat_3d


!> Lattice-summed explicit and width derivatives of a Coulomb matrix element
subroutine get_damat_dir(rij, trans, capi, capj, rvdw, kbc, gam, dG, dS, dgam)

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Lattice translation vectors
   real(wp), intent(in) :: trans(:, :)

   !> Bond capacitance of atom i
   real(wp), intent(in) :: capi

   !> Bond capacitance of atom j
   real(wp), intent(in) :: capj

   !> Van-der-Waals radius of the pair
   real(wp), intent(in) :: rvdw

   !> Exponent of error function in bond capacitance
   real(wp), intent(in) :: kbc

   !> Effective Gaussian charge width parameter
   real(wp), intent(in) :: gam

   !> Position derivative contribution
   real(wp), intent(out) :: dG(3)

   !> Strain derivative contribution
   real(wp), intent(out) :: dS(3, 3)

   !> Derivative w.r.t. the Gaussian charge width parameter
   real(wp), intent(out) :: dgam

   integer :: itr
   real(wp) :: vec(3), r1, r2, gtmp, gam2, cmat

   dG(:) = 0.0_wp
   dS(:, :) = 0.0_wp
   dgam = 0.0_wp

   gam2 = gam * gam

   do itr = 1, size(trans, 2)
      vec(:) = rij(:) + trans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle
      r2 = r1 * r1
      call get_cpair(kbc, cmat, r1, rvdw, capi, capj)
      gtmp = 2.0_wp * gam * exp(-r2 * gam2) / (sqrtpi * r2) - erf(r1 * gam) / (r2 * r1)
      dG(:) = dG - cmat * gtmp * vec
      dS(:, :) = dS - cmat * gtmp * outerprod(vec, vec)
      dgam = dgam + cmat * 2.0_wp * exp(-gam2 * r2) / sqrtpi
   end do

end subroutine get_damat_dir


!> Lattice-summed capacitance derivatives of a Coulomb matrix element
subroutine get_damat_dc_dir(rij, trans, capi, capj, rvdw, kbc, gam, dG, dS)

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Lattice translation vectors
   real(wp), intent(in) :: trans(:, :)

   !> Bond capacitance of atom i
   real(wp), intent(in) :: capi

   !> Bond capacitance of atom j
   real(wp), intent(in) :: capj

   !> Van-der-Waals radius of the pair
   real(wp), intent(in) :: rvdw

   !> Exponent of error function in bond capacitance
   real(wp), intent(in) :: kbc

   !> Effective Gaussian charge width parameter
   real(wp), intent(in) :: gam

   !> Position derivative contribution
   real(wp), intent(out) :: dG(3)

   !> Strain derivative contribution
   real(wp), intent(out) :: dS(3, 3)

   integer :: itr
   real(wp) :: vec(3), r1, gtmp(3), stmp(3, 3), tmp

   dG(:) = 0.0_wp
   dS(:, :) = 0.0_wp

   do itr = 1, size(trans, 2)
      vec(:) = rij(:) + trans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle
      call get_dcpair(kbc, vec, rvdw, capi, capj, gtmp, stmp)
      tmp = erf(gam * r1) / r1
      dG(:) = dG(:) + tmp * gtmp
      dS(:, :) = dS(:, :) + tmp * stmp
   end do

end subroutine get_damat_dc_dir


!> Capacitance matrix for a molecular structure
subroutine get_cmat_0d(self, mol, cmat)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Capacitance matrix
   real(wp), intent(out) :: cmat(:, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: vec(3), rvdw, tmp, capi, capj, r1

   !$omp parallel default(none) &
   !$omp& shared(cmat, mol, self) &
   !$omp& private(iat, izp, jat, jzp, vec, r1, rvdw, tmp, capi, capj)
   !$omp do schedule(dynamic)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      capi = self%cap(izp)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r1 = norm2(vec)
         rvdw = self%rvdw(izp, jzp)
         capj = self%cap(jzp)

         call get_cpair(self%kbc, tmp, r1, rvdw, capi, capj)

         ! Off-diagonal elements
         cmat(jat, iat) = -tmp
         cmat(iat, jat) = -tmp
      end do
   end do
   !$omp end do
   ! Diagonal elements as negative sum over the contiguous off-diagonal column
   !$omp do schedule(static)
   do iat = 1, mol%nat
      cmat(iat, iat) = -sum(cmat(:iat - 1, iat)) - sum(cmat(iat + 1:, iat))
   end do
   !$omp end do
   !$omp end parallel

end subroutine get_cmat_0d


!> Capacitance matrix summed over all images for a periodic structure
subroutine get_cmat_3d(self, mol, dtrans, cmat)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Lattice translations for the capacitance sums
   real(wp), intent(in) :: dtrans(:, :)

   !> Capacitance matrix
   real(wp), intent(out) :: cmat(:, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: rij(3), rvdw, csum, capi, capj

   !$omp parallel default(none) &
   !$omp& shared(cmat, mol, self, dtrans) &
   !$omp& private(iat, izp, jat, jzp, rij, rvdw, csum, capi, capj)
   !$omp do schedule(dynamic)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      capi = self%cap(izp)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         rvdw = self%rvdw(izp, jzp)
         capj = self%cap(jzp)
         rij = mol%xyz(:, iat) - mol%xyz(:, jat)
         call get_cpair_dir(self%kbc, rij, dtrans, rvdw, capi, capj, csum)

         ! Off-diagonal elements
         cmat(jat, iat) = -csum
         cmat(iat, jat) = -csum
      end do

      ! Diagonal capacitance (interaction with images)
      rvdw = self%rvdw(izp, izp)
      call get_cpair_dir(self%kbc, zero, dtrans, rvdw, capi, capi, csum)
      cmat(iat, iat) = csum
   end do
   !$omp end do
   ! Add the negative sum over the contiguous off-diagonal column
   !$omp do schedule(static)
   do iat = 1, mol%nat
      cmat(iat, iat) = cmat(iat, iat) - sum(cmat(:iat - 1, iat)) &
         & - sum(cmat(iat + 1:, iat))
   end do
   !$omp end do
   !$omp end parallel

end subroutine get_cmat_3d


!> Bond capacitance of an atom pair at a given distance
pure subroutine get_cpair(kbc, cpair, r1, rvdw, capi, capj)

   !> Exponent of error function in bond capacitance
   real(wp), intent(in) :: kbc

   !> Bond capacitance of the pair
   real(wp), intent(out) :: cpair

   !> Interatomic distance
   real(wp), intent(in) :: r1

   !> Van-der-Waals radius of the pair
   real(wp), intent(in) :: rvdw

   !> Bond capacitance of atom i
   real(wp), intent(in) :: capi

   !> Bond capacitance of atom j
   real(wp), intent(in) :: capj

   real(wp) :: arg

   ! Capacitance of bond between atom i and j
   arg = -kbc * (r1 - rvdw) / rvdw
   cpair = sqrt(capi * capj) * 0.5_wp * (1.0_wp + erf(arg))

end subroutine get_cpair


!> Bond capacitance of an atom pair summed over lattice translations
subroutine get_cpair_dir(kbc, rij, trans, rvdw, capi, capj, cpair)

   !> Exponent of error function in bond capacitance
   real(wp), intent(in) :: kbc

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Lattice translation vectors
   real(wp), intent(in) :: trans(:, :)

   !> Van-der-Waals radius of the pair
   real(wp), intent(in) :: rvdw

   !> Bond capacitance of atom i
   real(wp), intent(in) :: capi

   !> Bond capacitance of atom j
   real(wp), intent(in) :: capj

   !> Lattice-summed bond capacitance of the pair
   real(wp), intent(out) :: cpair

   integer :: itr
   real(wp) :: vec(3), r1, tmp

   cpair = 0.0_wp
   do itr = 1, size(trans, 2)
      vec(:) = rij + trans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle
      call get_cpair(kbc, tmp, r1, rvdw, capi, capj)
      cpair = cpair + tmp
   end do

end subroutine get_cpair_dir


!> Derivatives of the bond capacitance of an atom pair
pure subroutine get_dcpair(kbc, vec, rvdw, capi, capj, dgpair, dspair)

   !> Exponent of error function in bond capacitance
   real(wp), intent(in) :: kbc

   !> Interatomic displacement vector
   real(wp), intent(in) :: vec(3)

   !> Van-der-Waals radius of the pair
   real(wp), intent(in) :: rvdw

   !> Bond capacitance of atom i
   real(wp), intent(in) :: capi

   !> Bond capacitance of atom j
   real(wp), intent(in) :: capj

   !> Position derivative of the bond capacitance
   real(wp), intent(out) :: dgpair(3)

   !> Strain derivative of the bond capacitance
   real(wp), intent(out) :: dspair(3, 3)

   real(wp) :: r1, arg, dtmp

   dgpair(:) = 0.0_wp
   dspair(:, :) = 0.0_wp

   r1 = norm2(vec)
   ! Capacitance of bond between atom i and j
   arg = -(kbc * (r1 - rvdw) / rvdw)**2
   dtmp = -sqrt(capi * capj) * kbc * exp(arg) / (sqrtpi * rvdw)
   dgpair = dtmp * vec / r1
   dspair = outerprod(vec, dgpair)

end subroutine get_dcpair


!> Capacitance matrix derivatives for a molecular structure
subroutine get_dcmat_0d(self, mol, dcdL, dcdr)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Derivative of the capacitance matrix w.r.t. lattice strain
   real(wp), intent(out) :: dcdL(:, :, :)

   !> Derivative of the capacitance matrix w.r.t. positions
   real(wp), intent(out) :: dcdr(:, :, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: vec(3), rvdw, dG(3), dS(3, 3), capi, capj
   real(wp), allocatable :: dcdL_local(:, :, :)

   dcdL(:, :, :) = 0.0_wp

   !$omp parallel default(none) &
   !$omp& shared(dcdr, dcdL, mol, self) &
   !$omp& private(iat, izp, jat, jzp, vec, rvdw, dG, dS, capi, capj) &
   !$omp& private(dcdL_local)
   allocate(dcdL_local(3, 3, mol%nat), source=0.0_wp)
   !$omp do schedule(dynamic)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      capi = self%cap(izp)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)

         call get_dcpair(self%kbc, vec, rvdw, capi, capj, dG, dS)

         ! Off-diagonal elements
         dcdr(:, iat, jat) = +dG
         dcdr(:, jat, iat) = -dG
         dcdL_local(:, :, iat) = dcdL_local(:, :, iat) + dS
         dcdL_local(:, :, jat) = dcdL_local(:, :, jat) + dS
      end do
   end do
   !$omp end do
   !$omp critical (eeqbc_get_dcmat_0d_)
   dcdL(:, :, :) = dcdL + dcdL_local
   !$omp end critical (eeqbc_get_dcmat_0d_)
   deallocate(dcdL_local)

   ! Diagonal elements as negative sum over the off-diagonal row, by antisymmetry
   ! the sum over the contiguous off-diagonal column
   !$omp do schedule(static)
   do iat = 1, mol%nat
      dcdr(:, iat, iat) = sum(dcdr(:, :iat - 1, iat), dim=2) &
         & + sum(dcdr(:, iat + 1:, iat), dim=2)
   end do
   !$omp end do
   !$omp end parallel

end subroutine get_dcmat_0d


!> Capacitance matrix derivatives for a periodic structure
subroutine get_dcmat_3d(self, mol, dtrans, dcdL, dcdr)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Lattice translations for the capacitance sums
   real(wp), intent(in) :: dtrans(:, :)

   !> Derivative of the capacitance matrix w.r.t. lattice strain
   real(wp), intent(out) :: dcdL(:, :, :)

   !> Derivative of the capacitance matrix w.r.t. positions
   real(wp), intent(out) :: dcdr(:, :, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: rij(3), rvdw, dG(3), dS(3, 3)
   real(wp) :: capi, capj
   real(wp), allocatable :: dcdL_local(:, :, :)

   dcdL(:, :, :) = 0.0_wp

   !$omp parallel default(none) &
   !$omp& shared(dcdr, dcdL, mol, self, dtrans) &
   !$omp& private(iat, izp, jat, jzp, rij, rvdw, dG, dS, capi, capj) &
   !$omp& private(dcdL_local)
   allocate(dcdL_local(3, 3, mol%nat), source=0.0_wp)
   !$omp do schedule(dynamic)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      capi = self%cap(izp)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)
         rij = mol%xyz(:, jat) - mol%xyz(:, iat)
         call get_dcpair_dir(self%kbc, rij, dtrans, rvdw, capi, capj, dG, dS)

         ! Off-diagonal elements
         dcdr(:, iat, jat) = +dG
         dcdr(:, jat, iat) = -dG
         dcdL_local(:, :, jat) = dcdL_local(:, :, jat) + dS
         dcdL_local(:, :, iat) = dcdL_local(:, :, iat) + dS
      end do

      ! Positive diagonal elements from the self images
      rvdw = self%rvdw(izp, izp)
      call get_dcpair_dir(self%kbc, zero, dtrans, rvdw, capi, capi, dG, dS)
      dcdL_local(:, :, iat) = dcdL_local(:, :, iat) + dS
   end do
   !$omp end do
   !$omp critical (eeqbc_get_dcmat_3d_)
   dcdL(:, :, :) = dcdL + dcdL_local
   !$omp end critical (eeqbc_get_dcmat_3d_)
   deallocate(dcdL_local)

   ! Diagonal elements as negative sum over the off-diagonal row, by antisymmetry
   ! the sum over the contiguous off-diagonal column
   !$omp do schedule(static)
   do iat = 1, mol%nat
      dcdr(:, iat, iat) = sum(dcdr(:, :iat - 1, iat), dim=2) &
         & + sum(dcdr(:, iat + 1:, iat), dim=2)
   end do
   !$omp end do
   !$omp end parallel

end subroutine get_dcmat_3d


!> Bond capacitance derivatives of an atom pair summed over lattice translations
subroutine get_dcpair_dir(kbc, rij, trans, rvdw, capi, capj, dgpair, dspair)

   !> Exponent of error function in bond capacitance
   real(wp), intent(in) :: kbc

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Lattice translation vectors
   real(wp), intent(in) :: trans(:, :)

   !> Van-der-Waals radius of the pair
   real(wp), intent(in) :: rvdw

   !> Bond capacitance of atom i
   real(wp), intent(in) :: capi

   !> Bond capacitance of atom j
   real(wp), intent(in) :: capj

   !> Lattice-summed position derivative of the bond capacitance
   real(wp), intent(out) :: dgpair(3)

   !> Lattice-summed strain derivative of the bond capacitance
   real(wp), intent(out) :: dspair(3, 3)

   integer :: itr
   real(wp) :: r1, dgtmp(3), dstmp(3, 3), vec(3)

   dgpair(:) = 0.0_wp
   dspair(:, :) = 0.0_wp
   do itr = 1, size(trans, 2)
      vec(:) = rij + trans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle
      call get_dcpair(kbc, vec, rvdw, capi, capj, dgtmp, dstmp)
      dgpair(:) = dgpair + dgtmp
      dspair(:, :) = dspair + dstmp
   end do

end subroutine get_dcpair_dir



!> Add alpha p^T (dA/dR q) + beta p^T dx/dR
subroutine add_model_gradient(self, mol, cache, pvec, alpha, beta, gradient, &
   & sigma)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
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

   if (any(mol%periodic)) then
      call add_model_gradient_3d(self, mol, cache, pvec, alpha, beta, gradient, &
         & sigma)
   else
      call add_model_gradient_0d(self, mol, cache, pvec, alpha, beta, gradient, &
         & sigma)
   end if

end subroutine add_model_gradient


!> Add alpha p^T (dA/dR q) + beta p^T dx/dR for a molecular structure
subroutine add_model_gradient_0d(self, mol, cache, pvec, alpha, beta, gradient, &
   & sigma)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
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

   integer :: iat, jat, izp, jzp
   real(wp) :: vec(3), r1, r2, gam, gam2, gam3, gexp, gerf, dtmp, wcoul
   real(wp) :: pq_i, pq_j, pq_ij, wdiag_i, wdiag_j, dG(3), dS(3, 3), norm_cn
   real(wp), allocatable :: gradient_local(:, :), sigma_local(:, :)
   real(wp), allocatable :: dEdcn_local(:), dEdqloc_local(:)
   real(wp), allocatable :: width(:), dwidth(:), hardness(:), cpvec(:)
   real(wp), allocatable :: dEdcn(:), dEdqloc(:)

   ! Charge widths, their CN derivatives and the hardness of every atom
   allocate(width(mol%nat), dwidth(mol%nat), hardness(mol%nat))
   do iat = 1, mol%nat
      izp = mol%id(iat)
      norm_cn = 1.0_wp / self%avg_cn(izp)**self%norm_exp
      width(iat) = self%rad(izp) * (1.0_wp - self%kcnrad * cache%cn(iat) * norm_cn)
      dwidth(iat) = -self%rad(izp) * self%kcnrad * norm_cn
      hardness(iat) = self%eta(izp) + self%kqeta(izp) * cache%qloc(iat) &
         & + sqrt2pi / width(iat)
   end do

   ! The electronegativity vector is C x, its CN and local charge derivatives
   ! are contracted with C p
   allocate(cpvec(mol%nat))
   call symv(cache%cmat(:mol%nat, :mol%nat), pvec, cpvec, uplo="l")
   allocate(dEdcn(mol%nat), dEdqloc(mol%nat), source=0.0_wp)

   !$omp parallel default(none) &
   !$omp shared(self, mol, cache, pvec, cpvec, width, dwidth, &
   !$omp& hardness, alpha, beta, gradient, sigma, dEdcn, dEdqloc) &
   !$omp private(iat, jat, izp, jzp, vec, r1, r2, gam, gam2, gam3, gexp, gerf, &
   !$omp& dtmp, wcoul, pq_i, pq_j, pq_ij, wdiag_i, wdiag_j, dG, dS) &
   !$omp private(gradient_local, sigma_local, dEdcn_local, dEdqloc_local)
   allocate(gradient_local(3, mol%nat), sigma_local(3, 3), dEdcn_local(mol%nat), &
      & dEdqloc_local(mol%nat), source=0.0_wp)
   !$omp do schedule(dynamic)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ! Products of the contraction vector and the charges: on atom i, on atom j,
      ! and across the pair
      pq_i = pvec(iat) * cache%vrhs(iat)
      ! Weight of the capacitance diagonal in the hardness and electronegativity
      wdiag_i = hardness(iat) * pq_i * alpha + pvec(iat) * cache%xtmp(iat) * beta
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         pq_j = pvec(jat) * cache%vrhs(jat)
         wdiag_j = hardness(jat) * pq_j * alpha + pvec(jat) * cache%xtmp(jat) * beta
         pq_ij = pvec(iat) * cache%vrhs(jat) + pvec(jat) * cache%vrhs(iat)

         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
         r1 = sqrt(r2)
         gam2 = 1.0_wp / (width(iat)**2 + width(jat)**2)
         gam = sqrt(gam2)
         gam3 = gam * gam2
         gexp = 2.0_wp * exp(-gam2 * r2) / sqrtpi
         gerf = erf(gam * r1)
         wcoul = cache%cmat(iat, jat) * pq_ij * alpha

         ! 1. Charge widths, through the coordination numbers
         dEdcn_local(iat) = dEdcn_local(iat) &
            & - gexp * width(iat) * dwidth(iat) * gam3 * wcoul
         dEdcn_local(jat) = dEdcn_local(jat) &
            & - gexp * width(jat) * dwidth(jat) * gam3 * wcoul

         ! 2. Explicit geometry derivative of the Coulomb interaction
         dG = (gam * gexp - gerf / r1) / r2 * vec
         gradient_local(:, iat) = gradient_local(:, iat) - dG * wcoul
         gradient_local(:, jat) = gradient_local(:, jat) + dG * wcoul
         sigma_local(:, :) = sigma_local + outerprod(vec, dG) * wcoul

         ! 3. Bond capacitance, in the Coulomb matrix and the electronegativity,
         ! the diagonal enters as negative sum over the off-diagonal elements
         call get_dcpair(self%kbc, vec, self%rvdw(izp, jzp), self%cap(izp), &
            & self%cap(jzp), dG, dS)
         dtmp = gerf / r1 * pq_ij * alpha - hardness(jat) * pq_j * alpha &
            & + (pvec(iat) * cache%xtmp(jat) &
            & - pvec(jat) * (cache%xtmp(jat) - cache%xtmp(iat))) * beta
         gradient_local(:, iat) = gradient_local(:, iat) + (dtmp - wdiag_i) * dG
         dtmp = -gerf / r1 * pq_ij * alpha + hardness(iat) * pq_i * alpha &
            & - (pvec(jat) * cache%xtmp(iat) &
            & - pvec(iat) * (cache%xtmp(iat) - cache%xtmp(jat))) * beta
         gradient_local(:, jat) = gradient_local(:, jat) + (dtmp + wdiag_j) * dG
         dtmp = gerf / r1 * pq_ij * alpha &
            & + (pvec(iat) * cache%xtmp(jat) + pvec(jat) * cache%xtmp(iat)) * beta
         sigma_local(:, :) = sigma_local - (dtmp - wdiag_i - wdiag_j) * dS
      end do

      ! 4. Diagonal of the capacitance matrix
      dEdqloc_local(iat) = dEdqloc_local(iat) &
         & + self%kqeta(izp) * pq_i * cache%cmat(iat, iat) * alpha &
         & + cpvec(iat) * self%kqchi(izp) * beta
      dEdcn_local(iat) = dEdcn_local(iat) &
         & - sqrt2pi * dwidth(iat) / width(iat)**2 * pq_i * cache%cmat(iat, iat) &
         & * alpha + cpvec(iat) * self%kcnchi(izp) * beta
   end do
   !$omp end do
   !$omp critical (eeqbc_add_model_gradient_0d_)
   gradient(:, :) = gradient + gradient_local
   sigma(:, :) = sigma + sigma_local
   dEdcn(:) = dEdcn + dEdcn_local
   dEdqloc(:) = dEdqloc + dEdqloc_local
   !$omp end critical (eeqbc_add_model_gradient_0d_)
   deallocate(gradient_local, sigma_local, dEdcn_local, dEdqloc_local)
   !$omp end parallel

   call self%ncoord%add_coordination_number_derivs(mol, cache%cntrans, dEdcn, &
      & gradient, sigma)
   if (allocated(self%ncoord_en)) then
      call self%ncoord_en%add_coordination_number_derivs(mol, cache%cntrans, &
         & dEdqloc, gradient, sigma)
   end if

end subroutine add_model_gradient_0d


!> Add alpha p^T (dA/dR q) + beta p^T dx/dR for a periodic structure
subroutine add_model_gradient_3d(self, mol, cache, pvec, alpha, beta, gradient, &
   & sigma)

   !> Bond capacitor electronegativity equilibration model
   class(eeqbc_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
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

   integer :: iat, jat, izp, jzp
   real(wp) :: vec(3), gam, gam3, dgam, capi, capj, rvdw, ctmp, dtmp, wcoul
   real(wp) :: pq_i, pq_j, pq_ij, wdiag_i, wdiag_j, dG(3), dS(3, 3), norm_cn
   real(wp), allocatable :: gradient_local(:, :), sigma_local(:, :)
   real(wp), allocatable :: dEdcn_local(:), dEdqloc_local(:)
   real(wp), allocatable :: width(:), dwidth(:), hardness(:), cpvec(:)
   real(wp), allocatable :: dEdcn(:), dEdqloc(:)

   ! Charge widths, their CN derivatives and the hardness of every atom
   allocate(width(mol%nat), dwidth(mol%nat), hardness(mol%nat))
   do iat = 1, mol%nat
      izp = mol%id(iat)
      norm_cn = 1.0_wp / self%avg_cn(izp)**self%norm_exp
      width(iat) = self%rad(izp) * (1.0_wp - self%kcnrad * cache%cn(iat) * norm_cn)
      dwidth(iat) = -self%rad(izp) * self%kcnrad * norm_cn
      hardness(iat) = self%eta(izp) + self%kqeta(izp) * cache%qloc(iat) &
         & + sqrt2pi / width(iat)
   end do

   ! The electronegativity vector is C x, its CN and local charge derivatives
   ! are contracted with C p
   allocate(cpvec(mol%nat))
   call symv(cache%cmat(:mol%nat, :mol%nat), pvec, cpvec, uplo="l")
   allocate(dEdcn(mol%nat), dEdqloc(mol%nat), source=0.0_wp)

   !$omp parallel default(none) &
   !$omp shared(self, mol, cache, pvec, cpvec, width, dwidth, &
   !$omp& hardness, alpha, beta, gradient, sigma, dEdcn, dEdqloc) &
   !$omp private(iat, jat, izp, jzp, vec, gam, gam3, dgam, capi, capj, rvdw, &
   !$omp& ctmp, dtmp, wcoul, pq_i, pq_j, pq_ij, wdiag_i, wdiag_j, dG, dS) &
   !$omp private(gradient_local, sigma_local, dEdcn_local, dEdqloc_local)
   allocate(gradient_local(3, mol%nat), sigma_local(3, 3), dEdcn_local(mol%nat), &
      & dEdqloc_local(mol%nat), source=0.0_wp)
   !$omp do schedule(dynamic)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      capi = self%cap(izp)
      ! Products of the contraction vector and the charges: on atom i, on atom j,
      ! and across the pair
      pq_i = pvec(iat) * cache%vrhs(iat)
      ! Weight of the capacitance diagonal in the hardness and electronegativity
      wdiag_i = hardness(iat) * pq_i * alpha + pvec(iat) * cache%xtmp(iat) * beta
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         capj = self%cap(jzp)
         rvdw = self%rvdw(izp, jzp)
         pq_j = pvec(jat) * cache%vrhs(jat)
         wdiag_j = hardness(jat) * pq_j * alpha + pvec(jat) * cache%xtmp(jat) * beta
         pq_ij = pvec(iat) * cache%vrhs(jat) + pvec(jat) * cache%vrhs(iat)
         gam = 1.0_wp / sqrt(width(iat)**2 + width(jat)**2)
         gam3 = gam**3
         wcoul = pq_ij * alpha
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)

         ! 1. Explicit geometry derivative and charge widths of the Coulomb matrix
         call get_damat_dir(vec, cache%dtrans, capi, capj, rvdw, self%kbc, gam, &
            & dG, dS, dgam)
         dEdcn_local(iat) = dEdcn_local(iat) &
            & + dgam * width(iat) * dwidth(iat) * gam3 * wcoul
         dEdcn_local(jat) = dEdcn_local(jat) &
            & + dgam * width(jat) * dwidth(jat) * gam3 * wcoul
         gradient_local(:, iat) = gradient_local(:, iat) - dG * wcoul
         gradient_local(:, jat) = gradient_local(:, jat) + dG * wcoul
         sigma_local(:, :) = sigma_local + dS * wcoul

         ! 2. Bond capacitance in the Coulomb matrix
         call get_damat_dc_dir(vec, cache%dtrans, capi, capj, rvdw, self%kbc, &
            & gam, dG, dS)
         gradient_local(:, iat) = gradient_local(:, iat) + dG * wcoul
         gradient_local(:, jat) = gradient_local(:, jat) - dG * wcoul
         sigma_local(:, :) = sigma_local - dS * wcoul

         ! 3. Bond capacitance in the hardness and the electronegativity,
         ! the diagonal enters as negative sum over the off-diagonal elements
         call get_dcpair_dir(self%kbc, vec, cache%dtrans, rvdw, capi, capj, dG, dS)
         dtmp = -hardness(jat) * pq_j * alpha &
            & + (pvec(iat) * cache%xtmp(jat) &
            & - pvec(jat) * (cache%xtmp(jat) - cache%xtmp(iat))) * beta
         gradient_local(:, iat) = gradient_local(:, iat) + (dtmp - wdiag_i) * dG
         dtmp = hardness(iat) * pq_i * alpha &
            & - (pvec(jat) * cache%xtmp(iat) &
            & - pvec(iat) * (cache%xtmp(iat) - cache%xtmp(jat))) * beta
         gradient_local(:, jat) = gradient_local(:, jat) + (dtmp + wdiag_j) * dG
         dtmp = (pvec(iat) * cache%xtmp(jat) + pvec(jat) * cache%xtmp(iat)) * beta
         sigma_local(:, :) = sigma_local - (dtmp - wdiag_i - wdiag_j) * dS
      end do

      ! 4. Periodic images of atom i
      gam = 1.0_wp / (sqrt(2.0_wp) * width(iat))
      gam3 = gam**3
      rvdw = self%rvdw(izp, izp)
      call get_damat_dir(zero, cache%dtrans, capi, capi, rvdw, self%kbc, gam, &
         & dG, dS, dgam)
      sigma_local(:, :) = sigma_local + dS * pq_i * alpha
      dEdcn_local(iat) = dEdcn_local(iat) &
         & + dgam * 2.0_wp * width(iat) * dwidth(iat) * gam3 * pq_i * alpha
      call get_damat_dc_dir(zero, cache%dtrans, capi, capi, rvdw, self%kbc, gam, &
         & dG, dS)
      sigma_local(:, :) = sigma_local - dS * pq_i * alpha
      ! Self-image capacitance enters the diagonal and the electronegativity,
      ! only the hardness part remains
      call get_dcpair_dir(self%kbc, zero, cache%dtrans, rvdw, capi, capi, dG, dS)
      sigma_local(:, :) = sigma_local &
         & + (wdiag_i - pvec(iat) * cache%xtmp(iat) * beta) * dS

      ! 5. Diagonal of the capacitance matrix, without the self-image capacitance
      call get_cpair_dir(self%kbc, zero, cache%dtrans, rvdw, capi, capi, ctmp)
      dEdqloc_local(iat) = dEdqloc_local(iat) &
         & + self%kqeta(izp) * pq_i * cache%cmat(iat, iat) * alpha &
         & + (cpvec(iat) - ctmp * pvec(iat)) * self%kqchi(izp) * beta
      dEdcn_local(iat) = dEdcn_local(iat) &
         & - sqrt2pi * dwidth(iat) / width(iat)**2 * pq_i * cache%cmat(iat, iat) &
         & * alpha + (cpvec(iat) - ctmp * pvec(iat)) * self%kcnchi(izp) * beta
   end do
   !$omp end do
   !$omp critical (eeqbc_add_model_gradient_3d_)
   gradient(:, :) = gradient + gradient_local
   sigma(:, :) = sigma + sigma_local
   dEdcn(:) = dEdcn + dEdcn_local
   dEdqloc(:) = dEdqloc + dEdqloc_local
   !$omp end critical (eeqbc_add_model_gradient_3d_)
   deallocate(gradient_local, sigma_local, dEdcn_local, dEdqloc_local)
   !$omp end parallel

   call self%ncoord%add_coordination_number_derivs(mol, cache%cntrans, dEdcn, &
      & gradient, sigma)
   if (allocated(self%ncoord_en)) then
      call self%ncoord_en%add_coordination_number_derivs(mol, cache%cntrans, &
         & dEdqloc, gradient, sigma)
   end if

end subroutine add_model_gradient_3d

end module multicharge_model_eeqbc
