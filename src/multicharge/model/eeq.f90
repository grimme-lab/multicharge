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

!> @file multicharge/model/eeq.f90
!> Provides implementation of the electronegativity equilibration model (EEQ)

!> Electronegativity equilibration charge model published in
!>
!> E. Caldeweyher, S. Ehlert, A. Hansen, H. Neugebauer, S. Spicher, C. Bannwarth
!> and S. Grimme, *J. Chem. Phys.*, **2019**, 150, 154122.
!> DOI: [10.1063/1.5090222](https://dx.doi.org/10.1063/1.5090222)
module multicharge_model_eeq
   use mctc_cutoff, only: get_lattice_points
   use mctc_env, only: error_type, fatal_error, wp
   use mctc_io, only: structure_type
   use mctc_io_constants, only: pi
   use mctc_io_math, only: outerprod
   use mctc_ncoord, only: new_ncoord, cn_count
   use multicharge_blas, only: gemv, gemm
   use multicharge_ewald, only: ewald_data, ewald_work, get_ewald_setup, &
      & prepare_amat_rec, prepare_damat_rec, prepare_hess_rec, &
      & get_amat_rec, get_damat_rec, get_hess_rec
   use multicharge_model_cache, only: mchrg_cache
   use multicharge_model_hessian, only: coulomb_kernel, radial_hessian, &
      & add_pair_hessian, add_pair_block
   use multicharge_model_type, only: mchrg_model_type
   implicit none
   private

   public :: eeq_model, new_eeq_model


   !> Electronegativity equilibration model
   type, extends(mchrg_model_type) :: eeq_model
   contains

      !> Update and allocate cache
      procedure :: update

      !> Calculate Coulomb matrix
      procedure :: get_coulomb_matrix

      !> Calculate derivatives of Coulomb matrix
      procedure :: get_coulomb_derivs

      !> Calculate right-hand side (electronegativity vector)
      procedure :: get_xvec

      !> Calculate EN vector derivatives
      procedure :: get_xvec_derivs

      !> Contract the explicit derivatives with a charge-like vector
      procedure :: add_model_gradient

      !> Cartesian second-response curvature at fixed lattice
      procedure :: add_model_hessian

   end type eeq_model


   real(wp), parameter :: sqrtpi = sqrt(pi)
   real(wp), parameter :: sqrt2pi = sqrt(2.0_wp/pi)
   real(wp), parameter :: zero(3) = 0.0_wp

   !> Label of the electronegativity equilibration model
   character(len=*), parameter :: label_eeq = "EEQ-2019"

   !> Threshold for skipping the self-image in direct-space lattice sums
   real(wp), parameter :: eps = sqrt(epsilon(0.0_wp))

   !> Regularization of the square root CN dependence of the electronegativity
   real(wp), parameter :: reg = 1.0e-14_wp


contains


!> Create a new electronegativity equilibration model
subroutine new_eeq_model(self, mol, error, chi, rad, eta, kcnchi, &
   & cutoff, cn_exp, rcov, cn_max)

   !> Electronegativity equilibration model
   type(eeq_model), intent(out) :: self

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

   !> Cutoff radius for coordination number
   real(wp), intent(in), optional :: cutoff

   !> Steepness of the CN counting function
   real(wp), intent(in), optional :: cn_exp

   !> Covalent radii for CN
   real(wp), intent(in), optional :: rcov(:)

   !> Maximum CN cutoff for CN
   real(wp), intent(in), optional :: cn_max

   self%label = label_eeq
   self%chi = chi
   self%rad = rad
   self%eta = eta
   self%kcnchi = kcnchi

   call new_ncoord(self%ncoord, mol, cn_count%erf, error, &
      & cutoff=cutoff, kcn=cn_exp, rcov=rcov, cut=cn_max)

end subroutine new_eeq_model


!> Store the coordination numbers and set up the periodic environment
subroutine update(self, mol, error, cache, trans, qcp)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Error handling
   type(error_type), allocatable, intent(out) :: error

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Lattice translations within the coordination number cutoff
   real(wp), intent(in) :: trans(:, :)

   !> Prepare the charge response with the CN derivatives
   logical, intent(in), optional :: qcp

   logical :: deriv

   deriv = .false.
   if (present(qcp)) deriv = qcp

   if (.not. allocated(cache%cn)) allocate(cache%cn(mol%nat))
   if (.not. allocated(cache%vrhs)) allocate(cache%vrhs(mol%nat + 1))

   if (deriv) then
      if (.not. allocated(cache%dcndr)) allocate(cache%dcndr(3, mol%nat, mol%nat))
      if (.not. allocated(cache%dcndL)) allocate(cache%dcndL(3, 3, mol%nat))
      call self%ncoord%get_coordination_number(mol, trans, cache%cn, &
         & cache%dcndr, cache%dcndL)
   else
      call self%ncoord%get_coordination_number(mol, trans, cache%cn)
      ! Derivatives of an earlier structure must not reach the charge response
      if (allocated(cache%dcndr)) deallocate(cache%dcndr)
      if (allocated(cache%dcndL)) deallocate(cache%dcndL)
   end if

   ! Keep the lattice points of the coordination number for the gradient
   cache%cntrans = trans

   if (any(mol%periodic)) then
      if (.not. all(mol%periodic) .and. abs(mol%charge) > eps) then
         call fatal_error(error, &
            & "Charged 1D and 2D periodic systems are not supported by EEQ")
         return
      end if

      call get_ewald_setup(mol, get_gam_min(self), cache%ewald, error)
      if (allocated(error)) return
   else
      cache%ewald = ewald_data()
   end if

end subroutine update


!> Evaluate the right-hand side (electronegativity vector)
subroutine get_xvec(self, mol, cache, xvec)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Electronegativity vector, total charge in the last entry
   real(wp), intent(out) :: xvec(:)

   integer :: iat, izp
   real(wp) :: tmp

   !$omp parallel do default(none) schedule(static) &
   !$omp shared(mol, self, xvec, cache) private(iat, izp, tmp)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      tmp = self%kcnchi(izp) / sqrt(cache%cn(iat) + reg)
      xvec(iat) = -self%chi(izp) + tmp * cache%cn(iat)
   end do
   xvec(mol%nat + 1) = mol%charge

end subroutine get_xvec


!> Evaluate the derivatives of the electronegativity vector
subroutine get_xvec_derivs(self, mol, cache, dxdr, dxdL)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   !> Derivative of the EN vector w.r.t. atomic positions
   real(wp), intent(out), contiguous :: dxdr(:, :, :)

   !> Derivative of the EN vector w.r.t. lattice strain
   real(wp), intent(out), contiguous :: dxdL(:, :, :)

   integer :: iat, izp
   real(wp) :: tmp

   dxdr(:, :, :) = 0.0_wp
   dxdL(:, :, :) = 0.0_wp

   !$omp parallel do default(none) schedule(static) &
   !$omp shared(mol, self, cache, dxdr, dxdL) &
   !$omp private(iat, izp, tmp)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      tmp = self%kcnchi(izp) * (0.5_wp*cache%cn(iat) + reg) / (cache%cn(iat) + reg)**1.5_wp
      dxdr(:, :, iat) = tmp * cache%dcndr(:, :, iat)
      dxdL(:, :, iat) = tmp * cache%dcndL(:, :, iat)
   end do

end subroutine get_xvec_derivs


!> Evaluate the Coulomb matrix
subroutine get_coulomb_matrix(self, mol, cache)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Cache for the charge model
   type(mchrg_cache), intent(inout) :: cache

   ! Bordered by the total charge constraint
   if (.not. allocated(cache%amat)) then
      allocate(cache%amat(mol%nat + 1, mol%nat + 1))
   end if

   if (any(mol%periodic)) then
      call get_amat_pbc(self, mol, cache%ewald, cache%amat)
   else
      call get_amat_0d(self, mol, cache%amat)
   end if

   ! Border the matrix with the total charge constraint
   cache%amat(mol%nat + 1, 1:mol%nat + 1) = 1.0_wp
   cache%amat(1:mol%nat + 1, mol%nat + 1) = 1.0_wp
   cache%amat(mol%nat + 1, mol%nat + 1) = 0.0_wp

end subroutine get_coulomb_matrix


!> Coulomb matrix of Gaussian charges for a molecular structure
subroutine get_amat_0d(self, mol, amat)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Coulomb matrix, bordered by the charge constraint
   real(wp), intent(out) :: amat(:, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: vec(3), r2, gam, tmp

   ! Every matrix element belongs to one pair; no thread-local matrix is needed.
   !$omp parallel do default(none) schedule(dynamic) &
   !$omp shared(amat, mol, self) &
   !$omp private(iat, jat, izp, jzp, gam, vec, r2, tmp)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
         gam = 1.0_wp / (self%rad(izp)**2 + self%rad(jzp)**2)
         tmp = erf(sqrt(r2 * gam)) / sqrt(r2)
         amat(jat, iat) = tmp
         amat(iat, jat) = tmp
      end do
      amat(iat, iat) = self%eta(izp) + sqrt2pi / self%rad(izp)
   end do
   !$omp end parallel do

end subroutine get_amat_0d


!> Smallest Gaussian charge exponent of any pair, set by the widest charge
pure function get_gam_min(self) result(gam)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Smallest pair exponent 1/sqrt(rad_i**2 + rad_j**2)
   real(wp) :: gam

   gam = 1.0_wp / (sqrt(2.0_wp) * maxval(self%rad))

end function get_gam_min


!> Coulomb matrix of Gaussian charges for a 1D, 2D, or 3D periodic structure (Ewald sum)
subroutine get_amat_pbc(self, mol, ewald, amat)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Periodic Ewald geometry and lattice translations
   type(ewald_data), intent(in) :: ewald

   !> Coulomb matrix, bordered by the charge constraint
   real(wp), intent(out) :: amat(:, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: rij(3), gam, dtmp, rtmp, rself, tmp
   real(wp), allocatable :: self_diag(:)
   type(ewald_work) :: work

   call prepare_amat_rec(ewald, work, rself)

   ! Self-interaction depends only on species; precompute once per unique element
   allocate(self_diag(mol%nid))
   do izp = 1, mol%nid
      gam = 1.0_wp / (sqrt(2.0_wp) * self%rad(izp))
      call get_amat_dir(zero, gam, ewald%alpha, ewald%dtrans, dtmp)
      self_diag(izp) = dtmp + rself - 2.0_wp * ewald%alpha / sqrtpi &
         & + (self%eta(izp) + sqrt2pi / self%rad(izp))
   end do

   ! Every matrix element belongs to one pair; no thread-local matrix is needed.
   !$omp parallel do default(none) schedule(dynamic) &
   !$omp shared(amat, mol, self, ewald, work, self_diag) &
   !$omp private(iat, jat, izp, jzp, gam, rij, dtmp, rtmp, tmp)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      do jat = 1, iat
         jzp = mol%id(jat)

         if (iat == jat) then
            tmp = self_diag(izp)
         else
            gam = 1.0_wp / sqrt(self%rad(izp)**2 + self%rad(jzp)**2)
            rij = mol%xyz(:, jat) - mol%xyz(:, iat)
            call get_amat_dir(rij, gam, ewald%alpha, ewald%dtrans, dtmp)
            call get_amat_rec(ewald, work, rij, rtmp)
            tmp = dtmp + rtmp
         end if
         amat(jat, iat) = tmp
         amat(iat, jat) = tmp
      end do
   end do
   !$omp end parallel do

end subroutine get_amat_pbc


!> Direct-space Ewald contribution to the Coulomb matrix
pure subroutine get_amat_dir(rij, gam, alp, trans, amat)

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Effective Gaussian charge width parameter
   real(wp), intent(in) :: gam

   !> Ewald splitting parameter
   real(wp), intent(in) :: alp

   !> Direct-space lattice translation vectors
   real(wp), intent(in) :: trans(:, :)

   !> Direct-space Coulomb matrix element contribution
   real(wp), intent(out) :: amat

   integer :: itr
   real(wp) :: vec(3), r1, tmp

   amat = 0.0_wp

   do itr = 1, size(trans, 2)
      vec(:) = rij + trans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle

      tmp = (erf(gam * r1) - erf(alp * r1)) / r1
      amat = amat + tmp
   end do

end subroutine get_amat_dir


!> Evaluate the derivatives of the Coulomb matrix contracted with a charge vector
subroutine get_coulomb_derivs(self, mol, cache, qvec, dadr, dadL)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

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
      call get_damat_pbc(self, mol, cache%ewald, qvec, dadr, dadL)
   else
      call get_damat_0d(self, mol, qvec, dadr, dadL)
   end if

end subroutine get_coulomb_derivs


!> Coulomb matrix derivatives for a molecular structure
subroutine get_damat_0d(self, mol, qvec, dadr, dadL)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Partial charge vector
   real(wp), intent(in) :: qvec(:)

   !> Derivative of the Coulomb matrix w.r.t. atomic positions
   real(wp), intent(out) :: dadr(:, :, :)

   !> Derivative of the Coulomb matrix w.r.t. lattice strain
   real(wp), intent(out) :: dadL(:, :, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: vec(3), r2, gam, arg, dtmp, dG(3), dS(3, 3)
   real(wp), allocatable :: dadL_local(:, :, :)

   dadL(:, :, :) = 0.0_wp
   ! Pair blocks have unique owners; atom-wise sums go to thread-local buffers
   !$omp parallel default(none) shared(dadr, dadL, mol, self, qvec) &
   !$omp private(iat, jat, izp, jzp, gam, r2, vec, dG, dS, dtmp, arg) &
   !$omp private(dadL_local)
   allocate(dadL_local(3, 3, mol%nat), source=0.0_wp)
   !$omp do schedule(static)
   do iat = 1, size(dadr, 3)
      dadr(:, :, iat) = 0.0_wp
   end do
   !$omp end do
   !$omp do schedule(dynamic)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
         gam = 1.0_wp / sqrt(self%rad(izp)**2 + self%rad(jzp)**2)
         arg = gam * gam * r2
         dtmp = 2.0_wp * gam * exp(-arg) / (sqrtpi * r2) &
            & - erf(sqrt(arg)) / (r2 * sqrt(r2))
         dG = dtmp * vec
         dS = outerprod(vec, dG)
         dadr(:, iat, jat) = -dG * qvec(iat)
         dadr(:, jat, iat) = +dG * qvec(jat)
         dadL_local(:, :, jat) = dadL_local(:, :, jat) + dS * qvec(iat)
         dadL_local(:, :, iat) = dadL_local(:, :, iat) + dS * qvec(jat)
      end do
   end do
   !$omp end do
   ! On-site derivatives are the negative sum over the off-site ones
   !$omp do schedule(static)
   do iat = 1, mol%nat
      dadr(:, iat, iat) = -sum(dadr(:, :, iat), dim=2)
   end do
   !$omp end do nowait
   !$omp critical (eeq_get_damat_0d_)
   dadL(:, :, :mol%nat) = dadL(:, :, :mol%nat) + dadL_local
   !$omp end critical (eeq_get_damat_0d_)
   deallocate(dadL_local)
   !$omp end parallel

end subroutine get_damat_0d


!> Coulomb matrix derivatives for a 1D, 2D, or 3D periodic structure (Ewald sum)
subroutine get_damat_pbc(self, mol, ewald, qvec, dadr, dadL)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Periodic Ewald geometry and lattice translations
   type(ewald_data), intent(in) :: ewald

   !> Partial charge vector
   real(wp), intent(in) :: qvec(:)

   !> Derivative of the Coulomb matrix w.r.t. atomic positions
   real(wp), intent(out) :: dadr(:, :, :)

   !> Derivative of the Coulomb matrix w.r.t. lattice strain
   real(wp), intent(out) :: dadL(:, :, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: gam, rij(3), ds_self(3, 3)
   real(wp) :: dg(3), ds(3, 3), dgd(3), dsd(3, 3), dgr(3), dsr(3, 3)
   real(wp), allocatable :: self_strain(:, :, :), dadL_local(:, :, :)
   type(ewald_work) :: work

   call prepare_damat_rec(ewald, work, ds_self)

   ! Self-image strain depends only on species; precompute once per unique element
   allocate(self_strain(3, 3, mol%nid))
   do izp = 1, mol%nid
      gam = 1.0_wp / (sqrt(2.0_wp) * self%rad(izp))
      call get_damat_dir(zero, gam, ewald%alpha, ewald%dtrans, dgd, dsd)
      self_strain(:, :, izp) = dsd + ds_self
   end do

   dadL(:, :, :) = 0.0_wp
   ! Pair blocks have unique owners; atom-wise sums go to thread-local buffers
   !$omp parallel default(none) &
   !$omp shared(dadr, dadL, mol, self, ewald, work, self_strain, qvec) &
   !$omp private(iat, jat, izp, jzp, gam, rij, &
   !$omp& dg, ds, dgd, dsd, dgr, dsr) &
   !$omp private(dadL_local)
   allocate(dadL_local(3, 3, mol%nat), source=0.0_wp)
   !$omp do schedule(static)
   do iat = 1, size(dadr, 3)
      dadr(:, :, iat) = 0.0_wp
   end do
   !$omp end do
   !$omp do schedule(dynamic)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      do jat = 1, iat
         jzp = mol%id(jat)

         if (iat == jat) then
            dadL_local(:, :, iat) = dadL_local(:, :, iat) + self_strain(:, :, izp) * qvec(iat)
         else
            gam = 1.0_wp / sqrt(self%rad(izp)**2 + self%rad(jzp)**2)
            rij = mol%xyz(:, jat) - mol%xyz(:, iat)
            call get_damat_dir(rij, gam, ewald%alpha, ewald%dtrans, dgd, dsd)
            call get_damat_rec(ewald, work, rij, dgr, dsr)
            dg = dgd + dgr
            ds = dsd + dsr
            dadr(:, iat, jat) = -dg * qvec(iat)
            dadr(:, jat, iat) = +dg * qvec(jat)
            dadL_local(:, :, jat) = dadL_local(:, :, jat) + ds * qvec(iat)
            dadL_local(:, :, iat) = dadL_local(:, :, iat) + ds * qvec(jat)
         end if
      end do
   end do
   !$omp end do
   ! On-site derivatives are the negative sum over the off-site ones
   !$omp do schedule(static)
   do iat = 1, mol%nat
      dadr(:, iat, iat) = -sum(dadr(:, :, iat), dim=2)
   end do
   !$omp end do nowait
   !$omp critical (eeq_get_damat_pbc_)
   dadL(:, :, :mol%nat) = dadL(:, :, :mol%nat) + dadL_local
   !$omp end critical (eeq_get_damat_pbc_)
   deallocate(dadL_local)
   !$omp end parallel

end subroutine get_damat_pbc


!> Direct-space Ewald derivatives of the Coulomb matrix
pure subroutine get_damat_dir(rij, gam, alp, trans, dg, ds)

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Effective Gaussian charge width parameter
   real(wp), intent(in) :: gam

   !> Ewald splitting parameter
   real(wp), intent(in) :: alp

   !> Direct-space lattice translation vectors
   real(wp), intent(in) :: trans(:, :)

   !> Position derivative contribution
   real(wp), intent(out) :: dg(3)

   !> Strain derivative contribution
   real(wp), intent(out) :: ds(3, 3)

   integer :: itr
   real(wp) :: vec(3), r1, r2, inv_r, inv_r2, gtmp, atmp, dtmp
   real(wp) :: gam2, alp2, fac_g, fac_a

   dg(:) = 0.0_wp
   ds(:, :) = 0.0_wp

   gam2 = gam * gam
   alp2 = alp * alp
   fac_g = (2.0_wp / sqrtpi) * gam
   fac_a = (2.0_wp / sqrtpi) * alp

   do itr = 1, size(trans, 2)
      vec(:) = rij + trans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle

      r2 = r1 * r1
      inv_r = 1.0_wp / r1
      inv_r2 = inv_r * inv_r
      gtmp = fac_g * exp(-r2 * gam2) - erf(r1 * gam) * inv_r
      atmp = erf(r1 * alp) * inv_r - fac_a * exp(-r2 * alp2)
      dtmp = (gtmp + atmp) * inv_r2
      dg(:) = dg + dtmp * vec
      ds(:, :) = ds + dtmp * outerprod(vec, vec)
   end do

end subroutine get_damat_dir


!> Add alpha p^T (dA/dR q) + beta p^T dx/dR, the electronegativity depends on the
!> coordination numbers only
subroutine add_model_gradient(self, mol, cache, pvec, alpha, beta, gradient, &
   & sigma)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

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
      call add_model_gradient_pbc(self, mol, cache, pvec, alpha, beta, gradient, &
         & sigma)
   else
      call add_model_gradient_0d(self, mol, cache, pvec, alpha, beta, gradient, &
         & sigma)
   end if

end subroutine add_model_gradient


!> Add alpha p^T (dA/dR q) + beta p^T dx/dR for a molecular structure
subroutine add_model_gradient_0d(self, mol, cache, pvec, alpha, beta, gradient, &
   & sigma)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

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
   real(wp) :: vec(3), r2, gam, arg, dtmp, wij, dG(3)
   real(wp), allocatable :: gradient_local(:, :), sigma_local(:, :), dEdcn(:)

   allocate(dEdcn(mol%nat))

   !$omp parallel default(none) &
   !$omp shared(mol, self, cache, pvec, alpha, beta, gradient, sigma, dEdcn) &
   !$omp private(iat, jat, izp, jzp, vec, r2, gam, arg, dtmp, wij, dG) &
   !$omp private(gradient_local, sigma_local)
   allocate(gradient_local(3, mol%nat), source=0.0_wp)
   allocate(sigma_local(3, 3), source=0.0_wp)
   !$omp do schedule(dynamic)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ! Electronegativity derivative through the coordination number,
      ! each atom is owned by one iteration
      dEdcn(iat) = beta * pvec(iat) * self%kcnchi(izp) &
         & * (0.5_wp * cache%cn(iat) + reg) / (cache%cn(iat) + reg)**1.5_wp
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         vec = mol%xyz(:, jat) - mol%xyz(:, iat)
         r2 = vec(1)**2 + vec(2)**2 + vec(3)**2
         gam = 1.0_wp / sqrt(self%rad(izp)**2 + self%rad(jzp)**2)
         arg = gam * gam * r2
         dtmp = 2.0_wp * gam * exp(-arg) / (sqrtpi * r2) &
            & - erf(sqrt(arg)) / (r2 * sqrt(r2))
         wij = alpha * (pvec(iat) * cache%vrhs(jat) + pvec(jat) * cache%vrhs(iat))
         dG = dtmp * wij * vec
         gradient_local(:, iat) = gradient_local(:, iat) - dG
         gradient_local(:, jat) = gradient_local(:, jat) + dG
         sigma_local(:, :) = sigma_local + outerprod(dG, vec)
      end do
   end do
   !$omp end do
   !$omp critical (eeq_add_model_gradient_0d_)
   gradient(:, :) = gradient + gradient_local
   sigma(:, :) = sigma + sigma_local
   !$omp end critical (eeq_add_model_gradient_0d_)
   deallocate(gradient_local, sigma_local)
   !$omp end parallel

   call self%ncoord%add_coordination_number_derivs(mol, cache%cntrans, dEdcn, &
      & gradient, sigma)

end subroutine add_model_gradient_0d


!> Add alpha p^T (dA/dR q) + beta p^T dx/dR for a 1D, 2D, or 3D periodic
!> structure (Ewald sum)
subroutine add_model_gradient_pbc(self, mol, cache, pvec, alpha, beta, gradient, &
   & sigma)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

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
   real(wp) :: gam, wij, rij(3), ds_self(3, 3)
   real(wp) :: dg(3), ds(3, 3), dgd(3), dsd(3, 3), dgr(3), dsr(3, 3)
   real(wp), allocatable :: self_strain(:, :, :), gradient_local(:, :), sigma_local(:, :)
   real(wp), allocatable :: dEdcn(:)
   type(ewald_work) :: work

   call prepare_damat_rec(cache%ewald, work, ds_self)

   ! Self-image strain depends only on species; precompute once per unique element
   allocate(self_strain(3, 3, mol%nid))
   do izp = 1, mol%nid
      gam = 1.0_wp / (sqrt(2.0_wp) * self%rad(izp))
      call get_damat_dir(zero, gam, cache%ewald%alpha, cache%ewald%dtrans, dgd, dsd)
      self_strain(:, :, izp) = dsd + ds_self
   end do

   allocate(dEdcn(mol%nat))

   !$omp parallel default(none) &
   !$omp shared(mol, self, cache, work, self_strain, pvec, alpha, beta) &
   !$omp shared(gradient, sigma, dEdcn) &
   !$omp private(iat, jat, izp, jzp, gam, wij, rij, &
   !$omp& dg, ds, dgd, dsd, dgr, dsr) &
   !$omp private(gradient_local, sigma_local)
   allocate(gradient_local(3, mol%nat), source=0.0_wp)
   allocate(sigma_local(3, 3), source=0.0_wp)
   !$omp do schedule(dynamic)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      ! Electronegativity derivative through the coordination number,
      ! each atom is owned by one iteration
      dEdcn(iat) = beta * pvec(iat) * self%kcnchi(izp) &
         & * (0.5_wp * cache%cn(iat) + reg) / (cache%cn(iat) + reg)**1.5_wp
      do jat = 1, iat
         jzp = mol%id(jat)

         if (iat == jat) then
            sigma_local(:, :) = sigma_local + self_strain(:, :, izp) &
               & * alpha * pvec(iat) * cache%vrhs(iat)
         else
            gam = 1.0_wp / sqrt(self%rad(izp)**2 + self%rad(jzp)**2)
            rij = mol%xyz(:, jat) - mol%xyz(:, iat)
            call get_damat_dir(rij, gam, cache%ewald%alpha, cache%ewald%dtrans, &
               & dgd, dsd)
            call get_damat_rec(cache%ewald, work, rij, dgr, dsr)
            wij = alpha * (pvec(iat) * cache%vrhs(jat) + pvec(jat) * cache%vrhs(iat))
            dg = (dgd + dgr) * wij
            ds = (dsd + dsr) * wij
            gradient_local(:, iat) = gradient_local(:, iat) - dg
            gradient_local(:, jat) = gradient_local(:, jat) + dg
            sigma_local(:, :) = sigma_local + ds
         end if
      end do
   end do
   !$omp end do
   !$omp critical (eeq_add_model_gradient_pbc_)
   gradient(:, :) = gradient + gradient_local
   sigma(:, :) = sigma + sigma_local
   !$omp end critical (eeq_add_model_gradient_pbc_)
   deallocate(gradient_local, sigma_local)
   !$omp end parallel

   call self%ncoord%add_coordination_number_derivs(mol, cache%cntrans, dEdcn, &
      & gradient, sigma)

end subroutine add_model_gradient_pbc


!> Add the explicit Hessian at fixed adjoint, charges and lattice
subroutine add_model_hessian(self, mol, error, cache, adj, hessian)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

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

   integer :: iat, izp, nat, ii
   real(wp) :: c, weight
   real(wp), allocatable :: dEdcn(:), dcndr(:, :), work(:, :), trans(:, :)
   real(wp), allocatable :: diagonal(:, :, :)

   ! Coordination number contribution through the electronegativity vector
   nat = mol%nat
   allocate(dEdcn(nat), work(3 * nat, nat))
   dcndr = reshape(cache%dcndr, [3 * nat, nat])
   do iat = 1, nat
      izp = mol%id(iat)
      c = cache%cn(iat)
      dEdcn(iat) = adj(iat) * self%kcnchi(izp) * (0.5_wp * c + reg) &
         & / (c + reg)**1.5_wp
      weight = -adj(iat) * self%kcnchi(izp) * (0.25_wp * c + reg) &
         & / (c + reg)**2.5_wp
      work(:, iat) = weight * dcndr(:, iat)
   end do
   call get_lattice_points(mol%periodic, mol%lattice, self%ncoord%cutoff, trans, &
      & error)
   if (allocated(error)) return

   call self%ncoord%add_coordination_number_hessian(mol, trans, dEdcn, hessian)
   call gemm(work, dcndr, hessian, transb="t", beta=1.0_wp)

   ! Coulomb contribution, diagonal blocks are accumulated separately
   allocate(diagonal(3, 3, nat), source=0.0_wp)
   if (any(mol%periodic)) then
      call add_coulomb_hessian_pbc(self, mol, cache%ewald, cache%vrhs, &
         & adj, hessian, diagonal)
   else
      call add_coulomb_hessian_0d(self, mol, cache%vrhs, adj, hessian, diagonal)
   end if

   !$omp parallel do default(none) schedule(static) &
   !$omp shared(nat, hessian, diagonal) private(ii)
   do iat = 1, nat
      ii = 3 * (iat - 1)
      hessian(ii + 1:ii + 3, ii + 1:ii + 3) = &
         & hessian(ii + 1:ii + 3, ii + 1:ii + 3) + diagonal(:, :, iat)
   end do
   !$omp end parallel do

end subroutine add_model_hessian


!> Coulomb Hessian blocks for a molecular structure
subroutine add_coulomb_hessian_0d(self, mol, qvec, adj, hessian, diagonal)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Partial charge vector
   real(wp), intent(in) :: qvec(:)

   !> Adjoint vector
   real(wp), intent(in) :: adj(:)

   !> Off-diagonal Cartesian Hessian blocks
   real(wp), intent(inout) :: hessian(:, :)

   !> Diagonal Cartesian Hessian blocks
   real(wp), intent(inout) :: diagonal(:, :, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: vec(3), r, gam, val, dr, drr, weight
   real(wp), allocatable :: diagonal_local(:, :, :)

   ! Pairs own their off-diagonal blocks, so only the diagonal is accumulated
   !$omp parallel default(none) shared(self, mol, qvec, adj, hessian, diagonal) &
   !$omp private(iat, jat, izp, jzp, vec, r, gam, val, dr, drr, weight) &
   !$omp private(diagonal_local)
   allocate(diagonal_local(3, 3, mol%nat), source=0.0_wp)
   !$omp do schedule(dynamic)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         vec = mol%xyz(:, iat) - mol%xyz(:, jat)
         r = norm2(vec)
         gam = 1.0_wp / sqrt(self%rad(izp)**2 + self%rad(jzp)**2)
         call coulomb_kernel(r, gam, val, dr, drr)
         weight = -(adj(iat) * qvec(jat) + adj(jat) * qvec(iat))
         call add_pair_hessian(iat, jat, vec, weight * dr, weight * drr, hessian, &
            & diagonal_local)
      end do
   end do
   !$omp end do
   !$omp critical (eeq_add_coulomb_hessian_0d_)
   diagonal(:, :, :) = diagonal + diagonal_local
   !$omp end critical (eeq_add_coulomb_hessian_0d_)
   deallocate(diagonal_local)
   !$omp end parallel

end subroutine add_coulomb_hessian_0d


!> Coulomb Hessian blocks for a 1D, 2D, or 3D periodic structure (Ewald sum)
subroutine add_coulomb_hessian_pbc(self, mol, ewald, qvec, adj, hessian, &
   & diagonal)

   !> Electronegativity equilibration model
   class(eeq_model), intent(in) :: self

   !> Molecular structure data
   type(structure_type), intent(in) :: mol

   !> Periodic Ewald geometry and lattice translations
   type(ewald_data), intent(in) :: ewald

   !> Partial charge vector
   real(wp), intent(in) :: qvec(:)

   !> Adjoint vector
   real(wp), intent(in) :: adj(:)

   !> Off-diagonal Cartesian Hessian blocks
   real(wp), intent(inout) :: hessian(:, :)

   !> Diagonal Cartesian Hessian blocks
   real(wp), intent(inout) :: diagonal(:, :, :)

   integer :: iat, jat, izp, jzp
   real(wp) :: rij(3), dbox(3, 3), rbox(3, 3)
   real(wp) :: gam, weight
   real(wp), allocatable :: diagonal_local(:, :, :)
   type(ewald_work) :: work

   call prepare_hess_rec(ewald, work)

   ! Pairs own their off-diagonal blocks, so only the diagonal is accumulated
   !$omp parallel default(none) &
   !$omp shared(self, mol, ewald, work, qvec, adj, hessian, diagonal) &
   !$omp private(iat, jat, izp, jzp, rij, dbox, rbox, gam, weight) &
   !$omp private(diagonal_local)
   allocate(diagonal_local(3, 3, mol%nat), source=0.0_wp)
   !$omp do schedule(dynamic)
   do iat = 1, mol%nat
      izp = mol%id(iat)
      do jat = 1, iat - 1
         jzp = mol%id(jat)
         gam = 1.0_wp / sqrt(self%rad(izp)**2 + self%rad(jzp)**2)
         weight = -(adj(iat) * qvec(jat) + adj(jat) * qvec(iat))
         rij = mol%xyz(:, jat) - mol%xyz(:, iat)
         call get_hess_dir(rij, gam, ewald%alpha, ewald%dtrans, dbox)
         call get_hess_rec(ewald, work, rij, rbox)
         call add_pair_block(iat, jat, weight * (dbox + rbox), hessian, &
            & diagonal_local)
      end do
   end do
   !$omp end do
   !$omp critical (eeq_add_coulomb_hessian_pbc_)
   diagonal(:, :, :) = diagonal + diagonal_local
   !$omp end critical (eeq_add_coulomb_hessian_pbc_)
   deallocate(diagonal_local)
   !$omp end parallel

end subroutine add_coulomb_hessian_pbc


!> Direct-space Ewald pair Hessian block
pure subroutine get_hess_dir(rij, gam, alp, trans, dbox)

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Effective Gaussian charge width parameter
   real(wp), intent(in) :: gam

   !> Ewald splitting parameter
   real(wp), intent(in) :: alp

   !> Direct-space lattice translation vectors
   real(wp), intent(in) :: trans(:, :)

   !> Direct-space Hessian block
   real(wp), intent(out) :: dbox(3, 3)

   integer :: itr
   real(wp) :: vec(3), r1, val, dr_g, drr_g, dr_a, drr_a

   dbox = 0.0_wp

   do itr = 1, size(trans, 2)
      vec = rij + trans(:, itr)
      r1 = norm2(vec)
      if (r1 < eps) cycle

      call coulomb_kernel(r1, gam, val, dr_g, drr_g)
      call coulomb_kernel(r1, alp, val, dr_a, drr_a)
      dbox = dbox + radial_hessian(vec, dr_g - dr_a, drr_g - drr_a)
   end do

end subroutine get_hess_dir


end module multicharge_model_eeq
