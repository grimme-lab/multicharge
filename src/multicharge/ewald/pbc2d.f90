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

!> @file multicharge/ewald/pbc2d.f90
!> Reciprocal-space and G=0 sheet kernels for 2D periodic Ewald summation

!> Reciprocal-space and zero-mode potentials, derivatives, and Hessians for 2D Ewald
module multicharge_ewald_pbc2d
   use mctc_env, only : wp
   use mctc_io_constants, only : pi
   use mctc_io_math, only : outerprod
   use multicharge_ewald_special, only : erfc_exp_2d
   implicit none
   private

   public :: get_amat_rec_2d, get_damat_rec_2d, get_hess_rec_2d
   public :: get_rec_term_2d

   real(wp), parameter :: sqrtpi = sqrt(pi)
   real(wp), parameter :: unity(3, 3) = reshape([ &
      & 1.0_wp, 0.0_wp, 0.0_wp, &
      & 0.0_wp, 1.0_wp, 0.0_wp, &
      & 0.0_wp, 0.0_wp, 1.0_wp], [3, 3])


contains


!> Reciprocal-space and G=0 sheet contribution for 2D Ewald.
!> In full G /= 0 space each vector contributes (pi / (area * G)) * cos(G.r) * (ep + em);
!> this routine sums over open half-space vectors (multiplying the G /= 0 sum by 2,
!> giving prefactor 2*pi/area) and adds the G = 0 sheet term.
pure subroutine get_amat_rec_2d(rij, alpha, area, n_hat, trans, amat)

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Ewald splitting parameter
   real(wp), intent(in) :: alpha

   !> Periodic surface area
   real(wp), intent(in) :: area

   !> Unit normal vector to the periodic plane
   real(wp), intent(in) :: n_hat(3)

   !> Half-space reciprocal lattice vectors
   real(wp), intent(in) :: trans(:, :)

   !> Reciprocal-space Coulomb matrix element contribution
   real(wp), intent(out) :: amat

   integer :: itr
   logical :: in_plane
   real(wp) :: z, pi_area, g_vec(3), g2, g_norm, gv, ep, em

   z = dot_product(rij, n_hat)
   in_plane = abs(z) < tiny(1.0_wp)
   pi_area = pi / area
   amat = 0.0_wp
   do itr = 1, size(trans, 2)
      g_vec = trans(:, itr)
      g2 = dot_product(g_vec, g_vec)
      g_norm = sqrt(g2)
      gv = dot_product(rij, g_vec)
      if (in_plane) then
         ep = erfc_exp_2d(g_norm, 0.0_wp, alpha)
         em = ep
      else
         ep = erfc_exp_2d(g_norm, +z, alpha)
         em = erfc_exp_2d(g_norm, -z, alpha)
      end if
      amat = amat + (cos(gv) * (ep + em)) / g_norm
   end do
   ! Factor 2*pi_area = 2*(pi/area) accounts for +G/-G pairs in the half-space list
   amat = 2.0_wp * pi_area * (amat &
      & - z * erf(alpha * z) - exp(-(alpha * z)**2) / (alpha * sqrtpi))

end subroutine get_amat_rec_2d


!> Reciprocal-space and G=0 sheet derivatives for 2D Ewald.
!> Expects open half-space reciprocal vectors (factor of 2 per +G/-G pair).
pure subroutine get_damat_rec_2d(rij, alpha, area, n_hat, trans, dg, ds)

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Ewald splitting parameter
   real(wp), intent(in) :: alpha

   !> Periodic surface area
   real(wp), intent(in) :: area

   !> Unit normal vector to the periodic plane
   real(wp), intent(in) :: n_hat(3)

   !> Half-space reciprocal lattice vectors
   real(wp), intent(in) :: trans(:, :)

   !> Position derivative contribution
   real(wp), intent(out) :: dg(3)

   !> Strain derivative contribution
   real(wp), intent(out) :: ds(3, 3)

   integer :: itr
   logical :: in_plane
   real(wp) :: z, pi_area, twopi_area, inv_alp2, z2_alp2, fac_dg, r_perp(3)
   real(wp) :: g_vec(3), g2, g_norm, inv_g, gv, cos_gv, sin_gv
   real(wp) :: ep, em, f_gz, df_dg, df_dz, phi_0, dphi0_dz
   real(wp) :: s_par, s_dz, v_g(3)
   real(wp) :: i_par(3, 3), nn(3, 3), outer_rg(3, 3)

   z = dot_product(rij, n_hat)
   in_plane = abs(z) < tiny(1.0_wp)
   pi_area = pi / area
   twopi_area = 2.0_wp * pi_area
   inv_alp2 = 1.0_wp / alpha**2
   z2_alp2 = (alpha * z)**2
   fac_dg = 2.0_wp / (alpha * sqrtpi)
   r_perp = z * n_hat

   ds(:, :) = 0.0_wp
   s_par = 0.0_wp
   s_dz = 0.0_wp
   v_g(:) = 0.0_wp

   do itr = 1, size(trans, 2)
      g_vec = trans(:, itr)
      g2 = dot_product(g_vec, g_vec)
      g_norm = sqrt(g2)
      inv_g = 1.0_wp / g_norm
      gv = dot_product(rij, g_vec)
      cos_gv = cos(gv)
      sin_gv = sin(gv)
      if (in_plane) then
         ep = erfc_exp_2d(g_norm, 0.0_wp, alpha)
         em = ep
      else
         ep = erfc_exp_2d(g_norm, +z, alpha)
         em = erfc_exp_2d(g_norm, -z, alpha)
      end if
      f_gz = ep + em
      df_dg = z * (ep - em) &
         & - fac_dg * exp(-0.25_wp * g2 * inv_alp2 - z2_alp2)
      df_dz = g_norm * (ep - em)

      v_g(:) = v_g + (inv_g * sin_gv * f_gz) * g_vec
      s_par = s_par + inv_g * cos_gv * f_gz
      s_dz = s_dz + inv_g * cos_gv * df_dz
      ds(:, :) = ds + (inv_g * inv_g * cos_gv * (f_gz * inv_g - df_dg)) &
         & * outerprod(g_vec, g_vec)
   end do

   phi_0 = -twopi_area &
      & * (z * erf(alpha * z) + 0.5_wp * fac_dg * exp(-z2_alp2))
   dphi0_dz = -twopi_area * erf(alpha * z)
   nn = outerprod(n_hat, n_hat)
   i_par = unity - nn
   outer_rg = outerprod(r_perp, v_g) + outerprod(v_g, r_perp)
   dg(:) = twopi_area * (-v_g + s_dz * n_hat) + dphi0_dz * n_hat
   ds(:, :) = twopi_area * (ds - s_par * i_par + (z * s_dz) * nn - outer_rg) &
      & - phi_0 * i_par + (dphi0_dz * z) * nn

end subroutine get_damat_rec_2d


!> Reciprocal-space and G=0 sheet pair Hessian block for 2D Ewald.
!> Expects open half-space reciprocal vectors (factor of 2 per +G/-G pair).
pure subroutine get_hess_rec_2d(rij, alpha, area, n_hat, trans, rbox)

   !> Interatomic displacement vector
   real(wp), intent(in) :: rij(3)

   !> Ewald splitting parameter
   real(wp), intent(in) :: alpha

   !> Periodic surface area
   real(wp), intent(in) :: area

   !> Unit normal vector to the periodic plane
   real(wp), intent(in) :: n_hat(3)

   !> Half-space reciprocal lattice vectors
   real(wp), intent(in) :: trans(:, :)

   !> Reciprocal-space Hessian block
   real(wp), intent(out) :: rbox(3, 3)

   integer :: itr
   logical :: in_plane
   real(wp) :: z, pi_area, inv_alp2, z2_alp2, g_vec(3), g2, g_norm, inv_g, gv
   real(wp) :: cos_gv, sin_gv, ep, em, fp, fm, gauss, gauss_z
   real(wp) :: s_nn, v_ng(3)
   real(wp) :: nn_mat(3, 3), ng_sym(3, 3)

   rbox = 0.0_wp
   z = dot_product(rij, n_hat)
   in_plane = abs(z) < tiny(1.0_wp)
   pi_area = pi / area
   inv_alp2 = 1.0_wp / (alpha * alpha)
   z2_alp2 = (alpha * z)**2

   s_nn = 0.0_wp
   v_ng(:) = 0.0_wp

   do itr = 1, size(trans, 2)
      g_vec = trans(:, itr)
      g2 = dot_product(g_vec, g_vec)
      g_norm = sqrt(g2)
      inv_g = 1.0_wp / g_norm
      gv = dot_product(g_vec, rij)
      cos_gv = cos(gv)
      sin_gv = sin(gv)
      if (in_plane) then
         ep = erfc_exp_2d(g_norm, 0.0_wp, alpha)
         em = ep
      else
         ep = erfc_exp_2d(g_norm, +z, alpha)
         em = erfc_exp_2d(g_norm, -z, alpha)
      end if
      fp = ep + em
      fm = ep - em
      gauss = exp(-0.25_wp * g2 * inv_alp2 - z2_alp2)
      rbox = rbox - (inv_g * cos_gv * fp) * outerprod(g_vec, g_vec)
      v_ng(:) = v_ng + (sin_gv * fm) * g_vec
      s_nn = s_nn + cos_gv * (g_norm * fp - (4.0_wp / sqrtpi) * alpha * gauss)
   end do

   gauss_z = exp(-z2_alp2)
   nn_mat = outerprod(n_hat, n_hat)
   ng_sym = outerprod(v_ng, n_hat) + outerprod(n_hat, v_ng)
   rbox = (2.0_wp * pi_area) * (rbox - ng_sym + s_nn * nn_mat) &
      & - (4.0_wp * sqrtpi * alpha / area) * gauss_z * nn_mat

end subroutine get_hess_rec_2d


!> Covolume-scaled maximum full-space 2D reciprocal Ewald term at norm gg.
!> Evaluated in plane (z = 0), where ep + em = 2*erfc(G / (2*alpha)) achieves its
!> maximum for a single reciprocal vector in the full G /= 0 sum; the caller
!> multiplies the target tolerance by the lattice covolume (and by 0.5 for half-space sums).
pure function get_rec_term_2d(gg, alpha) result(rval)

   !> Reciprocal-space vector norm
   real(wp), intent(in) :: gg

   !> Ewald splitting parameter
   real(wp), intent(in) :: alpha

   !> Covolume-scaled full-space single-vector reciprocal potential bound
   real(wp) :: rval

   rval = 2.0_wp * pi * erfc(0.5_wp * gg / alpha) / gg

end function get_rec_term_2d


end module multicharge_ewald_pbc2d
