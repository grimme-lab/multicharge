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

module multicharge_output
   use mctc_env, only : wp
   use mctc_io, only : structure_type
   use mctc_io_constants, only : pi
   use mctc_io_convert, only : autoaa
   use multicharge_model, only : mchrg_model_type, eeq_model, eeqbc_model
   use multicharge_version, only : get_multicharge_version
   implicit none
   private

   public :: write_ascii_model, write_ascii_properties, write_ascii_results, json_results

contains

subroutine write_ascii_model(unit, mol, model)

   !> Formatted unit
   integer, intent(in) :: unit

   !> Molecular structure data
   class(structure_type), intent(in) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   integer :: isp
   real(wp), parameter :: sqrt2pi = sqrt(2.0_wp/pi)

   select type (model)
   type is (eeq_model)
      write(unit, '(a, ":")') "EEQ charge model parameters"
   type is (eeqbc_model)
      write(unit, '(a, ":")') "EEQBC charge model parameters"
   class default
      write(unit, '(a, ":")') "Charge model parameters"
   end select
   write(unit, '(54("-"))')
   write(unit, "(a4,5x,*(1x,a10))") "Z", "chi/Eh", "kcn_chi/Eh", "eta/Eh", "rad/AA"
   write(unit, '(54("-"))')
   do isp = 1, mol%nid
      write(unit, "(i4, 1x, a4, *(1x,f10.4))") &
         & mol%num(isp), mol%sym(isp), model%chi(isp), model%kcnchi(isp), &
         & model%eta(isp) + sqrt2pi/model%rad(isp), model%rad(isp) * autoaa
   end do
   write(unit, '(54("-"),/)')

end subroutine write_ascii_model

subroutine write_ascii_properties(unit, mol, model, cn, qvec)

   !> Unit for output
   integer, intent(in) :: unit

   !> Molecular structure data
   class(structure_type), intent(in) :: mol

   !> Electronegativity equilibration model
   class(mchrg_model_type), intent(in) :: model

   !> Coordination numbers
   real(wp), intent(in) :: cn(:)

   !> Atomic partial charges
   real(wp), intent(in) :: qvec(:)

   integer :: iat, isp

   write(unit, '(a,":")') "Electrostatic properties (in atomic units)"
   write(unit, '(50("-"))')
   write(unit, "(a6,1x,a4,5x,*(1x,a10))") "#", "Z", "CN", "q", "chi"
   write(unit, '(50("-"))')
   do iat = 1, mol%nat
      isp = mol%id(iat)
      write(unit, "(i6,1x,i4,1x,a4,*(1x,f10.4))") &
         & iat, mol%num(isp), mol%sym(isp), cn(iat), qvec(iat), &
         & model%chi(isp) - model%kcnchi(isp) * sqrt(cn(iat))
   end do
   write(unit, '(50("-"))')
   write(unit, "(a7,22x,f10.4)") &
      & "Σ", sum(qvec)
   write(unit, '(50("-"),/)')

end subroutine write_ascii_properties

subroutine write_ascii_results(unit, mol, energy, gradient, sigma, dqdr, dqdL)

   !> Unit for output
   integer, intent(in) :: unit

   !> Molecular structure data
   class(structure_type), intent(in) :: mol

   real(wp), intent(in) :: energy(:)
   real(wp), intent(in), optional :: gradient(:, :)
   real(wp), intent(in), optional :: sigma(:, :)

   !> Derivative of the partial charges w.r.t. the Cartesian coordinates
   real(wp), intent(in), optional :: dqdr(:, :, :)

   !> Derivative of the partial charges w.r.t. strain deformations
   real(wp), intent(in), optional :: dqdL(:, :, :)

   integer :: iat, jat, isp, jsp
   logical :: grad, qgrad
   character(len=1), parameter :: comp(3) = ["x", "y", "z"]

   grad = present(gradient) .and. present(sigma)
   qgrad = present(dqdr) .and. present(dqdL)

   write(unit, '(a,":", t25, es20.13, 1x, a)') &
      & "Electrostatic energy", sum(energy), "Eh"
   write(unit, "(a)")
   if (grad) then
      write(unit, '(a,":", t25, es20.13, 1x, a)') &
         & "Gradient norm", norm2(gradient), "Eh/a0"
      write(unit, '(50("-"))')
      write(unit, "(a6,1x,a4,5x,*(1x,a10))") "#", "Z", "dE/dx", "dE/dy", "dE/dz"
      write(unit, '(50("-"))')
      do iat = 1, mol%nat
         isp = mol%id(iat)
         write(unit, "(i6,1x,i4,1x,a4,*(es11.3))") &
            & iat, mol%num(isp), mol%sym(isp), gradient(:, iat)
      end do
      write(unit, '(50("-"))')
      write(unit, "(a)")

      write(unit, '(a,":")') &
         & "Virial"
      write(unit, '(50("-"))')
      write(unit, "(a15,1x,*(1x,a10))") "component", "x", "y", "z"
      write(unit, '(50("-"))')
      do iat = 1, 3
         write(unit, "(2x,4x,1x,a4,1x,4x,*(es11.3))") &
            & comp(iat), sigma(:, iat)
      end do
      write(unit, '(50("-"))')
      write(unit, "(a)")
   end if

   if (qgrad) then
      write(unit, '(a,":", t25, es20.13, 1x, a)') &
         & "Charge gradient norm", norm2(dqdr), "a.u./a0"
      write(unit, '(68("-"))')
      write(unit, "(a6,1x,a4,3x,a6,1x,a4,3x,*(1x,a12))") &
         & "#", "Z", "#", "A", "dQ(Z)/dx(A)", "dQ(Z)/dy(A)", "dQ(Z)/dz(A)"
      write(unit, '(68("-"))')
      do iat = 1, mol%nat
         isp = mol%id(iat)
         do jat = 1, mol%nat
            jsp = mol%id(jat)
            write(unit, "(i6,1x,i3,1x,a2,1x,i6,1x,i3,1x,a2,*(2x ,es11.3))") &
               & iat, mol%num(isp), mol%sym(isp), jat, mol%num(jsp), mol%sym(jsp), &
               & dqdr(:, jat, iat)
         end do
      end do
      write(unit, '(68("-"))')
      write(unit, "(a)")

      write(unit, '(a,":")') &
         & "Charge virial"
      write(unit, '(58("-"))')
      write(unit, "(a6,1x,a4,3x,a9,1x,*(1x, a10))") &
         & "#", "Z", "component", "x", "y", "z"
      write(unit, '(58("-"))')
      do iat = 1, mol%nat
         isp = mol%id(iat)
         do jat = 1, 3
            write(unit, "(i6,1x,i3,1x,a2, 2x, a4, 5x,*(es11.3))") &
               & iat, mol%num(isp), mol%sym(isp), comp(jat), dqdL(:, jat, iat)
         end do
      end do
      write(unit, '(58("-"))')
      write(unit, "(a)")
   end if

end subroutine write_ascii_results

subroutine json_results(unit, indentation, energy, gradient, dqdr, dqdL, &
      & charges, cn)
   integer, intent(in) :: unit
   character(len=*), intent(in), optional :: indentation
   real(wp), intent(in), optional :: energy
   real(wp), intent(in), optional :: gradient(:, :)
   !> Derivative of the partial charges w.r.t. the Cartesian coordinates
   real(wp), intent(in), optional :: dqdr(:, :, :)
   !> Derivative of the partial charges w.r.t. strain deformations
   real(wp), intent(in), optional :: dqdL(:, :, :)
   real(wp), intent(in), optional :: charges(:)
   real(wp), intent(in), optional :: cn(:)
   character(len=:), allocatable :: indent, version_string
   character(len=*), parameter :: jsonkey = "('""',a,'"":',1x)"
   real(wp), allocatable :: array(:)

   call get_multicharge_version(string=version_string)

   if (present(indentation)) then
      indent = indentation
   else
      indent = ""
   end if

   write(unit, '("{")', advance="no")
   if (allocated(indent)) write(unit, "(/,a)", advance="no") repeat(indent, 1)
   write(unit, jsonkey, advance="no") "version"
   write(unit, "(1x,a)", advance="no") '"'//version_string//'"'
   if (present(energy)) then
      write(unit, '(",")', advance="no")
      if (allocated(indent)) write(unit, "(/,a)", advance="no") repeat(indent, 1)
      write(unit, jsonkey, advance="no") "energy"
      write(unit, "(1x,es25.16)", advance="no") energy
   end if
   if (present(gradient)) then
      write(unit, '(",")', advance="no")
      if (allocated(indent)) write(unit, "(/,a)", advance="no") repeat(indent, 1)
      write(unit, jsonkey, advance="no") "gradient"
      array = reshape(gradient, [size(gradient)])
      call write_json_array(unit, array, indent)
   end if
   if (present(dqdr)) then
      write(unit, '(",")', advance="no")
      if (allocated(indent)) write(unit, "(/,a)", advance="no") repeat(indent, 1)
      write(unit, jsonkey, advance="no") "dq/dr"
      array = reshape(dqdr, [size(dqdr)])
      call write_json_array(unit, array, indent)
   end if
   if (present(dqdL)) then
      write(unit, '(",")', advance="no")
      if (allocated(indent)) write(unit, "(/,a)", advance="no") repeat(indent, 1)
      write(unit, jsonkey, advance="no") "dq/dL"
      array = reshape(dqdL, [size(dqdL)])
      call write_json_array(unit, array, indent)
   end if
   if (present(charges)) then
      write(unit, '(",")', advance="no")
      if (allocated(indent)) write(unit, "(/,a)", advance="no") repeat(indent, 1)
      write(unit, jsonkey, advance="no") "charges"
      array = reshape(charges, [size(charges)])
      call write_json_array(unit, array, indent)
   end if
   if (present(cn)) then
      write(unit, '(",")', advance="no")
      if (allocated(indent)) write(unit, "(/,a)", advance="no") repeat(indent, 1)
      write(unit, jsonkey, advance="no") "coordination numbers"
      array = reshape(cn, [size(cn)])
      call write_json_array(unit, array, indent)
   end if
   if (allocated(indent)) write(unit, "(/)", advance="no")
   write(unit, '("}")')

end subroutine json_results


subroutine write_json_array(unit, array, indent)
   integer, intent(in) :: unit
   real(wp), intent(in) :: array(:)
   character(len=:), allocatable, intent(in) :: indent
   integer :: i
   write(unit, '("[")', advance="no")
   do i = 1, size(array)
      if (allocated(indent)) write(unit, "(/,a)", advance="no") repeat(indent, 2)
      write(unit, "(es23.16)", advance="no") array(i)
      if (i /= size(array)) write(unit, '(",")', advance="no")
   end do
   if (allocated(indent)) write(unit, "(/,a)", advance="no") repeat(indent, 1)
   write(unit, '("]")', advance="no")
end subroutine write_json_array


end module multicharge_output
