program host_checks
   use configuration
   use potential, only: table_mc, table_rmin, bool_tor
   use rundata, only: input_filename, seed, temp0, beta, pot_int, vmmc, vmmc_nmoves, istep_fin
   use properties, only: en_tot
   use tools, only: Get_Inverse_matrix, Convert_Box_Units, Get_edges_angles, System_energy
   use mod_vmmc, only: vmmc_batch, vmmc_report, vmmc_rotate
   implicit none

   character(16) :: mode
   integer :: nseed, i, step, accepted_batches
   integer, allocatable :: put(:)
   real(dkind) :: accumulated, max_drift
   logical :: overlap, changed

   call get_command_argument(1, mode)
   call get_command_argument(2, input_filename)
   call Read_input_data
   call Random_seed(size=nseed)
   allocate(put(nseed))
   do i = 1, nseed
      put(i) = int(mod(seed*7919_8+104729_8*i, 2147483629_8))
   end do
   call Random_seed(put=put)
   if (table_mc) call load_table_potentials
   call Read_init_conf
   call Get_Inverse_matrix
   call Convert_Box_Units
   call Get_edges_angles
   beta = 1.0_wp/temp0
   call System_energy(overlap)
   if (overlap) error stop 'Unexpected initial overlap'
   write(*,'(A,ES24.15)') 'HOST_ENERGY ', en_tot
   if (mode == 'energy') stop
   if (.not. vmmc) error stop 'VMMC is disabled'

   if (mode == 'rotation') then
      call check_rotation()
      stop
   end if
   if (mode /= 'batch') error stop 'Use energy, rotation or batch'

   accepted_batches = 0
   max_drift = 0.0_dkind
   do step = 1, istep_fin
      if (step == istep_fin/2) then
         ! Change a box edge as in an accepted NpT volume move.
         h(8) = 1.04_wp*h(8)
         call Get_edges_angles
         call System_energy(overlap)
         if (overlap) error stop 'Overlap after expanding box'
      end if
      call vmmc_batch(changed)
      if (changed) accepted_batches = accepted_batches+1
      accumulated = en_tot
      call System_energy(overlap)
      if (overlap) error stop 'VMMC accepted an overlap'
      max_drift = max(max_drift, abs(en_tot-accumulated))
      if (abs(en_tot-accumulated) > 256*epsilon(en_tot)*max(1.0_dkind,abs(en_tot),0.05_dkind*natoms)) &
         error stop 'Incremental VMMC energy differs from full host energy'
      en_tot = accumulated
   end do
   if (accepted_batches == 0) error stop 'No VMMC moves accepted'
   call vmmc_report(istep_fin, histogram=.true.)
   call Write_final_conf
   call Write_Input_File(istep_fin)
   write(*,'(A,ES12.4)') 'MAX_HOST_DRIFT ', max_drift

contains

   subroutine check_rotation()
      integer :: trial
      real(wp) :: first(3), second(3), rotated_pos(3), qa(4), qb(4), qa_new(4), qb_new(4), qa_wrong(4), qb_wrong(4)
      real(wp) :: old, moved, wrong, max_error, wrong_error, no_torsion, torsion_effect, min_radius
      real(dkind) :: delta(3), rotated(3), dummy(3), axis(3), angle, rotation_q(4), inverse_q(4)
      logical :: ov

      max_error = 0.0_wp
      wrong_error = 0.0_wp
      torsion_effect = 0.0_wp
      first = [0.99_wp, 0.01_wp, 0.98_wp]
      do trial = 1, vmmc_nmoves
         call random_number(angle)
         delta = (1.02_dkind+0.22_dkind*angle)*direction()
         second = modulo(first+real(delta/Box,wp),1.0_wp)
         qa = random_quaternion()
         qb = random_quaternion()
         call pair(first,second,qa,qb,old,ov)
         if (ov) error stop 'Unexpected overlap in rotation fixture'
         if (pot_int == 1) then
            if (bool_tor /= 1) error stop 'LJG rotation fixture requires torsion'
            bool_tor = 0
            call pair(first,second,qa,qb,no_torsion,ov)
            bool_tor = 1
            torsion_effect = max(torsion_effect,abs(old-no_torsion))
         end if

         call random_number(angle)
         angle = (2*angle-1)*acos(-1.0_dkind)
         axis = direction()
         rotation_q = [cos(0.5_dkind*angle), sin(0.5_dkind*angle)*axis]
         qa_new = qa
         qb_new = qb
         dummy = 0
         rotated = delta
         call vmmc_rotate(rotation_q,dummy,qa_new,pot_int >= 1)
         call vmmc_rotate(rotation_q,rotated,qb_new,pot_int >= 1)
         rotated_pos = modulo(first+real(rotated/Box,wp),1.0_wp)
         call pair(first,rotated_pos,qa_new,qb_new,moved,ov)
         if (ov) error stop 'Rigid rotation caused overlap'
         max_error = max(max_error,abs(old-moved))
         if (abs(old-moved) > 192*epsilon(old)*max(1.0_wp,abs(old))) error stop 'Rigid pair energy changed'

         if (pot_int >= 1) then
            ! Negative control: apply the conjugate only to orientations.
            inverse_q = rotation_q*[1.0_dkind,-1.0_dkind,-1.0_dkind,-1.0_dkind]
            qa_wrong = qa
            qb_wrong = qb
            call vmmc_rotate(inverse_q,dummy,qa_wrong,.true.)
            call vmmc_rotate(inverse_q,dummy,qb_wrong,.true.)
            call pair(first,rotated_pos,qa_wrong,qb_wrong,wrong,ov)
            wrong_error = max(wrong_error,abs(old-wrong))
         end if
      end do
      if (pot_int >= 1 .and. wrong_error < 0.01_wp) error stop 'Rotation test lacks orientation sensitivity'
      if (pot_int == 1 .and. torsion_effect < 0.01_wp) error stop 'LJG rotation test lacks torsion sensitivity'
      if (table_mc) then
         min_radius = table_rmin(0,0)
         second = modulo(first+[0.9_wp*min_radius/Box(0),0.0_wp,0.0_wp],1.0_wp)
         call pair(first,second,qa,qb,old,ov)
         if (.not. ov .or. old /= 9.e33_wp) error stop 'Incorrect table minimum overlap rule'
      end if
      write(*,'(A,3(1X,ES12.4))') 'ROTATION_ERRORS correct conjugate torsion_effect', max_error, wrong_error, torsion_effect
   end subroutine check_rotation

   subroutine pair(a,b,qa,qb,e,ov)
      real(wp), intent(in) :: a(3), b(3), qa(4), qb(4)
      real(wp), intent(out) :: e
      logical, intent(out) :: ov

      if (pot_int < 1) then
         call host_isotropic_pair(0,0,a,b,e,ov)
      else
         call host_patch_pair(0,0,a,b,qa,qb,e,ov)
      end if
   end subroutine pair

   function direction() result(axis)
      real(dkind) :: axis(3), draws(2), z, phi

      call random_number(draws)
      z = 2*draws(1)-1
      phi = 2*acos(-1.0_dkind)*draws(2)
      axis = [sqrt(1-z*z)*cos(phi), sqrt(1-z*z)*sin(phi), z]
   end function direction

   function random_quaternion() result(quat)
      real(wp) :: quat(4)
      real(dkind) :: u(3), a, b

      call random_number(u)
      a = 2*acos(-1.0_dkind)*u(2)
      b = 2*acos(-1.0_dkind)*u(3)
      quat = real([sqrt(u(1))*cos(b), sqrt(1-u(1))*sin(a), sqrt(1-u(1))*cos(a), sqrt(u(1))*sin(b)],wp)
   end function random_quaternion
end program host_checks
