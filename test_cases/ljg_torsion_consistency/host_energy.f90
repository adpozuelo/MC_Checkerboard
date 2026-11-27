program host_energy
  use rundata, only: input_filename
  use tools, only: Get_Inverse_matrix, Convert_Box_Units, Initialize_variables, System_energy
  implicit none
  logical :: overlap

  call get_command_argument(1, input_filename)
  if (len_trim(input_filename) == 0) error stop 'Pass the input namelist path'
  call Read_Input_Data
  call Read_init_conf
  call Get_Inverse_matrix
  call Convert_Box_Units
  call Initialize_variables
  call System_energy(overlap)
  if (overlap) error stop 'Overlap in torsion fixture'
end program host_energy
