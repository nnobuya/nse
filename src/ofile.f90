subroutine ofile(output_dir)
  use mod_set, only: set_init, n_in, neu, nuclear_data, weak_data
  implicit none

  character(len=*), intent(out) :: output_dir
  character(len=:), allocatable :: input_dir, data_path
  logical :: local_input

  inquire(file='in/nse.in', exist=local_input)
  if (local_input) then
     input_dir = 'in/'
     output_dir = 'res/'
  else
     input_dir = '../in/'
     output_dir = '../res/'
  end if

  open(15,file=input_dir//'nse.in',status='old',action='read')
  call set_init(15)
  data_path = trim(nuclear_data)
  if (data_path(1:1) /= '/') data_path = input_dir//data_path
  open(40,file=data_path,status='old',action='read')
  if (nuclear_data /= 'dat/part.ame.fz4421') then
     write(*,'(2a)') 'Nuclear data: ', data_path
     if (n_in /= 2 .and. weak_data == '') write(*,'(a)') 'Weak rates: existing tables only; custom nuclides may be uncovered'
  end if
  if (n_in /= 2 .and. weak_data /= '') then
     if (weak_data(1:1) /= '/') weak_data = input_dir//trim(weak_data)
     open(44,file=trim(weak_data),status='old',action='read')
     write(*,'(2a)') 'Weak rates: ', trim(weak_data)
  else if (n_in /= 2) then
     ! The larger ANA tables lack verified nucleus-specific rates and parent IDs.
     open(42,file=input_dir//'ntwk/ecap.z219',status='old',action='read')
     open(43,file=input_dir//'ntwk/pcap.z219',status='old',action='read')
  end if

  if (n_in == 0) then
     open(51,file=input_dir//'hydro.in',status='old',action='read')
  else
     open(51,file=input_dir//'table.in',status='old',action='read')
  end if
  if (neu == 1) open(52,file=input_dir//'pns.neu.dat',status='old',action='read')

end subroutine ofile

subroutine open_outputs(output_dir)
  implicit none
  character(len=*), intent(in) :: output_dir

  open(60,file=trim(output_dir)//'nse.log',status='replace',action='write')
  open(61,file=trim(output_dir)//'hydro.out',status='replace',action='write')
  open(64,file=trim(output_dir)//'x_end.dat',status='replace',action='write')
  open(65,file=trim(output_dir)//'nse.tbl',status='replace',action='write')
  open(66,file=trim(output_dir)//'nse.dat',status='replace',action='write',form='unformatted')
  open(70,file=trim(output_dir)//'converge.log',status='replace',action='write')
  open(71,file=trim(output_dir)//'no_converge.log',status='replace',action='write')
end subroutine open_outputs
