program table
  use, intrinsic :: iso_fortran_env, only: iostat_end
  implicit none

  integer :: rows, i, j, io, status
  real(8) :: values(20), ye, coordinates(4)
  integer, allocatable :: codes(:,:)
  real(8), allocatable :: points(:,:)
  logical, allocatable :: written(:)
  logical :: complete_table
  character(len=1024) :: line
  character(len=80) :: path

  open(50,file='../res/nse.tbl',status='old',action='read')
  read(50,'(a)',iostat=status) line
  if (status /= 0) error stop 'No table-mode results in res/nse.tbl'
  complete_table = index(line, 'summary_status') /= 0
  rows = 0
  do
     read(50,'(a)',iostat=status) line
     if (status == iostat_end) exit
     if (status /= 0) error stop 'Cannot read res/nse.tbl'
     rows = rows+1
  end do

  allocate(points(10,rows),written(rows),codes(3,rows))
  codes = 0
  written = .false.
  rewind(50)
  read(50,*)
  do i = 1, rows
     read(50,'(a)',iostat=status) line
     if (status /= 0) error stop 'Cannot read NSE table record'
     if (complete_table) then
        read(line,*,iostat=status) values,codes(1:2,i),coordinates,codes(3,i)
     else
        read(line,*,iostat=status) values,codes(1:2,i)
     end if
     if (status /= 0) error stop 'Invalid NSE table record'
     if (.not. complete_table .and. codes(1,i) /= 0) then
        written(i) = .true.
        cycle
     end if
     points(:,i) = [ values(1), log10(values(2)), values(3), values(4), values(6), &
          values(8), values(9), values(11), values(13), values(15) ]
  end do
  close(50)

  do i = 1, rows
     if (written(i)) cycle
     ye = points(1,i)
     if (abs(ye-real(nint(1000.d0*ye),8)/1000.d0) < 5.d-11) then
        write(path,'(a,f5.3,a)') './res/table_cut/nse.ye',ye,'.table'
     else
        write(path,'(a,es16.9e3,a)') './res/table_cut/nse.ye',ye,'.table'
     end if
     open(newunit=io,file=trim(path),status='replace',action='write')
     write(io,'(a,1x,es17.9e3)') '# Ye',ye
     do j = i, rows
        if (written(j)) cycle
        if (points(1,j) /= ye) cycle
        if (complete_table) then
           write(io,'(9(1x,es17.9e3),3(1x,i0))') points(2:,j),codes(:,j)
        else
           write(io,'(9(1x,es17.9e3))') points(2:,j)
        end if
        written(j) = .true.
     end do
     close(io)
  end do
end program table
