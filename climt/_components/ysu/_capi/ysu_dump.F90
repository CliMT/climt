module ysu_dump
  use machine, only : kind_phys
  implicit none
  integer, save :: munit = 0
  character(len=512), save :: outdir
contains
  subroutine dump_open(dir, scen)
    character(len=*), intent(in) :: dir, scen
    outdir = trim(dir)//'/'//trim(scen)
    call execute_command_line('mkdir -p '//trim(outdir))
    open(newunit=munit, file=trim(outdir)//'/manifest.txt', status='replace', action='write')
  end subroutine
  subroutine dump_close()
    if (munit /= 0) close(munit)
    munit = 0
  end subroutine
  subroutine dump_r2(name, a, n1, n2)
    character(len=*), intent(in) :: name
    integer, intent(in) :: n1, n2
    real(kind=kind_phys), intent(in) :: a(n1, n2)
    integer :: u
    write(munit,'(a," f8 2 ",i0," ",i0)') trim(name), n1, n2
    open(newunit=u, file=trim(outdir)//'/'//trim(name)//'.bin', &
         access='stream', form='unformatted', status='replace')
    write(u) a
    close(u)
  end subroutine
  subroutine dump_r3(name, a, n1, n2, n3)
    character(len=*), intent(in) :: name
    integer, intent(in) :: n1, n2, n3
    real(kind=kind_phys), intent(in) :: a(n1, n2, n3)
    integer :: u
    write(munit,'(a," f8 3 ",i0," ",i0," ",i0)') trim(name), n1, n2, n3
    open(newunit=u, file=trim(outdir)//'/'//trim(name)//'.bin', &
         access='stream', form='unformatted', status='replace')
    write(u) a
    close(u)
  end subroutine
  subroutine dump_r1(name, a, n)
    character(len=*), intent(in) :: name
    integer, intent(in) :: n
    real(kind=kind_phys), intent(in) :: a(n)
    integer :: u
    write(munit,'(a," f8 1 ",i0)') trim(name), n
    open(newunit=u, file=trim(outdir)//'/'//trim(name)//'.bin', &
         access='stream', form='unformatted', status='replace')
    write(u) a
    close(u)
  end subroutine
  subroutine dump_i1(name, a, n)
    character(len=*), intent(in) :: name
    integer, intent(in) :: n
    integer, intent(in) :: a(n)
    integer :: u
    write(munit,'(a," i4 1 ",i0)') trim(name), n
    open(newunit=u, file=trim(outdir)//'/'//trim(name)//'.bin', &
         access='stream', form='unformatted', status='replace')
    write(u) a
    close(u)
  end subroutine
  subroutine dump_l1(name, a, n)
    character(len=*), intent(in) :: name
    integer, intent(in) :: n
    logical, intent(in) :: a(n)
    integer :: u, i
    integer :: tmp(n)
    do i = 1, n
      tmp(i) = 0
      if (a(i)) tmp(i) = 1
    end do
    write(munit,'(a," i4 1 ",i0)') trim(name), n
    open(newunit=u, file=trim(outdir)//'/'//trim(name)//'.bin', &
         access='stream', form='unformatted', status='replace')
    write(u) tmp
    close(u)
  end subroutine
end module ysu_dump
