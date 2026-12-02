      subroutine plant_parm_read
      
      use input_file_module
      use maximum_data_module
      use plant_data_module
      
      implicit none 

      integer :: ic                   !none       |counter
      character (len=80) :: titldum   !           |title of file
      character (len=80) :: header    !           |header of file
      integer :: eof                  !           |end of file
      integer :: imax                 !none       |determine max number for array (imax) and total number in file
      integer :: mpl                  !           | 
      logical :: i_exist              !none       |check to determine if file exists
      character (len=4000) :: line    !           |one record of plants.plt
      integer :: ios                  !           |read status of the record
      
      interface
        subroutine plant_parm_fix_int (line)
          character (len=*), intent (inout) :: line
        end subroutine plant_parm_fix_int
      end interface
      
      
      eof = 0
      imax = 0
      mpl = 0

      inquire (file=in_parmdb%plants_plt, exist=i_exist)
      if (.not. i_exist .or. in_parmdb%plants_plt == " null") then
        allocate (pldb(0:0))
        allocate (plcp(0:0))
      else
      do
        open (104,file=in_parmdb%plants_plt)
        read (104,*,iostat=eof) titldum
        if (eof < 0) exit
        read (104,*,iostat=eof) header
        if (eof < 0) exit
          do while (eof == 0)
            read (104,*,iostat=eof) titldum
            if (eof < 0) exit
            imax = imax + 1
          end do
        allocate (pldb(0:imax))
        allocate (plcp(0:imax))
        
        rewind (104)
        read (104,*,iostat=eof) titldum
        if (eof < 0) exit
        read (104,*,iostat=eof) header
        if (eof < 0) exit
        
        do ic = 1, imax
          !! read the record as text: days_mat and mat_yrs are integers in plant_db, but the
          !! SWAT+ Editor writes them as reals (e.g. 110.00000). A list-directed integer read of
          !! "110.00000" fails, the record is abandoned after nfix_co and every following
          !! parameter of every plant silently kept its default value.
          read (104,'(a)',iostat=eof) line
          if (eof < 0) exit
          call plant_parm_fix_int (line)
          read (line,*,iostat=ios) pldb(ic)
          if (ios /= 0) then
            write (*,*) 'ERROR reading plants.plt record ', ic, ' (', trim(pldb(ic)%plantnm), ')'
          end if
          pldb(ic)%mat_yrs = Max (1, pldb(ic)%mat_yrs)
        end do
        
        exit
      enddo
      endif

      db_mx%plantparm = imax
      
      close (104)
      return
      end subroutine plant_parm_read

      subroutine plant_parm_fix_int (line)
      !! convert fields 5 (days_mat) and 38 (mat_yrs) of a plants.plt record to integer text
      implicit none
      character (len=*), intent (inout) :: line
      integer :: i, n, i0, i1, ifld, ival, ios
      real :: rval
      character (len=32) :: tok
      n = len_trim(line)
      ifld = 0
      i = 1
      do while (i <= n)
        do while (i <= n)
          if (line(i:i) /= ' ' .and. line(i:i) /= char(9) .and. line(i:i) /= ',') exit
          i = i + 1
        end do
        if (i > n) exit
        i0 = i
        do while (i <= n)
          if (line(i:i) == ' ' .or. line(i:i) == char(9) .or. line(i:i) == ',') exit
          i = i + 1
        end do
        i1 = i - 1
        ifld = ifld + 1
        if (ifld == 5 .or. ifld == 38) then
          read (line(i0:i1),*,iostat=ios) rval
          if (ios == 0) then
            ival = nint(rval)
            write (tok,'(i0)') ival
            line(i0:i1) = repeat(' ', i1 - i0 + 1)
            line(i0:i0 + len_trim(tok) - 1) = trim(tok)
          end if
        end if
        if (ifld >= 38) exit
      end do
      return
      end subroutine plant_parm_fix_int
