module types_and_functions

    use constants

    
! Very simplified version of tdep
type lj_crystalstructure

    integer :: na=-lo_hugeint
    real(dp), dimension(3,3) :: prim_vects=lo_huge
    real(dp) :: volume=lo_huge
    real(dp), dimension(:), allocatable :: mass
    integer :: nsym=-lo_hugeint
    
end type lj_crystalstructure

! Very simplified version of tdep
type lj_electron_dispersions

    integer :: nband=-lo_hugeint
    integer :: nk_tot=-lo_hugeint
    real(dp), dimension(:,:), allocatable :: energies
    
end type lj_electron_dispersions

contains

! Returns a remainder that is greater or equal than 0. mod can return negative values                                       
integer function modp(m,n)
  integer,intent(in) :: m,n

  if (mod(m,n)<0) then
     modp=mod(m,n)+n
  else
     modp=mod(m,n)
  endif
end function modp

    
! From tdep
pure subroutine lj_linspace(minv,maxv,x)
    !> linearly spaced values                                   
    real(dp), dimension(:), intent(out) :: x
    !> minimum value                                            
    real(dp), intent(in) :: minv
    !> maximum value                                            
    real(dp), intent(in) :: maxv
    !                                                           
    integer :: i,n
    real(dp) :: f0,f1
    !                                                           
    n=size(x,1)
    ! sanity check                                              
    if ( n .eq. 1 ) then
        ! I just want one number, I guess                       
        x(1)=(maxv+minv)*0.5_dp
    else
        ! More than one number                                  
        f1=maxv-minv
        do i=1,n
            f0=(i*1.0_dp-1.0_dp)/(n*1.0_dp-1.0_dp)
            x(i)=minv+f0*f1
        enddo
        x(1)=minv
        x(n)=maxv
    endif
end subroutine lj_linspace

function walltime() result(time)
    !> elapsed time                                      
    real(dp) :: time

    logical, save :: firstcall=.true.
    integer(dp), save :: countrate=-1,countmax=-1
    integer(dp) :: i

    if ( firstcall ) then
        call system_clock(count_rate=countrate)
        call system_clock(count_max=countmax)
    endif

    call system_clock(i)
    time=real(i,dp)/real(countrate,dp)
end function

! From tdep: invert 3x3 matrix                                                                                                  
#ifdef AGRESSIVE_SANITY
function invert3x3matrix(m) result(n)
#else
pure function invert3x3matrix(m) result(n)
#endif
    !> 3x3 matrix to invert                                                                                                            
    real(dp), dimension(3,3), intent(in) :: m                                                                                  
    !> the inverse                                                                                                                     
    real(dp), dimension(3,3) :: n                                                                                              

    real(dp) :: det                                                                                                            
#ifdef AGRESSIVE_SANITY
    real(dp), dimension(3,3) :: testm                                                                                          
#endif

    det =  m(1,1)*m(2,2)*m(3,3) - m(1,1)*m(2,3)*m(3,2)&
         - m(1,2)*m(2,1)*m(3,3) + m(1,2)*m(2,3)*m(3,1)&
         + m(1,3)*m(2,1)*m(3,2) - m(1,3)*m(2,2)*m(3,1)
#ifdef AGRESSIVE_SANITY
    ! test for singular matrix in a rough way                                                                                          
    if ( abs(det) .lt. 1E-10_dp ) then
        error stop "Value of determinant too low. Matrix not invertible"
    !    call lo_stop_gracefully(['Trying to invert a matrix with very small determinant, can not be good.'],lo_exitcode_param)
    endif
#endif
    det=1.0_dp/det
    ! Calculate the inverse of the matrix                                                                                              
    n(1,1)=+det*(m(2,2)*m(3,3)-m(2,3)*m(3,2))
    n(2,1)=-det*(m(2,1)*m(3,3)-m(2,3)*m(3,1))
    n(3,1)=+det*(m(2,1)*m(3,2)-m(2,2)*m(3,1))
    n(1,2)=-det*(m(1,2)*m(3,3)-m(1,3)*m(3,2))
    n(2,2)=+det*(m(1,1)*m(3,3)-m(1,3)*m(3,1))
    n(3,2)=-det*(m(1,1)*m(3,2)-m(1,2)*m(3,1))
    n(1,3)=+det*(m(1,2)*m(2,3)-m(1,3)*m(2,2))
    n(2,3)=-det*(m(1,1)*m(2,3)-m(1,3)*m(2,1))
    n(3,3)=+det*(m(1,1)*m(2,2)-m(1,2)*m(2,1))
#ifdef AGRESSIVE_SANITY
    ! Stronger test for singular matrix                                                                                                
    testm=matmul(n,m)
    testm(1,1)=testm(1,1)-1.0_dp
    testm(2,2)=testm(2,2)-1.0_dp
    testm(3,3)=testm(3,3)-1.0_dp
    !if ( sum(abs(testm)) .gt. 1E-10_dp ) then
    !    call lo_stop_gracefully(['Matrix inversion of 3x3 matrix did not result in a proper inverse.'],lo_exitcode_param)
    !endif
#endif
end function

! We could just use a normal open file and delete this function
integer function open_file(inut,filename)
    !> The file                                                                                                                    
    character(len=*),intent(in) :: filename
    !> 'in' or 'out'                        
    character(len=*),intent(in) :: inut
    !                                       
    integer :: unit, status
    !                                                                                                                              
    status=0
    !                                                                                                                              
    unit=unit_number(filename)
    select case(trim(inut))
        case('in')
            open(unit=unit, file=filename, status='old', action='read',iostat=status)
            open_file=unit
        case('out')
            open(unit=unit, file=filename, status='replace', action='write',iostat=status)
            open_file=unit
       ! case default
       !     call lo_stop_gracefully(["Please open the file with either 'in' or 'out', not something in between"],lo_exitcode_param\
)
    end select
    !                                                                                                                              
    if ( status .ne. 0 ) then
        write(*,*) 'Could not open ',filename
        stop
    endif
end function open_file

pure function tochar(f,ndecimals,frmt) result(s)
    !> number to convert                  
    real(dp), intent(in) :: f
    !> how many decimals              
    integer, intent(in), optional :: ndecimals
    !> maybe format instead                       
    character(len=*), intent(in), optional :: frmt
    !> resulting string                 
    character(len=:), allocatable :: s

    integer :: ndec
    character(len=100) :: tmp

    ! how many decimal places                                                                                                      
    if ( present(ndecimals) ) then
        ndec=ndecimals
    else
        ndec=4 ! Original was 5
    endif

    ! convert to string           
    if ( present(frmt) ) then
        write(tmp,trim(frmt)) f
        s=trim(tmp)
    else
        write(tmp,"(F30."//tochar_int(ndec)//")") f
        s=trim(adjustl(tmp))
    endif
end function

pure function tochar_int(i,padding) result(s)                                                  
    !> integer to convert                                                                      
    integer, intent(in) :: i
    !> pad the integer? Positive number means zer-padding, negative means pad with whitespace  
    integer, intent(in), optional :: padding
    !> resulting string            
    character(len=:), allocatable :: s
    character(len=range(i)) :: tmp
    character(len=range(i)+5) :: ttmp
    integer :: j,k


    if ( present(padding) ) then
        write(tmp,'(i0)') i ! get i to a string  
        ! build a string that contains the padding  
        do j=1,range(i)+5
            if ( padding > 0 ) then
                ttmp(j:j)='0'
            else
                ttmp(j:j)=' '
            endif
        enddo
        ! wrap it together to a nice string  
        k=len(trim(adjustl(tmp))) ! how many digits where relevant 
        s=ttmp(1:abs(padding)-k)//trim(adjustl(tmp))
    else
        ! much easier         
        write(tmp,'(i0)') i
        s=trim(adjustl(tmp))
    endif
end function



elemental function lo_planck(temperature,omega) result(n)
    !> Temperature in K
    real(dp), intent(in) :: temperature
    !> Frequency in Hartree
    real(dp), intent(in) :: omega
    !> the occupation
    real(dp) :: n

    ! Get the T=0 limit correct
    if ( temperature .lt. lo_temperaturetol ) then
        n=0.0_dp
        return
    endif
    ! And the omega = 0 limit
    if ( omega .lt. lo_freqtol ) then
        n=0.0_dp
        return
    endif

    ! Use the real distribution
    n=1.0_dp/(exp( (omega)/(lo_kb_Hartree*temperature) )-1.0_dp )
end function lo_planck

! Determinant
pure function lo_determ(a) result(det)
    !> 3x3 matrix              
    real(dp), dimension(3,3), intent(in) :: a
    !> the determinant                           
    real(dp) :: det
    !                                                           
    det = a(1,1)*(a(2,2)*a(3,3) - a(3,2)*a(2,3)) &
        + a(1,2)*(a(3,1)*a(2,3) - a(2,1)*a(3,3)) &
        + a(1,3)*(a(2,1)*a(3,2) - a(3,1)*a(2,2))
end function

!> Find an available unit to write to. TODO(Refactor): Retire in favour of the Fortran intrinsic NEWUNIT.                                                      
integer function unit_number(filename)
    !> The filename                                                                                                                
    character(len=*),intent(in) :: filename

    integer :: unit, i
    logical :: file_open
    i=100
    inquire(file=filename,number=unit,opened=file_open)
    if ( file_open .eqv. .true. ) then
        unit_number=unit
    else
        do
            inquire(unit=i,opened=file_open)
            if ( file_open .eqv. .false. ) then
                unit_number=i
                exit
            endif
            i=i+1
            if ( i == 1000 ) then
                write(*,*) 'No available units between 100 and 1000. In my opinion, too many open files.'
                stop
            endif
        enddo
    endif
end function unit_number

! Interface to define a complex numnber without specifying the kind, making it a little bit less bulky
elemental function dcmplx(x,y) result(z)
    use iso_fortran_env
    real(real64), intent(in) :: x, y
    complex(real64) :: z
    z = cmplx(x, y, kind=real64)
end function dcmplx


end module
