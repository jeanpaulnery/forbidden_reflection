!#include "precompilerdefinitions"
program forbden

use integrate
use io    
use constants
use types_and_functions ! walltime, lj_linspace, lj_crystalstructure, lj_electron_dispersion ! Maybe we don't use tochar
use options
use krank_JP

use omp_lib

implicit none

type(lj_opts) :: opts
type(lj_crystalstructure) :: uc
type(lj_electron_dispersions) :: edr

complex(dp), dimension(:,:,:,:,:), allocatable :: WF_real
complex(dp), dimension(:,:,:), allocatable :: WF_recip
real(dp), dimension(:,:), allocatable :: kvectors, qvectors, rvectors, qfreqs
real(dp), dimension(:), allocatable :: qweights
integer :: ngx,ngy,ngz,nkbz,nqibz,max_threads
real(dp) :: timer_total
real(dp), dimension(:,:,:), allocatable :: rho, rho_read ! Need complex to pass to fourier_transform
logical :: intensity_only=.False., parallel=.False., plot_charge_density=.False.!, symmorphic=.False.

real(dp), dimension(:,:,:), allocatable :: Rsym_cart
complex(dp), dimension(:,:,:,:), allocatable :: eigvecs
real(dp) :: sigma
integer :: nband


! READ SOME INPUT VARIABLES FROM input_var.txt
call read_input_var(intensity_only, parallel, plot_charge_density, sigma, nband)

write(*,*) 'intensity_only: ', intensity_only
write(*,*) 'parallel: ', parallel
write(*,*) 'plot_charge_density', plot_charge_density
write(*,*) 'Using gstore_file: ', trim(gstore_file)
write(*,*) 'Using wfk_file: ', trim(wfk_file)

write(*,*) 'It has started'
timer_total=walltime()
! SET UP SOME BASIC THINGS
initialize: block
    integer :: i, j, nsym
    integer, dimension(:,:,:), allocatable :: kG_red
    real(dp) :: max_diff, t0
    logical :: file_exists
    
    ! Get the command line arguments
    opts%sigma = sigma ! Default sigma is 0.1, same as the one in the input file right now    
    
    ! READ ELECTRON BANDSTRUCTURE
    ! TODO: Read electron bandstructure directly from gstore instead of separate EIG file.
    call read_electron_energies(trim(eig_file),edr,opts%nbuf,nband)
    write(*,*) '... read electron energies'

    
    ! READ QVECTORS AND QWEIGHTS
    call read_things(uc,trim(gstore_file),nkbz,nqibz,kvectors,qvectors,qweights,qfreqs,Rsym_cart,eigvecs)
    write(*,*) '... read GSTORE.nc stuff'
    

    ! READ WAVEFUNCTION Hope it is robust to always read the whole thing, if not we have to think about distributing it.    
    ! CASE: INTENSITY (reciprocal space)
    call read_WF_reciprocal(trim(wfk_file),WF_recip,edr%nband,ngx,ngy,ngz,rvectors) ! WF_real remains unallocated in this case
    write(*,*) 'Read wavefunction coefficients cG'


    if (.not. intensity_only) then
    ! CASE: DENSITY AND INTENSITY (real space)
        
        ! TODO: Define Fourier Transform starting from WF_reciprocal
        inquire(file='WF_real_n'//tochar_int(nband)//'.nc', exist=file_exists) ! RESTORE to WF_real.nc
        if (file_exists) then
            call read_WF_real(WF_real,'WF_real_n'//tochar_int(edr%nband)//'.nc')
            write(*,*) '... read electron wavefunction'
        else
            t0 = walltime()
            call build_WF_real(WF_recip,ngx,ngy,ngz,edr%nband,edr%nk_tot,kG_red,kvectors,WF_real) ! @ Later get_int_den also reads the reduced coordinates of the planewaves, but only in the reciprocal case...so I guess we just reac it twice
            write(*,*) 'Time to build WF_real: ', (walltime() - t0)/60.0
        endif
                
        ! Build rho from WF_real
        allocate(rho(ngx,ngy,ngz))
        rho=0.0_dp
        do i=1,edr%nk_tot
            do j=1,opts%nvalence ! number of valence bands
                rho(:,:,:)=rho(:,:,:)+ conjg(WF_real(:,:,:,j,i))*WF_real(:,:,:,j,i)
            enddo
        enddo

        ! Is rho normalized to 4?
        write(*,*) 'rho normalization: ', sum(rho)/edr%nk_tot/(ngx*ngy*ngz)

        ! NORMALIZATION FACTOR 1, 2, 4 (no 3 here because no sum over q)
        rho=2.0_dp*rho/edr%nk_tot/uc%volume
        
        ! Read rho from runo_DEN.nc and compare to our rho
        call read_rho(ngx,ngy,ngz,rho_read)
        
        max_diff = maxval(abs(rho - rho_read))
        if ( max_diff > 0.01 ) then
            write(*,*) 'Something is wrong. Charge densities do not coincide'
            write(*,*) 'Max_diff: ', max_diff, '%'
            write(*,*) 'rho_read: ', rho_read(:10,1,1)
            write(*,*) 'rho: ', rho(:10,1,1)
            write(*,*) 'Ratio: ', rho_read(:10,5,5)/rho(:10,5,5)
            write(*,*) 'Maxval: ', maxval(rho), maxval(rho_read)
            write(*,*) 'Minval: ', minval(rho), minval(rho_read)
            write(*,*) 'Sum: ', sum(rho), sum(rho_read)

            write(*,*) 'rho plot'
            do i=1,45
                write(*,'(F10.5,A)',advance='NO') rho(i,2,1), ','
            enddo
            write(*,*) ''
            write(*,*) 'rho_read plot'
            do i=1,45
                write(*,'(F10.5,A)',advance='NO') rho_read(i,2,1), ','
            enddo
            write(*,*) ''
            write(*,*) 'volume: ', uc%volume
            write(*,*) 'nk_tot: ', edr%nk_tot
            
            stop 'Densities do not coincide. Exiting.' !call exit()
        endif
        
    endif ! Intensity vs density

    
    ! PRINT A SUMMARY
    write(*,*) ' '
    write(*,*) 'INITIAL SUMMARY'
    write(*,*) '            n k-points: ', edr%nk_tot
    write(*,*) '               n bands: ', edr%nband,' (',opts%nbuf,' buffer bands removed)'
    write(*,*) '             n valence: ', opts%nvalence
    write(*,*) '            n q-points: ', nqibz
    write(*,*) '            symmetries: ', uc%nsym
    write(*,*) '          norm qweight:', sum(qweights)
    if (.not. intensity_only) then
        write(*,*) '        realspace grid:', (/ngx,ngy,ngz/)
        write(*,*) '              norm rho:', sum(rho/ngx/ngy/ngz)
    endif
        
end block initialize


! NOW DO CALCULATION (intensity directly, or go through density)
intensity_andor_deltarho: block
    
    type(lj_deltarho) :: dr
    integer :: u,i
    complex(dp) :: rho_FT
    real(dp), dimension(3) :: Kv=(/2,2,2/) !(/2.1,2.1,2.4/) ! TODO: Read Kv from the input file
    character(len=100) :: filename
    real(dp), dimension(:,:,:,:), allocatable :: deltarho
    real(dp), dimension(:,:,:,:), allocatable :: rho_tot

    integer :: ntemp=11 ! TODO: Read number of temperatures from input file
    real(dp) :: t0
    real(dp), dimension(:), allocatable :: temperatures, intensities
    character(len=80) :: temp

    ! Define temperatures. We could just do this in init...use ntemp as argument
    allocate(temperatures(ntemp))
    call lj_linspace(0.0_dp,1000.0_dp,temperatures)
    !allocate(intensities(ntemp))
    !intensities = 0.0_dp
    
    
    ! GET ELECTRON-PHONON MATRIX ELEMENTS AT GAMMA, set grid dimensions, define temperatures, make space for intensity (and deltarho in real case)
    call dr%init(uc,ngx,ngy,ngz,edr%nband,opts%nvalence,edr%nk_tot,opts%sigma,trim(gstore_file),temperatures,intensity_only)


    !call DW_factor(uc,dr,qfreqs,eigvecs,edr%nk_tot)
    !call exit()

    
    ! DO CALCULATION (loop over q points)
    ! The rest of the loops are done inside addq (except for the symmmetries in real space, which are done after)
    ! TODO(Refactor): rvectors are currently passed to fourier_transform but remain unused. Consider removing.
    write(*,*) 'Start integration'
    t0=walltime()
    call dr%get_int_den(uc,edr,nqibz,kvectors,qvectors,qweights,qfreqs,rvectors,WF_recip,WF_real,intensity_only,Rsym_cart,eigvecs,deltarho,parallel)
    write(*,*) 'Completed the integration ( ', tochar( (walltime()-t0)/60.0), ' min)'

    
    ! READ RHO from runo_DEN.nc and get FT
    call read_rho(ngx,ngy,ngz,rho) ! TODO: Replace with the calculated rho from WF_real
    ! NOTE: read_rho is also called in the initialization block. Consider reading once and caching.

    
    call fourier_transform(uc,Kv,rho,rvectors,ngx,ngy,ngz,rho_FT)

    write(*,*) 'rho_FT: ', rho_FT
    dr%struct_fact = dr%struct_fact + rho_FT ! TODO: Verify if the addition is correct, or if it should be simply assigned to rho_FT
    dr%intensities = dr%struct_fact*conjg(dr%struct_fact)

    
    write(*,*) 'The intensities are:'
    write(*,*) dr%intensities
    write(*,*) ''
    write(*,*) 'Normalized intensities: '
    write(*,*) dr%intensities/dr%intensities(4)
     
    ! SAVE INTENSITIES
    temp = tochar_int(edr%nband)//'_d'//tochar(dr%sigma*lo_Hartree_to_eV,2)
    if (intensity_only) filename = 'int_direct_n'//temp !tochar_int(edr%nband)//'_delta'//tochar(temp,2)
    if (.not. intensity_only) filename = 'int_fromden_n'//temp !//tochar_int(edr%nband) 
    !inputs = 'nk_'//tochar(edr%nk_tot)//'_nband'//tochar(edr%nband)//'_sigma'//tochar(opts%sigma,2)//'eV'
    !if (intensity_only .and. use_symmetries) filename = 'int_direct_symm'!//inputs
    !if (intensity_only .and. .not. use_symmetries) filename = 'int_direct_nosymm'!//inputs
    !if (.not. intensity_only .and. use_symmetries) filename = 'int_fromden_symm'!//inputs
    !if (.not. intensity_only .and. .not. use_symmetries) filename = 'int_fromden_nosymm'!//inputs

    u=open_file('out',filename)
    write(u, '(A,11(F14.2,1X))') 'Temperatures:    ', (temperatures(i), i = 1, ntemp)
    write(u, '(A,11(F14.8,1X))') 'Re(Struct fact): ', (real(dr%struct_fact(i)), i = 1, ntemp)
    write(u, '(A,11(F14.8,1X))') 'Im(Struct fact): ', (aimag(dr%struct_fact(i)), i = 1, ntemp)
    write(u, '(A,11(F14.8,1X))') 'Intensities:     ', (dr%intensities(i), i = 1, ntemp)
    write(u, '(A,11(F14.8,1X))') 'Ints. norm:      ', (dr%intensities(i)/dr%intensities(4), i = 1, ntemp)
    close(u)

    ! SAVE DELTARHO in real case
    if (.not. intensity_only) then
        
        allocate(rho_tot(ngx,ngy,ngz,ntemp))
        do i=1,ntemp
            rho_tot(:,:,:,i) = rho + deltarho(:,:,:,i)
        end do

        filename = 'rho_tot_n'//trim(temp)//'.nc'
        write(*,*) filename
        write(*,*) trim(filename)
        call save_rho_netcdf(rho_tot,trim(filename))

    end if

end block intensity_andor_deltarho


write(*,*) 'The whole calculation took ', tochar((walltime()-timer_total)/60.0),' minutes'


end program

