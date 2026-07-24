!#include "precompilerdefinitions" 
module io
    use constants
    use types_and_functions
    use netcdf
    use krank_JP
    use omp_lib
    implicit none

    private
    public :: read_electron_energies
    public :: read_things
    public :: read_rho
    public :: read_WF_reciprocal
    public :: read_WF_real
    public :: build_WF_real
    public :: check
    public :: read_input_var
    public :: get_krank
    
    ! Global file variables
    public :: gstore_file, wfk_file, eig_file, den_file
    character(len=256) :: gstore_file, wfk_file, eig_file, den_file
    public :: save_rho_netcdf
    
contains
 

! Check status when doing nf90 operations
subroutine check(status)
  integer, intent ( in) :: status
  if(status /= nf90_noerr) then
     print *, trim(nf90_strerror(status))
     stop 2
  end if
end subroutine check

! Read the WF.nc file
subroutine read_WF_reciprocal(filename,WF_recip,nband,ngx,ngy,ngz,rvectors)

    character(len=*), intent(in) :: filename
    complex(dp), dimension(:,:,:), allocatable, intent(out) :: WF_recip
    integer, intent(in) :: nband
    integer, intent(out) :: ngx, ngy, ngz
    real(dp), dimension(:,:), allocatable, intent(out) :: rvectors
    
    real(dp), dimension(:,:,:,:,:,:), allocatable :: temp
    integer :: nkpt, nband_with_buff, nG
    integer :: ncid, varid,i,j,k
    character(len=50) :: dum_str
    real(dp), dimension(3,3) :: prim_vects

    
    call check(nf90_open(filename, nf90_nowrite, ncid))
        call check(nf90_inq_dimid(ncid,'number_of_kpoints',varid)) ! NOTE: 'number_of_kpoints' was read previously, verify if redundant here.
        call check(nf90_inquire_dimension(ncid,varid,dum_str,nkpt))
        call check(nf90_inq_dimid(ncid,'max_number_of_states',varid)) ! NOTE: This duplicates the operation performed for energies.
        call check(nf90_inquire_dimension(ncid,varid,dum_str,nband_with_buff))
        call check(nf90_inq_dimid(ncid,'max_number_of_coefficients',varid))
        call check(nf90_inquire_dimension(ncid,varid,dum_str,nG))
        call check(nf90_inq_varid(ncid,'coefficients_of_wavefunctions',varid))
        allocate(temp(2,nG,1,nband_with_buff,nkpt,1))
        call check(nf90_get_var(ncid,varid,temp))
        allocate(WF_recip(nG,nband,nkpt))
        WF_recip = dcmplx(temp(1,:,1,1:nband,:,1),temp(2,:,1,1:nband,:,1)) ! Corresponds to input nband, set in read_electron_energies
        
        ! Get ngx, ngy, ngz and primitive vectors. Need it later for rho and to determine rvectors
        call check(nf90_inq_dimid(ncid,'number_of_grid_points_vector1',varid))
        call check(nf90_inquire_dimension(ncid,varid,dum_str,ngx))
        call check(nf90_inq_dimid(ncid,'number_of_grid_points_vector2',varid))
        call check(nf90_inquire_dimension(ncid,varid,dum_str,ngy))
        call check(nf90_inq_dimid(ncid,'number_of_grid_points_vector3',varid))
        call check(nf90_inquire_dimension(ncid,varid,dum_str,ngz))
        call check(nf90_inq_varid(ncid,'primitive_vectors',varid)) ! NOTE: 'primitive_vectors' was already read.
        call check(nf90_get_var(ncid,varid,prim_vects))        
    call check(nf90_close(ncid))

    ! TODO(Refactor): The rvectors variable does not appear to be used. Consider removing to simplify.
    allocate(rvectors(ngx*ngy*ngz,3))
    do k=1,ngz
    do j=1,ngy
    do i=1,ngx
        rvectors(i+ngx*(j-1)+ngx*ngy*(k-1),:) = (i-1)*prim_vects(:,1)/ngx + (j-1)*prim_vects(:,2)/ngy + (k-1)*prim_vects(:,3)/ngz 
    enddo
    enddo
    enddo

    
end subroutine read_WF_reciprocal

subroutine build_WF_real(WF_recip,ngx,ngy,ngz,nband,nk_tot,G_red,kvectors,WF_real)

    complex(dp), dimension(:,:,:), intent(in) :: WF_recip
    integer, intent(in) :: ngx, ngy, ngz, nband, nk_tot
    real(dp), dimension(:,:), intent(in) :: kvectors
    complex(dp), dimension(:,:,:,:,:), allocatable, intent(out) :: WF_real
    
    complex(dp), dimension(:,:,:), allocatable :: WF_recip_tmp
    complex(dp), dimension(:,:,:,:,:), allocatable :: WF_real_tmp
    integer :: i1, i2, i3, band, iG, kpt, nG
    real(dp), dimension(3) :: kG, rred
    integer :: ncid, varid, n_reddim
    integer, dimension(:,:,:), allocatable :: G_red
    character(100) :: dum_str
    real(dp) :: t0
    complex(dp), dimension(:), allocatable :: tmp
    
    nG = size(WF_recip,dim=1)
    call check(nf90_open(trim(wfk_file), nf90_nowrite, ncid)) ! ORIGINAL
    !call check(nf90_open('runo_WFK_sym.nc', nf90_nowrite, ncid)) ! RESTORE
      call check(nf90_inq_dimid(ncid,'number_of_reduced_dimensions',varid))
      call check(nf90_inquire_dimension(ncid,varid,dum_str,n_reddim)) ! QUESTION: Is it 2 in say graphene, or anyway one always has to specify teh z direction as well? Or when can Abinit have n_reddim = 2 or 1 ?
      allocate(G_red(n_reddim,nG,nk_tot))
      call check(nf90_inq_varid(ncid,'reduced_coordinates_of_plane_waves',varid))
      call check(nf90_get_var(ncid,varid,G_red))
    call check(nf90_close(ncid))
    
    ! Define temporary WF_recip to speed up things
    t0 = walltime()
    allocate(WF_recip_tmp(nband,nG,nk_tot))
    do iG=1,nG
    do kpt=1,nk_tot
        WF_recip_tmp(:,iG,kpt) = WF_recip(iG,:,kpt)
    enddo
    enddo
    write(*,*) 'Time to build temporary WF_recip: ', walltime() - t0 ! This takes very little time
    
    ! Check normalization of C_G is one, like in link below
    !write(*,*) sum(WF_recip_tmp(1,:,1)*conjg(WF_recip_tmp(1,:,1)))
    !stop
    
    ! Build WF_real
    t0 = walltime()
    allocate(WF_real_tmp(nband,nk_tot,ngx,ngy,ngz))
    allocate(tmp(nband))
    WF_real_tmp = 0.0_dp
    !$omp parallel do collapse(3) private(rred, tmp, kG, kpt) ! START PARALLEL
    do i3=1,ngz
    do i2=1,ngy
    do i1=1,ngx
        rred = (/ dble(i1-1)/dble(ngx), dble(i2-1)/dble(ngy), dble(i3-1)/dble(ngz) /) ! TODO(Bug): Verify if an extra division by ngx is needed in this coordinate mapping.
        do kpt=1,nk_tot
            tmp = 0.0_dp
            do iG=1,nG
                if (G_red(1,iG,kpt) > -100) then
                    kG = dble(G_red(:,iG,kpt)) + kvectors(:,kpt) ! Abinit convention is with a + https://docs.abinit.org/theory/wavefunctions
                    tmp(:) = tmp(:) + WF_recip_tmp(:,iG,kpt)*exp(2.0_dp*lo_pi*lo_imag*dot_product(kG,rred))
                endif
            enddo
            WF_real_tmp(:,kpt,i1,i2,i3) = WF_real_tmp(:,kpt,i1,i2,i3) + tmp
        enddo
    enddo
    enddo
    enddo
    !$omp end parallel do ! END PARALLEL
    write(*,*) 'Time to build WF: ', walltime()-t0

    ! Switch to order of indices we use later
    t0 = walltime()
    allocate(WF_real(ngx,ngy,ngz,nband,nk_tot))
    do kpt=1,nk_tot
    do band=1,nband
        WF_real(:,:,:,band,kpt) = WF_real_tmp(band,kpt,:,:,:)
    enddo
    enddo
    
    call save_WF_netcdf(WF_real) ! Saves with order WF_real(i1,i2,i3,band,kpt) as used afterwards 
    
end subroutine build_WF_real


! Save WF_real built from runo_WFK.nc in netcdf format    
subroutine save_WF_netcdf(WF_real)

    complex(dp), dimension(:,:,:,:,:), intent(in) :: WF_real
    !integer, intent(in) :: nband
    real(dp), dimension(:,:,:,:,:,:), allocatable  :: WF_real_nc
    integer :: nband, nk_tot, ngx, ngy, ngz
    integer :: ncid, varid
    integer :: dim1_id, dim2_id, dim3_id, dim4_id, dim5_id, dim6_id
    integer :: ierr
    !character(len=*), optional :: filename
    
    ! Define final WF_real with correct index ordering
    ngx = size(WF_real,1)
    ngy = size(WF_real,2)
    ngz = size(WF_real,3)
    nband = size(WF_real,4)
    nk_tot = size(WF_real,5)
    allocate(WF_real_nc(2,ngx,ngy,ngz,nband,nk_tot))
    WF_real_nc(1,:,:,:,:,:) = real(WF_real(:,:,:,:,:))
    WF_real_nc(2,:,:,:,:,:) = aimag(WF_real(:,:,:,:,:))

    ! Create a new NetCDF file
    ierr = nf90_create('WF_real_n'//tochar_int(nband)//'.nc', NF90_CLOBBER, ncid) ! ORIGINAL
    !ierr = nf90_create('WF_real_sym.nc', NF90_CLOBBER, ncid) ! REMOVE/RESTORE
    if (ierr /= nf90_noerr) stop 'Error in nf90_create'
    write(*,*) 'ncid: ', ncid
    
    ! Define dimensions
    ierr = nf90_def_dim(ncid, 'complex', size(WF_real_nc,1), dim1_id)
    ierr = nf90_def_dim(ncid, 'dim1', size(WF_real_nc,2), dim2_id)
    ierr = nf90_def_dim(ncid, 'dim2', size(WF_real_nc,3), dim3_id)
    ierr = nf90_def_dim(ncid, 'dim3', size(WF_real_nc,4), dim4_id)
    ierr = nf90_def_dim(ncid, 'band', size(WF_real_nc,5), dim5_id)
    ierr = nf90_def_dim(ncid, 'kpt', size(WF_real_nc,6), dim6_id)
    if (ierr /= nf90_noerr) then
        write(*,*) 'Error on def_dim'
        stop !call exit()
    endif
    write(*,*) dim1_id, dim2_id, dim3_id, dim4_id, dim5_id, dim6_id
    
    ! Define a variable to hold the data
    ierr = nf90_def_var(ncid, 'WF_real', NF90_DOUBLE, (/dim1_id, dim2_id, dim3_id, dim4_id, dim5_id, dim6_id/), varid)
    if (ierr /= nf90_noerr) stop 'Error on def_var'
    
    ! End define mode
    ierr = nf90_enddef(ncid)
    if (ierr /= nf90_noerr) stop 'Error on enddef'
    
    ! Write the data to the variable
    ierr = nf90_put_var(ncid, varid, WF_real_nc)
    if (ierr /= nf90_noerr) stop 'Error on put_var'
    
    ! Close the file
    ierr = nf90_close(ncid)

    write(*,*) 'Data written to NetCDF file successfully!'
    
end subroutine save_WF_netcdf
    

subroutine save_rho_netcdf(rho_tot,filename)

    real(dp), dimension(:,:,:,:), intent(in) :: rho_tot
    !real(dp), dimension(:,:,:,:), allocatable  :: rho_tot_WF_real_nc
    integer :: ngx, ngy, ngz, ntemp
    integer :: ncid, varid
    integer :: dim1_id, dim2_id, dim3_id, dim4_id
    integer :: ierr
    character(len=*) :: filename
    
    ! Define final WF_real with correct index ordering
    ngx = size(rho_tot,1)
    ngy = size(rho_tot,2)
    ngz = size(rho_tot,3)
    ntemp = size(rho_tot,4)
    !allocate(WF_real_nc(2,ngx,ngy,ngz,nband,nk_tot))
    !WF_real_nc(1,:,:,:,:,:) = real(WF_real(:,:,:,:,:))
    !WF_real_nc(2,:,:,:,:,:) = aimag(WF_real(:,:,:,:,:))

    ! Create a new NetCDF file
    ierr = nf90_create(filename,NF90_CLOBBER, ncid)
    !ierr = nf90_create('rho_tot_n'//tochar_int(nband)//'.nc', NF90_CLOBBER, ncid) ! ORIGINAL
    !ierr = nf90_create('WF_real_sym.nc', NF90_CLOBBER, ncid) ! REMOVE/RESTORE
    if (ierr /= nf90_noerr) stop 'Error in nf90_create'
    write(*,*) 'ncid: ', ncid
    
    ! Define dimensions
    !ierr = nf90_def_dim(ncid, 'complex', size(WF_real_nc,1), dim1_id)
    ierr = nf90_def_dim(ncid, 'dim1', size(rho_tot,1), dim1_id)
    ierr = nf90_def_dim(ncid, 'dim2', size(rho_tot,2), dim2_id)
    ierr = nf90_def_dim(ncid, 'dim3', size(rho_tot,3), dim3_id)
    ierr = nf90_def_dim(ncid, 'temp', size(rho_tot,4), dim4_id)
    !ierr = nf90_def_dim(ncid, 'kpt', size(WF_real_nc,6), dim6_id)
    ! Well this only works for the last one...
    if (ierr /= nf90_noerr) then
        write(*,*) 'Error on def_dim'
        stop !call exit()
    endif
    write(*,*) dim1_id, dim2_id, dim3_id, dim4_id
    
    ! Define a variable to hold the data
    ierr = nf90_def_var(ncid, 'density', NF90_DOUBLE, (/dim1_id, dim2_id, dim3_id, dim4_id/), varid)
    if (ierr /= nf90_noerr) stop 'Error on def_var'
    
    ! End define mode
    ierr = nf90_enddef(ncid)
    if (ierr /= nf90_noerr) stop 'Error on enddef'
    
    ! Write the data to the variable
    ierr = nf90_put_var(ncid, varid, rho_tot)
    if (ierr /= nf90_noerr) stop 'Error on put_var'
    
    ! Close the file
    ierr = nf90_close(ncid)

    write(*,*) 'Rho data written to NetCDF file successfully!'
    
end subroutine save_rho_netcdf


subroutine read_WF_real(WF_real,file_name)

    complex(dp), dimension(:,:,:,:,:), allocatable, intent(out) :: WF_real
    character(len=*), optional, intent(in) :: file_name
    
    real(dp), dimension(:,:,:,:,:,:), allocatable :: WF_real_nc
    integer :: nband, nkpt, ngx, ngy, ngz
    integer :: ncid, varid
    character(len=100) :: filename, dum_str

    
    if (present(file_name)) then
        filename = file_name
    else
        filename='WF_real.nc'
    endif
    
    call check(nf90_open(filename, nf90_nowrite, ncid))
      call check(nf90_inq_dimid(ncid,'band',varid))
      call check(nf90_inquire_dimension(ncid,varid,dum_str,nband))
      call check(nf90_inq_dimid(ncid,'kpt',varid))
      call check(nf90_inquire_dimension(ncid,varid,dum_str,nkpt))
      call check(nf90_inq_dimid(ncid,'dim1',varid))
      call check(nf90_inquire_dimension(ncid,varid,dum_str,ngx))
      call check(nf90_inq_dimid(ncid,'dim2',varid))
      call check(nf90_inquire_dimension(ncid,varid,dum_str,ngy))
      call check(nf90_inq_dimid(ncid,'dim3',varid))
      call check(nf90_inquire_dimension(ncid,varid,dum_str,ngz))
      allocate(WF_real_nc(2,ngx,ngy,ngz,nband,nkpt))
      call check(nf90_inq_varid(ncid,'WF_real',varid))
      call check(nf90_get_var(ncid,varid,WF_real_nc))
    call check(nf90_close(ncid))

    write(*,*) 'Read wavefunction with filename: ', filename
    
    allocate(WF_real(ngx,ngy,ngz,nband,nkpt))
    WF_real = dcmplx(WF_real_nc(1,:,:,:,:,:), WF_real_nc(2,:,:,:,:,:))
    
end subroutine read_WF_real


! Get krank to know what is the index of k'=k+q to get energy_k'
subroutine get_krank(filename, nkpt, kvectors, krank)
    
    character(len=*), intent(in) :: filename
    integer, intent(in) :: nkpt
    real(dp), dimension(3,nkpt), intent(in) :: kvectors
    
    type(krank_t), intent(out) :: krank

    character(len=100) :: dum_str
    integer, dimension(:,:), allocatable :: kptrlatt
    integer :: n_reddim
    integer :: ncid, varid
    
    ! Get kptrlatt from gstore
    write(*,*) "WARNING: krank_from_kptrlatt is only done for kptrlatt(3,3). So if the number of reduced dimensions were 2, it looks like we can't use this function"
    call check(nf90_open(filename, nf90_nowrite, ncid))
      call check(nf90_inq_dimid(ncid,'number_of_reduced_dimensions',varid))
      call check(nf90_inquire_dimension(ncid,varid,dum_str,n_reddim))
      call check(nf90_inq_varid(ncid,'kptrlatt',varid))
      allocate(kptrlatt(n_reddim,n_reddim))
      call check(nf90_get_var(ncid,varid,kptrlatt))
    call check(nf90_close(ncid))    
      
    krank = krank_from_kptrlatt(nkpt, kvectors, kptrlatt)

end subroutine get_krank


subroutine check_egv_norm(eigvec)

    complex(dp), dimension(:,:,:), intent(in) :: eigvec ! Input only one qind    
    real(dp) :: norm
    integer :: mode, atom, cart
    complex(dp) :: v0i

    ! Sum over atoms and cartesian direction
    do mode=1,6
        norm=0.0_dp
        do cart=1,3
        do atom=1,2
            v0i = eigvec(cart,atom,mode) ! The qind is picked when calling
            norm = norm + conjg(v0i)*v0i
        enddo
        enddo
        if (abs(norm - 1.0_dp) > lo_tol) then
            
            write(*,*) 'Eigenvectors not normalized'
            write(*,*) 'Norm:', norm
            stop
        endif
    enddo

end subroutine check_egv_norm

 
!> read the electron energies from file
! TODO(Optimization): The data read here is likely available in the gstore file. Consider refactoring to read from gstore directly.
subroutine read_electron_energies(filename,edr,nbuf,nband)
    !> where to read from
    character(len=*), intent(in) :: filename
    !> electron dispersion relations
    type(lj_electron_dispersions), intent(out) :: edr
    !> number of buffer bands
    integer, intent(in) :: nbuf
    integer, intent(in) :: nband
    
    real(dp), dimension(:,:,:), allocatable :: temp_electron_energies
    integer :: ncid, varid, band_tot
    integer, dimension(3) :: start, count
    character(len=50) :: string 

    call check(nf90_open(trim(wfk_file), nf90_nowrite, ncid))
       call check(nf90_inq_dimid(ncid,'max_number_of_states',varid))
       call check(nf90_inquire_dimension(ncid,varid,string,band_tot))
       band_tot = band_tot - nbuf
       if (nband <= band_tot) then
           edr%nband = nband
       else
           write(*,*) 'nband', nband
           write(*,*) 'band_tot', band_tot
           !write(*,*) 'Error: The number of bands selected is larger than the bands available in Abinit calculation'
           error stop 'Error: The number of bands selected is larger than the bands available in Abinit calculation'
       endif
       write(*,*) 'Number of buffer bands: ', nbuf
       write(*,*) 'edr%nband: ', edr%nband
       call check(nf90_inq_dimid(ncid,'number_of_kpoints',varid))
       call check(nf90_inquire_dimension(ncid,varid,string,edr%nk_tot))
       call check(nf90_inq_varid(ncid,'eigenvalues',varid))
       start=(/1,1,1/)
       count=(/edr%nband,edr%nk_tot,1/) ! We don't read the buffer bands
       allocate(temp_electron_energies(edr%nband,edr%nk_tot,1))
       call check(nf90_get_var(ncid,varid,temp_electron_energies,start=start,count=count))
    CALL check(nf90_close(ncid))
    
    allocate(edr%energies(edr%nband,edr%nk_tot))
    edr%energies = temp_electron_energies(1:edr%nband,:,1)
    

end subroutine

                                                            
! READ kvectors, qvectors and qweights (kvectors read from energy file)
subroutine read_things(uc,filename,nkbz,nqibz,kvectors,qvectors,qweights,qfreqs,Rsym_cart,eigvecs)
   
    type(lj_crystalstructure), intent(inout) :: uc
    character(len=*), intent(in) :: filename
    integer, intent(out) :: nkbz, nqibz
    real(dp), dimension(:,:), allocatable, intent(out) :: kvectors, qvectors
    real(dp), dimension(:), allocatable, intent(out) :: qweights
    real(dp), dimension(:,:), allocatable, intent(out) :: qfreqs
    real(dp), dimension(:,:,:), allocatable, intent(out) :: Rsym_cart
    complex(dp), dimension(:,:,:,:), allocatable, intent(out) :: eigvecs
    
    real(dp), dimension(:,:,:,:,:), allocatable :: eigvecs_temp
    real(dp), dimension(:,:,:,:), allocatable :: eigvecs_anaddb
    real(dp), dimension(3,3) :: inv_vects
    integer :: ncid, varid, groupid, natom3, atom, cart, na, mode, iq
    character(len=100) :: dum_str
    real(dp), dimension(:), allocatable :: atomic_mass
    integer, dimension(:), allocatable :: atom_species
    integer :: number_of_atom_species
    integer :: i

    
    call check(nf90_open(filename, nf90_nowrite, ncid))

      call check(nf90_inq_dimid(ncid,'gstore_nkbz',varid))
      call check(nf90_inquire_dimension(ncid,varid,dum_str,nkbz))
      allocate(kvectors(3,nkbz))
      call check(nf90_inq_varid(ncid,'gstore_kbz',varid))
      call check(nf90_get_var(ncid,varid,kvectors))
      
      call check(nf90_inq_dimid(ncid,'gstore_nqibz',varid))
      call check(nf90_inquire_dimension(ncid,varid,dum_str,nqibz))
      allocate(qvectors(3,nqibz))
      call check(nf90_inq_varid(ncid,'gstore_qibz',varid))
      call check(nf90_get_var(ncid,varid,qvectors))
      allocate(qweights(nqibz))
      call check(nf90_inq_varid(ncid,'gstore_wtq',varid))
      call check(nf90_get_var(ncid,varid,qweights))
      
      call check(nf90_inq_dimid(ncid,'natom3',varid))
      call check(nf90_inquire_dimension(ncid,varid,dum_str,natom3))
      allocate(qfreqs(natom3,nqibz))
      call check(nf90_inq_varid(ncid,'phfreqs_ibz',varid))
      call check(nf90_get_var(ncid,varid,qfreqs))

      call check(nf90_inq_varid(ncid,'primitive_vectors',varid))
      call check(nf90_get_var(ncid,varid,uc%prim_vects))
      
      allocate(eigvecs_temp(2,3,natom3/3,natom3,nqibz)) ! In init or earlier we maybe already read natom
      allocate(eigvecs(3,natom3/3,natom3,nqibz))
      call check(nf90_inq_varid(ncid,'pheigvec_cart_ibz',varid))
      call check(nf90_get_var(ncid,varid,eigvecs_temp))
      eigvecs = dcmplx(eigvecs_temp(1,:,:,:,:),eigvecs_temp(2,:,:,:,:))
      
      call check_egv_norm(eigvecs(:,:,:,1)) ! *uc%mass(1)) ! Check norm for qind=1
      ! They are normalized to 1; they are not divided by the mass
      
      call check(nf90_inq_dimid(ncid,'number_of_symmetry_operations',varid))
      call check(nf90_inquire_dimension(ncid,varid,dum_str,uc%nsym))
      
      call check(nf90_inq_varid(ncid,'primitive_vectors',varid))
      call check(nf90_get_var(ncid,varid,uc%prim_vects))

      ! TODO(Architecture): Move this property into the 'uc' crystal structure object (similar to uc%prim_vects) for consistency.
      allocate(Rsym_cart(3,3,uc%nsym))
      call check(nf90_inq_varid(ncid,'symrel_cart',varid))
      call check(nf90_get_var(ncid,varid,Rsym_cart))

      call check(nf90_inq_dimid(ncid,'number_of_atoms',varid))
      call check(nf90_inquire_dimension(ncid,varid,dum_str,na))

      allocate(atom_species(na))
      call check(nf90_inq_varid(ncid,'atom_species',varid))
      call check(nf90_get_var(ncid,varid,atom_species))
      
      call check(nf90_inq_dimid(ncid,'number_of_atom_species',varid))
      call check(nf90_inquire_dimension(ncid,varid,dum_str,number_of_atom_species))
      
      allocate(atomic_mass(number_of_atom_species))
      call check(nf90_inq_varid(ncid,'atomic_mass_units',varid))
      call check(nf90_get_var(ncid,varid,atomic_mass))

      ! TEST SYMMETRIES. Now define nqibz as the glob_nq value
      call check(nf90_inq_grp_ncid(ncid,'gqk_spin1',groupid)) 
      call check(nf90_inq_dimid(groupid,'glob_nq',varid))
      call check(nf90_inquire_dimension(groupid,varid,dum_str,nqibz))
      
    call check(nf90_close(ncid))
 
    
    ! Set uc variables
    uc%volume = lo_determ(uc%prim_vects)
    uc%na = na
    allocate(uc%mass(na))
    do i=1,na
        uc%mass(i) = atomic_mass(atom_species(i))*lj_atomic_mass_unit
    enddo
    
    ! Rotate to reduced coordinates and divide by sqrt(2Mw)
    inv_vects = invert3x3matrix(uc%prim_vects)
    do atom=1,na
    do mode=1,natom3
    do iq=1,nqibz
        if (qfreqs(mode,iq) > lo_freqtol ) eigvecs(:,atom,mode,iq) = matmul(inv_vects,eigvecs(:,atom,mode,iq))/sqrt(2.0_dp*uc%mass(atom)*qfreqs(mode,iq))
    enddo
    enddo
    enddo
      
       
end subroutine read_things

subroutine read_rho(ngx,ngy,ngz,rho)

    integer, intent(in) :: ngx, ngy, ngz
    real(dp), dimension(:,:,:,:,:), allocatable :: temp
    real(dp), dimension(:,:,:), allocatable, intent(out) :: rho

    integer :: ncid, varid

    allocate(temp(1,ngx,ngy,ngz,1))
    call check(nf90_open(trim(den_file), nf90_nowrite, ncid))
      call check(nf90_inq_varid(ncid,'density',varid))
      call check(nf90_get_var(ncid,varid,temp))
    call check(nf90_close(ncid))

    allocate(rho(ngx,ngy,ngz))
    rho = temp(1,:,:,:,1)

end subroutine read_rho


! INPUT OPTIONS: Which type of symmetries and if to go through the density or not
! NOTE: sigma has to be in eV
subroutine read_input_var(intensity_only, parallel, plot_charge_density, sigma, nband)
    
    logical, intent(inout) :: intensity_only, parallel, plot_charge_density
    real(dp), intent(inout) :: sigma
    integer, intent(inout) :: nband
    
    integer :: ios, iunit
    
    ! Define the namelist using module variables
    namelist /input_vars/ intensity_only, parallel, plot_charge_density, sigma, nband, &
                          gstore_file, wfk_file, eig_file, den_file
    
    ! Default values
    gstore_file = 'runo_GSTORE.nc'
    wfk_file = 'runo_WFK.nc'
    eig_file = 'runo_EIG.nc'
    den_file = 'runo_DEN.nc'
    
    iunit = 10
    open(iunit, file='input_var.txt', status='old', iostat=ios)
    if (ios /= 0) then
        write(*,*) 'Could not find input_var.txt, using default values.'
        sigma = sigma / lo_Hartree_to_eV
        return
    endif
    
    ! Read the namelist
    read(iunit, nml=input_vars, iostat=ios)
    if (ios /= 0) then
        write(*,*) 'Warning: Error parsing namelist /input_vars/ in input_var.txt'
    endif
    
    close(iunit)
    
    ! Unit conversion
    sigma = sigma / lo_Hartree_to_eV
    
end subroutine read_input_var


end module
