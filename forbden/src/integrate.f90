!#include "precompilerdefinitions"
module integrate
    
    use constants
    use options
    use io, only: read_rho
    use types_and_functions ! lj_crystalstructure, lj_electron_dispersions
    use krank_JP
    use io
    
    use netcdf

    implicit none

    ! Comment these two lines and just make everything public
    private
    public :: lj_deltarho, get_V_times_u, derivative_of_7, charge_density_plots, fourier_transform, test_symmetries, test_symmetries_Vu, test_symmetries_psiVu, test_symmetries_rho, test_denom, test_denVu,test_WFdenVu, test_WF_WFsym, DW_factor

     
    ! Hold all the information and terms regarding deltarho
    type lj_deltarho
        ! Dimensions of grid
        integer :: ngx=-lo_hugeint
        integer :: ngy=-lo_hugeint
        integer :: ngz=-lo_hugeint
        ! Smearing parameter
        real(dp) :: sigma=-lo_huge

        ! For every q I will need the matrix elements at q=0. This is a convenient place to store them
        complex(dp), dimension(:,:,:,:,:), allocatable :: matrixelements_gamma

        ! number of temperatures
        integer :: ntemp=-lo_hugeint
        ! number of valence (occupied) bands
        integer :: nvalence=-lo_hugeint
        ! list of temperatures
        real(dp), dimension(:), allocatable :: temperatures ! TODO(Cleanup): Check if the temperatures array is still actively used.

        ! T-dependent charge densities
        real(dp), dimension(:,:,:,:), allocatable :: deltarho
      
        ! Add intensities
        complex(dp), dimension(:), allocatable :: struct_fact
        real(dp), dimension(:), allocatable :: intensities ! Intermediate step is structure factor, which can be complex
        
        contains
            !> allocate arrays and set to zero
            procedure :: init
            !> Does final loops of integral
            procedure :: get_int_den
            !> add things up for a single q-point
            procedure :: addq
            
      end type lj_deltarho
    
contains


!> initialize delta-rho with things that are needed for all q-points
subroutine init(dr,uc,ngx,ngy,ngz,nband,nvalence,nkpt,sigma,filename,temperatures,intensity_only)
    !> delta-density
    class(lj_deltarho), intent(out) :: dr
    !> crystal structure
    class(lj_crystalstructure),intent(in) :: uc
    !> grid density
    integer, intent(in) :: ngx,ngy,ngz
    !> number of bands
    integer, intent(in) :: nband
    !> Number of valence bands
    integer, intent(in) :: nvalence
    !> Number of k-points
    integer, intent(in) :: nkpt
    !> smearing parameter
    real(dp), intent(in) :: sigma
    !> filename where to grab the matrix elements at q=0
      character(len=*), intent(in) :: filename
    !> list of temperatures
    real(dp), dimension(:), allocatable, intent(in) :: temperatures

    real(dp), dimension(:,:,:,:,:,:), allocatable :: temp_matrixelements
    integer :: band1,band2,atom,dir
    integer :: ncid,varid,groupid
    integer, dimension(6) :: start, count
    
    logical, intent(in) :: intensity_only
    
    
    ! Set the grid dimensions
    dr%ngx=ngx
    dr%ngy=ngy
    dr%ngz=ngz
    ! smearing parameter
    dr%sigma=sigma ! TODO(Architecture): Retrieve sigma directly from opts%sigma instead of passing it. Add Kv parameter as well.
    dr%nvalence=nvalence

    ! Get matrix elements at Gamma
    call check(nf90_open(filename, nf90_nowrite, ncid))
          call check(nf90_inq_grp_ncid(ncid,'gqk_spin1',groupid))
          call check(nf90_inq_varid(groupid,'gvals',varid))
          allocate(temp_matrixelements(2,nband,nband,uc%na*3,nkpt,1))
          start = (/1,1,1,1,1,1/) ! Last index is qind
          count = (/2,nband,nband,uc%na*3,nkpt,1/)
          write(*,*) 'nband, nkpt: ', nband, nkpt
          write(*,*)
          call check(nf90_get_var(groupid,varid,temp_matrixelements,start=start,count=count))
     call check(nf90_close(ncid))

    ! Build complex matrix elements at Gamma
    allocate(dr%matrixelements_gamma(3,uc%na,nband,nband,nkpt)) 
    do band2=1,nband
       do band1=1,nband
          do atom=1,uc%na
             do dir=1,3
                dr%matrixelements_gamma(dir,atom,band1,band2,:)= dcmplx(temp_matrixelements(1,band1,band2,(atom-1)*3+dir,:,1),temp_matrixelements(2,band1,band2,(atom-1)*3+dir ,:,1))
             enddo
          enddo
       enddo
    enddo

    
    !Store the list of temperatures and initiate intensities
    dr%ntemp=size(temperatures)
    allocate(dr%temperatures(dr%ntemp))
    allocate(dr%struct_fact(dr%ntemp))
    allocate(dr%intensities(dr%ntemp))
    dr%temperatures=temperatures
    dr%struct_fact=0.0_dp
    dr%intensities=0.0_dp
    write(*,*) 'dr%temperatures: ', dr%temperatures
    
    ! Space for T-dependent delta-charges
    if  ( .not. intensity_only) then
        allocate(dr%deltarho( dr%ngx,dr%ngy,dr%ngz,dr%ntemp ))
        dr%deltarho=0.0_dp
    endif
        
end subroutine init


! Get intensity and maybe density as well
subroutine get_int_den(dr,uc,edr,nqibz,kvectors,qvectors,qweights,qfreqs,rvectors,WF_recip,WF_real,intensity_only,Rsym_cart,eigvecs,deltarho,parallel)

    ! Maybe order a little the following variables
    class(lj_deltarho), intent(inout) :: dr 
    type(lj_crystalstructure), intent(in) :: uc
    type(lj_electron_dispersions), intent(in) :: edr
    integer, intent(in) :: nqibz
    real(dp), dimension(:), intent(in) :: qweights
    real(dp), dimension(:,:), intent(in) :: kvectors, qvectors
    real(dp), dimension(:,:), intent(in) :: rvectors
    complex(dp), dimension(:,:,:), intent(in) :: WF_recip
    complex(dp), dimension(:,:,:,:,:), intent(in) :: WF_real
    logical, intent(in) :: intensity_only
    real(dp), dimension(:,:,:), intent(in) :: Rsym_cart
    complex(dp), dimension(:,:,:,:), intent(in) :: eigvecs
    real(dp), dimension(:,:,:,:), allocatable, intent(out) :: deltarho
    logical, intent(in) :: parallel
    
    integer, dimension(:,:,:), allocatable :: G_red
    integer, dimension(3) :: kg_shifted
    integer, dimension(3) :: RKvec 
    complex(dp), dimension(:,:,:,:), allocatable :: tprefactor1to6
    complex(dp), dimension(:,:,:,:,:), allocatable :: tprefactor7
    real(dp), dimension(:,:), allocatable :: qfreqs, energies
    real(dp), dimension(:,:,:), allocatable :: Rred_recip, Rred_real
    real(dp), dimension(3,3) :: recip_vects, inv_prim_vects
    complex(dp), dimension(:), allocatable :: deltarho_FT
    type(krank_t) :: krank
    real(dp), dimension(3) :: RK, RK_red, KXray ! QUESTION: If KXray is not an integer, not sure if the result is meaningul.
    integer, dimension(3) :: rnew
    integer :: iR, ik, iT, band1, band2, iG, dir, qind, ncid, varid
    real(dp) :: t0

    integer :: nG, nG_fake, iG_shifted, map_shifted ! Recip
    integer :: nG1_max, nG1_min, nG2_max, nG2_min, nG3_max, nG3_min ! Recip
    integer :: size_inv ! Recip
    integer :: i, j, k, kpt ! Real?
    
    ! TODO: Move KXray configuration into the input file for flexibility.
    KXray = (/2.0_dp,2.0_dp,2.0_dp/) 
    
    nG = size(WF_recip,dim=1)
    nG_fake = nG ! Test with smaller nG

    ! TODO(Architecture): Consider defining edr%energies earlier in the workflow to avoid redundancy here.
    allocate(energies(edr%nband,edr%nk_tot))
    energies = edr%energies

    ! Do sum over q of wprefactor. q-normalization is included later in qweights
    call get_krank(trim(gstore_file), edr%nk_tot, kvectors, krank)
    allocate(tprefactor1to6(edr%nband,edr%nband,edr%nk_tot,dr%ntemp))
    allocate(tprefactor7(3,edr%nband,edr%nband,edr%nk_tot,dr%ntemp))
    tprefactor1to6 = 0.0_dp
    tprefactor7 = 0.0_dp
    t0 = walltime()

    
    !call omp_set_num_threads(max_threads)

    !$omp parallel do default(shared) private(qind) reduction(+:tprefactor1to6, tprefactor7) if (parallel) ! PARALLELIZE START
    do qind=1,nqibz
        call dr%addq(uc,edr,kvectors,energies,qvectors(:,qind),qweights(qind),qfreqs(:,qind),eigvecs(:,:,:,qind),trim(gstore_file),qind,krank,tprefactor1to6,tprefactor7) ! TODO(Refactor): Remove 'energies' argument since it is already contained within 'edr'.
    enddo
    !$omp end parallel do ! PARALLELIZE END
    

    write(*,*) ''
    write(*,*) 'Time of sum over qind: ', tochar((walltime() - t0)/60.0)
    
    ! First, get reduced coordinates kg_shifted of planewaves
    ! TODO(Optimization): Move this block inside the 'intensity_only' condition to prevent unnecessary execution during real-space calculations.
    ! We call build_WF_real in main, and there we use G_red
    allocate(G_red(3,nG,edr%nk_tot)) 
    call check(nf90_open(trim(wfk_file), nf90_nowrite, ncid))
          call check(nf90_inq_varid(ncid,'reduced_coordinates_of_plane_waves',varid))
          call check(nf90_get_var(ncid,varid,G_red))
    call check(nf90_close(ncid))


    
    if (intensity_only) then
    !#######################################################################################################
    ! INTENSITY ONLY
    intensity: block
    complex(dp), dimension(:,:,:,:), allocatable :: c2R
    complex(dp), dimension(:,:,:), allocatable :: c2tilde
    complex(dp), dimension(:,:,:,:), allocatable :: c2tilde7
    complex(dp), dimension(:), allocatable :: structfact1to6, structfact7, structfact1to6_cc, structfact7_cc
    complex(dp), dimension(:,:,:), allocatable :: c1timesc2, c1timesc2_cc
    complex(dp), dimension(:,:,:,:), allocatable :: c1timesc2_7, c1timesc2_7_cc
    integer, dimension(:,:), allocatable :: map_G, inverse_map_G

    
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! START c2R
    ! DETERMINE c2R (that is, WF coefficients with shifted G by R^{-1}K )
    t0=walltime()
    ! Second, define a hash function to find shifted G faster
    ! Get highest value
    nG1_max = maxval(G_red(1,:,:))
    nG2_max = maxval(G_red(2,:,:))
    nG3_max = maxval(G_red(3,:,:))
    ! Remove undefined kg values to find the minimum
    ! NOTE(Algorithm): Consider bounding values between an arbitrary range (e.g., -100 to 100). Need to ensure the minimum value selection remains robust.
    do ik=1,edr%nk_tot
    do iG=1,nG
        if (G_red(1,iG,ik)<-100)  G_red(:,iG,ik)=(/200,200,200/)
    enddo
    enddo
    ! Get lowest value. Because of symmmetry I guess the min and max values will be the same (since we are doing it for all k). It would be different if we did one for each k
    ! Defining nGi_min/max for all k simplifies the procedure
    nG1_min = minval(G_red(1,:,:))
    nG2_min = minval(G_red(2,:,:))
    nG3_min = minval(G_red(3,:,:))
    ! Define map_G, which is a hash from 1 to some maximum value. map_G for a given ik doesn't cover all values in the range
    allocate(map_G(edr%nk_tot,nG))
    map_G = 0
    do ik=1,edr%nk_tot
    do iG = 1, nG
        if (G_red(1,iG,ik) < 100) map_G(ik,iG) = 1 + (G_red(1,iG,ik) - nG1_min) + (G_red(2,iG,ik) - nG2_min)*( nG1_max-nG1_min+1 ) + (G_red(3,iG,ik) - nG3_min)*( nG1_max-nG1_min+1 )*( nG2_max-nG2_min+1 ) ! For each ik, there's a different map that gives a (1D) index for each G
    enddo
    enddo
    ! Define inverse_map_G
    size_inv = maxval(map_G)
    allocate(inverse_map_G(edr%nk_tot,size_inv))
    inverse_map_G = 0
    do ik=1,edr%nk_tot
    do iG = 1, nG
        if (G_red(1,iG,ik) < 100) inverse_map_G(ik,map_G(ik,iG)) = iG ! Think of mapG_ik(iG): different function for each k, and also an inverse inverse_mapG_ik for each k, so inverse_map_G_ik(map_G_ik(iG)) = iG
    enddo
    enddo

    ! TODO(Architecture): Encapsulate rotation properties (Rsym_cart, nsym, prim_vects) within the 'uc' structure.
    ! Build reciprocal lattice vectors
    recip_vects = transpose(invert3x3matrix(uc%prim_vects)) ! Reciprocal lattice vectors as columns. 2*pi missing, which we add later when doing the FT
    ! Build symmetry operations in reciprocal space
    allocate(Rred_recip(3,3,uc%nsym))
    do iR=1,uc%nsym
        Rred_recip(:,:,iR) = matmul(transpose(uc%prim_vects),matmul(Rsym_cart(:,:,iR),recip_vects)) ! transpose(prim_vects) is the same as the inverse of recip_vects. This part would still work with an extra 2pi in recip_vects (then in this case we would need inverse(recip_vects, or add by hand also a 1/2pi...) 
    enddo
    

    ! Finally determine c2R
    allocate(c2R(uc%nsym,nG,edr%nband,edr%nk_tot))
    c2R = 0.0_dp  
    do iR=1,uc%nsym
        RKvec =  nint(matmul(Rred_recip(:,:,iR),KXray)) ! nint important, to avoid truncation if rounding is done automatically when donig some later operation with integers
        do ik=1,edr%nk_tot
        do iG = 1, nG
            kg_shifted = G_red(:,iG,ik) + RKvec ! Using Abinit's convention with k+G in exponent, results in a + here
            ! TODO(Naming): Rename 'kg_shifted' to 'G_Kshifted' for improved clarity.
            if (kg_shifted(1) < 100) then ! Avoid undefined values, which now have a value of 200
                map_shifted = 1 + (kg_shifted(1) - nG1_min) + (kg_shifted(2) - nG2_min)*( nG1_max-nG1_min+1 ) + (kg_shifted(3) - nG3_min)*( nG1_max-nG1_min+1 )*( nG2_max-nG2_min+1 )
                if ( (0 < map_shifted) .and.  (map_shifted <= size_inv) ) then ! for inverse_map to be well defined
                    iG_shifted = inverse_map_G(ik,map_shifted) ! inverse_map_G hash has "holes". map_shifted can be in the range but not correspond to any of the original Gs for a given k
                    if (iG_shifted > 0) c2R(iR,iG,:,ik) = WF_recip(iG_shifted,:,ik) ! if iG_shifted = 0, c2R should stay 0, because an inverse_map_G of 0 means the inverse map was not defined, which means that for that ik, iG the coefficient is 0 (it's not one of the original coefficients; for a given ik, not all iG are present)
                endif
            endif
        enddo
        enddo
    enddo
    
    write(*,*) 'Getting c2R took: ', tochar(walltime()-t0), ' s'
    
    ! Take c.c, since c2R only appears in the deltarho expression with the c.c.
    c2R = conjg(c2R)
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!! END c2R

    
    ! SUM OVER ROTATIONS c2R   
    t0 = walltime()
    allocate(c2tilde(nG,edr%nband,edr%nk_tot))         
    allocate(c2tilde7(3,nG,edr%nband,edr%nk_tot)) 
    c2tilde = 0.0_dp
    c2tilde7 = 0.0_dp
    !$omp parallel do default(shared) private(RK_red, RK, dir) reduction(+: c2tilde) reduction(+: c2tilde7) if (parallel)! PARALLEL START
    do iR=1,uc%nsym                                                          
        ! Terms 1 to 6
        c2tilde = c2tilde + c2R(iR,:,:,:)
        ! Term 7
        RK_red = matmul(Rred_recip(:,:,iR),KXray) 
        RK = 2.0_dp*lo_pi*matmul(recip_vects, RK_red)
        do dir=1,3
            !c2tilde7(dir,:,:,:) = c2tilde7(dir,:,:,:) - lo_imag*RK(dir)*c2R(iR,:,:,:)  ! OLD: wrong, used Cartesian K_dir instead of reduced 2pi*K_red_dir
            c2tilde7(dir,:,:,:) = c2tilde7(dir,:,:,:) - lo_imag*2.0_dp*lo_pi*RK_red(dir)*c2R(iR,:,:,:)    
        enddo
    enddo
    !$omp end parallel do ! PARALLEL END
    
      
    ! NORMALIZATION FACTOR 1 (we don't call fourier_transform in the reciprocal method, so there is a volume factor but not a 1/N. I mean, the analytical expression has a V in the result)
    c2tilde = c2tilde*uc%volume 
    c2tilde7 = c2tilde7*uc%volume
    write(*,*) 'Time of rotations part: ', tochar((walltime() - t0)/60.0)

    
    ! SUM OVER iG FIRST
    t0 = walltime()
    allocate(c1timesc2(edr%nband,edr%nband,edr%nk_tot))
    allocate(c1timesc2_7(3,edr%nband,edr%nband,edr%nk_tot))
    allocate(c1timesc2_cc(edr%nband,edr%nband,edr%nk_tot))
    allocate(c1timesc2_7_cc(3,edr%nband,edr%nband,edr%nk_tot))
    c1timesc2 = 0.0_dp
    c1timesc2_cc = 0.0_dp
    c1timesc2_7 = 0.0_dp
    c1timesc2_7_cc = 0.0_dp
    !$omp parallel do default(shared) private(band1, band2, dir) schedule(static) collapse(2) if (parallel) ! PARALLEL START
    do band1=1,edr%nband
    do band2=1,edr%nband
        ! Remember the c.c. is before doing the FT. That's why we just have to change n <--> n'
        c1timesc2(band2,band1,:) = sum(WF_recip(:,band1,:)*c2tilde(:,band2,:),dim=1)
        c1timesc2_cc(band2,band1,:) = sum(WF_recip(:,band2,:)*c2tilde(:,band1,:),dim=1)       
        do dir=1,3
        c1timesc2_7(dir,band2,band1,:) = sum(WF_recip(:,band1,:)*c2tilde7(dir,:,band2,:),dim=1)
        c1timesc2_7_cc(dir,band2,band1,:) = sum(WF_recip(:,band2,:)*c2tilde7(dir,:,band1,:),dim=1)
        enddo
    enddo
    enddo
    !$omp end parallel do ! PARALLEL END
    write(*,*) 'Time of sum over iG (includes loops over band1, band2): ', tochar((walltime() - t0)/60.0)
    
    
    ! FINAL SUMS over band2, band1, kpoint, ALSO LOOP OVER iT
    t0 = walltime()
    allocate(structfact1to6(dr%ntemp))
    allocate(structfact7(dr%ntemp))
    allocate(structfact1to6_cc(dr%ntemp))
    allocate(structfact7_cc(dr%ntemp))
    structfact1to6 = 0.0_dp
    structfact7 = 0.0_dp
    structfact1to6_cc = 0.0_dp
    structfact7_cc = 0.0_dp
    !$omp parallel do default(shared) private(iT) if (parallel) ! PARALLEL START
    do iT=1,dr%ntemP
        structfact1to6(iT) =  sum(c1timesc2(:,:,:)*tprefactor1to6(:,:,:,iT)) 
        structfact7(iT)    =  sum(c1timesc2_7(:,:,:,:)*tprefactor7(:,:,:,:,iT))
        structfact1to6_cc(iT) =  sum(c1timesc2_cc(:,:,:)*conjg(tprefactor1to6(:,:,:,iT)))
        structfact7_cc(iT)    =  sum(c1timesc2_7_cc(:,:,:,:)*conjg(tprefactor7(:,:,:,:,iT)))
    enddo
    !$omp end parallel do ! PARALLEL END
    write(*,*) 'Time of sum over band1, band2, kpt and loop over iT: ', tochar((walltime() - t0)/60.0)

    ! NORMALIZATION FACTOR 2, 4  and 5
    structfact1to6 = 2.0_dp*structfact1to6/edr%nk_tot/uc%volume
    structfact7 = 2.0_dp*structfact7/edr%nk_tot/uc%volume
    structfact1to6_cc = 2.0_dp*structfact1to6_cc/edr%nk_tot/uc%volume
    structfact7_cc = 2.0_dp*structfact7_cc/edr%nk_tot/uc%volume
        
    ! Finally, add up the partial structure factors (the cc correspond to NORMALIZATION FACTOR 6)
    dr%struct_fact =  structfact1to6 + structfact7 +&
                      structfact1to6_cc + structfact7_cc ! @@ RESTORE to default is *0 with structfact7
    
    end block intensity
    ! END INTENSITY ONLY
    !#######################################################################################################


    
    else
    !#######################################################################################################
    ! REAL SPACE case
    density: block            
    complex(dp), dimension(:,:,:,:,:), allocatable :: temp1to6_RAM
    complex(dp), dimension(:,:,:,:,:,:), allocatable :: temp7_RAM
    real(dp), dimension(:,:,:,:), allocatable :: deltarho_qkr, deltarhoR
    real(dp), dimension(:,:,:,:), allocatable :: deltarho1to6
    real(dp), dimension(:,:,:,:,:), allocatable :: predeltarho7
    real(dp), dimension(:,:,:,:), allocatable :: deltarho7        
    integer :: ix
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! OPTION 1: More RAM
    !write(*,*) 'w1'
    !lo_allocate(temp1to6(dr%ngx,dr%ngy,dr%ngz,edr%nband,edr%nk_tot,dr%ntemp))
    !lo_allocate(temp7(dr%ngx,dr%ngy,dr%ngz,edr%nband,edr%nk_tot,dr%ntemp,3))
    !write(*,*) 'w2'
    !do iT=1,dr%ntemp
    !do kpt=1,edr%nk_tot
    !do band2=1,edr%nband
    !do band1=1,edr%nband        
    !    temp1to6(:,:,:,band2,kpt,iT) = WF_real(:,:,:,band1,kpt)*tprefactor1to6(band1,band2,kpt,iT)
    !    do dir=1,3
    !    temp7(:,:,:,band2,kpt,iT,dir) = WF_real(:,:,:,band1,kpt)*tprefactor7(dir,band1,band2,kpt,iT)
    !    enddo        
    !    ! WF_prod(:,:,:,band1,band2,kpt) = WF_real(:,:,:,band1,kpt)*conjg(WF_real(:,:,:,band2,kpt)) is larger
    !! because band2 is larger than iT. So the current order should be better
    !enddo
    !enddo
    !enddo
    !enddo
    !! Sum over band2 and kpt
    !write(*,*) 'w3'
    !lo_allocate(deltarho1to6(dr%ngx,dr%ngy,dr%ngz,dr%ntemp))
    !lo_allocate(predeltarho7(3,dr%ngx,dr%ngy,dr%ngz,dr%ntemp))
    !do iT=1,dr%ntemp
    !    ! temp1to6(nG,edr%nband,edr%nk_tot,dr%ntemp)
    !    ! WF_real(:,:,:,band1,kpt)
    !    deltarho1to6(:,:,:,iT) = sum(sum(conjg(WF_real(:,:,:,:,:))*temp1to6(:,:,:,:,:,iT),dim=5),dim=4)
    !    do dir=1,3
    !    predeltarho7(dir,:,:,:,iT) = sum(sum(conjg(WF_real(:,:,:,:,:))*temp7(:,:,:,:,:,iT,dir),dim=5),dim=4)
    !    enddo
    !enddo
    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!11

    

    !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
    ! OPTION 2: Less RAM Maybe Option 1 is faster with default fortran stuff
    ! But if we parallelize, maybe it matters less
    
    allocate(temp1to6_RAM(dr%ngy,dr%ngz,edr%nband,edr%nk_tot,dr%ntemp))
    allocate(temp7_RAM(dr%ngy,dr%ngz,edr%nband,edr%nk_tot,dr%ntemp,3))
    allocate(deltarho1to6(dr%ngx,dr%ngy,dr%ngz,dr%ntemp))
    allocate(predeltarho7(3,dr%ngx,dr%ngy,dr%ngz,dr%ntemp))
    deltarho1to6 = 0.0_dp
    predeltarho7 = 0.0_dp
    
    write(*,*) 'Start with the real space part WF*WF*prefact'
    t0 = walltime()
    
    ! ONE ix COMPONENT AT A TIME 
    ! TODO(Performance): Implement OpenMP parallelization for this section. Investigate parallelizing across 'k' points as it provides a larger workload surface.
    !!$OMP PARALLEL DO DEFAULT(SHARED) PRIVATE(ix, temp1to6_RAM, temp7_RAM, t0, iT, kpt, band1, band2, dir)
    do ix=1,dr%ngx
        temp1to6_RAM = 0.0_dp
        temp7_RAM = 0.0_dp

        ! TODO(Optimization): Investigate if performing the product with conjg(WF_real) and band2 first improves memory access patterns or performance.
        ! First block of loops
        do iT=1,dr%ntemp
            do kpt=1,edr%nk_tot
                do band1=1,edr%nband
                    do band2=1,edr%nband
                        temp1to6_RAM(:,:,band2,kpt,iT) = temp1to6_RAM(:,:,band2,kpt,iT) + WF_real(ix,:,:,band1,kpt)*tprefactor1to6(band2,band1,kpt,iT) ! NOTE(Bug Fix): Corrected index in tprefactor. Had band1 instead of band2
                        do dir=1,3
                            temp7_RAM(:,:,band2,kpt,iT,dir) = temp7_RAM(:,:,band2,kpt,iT,dir) + WF_real(ix,:,:,band1,kpt)*tprefactor7(dir,band2,band1,kpt,iT)
                        enddo ! dir
                        ! WF_prod(:,:,:,band1,band2,kpt) = WF_real(:,:,:,band1,kpt)*conjg(WF_real(:,:,:,band2,kpt)) is larger because band2 is larger than iT. So the current order should be better
                    enddo ! band2
                enddo ! band1
            enddo ! kpt
        enddo ! iT
        write(*,*) 'Time to do first piece: ', tochar((walltime() - t0)/60.0), ' min'
        
        ! Second block of loops. Sum over band2 and kpt. ix, iy, iz and iT remain
        t0 = walltime()
        do iT=1,dr%ntemp
            ! OPTIMIZED VERSION (uncomment if you run out of memory or want to avoid nested sum() temporary arrays):
            !do kpt=1,edr%nk_tot
            !    do band2=1,edr%nband
            !        deltarho1to6(ix,:,:,iT) = deltarho1to6(ix,:,:,iT) + real(conjg(WF_real(ix,:,:,band2,kpt))*temp1to6_RAM(:,:,band2,kpt,iT))
            !        do dir=1,3
            !            predeltarho7(dir,ix,:,:,iT) = predeltarho7(dir,ix,:,:,iT) + real(conjg(WF_real(ix,:,:,band2,kpt))*temp7_RAM(:,:,band2,kpt,iT,dir))
            !        enddo
            !    enddo
            !enddo

            deltarho1to6(ix,:,:,iT) = sum(sum(conjg(WF_real(ix,:,:,:,:))*temp1to6_RAM(:,:,:,:,iT),dim=4),dim=3)
            do dir=1,3
                predeltarho7(dir,ix,:,:,iT) = sum(sum(conjg(WF_real(ix,:,:,:,:))*temp7_RAM(:,:,:,:,iT,dir),dim=4),dim=3)
            enddo
        enddo ! iT
        if (ix==1) write(*,*) 'Time to do second piece: ', tochar((walltime() - t0)/60.0), ' min'
        
    enddo ! ix loop
    !!$OMP END PARALLEL DO

    write(*,*) 'edr%nk_tot: ', edr%nk_tot
    ! NORMALIZATION FACTOR 2, 4 and 5
    deltarho1to6 = 2.0_dp*deltarho1to6/edr%nk_tot/uc%volume ! TODO(Type Safety): Verify if explicit real conversions (dble) are required for these integer divisions to prevent truncation.
    predeltarho7 = 2.0_dp*predeltarho7/edr%nk_tot/uc%volume
    write(*,*) 'Time to get deltarho1to6 and predeltarho7: ', tochar((walltime() - t0)/60.0)

    ! Derivative of term 7
    call derivative_of_7(uc,predeltarho7,deltarho7)
    
    ! Add up terms to get density (final in case no symmetries are applied)
    allocate(deltarho_qkr(dr%ngx,dr%ngy,dr%ngz,dr%ntemp))    
    deltarho_qkr = deltarho1to6 + deltarho7
    deallocate(deltarho1to6,deltarho7)
    
    ! Build rotations in reduced coordinates in real space
    inv_prim_vects = invert3x3matrix(uc%prim_vects)
    allocate(Rred_real(3,3,uc%nsym))
    do iR=1,uc%nsym
        Rred_real(:,:,iR) = matmul(inv_prim_vects,matmul(Rsym_cart(:,:,iR),uc%prim_vects))
    enddo
    
    ! Do rotations
    t0 = walltime()
    allocate(deltarhoR(dr%ngx,dr%ngy,dr%ngz,dr%ntemp))
    allocate(deltarho(dr%ngx,dr%ngy,dr%ngz,dr%ntemp))
    !deltarho_copy = deltarho_qkr
    deltarho = 0.0_dp
    !$omp parallel do default(shared) private(iR, k, j, i, rnew, deltarhoR) reduction(+: deltarho) schedule(static) if (parallel) ! PARALLEL START
    do iR=1,uc%nsym
        do k=1,dr%ngz
        do j=1,dr%ngy
        do i=1,dr%ngx
            rnew = nint(matmul(Rred_real(:,:,iR),(/i-1,j-1,k-1/)))
            rnew = (/ modp(rnew(1),dr%ngx), modp(rnew(2),dr%ngy), modp(rnew(3),dr%ngz) /) 
            deltarhoR(i,j,k,:) = deltarho_qkr(rnew(1)+1,rnew(2)+1,rnew(3)+1,:)
        enddo
        enddo
        enddo
        deltarho = deltarho + deltarhoR
    enddo
    !$omp end parallel do ! PARALLEL END
    write(*,*) 'Time to do rotations part: ', tochar((walltime() - t0)/60.0)

    ! Add complex conjugate NORMALIZATION FACTOR 6
    deltarho = 2.0_dp*deltarho

    
    ! Fourier transform
    t0 = walltime()
    allocate(deltarho_FT(dr%ntemp))
    do iT=1,dr%ntemp
        call fourier_transform(uc,KXray,deltarho(:,:,:,iT),rvectors,dr%ngx,dr%ngy,dr%ngz,deltarho_FT(iT)) ! NORMALIZATION FACTOR INSIDE
    enddo
    write(*,*) 'Time to do Fourier transform of deltarho: ', tochar((walltime() - t0)/60.0)
    
    dr%struct_fact =  deltarho_FT

    write(*,*) 'Obtained deltarho and the structure factor?'
    end block density
    ! END REAL SPACE
    !###################################
    endif ! Real space case
    
end subroutine get_int_den
    

!> Add everything up for one q-point
! TODO(Optimization, Low Priority): Calculate denominators (4, 5, 7), numerators (4, 7), and wfprefactors (4-7) outside this loop. The results can then be passed in as arguments to reduce redundant computation.
subroutine addq(dr,uc,edr,kvectors,energies,qvector,qweight,qfreq,eigvec,filename_ep,qind,krank,tprefactor1to6,tprefactor7)
    
    !> delta-density
    class(lj_deltarho), intent(inout) :: dr
    !> crystal structure
    type(lj_crystalstructure), intent(in) :: uc
    !> electron energies at k
    type(lj_electron_dispersions), intent(in) :: edr
    !> global list of k-vectors
    real(dp), dimension(:,:), intent(in) :: kvectors
    !> qvector
    real(dp), dimension(:), intent(in) :: qvector
    !> q-weight
    real(dp), intent(in) :: qweight
    !> Energies
    real(dp), dimension(:,:), intent(in) :: energies
    !> Frquencies at qind
    real(dp), dimension(:), intent(in) :: qfreq
    !> Eigenvectors/sqrqt(mass) at qind
    complex(dp), dimension(:,:,:), intent(in) :: eigvec
    !> table of indices to get that of k + q
    type(krank_t), intent(in) :: krank
    !> filename that holds k+q energies
    character(len=*), intent(in) :: filename_ep
    ! q index
    integer, intent(in) :: qind
    
    ! prefactor that depends on T instead of mode
    complex(dp), dimension(:,:,:,:), intent(inout) :: tprefactor1to6
    complex(dp), dimension(:,:,:,:,:), intent(inout) :: tprefactor7
    
    !type(lo_phonon_dispersions_qpoint) :: ompoint
    complex(dp), dimension(:,:,:,:), allocatable :: matrixelements1
    complex(dp), dimension(:,:,:,:,:), allocatable :: matrixelements3 ! matrixelements2
    complex(dp), dimension(:,:,:,:,:), allocatable :: nominator1,nominator4,nominator7
    real(dp), dimension(:,:,:,:), allocatable :: denominator1,denominator2,denominator4,denominator5
    real(dp), dimension(:,:,:), allocatable :: denominator7
    complex(dp), dimension(:,:,:,:), allocatable :: wfprefactor
    complex(dp), dimension(:,:,:,:), allocatable :: wfprefactor1,wfprefactor2,wfprefactor3
    complex(dp), dimension(:,:,:,:), allocatable :: wfprefactor4,wfprefactor5,wfprefactor6
    complex(dp), dimension(:,:,:,:,:), allocatable :: wfprefactor7
    real(dp) :: timer_total
    real(dp) :: t0,nBE
    integer :: mode,i
    
    timer_total=walltime()
    write(*,*) ''
    write(*,*) 'Computing qvector ',qind
    

    ! GET (AND TRANFORM) ELECTRON-PHONON MATRIX ELEMENTS, AND ENERGIES
    ! Grab the electron-phonon matrix elements at this point, and transform them
 
    ! TODO(Performance): The calculations for matrixelements2 and matrixelements3 are maybe inefficient becuase only the 1/sqrt(omega) depends on q? Consider extracting the invariant parts.
    ! get_Vtimesu_gamma can be the name of the other function.
    t0=walltime()
    call get_V_times_u(filename_ep,qind,uc,edr,qfreq(:),eigvec(:,:,:),dr%matrixelements_gamma,matrixelements1,matrixelements3) ! MEMORY: matrixelements2 -> nominator4, matrixelements3 -> nominator3
    write(*,*) '... got V*u/sqrt(2*mass*omega) ( ', tochar(walltime()-t0) ,'s)'


! GET THE FACTORS THAT MULTIPLY THE WAVEFUNCTIONS
integrationweight: block
    complex(dp), dimension(3) :: c7
    complex(dp) :: c1,c2,c3,c4,c5,c6
    real(dp) :: f0,f1,f2,f3,f4 !,t0
    real(dp), dimension(3) :: kplusq
    integer :: kpoint,band1,band2,band3,i_kplusq !  mode
    integer, dimension(:), allocatable :: list

    complex(dp), dimension(3,2) :: mat3, mat4, mat5, mat6, v0mode
    complex(dp) :: cnominator1, cnominator4, mat1, mat2
    real(dp) :: cdenominator1, cdenominator4
    
    !t0=walltime()

     
    !#############################################################################################
    ! BUILD DENOMINATORS
    !allocate(denominator1(edr%nband,edr%nband,edr%nband,edr%nk_tot))
    !allocate(denominator2(edr%nband,edr%nband,edr%nband,edr%nk_tot))
    !allocate(denominator4(edr%nband,edr%nband,edr%nband,edr%nk_tot))
    !allocate(denominator5(edr%nband,edr%nband,edr%nband,edr%nk_tot))
    !allocate(denominator7(edr%nband,edr%nband,edr%nk_tot))
    !denominator1=0.0_dp
    !denominator2=0.0_dp
    !denominator4=0.0_dp
    !denominator5=0.0_dp
    !denominator7=0.0_dp
    !
    !
    !do kpoint=1,edr%nk_tot
    !    kplusq = kvectors(:,kpoint) + qvector ! RESTORE
    !    !kplusq = kvectors(:,kpoint) - qvector ! CANCEL
    !    i_kplusq = krank_get_index(krank, kplusq)
    !            
    !    do band1=1,edr%nband
    !        do band2=1,edr%nband
    !            do band3=1,edr%nband
    !                f0=energies(band3,i_kplusq)-energies(band1,kpoint) ! Term1, -Term2, -Term3
    !                f1=energies(band3,i_kplusq)-energies(band2,kpoint) ! Term1
    !                f2=energies(band1,kpoint)-energies(band2,kpoint) ! Term2, Term5, -Term7
    !                f3=energies(band3,kpoint)-energies(band1,kpoint) ! Term4, -Term5, -Term6
    !                f4=energies(band3,kpoint)-energies(band2,kpoint) ! Term4   
    !
    !                denominator1(band3,band2,band1,kpoint)=real(1.0_dp/(f0+lo_imag*dr%sigma))*real(1.0_dp/(f1+lo_imag*dr%sigma))
    !                denominator2(band3,band2,band1,kpoint)=real(1.0_dp/(f2+lo_imag*dr%sigma))*real(1.0_dp/(-f0+lo_imag*dr%sigma))
    !                !denominator3 is denominator1 with band2=band1...or the same, with delta_nn'
    !                denominator4(band3,band2,band1,kpoint)=real(1.0_dp/(f3+lo_imag*dr%sigma))*real(1.0_dp/(f4+lo_imag*dr%sigma)) 
    !                denominator5(band3,band2,band1,kpoint)=real(1.0_dp/(f2+lo_imag*dr%sigma))*real(1.0_dp/(-f3+lo_imag*dr%sigma))
    !                !denominator6 is denominator4 with band2=band1
    !            enddo ! band3
    !
    !            denominator7(band2,band1,kpoint)=real(1.0_dp/(-f2+lo_imag*dr%sigma))
    !
    !        enddo ! band2
    !    enddo ! band1
    !enddo ! kpoint
    !
    !write(*,*) '... got denominators ( ', tochar(walltime()-t0) ,'s)'        
    
    ! BUILD NUMERATORS
    !allocate(nominator1(edr%nband,edr%nband,edr%nband,edr%nk_tot,uc%na*3))
    !allocate(nominator4(edr%nband,edr%nband,edr%nband,edr%nk_tot,uc%na*3))
    allocate(nominator7(edr%nband,edr%nband,edr%nk_tot,uc%na*3,3))
    !nominator1=0.0_dp
    !nominator4=0.0_dp
    !nominator7=0.0_dp
    !
    !do band1=1,edr%nband
    !do band2=1,edr%nband   
    !    nominator1(:,band2,band1,:,:)=conjg(matrixelements1(:,band1,:,:))*matrixelements1(:,band2,:,:)
    !enddo
    !enddo
    !nominator4 = matrixelements2
    nominator7 = matrixelements3
    !deallocate(matrixelements2,matrixelements3)
    !
    !write(*,*) '... got nominators ( ', tochar(walltime()-t0) ,'s)'
    !#############################################################################################
    
    t0=walltime()        
    ! BUILD WFPREFACTORS, from numerators and denominators
    allocate(wfprefactor1(edr%nband,edr%nband,edr%nk_tot,uc%na*3))
    allocate(wfprefactor2(edr%nband,edr%nband,edr%nk_tot,uc%na*3))
    allocate(wfprefactor3(edr%nband,edr%nband,edr%nk_tot,uc%na*3))
    allocate(wfprefactor4(edr%nband,edr%nband,edr%nk_tot,uc%na*3))
    allocate(wfprefactor5(edr%nband,edr%nband,edr%nk_tot,uc%na*3))     
    allocate(wfprefactor6(edr%nband,edr%nband,edr%nk_tot,uc%na*3))
    allocate(wfprefactor7(3,edr%nband,edr%nband,edr%nk_tot,uc%na*3))

    wfprefactor1 = 0.0_dp
    wfprefactor2 = 0.0_dp
    wfprefactor3 = 0.0_dp
    wfprefactor4 = 0.0_dp
    wfprefactor5 = 0.0_dp
    wfprefactor6 = 0.0_dp
    wfprefactor7 = 0.0_dp


    !#############################################################################################################################
    ! REPLACE wfprefactor DETERMINATION WITH MEMORY EFFICIENT PART (although probably slower)
    ! Here we determine denominators and nominators on the fly; do not store an array
    do kpoint=1,edr%nk_tot
        kplusq = kvectors(:,kpoint) + qvector 
        !kplusq = kvectors(:,kpoint) - qvector ! CANCEL
        i_kplusq = krank_get_index(krank, kplusq)
        do band1=1,edr%nband
        do band2=1,edr%nband
                
            f2=energies(band1,kpoint)-energies(band2,kpoint) ! Term2, Term5, Term7

            do band3=1,edr%nband ! The wavefunctions don't depend on n''=band3.

                ! As inefficient as before
                f0=energies(band3,i_kplusq)-energies(band1,kpoint) ! Term1, -Term2, -Term3
                f1=energies(band3,i_kplusq)-energies(band2,kpoint) ! Term1
                !f2=energies(band1,kpoint)-energies(band2,kpoint) ! Term2, Term5, Term7
                f3=energies(band3,kpoint)-energies(band1,kpoint) ! Term4, -Term5, -Term6
                f4=energies(band3,kpoint)-energies(band2,kpoint) ! Term4   

                ! Denominators
                cdenominator1 = f_denominator1(f0,f1,dr%sigma)
                cdenominator4 = f_denominator4(f3,f4,dr%sigma)
                
                ! Elements at gamma
                mat3 = dr%matrixelements_gamma(:,:,band3,band1,kpoint)
                mat4 = dr%matrixelements_gamma(:,:,band3,band2,kpoint)
                mat5 = dr%matrixelements_gamma(:,:,band2,band3,kpoint) ! Just cc of mat4
                mat6 = dr%matrixelements_gamma(:,:,band1,band3,kpoint) ! Just cc of mat3
                
                ! Just assigning a name, no issue here I would say
                do mode=1,uc%na*3
                    if (qfreq(mode) .lt. lo_freqtol) cycle ! NEW      
                ! Just assigning a name for mat1 to 6, not too inefficient I guess
                    mat1 = matrixelements1(band3,band1,kpoint,mode)
                    mat2 = matrixelements1(band3,band2,kpoint,mode)
                    v0mode = eigvec(:,:,mode)
                    
                    ! Just to avoid calculating them twice
                    if (band3 <= dr%nvalence .or. band1 <= dr%nvalence) then
                        cnominator1 = f_nominator1(mat1,mat2) ! Already has the normalization in matrixelements1
                        cnominator4 = f_nominator4(mat3,mat4,mat5,mat6,v0mode,uc%na)
                    endif
                    
                    
                    ! Define here stuff that enters into f_nominator1, f_denominator1 etc
                    if (band3 <= dr%nvalence) wfprefactor1(band2,band1,kpoint,mode) = wfprefactor1(band2,band1,kpoint,mode) &
                         + 0.5_dp*cdenominator1*cnominator1
                    if (band1 <= dr%nvalence) wfprefactor2(band2,band1,kpoint,mode) = wfprefactor2(band2,band1,kpoint,mode) &
                         + f_denominator2(f2,f0,dr%sigma)*cnominator1
                    !if (band1==band2 .and. band3<=4 ) wfprefactor3(band2,band1,kpoint,mode) = wfprefactor3(band2,band1,kpoint,mode) &  ! OLD: wrong, f_n'' instead of f_n
                    !     - 0.5_dp*cdenominator1*cnominator1
                    if (band1==band2 .and. band1<=dr%nvalence) wfprefactor3(band2,band1,kpoint,mode) = wfprefactor3(band2,band1,kpoint,mode) &
                         - 0.5_dp*cdenominator1*cnominator1!*d.elta_nn\

                    if (band3 <= dr%nvalence) wfprefactor4(band2,band1,kpoint,mode) = wfprefactor4(band2,band1,kpoint,mode) &
                         - 0.5_dp*cdenominator4*cnominator4 ! band3 occupied
                    if (band1 <= dr%nvalence) wfprefactor5(band2,band1,kpoint,mode) = wfprefactor5(band2,band1,kpoint,mode) &
                         - f_denominator5(f2,f3,dr%sigma)*cnominator4 ! band1 occupied 
                    !if (band1==band2 .and. band3<=4) wfprefactor6(band2,band1,kpoint,mode) = wfprefactor6(band2,band1,kpoint,mode) &  ! OLD: wrong, f_n'' instead of f_n
                    !     + 0.5_dp*cdenominator4*cnominator4
                    if (band1==band2 .and. band1<=dr%nvalence) wfprefactor6(band2,band1,kpoint,mode) = wfprefactor6(band2,band1,kpoint,mode) &
                         + 0.5_dp*cdenominator4*cnominator4

                 enddo ! mode
             enddo ! band3

             do mode=1,uc%na*3
                 if (qfreq(mode) .lt. lo_freqtol) cycle ! Not necessary I think....nominator7 should be 0 in this case      
                 !A minus sign was missing!! 
                 if (band1 <= dr%nvalence) wfprefactor7(:,band2,band1,kpoint,mode)=-0.5_dp*f_denominator7(f2,dr%sigma)*nominator7(band2,band1,kpoint,mode,:) ! Can define wfprefactor7 directly. No need to se c7? Well same in other cases. But this avoids super long lines above


                 
             enddo ! mode
         enddo ! band2
         enddo ! band1
    enddo ! kpoint


    
!    !##############################################################################################################################
!    ! CURRENT
!    ! Calculate prefactors
!    ! This could have done more elegantly by putting the 1/2 factors and delta in denominators, to then define less wfprefactors
!    do mode=1,uc%na*3
!        do kpoint=1,edr%nk_tot
!            do band1=1,edr%nband
!                do band2=1,edr%nband
!                    do band3=1,edr%nband ! The wavefunctions don't depend on n''=band3.
!                        if (band3 <= 4 ) wfprefactor1(band2,band1,kpoint,mode) = wfprefactor1(band2,band1,kpoint,mode) &
!                             + 0.5_dp*denominator1(band3,band2,band1,kpoint)*nominator1(band3,band2,band1,kpoint,mode) !Term 1. Here n'' is occupied.
!                        if (band1 <= 4) wfprefactor2(band2,band1,kpoint,mode) = wfprefactor2(band2,band1,kpoint,mode) &
!                             + denominator2(band3,band2,band1,kpoint)*nominator1(band3,band2,band1,kpoint,mode) 
!                        if (band1==band2 .and. band1<=4 ) wfprefactor3(band2,band1,kpoint,mode) = wfprefactor3(band2,band1,kpoint,mode) &
!                             - 0.5_dp*denominator1(band3,band1,band1,kpoint)*nominator1(band3,band1,band1,kpoint,mode)!*d.elta_nn\'
!                        if (band3 <= 4) wfprefactor4(band2,band1,kpoint,mode) = wfprefactor4(band2,band1,kpoint,mode) &
!                             - 0.5_dp*denominator4(band3,band2,band1,kpoint)*nominator4(band3,band2,band1,kpoint,mode) ! band3 occupied
!                        if (band1 <= 4) wfprefactor5(band2,band1,kpoint,mode) = wfprefactor5(band2,band1,kpoint,mode) &
!                             - denominator5(band3,band2,band1,kpoint)*nominator4(band3,band2,band1,kpoint,mode) ! band1 occupied   
!                        if (band1==band2 .and. band1<=4) wfprefactor6(band2,band1,kpoint,mode) = wfprefactor6(band2,band1,kpoint,mode) &
!                             + 0.5_dp*denominator4(band3,band1,band1,kpoint)*nominator4(band3,band1,band1,kpoint,mode) ! band 1 occupied, delta_nn'.            
!                    enddo
!                    if (band2 <= 4) wfprefactor7(:,band2,band1,kpoint,mode)=denominator7(band2,band1,kpoint)*nominator7(band2,band1,kpoint,mode,:) ! Can define wfprefactor7 directly. No need to se c7? Well same in other cases. But this avoids super long lines above
!                        
!                enddo
!            enddo
!        enddo
!    enddo
!    !################################################################################################################################



    
    ! DEFAULT: Commented. Set to 0 only to do tests or isolate contributions
    !wfprefactor1 = 0.0_dp
    !wfprefactor2 = 0.0_dp
    !wfprefactor3 = 0.0_dp
    !wfprefactor4 = 0.0_dp
    !wfprefactor5 = 0.0_dp
    !wfprefactor6 = 0.0_dp
    !wfprefactor7 = 0.0_dp
    
    ! Put all wfprefactors together
    allocate(wfprefactor(edr%nband,edr%nband,edr%nk_tot,uc%na*3))
    wfprefactor = wfprefactor1 + wfprefactor2 + wfprefactor3 + wfprefactor4 + wfprefactor5 + wfprefactor6

    
    deallocate(wfprefactor1, wfprefactor2, wfprefactor3, wfprefactor4, wfprefactor5, wfprefactor6)

    write(*,*) '... got prefactors ( ', tochar(walltime()-t0) ,'s'

end block integrationweight
    
    ! Now everything is pre-calculated. The last thing we do is to multiply by 2n+1 and add the symmetry factors
    ! Then We multiply the wavefunction (in real or reciprocal space) by the prefactors we just pre-calculated and determine the intensity either from the WF in reciprocal space (intensity only), or from the WF in real space (also determine the density)

    ! Add 2n+1 factor
    ! NORMALIZATION FACTOR 3. The 1/N corresponding to q is included in qweight
    ! NORMALIZATION FACTOR 7: the 1/uc%nsym guarantees we are not double counting stuff
    t0=walltime()
    do i=1,dr%ntemp
        do mode=1,uc%na*3
            nBE=lo_planck(dr%temperatures(i),qfreq(mode)) ! lo_planck expects T in K and qfreq in atomic units
            tprefactor1to6(:,:,:,i) = tprefactor1to6(:,:,:,i) + wfprefactor(:,:,:,mode)*(2.0_dp*nBE+1.0_dp)*qweight/uc%nsym
            tprefactor7(:,:,:,:,i) = tprefactor7(:,:,:,:,i) + wfprefactor7(:,:,:,:,mode)*(2.0_dp*nBE+1.0_dp)*qweight/uc%nsym
        enddo ! mode
    enddo ! temp
    write(*,*) 'Time to do 2n+1 part: ', tochar(walltime() - t0), 's'

    write(*,*) 'TOTAL TIME TO DO q-point ', qind , ': ', tochar(walltime() - timer_total), 's'
    
end subroutine addq

       
subroutine get_V_times_u(filename_ep,qind,uc,edr,qfreq,eigvec,matrixelements_gamma,elem1,elem3)
    
    !> where to read from                              
    character(len=*), intent(in) :: filename_ep
    !> index of q-point to read     
    integer, intent(in) :: qind
    !> crystal structure  
    type(lj_crystalstructure), intent(in) :: uc
    !> electron dispersions                           
    type(lj_electron_dispersions), intent(in) :: edr
    !> Frequencies at qind only (not all qfreqs)      
    real(dp), dimension(:), intent(in) :: qfreq 
    !> Eigenvectors at qind    
    complex(dp), dimension(:,:,:), intent(in) :: eigvec ! dir (reduced coords after io.F90 conversion), atom, mode     
    !> matrix elements at gamma                  
    complex(dp), dimension(:,:,:,:,:), intent(in) :: matrixelements_gamma
    !> elem1=V*u, elem2=(V*u)^2 and elem3=(V*u)*u               
    complex(dp), dimension(:,:,:,:), allocatable, intent(out) :: elem1
    complex(dp), dimension(:,:,:,:,:), allocatable, intent(out) :: elem3 ! elem2
    !complex(dp), dimension(2,2) :: elem2
    !> Matrix elements at qind, to be read     
    complex(dp), dimension(:,:,:,:,:), allocatable :: matrixelements
    real(dp) :: t0

    ! Grab the matrix elements for this q from file
    t0 = walltime()
    grabelem: block
        real(dp), dimension(:,:,:,:,:,:), allocatable :: temp_matrixelements
        integer :: ncid, varid, groupid, band2,band1,dir,atom
        integer, dimension(6) :: count,start

        ! Get matrixelements only for qind. Same we did in the init part, but now for every qind
        ! We need omp critical because there were being issues when reading the .nc file at the same time
        allocate(temp_matrixelements(2,edr%nband,edr%nband,uc%na*3,edr%nk_tot,1))
        !$omp critical
        call check(nf90_open(filename_ep, nf90_nowrite, ncid))
          call check(nf90_inq_grp_ncid(ncid,'gqk_spin1',groupid))
          call check(nf90_inq_varid(groupid,'gvals',varid))
          start = (/1,1,1,1,1,qind/)
          count = (/2,edr%nband,edr%nband,uc%na*3,edr%nk_tot,1/)
          call check(nf90_get_var(groupid,varid,temp_matrixelements,start=start,count=count))
        call check(nf90_close(ncid))
        !$omp end critical

        write(*,*) '... read raw matrix element data from file (', tochar(walltime()-t0) ,'s)'

        t0 = walltime()
        allocate(matrixelements(3,uc%na,edr%nband,edr%nband,edr%nk_tot))
        do band2=1,edr%nband
           do band1=1,edr%nband
              do atom=1,uc%na
                 do dir=1,3
                     matrixelements(dir,atom,band1,band2,:) = dcmplx(temp_matrixelements(1,band1,band2,(atom-1)*3+dir,:,1), &
                                                                      temp_matrixelements(2,band1,band2,(atom-1)*3+dir,:,1))
                 enddo
              enddo
           enddo
        enddo

        write(*,*) 'Converted matrix elements to complex', tochar(walltime()-t0) ,'s)'
        !write(*,*) '... read raw matrix element data from file'
    end block grabelem 

    ! TODO(Cleanup): Remove legacy/deprecated lines in this section.
    ! Get < |V| >*u  and "the square" at Gamma
    t0 = walltime()
    fixelem: block
        integer :: mode,i,j,band1,band2,band3,kpoint
        !complex(dp), dimension(:), allocatable :: c2
        complex(dp) :: c1
        complex(dp), dimension(3) :: v0,c3
        real(dp) :: f0

        
        allocate(elem1 (edr%nband,edr%nband,edr%nk_tot,uc%na*3))
        !allocate(elem2 (edr%nband,edr%nband,edr%nband, edr%nk_tot,uc%na*3))
        allocate(elem3 (edr%nband,edr%nband,edr%nk_tot,uc%na*3,3))
        !allocate(c2(edr%nband))
        elem1=0.0_dp
        !elem2=0.0_dp
        elem3=0.0_dp

        do mode=1,uc%na*3 ! mode     
            if (qfreq(mode) .lt. lo_freqtol) cycle ! NEW      
        do kpoint=1,edr%nk_tot ! kpoint                             
        do band2=1,edr%nband ! band2                                
        do band1=1,edr%nband ! band1      
            c1=0.0_dp
            !c2=0.0_dp
            c3=0.0_dp
            do i=1,uc%na ! atom i   
                v0 = eigvec(:,i,mode)!/sqrt(uc%mass(i)) ! Notice that the eigenvector always has the i index
                ! For terms 1 to 3   
                c1=c1+dot_product( conjg(v0), matrixelements(:,i,band1,band2,kpoint) ) ! dot_product conjugates first arg: conjg(conjg(v0))=v0, so this gives sum(v0*V) [no c.c. on v0]. C.c. applied later via conjg(mat1) in f_nominator1.

                ! f_nominator4 now does this
                ! For terms 4 to 6                                  
                !do band3=1,edr%nband ! band3                  
                !do j=1,uc%na ! atom j              
                !   c2(band3)=c2(band3)+&
                !        ! matrixelements(...,band1,band2,...) = < band1 k +q | V | band2 k>    
                !        0.5_dp*conjg(dot_product( conjg(v0), matrixelements_gamma(:,i,band3,band1,kpoint)))*&
                !        dot_product( conjg(v0),matrixelements_gamma(:,j,band3,band2,kpoint))+&
                !        ! Additional term incorporates ia<->jb    
                !        0.5_dp*conjg(dot_product( conjg(v0), matrixelements_gamma(:,i,band2,band3,kpoint)))*&
                !        dot_product( conjg(v0),matrixelements_gamma(:,j,band1,band3,kpoint))
                !enddo ! atom j                                 
                !enddo ! band3             

                ! For term 7. Here the index beta of the formula is free...and then we take the derivative...  
                c3=c3+dot_product(v0,matrixelements_gamma(:,i,band1,band2,kpoint))*v0 ! beta index (last v0) remains free. c3 is a vector
            enddo ! atom i                                    

            !f0=1.0_dp/sqrt(2.0_dp*qfreq(mode)) ! Included already in definition of eigenvector
            
            elem1(band1,band2,kpoint,mode)=c1!*f0
            !elem2(:,band2,band1,kpoint,mode)=c2*f0**2 ! NOTE(Optimization): Could swap the order here to eliminate the need for switching order during callbacks.
            elem3(band2,band1,kpoint,mode,:)=c3!*f0**2 ! June 2025: We write it in this way, because later the inner loop is band2, and there are no further manipulations. We don't revert the order for elem1 because there are further manipulations afterwards and we don't want to get confused
        enddo ! band1    
        enddo ! band2       
        enddo ! kpoint      
        enddo ! mode       

    end block fixelem
    write(*,*) 'Got elem1, elem2, elem3', tochar(walltime()-t0) ,'s)'
    
end subroutine get_V_times_u


! FUNCTIONS TO CALCULATE "ON THE FLY" NUMERATORS AND DENOMINATORS, AS OPPOSED TO STORING THEM
function f_denominator1(f0,f1,sigma) RESULT(res)

    real(dp), intent(in) :: f0, f1, sigma
    real(dp) :: res

    res = real(1.0_dp/(f0+lo_imag*sigma))*real(1.0_dp/(f1+lo_imag*sigma))

end function f_denominator1


function f_denominator2(f2,f0,sigma) RESULT(res)

    real(dp), intent(in) :: f2, f0, sigma
    real(dp) :: res

    res = real(1.0_dp/(f2+lo_imag*sigma))*real(1.0_dp/(-f0+lo_imag*sigma))

end function f_denominator2


function f_denominator4(f3,f4,sigma) RESULT(res)

    real(dp), intent(in) :: f3, f4, sigma
    real(dp) :: res

    res = real(1.0_dp/(f3+lo_imag*sigma))*real(1.0_dp/(f4+lo_imag*sigma)) 

end function f_denominator4


function f_denominator5(f2,f3,sigma) RESULT(res)

    real(dp), intent(in) :: f2, f3, sigma
    real(dp) :: res

    res = real(1.0_dp/(f2+lo_imag*sigma))*real(1.0_dp/(-f3+lo_imag*sigma))

end function f_denominator5


function f_denominator7(f2,sigma) RESULT(res)

    real(dp), intent(in) :: f2, sigma
    real(dp) :: res

    res = real(1.0_dp/(f2+lo_imag*sigma))

end function f_denominator7

   !maybe, just like i will put f0, f1 ... on top, i should also define some matrixelements on top?
   !i dont want to feed lots of matrixelements that wont be used. better to put some (compact) real...
   !
   !mat1 = matrixelements1(band3,band1,kpoint,mode)
   !mat2 = matrixelements1(band3,band2,kpoint,mode)
    
function f_nominator1(mat1,mat2) RESULT(res)

    complex(dp), intent(in) :: mat1, mat2
    complex(dp) :: res

    res = conjg(mat1)*mat2

end function f_nominator1
   
    
function f_nominator4(mat3,mat4,mat5,mat6,v0mode,nat) RESULT(c2) ! TODO(Refactor): Consider removing the mass parameter if it's no longer necessary.

    complex(dp), dimension(:,:), intent(in) :: mat3, mat4, mat5, mat6, V0mode
    integer, intent(in) :: nat
    complex(dp), dimension(3) :: v0

    complex(dp) :: c2
    
    integer :: i,j
    
    c2 = 0.0_dp
    do i=1,nat
        v0 = v0mode(:,i)  
        do j=1,nat

            c2 = c2 + 0.5_dp*conjg(dot_product( conjg(v0), mat3(:,i)))*dot_product( conjg(v0),mat4(:,j))+&
                                ! Additional term incorporates ia<->jb    
                 0.5_dp*conjg(dot_product( conjg(v0), mat5(:,i)))*dot_product( conjg(v0), mat6(:,j))
        enddo
    enddo

    !    c2 = c2 + 0.5_dp*conjg(dot_product( conjg(v0), mat3))*dot_product( conjg(v0),mat4)+&
    !         ! Additional term incorporates ia<->jb    
    !         0.5_dp*conjg(dot_product( conjg(v0), mat5))*dot_product( conjg(v0), mat6)
    !enddo ! atom j                                 
    !enddo ! band3             
    !enddo ! atom i

end function f_nominator4


! Derivative of term 7 for real representation
subroutine derivative_of_7(uc,predeltarho7,deltarho7)
  
  implicit none

       real(dp) :: t0,Delta1,Delta2,Delta3
       type(lj_crystalstructure), intent(in) :: uc
       real(dp), dimension(:,:,:,:,:), allocatable, intent(in) :: predeltarho7
       real(dp), dimension(:,:,:,:), allocatable, intent(out) :: deltarho7
       integer :: i,j,k
       integer :: ngx,ngy,ngz,ntemp
       !integer, intent(in) :: ngx,ngy,ngz

       ngx = size(predeltarho7,dim=2)
       ngy = size(predeltarho7,dim=3)
       ngz = size(predeltarho7,dim=4)
       ntemp = size(predeltarho7,dim=5)
       
       t0=walltime()
       ! OLD (incorrect): used arc-length step |a_mu|/n_mu (units: Bohr), giving a spurious 1/|a_mu| factor
       !Delta1=sqrt(dot_product(uc%prim_vects(:,1),uc%prim_vects(:,1)))/ngx
       !Delta2=sqrt(dot_product(uc%prim_vects(:,2),uc%prim_vects(:,2)))/ngy
       !Delta3=sqrt(dot_product(uc%prim_vects(:,3),uc%prim_vects(:,3)))/ngz
       ! CORRECT: dimensionless fractional-coordinate step 1/n_mu, consistent with predeltarho7 being in reduced coords
       Delta1=1.0_dp/ngx
       Delta2=1.0_dp/ngy
       Delta3=1.0_dp/ngz
       
       ! We only have to calculate the derivative 1 (x) for the component 1, since we have der_beta of the beta component (d/d_beta u_beta)
       allocate(deltarho7(ngx,ngy,ngz,ntemp))
       deltarho7=0.0_dp
       do k=1,ngz
         do j=1,ngy
            do i=1,ngx
                  deltarho7(i,j,k,:) = deltarho7(i,j,k,:)+(predeltarho7(1,modp(i,ngx)+1,j,k,:) - predeltarho7(1,modp(i-2,ngx)+1,j,k,:))/(2*Delta1)
                  deltarho7(i,j,k,:) = deltarho7(i,j,k,:)+(predeltarho7(2,i,modp(j,ngy)+1,k,:) - predeltarho7(2,i,modp(j-2,ngy)+1,k,:))/(2*Delta2)
                  deltarho7(i,j,k,:) = deltarho7(i,j,k,:)+(predeltarho7(3,i,j,modp(k,ngz)+1,:) - predeltarho7(3,i,j,modp(k-2,ngz)+1,:))/(2*Delta3)
            enddo
         enddo
      enddo

      write(*,*) ''
      write(*,*) 'Now got deltarho7 as well ( ', tochar(walltime()-t0) ,'s)'
      
end subroutine derivative_of_7

! WARNING: Only works without symmetries...
subroutine DW_factor(uc,dr,qfreqs,eigvecs,nkpt)

    !Ok this looks straightforward...

    type(lj_crystalstructure), intent(in) :: uc
    class(lj_deltarho), intent(inout) :: dr
    real(dp), dimension(:,:), intent(in) :: qfreqs
    complex(dp), dimension(:,:,:,:), intent(in) :: eigvecs
    integer, intent(in) :: nkpt
    
    integer, dimension(3) :: K
    real(dp), dimension(2,dr%ntemp) :: W, DW
    complex(dp) :: dotpr
    real(dp) :: nBE
    integer :: iT, mode, iq, atom
    
    K=(/2,2,2/)
    !eigvecs(3,natom3/3,natom3,nqibz))

    write(*,*) 'size(qfreqs,2): ', size(qfreqs,2)
    write(*,*) size(eigvecs,1)
    write(*,*) size(eigvecs,2)
    write(*,*) size(eigvecs,3)
    write(*,*) size(eigvecs,4)
    
    W = 0.0_dp
    do iT=1,dr%ntemp
    do iq=1,size(qfreqs,2)
    do mode=1,uc%na*3
        if (qfreqs(mode,iq) < lo_freqtol) cycle    
        nBE=lo_planck(dr%temperatures(iT),qfreqs(mode,iq))
        do atom=1,uc%na
        !write(*,*) eigvecs(:,atom,mode,iq)
        !write(*,*) dot_product(K,eigvecs(:,atom,mode,iq))
            dotpr = 2.0_dp*lo_pi*dot_product(K,eigvecs(:,atom,mode,iq))
            W(atom,iT) = W(atom,iT) + dotpr*conjg(dotpr)*(nBE*2.0_dp+1.0_dp)
        enddo
     enddo
     enddo
     enddo

     W = W/nkpt
     DW = exp(-0.5_dp*W)
     
     write(*,*) 'DW 1: ', DW(1,:)
     write(*,*) 'DW 2: ', DW(2,:)
     !eigvecs(mode,iq) ?
     !qfreqs(mode,iq)
     !uc%mass(i)
     !nBE=lo_planck(dr%temperatures(i),qfreq(mode))

    
end subroutine DW_factor


! Repeat the density a few times to make it easier to visualize
subroutine charge_density_plots(uc,rho,deltarho,ngx,ngy,ngz,rvectors,sigma,filename)

  class(lj_crystalstructure),intent(in) :: uc
  real(dp), dimension(:,:,:), allocatable, intent(in) :: rho ! Change to complex because fourier_transform needs complex
  real(dp), dimension(:,:,:,:), allocatable, intent(inout) :: deltarho
  integer, intent(in) :: ngx,ngy,ngz
  real(dp), intent(in) :: sigma
  character(len=*), intent(in) :: filename
  real(dp), dimension(:,:), allocatable, intent(in) :: rvectors
  real(dp), dimension(:,:,:), allocatable :: rho_plot
  real(dp), dimension(:,:,:,:), allocatable :: deltarho_plot
  real(dp), dimension(:,:,:,:), allocatable :: rvectors_plot
  integer :: i,j,k,u
  real(dp) :: t0

  integer :: dig
  character(100) :: str

  t0=walltime()

  ! Repeat cell 3 times for better visualization
  ! Maybe I can do this directly on matlab or python when plotting...
  allocate(rho_plot(3*ngx,3*ngy,3*ngz))
  allocate(deltarho_plot(3*ngx,3*ngy,3*ngz,size(deltarho,4)))
  allocate(rvectors_plot(3*ngx,3*ngy,3*ngz,3))
   
  do k=1,ngz*3
     do j=1,ngy*3
        do i=1,ngx*3
           rho_plot(i,j,k)=rho(modp(i-1,ngx)+1,modp(j-1,ngy)+1,modp(k-1,ngz)+1)
           deltarho_plot(i,j,k,:)=deltarho(modp(i-1,ngx)+1,modp(j-1,ngy)+1,modp(k-1,ngz)+1,:)
           rvectors_plot(i,j,k,:)=rvectors(modp(i-1,ngx)+1+ngy*(modp(j-1,ngy)+1-1)+ngz**2*(modp(k-1,ngz)+1-1),:)+&
                ((floor((i-1)*1.0/ngx)-1)*uc%prim_vects(1,:)+&
                (floor((j-1)*1.0/ngy)-1)* uc%prim_vects(2,:)+&
                (floor((k-1)*1.0/ngz)-1)* uc%prim_vects(3,:) )*lo_bohr_to_A
        enddo
     enddo
  enddo

  
  u=open_file('out',filename)
  do k=1,ngz*3
     do j=1,ngy*3
        do i=1,ngx*3
           write(u,'(3f15.10,a,f15.10)') rvectors_plot(i,j,k,:),' ',rho_plot(i,j,k)
        enddo
     enddo
  enddo
  close(u)

  dig=2! These lines are just to avoid a trailing 0 in sigma=0.1 etc...
  str=tochar(sigma,2)
  if (str(4:4)=='0') dig=1
  u=open_file('out','deltarho_'//tochar(sigma,dig))
  do k=1,ngz*3
     do j=1,ngy*3
        do i=1,ngx*3
           write(u,'(3f15.10,a,11f15.10)') rvectors_plot(i,j,k,:),' ',deltarho_plot(i,j,k,:)
        enddo
     enddo
  enddo
  close(u)

  write(*,*) ''
  write(*,*) 'Generated the rho and deltarho files to visualize ( ', tochar(walltime()-t0),' s)'
  
end subroutine charge_density_plots


! Fourier Transform from real space to reciprocal space
! Convention: negative sign in exponent and divide by unit cell volume. But I'm not using this convention
subroutine fourier_transform(uc,KXray,den_real,rvectors,ngx,ngy,ngz,den_FT)
    
  type(lj_crystalstructure), intent(in) :: uc
  real(dp), dimension(3), intent(in) :: KXray
  real(dp), dimension(:,:,:), intent(in) :: den_real
  real(dp), dimension(:,:), intent(in) :: rvectors ! We don't use them in the end. We just define rred here
  integer, intent(in) :: ngx,ngy,ngz
  complex(dp), intent(out) :: den_FT
  real(dp), dimension(3) :: rred
                                                                                                      
  integer :: i,j,k                                                                                        

  den_FT = 0.0_dp

  do k=1,ngz
  do j=1,ngy
  do i=1,ngx
      rred = (/ dble(i-1)/dble(ngx), dble(j-1)/dble(ngy), dble(k-1)/dble(ngz) /)
      den_FT = den_FT + den_real(i,j,k)*exp(lo_imag*2.0_dp*lo_pi*dot_product(rred,KXray))
      if (j==1 .and. k==2 .and. i==1) write(*,*) exp(lo_imag*2.0_dp*lo_pi*dot_product(rred,KXray))
      !write(*,*) den_FT
      !if (i==ngx) stop 'FT'
  enddo
  enddo
  enddo

  ! NORMALIZATION FACTOR 1
  den_FT = den_FT*uc%volume/(ngx*ngy*ngz) ! Anyway I think we don't care because both rho and deltarho have the same factors, and these normalization factors do not matter for the intensity. BUT: We do care when comparing with the real approach
   
  write(*,*) 'den_real: ', den_real(1:10,1,1)
  write(*,*) 'den_FT: ', den_FT
  write(*,*) 'vol/N: ', uc%volume/(ngx*ngy*ngz)
  write(*,*) 'KXray: ', KXray
  !stop

end subroutine fourier_transform

subroutine test_symmetries(uc,edr,dr,eigvecs,kvectors,qvectors,qfreqs)

    class(lj_crystalstructure),intent(in) :: uc
    type(lj_electron_dispersions), intent(in) :: edr
    type(lj_deltarho) :: dr
    real(dp), dimension(:,:), intent(in) :: qvectors, kvectors, qfreqs
    complex(dp), dimension(:,:,:,:), intent(in) :: eigvecs
    !integer, intent(in) :: ngx, ngy, ngz
    !real(dp), dimension(:,:), intent(in) :: energies
    
    type(krank_t) :: krank

    real(dp), dimension(:,:,:,:,:,:), allocatable :: temp_matrixelements
    complex(dp), dimension(:,:,:,:,:), allocatable :: matrixelements
    real(dp), dimension(:,:,:), allocatable :: Rsym_cart
    complex(dp), dimension(:,:), allocatable :: eigvec, eigvecR, eigvecR2, mat_elem, mat_elem_qR, mat_elemR
    real(dp), dimension(:,:,:), allocatable :: Rred_recip, Rred_real
    real(dp), dimension(:,:,:), allocatable :: rho, rhoR
    real(dp), dimension(3,3) :: Rred
    real(dp), dimension(3,3) :: recip_vects
    real(dp), dimension(3) :: kvect, kvectR, qvect, qvectR
    integer, dimension(3) :: rnew
    integer, dimension(6) :: start, count
    real(dp) :: energy, energyR
    integer :: ik, in, iR, ikR, iq, iqR, mode, varid, ncid, i, atom, cart, band1, band2, groupid, j, k
    integer :: nsym, dir
    character :: dum_str

    write(*,*) uc%prim_vects
    write(*,*) ''
    write(*,*) uc%prim_vects(:,1)
    write(*,*) uc%prim_vects(:,2)
    write(*,*) uc%prim_vects(:,3)
    !call exit()
    
    write(*,*) 'Max qvectors - kvectors: ', maxval(abs(qvectors - kvectors))
    
    call get_krank(trim(gstore_file), edr%nk_tot, kvectors, krank)

    ! We need some GSTORE without nsym=1
    call check(nf90_open('../444_qptopt1_xred/runo_GSTORE.nc', nf90_nowrite, ncid))
      call check(nf90_inq_dimid(ncid,'number_of_symmetry_operations',varid))
      call check(nf90_inquire_dimension(ncid,varid,dum_str,nsym))
      allocate(Rsym_cart(3,3,nsym))
      call check(nf90_inq_varid(ncid,'symrel_cart',varid)) 
      call check(nf90_get_var(ncid,varid,Rsym_cart))
    call check(nf90_close(ncid))

    ! Here we show matrices are arthogonal
    do iR=1,uc%nsym
        write(*,*) Rsym_cart(:,:,iR)
        write(*,*) ''
    enddo
    
    ! TODO(Architecture): Consider storing Rsym_vects directly within the 'uc' structure, alongside its reduced coordinate version.
    recip_vects = transpose(invert3x3matrix(uc%prim_vects))
    allocate(Rred_recip(3,3,nsym))
    allocate(Rred_real(3,3,nsym))
    write(*,*) 'Reduced matrices'
    do iR=1,nsym
        Rred_recip(:,:,iR) = matmul(transpose(uc%prim_vects),matmul(Rsym_cart(:,:,iR),recip_vects))
        Rred_real(:,:,iR) = matmul(invert3x3matrix(uc%prim_vects),matmul(Rsym_cart(:,:,iR),uc%prim_vects))
    enddo

    do iR=1,uc%nsym
        write(*,*) 'recip:', maxval(Rred_recip(:,:,iR) - transpose(invert3x3matrix(Rred_recip(:,:,iR))))
        write(*,*) 'recip:', maxval(Rred_real(:,:,iR) - transpose(invert3x3matrix(Rred_real(:,:,iR))))
    enddo

    
    ! ENERGIES
    ik = 7
    in = 4
    iR = 3
    do ik=1,edr%nk_tot
    do iR=1,uc%nsym
        energy = edr%energies(in,ik)
        kvect = kvectors(:,ik)
        kvectR = matmul(Rred_recip(:,:,iR),kvect)
        do dir=1,3
            if (abs(kvectR(dir)) < 1e-6 ) kvectR(dir) = 0.0_dp
            if ( abs(kvectR(dir)-1) < 1e-6 ) kvectR(dir) = 1.0_dp
            if ( abs(kvectR(dir)+1) < 1e-6 ) kvectR(dir) = -1.0_dp
        enddo
        ikR = krank_get_index(krank,kvectR)
        energyR = edr%energies(in,ikR)
        if ( abs(energyR - energy) > 1.0e-6) write(*,*) 'energy, energy diff: ', energy, energyR - energy
    enddo
    write(*,*) 'ik: ', ik, energy, energyR - energy
    enddo

    ! FREQUENCIES
    iq = 7
    mode = 6
    do iq=1,size(qfreqs(1,:))
    do iR=1,uc%nsym
        energy = qfreqs(mode,iq)
        qvect = qvectors(:,iq)
        qvectR = matmul(Rred_recip(:,:,iR),qvect)
        do dir=1,3
            if ( abs(qvectR(dir))   < 1e-6 ) qvectR(dir) = 0.0_dp
            if ( abs(qvectR(dir)-1) < 1e-6 ) qvectR(dir) = 1.0_dp
            if ( abs(qvectR(dir)+1) < 1e-6 ) qvectR(dir) = -1.0_dp
        enddo
        iqR = krank_get_index(krank,qvectR)
        energyR = qfreqs(mode,iqR)
        if ( abs(energyR - energy) > 1.0e-6) write(*,*) 'energy, energy diff: ', energy, energyR - energy
    enddo
    write(*,*) 'iq: ', iq, energy, energyR - energy
    enddo

    write(*,*) 'qfreqs: ', qfreqs(:,7)
    
    iq = 7
    iR = 2
    mode = 4
    ! eigvec(3,natom,modes,nqibz). Ok, so se have to rotate the cartesian direction
    allocate(eigvec(size(eigvecs,1),size(eigvecs,2)))
    allocate(eigvecR(size(eigvecs,1),size(eigvecs,2)))
    allocate(eigvecR2(size(eigvecs,1),size(eigvecs,2)))
    eigvec = eigvecs(:,:,mode,iq)
    qvect = qvectors(:,iq)

    write(*,*) 'eigvec: ', eigvec
    write(*,*) 'eigvec 1: ' , eigvec(:,1)
    write(*,*) 'eigvec 2: ', eigvec(:,2)

    !call exit()
    
    write(*,*) 'eigvec: ', eigvec
    do iR=1,uc%nsym
        Rred = Rred_recip(:,:,iR)
        qvectR = matmul(Rred,qvect) 
        do dir=1,3
            if ( abs(qvectR(dir))    < 1e-6 ) qvectR(dir) = 0.0_dp
            if ( abs(qvectR(dir)-1) < 1e-6 ) qvectR(dir) = 1.0_dp
            if ( abs(qvectR(dir)+1) < 1e-6 ) qvectR(dir) = -1.0_dp
        enddo
        iqR = krank_get_index(krank,qvectR)
        eigvecR = eigvecs(:,:,mode,iqR)
        do i=1,2
            eigvecR2(:,i) = matmul(Rsym_cart(:,:,iR),eigvec(:,i))
        enddo

        write(*,*) 'qvect: ', qvectR
        write(*,*) 'qfreqs: ', qfreqs(:,iqR)
        write(*,*) 'Rsym: ', nint(Rred_real(:,:,iR))
        write(*,*) 'determinant: ', lo_determ(Rsym_cart(:,:,iR))
        write(*,*) 'determinant: ', lo_determ(Rred_real(:,:,iR))
        write(*,*) 'determinant: ', lo_determ(Rred_recip(:,:,iR))
        write(*,*) 'eigvecR2: ', eigvecR2
        write(*,*) 'eigvecR: ', eigvecR
        write(*,*) 'ratio: ', nint(real(eigvecR2/eigvecR*1000))/1000.0_dp
        write(*,*) 'ratio: ', nint(aimag(eigvecR2/eigvecR*1000))/1000.0_dp
        write(*,*) ''
        !write(*,*) 'ratio atom: ', eigvecR2(:,1)/eigvecR(:,1), eigvecR2(:,2)/eigvecR(:,2)
        write(*,*) ''
    enddo
    
    
    ! ELECTRON-PHONON MATRIX ELEMENTS
    ik = 1 ! Gamma
    iq = 7
    iR = 7
    band1 = 4
    band2 = 4

    ! Get e-p matrix element at q, transform to Cartesian and rotate as vector in real space
    write(*,*) 'w1'
    allocate(temp_matrixelements(2,edr%nband,edr%nband,uc%na*3,1,1))
    call check(nf90_open(trim(gstore_file), nf90_nowrite, ncid))
      call check(nf90_inq_grp_ncid(ncid,'gqk_spin1',groupid))
      call check(nf90_inq_varid(groupid,'gvals',varid))
      start = (/1,1,1,1,ik,iq/)
      count = (/2,edr%nband,edr%nband,uc%na*3,1,1/)
      call check(nf90_get_var(groupid,varid,temp_matrixelements,start=start,count=count))
    call check(nf90_close(ncid))
    write(*,*) 'w2'
    
    allocate(mat_elem(3,2))
    do atom=1,2
    do cart=1,3
    mat_elem(cart,atom) = dcmplx(temp_matrixelements(1,band1,band2,(atom-1)*3+cart,1,1), &
                                                                     temp_matrixelements(2,band1,band2,(atom-1)*3+cart,1,1))
    enddo
    enddo

    do atom=1,uc%na
        mat_elem(:,atom) = matmul(uc%prim_vects,mat_elem(:,atom))
    enddo

    allocate(mat_elemR(3,2))
    do atom=1,uc%na
        mat_elemR(:,atom) = matmul(invert3x3matrix(Rsym_cart(:,:,iR)),mat_elem(:,atom)) ! NOTE: Ensure that using the inverse matrix here is correct for the transformation.
    enddo
    
    
    ! Rotate q and get corresponding index, get matrix element and rotate to Cartesian
    qvect = qvectors(:,iq)
    Rred = Rred_recip(:,:,iR)
    qvectR = matmul(Rred,qvect) 
    do dir=1,3
        if (abs(qvectR(dir)) < 1e-6 ) qvectR(dir) = 0.0_dp
        if (abs(qvectR(dir)-1) < 1e-6 ) qvectR(dir) = 1.0_dp
        if (abs(qvectR(dir)+1) < 1e-6 ) qvectR(dir) = -1.0_dp
    enddo
    iqR = krank_get_index(krank,qvectR)

    allocate(mat_elem_qR(3,2))
    deallocate(temp_matrixelements)
    allocate(temp_matrixelements(2,edr%nband,edr%nband,uc%na*3,1,1))
    call check(nf90_open(trim(gstore_file), nf90_nowrite, ncid))
      call check(nf90_inq_grp_ncid(ncid,'gqk_spin1',groupid))
      call check(nf90_inq_varid(groupid,'gvals',varid))
      start = (/1,1,1,1,ik,iqR/)
      count = (/2,edr%nband,edr%nband,uc%na*3,1,1/)
      call check(nf90_get_var(groupid,varid,temp_matrixelements,start=start,count=count))
    call check(nf90_close(ncid))
    
    do atom=1,2
    do cart=1,3
    mat_elem_qR(cart,atom) = dcmplx(temp_matrixelements(1,band1,band2,(atom-1)*3+cart,1,1), &
                                                                     temp_matrixelements(2,band1,band2,(atom-1)*3+cart,1,1))
    enddo
    enddo

    do i=1,2
        mat_elem_qR(:,i) = matmul(uc%prim_vects,mat_elem_qR(:,i))
    enddo

    write(*,*) 'mat_elem: ', mat_elem
    write(*,*) ''
    write(*,*) 'mat_elem_qR: ', mat_elem_qR
    write(*,*) ''
    write(*,*) 'mat_elemR: ', mat_elemR
    write(*,*) ''
    write(*,*) 'ratio: ', mat_elemR/mat_elem_qR
    !write(*,*) 'ratioR: ', mat_elem/mat_elemR
    
    !stop
    
    
    ! DENSITY
    ! Let's get the unperturbed density in real space, rotate it, and see that the density doesn't change under rotations
    allocate(Rred_real(3,3,nsym))
    do iR=1,nsym
        Rred_real(:,:,iR) = matmul(invert3x3matrix(uc%prim_vects),matmul(Rsym_cart(:,:,iR),uc%prim_vects))
    enddo

    allocate(rho(dr%ngx,dr%ngy,dr%ngz))
    allocate(rhoR(dr%ngx,dr%ngy,dr%ngz))
    rho = 0.0_dp
    rhoR = 0.0_dp

    call read_rho(dr%ngx,dr%ngy,dr%ngz,rho)
    
    !do iR=1,uc%nsym
    iR = 7
    do k=1,dr%ngz
        do j=1,dr%ngy
            do i=1,dr%ngx
                write(*,*) 'Red_readl*(i,j,k): ', matmul(Rred_real(:,:,iR),(/i-1,j-1,k-1/))
                !rnew = matmul(Rred_real(:,:,iR),(/i-1,j-1,k-1/))
                !write(*,*) 'rnew: ', rnew
                rnew = nint(matmul(Rred_real(:,:,iR),(/i-1,j-1,k-1/)))
                !write(*,*) 'rnew: ', rnew
                rnew = (/ modp(rnew(1),dr%ngx), modp(rnew(2),dr%ngy), modp(rnew(3),dr%ngz) /) 
                !write(*,*) 'rnew modp: ', rnew
                !write(*,*) ''
                rhoR(i,j,k) = rho(rnew(1)+1,rnew(2)+1,rnew(3)+1)
            enddo
        enddo
    enddo
    write(*,*)
    write(*,*) 'Some of rho components: ', rho(:,1,1)
    write(*,*) 'Maximum diff between rho and Rrho: ', maxval(rhoR - rho)
    !deltarho = deltarho + deltarhoR
    !enddo
    !!$omp end parallel do ! PARALLEL END
    !write(*,*) 'Time to do rotations part: ', tochar((walltime() - t0)/60.0)
    !stop
    
    
end subroutine test_symmetries

! This is working, with and without symmetries
subroutine test_symmetries_Vu(uc,edr,dr,eigvecs,qweights) !,kvectors,qvectors)

    class(lj_crystalstructure),intent(in) :: uc
    type(lj_electron_dispersions), intent(in) :: edr
    type(lj_deltarho) :: dr
    
    complex(dp), dimension(:,:,:,:,:,:), allocatable :: matrixelements
    real(dp), dimension(:,:,:,:,:,:), allocatable :: temp_matrixelements
    complex(dp), dimension(:,:,:,:), intent(in) :: eigvecs ! eigvecs(3,natom3/3,natom3,nqibz))
    real(dp), dimension(:), allocatable :: qweights
    
    complex(dp), dimension(:), allocatable :: V_times_u
    complex(dp) :: temp
    integer :: ncid, varid, groupid, band1, band2, band3, cart, mode, atom, ikpt, iqpt
    
    ! Grab the matrix elements for this q from file
    allocate(temp_matrixelements(2,edr%nband,edr%nband,uc%na*3,edr%nk_tot,size(qweights)))
    call check(nf90_open(trim(gstore_file), nf90_nowrite, ncid))
      call check(nf90_inq_grp_ncid(ncid,'gqk_spin1',groupid))
      call check(nf90_inq_varid(groupid,'gvals',varid))
      !start = (/1,1,1,1,1,qind/)
      !count = (/2,edr%nband,edr%nband,uc%na*3,edr%nk_tot,1/)
      call check(nf90_get_var(groupid,varid,temp_matrixelements)) !,start=start,count=count))
    call check(nf90_close(ncid))

    allocate(matrixelements(3,uc%na,edr%nband,edr%nband,edr%nk_tot,size(qweights)))
    do atom=1,uc%na
    do cart=1,3
        matrixelements(cart,atom,:,:,:,:) = dcmplx(temp_matrixelements(1,:,:,(atom-1)*3+cart,:,:), &
                         temp_matrixelements(2,:,:,(atom-1)*3+cart,:,:))
    enddo
    enddo

    
    allocate(V_times_u(edr%nband))
    V_times_u = 0.0_dp
    do iqpt=1,size(qweights)
    do ikpt=1,edr%nk_tot
    do band3=1,edr%nband ! Don't really need to sum
    do band2=1,edr%nband
    do mode=1,3*uc%na
        temp = sum(matrixelements(:,:,band3,band2,ikpt,iqpt)*eigvecs(:,:,mode,iqpt)) ! dot product V.u in i\alpha space
        V_times_u(band2) = V_times_u(band2) + temp*conjg(temp)*qweights(iqpt)
    enddo
    enddo
    enddo
    enddo
    enddo
    
    write(*,*) 'V.u: ', V_times_u
    !stop


end subroutine test_symmetries_Vu

subroutine test_symmetries_psiVu(uc,edr,dr,qweights,eigvecs,Rsym_cart,qvectors)

    class(lj_crystalstructure),intent(in) :: uc
    type(lj_electron_dispersions), intent(in) :: edr
    type(lj_deltarho) :: dr
    complex(dp), dimension(:,:,:,:), intent(in) :: eigvecs ! eigvecs(3,natom3/3,natom3,nqibz))
    real(dp), dimension(:), allocatable, intent(in) :: qweights
    real(dp), dimension(:,:,:), intent(in) :: Rsym_cart
    real(dp), dimension(:,:), intent(in) :: qvectors
    
    type(krank_t) :: krank
    complex(dp), dimension(:,:,:), allocatable :: Vu_squared
    complex(dp), dimension(:,:,:,:,:), allocatable :: temp
    complex(dp), dimension(:,:,:,:,:,:), allocatable :: matrixelements
    real(dp), dimension(:,:,:,:,:,:), allocatable :: temp_matrixelements
    complex(dp), dimension(:,:,:,:,:), allocatable :: WF_real
    complex(dp), dimension(:,:,:), allocatable :: WFtimesVu, WFtimesVu_copy, WFtimesVu_R
    complex(dp), dimension(:), allocatable :: prod
    real(dp), dimension(:,:,:), allocatable :: Rred_real
    integer, dimension(3) :: rnew
    logical :: file_exists
    integer :: nqibz
    integer :: ncid, varid, groupid, band1, band2, cart, mode, atom, ikpt, iqpt, nband1, nband2, band3
    integer :: i, iR, j, k, iq, ik, iqvec
    real(dp), dimension(3) :: qvec
    
    nqibz = size(qweights)
    
    ! Get or build WF
    inquire(file='WF_real.nc', exist=file_exists)
    if (file_exists) then
        call read_WF_real(WF_real)
        write(*,*) '... read electron wavefunction'
    else
        write(*,*) 'Run calculation in real space to build the WF first'
        stop !call exit()
        !    t0 = walltime()
    !    call build_WF_real(WF_recip,dr%ngx,dr%ngy,dr%ngz,edr%nband,edr%nk_tot,kG_red,kvectors,WF_real) ! @ Later get_int_den also reads the reduced coordinates of the planewaves, but only in the reciprocal case...so I guess we just reac it twice    
    !    write(*,*) 'Time to build WF_real: ', (walltime() - t0)/60.0
    endif

    !write(*,*) 'WF: ', WF_real(1:10,1,1,1,1)
    !call exit()
    
    ! Get e-p matrix element
    allocate(temp_matrixelements(2,edr%nband,edr%nband,uc%na*3,edr%nk_tot,size(qweights)))
    call check(nf90_open(trim(gstore_file), nf90_nowrite, ncid))
      call check(nf90_inq_grp_ncid(ncid,'gqk_spin1',groupid))
      call check(nf90_inq_varid(groupid,'gvals',varid))
      !start = (/1,1,1,1,1,qind/)
      !count = (/2,edr%nband,edr%nband,uc%na*3,edr%nk_tot,1/)
      call check(nf90_get_var(groupid,varid,temp_matrixelements)) !,start=start,count=count))
    call check(nf90_close(ncid))

    allocate(matrixelements(3,uc%na,edr%nband,edr%nband,edr%nk_tot,size(qweights)))
    do atom=1,uc%na
    do cart=1,3
        matrixelements(cart,atom,:,:,:,:) = dcmplx(temp_matrixelements(1,:,:,(atom-1)*3+cart,:,:), &
                         temp_matrixelements(2,:,:,(atom-1)*3+cart,:,:))
    enddo
    enddo

    
    ! Get temp = V.u
    !allocate(temp(edr%nband,edr%nband,edr%nk_tot,nqibz,uc%na*3))
    allocate(temp(4,4,edr%nk_tot,nqibz,uc%na*3))
    temp = 0.0_dp
    !do band1 = 1,1 !edr%nband
    !do band2=1,1 !edr%nband
    do band2=1,4 !edr%nband
    do band3=1,4 !edr%nband
    do ikpt=1,edr%nk_tot
    do iqpt=1,nqibz
        do mode=1,uc%na*3

            ! NOTE(Bug Fix): Keeping the mode index is required because a summation occurs downstream.
            !So temp needs an extra mode index
            !Maybe this will fix the issue...if this works, then there must be some mistake in the forbidden code
            
            temp(band3,band2,ikpt,iqpt,mode) = temp(band3,band2,ikpt,iqpt,mode) + sum(matrixelements(:,:,band3,band2,ikpt,iqpt)*eigvecs(:,:,mode,iqpt))
        enddo
    enddo
    enddo
    enddo
    enddo

    ! (V.u)* (V.u) qweight
    nband1=4
    nband2=4
    allocate(Vu_squared(nband1,nband2,edr%nk_tot))
    Vu_squared = 0.0_dp
    do band1=1,4
    do band2=1,4
    do mode=1,uc%na*3
    do iqpt=1,nqibz
        Vu_squared(band1,band2,:) = Vu_squared(band1,band2,:) + sum(conjg(temp(:,band1,:,iqpt,mode))*temp(:,band2,:,iqpt,mode),dim=1)*qweights(iqpt)/uc%nsym
    enddo
    enddo
    enddo
    enddo
    
    ! Final product
    allocate(WFtimesVu(dr%ngx,dr%ngy,dr%ngz))
    WFtimesVu = 0.0_dp
    do band1=1,4
    do band2=1,4 !edr%nband
    do ikpt=1,edr%nk_tot
        WFtimesVu = WFtimesVu + WF_real(:,:,:,band1,ikpt)*conjg(WF_real(:,:,:,band2,ikpt))*Vu_squared(band1,band2,ikpt) 
    enddo
    enddo
    enddo

    allocate(Rred_real(3,3,uc%nsym))
    do iR=1,uc%nsym
        Rred_real(:,:,iR) = matmul(invert3x3matrix(uc%prim_vects),matmul(Rsym_cart(:,:,iR),uc%prim_vects))
    enddo
    
    ! Rotate
    allocate(WFtimesVu_copy(dr%ngx,dr%ngy,dr%ngz))
    allocate(WFtimesVu_R(dr%ngx,dr%ngy,dr%ngz))
    WFtimesVu_copy = WFtimesVu
    WFtimesVu = 0.0_dp
    do iR=1,uc%nsym
        do k=1,dr%ngz
        do j=1,dr%ngy
        do i=1,dr%ngx
            rnew = nint(matmul(Rred_real(:,:,iR),(/i-1,j-1,k-1/)))
            rnew = (/ modp(rnew(1),dr%ngx), modp(rnew(2),dr%ngy), modp(rnew(3),dr%ngz) /) 
            WFtimesVu_R(i,j,k) = WFtimesVu_copy(rnew(1)+1,rnew(2)+1,rnew(3)+1)
        enddo
        enddo
        enddo
        WFtimesVu = WFtimesVu + WFtimesVu_R
    enddo

    write(*,*) ''
    write(*,*) 'qweights: ', qweights
    write(*,*) ''
    write(*,*) 'nsym: ', uc%nsym
    write(*,*) ''
    
    write(*,*) 'WFtimesVu: ', WFtimesVu(1:10,1,1)

end subroutine test_symmetries_psiVu

subroutine test_symmetries_rho(uc,dr,edr,opts,WF_real,kvectors,qweights,qvectors,Rsym_cart)

    type(lj_crystalstructure), intent(in) :: uc
    type(lj_deltarho), intent(in) :: dr
    type(lj_electron_dispersions), intent(in) :: edr
    type(lj_opts), intent(in) :: opts
    complex(dp), dimension(:,:,:,:,:), intent(in) :: WF_real
    real(dp), dimension(:,:), intent(in) :: kvectors, qvectors
    real(dp), dimension(:), intent(in) :: qweights
    real(dp), dimension(:,:,:), intent(in) :: Rsym_cart

    type(krank_t) :: krank
    real(dp), dimension(:,:,:), allocatable :: rho, rho_copy, rhoR
    real(dp), dimension(:,:,:), allocatable :: Rred_real
    real(dp), dimension(3) :: qvec
    integer, dimension(3) :: rnew
    integer :: nqibz, i, j, k, iR, iqpt, ik

    
    nqibz = size(qweights)

    call get_krank(trim(gstore_file), edr%nk_tot, kvectors, krank)
    !i_kplusq = krank_get_index(krank, kplusq)    
    !do dir=1,3
    !    if ( abs(qvectR(dir))   < 1e-6 ) qvectR(dir) = 0.0_dp
    !    if ( abs(qvectR(dir)-1) < 1e-6 ) qvectR(dir) = 1.0_dp
    !    if ( abs(qvectR(dir)+1) < 1e-6 ) qvectR(dir) = -1.0_dp
    !enddo
    
    allocate(rho(dr%ngx,dr%ngy,dr%ngz))
    rho=0.0_dp
    do iqpt=1,nqibz
        qvec = qvectors(:,iqpt)
        ik = krank_get_index(krank, qvec) !
        do j=1,opts%nvalence ! number of valence bands  
            rho(:,:,:)=rho(:,:,:)+ conjg(WF_real(:,:,:,j,ik))*WF_real(:,:,:,j,ik)*qweights(iqpt)/uc%nsym
        enddo
    enddo
    rho = 2.0_dp*rho/uc%volume
    
    allocate(Rred_real(3,3,uc%nsym))
    do iR=1,uc%nsym
        Rred_real(:,:,iR) = matmul(invert3x3matrix(uc%prim_vects),matmul(Rsym_cart(:,:,iR),uc%prim_vects))
    enddo

    allocate(rho_copy(dr%ngx,dr%ngy,dr%ngz))
    allocate(rhoR(dr%ngx,dr%ngy,dr%ngz))
    rho_copy = rho
    write(*,*) 'rho_copy: ', rho_copy(1:10,1,1)
    rho = 0.0_dp
    do iR=1,uc%nsym
        do k=1,dr%ngz
        do j=1,dr%ngy
        do i=1,dr%ngx
            rnew = nint(matmul(Rred_real(:,:,iR),(/i-1,j-1,k-1/)))
            rnew = (/ modp(rnew(1),dr%ngx), modp(rnew(2),dr%ngy), modp(rnew(3),dr%ngz) /) 
            rhoR(i,j,k) = rho_copy(rnew(1)+1,rnew(2)+1,rnew(3)+1)
        enddo
        enddo
        enddo
        rho = rho + rhoR
    enddo

    ! TODO(Bug): Implement missing rotation handling for this section.

    !write(*,*) 'sum rho: ', sum(rho)
    write(*,*) 'rho: ', rho(1:10,1,1)
    !write(*,*) ''
    !write(*,*) 'WF_real: ', WF_real(1:10,1,1,1,53)
    
end subroutine test_symmetries_rho

subroutine test_denom(uc,dr,edr,qvectors,qweights,kvectors)

    type(lj_crystalstructure), intent(in) :: uc
    type(lj_deltarho), intent(in) :: dr
    type(lj_electron_dispersions), intent(in) :: edr
    !type(lj_opts) :: opts
    real(dp), dimension(:,:), intent(in) :: kvectors, qvectors
    real(dp), dimension(:), intent(in) :: qweights
    
    real(dp), dimension(:,:,:,:,:), allocatable :: denominator1, denominator2
    type(krank_t) :: krank
    real(dp), dimension(3) :: kplusq
    real(dp) :: f0, f1, f2, tot
    integer :: nqibz
    integer :: iq, kpoint, i_kplusq, band1, band2, band3


    nqibz = size(qweights)
    
    call get_krank(trim(gstore_file), edr%nk_tot, kvectors, krank)
    
    allocate(denominator1(edr%nband,edr%nband,edr%nband,edr%nk_tot,nqibz))
    allocate(denominator2(edr%nband,edr%nband,edr%nband,edr%nk_tot,nqibz))
    denominator1=0.0_dp
    denominator2=0.0_dp
    
    do iq=1,nqibz
    do kpoint=1,edr%nk_tot
        kplusq = kvectors(:,kpoint) + qvectors(:,iq) ! CANCEL
        i_kplusq = krank_get_index(krank, kplusq) ! TODO(Verification): Double-check this index retrieval logic and confirm the approach with Matthieu.

        do band1=1,edr%nband
        do band2=1,edr%nband
        do band3=1,edr%nband
                
            f0=edr%energies(band3,i_kplusq)-edr%energies(band1,kpoint) ! Term1, -Term2, -Term3
            f1=edr%energies(band3,i_kplusq)-edr%energies(band2,kpoint) ! Term1
            f2=edr%energies(band1,kpoint)-edr%energies(band2,kpoint) ! Term2, Term5, -Term7

            if (band1 /= band2) denominator1(band3,band2,band1,kpoint,iq)=real(1.0_dp/(f0+lo_imag*dr%sigma))*real(1.0_dp/(f1+lo_imag*dr%sigma))
            denominator2(band3,band2,band1,kpoint,iq)=real(1.0_dp/(f2+lo_imag*dr%sigma))*real(1.0_dp/(-f0+lo_imag*dr%sigma))

        enddo
        enddo
        enddo
    enddo
    enddo

    tot = 0.0_dp
    do iq=1,nqibz
        !tot = tot + sum(denominator1(:,:,:,:,iq)*denominator2(:,:,:,:,iq))*qweights(iq)
        tot = tot + sum(denominator1(:,:,:,:,iq) + 0.0_dp*denominator2(:,:,:,:,iq))*qweights(iq)
    enddo

    write(*,*) 'Tot den: ', tot
    
end subroutine test_denom


subroutine test_denVu(uc,dr,edr,qvectors,qweights,kvectors,eigvecs)

    type(lj_crystalstructure), intent(in) :: uc
    type(lj_deltarho), intent(in) :: dr
    type(lj_electron_dispersions), intent(in) :: edr
    !type(lj_opts), intent(in) :: opts
    !complex(dp), dimension(:,:,:,:,:), intent(in) :: WF_real
    real(dp), dimension(:,:), intent(in) :: kvectors, qvectors
    real(dp), dimension(:), intent(in) :: qweights
    !real(dp), dimension(:,:,:), intent(in) :: Rsym_cart
    
    complex(dp), dimension(:,:,:,:,:,:), allocatable :: matrixelements
    real(dp), dimension(:,:,:,:,:,:), allocatable :: temp_matrixelements
    complex(dp), dimension(:,:,:,:), intent(in) :: eigvecs ! eigvecs(3,natom3/3,natom3,nqibz))

    real(dp), dimension(:,:,:,:,:), allocatable :: denominator1, denominator2
    type(krank_t) :: krank
    real(dp), dimension(3) :: kplusq
    real(dp) :: f0, f1, f2, tot
    integer :: nqibz
    integer :: iq, ik, i_kplusq, band1, band2, band3

    complex(dp), dimension(:,:,:,:), allocatable :: Vu_squared
    complex(dp), dimension(:,:,:,:,:), allocatable :: temp
    integer :: ncid, varid, groupid, cart, mode, atom 


    ! GET MATRIXELEMENTS
    ! Grab the matrix elements for this q from file
    allocate(temp_matrixelements(2,edr%nband,edr%nband,uc%na*3,edr%nk_tot,size(qweights)))
    call check(nf90_open(trim(gstore_file), nf90_nowrite, ncid))
      call check(nf90_inq_grp_ncid(ncid,'gqk_spin1',groupid))
      call check(nf90_inq_varid(groupid,'gvals',varid))
      !start = (/1,1,1,1,1,qind/)
      !count = (/2,edr%nband,edr%nband,uc%na*3,edr%nk_tot,1/)
      call check(nf90_get_var(groupid,varid,temp_matrixelements)) !,start=start,count=count))
    call check(nf90_close(ncid))

    allocate(matrixelements(3,uc%na,edr%nband,edr%nband,edr%nk_tot,size(qweights)))
    do atom=1,uc%na
    do cart=1,3
        matrixelements(cart,atom,:,:,:,:) = dcmplx(temp_matrixelements(1,:,:,(atom-1)*3+cart,:,:), &
                         temp_matrixelements(2,:,:,(atom-1)*3+cart,:,:))
    enddo
    enddo
    
    nqibz = size(qweights)

    ! BUILD DENOMINATORS
    call get_krank(trim(gstore_file), edr%nk_tot, kvectors, krank)
    
    allocate(denominator1(edr%nband,edr%nband,edr%nband,edr%nk_tot,nqibz))
    allocate(denominator2(edr%nband,edr%nband,edr%nband,edr%nk_tot,nqibz))
    denominator1=0.0_dp
    denominator2=0.0_dp
    
    do iq=1,nqibz
    do ik=1,edr%nk_tot
        kplusq = kvectors(:,ik) + qvectors(:,iq) ! CANCEL
        i_kplusq = krank_get_index(krank, kplusq) ! TODO(Verification): Double-check this index retrieval logic and confirm the approach with Matthieu.

        do band1=1,edr%nband
        do band2=1,edr%nband
        do band3=1,edr%nband
                
            f0=edr%energies(band3,i_kplusq)-edr%energies(band1,ik) ! Term1, -Term2, -Term3
            f1=edr%energies(band3,i_kplusq)-edr%energies(band2,ik) ! Term1
            f2=edr%energies(band1,ik)-edr%energies(band2,ik) ! Term2, Term5, -Term7

            if (band1 /= band2) denominator1(band3,band2,band1,ik,iq)=real(1.0_dp/(f0+lo_imag*dr%sigma))*real(1.0_dp/(f1+lo_imag*dr%sigma))
            denominator2(band3,band2,band1,ik,iq)=real(1.0_dp/(f2+lo_imag*dr%sigma))*real(1.0_dp/(-f0+lo_imag*dr%sigma))

        enddo
        enddo
        enddo
    enddo
    enddo

    ! TODO(Bug): Mode is missing in this context.

    allocate(temp(edr%nband,edr%nband,edr%nk_tot,nqibz,uc%na*3))
    do iq=1,nqibz
    do ik=1,edr%nk_tot
    do band2=1,edr%nband
    do band3=1,edr%nband        
    do mode=1,uc%na*3      
        temp(band3,band2,ik,iq,mode) = sum(matrixelements(:,:,band3,band2,ik,iq)*eigvecs(:,:,mode,iq))
        !Vu_squared(band3,band2,ik,iq) = Vu_squared + conjg(temp)*temp
    enddo
    enddo
    enddo
    enddo
    enddo

    allocate(Vu_squared(edr%nband,edr%nband,edr%nk_tot,nqibz))
    do band1=1,edr%nband
    do band2=1,edr%nband
       Vu_squared(:,band1,:,:) = sum(conjg(temp(:,band1,:,:,:))*temp(:,band1,:,:,:),dim=4) ! We need band1=band2 if we are not mulitplying by the WFs
    enddo
    enddo
    
    
    !allocate(Vu_squared(edr%nband,edr%nband,edr%nband,edr%nk_tot,nqibz))
    !do band1=1,edr%nband
    !do band2=1,edr%nband
        !Vu_squared(:,band2,band1,:,:) = sum(conjg(temp(:,band2,:,:,:))*temp(:,band1,:,:,:),dim=4) ! We need band1=band2 if we are not mulitplying by the WFs
    !enddo
    !enddo


    tot = 0.0_dp
    do iq=1,nqibz
    do band1=1,edr%nband
    do band2=1,edr%nband       
        !tot = tot + sum(Vu_squared(:,:,:,:,iq)*denominator1(:,:,:,:,iq)*denominator2(:,:,:,:,iq))*qweights(iq)
        tot = tot + sum(Vu_squared(:,band1,:,iq)*denominator1(:,band2,band1,:,iq))*qweights(iq)
    enddo
    enddo
    enddo
    
    write(*,*) 'tot: ', tot

    
end subroutine test_denVu


subroutine test_WFdenVu(uc,edr,dr,qvectors,qweights,kvectors,eigvecs,Rsym_cart)

    class(lj_crystalstructure),intent(in) :: uc
    type(lj_electron_dispersions), intent(in) :: edr
    type(lj_deltarho) :: dr
    complex(dp), dimension(:,:,:,:), intent(in) :: eigvecs ! eigvecs(3,natom3/3,natom3,nqibz))
    real(dp), dimension(:), allocatable, intent(in) :: qweights
    real(dp), dimension(:,:,:), intent(in) :: Rsym_cart
    real(dp), dimension(:,:), intent(in) :: qvectors, kvectors
    
    type(krank_t) :: krank
    complex(dp), dimension(:,:,:), allocatable :: denVu
    complex(dp), dimension(:,:,:,:,:), allocatable :: Vu_squared
    complex(dp), dimension(:,:,:,:,:), allocatable :: temp
    complex(dp), dimension(:,:,:,:,:,:), allocatable :: matrixelements
    real(dp), dimension(:,:,:,:,:,:), allocatable :: temp_matrixelements
    complex(dp), dimension(:,:,:,:,:), allocatable :: denominator1, denominator2, denominator3
    complex(dp), dimension(:,:,:,:,:), allocatable :: WF_real, WF_real_sym
    complex(dp), dimension(:,:,:), allocatable :: WFtimesVu, WFtimesVu_copy, WFtimesVu_R
    complex(dp), dimension(:), allocatable :: prod
    real(dp), dimension(:,:,:), allocatable :: Rred_real
    integer, dimension(3) :: rnew
    logical :: file_exists
    integer :: nqibz
    integer :: ncid, varid, groupid, band1, band2, cart, mode, atom, ikpt, iqpt, nband1, nband2, band3
    integer :: i, iR, j, k, iq, ik, iqvec, i_kplusq
    real(dp), dimension(3) :: qvec, kplusq
    real(dp) :: f0, f1, f2
    integer, dimension(6) :: start, count
    
    nqibz = size(qweights)
    
    ! Get or build WF
    inquire(file='WF_real.nc', exist=file_exists)
    if (file_exists) then
        call read_WF_real(WF_real)
        write(*,*) '... read electron wavefunction'
    else
        write(*,*) 'Run calculation in real space to build the WF first'
        stop !call exit()
    endif

    ! Get or build WF_sym
    !inquire(file='WF_real_sym.nc', exist=file_exists)
    !if (file_exists) call read_WF_real(WF_real_sym,'WF_real_sym.nc')
    !
    !
    !write(*,*) 'WF_real: ', abs(WF_real(1:10,1,1,1,1))
    !write(*,*) 'WF_real: ', abs(WF_real(1,1:10,1,1,1))
    !write(*,*) 'WF_real_sym: ', abs(WF_real_sym(1:10,1,1,1,1))
    !write(*,*) 'WF_real_sym: ', abs(WF_real_sym(1,1:10,1,1,1))
    !stop
    
    
    !WAIT: why is this working if you are not reading the full array...
    
    ! Get e-p matrix element
    allocate(temp_matrixelements(2,edr%nband,edr%nband,uc%na*3,edr%nk_tot,nqibz))
    call check(nf90_open(trim(gstore_file), nf90_nowrite, ncid))
      call check(nf90_inq_grp_ncid(ncid,'gqk_spin1',groupid))
      call check(nf90_inq_varid(groupid,'gvals',varid))
      start=(/1,1,1,1,1,1/)
      count=(/2,edr%nband,edr%nband,uc%na*3,edr%nk_tot,nqibz/)
      call check(nf90_get_var(groupid,varid,temp_matrixelements,start=start,count=count))
    call check(nf90_close(ncid))

    allocate(matrixelements(3,uc%na,edr%nband,edr%nband,edr%nk_tot,size(qweights)))
    do atom=1,uc%na
    do cart=1,3
        matrixelements(cart,atom,:,:,:,:) = dcmplx(temp_matrixelements(1,:,:,(atom-1)*3+cart,:,:), &
                         temp_matrixelements(2,:,:,(atom-1)*3+cart,:,:))
    enddo
    enddo

    matrixelements(:,:,:,:,:,1) = 0.0_dp
    
    !write(*,*) matrixelements(1,1,1:4,1:4,1,1)
    !stop
    
    !matrixelements = merge(matrixelements,cmplx(0.0_dp, 0.0_dp, kind=dp),abs(matrixelements)>= 1.0d-5)
    !matrixelements = cmplx(merge(real(matrixelements), 0.0_dp, abs(real(matrixelements)) >= 1.0d-5), &
    !                   merge(aimag(matrixelements), 0.0_dp, abs(aimag(matrixelements)) >= 1.0d-5), kind=dp)

    !write(*,*) matrixelements(1,1,1:4,1:4,1,1)
    !stop
    
    !denominators
    allocate(denominator1(edr%nband,edr%nband,edr%nband,edr%nk_tot,nqibz))
    allocate(denominator2(edr%nband,edr%nband,edr%nband,edr%nk_tot,nqibz))
    allocate(denominator3(edr%nband,edr%nband,edr%nband,edr%nk_tot,nqibz))
    denominator1=0.0_dp
    denominator2=0.0_dp
    denominator3=0.0_dp
    
    call get_krank(trim(gstore_file), edr%nk_tot, kvectors, krank)
    
    do iq=1,nqibz
    do ik=1,edr%nk_tot
        kplusq = kvectors(:,ik) + qvectors(:,iq) ! CANCEL
        i_kplusq = krank_get_index(krank, kplusq) ! TODO(Verification): Double-check this index retrieval logic and confirm the approach with Matthieu.

        do band1=1,edr%nband
        do band2=1,edr%nband
        do band3=1,edr%nband

            !write(*,*) 'band3: ', band3
            f0=edr%energies(band3,i_kplusq)-edr%energies(band1,ik) ! Term1, -Term2, -Term3
            f1=edr%energies(band3,i_kplusq)-edr%energies(band2,ik) ! Term1
            f2=edr%energies(band1,ik)-edr%energies(band2,ik) ! Term2, Term5, -Term7

            !if (band1 /= band2)
            !if (band1==band2)
            denominator1(band3,band2,band1,ik,iq)=real(1.0_dp/(f0+lo_imag*dr%sigma))*real(1.0_dp/(f1+lo_imag*dr%sigma))
            denominator2(band3,band2,band1,ik,iq)=real(1.0_dp/(f2+lo_imag*dr%sigma))*real(1.0_dp/(-f0+lo_imag*dr%sigma))
            denominator3(band3,band1,band1,ik,iq)=real(1.0_dp/(f0+lo_imag*dr%sigma))*real(1.0_dp/(f0+lo_imag*dr%sigma))
            
        enddo
        enddo
        enddo
    enddo
    enddo
    
    !write(*,*) 'denominator1: ', denominator1(:,:,:,1,1)
    !stop

    
    ! Get temp = V.u
    !allocate(temp(edr%nband,edr%nband,edr%nk_tot,nqibz,uc%na*3))
    allocate(temp(4,4,edr%nk_tot,nqibz,uc%na*3))
    temp = 0.0_dp
    !do band1 = 1,1 !edr%nband
    !do band2=1,1 !edr%nband
    do band2=1,4 !edr%nband
    do band3=1,4 !edr%nband
    do ik=1,edr%nk_tot
    do iq=1,nqibz
        do mode=1,uc%na*3            
            temp(band3,band2,ik,iq,mode) =  sum(matrixelements(:,:,band3,band2,ik,iq)*eigvecs(:,:,mode,iq))
        enddo
    enddo
    enddo
    enddo
    enddo

    ! (V.u)* (V.u) qweight
    allocate(Vu_squared(edr%nband,edr%nband,edr%nband,edr%nk_tot,nqibz))
    Vu_squared = 0.0_dp
    do band1=1,4
    do band2=1,4
    do mode=1,uc%na*3
    do iqpt=1,nqibz
        !Vu_squared(band1,band2,:) = Vu_squared(band1,band2,:) + sum(conjg(temp(:,band1,:,iqpt,mode))*temp(:,band2,:,iqpt,mode),dim=1)*qweights(iqpt)/uc%nsym
        Vu_squared(:,band2,band1,:,:) = sum(conjg(temp(:,band1,:,:,:))*temp(:,band2,:,:,:),dim=4)
    enddo
    enddo
    enddo
    enddo

    allocate(denVu(edr%nband,edr%nband,edr%nk_tot))
    denVu = 0.0_dp
    do iq=1,nqibz
        denVu = denVu + sum(Vu_squared(:,:,:,:,iq)*(1.0_dp*0.5_dp*denominator1(:,:,:,:,iq) + 0.0_dp*denominator2(:,:,:,:,iq) -1.0_dp*0.5_dp*denominator3(:,:,:,:,iq) ),dim=1)*qweights(iq)/uc%nsym
    enddo    

    
    !write(*,*) 'denVu: ', abs(denVu)
    !write(*,*) 'Vu_squared: ', abs(Vu_squared(:,1,1,:,2))
    !write(*,*) 'denominator1: ', abs(denominator1)
    !write(*,*) 'WF_real: ', abs(WF_real(1:10,1,1,1,1))

    !stop
    
    ! Final product
    write(*,*) 'WFtimesVu:' 
    allocate(WFtimesVu(dr%ngx,dr%ngy,dr%ngz))
    WFtimesVu = 0.0_dp
    do band1=1,edr%nband
    do band2=1,edr%nband
    do ik=1,edr%nk_tot
        WFtimesVu = WFtimesVu + WF_real(:,:,:,band1,ik)*conjg(WF_real(:,:,:,band2,ik))*denVu(band2,band1,ik)
        !write(*, '(F18.14, " + ", F18.14, " i")' ) WFtimesVu(1,1,1) !real(WFtimesVu(1,1,1)), aimag(WFtimesVu(1,1,1))
    enddo
    enddo
    enddo

    allocate(Rred_real(3,3,uc%nsym))
    do iR=1,uc%nsym
        Rred_real(:,:,iR) = matmul(invert3x3matrix(uc%prim_vects),matmul(Rsym_cart(:,:,iR),uc%prim_vects))
    enddo
    
    ! Rotate
    allocate(WFtimesVu_copy(dr%ngx,dr%ngy,dr%ngz))
    allocate(WFtimesVu_R(dr%ngx,dr%ngy,dr%ngz))
    WFtimesVu_copy = WFtimesVu
    WFtimesVu = 0.0_dp
    do iR=1,uc%nsym
        do k=1,dr%ngz
        do j=1,dr%ngy
        do i=1,dr%ngx
            rnew = nint(matmul(Rred_real(:,:,iR),(/i-1,j-1,k-1/)))
            rnew = (/ modp(rnew(1),dr%ngx), modp(rnew(2),dr%ngy), modp(rnew(3),dr%ngz) /) 
            WFtimesVu_R(i,j,k) = WFtimesVu_copy(rnew(1)+1,rnew(2)+1,rnew(3)+1)
        enddo
        enddo
        enddo
        WFtimesVu = WFtimesVu + WFtimesVu_R
    enddo
    
    write(*,*) 'WFtimesVu: ', WFtimesVu(1:10,1,1)

    
end subroutine test_WFdenVu


! HAVE TO FINISH
subroutine test_WF_WFsym(edr,WF_recip)

    type(lj_electron_dispersions), intent(in) :: edr
    complex(dp), dimension(:,:,:), intent(in) :: WF_recip

    real(dp), dimension(:,:,:,:,:,:), allocatable :: temp
    complex(dp), dimension(:,:,:), allocatable :: WF_recip_sym
    integer :: ncid, varid, nband_with_buff, nG
    character(len=50) :: dum_str
    
    nG = size(WF_recip,dim=1)
    
    call check(nf90_open('runo_WFK_sym.nc', nf90_nowrite, ncid))
        !call check(nf90_inq_dimid(ncid,'number_of_kpoints',varid))                                     
        !call check(nf90_inquire_dimension(ncid,varid,dum_str,nkpt))                                    
        call check(nf90_inq_dimid(ncid,'max_number_of_states',varid))                       
        call check(nf90_inquire_dimension(ncid,varid,dum_str,nband_with_buff))                         
        !call check(nf90_inq_dimid(ncid,'max_number_of_coefficients',varid))                            
        !call check(nf90_inquire_dimension(ncid,varid,dum_str,nG))                                      
        call check(nf90_inq_varid(ncid,'coefficients_of_wavefunctions',varid))                         
        allocate(temp(2,nG,1,nband_with_buff,edr%nk_tot,1))                                                  
        call check(nf90_get_var(ncid,varid,temp))                                                      
        allocate(WF_recip_sym(nG,edr%nband,edr%nk_tot))                                       
        WF_recip_sym = dcmplx(temp(1,:,1,1:edr%nband,:,1),temp(2,:,1,1:edr%nband,:,1))
    call check(nf90_close(ncid))

    write(*,*) 'WF_recip'
    write(*,*) WF_recip(1,1,1:10)
    write(*,*) 'WF_recip_sym'
    write(*,*) WF_recip_sym(1,1,1:10)

        
!     nG = size(WF_recip,dim=1)
!    call check(nf90_open(trim(wfk_file), nf90_nowrite, ncid)) ! ORIGINAL                                                                   
!    call check(nf90_open('runo_WFK_sym.nc', nf90_nowrite, ncid)) ! RESTORE                                                               
!      call check(nf90_inq_dimid(ncid,'number_of_reduced_dimensions',varid))
!      call check(nf90_inquire_dimension(ncid,varid,dum_str,n_reddim))                    
!      allocate(G_red(n_reddim,nG,nk_tot))
!      call check(nf90_inq_varid(ncid,'reduced_coordinates_of_plane_waves',varid))
!      call check(nf90_get_var(ncid,varid,G_red))
!    call check(nf90_close(ncid))

end subroutine test_WF_WFsym








































                    
subroutine remove_value(list, value)
    integer, allocatable, intent(inout) :: list(:)
    integer, intent(in) :: value
    integer :: index, n, i

    ! Find the index of the value in the list
    index = -1
    do i = 1, size(list)
        if (list(i) == value) then
            index = i
            stop!exit
        end if
    end do

    ! If the value is found, remove it
    if (index /= -1) then
        ! Shift the elements to the left to remove the value
        list(index:) = [list(index + 1:), 0]
        ! Resize the list to remove the last element
        n = size(list) - 1
        if (n > 0) then
            list = list(1:n)
        else
            deallocate(list)
        end if
    else
        print *, "Warning: Value not found in the list."
    end if
end subroutine remove_value


!next test: compare e-p matrix elements...



! WE CAN'T USE THIS AS IT IS. Because we have the atomic indices, which are not contracted. So the object is not a scalar, and should be rotaed. But we saw tha doing the rotations are not so trivial. I would need to figure that out . Adding the Cartesian components is not a scalar...
!
!subroutine test_symmetries_Vpsi(uc,edr,dr,qweights,eigvecs,Rsym_cart)
!
!    class(lj_crystalstructure),intent(in) :: uc
!    type(lj_electron_dispersions), intent(in) :: edr
!    type(lj_deltarho) :: dr
!    complex(dp), dimension(:,:,:,:), intent(in) :: eigvecs ! eigvecs(3,natom3/3,natom3,nqibz))
!    real(dp), dimension(:), allocatable, intent(in) :: qweights
!    real(dp), dimension(:,:,:), intent(in) :: Rsym_cart
!
!    complex(dp), dimension(:,:,:,:,:,:), allocatable :: matrixelements
!    real(dp), dimension(:,:,:,:,:,:), allocatable :: temp_matrixelements
!    complex(dp), dimension(:,:,:,:,:), allocatable :: WF_real
!    complex(dp), dimension(:,:,:), allocatable :: WFtimesV, WFtimesV_copy, WFtimesV_R
!    complex(dp), dimension(:), allocatable :: prod
!    real(dp), dimension(:,:,:), allocatable :: Rred_real
!    integer, dimension(3) :: rnew
!    logical :: file_exists
!    integer :: nqibz
!    integer :: ncid, varid, groupid, band1, band2, cart, mode, atom, ikpt, iqpt
!    integer :: i, iq, iR, j, k
!
!    nqibz = size(qweights)
!    
!    ! Get or build WF
!    inquire(file='WF_real.nc', exist=file_exists)
!    if (file_exists) then
!        call read_WF_real(WF_real)
!        write(*,*) '... read electron wavefunction'
!    else
!        write(*,*) 'Run calculation in real space to build the WF first'
!        stop !call exit()
!        !    t0 = walltime()
!    !    call build_WF_real(WF_recip,dr%ngx,dr%ngy,dr%ngz,edr%nband,edr%nk_tot,kG_red,kvectors,WF_real) ! @ Later get_int_den also reads the reduced coordinates of the planewaves, but only in the reciprocal case...so I guess we just reac it twice    
!    !    write(*,*) 'Time to build WF_real: ', (walltime() - t0)/60.0
!    endif
!
!    ! Get e-p matrix element
!    allocate(temp_matrixelements(2,edr%nband,edr%nband,uc%na*3,edr%nk_tot,size(qweights)))
!    call check(nf90_open(trim(gstore_file), nf90_nowrite, ncid))
!      call check(nf90_inq_grp_ncid(ncid,'gqk_spin1',groupid))
!      call check(nf90_inq_varid(groupid,'gvals',varid))
!      !start = (/1,1,1,1,1,qind/)
!      !count = (/2,edr%nband,edr%nband,uc%na*3,edr%nk_tot,1/)
!      call check(nf90_get_var(groupid,varid,temp_matrixelements)) !,start=start,count=count))
!    call check(nf90_close(ncid))
!
!    allocate(matrixelements(3,uc%na,edr%nband,edr%nband,edr%nk_tot,size(qweights)))
!    do atom=1,uc%na
!    do cart=1,3
!        matrixelements(cart,atom,:,:,:,:) = dcmplx(temp_matrixelements(1,:,:,(atom-1)*3+cart,:,:), &
!                         temp_matrixelements(2,:,:,(atom-1)*3+cart,:,:))
!    enddo
!    enddo
!
!    ! Product of matrix elements
!    allocate(prod(edr%nk_tot))
!    prod = 0.0_dp
!    do band1 = 1,1 !edr%nband
!    !band1=2
!    do band2=1,1 !edr%nband
!    do iq=1,nqibz
!        prod = prod + sum(sum(sum(conjg(matrixelements(:,:,:,band1,:,iq))*matrixelements(:,:,:,band2,:,iq),dim=1),dim=1),dim=1)*qweights(iq)/uc%nsym
!        !prod(band2,:) = sum(sum(sum(sum(matrixelements(:,:,:,band2,:,:)*conjg(matrixelements(:,:,:,band1,:,:)),dim=1),dim=1),dim=1),dim=2)
!    enddo
!    enddo
!    enddo ! band1
!    
!    ! Final product
!    allocate(WFtimesV(dr%ngx,dr%ngy,dr%ngz))
!    WFtimesV = 0.0_dp
!    do band1=1,1
!    do band2=1,1 !edr%nband
!    do ikpt=1,edr%nk_tot
!        WFtimesV = WFtimesV + WF_real(:,:,:,band1,ikpt)*conjg(WF_real(:,:,:,band2,ikpt))*prod(ikpt) 
!    enddo
!    enddo
!    enddo
!
!    allocate(Rred_real(3,3,uc%nsym))
!    do iR=1,uc%nsym
!        Rred_real(:,:,iR) = matmul(invert3x3matrix(uc%prim_vects),matmul(Rsym_cart(:,:,iR),uc%prim_vects))
!    enddo
!    
!    ! Rotate
!    allocate(WFtimesV_copy(dr%ngx,dr%ngy,dr%ngz))
!    allocate(WFtimesV_R(dr%ngx,dr%ngy,dr%ngz))
!    WFtimesV_copy = WFtimesV
!    WFtimesV = 0.0_dp
!    do iR=1,uc%nsym
!        do k=1,dr%ngz
!        do j=1,dr%ngy
!        do i=1,dr%ngx
!            rnew = matmul(Rred_real(:,:,iR),(/i-1,j-1,k-1/))
!            rnew = (/ modp(rnew(1),dr%ngx), modp(rnew(2),dr%ngy), modp(rnew(3),dr%ngz) /) 
!            WFtimesV_R(i,j,k) = WFtimesV_copy(rnew(1)+1,rnew(2)+1,rnew(3)+1)
!        enddo
!        enddo
!        enddo
!        WFtimesV = WFtimesV + WFtimesV_R
!    enddo
!
!    write(*,*) ''
!    write(*,*) 'qweights: ', qweights
!    write(*,*) ''
!    write(*,*) 'nsym: ', uc%nsym
!    write(*,*) ''
!    
!    write(*,*) 'WFtimesM: ', WFtimesV(1:10,1,1)
!
!end subroutine test_symmetries_Vpsi
    
! THIS IS DONE DIRECTLY ON TOP NOW
! We need deltarho final if we are only summing over ireducible q's
! 
!subroutine apply_symmetries(uc,deltarho,rvectors,ngx,ngy,ngz,temperature)
!
!  !type(lo_deltarho) :: dr
!  type(lo_crystalstructure) :: uc
!  complex(dp), dimension(:,:,:,:), allocatable, intent(inout) :: deltarho
!  real(dp), dimension(:,:), allocatable, intent(in) :: rvectors
!  !real(dp), dimension(:,:,:,:), allocatable :: rvectors_plot
!  integer, intent(in) :: ngx,ngy,ngz
!  real(dp), dimension(:), allocatable, intent(in) :: temperature
!  complex(dp), dimension(:,:,:,:), allocatable :: deltarhoR, deltarho_copy!, deltarho_plot
!  real(dp),dimension(3) :: rvector2,transvect,temp2
!  integer,dimension(3) :: rold,rnew
!  real(dp) :: t0
!  integer :: R,ri,i
!  
!
!  t0=walltime()
!  lo_allocate(deltarhoR(ngx,ngy,ngz,size(temperature)))
!  lo_allocate(deltarho_copy(ngx,ngy,ngz,size(temperature)))
!  
!  deltarho_copy=deltarho
!  deltarho=0.0_dp
!
!  write(*,*) 'ngx,ngy,ngz ', ngx,ngy,ngz
!  
!  ! Does Olle stuff do the symmporphic thing??
!  do R=1,uc%sym%n ! @ Get 48 automatically from Olle's stuff?
!     ! Coordinates in "fractional*ngx" units, 0 to 26
!     !temp2=ngx*matmul(uc%inv_latticevectors,rvectors(ri,:))
!     do ri=1,ngx*ngy*ngz
!        temp2=ngx*matmul(uc%inv_latticevectors,rvectors(ri,:)/lo_bohr_to_A) ! Switch order of R and ri?
!        do i=1,3
!           rold(i)=nint(temp2(i))+1
!        enddo
!        ! Rotation to the cartesian coordinates
!        rvector2=matmul(uc%sym%op(R)%im,rvectors(ri,:))
!        ! Convert to fractional, and multiply by ngx to get from 0 to 26, "fractional*ngx" units
!        rvector2=ngx*matmul(uc%inv_latticevectors,rvector2) ! @ Generalize
!        ! Fractional translations in fractional*ngx units
!        transvect=uc%sym%op(R)%ftr*ngx !
!        ! Just add 1 to make indices go from 1 to ngx
!        do i=1,3
!           rnew(i)=modp(nint(rvector2(i)+transvect(i)),ngx)+1 
!        enddo
!
!        deltarhoR(rold(1),rold(2),rold(3),:) = deltarho_copy(rnew(1),rnew(2),rnew(3),:) ! @ Test this again...
!           
!      enddo ! R
!      deltarho=deltarho+deltarhoR !
!   enddo ! ri
!
!   write(*,*) ''
!   write(*,*) 'Added the rotations to obtain the final deltarho( ', tochar(walltime()-t0) ,' s)'
!   !deltarho=deltarho/edr%nk_tot
!
!end subroutine apply_symmetries


! ######################
  
!subroutine DW_factor(uc,fc,temperature)
!
!  !> crystal structure
!  type(lo_crystalstructure), intent(in) :: uc
!  !> forceconstant                                              
!  type(lo_forceconstant_secondorder), intent(inout) :: fc
!  !> list of temperatures                             
!  real(dp), dimension(:), intent(in) :: temperature
!  type(lo_phonon_dispersions_qpoint) :: ompoint
!  
!  real(dp),parameter :: amu=1822.89
!  real(dp) :: a,t0
!  complex(dp) :: Ktimesu
!  real(dp),allocatable,dimension(:,:,:,:) :: DW_vectors
!  complex(dp),allocatable,dimension(:,:) :: tau,DW_exp
!  real(dp), dimension(3,3) :: gprimd
!  real(dp),allocatable,dimension(:) :: DW
!  real(dp),dimension(3) :: Kvec,DW_vec
!  integer :: atom1,atom2,mode,tempi,DW_points,i,j,k
!  real(dp),parameter :: Hz_to_au=1.51983D-16
!  real(dp),parameter :: tol=1D-6
!
!  !gprimd = uc%latticevectors/lo_bohr ! This is actually rprimd
!  !call lo_invertmatrix_lapack(gprimd)
!  !write(*,*) 'This is gprimd ', gprimd(:,1)
!  
!  a=10.199991564 ! @ Use I guess one of 
!  Kvec=4*lo_pi/a*(/ 1,1,1 /) ! ORIGINAL
!  !Kvec = 4*lo_pi/a*(/ 1,1,1 /)/2
!  
!  DW_points=10
!  lo_allocate(DW_vectors(3,DW_points,DW_points,DW_points))
!
!  t0=walltime()
!  
!  do k=-DW_points/2.0+1,DW_points/2.0
!  do j=-DW_points/2.0+1,DW_points/2.0
!  do i=-DW_points/2.0+1,DW_points/2.0
!     !write(*,*) k,k+DW_points/2.0
!     !DW_vectors(:,i+DW_points/2.0,j+DW_points/2.0,k+DW_points/2.0) = 2*lo_pi*(gprimd(:,1)/DW_points*i + gprimd(:,2)/DW_points*j + gprimd(:,3)/DW_points*k)
!     DW_vectors(:,i+DW_points/2.0,j+DW_points/2.0,k+DW_points/2.0) = (/ i,j,k /)*1.0/DW_points
!  enddo
!  enddo
!  enddo
! 
!  !write(*,*) 'DW_vector: ', DW_vectors(:,9,9,9)
!  !DW_vec=uc%fractional_to_cartesian(DW_vectors(:,9,9,9),reciprocal=.true.)
!  !write(*,*) 'Using transformation: ', DW_vec
!  !write(*,*) 'Using cartesian directly: ', 2*lo_pi*(gprimd(:,1)/DW_points*1 + gprimd(:,2)/DW_points*1 + gprimd(:,3)/DW_points*1)
! 
!  lo_allocate(DW_exp(uc%na,size(temperature)))
!  DW_exp=0.0_dp
!
!  do tempi=1,size(temperature)
!  do k=1,DW_points
!  do j=1,DW_points
!  do i=1,DW_points
!     DW_vec=uc%fractional_to_cartesian(DW_vectors(:,i,j,k),reciprocal=.true.) ! We can just work in Cartesian...K=(2,2,2) coincides in cartesian and reduced
!     !DW_vec=DW_vectors(:,i,j,k)/(2*lo_pi*lo_bohr) 
!     call ompoint%generate(fc,uc,qvec=DW_vec)
!     do atom1=1,uc%na
!     do mode=1,uc%na*3
!        if (ompoint%omega(mode)*Hz_to_au > tol)then
!           Ktimesu=dot_product(Kvec,sqrt(2.0)*ompoint%egv( (atom1-1)*3+1:atom1*3 ,mode))
!           DW_exp(atom1,tempi) = DW_exp(atom1,tempi)+0.5*Ktimesu*conjg(Ktimesu)*(2*lo_planck(temperature(tempi),ompoint%omega(mode))+1)/(2*28.0855*amu*ompoint%omega(mode)*Hz_to_au) ! Extra factor 2 for intensity, but not for Sk
!        endif
!          !if (ompoint%omega(mode)*Hz_to_au > tol) DW_exp(atom1,tempi) = DW_exp(atom1,tempi) + dot_product(Kvec,sqrt(2.0)*ompoint%egv( (atom1-1)*3+1:atom1*3 ,mode))*conjg(dot_product(Kvec,sqrt(2.0)*ompoint%egv( (atom1-1)*3+1:atom1*3 ,mode)))*(2*lo_planck(temperature(tempi),ompoint%omega(mode))+1)/(2*28.0855*amu*ompoint%omega(mode)*Hz_to_au) ! So Kvec is in cartesian, and the eigenvectors are in cartesian as well
!        !write(*,*) 'Eigenvector: ',sqrt(2.0)*ompoint%egv( (atom1-1)*3+1:atom1*3 ,mode)
!     enddo
!     enddo
!  enddo
!  enddo
!  enddo
!  enddo ! tempi
!
!  
!
!  DW_exp=DW_exp/DW_points**3
! ! write(*,*) 'Power', DW_points**3
!
!  lo_allocate(tau(3,uc%na))
!  lo_allocate(DW(size(temperature)))
!  DW=0.0_dp
!  tau(:,1)=0.0_dp
!  tau(:,2)=a/4*(/ 1,1,1 /)
!  
!  do tempi=1,size(temperature)          
!        !DW(tempi)=exp(lo_imag*dot_product(Kvec,tau(:,1)))*exp(-0.5*DW_exp(1,tempi))+exp(lo_imag*dot_product(Kvec,tau(:,2)))*exp(-0.5*DW_exp(2,tempi))
!        !DW(tempi)=sqrt(DW(tempi)*conjg(DW(tempi)))
!        !DW(tempi)=exp(lo_imag*dot_product(Kvec,tau(:,1)))*exp(-0.5*(DW_exp(1,tempi)-DW_exp(1,1)))+exp(lo_imag*dot_product(Kvec,tau(:,2)))*exp(-0.5*(DW_exp(2,tempi)-DW_exp(1,1)))
!     DW(tempi)=exp(-0.5*DW_exp(2,tempi))
!     !DW(tempi)=exp(-0.5*DW_exp(2,tempi)/DW_points**3)!-exp(-0.5*(DW_exp(2,tempi)-DW_exp(1,1)/DW_points**3))
!     !DW(tempi)=DW(tempi)/DW(4)
!     ! DW(tempi)=exp(-0.5*(DW_exp(1,tempi)))!-exp(-0.5*(DW_exp(2,tempi)-DW_exp(1,1))) 
!  enddo
!
!  !t0=DW(4)
!  !do tempi=1,size(temperature)
!  !   DW(tempi)=DW(tempi)/t0
!  !enddo
!  
!  call ompoint%generate(fc,uc,qvec=DW_vectors(:,10,10,10))
!  
!  do i=1,11
!  write(*,*) 'Bose-Einstein: ', lo_planck(temperature(i),ompoint%omega(4))
!  enddo
!  !write(*,*) 'DW part done', walltime()!-t0
!  write(*,*) 'The DW temperature dependence is ', DW(:)
!
!end subroutine DW_factor

end module
