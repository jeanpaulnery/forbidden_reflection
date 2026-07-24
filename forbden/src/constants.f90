module constants

implicit none
save

integer,parameter :: dp = kind(0.0D0)
complex(dp), parameter :: lo_imag = (0.0_dp,1.0_dp)
real(dp), parameter :: lo_huge=huge(1.0_dp)
integer, parameter :: lo_hugeint=huge(1)
real(dp), parameter :: lo_tol=1E-5_dp
real(dp), parameter :: lo_Hartree_to_eV=27.21138602_dp
real(dp), parameter :: lo_pi=3.141592653589793_dp
real(dp), parameter :: lo_freqtol=lo_tol*1E-4_dp
real(dp), parameter :: lo_bohr_to_A=0.52917721067_dp
real(dp), parameter :: lo_kb_eV=8.6173303E-5_dp
real(dp), parameter :: lo_eV_to_Hartree=1.0_dp/lo_Hartree_to_eV
real(dp), parameter :: lo_kb_Hartree=lo_kb_eV*lo_eV_to_Hartree
real(dp), parameter :: lj_atomic_mass_unit = 1822.89
real(dp), parameter :: lo_temperaturetol=1E-3_dp

end module constants
