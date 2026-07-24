# Uncomment these for debugging (gfortran)

# With mpif90 it works
FC = gfortran-12 -ffree-line-length-none -std=f2008 -cpp -fallow-argument-mismatch -fPIC  -DGPaqua -Dclusterprogressbar
F77C = gfortran-12
# FC = mpif90 -ffree-line-length-none -std=f2008 -fall-intrinsics -cpp -fopenmp -DGPx11 -Dgfortranprogressbar

# Specify optimization
OPT = -O0
OTPLOW = -O0

# Flag that tells the compiler where to put modules...
MODULE_FLAG = -J # -module

# BLAS/LAPACK paths 
blaslapackLIBS =-framework accelerate

# NETCDF
incLPATHnetcdf = -L/opt/homebrew/lib #-L/lib/x86_64-linux-gnu
incIPATHnetcdf = -I/opt/homebrew/include
incLIBSnetcdf = -lnetcdff -lnetcdf

# fftw
incLPATHfft = -L/opt/homebrew/lib
incIPATHfft = -I/opt/homebrew/include
incLIBSfft = -lfftw3

# omp 
incLPATHomp = -L/opt/homebrew/opt/libomp/lib
incIPATHomp = -I/opt/homebrew/opt/libomp/include
incLIBSomp = -lomp







# HDF5
#incLPATHhdf = -L/lib/x86_64-linux-gnu/hdf5/serial
#incIPATHhdf = -I/usr/include/hdf5/serial/ -I/home/jeanpaul/local/include
#incLIBShdf = -lhdf5_fortran -lhdf5

# c-compiler
#CC = mpicc 

# paths to things.
#incbasedir = ../../inc/
#bindir = ../../bin
#libdir = ../../lib

# MPI
#incLPATHmpi = -L/usr/lib/x86_64-linux-gnu/openmpi/lib
#incIPATHmpi = -I/usr/lib/x86_64-linux-gnu/openmpi/include
#incLIBSmpi = -lmpi -lmpi_mpifh # -lmpi -lmpifort