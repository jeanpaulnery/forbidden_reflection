!#include "precompilerdefinitions"
module options
use constants


private
public :: lj_opts

type lj_opts
    !> tolerance
    !real(flyt) :: tolerance=-lo_huge
    !> smearing factor
    real(dp) :: sigma=0.1_dp
    !> number of buffer bands
    integer :: nbuf=4
    !> number of valence bands
    integer :: nvalence=4
    !> how much to talk
    !integer :: verbosity=-lo_hugeint
    !contains
    !    procedure :: parse
end type
    

end module
