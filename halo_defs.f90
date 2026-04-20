module halo_defs

  public

  !======================================================================
  ! useful types :
  !======================================================================
  type vector
     real(kind=8)      :: x,y,z
  end type vector

  type shape 
     real(kind=8)      :: a,b,c
  end type shape

  type baryon
     real(kind=8)      :: rvir,mvir,tvir,cvel
  end type baryon
  
  type extend
     real(kind=8)      :: mcontam
  end type extend

  type hprofile
     real(kind=8)      :: rho_0,r_c,cNFW
  end type hprofile

  type halo
     type (baryon)     :: datas
     type (shape)      :: sh
     type (vector)     :: p
     type (vector)     :: v
     type (vector)     :: L
     type (hprofile)   :: halo_profile 
     type (extend)     :: extend_data
     integer(kind=4)   :: my_number
     integer(kind=4)   :: my_timestep
     integer(kind=4)   :: nbsub
     integer(kind=4)   :: hosthalo
     integer(kind=4)   :: hostsub
     integer(kind=4)   :: level
     integer(kind=4)   :: nextsub
     real(kind=8)      :: m
     real(kind=8)      :: r
     real(kind=8)      :: spin
     real(kind=8)      :: sigma
     real(kind=8)      :: ek,ep,et
  end type halo
  !======================================================================


  !======================================================================
  ! parameters relative to the simulation analysis
  !======================================================================
  character(len=8),parameter :: gravsoft  = 'cubsplin'         ! type of gravitational softening 
  integer(kind=4)            :: nbPes                          ! obsolete vars for reading treecode format
  integer(kind=4)            :: nsteps                         ! number of timesteps
  real(kind=8)               :: alpha,tnow                     ! 
  integer(kind=4)            :: nbodies                        ! number of particles in the simulation 
  integer(kind=4)            :: nMembers                       ! minimal number of particles in a fof halo
  real(kind=8)               :: b_init                         ! linking length parameter of the fof at z=0
  character(len=4),parameter :: profile   = 'TSIS'             ! type of halo profile (only isothermal_sphere yet)
  integer(kind=4),parameter  :: ninterp   = 30000              ! nb of bins for interp. of smoothed grav. field
  integer(kind=4)            :: FlagPeriod                     ! flag for periodicity of boundary conditions 
  real(kind=8)               :: fPeriod(3)
  !----------- For gadget format: ----------------------------------------
  integer (kind=4)           :: nhr                            ! to read only the selected HR particles
  real (kind=4)              :: minlrmrat                      ! to recognize contaminated halos
  !======================================================================


  !======================================================================
  ! Definitions specific to input/output
  !======================================================================
  character(len=80)         :: data_dir
  character(len=5)          :: file_num
  integer(kind=4)           :: numstep
  integer(kind=4),parameter :: errunit = 0
  logical(kind=4) :: write_resim_masses                        ! for writing resim_masses.dat file
  integer(kind=4)           :: dchmod = int(o'755')
  character(len=5)          :: dchmod_str = '755'
  integer(kind=4)           :: fchmod = int(o'644')
  character(len=5)          :: fchmod_str = '644'
  integer(kind=4)           :: uid = -1
  integer(kind=4)           :: gid = -1
  !======================================================================


  !======================================================================
  ! Constants
  !======================================================================
  real(kind=8),parameter    :: gravconst = 430.1               ! G in units of (km/s)^2 Mpc/(10^11 Msol)
  real(kind=8),parameter    :: pi        = 3.141592654
  !======================================================================


  !======================================================================
  ! Global variables 
  !======================================================================
  real(kind=8),allocatable         :: pos(:,:),vel(:,:)
  real(kind=8)                     :: massp
  real(kind=8),allocatable         :: epsvect(:),mass(:)
  real(kind=8)                     :: omega_t,omega_lambda_t,omega_f,omega_lambda_f,omega_c_f
  real(kind=8)                     :: rho_crit,aexp,Lboxp,mboxp,af,ai,Lf,H_f,H_i
  real(kind=8)                     :: age_univ,Lbox_pt,Lbox_pt2,Hub_pt,omega_0,hubble,omega_lambda_0
  real(kind=8)                     :: vir_overdens,rho_mean
  integer(kind=4),allocatable      :: linked_list(:), liste_parts(:)
  integer(kind=4),allocatable      :: first_part(:),nb_of_parts(:)
  type (halo),allocatable          :: liste_halos(:)
  real(kind=8)                     :: phsmooth(0:1+ninterp)
  integer(kind=4)                  :: nb_of_halos, nb_of_subhalos
  integer(kind=4)                  :: numero_step  
  character(len=3)                 :: type
  !======================================================================


  !======================================================================
  ! defs for Adaptahop
  !======================================================================
   integer(kind=4), parameter :: nparmax=512*512*512
   integer(kind=4),parameter  :: nparbuffer=128**3
   integer(kind=8),parameter  :: ncellbuffermin=128**3
   ! integer(kind=4),parameter  :: nlevelmax=30,npartpercell=100
   integer(kind=4),parameter  :: npartpercell=100
   integer(kind=4)            :: lin=10,lsin=11,lin2=12
   integer(kind=4)            :: loudis=12,lounei=13,lounode=14,loupartnode=15,lounodedyn=16
   real(kind=8)            :: bignum=1.d30
   ! Physical constants (units : m s kg) ->
   real(kind=8), parameter :: gravitational_constant=6.6726d-11
   real(kind=8), parameter :: critical_density= 1.8788d-26
   real(kind=8), parameter :: mega_parsec=3.0857d22
   real(kind=8), parameter :: solar_mass=1.989d30
   real(kind=8), parameter :: convert_in_mps2=1.d6
   real(kind=8), allocatable    :: vxout(:),vyout(:),vzout(:),vdisout(:)
   integer(kind=4), allocatable :: mass_cell(:)
   real(kind=8), allocatable    :: tmass_cell(:)
   real(kind=8), allocatable    :: vcell(:,:)
   real(kind=8), allocatable    :: size_cell(:)
   real(kind=8), allocatable    :: pos_cell(:,:)
   integer(kind=4), allocatable :: sister(:)
   integer(kind=4), allocatable :: firstchild(:)
   integer(kind=4), allocatable :: idpart(:),idpart_tmp(:)
   integer(kind=4), allocatable :: iparneigh(:,:)
   real(kind=8), allocatable    :: distance(:)
   real(kind=8), allocatable    :: density(:)
   integer(kind=4), allocatable :: firstpart(:)
   integer(kind=4), allocatable :: igrouppart(:)
   integer(kind=8), allocatable :: idgroup(:),idgroup_tmp(:)
   integer(kind=4), allocatable :: igroupid(:)
   integer(kind=4), allocatable :: color(:)
   integer(kind=4), allocatable :: partnode(:)
   real(kind=8), allocatable    :: densityg(:)
   real(kind=8)    :: sizeroot
   real(kind=8)    :: xlong, ylong, zlong, boxsize, boxsize2
   real(kind=8)    :: xlongs2, ylongs2, zlongs2
   real(kind=8)    :: omega0,omegaL,mass_in_kg,GMphys
   real(kind=8)    :: aexp_hubble_const,aexp_mega_parsec_sqrt3
   real(kind=8)    :: aexp_mega_parsec,aexp_max
   integer(kind=8) :: npart
   integer(kind=4) :: nvoisins,nhop,ntype,nlevelmax
   integer(kind=8) :: ncellmx
   integer(kind=4) :: ngroups,nmembthresh,nnodes,nnodesmax
   integer(kind=4) :: ncpu,nmpi,niterations
   integer(kind=8) :: ncellbuffer
   real(kind=8)    :: rho_threshold
   logical         :: verbose,megaverbose,periodic
   real(kind=8)    :: fgas
   real(kind=8)    :: fudge,alphap,epsilon,fudgepsilon
   real(kind=8)    :: pos_shift(3),pos_renorm,velrenorm

   type grp
      sequence
      integer(kind=8) :: nhnei
      integer(kind=8) :: njunk ! To avoid missalignement in memory
      integer(kind=8), dimension(:),pointer :: isad_gr(:)
      real(kind=8), dimension(:),pointer    :: rho_saddle_gr(:)
   end type grp

   type supernode
      sequence
      integer(kind=4) :: mass
      integer(kind=4) :: level
      integer(kind=4) :: mother
      integer(kind=4) :: firstchild
      integer(kind=4) :: nsisters
      integer(kind=4) :: sister
      real(kind=8)    :: rho_saddle
      real(kind=8)    :: density
      real(kind=8)    :: densmax
      real(kind=8)    :: radius
      real(kind=8)    :: truemass
      real(kind=8)    :: position(3)
   end type supernode

   type (grp), allocatable       :: group(:)
   type (supernode), allocatable :: node(:)

!======================================================================
! Flags for halo finder selection
!======================================================================
   character(len=3)    :: method       ! flag to notify which and how the halofinder is to be used
   logical             :: fsub         ! flag to notify whether subhaloes are included               
   logical             :: cdm          ! flag to select particle closest to the cdm instead of the one with the highest density
   logical             :: DPMMC=.false.! flag to select the densest particle in the most massive cell of the halo (not with FOF)
   logical             :: SC=.false.   ! flag to select the com within concentric spheres (not with FOF)
   real(kind=8)        :: dcell_min
   real(kind=8)        :: eps_SC
   logical             :: dump_dms=.false.

!======================================================================
! array to build the structure tree
!======================================================================
integer(kind=4), allocatable :: first_daughter(:), mother(:), first_sister(:), level(:)
integer(kind=4) :: nstruct

! used for the merger history method
integer(kind=4), allocatable :: npfather(:),ex_liste_parts(:),removesub(:)
integer(kind=4), allocatable :: ex_level(:),ex_nb_of_parts(:),ex_linked_list(:)
integer(kind=4) ::  ex_nb_of_structs


#ifdef ANG_MOM_OF_R
integer(kind=4),parameter :: agor_unit = 19
character(200)            :: agor_file
integer(kind=4),parameter :: nshells = 100
#endif

logical :: isprinting=.false.
integer :: tqdm_icalced=0

contains

!///////////////////////////////////////////////////////////////////////
!***********************************************************************
  subroutine clear_halo(h)

    implicit none

    type (halo)     :: h

    h%my_number            = 0
    h%my_timestep          = 0
    h%nbsub                = 0
    h%hosthalo             = 0
    h%hostsub              = 0
    h%level                = 1
    h%nextsub              = -1
    h%m                    = 0.0
    h%p%x                  = 0.0
    h%p%y                  = 0.0    
    h%p%z                  = 0.0  
    h%v%x                  = 0.0
    h%v%y                  = 0.0
    h%v%z                  = 0.0
    h%L%x                  = 0.0
    h%L%y                  = 0.0
    h%L%z                  = 0.0
    h%spin                 = 0.0
    h%r                    = 0.0
    h%sh%a                 = 0.0
    h%sh%b                 = 0.0
    h%sh%c                 = 0.0
    h%ek                   = 0.0
    h%ep                   = 0.0
    h%et                   = 0.0
    h%datas%rvir           = 0.0
    h%datas%mvir           = 0.0  
    h%datas%tvir           = 0.0
    h%datas%cvel           = 0.0
    h%halo_profile%rho_0   = 0.0
    h%halo_profile%r_c     = 0.0
    h%halo_profile%cNFW    = 0.0
    h%extend_data%mcontam  = 0.0

    return

  end subroutine clear_halo


  subroutine tqdm(n, t0, iprint, every)
    integer :: i, n, every
    integer :: t0
    integer :: t, rate
    real(8) :: elapsed, frac, eta

    !  if (iomp /= 0 .and. i /= n) return
    tqdm_icalced = tqdm_icalced + 1
    if (isprinting .and. i /= n) return
    isprinting = .true.
    !  if (mod(tqdm_icalced, every) /= 0 .and. i /= n) return
    if (mod(iprint, every).eq.0) then
      call system_clock(t, rate)
      elapsed = real(t - t0, 8) / real(rate, 8)
      frac = real(tqdm_icalced, 8) / real(n, 8)
      if (frac > 0d0) then
         eta = elapsed * (1d0/frac - 1d0)
      else
         eta = 0d0
      end if

    
      write(*,'(a,f6.2,a,i0,a,i0,a,f8.1,a)', advance='no') &
      char(13)//'Progress: ', 100d0*frac, '%  (', tqdm_icalced, '/', n, ')  ETA ', eta, ' s'
      end if
      iprint = iprint + 1
      isprinting = .false.
    if (tqdm_icalced == n) write(*,*)  ! newline at end
  end subroutine tqdm

!***********************************************************************
!///////////////////////////////////////////////////////////////////////

end module halo_defs


  
