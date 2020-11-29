module fof

  use halo_defs

  ! defs for creating fof groups
    ! octtree
  type cell
     real(kind=4)    :: size                    ! half lengh of the cell
     real(kind=4)    :: pos(3)                  ! position of the center of the cell
     integer(kind=4) :: sister
     integer(kind=4) :: istart                  ! name of the cell next to this one with the same mother
     integer(kind=4) :: npart                   ! number of particule per cell
     integer(kind=4) :: mother
     integer(kind=4) :: first_child 
  end type cell

  type(cell), allocatable :: kd_cell(:)
  type(cell)              :: celltmp(8)

  integer(kind=4) :: ncell, nleaf, ncellmax, npcellmax
  real(kind=4)    :: pos_sh(3,8), p0(6,3), sizemax, sizemin
  integer(kind=4), allocatable :: cellmother(:),cellsister(:),cellchild(:)
  real(kind=4),    allocatable :: cellpos(:,:), cellsize(:)
  integer(kind=4), allocatable :: iorder(:), iordertmp(:), idcellpart(:)

     ! fof group
  real(kind=4)    ::fEps, fEps2
  integer(kind=4), allocatable :: lstart(:),lnpart(:),ifirstfof(:)
  logical,         allocatable :: quick_leaf(:), linkable(:)
 
  contains
  
!***********************************************************************************
! Subroutines for fof
!***********************************************************************************

!***********************************************************************************
subroutine fof_init
!***********************************************************************************

  implicit none

  ! current mean interparticular distance (total mass and length box in code units are 1. so that 
  ! massp is really 1./Nbodies here, provided all mass are equal, otherwise massp should be the mass 
  ! of the highest resolution particles in the multi-mass case) multiplied by linking length parameter
  ! b_init so that all particles separated by a distance smaller than fEps will be identified as part of 
  ! the same structure by the FOF algorithm ... 


  real(kind=8) :: mass_eq

  if(massp.le.0.0) stop
! if simulation has been renormalized everything is fine, otherwise 
! we have to do it here so that fEps is truly a fraction of the mean 
! interparticular distance (i.e. mass_eq = 1/Nbodies) which is not the 
! case if omega_baryons is not zero!
  if (allocated(mass)) then 
     mass_eq = sum(real(mass,8))
     mass_eq = real(massp,8)/mass_eq
  else
     mass_eq = 1d0/real(nbodies,8)
  endif
  fEps      = b_init*real(mass_eq,4)**(1./3.)
  fEps2     = fEps*fEps
  sizemin   = fEps/sqrt(3.0)
  npcellmax = 50
  ncellmax  = ceiling(real(nbodies)/5.0)
  
  sizemax = 0.5
  
  pos_sh(1,1) = - 1
  pos_sh(2,1) = - 1
  pos_sh(3,1) = - 1

  pos_sh(1,2) = + 1
  pos_sh(2,2) = - 1
  pos_sh(3,2) = - 1
  
  pos_sh(1,3) = + 1
  pos_sh(2,3) = + 1
  pos_sh(3,3) = - 1

  pos_sh(1,4) = + 1
  pos_sh(2,4) = + 1
  pos_sh(3,4) = + 1

  pos_sh(1,5) = + 1
  pos_sh(2,5) = - 1
  pos_sh(3,5) = + 1

  pos_sh(1,6) = - 1
  pos_sh(2,6) = - 1
  pos_sh(3,6) = + 1

  pos_sh(1,7) = - 1
  pos_sh(2,7) = + 1
  pos_sh(3,7) = + 1

  pos_sh(1,8) = - 1
  pos_sh(2,8) = + 1
  pos_sh(3,8) = - 1

  write(errunit,*) '============================================================'
  write(errunit,*) ' FOF was called with the following attributes : '
  write(errunit,*) ' Verbose                                      : ',verbose
  write(errunit,*) ' Linking length parameter @ z=0               : ', b_init
  write(errunit,*) ' Linking length fEps (simu units)             : ', fEps
  write(errunit,*) ' Box size (simu units)                        : ', sizemax
  if(verbose) then
     write(errunit,*) ' Number max of cells                          : ', ncellmax 
     write(errunit,*) ' Minimal size of cell                         : ', sizemin
     write(errunit,*) ' Or number max of particles                   : ', npcellmax
  end if
  write(errunit,*) ' Minimum number of parts per halo             : ', nMembers         
  write(errunit,*) '============================================================'

  return

end subroutine fof_init

!***********************************************************************************
subroutine fof_main
!***********************************************************************************
! here it is the main subroutine
! all position must be contained in a box of size 1.0, and center (0,0,0) 

  implicit none

  if(verbose) write(errunit,*) '>'
  call create_tree
  call init_fof_groups
  call explore_tree
  call create_fof_groups
  if(verbose) write(errunit,*) '>'
  return

end subroutine fof_main

!***********************************************************************************
subroutine create_tree
!***********************************************************************************
! This routine build an octtree and stops when the last cell is smaller then sizemin
!***********************************************************************************

  implicit none
  
  integer(kind=4)      :: icell,ipar,nbodiesch,ileaf,imoth,icellnew
  integer(kind=4), allocatable :: idcell(:)
 
  if(verbose) write(errunit,*) 'Creating tree'

  allocate(iorder(nbodies), iordertmp(nbodies), idcellpart(nbodies))
  do ipar = 1, nbodies
     iorder(ipar) = ipar
  end do

  allocate(kd_cell(ncellmax))

  ! Create root node  
  kd_cell(1)%pos(1:3)  = 0
  kd_cell(1)%size      = sizemax
  kd_cell(1)%sister    = 1
  kd_cell(1)%npart     = nbodies
  kd_cell(1)%istart    = 1
  kd_cell(1)%mother    = 0
  ncell                = 1

  ! Creating tree from root node
  icell = 0
  do while(icell.ne.1)
     if(icell==0) icell=1
 
     do while((kd_cell(icell)%npart.gt.npcellmax).and.(kd_cell(icell)%size.gt.sizemin))
        ! cutting cell in 8 cells until it is smaller than sizemin
        call create_cells(icell)
        if( kd_cell(icell)%first_child.ne.0) icell = kd_cell(icell)%first_child
     end do

     ! Search for a cell with more than npcell particules,or greater than sizemin
     do while((kd_cell(icell)%npart.le.npcellmax).or.(kd_cell(icell)%size.le.sizemin))
        icell = kd_cell(icell)%sister
     end do
 
     if(icell==0) stop 'Error occured in routine create tree, icell = 0'
  end do
  deallocate(iordertmp,idcellpart)

  if(verbose) write(errunit,*) 'number of cells created:', ncell

  allocate(idcell(0:ncell))
  idcell    = -1
  idcell(0) = 0
  idcell(1) = 0

  nleaf     = 0
  nbodiesch = 0
  do icell = 1, ncell
     if(kd_cell(icell)%first_child.le.0) then
        if((kd_cell(icell)%size.gt.sizemin).and.(kd_cell(icell)%npart.gt.npcellmax)) stop 'error in leaf size'
        nleaf     = nleaf + 1
        nbodiesch = nbodiesch + kd_cell(icell)%npart
     end if
  end do

  if(nbodiesch.ne.nbodies) then
     write(errunit,*) nbodies, nbodiesch
     stop 'all particles are not contained in leafs'
  end if
  
  if(verbose) write(errunit,*) 'number of leaf:', nleaf

  icell = 2
  idcell(1) = -1
  ileaf = 0
  imoth = nleaf
  do while(icell.gt.1)
     if(idcell(icell).gt.0) stop 'error in cell reordering'
     if(kd_cell(icell)%first_child.gt.0) then
        imoth = imoth + 1
        idcell(icell) = imoth
        icell = kd_cell(icell)%first_child
     else
        ileaf = ileaf + 1
        idcell(icell) = ileaf
        icell = kd_cell(icell)%sister
     end if
  end do

  allocate(lstart(ncell-1),lnpart(ncell-1))
  allocate(cellpos(ncell-1,3),cellsize(ncell-1),cellmother(ncell-1),cellsister(ncell-1),cellchild(ncell-1))

  do icell = 2, ncell
     if(idcell(icell).le.0) then
        write(*,*) 'idcell is nil here', icell
        stop
     end if
     icellnew = idcell(icell) 
     cellmother(icellnew)      = idcell(kd_cell(icell)%mother)
     cellsister(icellnew)      = idcell(kd_cell(icell)%sister)
     cellchild(icellnew)       = idcell(kd_cell(icell)%first_child)
     cellpos(icellnew,1:3)     = kd_cell(icell)%pos(1:3)
     cellsize(icellnew)        = kd_cell(icell)%size
     lstart(icellnew)          = kd_cell(icell)%istart
     lnpart(icellnew)          = kd_cell(icell)%npart
  end do
  

  deallocate(kd_cell,idcell)
  
  if(verbose) then
     write(errunit,*) 'number min of particles in leaf:', minval(lnpart(1:nleaf))
     write(errunit,*) 'number max of particles in leaf:', maxval(lnpart(1:nleaf))
  end if
  
  return
 
end subroutine create_tree

!***********************************************************************************
subroutine create_cells(icell)
!***********************************************************************************

  implicit none

  integer(kind=4):: icell

  integer(kind=4):: istart, iend, pos_inverse, ncreated
  integer(kind=4):: i, j, ip,itmp, icelltmp
  real(kind=4)   :: d(3), size

  istart = kd_cell(icell)%istart
  iend   = istart + kd_cell(icell)%npart - 1
  size   = kd_cell(icell)%size / 2
  if(istart ==0) stop 'error istart = 0'
  
  do icelltmp = 1, 8
     celltmp(icelltmp)%size   = size
     do j = 1, 3
        celltmp(icelltmp)%pos(j) = kd_cell(icell)%pos(j) + pos_sh(j,icelltmp) * size
     end do
     celltmp(icelltmp)%istart = 0
     celltmp(icelltmp)%npart  = 0
  end do

  do i = 0, kd_cell(icell)%npart -1
     ip = iorder( i + istart)
     do j = 1,3
        d(j) = pos(ip,j) - kd_cell(icell)%pos(j)
     end do
      idcellpart(ip) = pos_inverse(d)
  end do

  ncreated = 0
  itmp = kd_cell(icell)%istart - 1
  do icelltmp = 1,8
     do i = 0, kd_cell(icell)%npart - 1
        ip = iorder(istart + i)
        if(idcellpart(ip) == icelltmp) then
           itmp = itmp + 1
           iordertmp(itmp) = iorder(i+istart)
           if(celltmp(icelltmp)%npart==0) then
              celltmp(icelltmp)%istart = itmp 
              ncreated = ncreated + 1
           end if
           celltmp(icelltmp)%npart = celltmp(icelltmp)%npart + 1
        end if
     end do
  end do
  if(itmp.ne.iend) stop 'Error in cells creation'
 
  iorder(istart:iend) = iordertmp(istart:iend)
 
  if(ncreated.gt.1) then
     kd_cell(icell)%first_child = ncell + 1
     do icelltmp = 1, 8
        if(celltmp(icelltmp)%npart.ne.0) then
           ncell                   = ncell + 1
           if(ncell>ncellmax) then
              write(errunit, *) ncell, ncellmax
              stop 'To much cells to create'
           end if
           kd_cell(ncell)        = celltmp(icelltmp)
           kd_cell(ncell)%mother = icell
           kd_cell(ncell)%sister = ncell + 1
        end if
     end do
     kd_cell(ncell)%sister = kd_cell(icell)%sister
   else
      ! no new cell are created change pos and size of cell please
      kd_cell(icell)%size = size
      do icelltmp = 1, 8
         if(celltmp(icelltmp)%npart.ne.0) kd_cell(icell)%pos(1:3) = celltmp(icelltmp)%pos(1:3)
      end do
  end if

  return

end subroutine create_cells

!***********************************************************************************
subroutine init_fof_groups
!***********************************************************************************

  implicit none
  integer(kind=4) :: ileaf, is, np, ic, i1,i2, ip1,ip2,ifof1,ifof2
  real(kind=4) :: d(3),dist2
  
  if(verbose) write(errunit,*) 'initialise fof group'

  allocate(ifirstfof(nbodies))
  ifirstfof = -1
  allocate(quick_leaf(nleaf),linkable(nbodies))

  linkable(1:nbodies) = .true.

  do ileaf = 1, nleaf
     np = lnpart(ileaf)
     is = lstart(ileaf) - 1
     if ((np.le.npcellmax).and.(np.gt.1)) then
        do i1 = 1, np - 1
           ip1   = iorder(i1 + is)
           ifof1 = ip1
           do while (ifirstfof(ifof1).gt.0)
              ifof1 = ifirstfof(ifof1)
           end do
           if (ifof1.ne.ip1) ifirstfof(ip1) = ifof1

           do i2 = i1 + 1, np
              ip2 = iorder(i2 + is)
              ifof2 = ip2
              do while (ifirstfof(ifof2).gt.0)
                 ifof2 = ifirstfof(ifof2)
              end do
              if (ifof2.ne.ip2) ifirstfof(ip2) = ifof2

              if (ifof1.ne.ifof2) then
                 dist2 = (pos(ip1,1) - pos(ip2,1))**2 + & 
                         (pos(ip1,2) - pos(ip2,2))**2 + & 
                         (pos(ip1,3) - pos(ip2,3))**2
                 if (dist2.le.fEps2) then
                    ifirstfof(ifof2) = ifof1
                    ifirstfof(ip2)   = ifof1
                 end if
              end if
           end do
        end do
        quick_leaf(ileaf) = .false.
        do i1 = 1,np
           ip1 = iorder(is + i1)
           linkable(i1+is)=.false.
           do ic = 1, 3
              d(ic) = cellsize(ileaf) - abs(pos(ip1,ic) - cellpos(ileaf,ic))
              if (d(ic).le.fEps) linkable(i1+is)=.true.
           end do
        end do
     else 
        quick_leaf(ileaf) = .true.
        if (np.eq.1) then
           ip1 = iorder(is + 1)
           linkable(1+is)=.false.
           do ic = 1, 3
              d(ic) = cellsize(ileaf) - abs(pos(ip1,ic) - cellpos(ileaf,ic))
              if (d(ic).le.fEps) linkable(1+is)=.true.
           end do
        end if
     end if
     
     call clean_leaf(ileaf)
        
  end do

  return

end subroutine init_fof_groups

!***********************************************************************************
subroutine explore_tree
!***********************************************************************************

  implicit none
  integer(kind=4)  :: ileaf, icell,iprint,is,np
  logical          :: fopencell

  if(verbose) write(errunit,*) 'Exploring tree'

  iprint = floor(real(nleaf)/10.0)
  do ileaf = 1, nleaf
     if (verbose.and.(mod(ileaf,iprint).eq.0))  write(errunit,*) 'Done', ceiling(100.0*real(ileaf)/real(nleaf)), '%'
     ! explore all the tree to find neighborings cells
     is = lstart(ileaf)
     np = lnpart(ileaf)
     icell = nleaf + 1

     do while (icell.gt.0)
  
        if ((lstart(icell)+lnpart(icell)).le.is) then
           icell = cellsister(icell)
        else
           call open_cell(ileaf,icell,fopencell)
           if (fopencell) then
              if (cellchild(icell).le.0) then
                 call link_leafs(ileaf,icell)
                 icell = cellsister(icell)
              else
                 icell = cellchild(icell)
              end if
           else
              icell = cellsister(icell)
           end if
        end if
     end do
!     call clean_leaf(ileaf) 
  end do


  ! Deallocating tree
  deallocate(cellmother,cellsister,cellchild,cellpos,cellsize)
  deallocate(lstart,lnpart)
  deallocate(quick_leaf)
  deallocate(iorder)
  deallocate(linkable)

  return

end subroutine explore_tree

!***********************************************************************************
subroutine open_cell(icell1,icell2,fopen)
!***********************************************************************************

  implicit none

  integer(kind=4) :: icell1, icell2
  logical         :: fopen
  integer(kind=4) :: ic
  real(kind=4)    :: d(3), dmin, dist

  if(icell1.eq.icell2) then
     fopen = .false.
     return
  end if

  dmin  = (cellsize(icell1) + cellsize(icell2)+ fEps) *sqrt(3.0)
  dist = 0.0
  do ic = 1, 3
     d(ic) = abs(cellpos(icell1,ic) - cellpos(icell2,ic))
     if ((fPeriod(ic).ne.0.0).and.(d(ic).gt.0.5)) d(ic) = 1.0 - d(ic)
     dist = dist + d(ic)**2
  end do
  dist = sqrt(dist)
  
  if(dist.le.dmin) then
     fopen = .true.
  else
     fopen = .false.
  end if

  return

end subroutine open_cell

!***********************************************************************************
subroutine link_leafs(ileaf1,ileaf2)
!***********************************************************************************

  implicit none
  integer(kind=4) :: ileaf1,ileaf2
  integer(kind=4) :: is1,is2,i1,i2,ip1,ip2,np1,np2,ic,ifof1,ifof2
  real(kind=4)    :: d(3), dist2

  is1 = lstart(ileaf1) - 1
  is2 = lstart(ileaf2) - 1
  np1 = lnpart(ileaf1)
  np2 = lnpart(ileaf2)

  do i1 = 1, np1
     if (linkable(i1+is1)) then
        ip1 = iorder(is1 + i1)
        ifof1 = ip1
        do while (ifirstfof(ifof1).gt.0)
           ifof1 = ifirstfof(ifof1)
        end do
        if (ip1.ne.ifof1) ifirstfof(ip1) = ifof1
        
        i2 = 1
        do while (i2.le.np2)
           if (linkable(i2+is2)) then           
              ip2   = iorder(is2 + i2)
              ifof2 = ip2
              do while (ifirstfof(ifof2).gt.0)
                 ifof2 = ifirstfof(ifof2)
              end do
              if (ip2.ne.ifof2) ifirstfof(ip2) = ifof2
              
              if (ifof1.ne.ifof2) then
                 dist2 = 0.0
                 do ic = 1, 3
                    d(ic) =abs(pos(ip1,ic) - pos(ip2,ic))
                    if ((fPeriod(ic).ne.0.0).and.(d(ic).gt.0.5)) d(ic) = 1.0 - d(ic)
                    dist2 = dist2 + d(ic)**2
                 end do
                 
                 if (dist2.le.fEps2) then
                    ifirstfof(ifof2) = ifof1
                    ifirstfof(ip2)   = ifof1
                    if (quick_leaf(ileaf2)) then
                       do i2 = 1, np2
                          ip2            = iorder(i2 + is2)
                          ifirstfof(ip2) = ifof1
                       end do
                       if (quick_leaf(ileaf1)) return
                    end if
                 end if
              else
                 if (quick_leaf(ileaf1).and.quick_leaf(ileaf2)) return
              end if
           end if
           i2 = i2 + 1
       
        end do
     end if
  end do
  call clean_leaf(ileaf2)
 
  return

end subroutine link_leafs

!***********************************************************************************
subroutine clean_leaf(ileaf)
!***********************************************************************************

  implicit none
  integer(kind=4) :: ileaf
  integer(kind=4) :: is,np,i,ip,ifof,ififof

  is = lstart(ileaf) - 1
  np = lnpart(ileaf)

  if (.not.quick_leaf(ileaf)) then
     do i = 1, np
        ip   = iorder(is + i)
        ifof = ip
        do while (ifirstfof(ifof).gt.0)
           ifof = ifirstfof(ifof)
        end do
        if (ip.ne.ifof) ifirstfof(ip) = ifof

     end do

     ififof = ifof
     quick_leaf(ileaf) = .true.
     do i = 1, np
        ifof = iorder(is + i)
        if (ifirstfof(ifof).gt.0) ifof = ifirstfof(ifof)
        if (ifirstfof(ifof).gt.0) stop 'error in clean_leaf, quick_leaf = .false. '
        if (ifof.ne.ififof) then
           quick_leaf(ileaf) = .false.
           return
        end if
     end do

  else
     ip = iorder(is + 1)
     do while (ifirstfof(ip).gt.0)
        ip = ifirstfof(ip)
     end do
     ifof = ip
     if (ifirstfof(ifof).gt.0) stop 'error in clean leaf, quick_leaf = .true. '
     do i = 1, np
        ip            = iorder(i + is)
        ifirstfof(ip) = ifof
     end do
     ifirstfof(ifof) = - 1
  end if

  return

end subroutine clean_leaf

!***********************************************************************************
subroutine create_fof_groups
!***********************************************************************************

  implicit none
  integer(kind=4) :: i,ip,ifof,ngfof,idfof
  integer(kind=4), allocatable :: indexfof(:), npartfof(:)

  ! count initial fof groups
  ngfof = 0
  allocate(liste_parts(1:nbodies),stat=ierr)
  if (ierr /= 0) then
     write(errunit,*) 'Cannot allocate liste_parts'
  endif
  liste_parts(nbodies) = -1  
  do i = 1, nbodies
     if (ifirstfof(i).le.0) then
        ngfof = ngfof + 1
        liste_parts(i) = ngfof
     end if
  end do

  if(verbose) write(errunit,*) 'number of fof group:',ngfof

  ! Now counting number of particles per fof group
  allocate(npartfof(ngfof),indexfof(0:ngfof))
  npartfof = 1
  indexfof = -1

  do i = 1, nbodies
     if (liste_parts(i).le.0) then
        ifof = i
        do while (ifirstfof(ifof).gt.0)
           ifof = ifirstfof(ifof)
        end do
        idfof = liste_parts(ifof)
        if (ifof.le.0) stop 'ifof est nul connard'
        if (idfof.le.0) stop 'liste_parts(ifof) est nul connard'
        liste_parts(i)  = idfof
        npartfof(idfof) = npartfof(idfof) + 1
     end if
  end do
  deallocate(ifirstfof)
  
  ! Cleaning liste_part
  nb_of_halos = 0
  do ip = 1, nbodies
     idfof = liste_parts(ip)
     if (indexfof(idfof).lt.0) then
        if (npartfof(idfof).lt.nMembers) then
           indexfof(idfof) = 0
        else
           nb_of_halos = nb_of_halos + 1
           indexfof(idfof) = nb_of_halos
        end if
     end if
     liste_parts(ip) = indexfof(idfof)
     if (liste_parts(ip).lt.0) stop 'error in liste_parts'
  end do
  
  deallocate(indexfof,npartfof)
  
  return

end subroutine create_fof_groups
!***********************************************************************************

end module fof


!***********************************************************************************
function pos_inverse(r)
!***********************************************************************************
! 1:  - - -
! 2:  + - -
! 3:  + + -
! 4:  + + +
! 5:  + - +
! 6:  - - +
! 7:  - + +
! 8:  - + - 
!***********************************************************************************
 
  implicit none

  real(kind=4)    :: r(3)
  integer(kind=4) :: pos_inverse

  if (r(1).lt.0.and.r(2).lt.0.and.r(3).lt.0) pos_inverse = 1
  if (r(1).ge.0.and.r(2).lt.0.and.r(3).lt.0) pos_inverse = 2
  if (r(1).ge.0.and.r(2).ge.0.and.r(3).lt.0) pos_inverse = 3 
  if (r(1).ge.0.and.r(2).ge.0.and.r(3).ge.0) pos_inverse = 4
  if (r(1).ge.0.and.r(2).lt.0.and.r(3).ge.0) pos_inverse = 5
  if (r(1).lt.0.and.r(2).lt.0.and.r(3).ge.0) pos_inverse = 6
  if (r(1).lt.0.and.r(2).ge.0.and.r(3).ge.0) pos_inverse = 7
  if (r(1).lt.0.and.r(2).ge.0.and.r(3).lt.0) pos_inverse = 8

end function pos_inverse

