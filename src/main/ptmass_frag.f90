!--------------------------------------------------------------------------!
! The Phantom Smoothed Particle Hydrodynamics code, by Daniel Price et al. !
! Copyright (c) 2007-2026 The Authors (see AUTHORS)                        !
! See LICENCE file for usage and distribution conditions                   !
! http://phantomsph.github.io/                                             !
!--------------------------------------------------------------------------!
module ptmass_frag
!
! Module containing the different routines needed for core fragmentations
! when using icreate_sinks==2. The fragmentation method is controled by
! the parameter sf_frag.
! with sf_frag=1 Basic random fragmentation up to a maximum number N_max
! with sf_frag=2 Follow a fragmentation rate dependent of the local
! conditions of each fragment (Thomasson et al. 2024,2026)
!
! References: Bernard et al. (2025); Thomasson et al. (2024)
!
! Owner: Yann Bernard
!
! Runtime_parameters: sf_frag
!
! Dependencies:
 use dim, only:maxptmass
 implicit none

 public :: ptmass_create_seeds,ptmass_create_stars
 public :: ptmass_check_stars,ptmass_merge_release,new_core
 public :: allocate_frag,deallocate_frag

 private
 integer, public :: sf_frag=1                 ! fragmentation flag
 integer, public :: iseed_sf = 313            ! seed used to sample random value for icreate == 2 prescription...
 integer, public :: ipart_createstars = 0     ! particle id that needs to create stars after reaching tmax_acc

! settings controlling sf_frag == 1
 integer, public :: ipart_createseeds = 0     ! particle id that needs to create seeds after reaching tseeds
 integer, public :: n_max    = 5              ! N_max : maximum number of stars to form in one sink
 real,    public :: tmax_acc = huge(tmax_acc) ! Tau_acc : Maximum accretion time for a sink
 real,    public :: tseeds   = huge(tmax_acc) ! T_seed  : Time to form seeds (protostars) inside a sink
! settings controlling sf_frag == 2
 real, public :: rsink
 real, public :: rstop
 real, public :: qratio

 real,   allocatable :: phi_lut(:)      ! frag rate look up table (only depend on local condition: rho and R)
 real,   allocatable :: stack_frag(:,:) ! stack of the fragments (fragdim,maxfrag), one column per fragment;
 ! dead fragments (share == 0) are removed by compact_stack,
 integer             :: ihead = 0       ! last occupied column of the stack

 integer             :: ilnR    = 1
 integer             :: iclock  = 2
 integer             :: ialarm  = 3
 integer             :: ishare  = 4
 integer             :: iffrate = 5
 integer             :: icore   = 6
 integer             :: fragdim = 6


 integer             :: ncores
 integer             :: nfrags = 0         ! number of living fragments
 integer, public     :: maxfrag = 0        ! capacity of the stack (0: maxptmass at allocation)

 logical, public     :: merge_release_sort = .true.

contains

!-------------------------------------------------------------------------
!+
!  Evolve one step further the fragmentation cascade inside all sink cores
!+
!-------------------------------------------------------------------------
subroutine evolve_cascade(dt,xyzmh_ptmass)
 real, intent(in) :: dt,xyzmh_ptmass(:,:)
 real    :: mi,frag(fragdim)
 real    :: s1,s2
 integer :: i,k,icorei,nlive
 logical :: isringing

 !-- remove the dead fragments here, never inside the loop
 call compact_stack()
 !-- fragments born during this step are evolved from the next step on
 nlive = ihead

 !-- loop over the fragments to evolve their frag clock
 do i=1,nlive
    isringing = .false.
    frag   = stack_frag(:,i)
    if (frag(ishare) < epsilon(frag(ishare))) cycle !-- dead fragments
    icorei = nint(frag(icore))
    mi = xyzmh_ptmass(4,icorei)

    frag(iffrate) = ffrate(mi*frag(ishare),frag(ilnR))

    call frag_clock_tick(dt,frag,isringing)
    stack_frag(:,i) = frag !-- save the updated state of the fragment

    if (isringing) then
       !-- split the mass of the parent fragment: the dominant child (q/(q+1)) takes
       !   the column of its parent, the satellite (1/(q+1)) is pushed on the stack
       s1 = frag(ishare)*qratio/(qratio + 1.)
       s2 = frag(ishare)/(qratio + 1.)
       k  = i
       call new_fragment(k,icorei,mi*s1,frag(ilnR),s1)
       k  = 0
       call new_fragment(k,icorei,mi*s2,frag(ilnR),s2)
    endif
 enddo
end subroutine evolve_cascade

!-------------------------------------------------------------------------
!+
!  Start the fragmentation cascade in a newly formed sink/core
!  or start the count for sf_frag == 1
!+
!-------------------------------------------------------------------------
subroutine new_core(i,xyzmh_ptmass)
 use io,      only:fatal
 integer, intent (in)    :: i
 real,    intent (inout) :: xyzmh_ptmass(:,:)
 real    :: mi
 integer :: k

 if (sf_frag == 1) then
    xyzmh_ptmass(isftype,i) = 1.
    xyzmh_ptmass(inseed,i)  = 0.
 elseif (sf_frag == 2) then
    ncores = ncores + 1 !-- would have been overflowed in ptmass_create as < nptmass
    mi   = xyzmh_ptmass(4,i)
    k    = 0
    !-- the root fragment: the whole sink, size 2*rsink (its diameter), all of the infall
    call new_fragment(k,i,mi,log(2.*rsink),1.)
 else
    call fatal('ptmass_frag','wrong type of fragmentation (sf_frag)',i=sf_frag)
 endif

end subroutine new_core


!-------------------------------------------------------------------------
!+
!  set a fragment in column k of the stack (k > 0: overwrite that column,
!  e.g. a parent replaced by its child; k = 0: push a new column at the end
!  of the stack, k returns its index) and set its properties
!+
!-------------------------------------------------------------------------
subroutine new_fragment(k,icorei,mi,lnRi,sharei)
 use random, only:ran2
 use io,     only:fatal
 integer, intent(inout) :: k
 integer, intent(in)    :: icorei
 real,    intent(in)    :: mi,lnRi,sharei

 if (k == 0) then !-- spawn at the end of the stack
    ihead  = ihead + 1
    nfrags = nfrags + 1
    if (ihead > maxfrag) call fatal('ptmass_frag','fragment number overflowed the queue capacity')
    k      = ihead
 endif

 stack_frag(ilnR,k)    = lnRi                 !-- log of the fragment size
 stack_frag(ishare,k)  = sharei               !-- share of the sink infall
 stack_frag(ialarm,k)  = -log(ran2(iseed_sf)) !-- clock alarm
 stack_frag(iclock,k)  = 0.                   !-- clock starts at zero
 stack_frag(iffrate,k) = ffrate(mi,lnRi)      !-- freefall (contraction) rate
 stack_frag(icore,k)   = real(icorei)         !-- id of the sink (core) the fragment lives in

end subroutine new_fragment

!-------------------------------------------------------------------------
!+
!  freefall (contraction) rate dlnR/dt = 1/t_ff of a fragment of mass mi
!  and size R = exp(lnRi): t_ff = sqrt(3 pi/(32 G rho)), rho = mi/R^3,
!  R being the side of a cube, the convention of the fragmentation rate
!  phi(R) (Thomasson et al. 2024, eq. 31; Hennebelle & Chabrier 2008)
!+
!-------------------------------------------------------------------------
real function ffrate(mi,lnRi)
 use physcon, only:pi
 real, intent(in) :: mi,lnRi

 ffrate = sqrt(32.*mi/(3.*pi))*exp(-1.5*lnRi)

end function ffrate

!-------------------------------------------------------------------------
!+
!  stream compaction of the stack: move the living fragments to the first
!  columns, in their order, and reset the head of the stack. Must not be
!  called while looping over the stack (the columns are shifted).
!+
!-------------------------------------------------------------------------
subroutine compact_stack()
 integer :: j,k

 k = 0
 do j=1,ihead
    if (stack_frag(ishare,j) > epsilon(stack_frag(ishare,j))) then
       k = k + 1
       if (k /= j) stack_frag(:,k) = stack_frag(:,j)
    endif
 enddo
 if (k < ihead) stack_frag(:,k+1:ihead) = 0.
 ihead  = k
 nfrags = k

end subroutine compact_stack

!-------------------------------------------------------------------------
!+
!  allocate the stack of fragments (sf_frag == 2)
!+
!-------------------------------------------------------------------------
subroutine allocate_frag()
 use allocutils, only:allocate_array

 if (maxfrag <= 0) maxfrag = maxptmass
 call allocate_array('stack_frag',stack_frag,fragdim,maxfrag)
 stack_frag = 0.
 ihead  = 0
 nfrags = 0

end subroutine allocate_frag

!-------------------------------------------------------------------------
!+
!  deallocate the stack of fragments
!+
!-------------------------------------------------------------------------
subroutine deallocate_frag()

 if (allocated(stack_frag)) deallocate(stack_frag)
 ihead  = 0
 nfrags = 0

end subroutine deallocate_frag
!-------------------------------------------------------------------------
!+
!  Compute one tick of the fragmentation integral
!+
!-------------------------------------------------------------------------
subroutine frag_clock_tick(dt,frag,isringing)
 real,    intent(in)    :: dt
 real,    intent(inout) :: frag(:)
 logical, intent(inout) :: isringing
 real    :: deltalnR
 integer :: i,isteps
 real    :: dlnR


 dlnR = 0.02
 deltalnR = frag(iffrate)*dt
 isteps = max(1,nint(deltalnR/dlnR))
 dlnR = deltalnR/isteps
 do i=1,isteps
    frag(iclock)  = frag(iclock)  + dlnR*phi_lut(frag(ilnR))
    frag(ilnR)    = frag(ilnR)    - dlnR
    if (frag(iclock) >= frag(ialarm)) then
       isringing = .true.
       exit
    endif
 enddo

end subroutine frag_clock_tick

!-------------------------------------------------------------------------
!+
!  subroutine to create a bunch of star "seeds" inside a sink particle
!+
!-------------------------------------------------------------------------
subroutine ptmass_create_seeds(nptmass,itest,xyzmh_ptmass,time)
 use part,   only:itbirth,ihacc,inseed
 use random, only:ran2
 use io,     only:iprint
 integer, intent(inout) :: nptmass
 integer, intent(inout) :: itest
 real,    intent(inout) :: xyzmh_ptmass(:,:)
 real,    intent(in)    :: time
 integer :: nseed
!
!-- Draw the number of star seeds in the core
!
 nseed = ceiling(n_max*ran2(iseed_sf))
 xyzmh_ptmass(inseed,itest) = real(nseed)

 write(iprint,"(a,i3,a,i3,a,es10.3)") ' Star formation prescription : creation of :',&
                                           nseed, ' seeds in sink n° :', itest, " t= ",time

 itest = 0 ! reset pointer to zero

end subroutine ptmass_create_seeds

!-------------------------------------------------------------------------
!+
!  subroutine to create a bunch of stars inside a sink (core) particle
!+
!-------------------------------------------------------------------------
subroutine ptmass_create_stars(nptmass,itest,xyzmh_ptmass,vxyz_ptmass,fxyz_ptmass,&
                               fxyz_ptmass_sinksink,time)
 use dim,       only:maxptmass
 use physcon,   only:solarm,pi
 use io,        only:iprint,iverbose
 use units,     only:umass
 use part,      only:itbirth,ihacc,ihsoft,ispinx,ispiny,ispinz,isftype,inseed
 use random ,   only:ran2,gauss_random,divide_unit_seg
 use HIIRegion, only:update_ionrate,iH2R
 integer, intent(inout) :: itest
 integer, intent(inout) :: nptmass
 real,    intent(inout) :: xyzmh_ptmass(nsinkproperties,maxptmass),vxyz_ptmass(3,maxptmass)
 real,    intent(inout) :: fxyz_ptmass(4,maxptmass),fxyz_ptmass_sinksink(4,maxptmass)
 real,    intent(in)    :: time
 integer, allocatable :: listid(:)
 real,    allocatable :: masses(:)
 real                 :: xi(3),vi(3),spini(3)
 integer              :: k,i,j,m,n
 real, parameter      :: mcutoff = 0.35355339059
 real                 :: mi,hacci,minmass,ke,phitot,phik,vscale,tscale,d2,d1
 real                 :: a(8),velk,rk,xk(3),vk(3),xcom(3),vcom(3),rvir,rvirf
 logical              :: converged

 converged = .false.

 !! save xcom and vcom before placing stars
 xi(1)    = xyzmh_ptmass(1,itest)
 xi(2)    = xyzmh_ptmass(2,itest)
 xi(3)    = xyzmh_ptmass(3,itest)
 mi       = xyzmh_ptmass(4,itest)
 hacci    = xyzmh_ptmass(ihacc,itest)
 spini(1) = xyzmh_ptmass(ispinx,itest)
 spini(2) = xyzmh_ptmass(ispiny,itest)
 spini(3) = xyzmh_ptmass(ispinz,itest)
 n        = nint(xyzmh_ptmass(inseed,itest))
 vi(1)    = vxyz_ptmass(1,itest)
 vi(2)    = vxyz_ptmass(2,itest)
 vi(3)    = vxyz_ptmass(3,itest)
 vcom = 0.
 xcom = 0.

 write(iprint,"(a,es10.3,a,es10.3,1x,3(es10.3,1x))") " ptmass_create_stars : new stars formed : ",time,"  (m,x,y,z) : ",mi,xi

 !
 !-- masses sampling method
 !
 if (n<2) then
    xyzmh_ptmass(ihacc,itest)       = hacci*1.e-3
    xyzmh_ptmass(isftype,itest)     = 2.
    fxyz_ptmass_sinksink(1:4,itest) = 0.
    fxyz_ptmass(1:4,itest)          = 0.
    if (iH2R > 0) call update_ionrate(itest,xyzmh_ptmass,h_acc)
 else
    allocate(masses(n))
    allocate(listid(n))
    minmass  = 0.08/(mi*(umass/solarm))

    if (iverbose > 1) write(iprint,*) "Mass sharing start ! "

    call divide_unit_seg(masses,minmass,n,iseed_sf)

    if (iverbose > 1) write(iprint,*) "Mass sharing  : ", masses*mi*(umass/solarm)

    !
    !-- Init index list
    !

    listid(1)   = itest
    listid(2:n) = (/ (i, i=nptmass+1,nptmass+(n-1)) /)

    until_converged: do while(.not.converged)
       converged = .true.
       vcom(:)=0.
       xcom(:)=0.
       !
       !-- Position and velocity sampling using Plummer methods
       !
       do i=1,n
          k = listid(i)
          a(:) = 0.
          !
          !-- Positions
          !
          a(1)  = ran2(iseed_sf)*mcutoff
          rk    = 1./sqrt((a(1)**(-2./3.)-1.0))
          a(2)  = ran2(iseed_sf)
          a(3)  = ran2(iseed_sf)
          xk(3) = (1.0-2.0*a(2))*rk
          xk(2) = sqrt(rk**2-xk(3)**2)*sin(2*pi*a(3))
          xk(1) = sqrt(rk**2-xk(3)**2)*cos(2*pi*a(3))
          !
          !-- Velocities
          !
          a(5) = 1.
          do while(0.1*a(5)> a(6))
             a(4) = ran2(iseed_sf)
             a(5) = ran2(iseed_sf)
             a(6) = a(4)**2*(1.0 - a(4)**2)**3.5
          enddo

          velk  = a(4)*sqrt(2.0)*(1.0 + rk**2)**(-0.25)
          a(7)  = ran2(iseed_sf)
          a(8)  = ran2(iseed_sf)
          vk(3) = (1.0 - 2.0*a(7))*velk
          vk(2) = sqrt(velk**2 - vk(3)**2)*sin(2*pi*a(8))
          vk(1) = sqrt(velk**2 - vk(3)**2)*cos(2*pi*a(8))
          !
          !-- Star creation
          !
          xyzmh_ptmass(ihacc,k)       = hacci*1.e-3
          xyzmh_ptmass(ihsoft,k)      = h_soft_sinkgas
          xyzmh_ptmass(4,k)           = masses(i)
          xyzmh_ptmass(3,k)           = xk(3)
          xyzmh_ptmass(2,k)           = xk(2)
          xyzmh_ptmass(1,k)           = xk(1)
          xyzmh_ptmass(ispinx,k)      = 0. !
          xyzmh_ptmass(ispiny,k)      = 0. ! -- No spin for the instant
          xyzmh_ptmass(ispinz,k)      = 0. !
          vxyz_ptmass(1,k)            = vk(1)
          vxyz_ptmass(2,k)            = vk(2)
          vxyz_ptmass(3,k)            = vk(3)
          fxyz_ptmass(1:4,k)          = 0.
          fxyz_ptmass_sinksink(1:4,k) = 0.
          xyzmh_ptmass(isftype,k) = 2.
          xyzmh_ptmass(inseed,k)  = 0.
       enddo

       !
       !-- Center the system on CoM
       !
       do i=1,n
          k = listid(i)
          xcom(1) = xcom(1) + xyzmh_ptmass(4,k) * xyzmh_ptmass(1,k)
          xcom(2) = xcom(2) + xyzmh_ptmass(4,k) * xyzmh_ptmass(2,k)
          xcom(3) = xcom(3) + xyzmh_ptmass(4,k) * xyzmh_ptmass(3,k)
          vcom(1) = vcom(1) + xyzmh_ptmass(4,k) * vxyz_ptmass(1,k)
          vcom(2) = vcom(2) + xyzmh_ptmass(4,k) * vxyz_ptmass(2,k)
          vcom(3) = vcom(3) + xyzmh_ptmass(4,k) * vxyz_ptmass(3,k)
       enddo

       do i=1,n
          k = listid(i)
          xyzmh_ptmass(1,k) = xyzmh_ptmass(1,k) - xcom(1)
          xyzmh_ptmass(2,k) = xyzmh_ptmass(2,k) - xcom(2)
          xyzmh_ptmass(3,k) = xyzmh_ptmass(3,k) - xcom(3)
          vxyz_ptmass(1,k)  = vxyz_ptmass(1,k)  - vcom(1)
          vxyz_ptmass(2,k)  = vxyz_ptmass(2,k)  - vcom(2)
          vxyz_ptmass(3,k)  = vxyz_ptmass(3,k)  - vcom(3)
          d1 = xyzmh_ptmass(1,k)**2 + xyzmh_ptmass(2,k)**2 + xyzmh_ptmass(3,k)**2
          if (d1>1.) converged = .false.
       enddo

    enddo until_converged

    !
    !-- Compute internal kinetic and potential energy
    !
    ke = 0.
    phitot = 0.

    do i=1,n
       k = listid(i)
       phik = 0.
       do j=1,n
          m = listid(j)
          if (m/=k) then
             d2 = (xyzmh_ptmass(1,k)-xyzmh_ptmass(1,m))**2+&
                  (xyzmh_ptmass(2,k)-xyzmh_ptmass(2,m))**2+&
                  (xyzmh_ptmass(3,k)-xyzmh_ptmass(3,m))**2
             d1 = 1./sqrt(d2)
             phik = phik + xyzmh_ptmass(4,m)*d1
          endif
       enddo
       ke  = ke + xyzmh_ptmass(4,k)*(vxyz_ptmass(1,k)**2 + vxyz_ptmass(2,k)**2 + vxyz_ptmass(3,k)**2)
       phitot = phitot + 0.5*xyzmh_ptmass(4,k)*phik
    enddo
    ke = 0.5*ke

    !
    !-- Scale the system to sink dimension, virialisation and add bulk motion from the parent sink
    !
    vscale = sqrt(4*ke)
    rvir   = ((2*phitot))
    rvirf  = h_acc/rvir
    tscale = sqrt(rvirf**3/mi)

    do i=1,n
       k = listid(i)
       xyzmh_ptmass(1,k) = xyzmh_ptmass(1,k) * h_acc   + xi(1)
       xyzmh_ptmass(2,k) = xyzmh_ptmass(2,k) * h_acc   + xi(2)
       xyzmh_ptmass(3,k) = xyzmh_ptmass(3,k) * h_acc   + xi(3)
       xyzmh_ptmass(4,k) =  xyzmh_ptmass(4,k) * mi
       vxyz_ptmass(1,k)  = (vxyz_ptmass(1,k)  / vscale) * (rvirf/tscale) + vi(1)
       vxyz_ptmass(2,k)  = (vxyz_ptmass(2,k)  / vscale) * (rvirf/tscale) + vi(2)
       vxyz_ptmass(3,k)  = (vxyz_ptmass(3,k)  / vscale) * (rvirf/tscale) + vi(3)
       if (iH2R > 0) call update_ionrate(k,xyzmh_ptmass,h_acc)
       spini(1) = spini(1) - xyzmh_ptmass(4,k)*(xyzmh_ptmass(2,k)*vxyz_ptmass(3,k)-xyzmh_ptmass(3,k)*vxyz_ptmass(2,k))
       spini(2) = spini(2) - xyzmh_ptmass(4,k)*(xyzmh_ptmass(3,k)*vxyz_ptmass(1,k)-xyzmh_ptmass(1,k)*vxyz_ptmass(3,k))
       spini(3) = spini(3) - xyzmh_ptmass(4,k)*(xyzmh_ptmass(2,k)*vxyz_ptmass(3,k)-xyzmh_ptmass(3,k)*vxyz_ptmass(2,k))
    enddo
    xyzmh_ptmass(ispinx,itest) = spini(1)
    xyzmh_ptmass(ispiny,itest) = spini(2)
    xyzmh_ptmass(ispinz,itest) = spini(3)

    deallocate(masses)
    deallocate(listid)
    nptmass = nptmass + (n-1)
 endif

 itest = 0 ! reset pointer to zero

end subroutine ptmass_create_stars

!-------------------------------------------------------------------------
!+
! subroutine to update the number of seeds inside a merged sink
! by releasing and killing some of them...
!+
!-------------------------------------------------------------------------
subroutine ptmass_merge_release(itest,ni,nj,mi,mj,nptmass,xyzmh_ptmass,pxyz_ptmass,fxyz_ptmass)
 use random ,   only:ran2,divide_unit_seg,ronsphere
 use dim,       only:maxptmass,nvel_ptmass
 use io,        only:iverbose,iprint
 use units,     only:umass
 use physcon,   only:solarm
 use part,      only:isftype,inseed
 use HIIRegion, only:update_ionrate,iH2R
 integer, intent(in)    :: itest,ni,nj
 real,    intent(in)    :: mi,mj
 integer, intent(inout) :: nptmass
 real,    intent(inout) :: xyzmh_ptmass(nsinkproperties,maxptmass), &
                           pxyz_ptmass(nvel_ptmass,maxptmass),fxyz_ptmass(4,maxptmass)
 real, allocatable :: masses(:)
 real              :: xi(3),vi(3),xk(3),vk(3),xcom(3),vcom(3)
 real              :: vl,mrel,mk,hacci,minmass,mtmp,mij
 integer           :: ntot,nrel,nsav,i,itmp

 if (iverbose >1) then
    write(iprint,*) 'Update after merge !! '
 endif
 ntot = ni+nj
 mij  = mi+mj

 allocate(masses(ntot))
!
!-- Mass sharing of both sinks to be consistent with the star creation method
!
 minmass  = 0.08/(mi*(umass/solarm))
 call divide_unit_seg(masses(1:ni),minmass,ni,iseed_sf)
 masses(1:ni) = masses(1:ni)*mi
 minmass  = 0.08/(mj*(umass/solarm))
 call divide_unit_seg(masses(ni+1:ntot),minmass,nj,iseed_sf)
 masses(ni+1:ntot) = masses(ni+1:ntot)*mj
!
!-- Choose how many protostars (1 to 3) remains inside the sink
!
 nsav = ceiling(3*ran2(iseed_sf))
 nrel = ntot - nsav
!
!-- Select survivors and init all other escapers
!
 if (merge_release_sort) then
    if (nsav < 3) then
       do i=1,nsav
          itmp = maxloc(masses(i:ntot),dim=1)
          mtmp = masses(itmp)
          masses(itmp) = masses(i)
          masses(i)    = mtmp
       enddo
    endif
 endif

 write(iprint,*) 'Sink collision : ', nrel, 'escapers produced on ', ntot,'seeds'

 mrel    = sum(masses(nsav+1:ntot))
 xi(1)   = xyzmh_ptmass(1,itest)
 xi(2)   = xyzmh_ptmass(2,itest)
 xi(3)   = xyzmh_ptmass(3,itest)
 hacci   = xyzmh_ptmass(ihacc,itest)
 vi(1)   = pxyz_ptmass(1,itest)
 vi(2)   = pxyz_ptmass(2,itest)
 vi(3)   = pxyz_ptmass(3,itest)
 xyzmh_ptmass(inseed,itest) = real(nsav)

 vcom = 0.
 xcom = 0.

 vl = sqrt(2./hacci) ! liberation velocity...

 do i=1,nrel
    call ronsphere(xk,iseed_sf)
    call ronsphere(vk,iseed_sf)
    xk = xk * hacci
    mk = masses(nsav+i)
    vk = vk * vl * sqrt(mij-mk)
    !
    !-- Star creation
    !
    xyzmh_ptmass(ihacc,nptmass+i)       = hacci*1.e-3
    xyzmh_ptmass(ihsoft,nptmass+i)      = h_soft_sinkgas
    xyzmh_ptmass(4,nptmass+i)           = mk
    xyzmh_ptmass(3,nptmass+i)           = xk(3)
    xyzmh_ptmass(2,nptmass+i)           = xk(2)
    xyzmh_ptmass(1,nptmass+i)           = xk(1)
    xyzmh_ptmass(ispinx,nptmass+i)      = 0. !
    xyzmh_ptmass(ispiny,nptmass+i)      = 0. ! -- No spin for the instant
    xyzmh_ptmass(ispinz,nptmass+i)      = 0. !
    xyzmh_ptmass(isftype,nptmass+i)     = 2.
    xyzmh_ptmass(inseed,nptmass+i)      = 0.
    pxyz_ptmass(1,nptmass+i)            = vk(1)
    pxyz_ptmass(2,nptmass+i)            = vk(2)
    pxyz_ptmass(3,nptmass+i)            = vk(3)
    fxyz_ptmass(1:4,nptmass+i)          = 0.
    if (iH2R > 0) call update_ionrate(nptmass+i,xyzmh_ptmass,h_acc)
    xcom(1) = xcom(1) + xyzmh_ptmass(4,nptmass+i) * xyzmh_ptmass(1,nptmass+i)
    xcom(2) = xcom(2) + xyzmh_ptmass(4,nptmass+i) * xyzmh_ptmass(2,nptmass+i)
    xcom(3) = xcom(3) + xyzmh_ptmass(4,nptmass+i) * xyzmh_ptmass(3,nptmass+i)
    vcom(1) = vcom(1) + xyzmh_ptmass(4,nptmass+i) * pxyz_ptmass(1,nptmass+i)
    vcom(2) = vcom(2) + xyzmh_ptmass(4,nptmass+i) * pxyz_ptmass(2,nptmass+i)
    vcom(3) = vcom(3) + xyzmh_ptmass(4,nptmass+i) * pxyz_ptmass(3,nptmass+i)
 enddo

 xcom = xcom/(mij-mrel)
 vcom = vcom/(mij-mrel)

 !
 !-- Center the system on itest position and velocity
 !
 do i=1,nrel
    xyzmh_ptmass(1,nptmass+i) = xyzmh_ptmass(1,nptmass+i) + xi(1)
    xyzmh_ptmass(2,nptmass+i) = xyzmh_ptmass(2,nptmass+i) + xi(2)
    xyzmh_ptmass(3,nptmass+i) = xyzmh_ptmass(3,nptmass+i) + xi(3)
    pxyz_ptmass(1,nptmass+i)  = pxyz_ptmass(1,nptmass+i)  + vi(1)
    pxyz_ptmass(2,nptmass+i)  = pxyz_ptmass(2,nptmass+i)  + vi(2)
    pxyz_ptmass(3,nptmass+i)  = pxyz_ptmass(3,nptmass+i)  + vi(3)
 enddo

 if (mrel > 0.) then
    xyzmh_ptmass(1,itest) = xyzmh_ptmass(1,itest) - xcom(1)
    xyzmh_ptmass(2,itest) = xyzmh_ptmass(2,itest) - xcom(2)
    xyzmh_ptmass(3,itest) = xyzmh_ptmass(3,itest) - xcom(3)
    xyzmh_ptmass(4,itest) = xyzmh_ptmass(4,itest) - mrel
    pxyz_ptmass(1,itest)  = pxyz_ptmass(1,itest)  - vcom(1)
    pxyz_ptmass(2,itest)  = pxyz_ptmass(2,itest)  - vcom(2)
    pxyz_ptmass(3,itest)  = pxyz_ptmass(3,itest)  - vcom(3)
 endif

 nptmass = nptmass + nrel

 deallocate(masses)

end subroutine ptmass_merge_release

!-------------------------------------------------------------------------
!+
!  subroutine to check if a core needs to create seeds or stars
!+
!-------------------------------------------------------------------------
subroutine ptmass_check_stars(xyzmh_ptmass,nptmass,time)
 use part, only:itbirth,isftype,inseed
 real,    intent(in) :: time
 integer, intent(in) :: nptmass
 real,    intent(in) :: xyzmh_ptmass(:,:)
 integer :: i
 real    :: tbirthi

 do i=1,nptmass
    tbirthi = xyzmh_ptmass(itbirth,i)
    if (nint(xyzmh_ptmass(isftype,i)) == 1 .and. xyzmh_ptmass(4,i)>0.) then
       if (tbirthi + tmax_acc < time) then
          if (ipart_createstars == 0) ipart_createstars = i
       endif
       if ((tbirthi + tseeds < time) .and. (nint(xyzmh_ptmass(inseed,i)) == 0) .and. &
        (ipart_createseeds == 0)) then
          ipart_createseeds = i
       endif
    endif
 enddo

end subroutine ptmass_check_stars


end module ptmass_frag
