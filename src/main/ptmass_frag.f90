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

 implicit none

 public :: ptmass_create_seeds,ptmass_create_stars
 public :: ptmass_check_stars,ptmass_merge_release,new_core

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
 real,   allocatable :: stack_frag(:,:) ! stack of the living fragments into sink particles (if overflow then wrap up)
 integer             :: ihead = 0

 integer             :: imass   = 1
 integer             :: iradius = 2
 integer             :: iclock  = 3
 integer             :: ialarm  = 4
 integer             :: ishare  = 5
 integer             :: iffrate = 6
 integer             :: icore   = 7
 integer             :: fragdim = 7


 integer             :: ncores
 integer             :: nfrags

 logical, public :: merge_release_sort = .true.

contains

!-------------------------------------------------------------------------
!+
!  Evolve one step further the fragmentation cascade inside all sink cores
!+
!-------------------------------------------------------------------------
subroutine evolve_cascade(dt,xyzmh_ptmass)
 use part, only:imacc
 real, intent(in) :: dt,xyzmh_ptmass(:,:)
 real    :: mi,frag(fragdim)
 real    :: mi1,mi2,q,dm
 integer :: i,ic1,ic2
 logical :: isringing
 !-- loop over the fragments to evovle their frag clock
 do i=1,ihead
    isringing = .false.
    frag = stack_frag(:,i)
    mi = frag(imass)
    dm = xyzhm_ptmass(imacc,frag(icore))

    if (mi < epsilon(mi)) cycle !-- dead fragments

    call frag_update_clockrate(dm,frag)
    call frag_clock_tick(dt,frag,isringing)


    if (isringing) then

       !-- split the mass of the parent fragment
       m1  = 1./(qratio + 1.)*mi
       m2  = mi - m1

       call new_fragment(ic1,m1,.false.)
       call new_fragment(ic2,m2,.true.)

    endif
 enddo
end subroutine evolve_cascade

!-------------------------------------------------------------------------
!+
!  Start the fragmentation cascade in a newly formed sink/core
!  or start the count for sf_frag == 1
!+
!-------------------------------------------------------------------------
subroutine new_core(i,xyzmh_ptmass,h_acc)
 use io,      only:fatal
 use physcon, only:pi
 integer, intent (in)    :: i
 real,    intent (in)    :: h_acc
 real,    intent (inout) :: xyzmh_ptmass(:,:)
 real :: mi

 if (sf_frag == 1) then
    xyzmh_ptmass(isftype,i) = 1.
    xyzmh_ptmass(inseed,i)  = 0.
 elseif (sf_frag == 2) then
    ncores = ncores + 1 !-- would have been overflowed in ptmass_create as < nptmass
    mi   = xyzmh_ptmass(4,i)
    call new_fragment(i,mi,.true.)
 else
    call fatal('ptmass_frag','wrong type of fragmentation (sf_frag)',i=sf_frag)
 endif

end subroutine new_core


!-------------------------------------------------------------------------
!+
!  push a new fragment onto the stack and set its properties (mass and clock)
!+
!-------------------------------------------------------------------------
subroutine new_fragment(i,mi,new)
 use random, only:ran2
 integer, intent(in) :: i
 real,    intent(in) :: mi
 logical, intent(in) :: new
 real    :: tff1
 integer :: k

 if (new) then !-- if new spawn at the end of the stack
    nfrags = nfrags + 1
    if (nfrags > maxfrag) call fatal('ptmass_frag','fragment number overflowed the queue capacity')
    ihead = ihead + 1
    if (ihead > maxfrag) call compact_stack() !-- lack of space in the stack: stream compaction
    k=ihead
 else !-- parent replaced by one of its chlid
    k=i
 endif

 tff1 = 1./sqrt((4*pi**2*frag(iradius)**3)/(8.*frag(imass)))

 stack_frag(ihead,imass)   = mi                   !-- set fragment mass (if neg fragment dead)
 stack_frag(ihead,ialarm)  = -log(ran2(iseed_sf)) !-- set clock alarm
 stack_frag(ihead,iclock)  = 0.                   !-- init clock to zero
 stack_frag(ihead,iffrate) = -tff1                !-- set freefall rate
 stack_frag(ihead,icore)   = i                    !-- set sink id

end subroutine new_fragment
!-------------------------------------------------------------------------
!+
!  Compute one tick of the fragmentation integral
!+
!-------------------------------------------------------------------------
subroutine frag_clock_tick(dt,frag,isringing)
 real,    intent(in)    :: dt
 real,    intent(inout) :: frag(:)
 logical, intent(inout) :: isringing
 real    :: deltaR
 integer :: i,isteps

 deltaR = frag(iffrate)*dt
 do i=1,isteps
    frag(iclock)  = frag(iclock)  + dR*phi_lut(frag(iradius))
    frag(iradius) = frag(iradius) + dR
 enddo
 isringing = .false.
 if (frag(iclock) > frag(ialarm)) isringing = .true.

end subroutine frag_clock_tick

!-------------------------------------------------------------------------
!+
!  update mass of the fragment and the corresponding clock rate
!+
!-------------------------------------------------------------------------
subroutine frag_update_clockrate(dm,frag)
 use physcon, only:pi
 real, intent(in)    :: dm
 real, intent(inout) :: frag(:)

 !-- update mass before computing the new rate
 frag(imass) = frag(imass) + dm*frag(ishare)
 !-- share could be updated if not fixed (for now fixed)
 frag(iffrate) = 1./sqrt((4*pi**2*frag(iradius)**3)/(8.*frag(imass)))

end subroutine frag_update_clockrate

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
