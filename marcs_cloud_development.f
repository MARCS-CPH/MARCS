!6-----------------------------------------------------------------------
C BEM�RK:         RS=0.00465047
C      RAU=1.00
C      STEFF=5770

!         version 2024      by KHM and TB: implementation of NonEq. Chemistry via KROME
!         version 2022      by BCE: update coupling to GGchem and to SW (DRIFT)
!                                   and to add irradiation
!         version 2018      by ERC: coupling to GGCHEM to model down to 100 K
!         version 2015      by DJ: coupling to DRIFT to model clouds
!         version 00-03-22  by UGJ includes JF's equilibrium and C2H opac.
!         version 97-03-14  by Uffe Graae Jorgensen: double precision
!         version 94-12-15  by Christiane Helling: Tsuji's molecular eq.
!  VMS    version 93-01-01  by Uffe Graae Jorgensen (Opacity Sampling, Sphericity)
!         version 90-03-07  by Aake Nordlund (stripped all line code, ODF)
!  Cyber  version 1975      by Gustafsson et al. (ODF)
!
! Iteration control parameters:
! NEWMOD can take the following values:
!     000=> start from a stored model
!     001=> start a new model
!     002=> no iterations; transfer in old model
!     003=> continue with new teff,logg,a/h
!     004=> continue with new tau-scale
!     005=> combine old model with temp from other file 
!     006=> start from a binary stored model
!     009=> one iteration to compute the limb functions, no correction on
!           the model, be careful to use the same parameters in the input file.
! If NEWMOD=1, one reads the last 3 entries of the input file, namely: 
!     taucnv=> approx. tau where convection starts
!     dtblnk=> approx. backwarming and surface cooling
!     taubln=> turnover between backw. and surf. cool.
!
! JONTYP can be:
!     001=> constant partition functions
!     002=> full pf, Bashek et al.
!     003=> full pf, Fischel et al., all possible ionisation states
!  
!-----------------------------------------------------------------------
      program scmarcs
      
      implicit real*8 (a-h,o-z)
      include 'parameter.inc'
      integer molh
      character molname*4,osfil*60,sampling*3,pp_sph*3
      logical pf,pfe,pfd,fixros,itstop,quit
      integer krome_on,krome_photo_on
      integer krome_debug,krome_return
      integer ivirga_on
      integer onemor
      real*8 krome_tmax,krome_photo_scale
      REAL*8 convec_efficiency, convec_flux, convec_grad_excess,
     &  convec_velocity, geom_height
      common/carciv/ larciv    !=1 if called from arciv, otherwise = 0
      common/cos/wnos(nwl),conos(ndp,nwl),wlos(nwl),wlstep(nwl),
     *  kos_step,nwtot,nosmol,newosatom,newosatomlist
     *    ,nchrom,OSFIL(maxosmol),MOLNAME(maxosmol),SAMPLING
      common /statec/ppr(ndp),ppt(ndp),pp(ndp),convec_efficiency(ndp),
     &  geom_height(ndp),convec_grad_excess(ndp),
     *  convec_velocity(ndp),convec_flux(ndp),ppe(ndp),tt(ndp),
     &    tauln(ndp),ro(ndp),
     * ntau,iter
      common /carc3/ f1p,f3p,f4p,f5p,hnic,presmo(33)
      common /cit/it,itmax
      common /ci4/dum,idum(96),molh 
      common /cpf/pf,pfe,pfd,fixros,itstop
      common /carc1/istral,idrab1,idrab2,idrab3,idrab4,idrab5,
     *  idrab6,iarch
      common /newmo/newmod
      common /cmolrat/ fold(ndp,8),molold,kl
      common /fullequilibrium/ partryck(ndp,maxmol),
     &  xmettryck(ndp,maxmet),xiontryck(ndp,maxmet),partp(ndp,0:maxmol),
     &  partpp(ndp,0:maxmol)
      common /cisph/isph
      common/ci5/abmarcs(18,ndp),anjon(18,5),h(5),part(18,5),
     *  dxi,f1,f2,f3,f4,f5,xkhm,xmh,xmy(ndp)
      logical pecap
      namelist /outlist/ masslinf, pecap
      common /coutlist/pplist(843)
      common /clevprint/ prj2(ndp),masslinf
      common /cpecap/ pecap
C krome_solve_params: initmd/conv_rate are read in MAINB (INITMD=/
C CNVRAT=, alongside INITAB=/CNVCRI=) but used only by krome_solve --
C this common just shares the values through to there.
      common /krome_solve_params/ initmd, conv_rate
      common/cabinit/abinit(natms),kelem(natms),nelem
      character atnames*2, molnames*8, molnames2*4
      common /ggchemresults/
     > tgk,pgesk,ppelGG,ggmuk,ggrhok,ppsumk,ppappsumk,ppnonappsumk,
     > ppat1sumk,ppat2sumk,ppmolsumk,ppgsk,rhon_total, f1gg, f5gg,
     > rCgg, rMggg, rAlgg, rSigg, rHegg
      common /ggchempp/ppallat(ndp,22),ppallmol(ndp,543)
     >                ,rhonallat(ndp,22),rhonallmol(ndp,543)
     >                ,gg_partpp(ndp,400)
     >                ,ppat(22),ppmol(543)
     >                ,idmarcspres(32),idggchempres(32)
     >                ,idmarcspart(75),idggchempart(75)
     >                ,atnames(22),molnames(543),molnames2(75)
      common /ggchembool/ iggcall
      common /noneq/ conv_crit,krome_on,krome_photo_on,
     >  krome_photo_scale,mixing_on
      common /noneq_time/ dt_start,dt_max,dt_inc,krome_tmax
      common /noneq_output/ krome_debug,krome_return
      common /noneq_initabund/ krome_init_abund_on
      common /photochem/ FLUX_RAD(ndp,nwreal) !second dimension should be nwtot, in most cases 7949
      integer :: cndnsa, clouds, latent
      common /virga/ ivirga_on, cndnsa, clouds, latent
      common /conv_help/ abund_freq,icalc_abund
      common /onemor_it/ onemor
      integer :: force_abund_next
      common /force_abund/ force_abund_next
C GUARD_STOP (2026-11-27): own small COMMON, not added to the already
C widely-shared /CPF/ -- SOLVE sets this instead of calling exit(3)
C directly, so archiv/listmo still run and full_output.dat still gets
C written before the program actually exits.
      logical :: guard_forced_stop
      common /guard_stop/ guard_forced_stop
C

! Initiation
      onemor = 0
      guard_forced_stop = .false.
      force_abund_next = 0
      larciv = 0
      call gettime(0)
      
      open(unit=5,file='mxms7.input',status='old',readonly)
      open(unit=7,file='mxmodel.dat',status='unknown')
      open(unit=9,file='data/jonabs.dat',status='old',readonly)
      open(unit=16,file='arcivaaa.dat',status='old',readonly)

      read(5,'(5(7x,i3,5x))') itmax,nprint,newmod,noarch,jontyp
      read(5,'(7x,i3,12x,a3)') molold,
     *  pp_sph

      if(pp_sph.eq.'sph' .or. pp_sph.eq.'SPH') isph = 1

      iggcall = 0
      call oldsta
      call mainb

      io=-1
      call initjn(io)
      call modjon(jontyp,io)
      call initab(io)


      molh = 0                           ! molh=1 => only h,h2,h2+ in molec. eq.
      metals = 0
      pecap = .false.  ! TRYCK/TRYCK_sph electron-pressure step cap: off unless
                        ! the input file sets pecap=.true. in &outlist (helps
                        ! oscillating/non-converging high-Z runs; can silently
                        ! truncate an otherwise-converged PPE(K) on runs that
                        ! don't need it, so it is opt-in, not default-on)
      read(5,outlist)
      pfd=itmax.lt.0
      if(pfd) itmax=-itmax
      pfe=itmax.le.nprint      
      
      if(newmod.eq.1) call startm
      if(newmod.eq.2) print*,' newmo=2; no iteration; trans old mod'
      if(newmod.eq.3) call scale(22)
      if(newmod.eq.4) then
        call resume(22,1)
        if (isph.eq.1) then 
          call tryck_sph
        else 
          call tryck
        end if
      end if
      if(newmod.eq.5) call coscal(22)
      if(newmod.eq.6) call oldarc(22)
      if(newmod.eq.7) read(22)
      if(newmod.eq.8) then
        read(22)
        call scale(22)
      end if
      
      if(newmod.ne.1) then
        if(isph.eq.1) then 
          call presnt_sph
        else 
          call presnt
        end if
      end if

      print *, 'Initiation finished.'
      
! Iterate model
      lun=22
      itstop=.false.
      quit=.false.
      onemor=0

      do it=1,itmax 
        print *
        write(*,'(a23,i3,a8)')' Iteration #           ',it,' started'
        call gettime(1)
        
        pf=it.gt.itmax-nprint
        if(quit) pf=.true.

        if (isph.eq.1) then 
          call solve_sph(1)
        else 
          call solve(1)
        end if
        
        if(newmod.eq.2) go to 102
        if(newmod.eq.9) goto 101
        
        if(isph.eq.1) then 
          call matrix_sph
        else 
          call matrix
        end if
        
      
        call newsta
        
        if(itstop.ne..True.) then !catches onemor iterations which are not converged
         onemor=0
        endif
        if(itstop .and. onemor.eq.1) quit=.true.
        if(itstop) onemor=1
C GUARD_STOP (2026-11-27): the state is already bad -- skip the
C "one more iteration to confirm convergence" dance and quit now.
        if(guard_forced_stop) quit=.true.
        if(quit) exit
      end do
      
      
      if(noarch.ge.2) go to 101
      call modjon(3,1)
      if(noarch.eq.1) goto 101
      call newsta
102   continue
      call archiv(22)
              call listmo(1,22,isph)


! End program
101   continue
      write(7,*) 'Model written out successfully.'
      call gettime(1)
      print *
      print *, 'Successful termination of execution!'
      print *
      if(it.gt.itmax) then
        print *, 'WARNING: Maximum number of iterations reached'
      end if
      if (guard_forced_stop) then
        print *, 'WARNING: stopped early after repeated Newton'//
     >    ' rejections -- NOT a converged model. Output reflects'//
     >    ' the last state reached before the stall.'
        call exit(3)
      end if

      stop
      end
      
C
      SUBROUTINE ABSKO(NEWT,NT,TSKAL,PESKAL,ISETA,J,ABSK,SPRID,nlayer)
      implicit real*8 (a-h,o-z)
      integer :: KOMPDBG1, KOMPDBG2
C
C        THE ROUTINE ADMINISTERS THE COMPUTATION OF ABSORPTION
C        COEFFICIENTS. IT CALLS THE ROUTINES, GIVING THE PROPER THERMO-
C        DYNAMIC INFORMATION ( J O N ) , THE DETAILS OF THE ABSORPTION
C        MECHANISMS ( D E T A B S ) AND THE FACTORS FOR THE INTERPOLATION
C        IN T  ( T A B S ) . IT CHOOSES (IF NECESSARY READS) THE RIGHT SET
C        OF ABSORPTION-COEFFICIENT DATA (ISETA), STATEMENT NO. 5 AND MAKES
C        THE INTERPOLATION IN T, STATEMENTS NOS. 10-18, AND THE SUMMATION
C        OF A ROSSELAND MEAN, IF INDICATED BY J = 0, STATEMENTS NOS. 25-28
C
C        NEWT SHOULD BE GT 1 THE FIRST TIME THIS ROUTINE IS USED,
C                       EQ 1 WHEN A NEW SET OF T-PE IS USED,
C                       EQ 0 OTHERWISE.
C
C        NT IS THE NUMBER OF T-PE POINTS. THE TEMPERATURES T SHOULD BE EX-
C        PRESSED IN KELVIN, THE ELECTRON PRESSURES PE IN DYNES PER CM2
C        ISETA IS THE WAVELENGTH-SET NUMBER, J THE WAVELENGTH NUMBER IN THAT
C        SET. J EQUAL TO ZERO INDICATES THAT A ROSSELAND MEAN IS WANTED.
C        THIS MEAN IS COMPUTED USING THE WAVELENGTH POINTS OF THE ACTUAL
C        SET (ISETA) AND THE QUADRATURE WEIGHTS GIVEN IN ROSW.
C        IN ABSK AND SPRID THE ABSORPTION AND SCATTERING COEFFICIENTS PER GRAM
C        OF STELLAR MATTER ARE STORED.
C
C        DIMENSIONS NECESSARY
C        AB(NKOMP),ABSK(1),FAKT(NKOMP),FAKTP(IFADIM),NTPO(NTO),PE(NT),PESKAL(1),
C        ROSW(MAX(NL)),SPRID(1),SUMW(NT),T(NT),TSKAL(1),XLA(MAX(NL)),
C        XLA3(MAX(NL))
C        THE DIMENSIONS ARE LOWER LIMITS.
C        DIMENSIONS OF ARRAYS IN COMMONS /CA2/,/CA3/ AND /CFIL/ ARE COMMENTED
C        ON IN SUBROUTINE INABS, THOSE OF ARRAYS IN COMMON /CA4/ IN SUBROUTINE
C        TABS.
C        NKOMP IS THE NUMBER OF 'COMPONENTS'
C        NL(I) IS THE NUMBER OF WAVELENGTHS IN WAVELENGTH SET I
C        NT IS THE NUMBER OF T-PE POINTS SUPPLIED IN TSKAL AND PESKAL
C        NTO IS THE NUMBER OF POINTS IN THOSE SCALES FOR WHICH A DETAILED
C              PRINT-OUT IS WANTED.
C
      include 'parameter.inc'
C
C      PARAMETER (KFADIM=4000,IFADIM=1000)
      DIMENSION TSKAL(NDP),PESKAL(NDP),ABSK(NDP),SPRID(NDP)
      DIMENSION FAKTP(ifadim)
      DIMENSION SUMW(NDP)
      COMMON/UTPUT/IREAD,IWRIT
      COMMON/CA2/ABKOF(40000),KOMPLA(6000),KOMPR,KOMPS,NKOMP
      COMMON/CA3/ILOGTA(30),NULL
      COMMON/CA4/AFAK(KFADIM),NOFAK(IFADIM),NPLATS(IFADIM)
      COMMON/CA5/AB(30),FAKT(30),PE(NDP),T(NDP),
     &           XLA(MAXWLSET),XLA3(MAXWLSET),RO,
     &           SUMABS,SUMSCA,VIKTR,ISET,NLB
      COMMON/CFIL/IRESET(10),ISLASK,IREAT
      COMMON/COUTR/NTO,NTPO(10)
      COMMON/CROS/ROSW(200)
      COMMON /CARC3/ F1P,F3P,F4P,F5P,HNIC,PRESMO(33)
      COMMON /CARC4/ PROV(30),NPROVA,NPROVS,NPROV
      COMMON/CI4/ TMOLIM,IELEM(16),ION(16,5),MOLH
      COMMON/CMOL1/EH,FE,FH,FHE,FC,FCE,FN,FNE,FO,FOE,FK,FKE,FS,FSE
     &             ,FT,FTE
      COMMON /DENSTY/ ROTEST(NDP),PRH2O(NDP)
      common /fullequilibrium/ partryck(ndp,maxmol),
     &  xmettryck(ndp,maxmet),xiontryck(ndp,maxmet),partp(ndp,0:maxmol),
     &  partpp(ndp,0:maxmol)
      COMMON /CMOLRAT/ FOLD(NDP,8),MOLOLD,KL
      COMMON /CMETPE/ PPEL(NDP), METPE
      common /ggchemresults/
     > tgk,pgesk,ppelGG,ggmuk,ggrhok,ppsumk,ppappsumk,ppnonappsumk,
     > ppat1sumk,ppat2sumk,ppmolsumk,ppgsk,rhon_total, f1gg, f5gg,
     > rCgg, rMggg, rAlgg, rSigg, rHegg
      common /ggchemdetabs / f1_dt(ndp), f5_dt(ndp), 
     >                       rC(ndp), rMg(ndp), rAl(ndp), 
     >                       rSi(ndp), rHe(ndp), ro_dt(ndp)
      INTEGER MOLH
C
C
      ISET=ISETA
      IF(NEWT.GT.1)ISETP=-1
      IF(NEWT.EQ.0)GO TO 5
C
C        FACTORS ONLY DEPENDENT ON T-PE
C
      CALL TABS(NT,TSKAL)

      IFAK=1
      KFAK=1
      JP=0
      KP=1
C
C        LOOP OVER THE T-PE POINTS ('THE FIRST NTP-LOOP')
      DO4 NTP=1,NT
      T(NTP)=TSKAL(NTP)
      PE(NTP)=PESKAL(NTP)
C        IS PRINT-OUT WANTED FOR T-PE POINT NO. NTP
      IOUTR=0
      IF(KP.GT.NTO)GO TO 3
      IF(NTP.EQ.NTPO(KP))GO TO 1
      GO TO 3
    1 IOUTR=1
      KP=KP+1
    3 CONTINUE
C
      if(j.le.0) then
        molhs=molh
        molh =0
      endif


      if(pe(ntp).le.1d-300) then
        print *, "Electron pressure too small in ABSKO"
        write(*,*) ntp,pe(ntp)
        write(*,*) ntp,PESKAL(ntp)
      end if
      
      CALL JON(T(NTP),PE(NTP),1,PG,RO,DUM,IOUTR)
      
      
      if(j.le.0) then
        !molh=molhs
        molh = 0

        prh2o(ntp)=partryck(ntp,4)
        
      endif
      if (nlayer == -1 ) then
        CALL DETABS(J,0,NTP,IOUTR,NTP)
      else 
        CALL DETABS(J,0,NTP,IOUTR,nlayer)
      end if

C NAN-GUARD (2026-11-22): pragmatic circuit-breaker, not a root-cause
C fix -- whatever opacity component comes back NaN here (seen at the
C K2-18b top boundary even after flooring PE) gets treated as a zero
C contribution instead of corrupting every other layer/wavelength via
C the shared AFAK/FAKTP cache.
      DO 97810 KOMPDBG1=1,NKOMP
        IF (FAKT(KOMPDBG1).NE.FAKT(KOMPDBG1) .OR.
     &    ABS(FAKT(KOMPDBG1)).GT.1.0D30) FAKT(KOMPDBG1)=0.D0
97810 CONTINUE
C
C        WE STORE THE FAKT ARRAY, MADE IN JON-DETABS IN LONGER ARRAYS NAMELY
C                  IN AFAK FOR TEMPERATURE-INDEPENDENT COMPONENTS
C                  IN FAKTP FOR TEMPERATURE-DEPENDENT ONES

      DO2 KOMP=1,KOMPR
      AFAK(KFAK)=FAKT(KOMP)
    2 KFAK=KFAK+1

      DO4 KOMP=KOMPS,NKOMP
      FAKTP(IFAK)=FAKT(KOMP)
      KFAK=KFAK+NOFAK(IFAK)
    4 IFAK=IFAK+1
C        END OF 'THE FIRST NTP-LOOP'
C
C        READING  OF A NEW WAVELENGTH SET IF INDICATED BY ISET
    5 IF(ISET.EQ.ISETP)GO TO 6
      IREADP=IRESET(ISET)
   51 READ(IREADP,END=52)ISETP,NLB,XLA,XLA3,NABKOF,ABKOF,NKOMPL,KOMPLA
      GO TO 5
   52 REWIND IREADP
      GO TO 51
C        ROSSELAND MEAN OR NOT
    6 IF(J.GT.0)GO TO 9
    7 J1=1
      J2=NLB
      DO8 NTP=1,NT
      SUMW(NTP)=0.
    8 ABSK(NTP)=0.
      GO TO 10
    9 J1=J
      J2=J
C
C        INTERPOLATION IN T
C        LOOP OVER ALL THE WAVELENGTHS IN CASE OF ROSSELAND MEAN. THIS
C        LOOP ENDS IN STATEMENT NO. 26
   10 CONTINUE
      DO26 JP=J1,J2
      KFAK=1
      IFAK=1
      KP=1
C
C        LOOP OVER THE T-PE POINTS ('THE SECOND NTP-LOOP')
      DO26 NTP=1,NT
C
C        IS PRINT-OUT WANTED FOR T-PE POINT NO. NTP
      IOUTR=0
      IF(KP.GT.NTO)GO TO 93
      IF(NTP.EQ.NTPO(KP))GO TO 92
      GO TO 93
   92 IOUTR=1
      KP=KP+1
      IF(KP.EQ.2)IOUTR=2
   93 CONTINUE
      IU=JP
C
C        COMPONENTS WITH ABSORPTION COEFFICIENTS INDEPENDENT OF THE
C        TEMPERATURE
C
      DO KOMP=1,KOMPR
      
      IF(KOMPLA(IU).LE.0)GO TO 12
C        THE VECTOR KOMPLA IS DETERMINED IN SUBROUTINE INABS.
C        KOMPLA GREATER THAN ZERO GIVES THE INDEX IN ABKOF, WHERE THE TABLE FOR
C        THIS COMPONENT AND WAVELENGTH BEGINS.
C        KOMPLA LESS THAN OR EQUAL TO ZERO INDICATES THAT THE ACTUAL ABSORPTION
C        COEFFICIENT FOR THIS COMPONENT AND WAVELENGTH IS ZERO, AS FOUND IN SUB-
C        ROUTINE INABS.
C
   11 INDEX=KOMPLA(IU)
      AB(KOMP)=AFAK(KFAK)*ABKOF(INDEX)
      
      GO TO 13
   12 AB(KOMP)=0.
   13 KFAK=KFAK+1
      IU=IU+NLB
      
      end do
C
C        COMPONENTS WITH T-DEPENDENT ABSORPTION COEFFICIENTS
      DO19 KOMP=KOMPS,NKOMP

      NOP=NOFAK(IFAK)

      IF(NOP.EQ.0)GO TO 17
      IF(KOMPLA(IU).LE.0)GO TO 17
   15 INDEX=NPLATS(IFAK)-1+KOMPLA(IU)

C        THE VECTOR NPLATS IS DETERMINED BY SUBROUTINE TABS. IT GIVES THE ARRAY
C        INDEX OF THE TEMPERATURE AT WHICH THE INTERPOLATION IN ABKOF
C        BEGINS. NOFAK, GIVING INFORMATION ON THE T-INTERPOLATION AND
C        POSSIBLY INDICATING THAT AB=0 (NOFAK=0) IS ALSO DETERMINED BY TABS
C
C        INTERPOLATION
      DELSUM=0.
      DO16 NP=1,NOP

      DELSUM=DELSUM+AFAK(KFAK)*ABKOF(INDEX)
      KFAK=KFAK+1
   16 INDEX=INDEX+1
      

C
C        HAS THE INTERPOLATION BEEN MADE ON THE LOGARITHM
      IF(ILOGTA(KOMP).GT.0)DELSUM=EXP(DELSUM)
C        MULTIPLICATION BY FACTOR FROM JON-DETABS
      DELSUM=DELSUM*FAKTP(IFAK)
      IF(DELSUM.GE.0)GO TO 162
C
C        A NEGATIVE INTERPOLATION RESULT
  161 IF(NULL.GT.0)WRITE(IWRIT,200)KOMP,DELSUM,JP,ISET,T(NTP)
  200 FORMAT(4H AB(,I4,11H) NEGATIVE=,E12.4,5X,17HFOR WAVELENGTH NO,I5,
     *5X,6HSET NO,I5,5X,2HT=,F10.4,'  AND THEREFORE PUT =0 ***ABSKO***')
      AB(KOMP)=0.
      GO TO 18
  162 AB(KOMP)=DELSUM
      GO TO 18
   17 AB(KOMP)=0.
      KFAK=KFAK+NOP
   18 IU=IU+NLB
   19 IFAK=IFAK+1
C
C        WE MULTIPLY BY WAVELENGTH-DEPENDENT  FACTORS AND ADD UP. THIS IS
C        DONE IN DETABS.
      
      if (nlayer == -1 ) then
            CALL DETABS(J,JP,NTP,IOUTR,NTP)
      else 
            CALL DETABS(J,JP,NTP,IOUTR,nlayer)
      end if

C NAN-GUARD (2026-11-22): see the matching note at the other DETABS
C call site above.
      DO 97811 KOMPDBG2=1,NKOMP
        IF (FAKT(KOMPDBG2).NE.FAKT(KOMPDBG2) .OR.
     &    ABS(FAKT(KOMPDBG2)).GT.1.0D30) FAKT(KOMPDBG2)=0.D0
97811 CONTINUE
C
      IF(J.LE.0)GO TO 25
   24 ABSK(NTP)=SUMABS
      SPRID(NTP)=SUMSCA
      GO TO 26
C
C        SUMMATION TO GET A ROSSELAND MEAN
   25 CONTINUE
C use only central wavelengthinterval for Rosseland to avoid too
C large "abitrariness" on the value due to very small kap_nu in the
C wings of the planck function.
      if (xla(jp).le.5000. .or. xla(jp).ge.1.e5) go to 26
C DIVIDE-BY-ZERO GUARD (2026-08-12): with the Rosseland grid now
C reaching into the far-IR, some points inside this 5000-1e5 A window
C (e.g. ~96000A, past both O2-O2's and O2-N2's CIA tabulated ranges,
C 86956A and 76920A respectively) can have SUMABS+SUMSCA underflow to
C exactly 0.0 if every continuum contributor (atomic bound-free beyond
C its jonabs.dat table, CIA beyond its own wavenumber range, Rayleigh
C numerically negligible) vanishes at that specific wavelength -- traced
C as the source of a NaN Rosseland mean (test66, layer 1, iteration 2).
C A 1e-40 floor is far below any physically meaningful opacity here
C (real contributions in this window are >>1e-40 whenever anything
C actually absorbs/scatters) so this only guards the genuine
C all-zero case, not a real physical contribution.
      SUMABSSCA=MAX(SUMABS+SUMSCA,1.D-40)
      IF(J.EQ.0) ABSK(NTP)=ABSK(NTP)+ROSW(JP)*VIKTR/SUMABSSCA
      IF(J.LT.0) ABSK(NTP)=ABSK(NTP)+ROSW(JP)*VIKTR/MAX(SUMABS,1.D-40)
      SUMW(NTP)=SUMW(NTP)+ROSW(JP)*VIKTR
   26 CONTINUE
C
C        END OF 'THE SECOND NTP-LOOP'
C
      IF(J.GT.0)GO TO 29
      DO28 NTP=1,NT
      SPRID(NTP)=0.
C DIVIDE-BY-ZERO GUARD, PART 2 (2026-08-12): the real culprit behind
C the test66 NaN. This is the FINAL Rosseland-mean normalization --
C ABSK(NTP) here is the accumulated SUM from the JP loop above, not a
C per-wavelength value, so the earlier per-term floor (SUMABSSCA) does
C NOT protect this division: every individual term can legitimately
C underflow to exactly 0.0 (VIKTR itself underflows at long
C wavelength/low T well before SUMABSSCA's floor is even relevant),
C making the ACCUMULATED ABSK(NTP) exactly 0.0 after the whole loop
C for a cold, low-density layer with the Rosseland grid's far-IR
C extension. Confirmed via instrumentation: SUMABS/SUMSCA/VIKTR/ABSK
C were never individually NaN anywhere in the JP loop, yet ROSSOP's
C returned value was -- this line was the only remaining division.
   28 ABSK(NTP)=SUMW(NTP)/MAX(ABSK(NTP),1.D-40)
C
   29 CONTINUE
      RETURN
      END

************************************************************************
      SUBROUTINE AINV3(A,M)
      implicit real*8 (a-h,o-z)
C
C***** THIS SUBROUTINE EVALUATES THE INVERSE OF A
C***** SQUARE M*M MATRIX A
C***** THE DIMENSIONS OF THE ARRAYS MAY BE INTEGER VARIABLES WHEN USED**
C***** ON THE IBM 7094,BUT THEY MUST BE INTEGER CONSTANTS ON THE IBM 113
C
      DIMENSION A(8,8),C(8),IND(8)
C
CC
C
  100 AMAX=0.0
      DO 2 I=1,M
      IND(I)=I
      IF(DABS(A(I,1))-AMAX)2,2,3
    3 AMAX=DABS(A(I,1))
      I4=I
    2 CONTINUE
      MM=M-1
      DO 111 J=1,MM
      IF(I4-J)6,6,4
    4 ISTO=IND(J)
      IND(J)=IND(I4)
      IND(I4)=ISTO
      DO 5 K=1,M
      STO=A(I4,K)
      A(I4,K)=A(J,K)
      A(J,K)=STO
    5 CONTINUE
    6 AMAX=0.0
      J1=J+1
      DO 11 I=J1,M
      A(I,J)=A(I,J)/A(J,J)
      DO 10 K=J1,M
      A(I,K)=A(I,K)-A(I,J)*A(J,K)
      IF (K-J1)14,14,10
   14 IF(DABS(A(I,K))-AMAX)10,10,17
   17 AMAX=DABS(A(I,K))
      I4=I
   10 CONTINUE
   11 CONTINUE
  111 CONTINUE
      DO 140 I1=1,MM
      I=M+1-I1
      I2=I-1
      DO 41 J1=1,I2
      J=I2+1-J1
      J2=J+1
      W1=-A(I,J)
      IF(I2-J2)141,43,43
   43 DO 42 K=J2,I2
      W1=W1-A(K,J)*C(K)
   42 CONTINUE
  141 C(J)=W1
   41 CONTINUE
      DO 40 K=1,I2
      A(I,K)=C(K)
   40 CONTINUE
  140 CONTINUE
      DO 150 I1=1,M
      I=M+1-I1
      I2=I+1
      W=A(I,I)
      DO 56 J=1,M
      IF (I-J)52,53,54
   52 W1=0.0
      GO TO 55
   53 W1=1.0
      GO TO 55
   54 W1=A(I,J)
   55 IF(I1-1)156,156,57
   57 DO 58 K=I2,M
      W1=W1-A(I,K)*A(K,J)
   58 CONTINUE
  156 C(J)=W1
   56 CONTINUE
      DO 50 J=1,M
      A(I,J)=C(J)/W
   50 CONTINUE
  150 CONTINUE
C        DENNA RUTIN LOESER TAANSPORTEKVATIONEN MED FEAUTRIERS METOD,
      DO 60 I=1,M
   63 IF(IND(I)-I)61,60,61
   61 J=IND(I)
      DO 62 K=1,M
      STO=A(K,I)
      A(K,I)=A(K,J)
      A(K,J)=STO
   62 CONTINUE
      ISTO=IND(J)
      IND(J)=J
      IND(I)=ISTO
      GO TO 63
   60 CONTINUE
      RETURN
      END
**********************************************************************
      subroutine algebn(n)
      implicit real*8 (a-h,o-z)
*
*  algebn does the algebraic manipulations when solving the radiation
*  transoport+flux equation system.  The routine is called once per
*  wavelength point.  The results are subtracted from the matrices O
*  and Q, which describe the dependence of the flux and radiation
*  pressure equations on the mean intensities.  The matrices are
*  arranged as follows:
*
*  a2(1)  a3(1)                               b2(1)  b3(1)
*  a1(2)  a2(2)  a3(2)                        b1(2)  b2(2)  b3(2)
*         a1(3)  a2(3)  a3(3)                        b1(3)  b2(3)  b3(3)
*                  .................                         ............
*                                a1(n)  a2(n)
*
*
*  d2(1)
*  d1(2)  d2(2)
*         d1(3)  d2(3)
*                ..................
*                                d1(n)  d2(n)
*
*  c(1)
*         c(2)
*                c(3)
*                 .................
*                                c(n)
*  i.e.,
*
*                   A*dJ + B *dT + E *dPe = 0
*  sum over wavel:  C*dJ + O1*dT + O2*dPe = 0
*  sum over wavel:  D*dJ + Q1*dT + Q2*dPe = 0
*
*  where A and B are tridiagonal, D is bi-diagonal, C is diagonal,
*  and the O and Q matrices are full.
*
*  n is the rank of the matrices.  Operation count 17 n**2 flops.
*
*  Modifierad nov-72/aake.
*  Subtracts d*ainverse*b from q and c*ainverse*b from o, where c is a
*  diagonal matrix and o is a full matrix.
*
*  Modified oct-78/aake.
*  b is now tridiagonal.
*
*  Modified june-79/aake.
*  Following stein (priv. comm. -79), a2 contains the row sum of
*  elements instead of the diagonal eelement.  This eliminates the
*  need for double precision.
*
*  Modified may-89/aake.
*  Bug in the inversion of A fixed.  Syntax cleaned up to show the
*  function more clearly (fortran 77 syntax).
*
      include 'parameter.inc'
c
      dimension a1(ndp),a2(ndp),a3(ndp),d1(ndp),d2(ndp),c(ndp),h(ndp),
     * b1(ndp),b2(ndp),b3(ndp),g1(ndp),q1(ndp,ndp),o1(ndp,ndp),
     * e1(ndp),e2(ndp),e3(ndp),g2(ndp),q2(ndp,ndp),o2(ndp,ndp)
      common/space1/a1,a2,a3,d1,d2,b1,b2,b3,c,q1,o1,
     * e1,e2,e3,q2,o2
*
*  a1(k) stores the fraction of row k-1 to subtract from row k
*  a2(k) stores the normalization factor for row k
*  a3(k) stores the fraction of (normalized) row k+1 to subtract
*        from (normalized) row k
*
      do 1 k=1,n-1
*
*  scaling factor to apply to row k
*
        f=1./(a2(k)-a3(k))
*
*  fraction of row k to add to row k+1
*
        a1(k+1)=a1(k+1)*f
*
*  the new rowsum in row k+1
*
        a2(k+1)=a2(k+1)-a1(k+1)*a2(k)
*
*  scale super-diagonal, save scale factor
*
        a3(k)=a3(k)*f
        a2(k)=f
    1 continue
*
*  last scaling factor
*
      a2(n)=1./a2(n)
*
      do 7 l=1,n
*
*  We first initialize the l'th column vector in Ainv*B.  At this point
*  we also normalize by multiplying each row with a2(k).
*
      do 3 k=1,l-2
        g1(k)=0.
        g2(k)=0.
    3 continue        
*
      if (l.eq.1) then
        g1(l  )  =b2(l  )
        g2(l  )  =e2(l  )
      else
        g1(l-1)=b3(l-1)
        g2(l-1)=e3(l-1)
        g1(l  )  =b2(l  )-a1(l  )*g1(l-1)
        g2(l  )  =e2(l  )-a1(l  )*g2(l-1)
      endif
      if (l.lt.n) then
        g1(l+1)=b1(l+1)-a1(l+1)*g1(l  )
        g2(l+1)=e1(l+1)-a1(l+1)*g2(l  )
      endif
*
*  Eliminate the sub-diagonal in A by adding a fraction of row k-1 to
*  row k.  [2 flops average].
*
      do 4 k=l+2,n
        g1(k)=-a1(k)*g1(k-1)
        g2(k)=-a1(k)*g2(k-1)
    4 continue
*
*  Eliminate the super-diagonal by adding a fraction of (normailzed)
*  row k+1 to (normalized) row k.  [3 flops average].
*
      g1(n)=a2(n)*g1(n)
      g2(n)=a2(n)*g2(n)
      do 6 k=n-1,1,-1
        g1(k)=a2(k)*g1(k)-a3(k)*g1(k+1)
        g2(k)=a2(k)*g2(k)-a3(k)*g2(k+1)
    6 continue
*
*  Subtract the results from the Q and O matrices.
*  [12 flops]
*
      o1(1,l)=o1(1,l)-c(1)*g1(1)
      o2(1,l)=o2(1,l)-c(1)*g2(1)
      q1(1,l)=q1(1,l)-d2(1)*g1(1)
      q2(1,l)=q2(1,l)-d2(1)*g2(1)
      do 7 k=2,n
        o1(k,l)=o1(k,l)-c(k)*g1(k)
        o2(k,l)=o2(k,l)-c(k)*g2(k)
        q1(k,l)=q1(k,l)-d1(k)*g1(k-1)-d2(k)*g1(k)
        q2(k,l)=q2(k,l)-d1(k)*g2(k-1)-d2(k)*g2(k)
    7 continue
*
      return
      end
**********************************************************************
      SUBROUTINE ARCHIV(LUN)
      implicit real*8 (a-h,o-z)
C
C        THIS ROUTINE STORES ALL INTERESTING INFORMATION ON A MODEL ON
C        FORTRAN FILE IARCH. MOREOVER, IT PUNCES CARDS FOR BELL'S USE.
C
      include 'parameter.inc'
      
C
      CHARACTER*1  DAY(10)
      CHARACTER*10 DAG,KLOCK
      DIMENSION ABSKA(NDP),SPRIDA(NDP)
      DIMENSION ABSKTR(MAXWLSET),SPRTR(MAXWLSET)
      DIMENSION PRESMP(33)     !345??? was 33 ??? (UGJ/Sep.10.98)
      EQUIVALENCE (DAG,DAY(3))
C
C        COMMONS SHARED BY MAIN PROGRAM
C        THESE SHOULD BE MODIFIED BY NORDLUND FOR HIS PURPOSES.
      INTEGER K_RADEQ
      REAL*8 convec_efficiency, convec_grad_excess, convec_velocity,
     &  geom_height
      common/carciv/ larciv    !=1 if called from arciv, otherwise = 0
      COMMON /TAUC/TAU(NDP),DTAULN(NDP),JTAU
      COMMON/STATEC/PRAD(NDP),PTURB(NDP),P(NDP),convec_efficiency(NDP),
     &  geom_height(NDP),convec_grad_excess(NDP),
     &              convec_velocity(NDP),FLUXC(NDP),PE(NDP),T(NDP),
     &              TAUDUM(NDP),RO(NDP),NTAU,ITMAX
      COMMON /ROSSC/XKAPR(NDP),CROSS(NDP)
      COMMON /CTEFF/TEFF,FLUX
      COMMON/CG/G,KONSG
      COMMON /MIXC/PALFA,PBETA,PNY,PY
      COMMON /CSTYR/K_RADEQ,NOCONV
      COMMON/CLINE4/ILINE
      COMMON/CARC1/ISTRAL,IDRAB1,IDRAB2,IDRAB3,IDRAB4,IDRAB5,IDRAB6,
     &             IARCH
      COMMON/CFIL/IRESET(10),IDUM3,IDUM4
      COMMON /CVAAGL/XLB(500),W(500),NLB
      COMMON/CXLSET/XL(200,10),IDUM6,NL(10)
      COMMON /CSPHER/DIFLOG,RADIUS,RR(NDP),NCORE  
      COMMON /CTAUM/TAUM
C
C        COMMON SHARED BY SOLVE
      COMMON /CARC2/TKORRM(NDP),FCCORR(NDP),FLUXME(NWL),TAU5(NDP),INORD
C
C        COMMONS SHARED BY JON
      COMMON/CI5/abmarcs(18,ndp),ANJON(18,5),H(5),PART(18,5),
     *DXI,F1,F2,F3,F4,F5,XKHM,XMH,XMY(ndp)
      COMMON/CI1/FL2(5),PARCO(45),PARQ(180),SHXIJ(5),TPARF(4),
     *XIONG(16,5),EEV,ENAMN(ndp),SUMH(ndp),XKBOL,NJ(16),IEL(16),
     *SUMM(ndp),NEL
      COMMON/CI4/ TMOLIM,IELEM(16),ION(16,5),MOLH
      COMMON/CMOL2/PPKDUM(33),NMOL
      COMMON/CARC3/F1P,F3P,F4P,F5P,HNIC,PRESMO(33)
      COMMON /CMOLRAT/ FOLD(NDP,8),MOLOLD,KL
C
C        COMMON SHARED BY DETABS
      COMMON/CARC4/PROV(30),NPROVA,NPROVS,NPROV
      COMMON /CHAR/ ABNAME(30),SOURCE(30)
      common /cmtest/pgm1(ndp),pgm2(ndp),pem1(ndp),pem2(ndp)
     *     ,tm1(ndp),tm2(ndp),pgos(ndp)
      common /fullequilibrium/ partryck(ndp,maxmol),
     &  xmettryck(ndp,maxmet),xiontryck(ndp,maxmet),partp(ndp,0:maxmol),
     &  partpp(ndp,0:maxmol)
      COMMON /CMETPE/ PPEL(NDP), METPE
      common /ggchemmu/ggmu(NDP),ggrho(NDP),ppsum(ndp),ppappsum(ndp),
     &   ppnonappsum(ndp),tg(ndp),pges(ndp)
     &  ,ppat1sum(ndp),ppat2sum(ndp),ppmolsum(ndp),ppgs(ndp)
c        COMMON SHARED BY GGCHEM
      common /ggchemresults/
     > tgk,pgesk,ppelGG,ggmuk,ggrhok,ppsumk,ppappsumk,ppnonappsumk,
     > ppat1sumk,ppat2sumk,ppmolsumk,ppgsk,rhon_total, f1gg, f5gg,
     > rCgg, rMggg, rAlgg, rSigg, rHegg
      character atnames*2, molnames*8
      common /ggchempp/ppallat(ndp,22),ppallmol(ndp,543)
     >                ,rhonallat(ndp,22),rhonallmol(ndp,543)
     >                ,gg_partpp(ndp,400)
     >                ,ppat(22),ppmol(543)
     >                ,idmarcspres(32),idggchempres(32)
     >                ,idmarcspart(75),idggchempart(75)
     >                ,atnames(22),molnames(543),molnames2(75)

      common /ggchemdetabs / f1_dt(ndp), f5_dt(ndp), 
     >                       rC(ndp), rMg(ndp), rAl(ndp), 
     >                       rSi(ndp), rHe(ndp), ro_dt(ndp)
      
      CHARACTER*8 SOURCE,ABNAME
      INTEGER MOLH
               
C
c      print *, "archiv called"
      larciv = 1
      IARCH=LUN
      ISTAN2=1
      JSTAN2=NL(1)+1
      
      DO 60 K=1,JTAU
60    FCCORR(K)=3.14159*FCCORR(K)
C
C        WHICH PROGRAM WAS USED AND WHEN
C
C NOT SUPPORTED ON APOLLO      CALL ISODAT(DAY,KLOCK)
      WRITE(IARCH)INORD,DAG,KLOCK
C
C        STORE MODEL PARAMETERS
      WRITE(IARCH)TEFF,FLUX,G,PALFA,PNY,PY,PBETA,ILINE,ISTRAL,K_RADEQ,
     &            IDRAB1,IDRAB2,IDRAB3,IDRAB4,IDRAB5,IDRAB6,
     &            ITMAX,NEL,(abmarcs(I,1),I=1,NEL)
      WRITE(IARCH)JTAU,NCORE,DIFLOG,TAUM,RADIUS,(RR(K),K=1,JTAU)
C
C        STORE LAST TEMPERATURE-CORRECTION ARRAY
      WRITE(IARCH)JTAU,(TKORRM(K),K=1,JTAU),(FCCORR(K),K=1,JTAU)
C
C        COMPUTE AND STORE THERMODYNAMIC QUANTITIES AND DEPTHSCALES.
C
      DO 20 K=1,JTAU
      KL=K
C
C        JUST PRELIMINARY WE CHANGE TO FULL MOLECULAR EQUILIBRIUM. THIS
C        COMPUTED FOR DEMONSTRATION - IT IS NOT CONSISTENT WITH THE PRES
C        DENSITIES ETC GIVEN IN THE LISTING (WHERE ONLY H2 IS CONSIDERED
C        PORTANT). THE TAU(STANDARD) VALUES ARE NOT QUITE CONSISTENT, HO
C        THIS IS CERTAINLY QUITE UNIMPORTANT FOR MOST MODELS.
      MOLHO=MOLH
      MOLH=0
      
      if(metpe.eq.1) then
      CALL ABSKO(1,1,T(K),PE(K),ISTAN2,JSTAN2,ABSKA(1),SPRIDA(1),k)
      else if(metpe.eq.2) then
      if (T(k).gt.2000.) then
      CALL ABSKO(1,1,T(K),PE(K),ISTAN2,JSTAN2,ABSKA(1),SPRIDA(1),k)
      else
      CALL ABSKO(1,1,T(K),PPEL(K),ISTAN2,JSTAN2,ABSKA(1),SPRIDA(1),k)
      endif
      end if

      if(k.eq.1 .or. k.eq.jtau) write(6,2001) k,t(k),pe(k),ppel(k)
2001  format(' in archiv; k,t,pe,ppel = ',i3,f8.3,2e12.3)
C be careful with the meaning of presmp -- study later!!! (UGJ 25/1/01):

      DO 101 I=1,33          !345
C  also in Tsujis routine is the number of molecules called NMOL
C  for no confusing I didn't use this name here
       PRESMP(I)=MAX(PARTRYCK(KL,I),1.D-99)
 101  CONTINUE
     
      HNIP=HNIC
C        CHANGE BACK AGAIN
      CALL TERMO(k,T(K),PE(K),PRAD(K),PTOT,RRO,CP,CV,AGRAD,Q,U2)
      FORE=(ABSKA(1)+SPRIDA(1))/XKAPR(K)
      FURE=1./(XKAPR(K)*RRO)
      IF(K.GT.1)GO TO 11
      TAUS=FORE*TAU(1)
      Z=0.
      GO TO 12
   11 TAUS=TAUS+(TAU(K)-TAU(K-1))*(FORE+FOREM)*0.5
      Z=Z+(TAU(K)-TAU(K-1))*(FURE+FUREM)*0.5
   12 FOREM=FORE
      FUREM=FURE
C
      K1=MIN0(K+1,JTAU)
      PG=P(K)-PRAD(K)-0.5*(PTURB(K)+PTURB(K1))
      EMU=(1.38*RRO*T(K))/(1.67E-8*PG)
      if (U2.lt.0.) then
         U2 = -U2
      end if
      U=SQRT(U2)
C
C INTERPOLATE THE CONVECTIVE FLUX AND VELOCITY TO THE DEPTH POINTS
C LOGARITHMICALLY
      IF(K.GT.1) GO TO 13
C K=1
      FCONV=0.
      V=0.
      GO TO 15
13    IF(K.EQ.JTAU) GO TO 14
C K"1,<JTAU
      YA=(TAU(K)-TAU(K-1))/(TAU(K+1)-TAU(K-1))
      YB=1.-YA
      FCONV=YA*FLUXC(K+1)+YB*FLUXC(K)
      IF(FLUXC(K).GT.0..AND.FLUXC(K+1).GT.0.) FCONV=
     &   EXP(YA*log(FLUXC(K+1))+YB*log(FLUXC(K)))
      V=YA*convec_velocity(K+1)+YB*convec_velocity(K)
      IF(convec_velocity(K).GT.0..AND.convec_velocity(K+1).GT.0.) V=
     &   EXP(YA*log(convec_velocity(K+1))+YB*log(convec_velocity(K)))
      GO TO 15
14    CONTINUE
C K=JTAU
      YA=(2.*TAU(K)-TAU(K-1)-TAU(K-2))/(TAU(K)-TAU(K-2))
      YB=1.-YA
      FCONV=YA*FLUXC(K)+YB*FLUXC(K-1)
      IF(FCONV.GT.FLUX) FCONV=FLUX
      V=YA*convec_velocity(K)+YB*convec_velocity(K-1)
15    CONTINUE
      ANCONV=FCONV/FLUX
C
C partial pressure of He is put into presmo(17)

        XNHE = abmarcs(2,k) / (XMH*XMY(k)) 
        PRESMO(17) = 1.38053d-16 * T(K) * XNHE * RRO
        PRESMP(17)=MAX(PRESMO(17),1.D-99)

      WRITE(IARCH)K,TAU(K),TAUS,Z,T(K),PE(K),PG,PRAD(K),PTURB(K),
     &            XKAPR(K),RRO,EMU,CP,CV,AGRAD,Q,U,V,ANCONV,HNIP,
     &            NMOL,(PRESMP(I),I=1,NMOL)
   20 CONTINUE
C
      do  k=1,ndp
            K1=MIN0(K+1,ndp)
            PGm2(k)=P(K)-PRAD(K)-0.5*(PTURB(K)+PTURB(K1))
            pem2(k)=pe(k)
            tm2(k)=t(k)
      end do
C
C        STORE TYPICAL IONIZATION EQUILIBRIA AND ABSORPTION COEFFICIENTS
C
      NLP=NL(1)+1
      WRITE(IARCH)(NJ(I),I=1,NEL),NLP,(XL(J,1),J=1,NLP),
     &   NPROV,NPROVA,NPROVS,(ABNAME(KP),SOURCE(KP),KP=1,NPROV)
      IF (NLP.GE.21) WRITE(7,*) ' *** ERROR: NLP>20 ****'
C
CUGJ STORE ABSORBTIONKOEFFICIENT, SCATTERING AND LAMBDA FOR SPECTRUM 
CUGJ CALCULATIONS
C
      DO 25 K=1,JTAU
      DO 27 J=1,NLP
      if(metpe.eq.1) then
      CALL ABSKO(1,1,T(K),PE(K),1,J,ABSKA(1),SPRIDA(1),k)
      else if(metpe.eq.2) then
      if (T(k).gt.2000.) then
      CALL ABSKO(1,1,T(K),PE(K),1,J,ABSKA(1),SPRIDA(1),k)
      else
      CALL ABSKO(1,1,T(K),PPEL(K),1,J,ABSKA(1),SPRIDA(1),k)
      endif 
      end if
      
      ABSKTR(J)=ABSKA(1)
27    SPRTR(J)=SPRIDA(1)
      WRITE(IARCH) (ABSKTR(J),J=1,NLP)
      WRITE(IARCH) (SPRTR(J),J=1,NLP)
25    CONTINUE
C
      DO40 K=1,JTAU
      KL=K
      TAUK=log10(TAU(K))+10.01
      KTAU=TAUK
      DO32 J=1,NLP
      if(metpe.eq.1) then
      CALL ABSKO(1,1,T(K),PE(K),1,J,ABSKA(1),SPRIDA(1),k)
      else if(metpe.eq.2) then
      if (T(k).gt.2000.) then
      CALL ABSKO(1,1,T(K),PE(K),1,J,ABSKA(1),SPRIDA(1),k)
      else
      CALL ABSKO(1,1,T(K),PPEL(K),1,J,ABSKA(1),SPRIDA(1),k)
      endif
      end if
      IF(J.GT.1)GO TO 31
      DO30 I=1,NEL
      NJP=NJ(I)
      WRITE(IARCH)K,TAU(K),T(K),PE(K),IEL(I),abmarcs(I,1),
     &    (ANJON(I,JJ),JJ=1,NJP),(PART(I,JJ),JJ=1,NJP)
   30 CONTINUE
   31 WRITE(IARCH)K,TAU(K),(PROV(KP),KP=1,NPROV),ABSKA(1),SPRIDA(1)
   32 CONTINUE
   40 CONTINUE
C
C        STORE FLUXES
C
      WRITE(IARCH)NLB,(XLB(J),FLUXME(J),J=1,NLB),(W(J),J=1,NLB)
C
      OPEN(UNIT=33,FILE='FLUX.DAT',STATUS='unknown')
      DO 324 J=1,NLB
      FLUXME(J)=3.14159*FLUXME(J)
      WRITE(33,333) XLB(J),FLUXME(J)
  324 CONTINUE
      CLOSE(33)
333   FORMAT(1P2E15.5)

      RETURN
      END
C
      FUNCTION BPL(T,X)
      implicit real*8 (a-h,o-z)
C
C T*X must be greater than 1.7e6 to give BPL > 1.e-37
C BPL therefore limited to be > 1.e-30. UGJ 900510
C (generally changed to > 1.e-20 due to conv. problems. UGJ 961230)
C
      COMMON /BPLC/EX,X5
      DATA CP/1.191E27/,C2/1.438E8/  !CP is 2hc2 and C2 hc/k

      X5=((X**2)**2)*(X/CP)
      EX=EXP(-C2/(T*X))
      BPL=EX/((1.-EX)*X5)
      BPL = MAX(1.0D-99,BPL)
      RETURN
C
      ENTRY DIVBP(T,X)
      X6=X5*X
      TEX=T*(1.-EX)
      BPL=C2*(EX/TEX)/(TEX*X6)
      BPL = MAX(1.0D-99,BPL)
      RETURN
      END
C     MARK 4 RELEASE NAG COPYRIGHT 1974
C     MARK 4.5 REVISED
C     THIS ROUTINE ATTEMPTS TO SOLVE A REAL POLYNOMIAL EQUATION
C     HAVING N COEFFICIENTS (DEGREE  EQUALS  N-1) USING THE SEARCH
C     ALGORITHM PROPOSED IN GRANT AND HITCHINS (1971) TO
C     LIMITING MACHINE PRECISION.  ON ENTRY THE COEFFICIENTS
C     OF THE POLYNOMIAL ARE HELD IN THE ARRAY A(N), WITH A(0)
C     HOLDING THE COEFFICIENT OF THE HIGHEST POWER.  ON NORMAL
C     ENTRY THE PARAMETER IFAIL HAS VALUE 0 (HARD FAIL) OR 1
C     (SOFT FAIL) AND WILL BE ZERO ON SUCCESFUL EXIT WITH
C     THE CALCULATED ESTIMATES OF THE ROOTS HELD AS
C     REZ(K)+IIMZ(K), K EQUALS 1(1)N-1, IN APPROXIMATE DECREASING
C     ORDER OF MODULUS.  THE VALUE OF TOL IS OBTAINED BY
C     CALLING THE NAG ROUTINE X02AAF.
C     ABNORMAL EXITS WILL BE INDICATED BY IFAIL HAVING
C     VALUE 1 OR 2.  THE FORMER IMPLIES THAT EITHER A(1) EQUALS 0
C     OR N.LT.2 OR N.GT.100.  FOR IFAIL  EQUALS  2, A POSSIBLE
C     SADDLE
C     POINT HAS BEEN DETECTED.  THE NUMBER OF COEFFICIENTS
C     OF THE REDUCED POLYNOMIAL IS STORED IN N AND ITS
C     COEFFICIENTS ARE STORED IN A(1) TO A(N), THE ROOTS
C     THUS FAR BEING STORED IN THE ARRAYS REZ AND IMZ
C     STARTING WITH REZ(N)+IIMZ(N).  AN IMMEDIATE RE-ENTRY
C     IS POSSIBLE WITH IFAIL UNCHANGED AND WITH A NEW
C     STARTING POINT FOR THE SEARCH HELD IN REZ(1)+IIMZ(1).
C     REF - J.I.M.A., VOL.8., PP122-129 (1971).
CCCC
C
C
      SUBROUTINE C02AEF(A, N, REZ, IMZ, TOL, IFAIL)
      implicit real*8 (a-h,o-z)
C
C      IMPLICIT REAL*8(A-H,O-Z)
C
      INTEGER IFAIL, IND, N, I, K, II, I2, JTEMP
      REAL*8  IMZ,J,JX,NFUN
      DIMENSION A(N),B(100),C(100),REZ(N),IMZ(N)
      LOGICAL SAT,FLAG
      COMMON /AC02AE/ X, Y, R, RX, J, JX, SAT
      DATA ONE /1.0/, A1P5 /1.5/, ZERO /0.0/, P4Z1 /1.0E-5/
      DATA TWO /2.0/, P5 /0.5/, P2Z1 /1.0E-3/, P1 /0.1/
      DATA P3Z2 /2.0E-4/, FOUR /4.0/
      XXX = X02AAF(XXX)
C     THE ABOVE TEST WAS ADDED AT 4.5 TO PREVENT TOL BEING TOO
C     SMALL

      IF (TOL.LT.XXX) TOL = XXX
      FAC = ONE
      FLAG = IFAIL.EQ.2
      IF (FLAG) IFAIL = 1
      IND = 0
      TOL2 = TOL**A1P5
      IF (A(1).NE.ZERO .AND. N.GE.2 .AND. N.LE.100) GO TO 20
      IND = 0
      GO TO 720
   20 IF (A(N).NE.0.0) GO TO 40
      REZ(N-1) = ZERO
      IMZ(N-1) = ZERO
      N = N - 1
      GO TO 20
   40 SCALE = ZERO
C     FUNCTION/DFUNCTION
      DO 60 I=1,N
       IF (DABS(A(I)).GE.P4Z1) SCALE = SCALE + DLOG(DABS(A(I)))
C     FUNCTION/DFUNCTION
   60 CONTINUE
      K = IDINT(SCALE/(DBLE(N)*DLOG(TWO))+P5)
      SCALE = TWO**(-K)
      DO 80 I=1,N
       A(I) = A(I)*SCALE
       B(I) = A(I)
C     TEST FOR LOW ORDER POLYNOMIAL FOR EXPLICIT SOLUTION
   80 CONTINUE
      IF (N.GT.3) GO TO 100
      GO TO (720, 560, 580), N
  100 DO 160 I=2,N
       II = N - I + 2
       DO 120 K=2,II
       I2 = II - K + 1
       C(K-1) = B(II)*B(K) - B(1)*B(I2)
  120  CONTINUE
       IF (C(II-1).LT.-TOL) GO TO 200
       T = ONE
       IF (C(II-1).GE.ONE) T = ONE/C(II-1)
       JTEMP = II - 1
       DO 140 K=1,JTEMP
       B(K) = C(K)*T
  140  CONTINUE
  160 CONTINUE
      FAC = FAC*TWO
      SCALE = ONE
      I = N
  180 I = I - 1
      IF (I.LT.1) GO TO 100
      SCALE = SCALE*TWO
      A(I) = A(I)*SCALE
      B(I) = A(I)
      GO TO 180
  200 IF (.NOT.FLAG) GO TO 220
      X = REZ(1)
      Y = IMZ(1) + TOL
      FLAG = .FALSE.
      GO TO 240
  220 X = P2Z1
      Y = P1
  240 CALL C02AEZ(A, N, TOL)
      FUN = R*R + J*J
  260 G = RX*RX + JX*JX
      IF (G.GE.FUN*TOL2) GO TO 300
      IND = 0
      SCALE = ONE
      I = N
  280 I = I - 1
      IF (I.LT.1) GO TO 720
      SCALE = SCALE*FAC
      A(I) = A(I)/SCALE
      GO TO 280
  300 S1 = -(R*RX+J*JX)/G
      S2 = (R*JX-J*RX)/G
C     FUNCTION/DFUNCTION
      SIG = P3Z2
      S = DSQRT(S1*S1+S2*S2)
      IF (S.LE.ONE) GO TO 320
      S1 = S1/S
      S2 = S2/S
C     VALID DIRECTION OF SEARCH HAS BEEN DETERMINED, NOW
C     PROCEED TO DETERMINE SUITABLE STEP
      SIG = SIG/S
  320 X = X + S1
      Y = Y + S2
  340 CALL C02AEZ(A, N, TOL)
      IF (SAT) GO TO 380
      NFUN = R*R + J*J
      IF (FUN-NFUN.GE.SIG*FUN) GO TO 360
      S1 = P5*S1
      S2 = P5*S2
      S = P5*S
      SIG = P5*SIG
      X = X - S1
      Y = Y - S2
      GO TO 340
  360 FUN = NFUN
      GO TO 260
  380 FUN = ONE/TOL2
      K = 0
C     FUNCTION/DFUNCTION
      IMZ(N-1) = Y*FAC
C     CHECK POSSIBILITY OF REAL ROOT
      IF (DABS(Y).GT.P1) GO TO 420
      S1 = Y
      Y = ZERO
      CALL C02AEZ(A, N, TOL)
      Y = S1
C     REAL ROOT ACCEPTED AND BOTH BACKWARD AND FORWARD DEFLATIONS
C     ARE PERFORMED WITH LINEAR FACTOR
      IF (.NOT.SAT) GO TO 420
      REZ(N-1) = X*FAC
      IMZ(N-1) = ZERO
      N = N - 1
      B(1) = A(1)
      C(N) = -A(N+1)/X
      DO 400 I=2,N
       B(I) = A(I) + X*B(I-1)
       II = N - I + 1
       C(II) = (C(II+1)-A(II+1))/X
  400 CONTINUE
C     COMPLEX ROOT ACCEPTED AND BOTH BACKWARD AND FORWARD
C     DEFLATIONS ARE PERFORMED WITH QUADRATIC FACTOR
      GO TO 460
  420 REZ(N-1) = X*FAC
      REZ(N-2) = X*FAC
      IMZ(N-2) = -IMZ(N-1)
      N = N - 2
      R = TWO*X
      J = -(X*X+Y*Y)
      B(1) = A(1)
      B(2) = A(2) + R*B(1)
      C(N) = -A(N+2)/J
      C(N-1) = -(A(N+1)+R*C(N))/J
      IF (N.EQ.2) GO TO 460
      DO 440 I=3,N
       B(I) = A(I) + R*B(I-1) + J*B(I-2)
       II = N - I + 1
       C(II) = -(A(II+2)-C(II+2)+R*C(II+1))/J
C     MATCHING POINT FOR COMPOSITE DEFLATION
  440 CONTINUE
C     FUNCTION/DFUNCTION
  460 DO 480 I=1,N
       NFUN = DABS(B(I)) + DABS(C(I))
C     FUNCTION/DFUNCTION
       IF (NFUN.LE.TOL) GO TO 480
       NFUN = DABS(B(I)-C(I))/NFUN
       IF (NFUN.GE.FUN) GO TO 480
       FUN = NFUN
       K = I
  480 CONTINUE
      IF (K.EQ.1) GO TO 520
      JTEMP = K - 1
      DO 500 I=1,JTEMP
       A(I) = B(I)
  500 CONTINUE
  520 A(K) = P5*(B(K)+C(K))
      IF (K.EQ.N) GO TO 40
      JTEMP = K + 1
      DO 540 I=JTEMP,N
       A(I) = C(I)
  540 CONTINUE
      GO TO 40
  560 REZ(1) = -A(2)/A(1)*FAC
      IMZ(1) = ZERO
      GO TO 700
  580 R = A(2)*A(2) - FOUR*A(1)*A(3)
      IF (R.GT.ZERO) GO TO 600
      REZ(2) = -P5*A(2)/A(1)*FAC
C     FUNCTION/DFUNCTION
      REZ(1) = REZ(2)
      IMZ(2) = P5*DSQRT(-R)/A(1)*FAC
      IMZ(1) = -IMZ(2)
      GO TO 700
  600 IMZ(1) = ZERO
      IMZ(2) = ZERO
C     FUNCTION/DFUNCTION
      IF (A(2)) 620, 640, 660
  620 REZ(1) = P5*(-A(2)+DSQRT(R))/A(1)*FAC
      GO TO 680
  640 REZ(1) = -P5*A(2)/A(1)*FAC
C     FUNCTION/DFUNCTION
      GO TO 680
  660 REZ(1) = P5*(-A(2)-DSQRT(R))/A(1)*FAC
  680 REZ(2) = A(3)/(REZ(1)*A(1))*FAC*FAC
  700 N = 1
  720 IFAIL = IND
      RETURN
      END
C
C     EVALUATES R,RX,J,JX AT THE POINT X+IY AND APPLIES THE ADAMS
C     TEST.
C     THE BOOLEAN VARIABLE SAT IS GIVEN THE VALUE TRUE IF THE TEST
C     IS
C     SATISFIED.
CCCC
C
C
      SUBROUTINE C02AEZ(A, N, TOL)
      implicit real*8 (a-h,o-z)
C
C      IMPLICIT REAL*8 (A-H,O-Z)
C
      INTEGER N, K
      REAL*8  J,JX
      DIMENSION A(N)
      LOGICAL SAT
C
C     ETEXT/DTEXT
      COMMON /AC02AE/ X, Y, R, RX, J, JX, SAT
      DATA TWO/2.0/,ZERO/0.0/,P8/0.8/,TEN /10.0/,A8/8.0/
C

      P = -TWO*X
C     FUNCTION/DFUNCTION
      Q = X*X + Y*Y
      T = SQRT(Q)
      A2 = ZERO
      B2 = ZERO
      B1 = A(1)
C     FUNCTION/DFUNCTION
      A1 = A(1)
      C = ABS(A1)*P8
      N = N - 2
      DO 20 K=2,N
       A3 = A2
       A2 = A1
C     FUNCTION/DFUNCTION
       A1 = A(K) - P*A2 - Q*A3
       C = T*C + ABS(A1)
       B3 = B2
       B2 = B1
       B1 = A1 - P*B2 - Q*B3
   20 CONTINUE
      N = N + 2
      A3 = A2
      A2 = A1
      A1 = A(N-1) - P*A2 - Q*A3
      R = A(N) + X*A1 - Q*A2
      J = A1*Y
      RX = A1 - TWO*B2*Y*Y
C     FUNCTION/DFUNCTION
      JX = TWO*Y*(B1-X*B2)
C     FUNCTION/DFUNCTION
      C = T*(T*C+ABS(A1)) + ABS(R)
      SAT = (SQRT(R*R+J*J)).LT.((TEN*C-A8*(ABS(R)+ABS(A1)*T)+TWO* ABS(X*
     *A1))*TOL)
      RETURN
      END

      SUBROUTINE COSCAL(LUN)
      implicit real*8 (a-h,o-z)
C
      include 'parameter.inc'
C
      COMMON /STATEC/DUM1(9*NDP),TT(NDP),DUM2(NDP),RO(NDP),NTAU,ITER
      COMMON /CISPH/ISPH
      DIMENSION TP(NDP)
C
C READ OLD MODEL

      CALL OLDSTA
C
C READ SCALE MODEL
      LUN1=LUN+1
      READ(LUN1) (DUMS,K=1,360),(TP(K),K=1,NTAU)
C
C PRINT
      WRITE(7,50) LUN,LUN1
50    FORMAT('0OLD MODEL FROM LUN',I3,' COMBINED WITH TEMPERATURE '
     &,'FROM LUN',I3,' FOR TAU < 1.0')
C
C ASSEMBLE
      K1=24
      DO 100 K=1,K1
100   TT(K)=TP(K)
      K2=K1+1
      TTK2=TT(K2)
      DO 101 K=K2,NTAU
101   TT(K)=TT(K)+TP(K2)-TTK2
C
C INTEGRATE PRESSURE EQUATION
        if (isph.eq.1) then 
          CALL TRYCK_sph
        else 
          CALL TRYCK
        end if
      ITER=0
      RETURN
      END
C
      SUBROUTINE DETABS(J,JP,NTP,IOUTR,nlayer)
      implicit real*8 (a-h,o-z)
C
C        THIS ROUTINE GIVES THE DETAILS OF THE ABSORPTION MECHANISMS.
C        CHANGES IN THE ABSORPTION-COEFFICIENT PROGRAM ARE EXPECTED TO
C        BE CONFINED TO THE TABLES AND TO THIS ROUTINE.
C        DETABS HAS TWO PURPOSES
C        1. JP=0   DETERMINATION OF WAVELENGTH-INDEPENDENT FACTORS (DEP. ON
C                  T, PE AND THE COMPONENT) STORED IN FAKT.
C        2. JP= THE ACTUAL WAVELENGTH NUMBER.
C                  MULTIPLICATION OF AB, COMPUTED IN SUBROUTINE ABSKO,
C                  BY WAVELENGTH-DEPENDENT FACTORS. SUMMATION OF THE TOTAL
C                  ABSORPTION AND SCATTERING COEFFICIENTS ( SUMABS AND
C                  SUMSCA ).
C
C        N O T E .  BEFORE A CALL ON DETABS FOR PURPOSE 1, SUBROUTINE
C        JON MUST HAVE BEEN CALLED.
C
C        IF J IS LESS THAN OR EQUAL TO ZERO, THE WEIGHT FOR A ROSSELAND MEAN
C        WILL BE COMPUTED AND STORED IN VIKTR (THE WEIGHT BEING 1/VIKTR).
C        NTP IS THE ARRAY INDEX OF THE T-PE POINT.
C        IF IOUTR IS GREATER THAN ZERO AT A CALL WITH JP GREATER THAN ZERO
C        (PART TWO OF THE ROUTINE), DETAILS OF THE ABSORPTION COEFFICIENTS
C        ARE PRINTED. IF IOUTR IS GREATER THAN ONE, A TABLE HEADING IS ALSO
C        PRINTED.
C
C
C        CONTENTS OF COMMON/CI5/, COMMUNICATING PHYSICAL INFORMATION FROM
C        SUBROUTINE JON.
C             ABUND  ABUNDANCES
C             ANJON  FRACTIONS OF IONIZATION
C             H      QUANTUM NUMBER OF THE HIGHEST EXISTING HYDROGENIC LEVEL
C             PART   PARTITION FUNCTIONS
C             DXI    DECREASE OF IONIZATION ENERGY OF HYDROGEN IN ELECTRON-VOLTS
C             F1     N(HI)/N(H)
C             F2     N(HII)/N(H)
C             F3     N(H-)/N(H)
C             F4     N(H2+)/N(H)
C             F5     N(H2)/N(H)
C             XKHM   'DISSOCIATION CONSTANT' OF H-
C             XMH    MASS OF THE HYDROGEN ATOM IN GRAMS
C             XMY    GRAMS OF STELLAR MATTER/GRAMS OF HYDROGEN
C
C        DIMENSIONS NECESSARY
C        ABUND(NEL),ANJON(NEL,MAX(NJ)),ELS(NT),H(5),HREST(NT),PART(NEL,MAX(NJ)),
C        PROV(NKOMP)
C        THE DIMENSIONS ARE LOWER LIMITS. DIMENSIONS IN COMMON /CA5/ ARE
C        COMMENTED ON IN SUBROUTINE ABSKO.
C        NEL IS THE NUMBER OF CHEMICAL ELEMENTS INITIATED IN SUBROUTINE INJON
C        NJ(I) IS THE NUMBER OF STAGES OF IONIZATION, INCLUDING THE NEUTRAL
C             STAGE, FOR ELEMENT I
C        NKOMP IS THE NUMBER OF COMPONENTS, NOT INCLUDING THOSE ADDED BY
C             ANALYTICAL EXPRESSIONS AFTER STATEMENT NO. 13.
C        NT   IS THE NUMBER OF TEMPERATURES-ELECTRON PRESSURES GIVEN AT THE
C             CALL OF SUBROUTINE ABSKO.
C
C
      include 'parameter.inc'
C
      DIMENSION ELS(NDP),HREST(NDP)
      DIMENSION FAKRAY(NDP)
      DIMENSION PHTVA(NDP),PHEL(NDP),H2RAY(NDP)
      COMMON /CLIN/lin_cia
      COMMON/CI5/abmarcs(18,ndp),ANJON(18,5),H(5),PART(18,5),
     *DXI,F1,F2,F3,F4,F5,XKHM,XMH,XMY(ndp)
C ICA2DUM_FIX (2026-11-26): commit 087cd1d grew KOMPLA to 6000 in every
C other COMMON/CA2/ declaration but left this dummy-aliased one at its
C old size, so DETABS reads NKOMP as a KOMPLA element (effectively 0)
C and skips its own component-name setup. Verified in a variant
C (marcs_ica2fix.f): reconverges solar in 2 iterations instead of ~31.
      COMMON/CA2/RCA2DUM(40000),ICA2DUM(6002),NKOMP
      COMMON/CA5/AB(30),FAKT(30),PE(NDP),T(NDP),
     *           XLA(MAXWLSET),XLA3(MAXWLSET),RO,
     *SUMABS,SUMSCA,VIKTR,ISET,NLB
      COMMON/UTPUT/IREAD,IWRIT
      COMMON /CARC4/ PROV(30),NPROVA,NPROVS,NPROV
      CHARACTER*8 SOURCE,ABNAME
      COMMON /CHAR/ ABNAME(30),SOURCE(30)
      COMMON /CMOLRAT/ FOLD(NDP,8),MOLOLD,KL
      COMMON /NATURE/BOLTZK,CLIGHT,ECHARG,HPLNCK,PI,PI4C,RYDBRG,
     *STEFAN
      common /ggchembool/ iggcall
      common /ggchemdetabs / f1_dt(ndp), f5_dt(ndp),
     >                       rC(ndp), rMg(ndp), rAl(ndp),
     >                       rSi(ndp), rHe(ndp), ro_dt(ndp)
      character atnames*2, molnames*8, molnames2*4
      common /ggchempp/ppallat(ndp,22),ppallmol(ndp,543)
     >                ,rhonallat(ndp,22),rhonallmol(ndp,543)
     >                ,gg_partpp(ndp,400)
     >                ,ppat(22),ppmol(543)
     >                ,idmarcspres(32),idggchempres(32)
     >                ,idmarcspart(75),idggchempart(75)
     >                ,atnames(22),molnames(543),molnames2(75)
      character(len=4) cia_spec1(maxcia), cia_spec2(maxcia)
      common /ciaspecs/ cia_spec1, cia_spec2
      integer cia_index1(maxcia), cia_index2(maxcia), ncia
      common /ciapairs/ cia_index1, cia_index2, ncia
      integer n2ray_index, o2ray_index
      common /rayn2o2idx/ n2ray_index, o2ray_index
      LOGICAL FIRST, CIA_MATCHED, RAYN2O2_MATCHED
      CHARACTER*8 NHMIN,NH2PR,NHEPR,NELS,NHRAY,NH2RAY
      DATA FIRST/.TRUE./
      DATA CIA_MATCHED/.FALSE./
      DATA RAYN2O2_MATCHED/.FALSE./
      DATA NH2PR/'H2PR'/,NHEPR/'HEPR'/,NELS/'ELSC'/,NHRAY/'H-SC'/
     & ,NH2RAY/'H2SC'/,NHMIN/'H-'/

C
C        SAVE ABSORPTION COMPONENT NAMES THE FIRST TIME DETABS IS CALLED


      if (first) then
            do komp=19, nkomp
                  abname(1) = nhmin 
                  abname(komp-16) = abname(komp)
            end do
            nprova=nkomp-16+2
            abname(nprova-1)=nh2pr
            abname(nprova)=nhepr
            nprovs=3
            nprov=nprova+nprovs
            abname(nprov-2)=nels
            abname(nprov-1)=nhray
            abname(nprov)=nh2ray
            ncall=0
            first = .false.

      end if
      ncall=ncall+1
      teta = 5040./t(ntp)
      
      if (jp==0) then
      !iggcall =0
      if (iggcall == 0 ) then
      
C     1. COMPUTATION OF WAVELENGTH-INDEPENDENT QUANTITIES
      hn=1./(xmh*xmy(ntp))
      hnh=f1*hn
      
C        H-
      FAKT(1)=PE(NTP)*HNH*1.E-17/XKHM !bound free H-
      FAKT(18)=PE(NTP)*HNH*2.E-26/PART(1,1) !free-free H-
      
C        HI
      TETA31=31.30364*TETA
      XFAKH=2.0898E-26/PART(1,1)*HNH
      NNIV=15
      XNIV=15.
      IF(H(1).LT.XNIV)NNIV=INT(H(1))
      DO M=1,NNIV
      XM2=M*M
      XM3=XM2*DFLOAT(M)
      FAKT(M+1)=XFAKH*EXP(-TETA31*(1.-1./XM2))/XM3
      end do
      FAKT(NNIV+1)=FAKT(NNIV+1)*MIN(H(1)-NNIV,1.0D+0)
      IF(NNIV.LT.15) then
      N1=NNIV+1
      DO M=N1,15
       FAKT(M+1)=0.
      end do
C
C        FREE-FREE HI ABSORPTION
      end if
      UMC=2.3026*DXI*TETA
      EXPJ=XFAKH*EXP(-TETA31+UMC)/(2.*TETA31)
      ADDF=EXP(TETA31/((DFLOAT(NNIV)+0.5)**2)-UMC)-1.
      IF(H(1).LT.XNIV+0.5)ADDF=0.
      FAKT(17)=EXPJ
      HREST(NTP)=EXPJ*ADDF
            
C        H+H
      FAKT(19)=(HNH*1.E-25)*(HNH*1.E-25)*RO
           
                  
            
C        H2+
      FAKT(20)=(HNH*1.E-20)**2*RO*ANJON(1,2)/ANJON(1,1)
      
            
C        H2-
      FAKT(21)=PE(NTP)*F5*HN
            
C        C I
      FAKT(22)=ANJON(3,1)*abmarcs(3,ntp)*HN*9./PART(3,1)
      
                  
                  
C        MG I
      FAKT(23)=ANJON(8,1)*abmarcs(8,ntp)*HN/PART(8,1)
      
            
C        AL I
      FAKT(24)=ANJON(9,1)*abmarcs(9,ntp)*HN*6./PART(9,1)
      
            
C        SI I
      FAKT(25)=ANJON(10,1)*abmarcs(10,ntp)*HN*9./PART(10,1)
      
            
C        HE I
      FAKT(26)=ANJON(2,1)*abmarcs(2,ntp)*HN/PART(2,1)
       
C        HE-
      FAKT(27)=PE(NTP)*ANJON(2,1)*abmarcs(2,ntp)*HN
      
                  
                  
C        ELECTRON SCATTERING
      ELS(NTP)=4.8206E-9*PE(NTP)/(T(NTP)*RO)
            
      
C        RAYLEIGH SCATTERING
      FAKRAY(NTP)=HNH*2./PART(1,1)
      H2RAY(NTP)=F5*HN
                  
            
      RETURN
      else
      
C     1. COMPUTATION OF WAVELENGTH-INDEPENDENT QUANTITIES
        hn=1./(xmh*xmy(ntp))
        hnh=f1_dt(nlayer)*hn
C        H-
      FAKT(1)=PE(NTP)*HNH*1.E-17/XKHM !bound free H-
      FAKT(18)=PE(NTP)*HNH*2.E-26/PART(1,1) !free-free H-
      
      
C        HI
      TETA31=31.30364*TETA
      XFAKH=2.0898E-26/PART(1,1)*HNH
      NNIV=15
      XNIV=15.
      IF(H(1).LT.XNIV)NNIV=INT(H(1))
      DO M=1,NNIV
      XM2=M*M
      XM3=XM2*DFLOAT(M)
       FAKT(M+1)=XFAKH*EXP(-TETA31*(1.-1./XM2))/XM3
      end do
      FAKT(NNIV+1)=FAKT(NNIV+1)*MIN(H(1)-NNIV,1.0D+0)
      IF(NNIV.LT.15) then
      N1=NNIV+1
      DO M=N1,15
       FAKT(M+1)=0.
      end do
      end if
C
C        FREE-FREE HI ABSORPTION
      UMC=2.3026*DXI*TETA
      EXPJ=XFAKH*EXP(-TETA31+UMC)/(2.*TETA31)
      ADDF=EXP(TETA31/((DFLOAT(NNIV)+0.5)**2)-UMC)-1.
      IF(H(1).LT.XNIV+0.5)ADDF=0.
      FAKT(17)=EXPJ
      HREST(NTP)=EXPJ*ADDF

C        H+H
      
      FAKT(19)=(HNH*1.E-25)*(HNH*1.E-25)*ro_dt(nlayer)


C        H2+
      FAKT(20)=(HNH*1.E-20)**2*ro_dt(nlayer)*ANJON(1,2)/ANJON(1,1)
      
C        H2-
       FAKT(21)=PE(NTP)*f5_dt(nlayer)*HN

C        C I
      FAKT(22)=rC(nlayer)*abmarcs(3,ntp)*HN

C        MG I
      FAKT(23)=rMg(nlayer)*abmarcs(8,ntp)*HN
    
      
C        AL I
      FAKT(24)=rAl(nlayer)*abmarcs(9,ntp)*HN


C        HE I

      FAKT(26)=rHe(nlayer)*abmarcs(2,ntp)*HN

     
C        HE-

      FAKT(27)=PE(NTP)*abmarcs(2,ntp)*HN


           
C        ELECTRON SCATTERING
      ELS(NTP)=4.8206E-9*PE(NTP)/(T(NTP)*ro_dt(nlayer))

C        RAYLEIGH SCATTERING
      FAKRAY(NTP)=HNH*2./PART(1,1)
      h2ray(ntp) = f5_dt(nlayer)*hn

C        CIA (COLLISION-INDUCED ABSORPTION), REPURPOSING LIN_CIA.
C        One-time match of each active pair's species names (read from
C        cia_pairs_earth.dat by INITAB) against GGchem's molnames list.
C        Done here (ggchem branch only) because molnames/ppallmol are
C        only meaningfully populated when GGchem is running; this mirrors
C        how the rest of DETABS's ggchem branch already depends on
C        GGchem-derived quantities not available in the classical branch.
C        GENERIC BY NAME: any species pair listed in the active-pair file
C        gets matched here, not just N2/O2/CO2 (widened 2026-08-10 to
C        cover all HITRAN-converted pairs, e.g. HE/CH4/H2/H2O/H).
C        FALLS BACK TO ppallat/atnames (GGchem's 22-element free-atom
C        table, same /ggchempp/ common) for species with no molecule of
C        their own in molnames (543-entry, molecule/ion table) -- e.g.
C        He, whose only compound in this network is the ion HE+, and
C        bare atomic H, needed for pairs like H2-H/He-H. Sign encodes
C        which table to read at JP>0: positive index -> molnames/
C        ppallmol, negative (-index) -> atnames/ppallat.
      if (lin_cia.eq.1 .and. .not.cia_matched) then
        do icia=1,ncia
          cia_index1(icia) = 0
          cia_index2(icia) = 0
          do imol=1,543
            if (trim(molnames(imol)).eq.trim(cia_spec1(icia)))
     &        cia_index1(icia)=imol
            if (trim(molnames(imol)).eq.trim(cia_spec2(icia)))
     &        cia_index2(icia)=imol
          end do
          if (cia_index1(icia).eq.0) then
            do iat=1,22
              if (trim(atnames(iat)).eq.trim(cia_spec1(icia)))
     &          cia_index1(icia)=-iat
            end do
          endif
          if (cia_index2(icia).eq.0) then
            do iat=1,22
              if (trim(atnames(iat)).eq.trim(cia_spec2(icia)))
     &          cia_index2(icia)=-iat
            end do
          endif
          if (cia_index1(icia).eq.0 .or. cia_index2(icia).eq.0) then
            write(*,*) 'CIA pair',icia,' species not recognized: ',
     &        cia_spec1(icia),cia_spec2(icia)
            STOP 'cia_pairs_earth.dat has an unrecognized species'
          endif
        end do
        cia_matched = .true.
      endif

C        N2/O2 RAYLEIGH SCATTERING (2026-08-12), same one-time
C        name-match idiom as the CIA block above, but independent of
C        LIN_CIA/ncia -- N2/O2 Rayleigh should work even if CIA is off.
      if (.not.rayn2o2_matched) then
        n2ray_index = 0
        o2ray_index = 0
        do imol=1,543
          if (trim(molnames(imol)).eq.'N2') n2ray_index=imol
          if (trim(molnames(imol)).eq.'O2') o2ray_index=imol
        end do
        rayn2o2_matched = .true.
      endif

      RETURN
      end if
C        N O T E . APART FROM VECTORS HREST AND ELS, NONE OF THE
C        TEMPERATURE- OR PRESSURE-DEPENDENT VARIABLES DEFINED ABOVE CAN
C        GENERALLY BE USED AT THE NEXT VISIT BELOW.
C        ANY SET OF FACTORS WHICH IS WANTED SHOULD BE STORED IN AN ARRAY WITH
C        DIMENSION = NT, LIKE HREST AND ELS, OR IN FAKT, WHERE THE DATA FOR
C        FURTHER USE ARE STORED IN SUBR. ABSKO.
C
C        2. WAVELENGTH-DEPENDENT FACTORS. SUMMATION.
C        CORRECTION FOR STIMULATED EMISSION
      else 
      EXPA=EXP(-28556.*TETA/XLA(JP))

   11 STIM=1.-EXPA
C
C        ABSORPTION
      SUMABS=0.
C        H I
      DO12 KOMP=2,17
      SUMABS=SUMABS+AB(KOMP)

   12 CONTINUE
     
      
      SUMABS=(SUMABS+HREST(NTP))*XLA3(JP)

      PROV(2)=SUMABS
C        H-
      HMIN=AB(1)+AB(18)/STIM
      SUMABS=SUMABS+HMIN
      PROV(1)=HMIN
C        H+H, H2+, HE I, C I, MG I, AL I, SI I
C        Classical Saha-equation atomic ionization (JON) has no concept
C        of molecule/condensate formation, so it treats a share of the
C        FULL elemental abundance of C, Mg, Al, Si, He as free neutral
C        atomic gas available for photoionization -- correct for cool
C        (GGchem-molecular-equilibrium-dominated) atmospheres, where
C        most of that inventory is actually locked in molecules/
C        condensates (e.g. SiO/SiO2/silicates for Si), not free atoms.
C        rC/rMg/rAl/rSi/rHe (common /ggchemdetabs/) are GGchem's actual
C        atomic-fraction-of-total ratios for each element, already
C        computed elsewhere but never applied here until now -- 2026-08-05.
      DO13 KOMP=19,NKOMP
      IF (ABNAME(KOMP).EQ.'C I') THEN
        AB(KOMP)=AB(KOMP)*rC(nlayer)
      ELSE IF (ABNAME(KOMP).EQ.'MG I') THEN
        AB(KOMP)=AB(KOMP)*rMg(nlayer)
      ELSE IF (ABNAME(KOMP).EQ.'AL I') THEN
        AB(KOMP)=AB(KOMP)*rAl(nlayer)
      ELSE IF (ABNAME(KOMP).EQ.'SI I') THEN
        AB(KOMP)=AB(KOMP)*rSi(nlayer)
      ELSE IF (ABNAME(KOMP).EQ.'HE I'.OR.ABNAME(KOMP).EQ.'HE-') THEN
        AB(KOMP)=AB(KOMP)*rHe(nlayer)
      END IF
      SUMABS=SUMABS+AB(KOMP)
      PROV(KOMP-16)=AB(KOMP)
   13 CONTINUE

      SUMABS=SUMABS*STIM

C        CIA (COLLISION-INDUCED ABSORPTION), REPURPOSING LIN_CIA.
C        HITRAN's k(nu)=k^(A-B)(nu)*rho_A*rho_B gives a linear absorption
C        coefficient in cm^-1 (k in cm^5/molecule^2, rho in molecule/cm^3);
C        dividing by mass density RO gives cm^2/g, matching SUMABS's
C        documented convention (see ABSKO's header comment). ppallmol is
C        GGchem's partial pressure in dyn/cm^2 (cgs; confirmed from the
C        "cond_pp_init is a partial pressure (dyn/cm^2)" comment on its
C        virga use elsewhere in this file), so ppallmol/(BOLTZK*T) is a
C        number density in molecules/cm^3 directly -- cross-checked
C        against the Pcon=0.1*Na/(R*T)*1E-6 conversion the KROME coupling
C        code uses for the same ppallmol->number-density step: identical
C        once BOLTZK's cgs (erg/K) units are carried through algebraically.
C        XLA(JP) is wavelength in Angstroms (confirmed via the -28556.*
C        TETA/XLA(JP) stimulated-emission exponent just above, and via
C        the existing RAYH/RAYH2 Rayleigh formulas' coefficients), so it
C        must be converted to HITRAN's wavenumber (cm^-1) convention
C        before the table lookup.
C        Gated on CIA_MATCHED, not just LIN_CIA==1: the very first
C        DETABS(J=0,JP>0) Rosseland-weight call in a run can happen
C        before the one-time GGchem species-match (JP=0 branch above)
C        has ever executed, and/or before ppallmol/ro_dt hold real data
C        for this nlayer -- confirmed via a diagnostic run 2026-08-08,
C        which caught cia_index1/2==0 (unset, would otherwise index
C        ppallmol out of bounds) and ro_dt(nlayer)==0 (0/0 -> NaN) at
C        nlayer=1 on the very first such call. Also require
C        ro_dt(nlayer)>0 defensively for any later layer that is
C        transiently zero/unconverged.
      IF (LIN_CIA.EQ.1 .AND. CIA_MATCHED .AND.
     &    ro_dt(nlayer).GT.0.0) THEN
        CIA_WN = 1.0D8/XLA(JP)
        DO 1601 ICIA=1,NCIA
          CALL cia_wrapper_interp(ICIA, T(NTP), CIA_WN, CIA_COEFF)
          IF (cia_index1(icia).GT.0) THEN
            CIA_N1 = ppallmol(nlayer,cia_index1(icia))/(BOLTZK*T(NTP))
          ELSE
            CIA_N1 = ppallat(nlayer,-cia_index1(icia))/(BOLTZK*T(NTP))
          ENDIF
          IF (cia_index2(icia).GT.0) THEN
            CIA_N2 = ppallmol(nlayer,cia_index2(icia))/(BOLTZK*T(NTP))
          ELSE
            CIA_N2 = ppallat(nlayer,-cia_index2(icia))/(BOLTZK*T(NTP))
          ENDIF
          CIA_TERM = CIA_COEFF*CIA_N1*CIA_N2/ro_dt(nlayer)
          SUMABS = SUMABS + CIA_TERM
 1601   CONTINUE
      ENDIF

C        SCATTERING
      XRAY=MAX(XLA(JP),1026.0D+0)
      XRAY2=1./(XRAY*XRAY)
      RAYH=XRAY2*XRAY2*(5.799E-13+XRAY2*(1.422E-6+XRAY2*2.784))*
     *FAKRAY(NTP)
      RAYH2=XRAY2*XRAY2*(8.14E-13+XRAY2*(1.28E-6+XRAY2*1.61))*H2RAY(NTP)

C        N2/O2 RAYLEIGH SCATTERING (2026-08-12). Same 3-term
C        A0/lam^4+A1/lam^6+A2/lam^8 form as RAYH/RAYH2 above, coefficients
C        fit (weighted for uniform relative accuracy, not raw least
C        squares -- the cross section spans ~5 decades over the fit
C        range) to n-based cross sections computed from the Bates (1984)
C        refractive-index + King-correction-factor formulas tabulated in
C        He et al. 2021 (Atmos. Chem. Phys. 21, 14927), Table 1 --
C        verified against that paper's own measured cross sections
C        (Table 2, e.g. sigma_O2(532nm)=4.642e-27 cm^2, matched to 4
C        sig. figs.) and against the standard ~4.4e-27 cm^2 air-Rayleigh
C        benchmark at 550nm (air-weighted N2+O2 gives 4.51e-27, ~2.5%).
C        O2's dispersion formula has a real pole near 1563.6 Angstrom
C        (4.09e9-nu^2 denominator term) that no 3-term polynomial can
C        follow, so O2 uses a higher wavelength floor (2200A) than N2/H/H2
C        (1026A) -- fit residuals stay under ~12% at that floor and under
C        2% from 5500A on; N2 (no nearby resonance) uses the same 1026A
C        floor as H/H2 and stays under ~1% from 5500A on.
C        Density convention matches H2RAY (particles per gram of stellar
C        matter, i.e. n_i/RO), NOT the raw n1*n2 convention CIA uses --
C        traced from HN=1/(XMH*XMY(NTP)) above, confirmed against
C        H2RAY(NTP)=F5*HN. n2ray_index/o2ray_index matched once (JP=0
C        branch above) against GGchem's molnames; index=0 (not found,
C        e.g. non-Earth targets) safely skips the term.
      RAYN2=0.
      RAYO2=0.
      IF (n2ray_index.GT.0) THEN
        XRAYN2=MAX(XLA(JP),1026.0D+0)
        XRAYN2_2=1./(XRAYN2*XRAYN2)
        PN2_NTP=ppallmol(nlayer,n2ray_index)/(BOLTZK*T(NTP))/
     &          ro_dt(nlayer)
        RAYN2=XRAYN2_2*XRAYN2_2*(3.980191E-12+XRAYN2_2*
     &        (9.005432E-06+XRAYN2_2*4.120791E-12))*PN2_NTP
      ENDIF
      IF (o2ray_index.GT.0) THEN
        XRAYO2=MAX(XLA(JP),2200.0D+0)
        XRAYO2_2=1./(XRAYO2*XRAYO2)
        PO2_NTP=ppallmol(nlayer,o2ray_index)/(BOLTZK*T(NTP))/
     &          ro_dt(nlayer)
        RAYO2=XRAYO2_2*XRAYO2_2*(3.512327E-12+XRAYO2_2*
     &        (7.866966E-06+XRAYO2_2*1.073760E-12))*PO2_NTP
      ENDIF

      SUMSCA=ELS(NTP)+RAYH+RAYH2+RAYN2+RAYO2

      

      PROV(NPROV-2)=ELS(NTP)
      PROV(NPROV-1)=RAYH
      PROV(NPROV)=RAYH2
C
      IF(J.GT.0)GO TO 15
C
C        WEIGHT FOR A ROSSELAND MEAN
   14 VIKTR=EXPA/(STIM*STIM*(XLA3(JP)*1E-3)**2)
   15 CONTINUE
C
      IF(IOUTR-1)23,21,20
C
C        **** PRINT-OUT ****
   20 WRITE(IWRIT,200)XLA(JP),(ABNAME(KP),KP=1,NPROV)
  200 FORMAT(' WAVEL.=',F7.0,'    ABS       SCAT  ',6A6,/10A6)
   21 DO22 KP=1,NPROVA
   22 PROV(KP)=PROV(KP)/SUMABS*STIM
      DO24 KP=1,NPROVS
   24 PROV(NPROVA+KP)=PROV(NPROVA+KP)/SUMSCA
      if(lin_cia.ne.1) 
     *   WRITE(IWRIT,*)
     * ' (Linskys H2-H2 and H2-He CIA are not included in SUMABS)'
      WRITE(IWRIT,201)T(NTP),SUMABS,SUMSCA,(PROV(KP),KP=1,NPROV)
  201 FORMAT(' T=',F7.1,1X,1p2E10.3,0p6F7.4,//10F7.4)
   23 CONTINUE
      RETURN
      end if
      END
C
C
      FUNCTION FOUR(Y,X,K,N)
      implicit real*8 (a-h,o-z)
C
      include 'parameter.inc'
C
      DIMENSION X(NDP),Y(NDP)
C
C FOURPOINT LAGRANGE INTERPOLATION TO FIND Y(K-.5). Y AND X OF LENGTH N.
C
C START ADRESS AND NONCENTERING
      IF(K.EQ.2) GOTO 3
      KK=MIN0(MAX0(K-3,0),N-4)
      II=0
      IF(K.LE.2) II=-1
      IF(K.EQ.N) II=1
      XX=.5*( X(KK+II+2)+X(KK+II+3))
C
C I LOOP
      FOUR=0.
      DO 1 I=1,4
      PROD=Y(KK+I)
C
C J LOOP
      DO 2 J=1,4
      IF(J.EQ.I) GO TO 2
      PROD=PROD*(XX-X(KK+J))/(X(KK+I)-X(KK+J))
2     CONTINUE
C
1     FOUR=FOUR+PROD
      RETURN
C
C LINEAR INTERPOLATION AT K=2. 780605.
3     FOUR=.5*(Y(1)+Y(2))
      RETURN
      END
C
      SUBROUTINE GAUSI(K,A,B,AI,XMYI)
      implicit real*8 (a-h,o-z)
C
C        RUTINEN GER VIKTER OCH INTEGRATIONSPUNKTER FOER GAUSSINTEGRATIO
C        MELLAN A OCH B - B AER OEVRE GRAENS , A NEDRE. KAELLA FOER DATA
C        LOWAN, DAVIDS, LEVENSON,  BULL AMER MATH SOC  48 SID 739  (1942
C        AI=VIKTER, XMYI=INTEGRATIONSPUNKTER.
C        INTEGRATIONSORDNING K.  K VAELJES MELLAN 2 OCH 10.
C
      DIMENSION AI(K),XMYI(K),AP(29),XMYP(29),INDOV(9)
      DOUBLE PRECISION AP,XMYP
C               10 DATAKORT FOER AP, 9 FOER XMYP OCH 1 FOER INDOV
      DATA AP/1.0,0.55555555555555,.88888888888888,.347854845137
     *,0.65214515486254,0.23692688505618,0.47862867049936,
     * 0.56888888888888,0.17132449237917,0.36076157304813,
     * 0.46791393457269,0.12948496616887,0.27970539148927,
     * 0.38183005050511,0.41795918367346,0.10122853629037,
     * 0.22238103445337,0.31370664587788,0.36268378337836,
     * 0.08127438836157,0.18064816069485,0.26061069640293,
     * 0.31234707704000,0.33023935500126,0.06667134430868,
     * 0.14945134915058,0.21908636251598,0.26926671930999,
     * 0.29552422471475/
      DATA XMYP/
     *0.57735026918962,.77459666924148,.0,0.86113631159405,
     *0.33998104358485,.90617984593866,.53846931010568,.0,
     *0.93246951420315,.66120938646626,.23861918608319,
     *0.94910791234275,.74153118559939,.40584515137739,.0,
     *0.96028985649753,.79666647741362,.52553240991632,
     *0.18343464249565,.96816023950762,.83603110732663,
     *0.61337143270059,.32425342340380,.0,0.97390652851717,
     *0.86506336668898,.67940956829902,.43339539412924,
     *0.14887433898163/
      DATA INDOV/1,3,5,8,11,15,19,24,29/
      IF(K.EQ.1)GO TO 7
      KUD=0
      FLK=DFLOAT(K)/2.
      K2=K/2
      FK=DFLOAT(K2)
      IF(ABS(FLK-FK)-1.E-7)2,1,1
    1 K2=K2+1
      KUD=1
    2 IOEV=INDOV(K-1)
      INED=IOEV-K2
      DO3 I=1,K2
      IP=INED+I
      XMYI(I)=-XMYP(IP)*(B-A)*0.5+(B+A)*0.5
    3 AI(I)=(B-A)*0.5*AP(IP)
      K2=K2+1
      DO4 I=K2,K
      IP=IOEV+K2-I
      IF(KUD)6,6,5
    5 IP=IP-1
    6 CONTINUE
      XMYI(I)= XMYP(IP)*(B-A)*0.5+(B+A)*0.5
    4 AI(I)=(B-A)*0.5*AP(IP)
      RETURN
    7 XMYI(1)=(B+A)*0.5
      AI(1)=B-A
      RETURN
      END
C


      SUBROUTINE INABS(IOUTS)
      implicit real*8 (a-h,o-z)
      include 'parameter.inc'
C
C        THIS ROUTINE  READS ABSORPTION COEFFICIENT TABLES AND INTER/EXTRA-
C        POLATES THEM TO OUR WAVELENGTHS GIVEN IN XL. THE INTERPOLATION IS
C        PERFORMED SEPARATELY FOR EACH WAVELENGTH SET.
C
C        NKOMP IS THE NUMBER OF COMPONENTS IN THE FULL TABLE.
C        NEXTL SHOULD BE GREATER THAN ZERO IF A PRINT-OUT IS WANTED ON EXTRA-
C              POLATION IN WAVELENGTH,
C        NUTZL IF PRINT-OUT IS WANTED WHEN WE PUT THE COEFFICIENT =0 OUTSIDE THE
C              WAVELENGTH REGION OF THE TABLES.
C        NEXTT AND NUTZL ARE THE CORRESPONDING QUANTITIES ON INTERPOLATION IN
C              T, MADE IN SUBROUTINE TABS.
C        NULL  SHOULD BE GREATER THAN ZERO IF A PRINT-OUT IS WANTED (FROM SUB-
C              ROUTINE ABSKO) WHEN A COEFFICIENT IS FOUND TO BE LESS THAN ZERO
C              ON INTERPOLATION IN T AND THEREFORE PUT EQUAL TO ZERO.
C
C        FOR EACH COMPONENT THE FOLLOWING PARAMETERS MUST BE SPECIFIED
C        ABNAME IS THE NAME OF, OR A SYMBOL FOR, THE ABSORPTION MECHANISM.
C        SOURCE INDICATES THE SOURCE OR REFERENCE OF THE DATA
C
C        1. PARAMETERS FOR THE WAVELENGTH INTERPOLATION.
C          ILOGL SHOULD BE GREATER THAN ZERO IF INTERPOLATION IN WAVELENGTH IS
C                TO BE PERFORMED ON THE LOGARITHMIC ABSORPTION COEFFICIENTS
C                (WITH SUBSEQUENT EXPONENTIATION OF THE RESULTS - HERE IF ILOGT
C                IS EQUAL TO ZERO OR IN SUBROUTINE ABSKO IF ILOGT IS GREATER
C                THAN ZERO). OTHERWISE INTERPOLATION IN WAVELENGTH IS MADE
C                DIRECTLY ON THE ABSORPTION COEFFICIENTS THEMSELVES.
C          KVADL SHOULD BE GREATER THAN ZERO IF QUADRATIC INTERPOLATION IN
C                WAVELENGTH IS WANTED. OTHERWISE INTERPOLATION WILL BE LINEAR
C          MINEX SHOULD BE GT 0 IF LINEAR EXTRAPOLATION (INSTEAD OF PUTTING THE
C                COEFFICIENT = 0) IS WANTED TOWARDS SHORTER WAVELENGTHS.
C          MAXEX, CORRESPONDING TOWARDS LONGER WAVELENGTHS.
C          NLATB IS THE NUMBER OF WAVELENGTH POINTS OF THE ABSORPTION COEFFI-
C                CIENT TABLE TO BE READ.
C          XLATB ARE THOSE WAVELENGTHS. THEY SHOULD BE GIVEN IN INCREASING ORDER
C
C        2. PARAMETERS FOR THE TEMPERATURE INTERPOLATION.
C          ILOGT, KVADT, MINET, MAXET AND NTETB ARE THE T-INTERPOLATION
C                ANlogUES TO ILOGL-NLATB.
C          ITETA IS PUT GREATER THAN ZERO WHEN TETA VALUES (TETA=5040./T) ARE
C                GIVEN IN XTET INSTEAD OF TEMPERATURES.
C          XTET ARE THE TEMPERATURE (TETA) VALUES OF THE ABSORPTION
C                COEFFICIENT TABLE TO BE READ. THE XTET VALUES SHOULD BE GIVEN
C                IN INCREASING ORDER AND EQUIDISTANTLY, HOWEVER (IELMAX-1)
C                CHANGES OF THE INTERVAL ARE ALLOWED. THE PROGRAM CHECKS  THAT
C                THIS NUMBER IS NOT EXCEEDED.
C        XKAP IS THE ABSORPTION COEFFICIENT TABLE FOR THE ACTUAL COMPONENT. THE
C                WAVELENGTHS INCREASES MORE RAPIDLY THAN T (TETA).
C
C        THE TABLES FOR  T E M P E R A T U R E - I N D E P E N D E N T
C        C O M P O N E N T S  S H O U L D  B E  P U T  F I R S T .
C           THE RESULTING TABLE IS PUT IN ABKOF. HERE T (TETA) INCREASES MORE
C        RAPIDLY THAN XLA, WHICH INCREASES MORE RAPIDLY THAN KOMP. IF THE RESULT
C        OF THE INTERPOLATION IS ZERO FOR A CERTAIN XLA(J) AND KOMP, THIS IS NOT
C        PUT IN ABKOF. INSTEAD A NOTE IS MADE IN KOMPLA (KOMPLA(NLB*(KOMP-
C        1)+J) IS PUT EQUAL TO ZERO). OTHERWISE THE KOMPLA VALUE TELLS WHERE IN
C        ABKOF THE TABLE FOR THE COMPONENT KOMP AND THE WAVELENGTH J BEGINS.
C
C        A DETAILED PRINT-OUT IS GIVEN IF IOUTS IS GREATER THAN ZERO.
C
C
C        DIMENSIONS NECESSARY
C        ABKOF(NABDIM),ABNAME(NKOMP),DELT(NKOMP,IELMAX),IDEL(NKOMP),
C        IDISKV(MAX(NLATB)),ILOGTA(NKOMP),IRESET(NSET),ISVIT(NKOMP),ITETA(NKOMP)
C        KOMPLA(MAX(NL)*NKOMP),KVADT(NKOMP),MAXET(NKOMP),MINET(NKOMP),
C        NL(NSET),NTAET(NKOMP),NTM(NKOMP,IELMAX),SOURCE(NKOMP),
C        TBOLT(NKOMP,IELMAX),XKAP(MAX(NLATB),MAX(NTETB)),XL(MAX(NL),NSET)
C        XLA(MAX(NL)),XLA3(MAX(NL)),XLATB(MAX(NLATB)),XTET(MAX(NTETB)),
C        XTETP(MAX(NTETB))
C
C        THE DIMENSIONS ARE LOWER LIMITS
C        IELMAX IS THE MAXIMUM NUMBER OF DIFFERENT T INTERVALS (GIVEN BELOW) IN
C               ANY ABSORPTION COEFFICIENT TABLE.
C        NABDIM IS THE DIMENSION OF THE ABKOF ARRAY (GIVEN BELOW).
C        NKOMP IS THE NUMBER OF 'COMPONENTS', I.E. EQUAL TO THE NUMBER OF
C               DIFFERENT ABSORPTION COEFFICIENT TABLES TO BE READ.
C        NL(I)  IS THE NUMBER OF WAVELENGTHS IN THE WAVELENGTH SET I.
C        NLATB(KOMP) IS THE NUMBER OF WAVELENGTH POINTS IN THE TABLE TO BE READ
C               FOR THE COMPONENT KOMP.
C        NSET   IS THE NUMBER OF WAVELENGTH SETS.
C        NTETB  IS THE NUMBER OF TEMPERATURE POINTS IN THE TABLE FOR THE COM-
C               PONENT BEING CONSIDERED.
C
C
      DIMENSION IDISKV(40),XLATB(40),XTET(30),NTAET(30),XKAP(40,30),
     *XLA3(MAXWLSET),XLA(MAXWLSET),XTETP(30)
      COMMON/CARC4/PROV(30),NDUM(3)
      COMMON /CHAR/ ABNAME(30),SOURCE(30)
      COMMON/UTPUT/IREAD,IWRIT
      COMMON/CA1/DELT(30,2),TBOT(30,2),IDEL(30),ISVIT(30),ITETA(30),
     *KVADT(30),MAXET(30),MINET(30),NTM(30,2),NEXTT,NUTZT
      COMMON/CA2/ABKOF(40000),KOMPLA(6000),KOMPR,KOMPS,NKOMP
      COMMON/CA3/ILOGTA(30),NULL
      COMMON/CFIL/IRESET(10),ISLASK,IREAT
      COMMON/CXLSET/XL(200,10),NSET,NL(10)
      CHARACTER*8 ABNAME,SOURCE
C
C        IELMAX IS THE MAXIMUM NUMBER OF DIFFERENT T INTERVALS IN THE XKAP-
C        TABLE. THE DIMENSIONS OF TBOT, DELT AND NTM ARE AFFECTED BY THIS NUMBER
      IELMAX=2
C        THE DIMENSION OF THE ABKOF ARRAY
      NABDIM=40000
      DO705 L=1,30
  705 XTETP(L)=0.
      
C
      READ(IREAT,101)NKOMP,NEXTL,NUTZL,NEXTT,NUTZT,NULL
C
C
      KOMPR=0
      REWIND ISLASK
C
C        LOOP OVER COMPONENTS STARTS (THE 'FIRST KOMP-LOOP')

      DO720 KOMP=1,NKOMP
      READ(IREAT,105)ABNAME(KOMP),SOURCE(KOMP)
      READ(IREAT,102)ILOGL,KVADL,MINEX,MAXEX,NLATB
      READ(IREAT,103)(XLATB(J),J=1,NLATB)
C EXTRAPOLATION GUARD (2026-08-12): jonabs.dat sets MAXEX=1 (extrapolate
C beyond the tabulated range, rather than the safe MAXEX=0 zero-beyond-
C range default every other component uses) for 4 free-free/negative-
C -ion components: H FF G (KOMP=17), H- FF (KOMP=18), H2- (KOMP=21),
C HE- (KOMP=27, which also has MINEX=1). These tables only reach
C 58,353/91,127/151,878/151,878 Angstrom respectively -- pushing the
C classical continuum wavelength grid out to 25 micron (250,000 A) for
C CIA coverage forces a 1.4-4x linear extrapolation past those edges,
C which produced nonphysical (garbage) coefficients and cascaded into
C a full Teff collapse (confirmed: test66/test63 crashes, istate=1,
C traced back through ROSSOP's Rosseland-mean summation). Forcing
C MAXEX=0 (and MINEX=0 for HE-) here -- rather than hand-editing
C jonabs.dat's fragile fixed-column data -- makes these 4 behave like
C the other 23 components (zero beyond their table) with zero effect
C on any calculation within their existing tabulated range.
      IF (KOMP.EQ.17 .OR. KOMP.EQ.18 .OR. KOMP.EQ.21
     >    .OR. KOMP.EQ.27) THEN
        MAXEX=0
        MINEX=0
      END IF

C
C        WE FIND THE DISCONTINUITIES IN WAVELENGTH
C        A DISCONTINUITY IN A TABLE IS DEFINED BY TWO WAVELENGTH POINTS
C        WITHIN LESS THAN TWO ANGSTROEMS.
      IDISK=0
      IDISKV(1)=0
      DO700 J=2,NLATB
      IDISKV(J)=0
      IF((XLATB(J)-XLATB(J-1)).GE.2.)GO TO 700

      IDISKV(J-1)=1
      IDISKV(J)=1
      IDISK=1
  700 CONTINUE
C
C        CONTINUE READING
      READ(IREAT,102)ILOGT,KVADT(KOMP),MINET(KOMP),MAXET(KOMP),NTETB,
     * ITETA(KOMP)

      ILOGTA(KOMP)=ILOGT
      IF(NTETB.GT.1)GO TO 702
  701 KOMPR=KOMPR+1
      GO TO 703
  702 READ(IREAT,103)(XTET(L),L=1,NTETB)
C
C        FINALLY THE ABSORPTION COEFFICIENT TABLE IS READ
  703 DO 704 K=1,NTETB
  704 READ(IREAT,104)(XKAP(JJ,K),JJ=1,NLATB)
C
C        WE TAKE THE LOGARITHMS BEFORE THE WAVELENGTH INTERPOLATION
C        IF ILOGL IS GREATER THAN ZERO.
      IF(ILOGL.LT.1)GO TO 712
  710 DO 711 K=1,NTETB
      DO 711 JJ=1,NLATB
      IF(XKAP(JJ,K).GT.0.)GO TO 711
C
C        A COEFFICIENT FOR WHICH THE LOGARITHM SHOULD BE TAKEN IS ZERO
      
      XKAP(JJ,K)=1.E-20
  711 XKAP(JJ,K)=log(XKAP(JJ,K))
  712 CONTINUE
C
C        PREPARATION OF THE T-INTERPOLATION IN SUBROUTINE TABS
C
C        WE FIND OUT WHETHER ISVIT(KOMP) CAN BE CHOSEN GREATER THAN ZERO. THIS
C        IS THE CASE IF THE T SCALE AND MAXET, MINET AND KVADT ARE IDENTICAL
C        WITH THOSE OF THE PREVIOUS COMPONENT. IF ISVIT IS GREATER THAN ZERO
C        THE TIME SPENT IN SUBR. TABS WILL BE DECREASED.
      ISVIT(KOMP)=0
      IF(NTETB.LE.1)GO TO 719
      DO 721 L=1,NTETB
      IF(XTET(L).NE.XTETP(L))GO TO 722
  721 CONTINUE
      IF(NTETB.NE.NTETBP)GO TO 722
      IF(MAXET(KOMP).NE.MAXETP) GO TO 722
      IF(MINET(KOMP).NE.MINETP) GO TO 722
      IF(KVADT(KOMP).NE.KVADTP)GO TO 722
      ISVIT(KOMP)=1
  722 CONTINUE
C
C        WE REMEMBER TEMPERATURES ETC. FOR NEXT COMPONENT
      DO723 L=1,NTETB
  723 XTETP(L)=XTET(L)
      NTETBP=NTETB
      MAXETP=MAXET(KOMP)
      MINETP=MINET(KOMP)
      KVADTP=KVADT(KOMP)
C
C        WE FIND THE INTERVALS IN THE T (TETA) SCALE
      TBOT(KOMP,1)=XTET(1)
      DELT(KOMP,1)=XTET(2)-XTET(1)
      NTM(KOMP,1)=1
      IDEL(KOMP)=1
      IF(NTETB.EQ.2)GO TO 719
C
      J=1
      LF=1
      DO714 L=3,NTETB
      DIFF=XTET(L)-XTET(L-1)
      IF(ABS(1.-DIFF/DELT(KOMP,J)).LT.1.E-4)GO TO 714
      J=J+1
      IF(J.GT.IELMAX)GO TO 715
      TBOT(KOMP,J)=XTET(L-1)
      DELT(KOMP,J)=DIFF
      NTM(KOMP,J-1)=LF
      LF=0
  714 LF=LF+1
      NTM(KOMP,J)=LF

      IDEL(KOMP)=J
      GO TO 719
C        TOO MANY DIFFERENT INTERVALS IN THE T-TABLE FOR THIS COMPONENT
  715 STOP 'INABS 1'
C
  719 NTAET(KOMP)=NTETB
C        ALL DATA NECESSARY BELOW FOR THIS COMPONENT ARE STORED ON UNIT
C        ISLASK
      WRITE(ISLASK)KVADL,MINEX,MAXEX,NLATB,ILOGL,IDISK,(IDISKV(J),J=1,
     *NLATB),(XLATB(J),J=1,NLATB),NTETB,ILOGT,(XTET(L),L=1,NTETB)
     *,((XKAP(JJ,K),JJ=1,NLATB),K=1,NTETB)
C
  720 CONTINUE
C        END OF 'THE FIRST KOMP-LOOP'
C
      KOMPS=KOMPR+1
C
C
C        WE BUILD THE ABKOF ARRAY. INTERPOLATION IN WAVELENGTH.
C
C        LOOP OVER WAVELENGTH SETS ('THE ISET-LOOP')
      DO 70 ISET=1,NSET
      REWIND ISLASK
      NLB=NL(ISET)
      DO1 J=1,NLB
      XLA(J)=XL(J,ISET)
    1 XLA3(J)=XLA(J)**3
      INDEX=1
C
C        LOOP OVER COMPONENTS STARTS ('THE SECOND KOMP-LOOP')
      DO60 KOMP=1,NKOMP
      READ(ISLASK)KVADL,MINEX,MAXEX,NLATB,ILOGL,IDISK,(IDISKV(J),J=1,
     *NLATB),(XLATB(J),J=1,NLATB),NTETB,ILOGT,(XTET(L),L=1,NTETB)
     *,((XKAP(JJ,K),JJ=1,NLATB),K=1,NTETB)
      JI=1
      LAMBI=1
C
C        LOOP OVER WAVELENGTHS ('THE J-LOOP') STARTS
      DO60 J=1,NLB
C        SEARCHING IN WAVELENGTH
      IU=NLB*(KOMP-1)+J
      KOMPLA(IU)=INDEX
      DO24 JJ=1,NLATB
      IHELP=JJ
      IF(XLA(J)-XLATB(JJ))25,24,24
   24 LAMBI=JJ
   25 CONTINUE
      IF(IHELP-1)45,45,26
   26 IF(KVADL)33,33,27
   33 IF(NLATB-LAMBI-1)41,31,31
   27 IF(NLATB-LAMBI-1)41,28,29
C
C        QUADRATIC INTERPOLATION
   28 LAMBI=LAMBI-1
   29 CONTINUE
C        ARE DISCONTINUITIES PRESENT
      IF(IDISK.LE.0)GO TO 299
      IF(IDISKV(LAMBI+1).LE.0)GO TO 299
      IF(XLA(J).GT.XLATB(LAMBI+1))GO TO 292
  291 IF(IDISKV(LAMBI).GT.0)GO TO 31
      IF(LAMBI.EQ.1)GO TO 31
      LAMBI=LAMBI-1
      GO TO 299
  292 LAMBI=LAMBI+1
      IF(IDISKV(LAMBI+1).GT.0)GO TO 31
      IF(LAMBI+1.EQ.NLATB)GO TO 31
  299 CONTINUE

      DXX1=XLA(J)-XLATB(LAMBI)
      DXX2=XLA(J)-XLATB(LAMBI+1)
      DXX3=XLA(J)-XLATB(LAMBI+2)
      DX21=XLATB(LAMBI+1)-XLATB(LAMBI)
      DX32=XLATB(LAMBI+2)-XLATB(LAMBI+1)
      DX31=XLATB(LAMBI+2)-XLATB(LAMBI)
      A1=DXX2*DXX3/(DX21*DX31)
      A2=DXX1*DXX3/(DX21*DX32)
      A3=DXX1*DXX2/(DX31*DX32)
     
C
      DO30 K=1,NTETB
      
      ABKOF(INDEX)=A1*XKAP(LAMBI,K)-A2*XKAP(LAMBI+1,K)+A3*
     &XKAP(LAMBI+2,K)
      

   30 INDEX=INDEX+1
      GO TO 59
C
C        LINEAR INTER- AND EXTRAPOLATION
   31 A2=(XLA(J)-XLATB(LAMBI))/(XLATB(LAMBI+1)-XLATB(LAMBI))
      A1=1.-A2
      DO32 K=1,NTETB
   
      ABKOF(INDEX)=A1*XKAP(LAMBI,K)+A2*XKAP(LAMBI+1,K)
   32 INDEX=INDEX+1
      GO TO 59
C
C        TOO GREAT A WAVELENGTH - OUTSIDE THE TABLE
   41 IF(MAXEX)50,50,42
   42 LAMBI=LAMBI-1
      GO TO 31
C
C        TOO SMALL A WAVELENGTH - OUTSIDE THE TABLE
   45 IF(MINEX)50,50,46
   46 GO TO 31
C
C        ABS. COEFF. IS PUT = ZERO
   50 KOMPLA(IU)=0
      
      GO TO 60
C
   59 IF(ILOGL.LT.1)GO TO 592
      IF(ILOGT.GT.0)GO TO 60
C
C        LOGARITHMIC INTERPOLATION ONLY IN WAVELENGTH
      LIP=INDEX-NTETB
      LAP=INDEX-1
      DO 591 LL=LIP,LAP
  591 ABKOF(LL)=EXP(ABKOF(LL))
C
  592 CONTINUE
C
      IF(ILOGT.LE.0)GO TO 60
C        WE TAKE THE LOGARITHM BEFORE THE T INTERPOLATION IF ILOGT GT 0
      LIP=INDEX-NTETB
      LAP=INDEX-1
      DO593 LL=LIP,LAP
      IF(ABKOF(LL).GT.0.)GO TO 593
C
C        IMPOSSIBLE TO TAKE THE LOGARITHM OF A NEGATIVE COEFFICIENT
      LUS=LL-LIP+1
     
      ABKOF(LL)=1.E-20
  593 ABKOF(LL)=log(ABKOF(LL))
   60 CONTINUE
C        END OF 'THE J-LOOP'
C        END OF 'THE SECOND KOMP-LOOP'
C
C        WRITE THE DATA OF THE SET ISET ON UNIT IRESET(ISET)
      NABKOF=INDEX-1
      NKOMPL=IU
      IREADP=IRESET(ISET)
      WRITE(IREADP)ISET,NLB,XLA,XLA3,NABKOF,ABKOF,NKOMPL,KOMPLA
C
      END FILE IREADP
      BACKSPACE IREADP
C
C        CHECK DIMENSION OF ABKOF
     
      IF(NABKOF.LE.NABDIM)GO TO 70
C        TOO SMALL DIMENSION FOR ABKOF
      
      STOP 'INABS 2'
   70 CONTINUE
C

      DO 71 ISET=1,NSET
      IREADP=IRESET(ISET)
      REWIND IREADP
71    CONTINUE
      IF(IOUTS.LE.0) GOTO 74
C

      DO73 M=1,NSET
      NP=NL(M)
   73 CONTINUE
   74 CONTINUE
  101 FORMAT(8X,I2,5(9X,I1))
  102 FORMAT(4(9X,I1),8X,I2,9X,I1)
  103 FORMAT(6F10.0)
  104 FORMAT(6E10.3)
  105 FORMAT(2A8)
      RETURN
      END
C  end of       SUBROUTINE INABS(IOUTS)
C

      ! begin ADS
C     Aaron's routines to read two dimensional OS files:

      MODULE OPAMOD
         implicit real*8 (a-h,o-z)
         private
         public :: get_opac, read_opac  
         include 'parameter.inc'  

         ! WARNING: -mcmodel=medium is needed to compile - array is too large! 
         double precision crossec_data(NOSPEC,NWL,NOPI,NOTI) 
         double precision crossec_pgrid(NOSPEC,NOPI)
         double precision crossec_tgrid(NOSPEC,NOTI)
         integer crossec_ktemp(NOSPEC)
         integer crossec_kpres(NOSPEC)        
         character(len=4) crossec_molid(NOSPEC)
         
         contains
         subroutine get_opac(press, temp, spec_i, opa_out, struc_len)
            ! io
            integer :: spec_i, struc_len
            double precision, intent(in) :: press(struc_len)
            double precision, intent(in) :: temp(struc_len) 
            double precision, intent(inout) :: opa_out(NWL, struc_len)
   
            ! local
            integer :: ktemp, kpres
            double precision, allocatable :: pgrid(:), tgrid(:)
            double precision, allocatable :: opa_in(:, :, :)
   
            ktemp = crossec_ktemp(spec_i)
            kpres = crossec_kpres(spec_i)

            if (allocated(pgrid)) deallocate(pgrid)
            if (allocated(tgrid)) deallocate(tgrid)
            if (allocated(opa_in)) deallocate(opa_in)
            allocate(pgrid(kpres))
            allocate(tgrid(ktemp))
            allocate(opa_in(NWL,kpres,ktemp))
            pgrid(1:kpres) = crossec_pgrid(spec_i, 1:kpres)
            tgrid(1:ktemp) = crossec_tgrid(spec_i, 1:ktemp)
            opa_in(1:NWL, 1:kpres, 1:ktemp) = 
     &         crossec_data(spec_i, 1:NWL, 1:kpres, 1:ktemp)

            ! NOTE: pressure in opacity array is currently in bar !
            call interpol_kappa(press, temp, pgrid, tgrid, 
     &         opa_in, opa_out, 
     &         struc_len, NWL, kpres, ktemp)
            
         end subroutine get_opac

         subroutine read_opac(file_b, spec_i, marcs_wn_grid)   
           ! io
           double precision, intent(in) :: marcs_wn_grid(NWL)
           integer, intent(in) :: spec_i
           character(len=*), intent(in) :: file_b
   
           ! local
           character(len=:), allocatable :: file_nml
           character(len=:), allocatable :: file_data
           character(len=:), allocatable :: file_wnos
   
           character(len=4)          :: molid
   
           integer                   :: kpres, ktemp, nwnos, lwriteos 
           integer                   :: p_i, t_i, freq_i
           integer                   :: temporary_index
           
           double precision  :: pmol_read(100*NOPI)
           double precision  :: tmol_read(100*NOTI)
           double precision :: wn
   
           double precision, allocatable :: cread(:,:,:)
           double precision, allocatable :: wnmol(:)

           character(len=100) :: filename_crossec_out
C       -----------------------------------
C       Set the filenames of the input data
C       -----------------------------------
           file_nml = trim(file_b) // "input.nml"
           file_data = trim(file_b) // "crossec.dat"
           file_wnos = trim(file_b) // "wn.dat"

C       --------------------
C       Read in the namelist
C       --------------------
           call read_opac_namelist(file_nml, NOPI, NOTI, kpres, ktemp, 
     &        molid, nwnos, pmol_read, tmol_read)
           crossec_kpres(spec_i) = kpres
           crossec_ktemp(spec_i) = ktemp
           crossec_molid(spec_i) = molid  
           crossec_pgrid(spec_i,1:kpres) = pmol_read(1:kpres)
           crossec_tgrid(spec_i,1:ktemp) = tmol_read(1:ktemp)
C       ----------------------------------------------
C       Allocate the crosssec and the wavelength array
C         and readin the crossections and the wavelength
C       ----------------------------------------------        
           if (ALLOCATED(cread)) THEN
             deallocate(cread)
           endif
           allocate(cread(nwnos, kpres, ktemp))
           if (ALLOCATED(wnmol)) THEN
             deallocate(wnmol)
           endif
           allocate(wnmol(nwnos))
   
           call read_opac_data(file_data, file_wnos, 
     &        nwnos, kpres, ktemp,
     &        cread, wnmol)
   
C       ----------------------------------------------
C       Load opac into array - match closest marcs wn
C       ----------------------------------------------
           do freq_i =1, NWL
             wn = marcs_wn_grid(freq_i)
             ! search for closest marcs wn
             call search_intp_ind(wnmol, nwnos, wn, temporary_index)
             ! assign data to common block:
             crossec_data(spec_i, freq_i, 1:kpres, 1:ktemp) = 
     &          cread(temporary_index,1:kpres,1:ktemp)
     
             ! set opacity to 0 outside range of input data
             if (wn<wnmol(1) .or. wn>wnmol(size(wnmol))) then
                crossec_data(spec_i, freq_i, 1:kpres,1:ktemp) = 0
             endif
            end do 

             lwriteos=0
             if (lwriteos .eq.0) go to 7778
             write(6,*) 'lwriteos = ',lwriteos    
            !START OF CROSSSEC OUT MODULE
            !module to write out crossec data in a plotable and visible format
            !spec_i has to be the number of the desired molecule in mol_names
                        !START OF CROSSSEC OUT MODULE
            !module to write out crossec data in a plotable and visible format
            !spec_i has to be the number of the desired molecule in mol_names
      !       if (spec_i.eq.71) then
 7777 format(A19,I2.2,A4) 
             write(filename_crossec_out,7777) "crosssec_write_out_"
     >        ,spec_i,'.dat'
             write(*,*) filename_crossec_out
             open(unit=777,file=filename_crossec_out)
            ! Write the fixed part of the block
             write(777,'(a)') ' &INPUTOSMOL'
             write(777,'(a)') ' MOLID   = ' // trim(molid) // '  ,'
             write(777,'(a,i12,a)') ' KTEMP   =', ktemp, ','
             write(777,'(a,4(1x,f18.12,a))')
     >         ' TMOL    =', 
     >         tmol_read(1), '     ,', 
     >         tmol_read(2), '     ,', 
     >         tmol_read(3), '     ,', 
     >         tmol_read(4), '     ,'
           write(777,'(5(1x,f18.11,a))')
     >         tmol_read(5), '     ,', 
     >         tmol_read(6), '     ,', 
     >         tmol_read(7), '     ,', 
     >         tmol_read(8), '     ,', 
     >         tmol_read(9), '     ,'
           write(777,'(3(1x,f18.11,a))')
     >         tmol_read(10), '     ,', 
     >         tmol_read(11), '     ,', 
     >         tmol_read(12), '     ,'
           write(777,'(a,i12,a)') ' NWNOS   =', nwnos, ','
           write(777,'(a,f20.14,a)') ' VKMS    =   ', 3.000d0, '     ,'
           write(777,'(a,i11,a)') ' KISO    =', 1, ','
          write(777,'(a,f20.14,a,E22.15,a)')
     >         ' RELISO  =   ', 1.000d0, '     , 14*', 0.00d0,'  ,'
           write(777,'(a,i11)') ' L_PER_STELLAR   =           0,'
           write(777,'(a,i11)') ' LCHROM  =           0'
           write(777,'(a)') ' /'
           do i=1,NWL
             !do j=1,kpres !comment this and the following if in to get an overview of the prid of the data
              !do k=1,ktemp !comment this and the following if in to get an overview of the tgrid of the data      
              !write(777,'(E10.3,A1,E14.6,A1,E10.3,A1,E10.3)') 
      !>          crossec_data(spec_i,i,1,k)," ",marcs_wn_grid(i)," ",
      !>          crossec_pgrid(spec_i,j), " ", crossec_tgrid(spec_i,k) 
              !enddo
             !enddo
             
             write(777, '(F10.3, 48E11.3)') !comment out when going through the whole pgrid and/or tgrid
     >         marcs_wn_grid(i), crossec_data(spec_i,i,1,1:ktemp)
           enddo
           !enddo
            close(777)
      !      stop !this module is designed to just run at the beginning of the simulation to just write out the crossec data
                  !you can also leave this stop commented out if you want to run afterwards
            !endif            
            !END OF CROSSSEC OUT 
7778     continue
         end subroutine read_opac
         
         subroutine read_opac_data(file_data, file_wnos, 
     &        nwnos, kpres, ktemp,
     &        crossec, wnmol)
   
           implicit none
   
           !! Reads Opacity data from given file.
           character(len=*), intent(in) :: file_data, file_wnos
           integer,  intent(in)    :: kpres, ktemp, nwnos
           double precision, intent(out) :: crossec(nwnos,kpres,ktemp)
           double precision, intent(out) :: wnmol(nwnos)
   
   
           ! local
           integer :: fu, rc, readin_size, freq_i, p_i, t_i
           integer :: readin_index
           double precision, allocatable :: crossec_readin(:)
   
C       ----------------
C       OPACITY DATA IO 
C       ----------------        
           readin_size = kpres*ktemp*nwnos
           IF(ALLOCATED( crossec_readin ) ) THEN
            deallocate(crossec_readin)
           ENDIF
           allocate(crossec_readin(readin_size))

C-      Readin kappa to flat array        
           open (action='read', file=file_data, newunit=fu, 
     &        FORM='unformatted')
           read (unit=fu) crossec_readin
           close (fu)
   
C-      Unfold to output array
   
           readin_index=1
           DO freq_i=1,nwnos
             DO p_i=1,kpres
               DO t_i=1,ktemp
                 readin_index = freq_i + nwnos * (p_i-1) +
     &                             nwnos * kpres * (t_i-1)
                 crossec(freq_i,p_i,t_i) =
     &                crossec_readin(readin_index)
               END DO
             END DO
           END DO
           
C       ---------------------
C       OPACITY WAVENUMBER IO 
C       ---------------------
C-      Readin temperature to flat array        
           open (action='read', file=file_wnos, newunit=fu, 
     &        FORM='unformatted')
           read (unit=fu) wnmol
           close (fu)        

           do freq_i =2, nwnos
             if ((wnmol(freq_i)-wnmol(freq_i-1)) .lt. 0) then
             write(*,*) 'ERROR: wavenumbers need to '
             write(*,*) '  be in in increasing sorted order'
             STOP
             end if
           end do  
         end subroutine read_opac_data
   
   
         subroutine read_opac_namelist(file_path,
     &        NOPI, NOTI,          
     &        kpres, ktemp, molid, nwnos, pmol, 
     &        tmol)
           implicit none
           
           !! Reads Namelist from given file.
           character(len=*),  intent(in)    :: file_path
           integer,  intent(in)    :: NOPI, NOTI
   
           integer,  intent(out)                  :: kpres, ktemp, nwnos
           character(len=4),  intent(out)         :: molid
           double precision, intent(out) :: pmol(100*NOPI)
           double precision, intent(out) :: tmol(100*NOTI)
   
           ! local
           integer                          :: fu, rc
           integer                          :: max_ti, max_pi
   
   
           ! Namelist definition.
           namelist / inputosmol / kpres, ktemp, molid, 
     &           nwnos, pmol, tmol

           pmol(:) = 0.0 
           tmol(:) = 0.0 
           
           ! Open and read Namelist file.
           open (action='read', file=file_path, newunit=fu)
           read (nml=inputosmol, unit=fu)
           close (fu)
   
           max_ti = minloc(tmol, 1)-1
           max_pi = minloc(pmol, 1)-1
           
           if (max_pi .gt. NOPI) then
             write(*,*) 'ERROR: increase NOPI'
             write(*,*) 'in parameter.inc'
             STOP
           endif
           if (max_ti .gt. NOTI) then
             write(*,*) 'ERROR: increase NOTI'
             write(*,*) 'in parameter.inc'
             STOP
           endif
           if (max_pi .ne. kpres) then
             write(*,*) 'ERROR: input pressure is wrong'
             STOP
           endif
           if (max_ti .ne. ktemp) then
             write(*,*) 'ERROR: input temperature is wrong'
             STOP
           endif
   
   
         end subroutine read_opac_namelist 
   
         subroutine search_intp_ind(binbord,binbordlen,val,intpint)
           ! ADAPTED FROM PETITRADTRANS
   
           implicit none
         
           INTEGER            :: binbordlen, intpint
           DOUBLE PRECISION   :: binbord(binbordlen),val
           INTEGER            :: i_arr
           INTEGER            :: pivot, k0, km
         
           ! carry out a binary search for the interpolation bin borders
           
         
            if (val >= binbord(binbordlen)) then
               intpint = binbordlen - 1
            else if (val <= binbord(1)) then
               intpint = 1
            else
   
               k0 = 1
               km = binbordlen
               pivot = (km+k0)/2
   
               do while(km-k0>1)
   
                  if (val >= binbord(pivot)) then
                     k0 = pivot
                     pivot = (km+k0)/2
                  else
                     km = pivot
                     pivot = (km+k0)/2
                  end if
   
               end do
   
               intpint = k0
   
            end if
         
         end subroutine search_intp_ind
   
   
         subroutine interpol_kappa(press, temp, pgrid, tgrid, 
     &                  opa_in, opa_out,
     &                  struc_len, freq_len, kpres, ktemp)
            
            ! ADAPTED FROM PETITRADTRANS (interpol_opa_ck)
            implicit none
            ! I/O
            integer, intent(in) :: struc_len
            integer, intent(in) :: freq_len
            integer, intent(in) :: kpres
            integer, intent(in) :: ktemp
   
            double precision, intent(in) :: press(struc_len)
            double precision, intent(in) :: temp(struc_len)
            double precision, intent(in) :: pgrid(kpres)
            double precision, intent(in) :: tgrid(ktemp)
   
            double precision,intent(in)::opa_in(freq_len, kpres, ktemp)
            double precision,intent(out)::opa_out(freq_len, struc_len)
   
            ! local
            double precision :: temp_min, temp_max, PorT
            integer          :: buffer_scalar
            double precision :: slopes(freq_len)
            double precision :: buffer1(freq_len), buffer2(freq_len)
            double precision :: buffer_Ts(freq_len), buffer_Tl(freq_len)
            integer :: i_str, ts, tl, ps, pl
            temp_min = MINVAL(tgrid)
            temp_max = MAXVAL(tgrid)

            do i_str = 1, struc_len
               call search_intp_ind(tgrid,ktemp,temp(i_str),
     &               buffer_scalar)
               ts = buffer_scalar 
               tl = buffer_scalar + 1
   
               call search_intp_ind(pgrid,kpres,press(i_str),
     &               buffer_scalar)     
               ps = buffer_scalar
               pl = buffer_scalar + 1

               ! Interpolate...
         
               !**********************************************************
               ! Interpolation to correct pressure at smaller temperatures
               !**********************************************************
               ! kappas
               if (kpres > 1) then         
                  ! kappa at smaller T and smaller P
                  buffer1 = opa_in(:, ps, ts)
                  ! kappa at smaller T and larger P
                  buffer2 = opa_in(:, pl, ts)
            
                  PorT = log(press(i_str))-log(pgrid(ps))
            
                  slopes = (buffer2-buffer1)/
     &                  (log(pgrid(pl))-log(pgrid(ps)))
            
                  if (press(i_str) >= pgrid(pl)) then
                        buffer_Ts = buffer2
                  else if (press(i_str) <= pgrid(ps)) then
                        buffer_Ts = buffer1
                  else
                        buffer_Ts = buffer1 + slopes*PorT
                  end if
               else
                  ! There is only one pressure value -> 1D interpolation in T instead
                  buffer_Ts = opa_in(:, 1, ts)
               endif
         
               !*********************************************************
               ! Interpolation to correct pressure at larger temperatures
               !*********************************************************
               if (kpres > 1) then
                  ! kappa at larger T and smaller P
                  buffer1 = opa_in(:, ps, tl)
                  ! kappa at larger T and larger P
                  buffer2 = opa_in(:, pl, tl)
            
                  PorT = log(press(i_str))-log(pgrid(ps))
            
                  ! slopes to correct to correct pressure are larger T
                  slopes = (buffer2-buffer1)/
     &                  (log(pgrid(pl))-log(pgrid(ps)))
            
                  ! kappa at larger temperature and correct pressure
                  if (press(i_str) >= pgrid(pl)) then
                        buffer_Tl = buffer2
                  else if (press(i_str) <= pgrid(ps)) then
                        buffer_Tl = buffer1
                  else
                        buffer_Tl = buffer1 + slopes*PorT
                  end if
               else
                  ! There is only one pressure value -> 1D interpolation in T instead
                  buffer_Tl = opa_in(:, 1, tl)
               endif
         
               !***********************************************************
               ! Interpolation to correct pressure and correct temperatures
               !***********************************************************
         
               PorT = temp(i_str)-tgrid(ts)
         
               slopes = (buffer_Tl-buffer_Ts)/(tgrid(tl)-tgrid(ts))
         
               if (temp(i_str) >= temp_max) then
                  opa_out(:,i_str) = buffer_Tl
               else if (temp(i_str) <= temp_min) then
                  opa_out(:,i_str) = buffer_Ts
               else
                  opa_out(:,i_str) = buffer_Ts + slopes*PorT        
               end if
         
            end do
       
         end subroutine interpol_kappa   
      END MODULE OPAMOD

      subroutine opac_wrapper_read(file_b, spec_i, wn_grid)
          use OPAMOD
          implicit real*8 (a-h,o-z)
          include 'parameter.inc'  
 
          integer, intent(in) :: spec_i
          double precision, intent(in) :: wn_grid(NWL)
          character(len=*), intent(in) :: file_b
      
          call read_opac(file_b, spec_i, wn_grid)
         
      end subroutine opac_wrapper_read
      subroutine opac_wrapper_interp(press_cgs, temp,
     &         spec_i, opa, struc_len)
              use OPAMOD
              implicit real*8 (a-h,o-z)
              include 'parameter.inc'  
     
              integer, intent(in) :: spec_i, struc_len
              double precision, intent(in) :: press_cgs(struc_len)
              double precision, intent(in) :: temp(struc_len)

              double precision, intent(out) :: opa(NWL,struc_len)
              ! local:
              double precision :: press_bar(struc_len)
            
              ! NOTE: pressure in opacity array is currently in bar !
              press_bar = press_cgs*1e-6
              call get_opac(press_bar, temp, spec_i, opa, struc_len)
     
      end subroutine opac_wrapper_interp    
      ! end ADS
C     End of Aaron's routines (module OPAMOD and a few more subroutines) to read
C     two dimensional OS files of molecular cross sections (absorption coefficients)
C     and interpolate linearly to the temperatures and gas pressures
C     of a full MSG model structure. The interpolation in done for the
C     nearest input wavenumbers from the OS files to those in the input
C     wavenumber set for solution of the radiative transfer (because OS
C     is a statistical pick).

      MODULE CIAMOD
C     Reads and interpolates HITRAN collision-induced absorption (CIA)
C     pair tables converted by marcs_opac_converter's MarcsCIAWriter
C     (INPUTCIA namelist + crossec.dat/wn.dat, cm^5/molecule^2).
C     Deliberately NOT modeled on OPAMOD: OPAMOD pre-maps each species
C     onto the OS's fixed 80000-point wavenumber grid at read time,
C     because get_opac is called ~NWL times per layer. DETABS's
C     classical continuum wavelength grid (XLA, built via VAAGL/SETDIS)
C     has only ~100-200 points per run, so get_cia instead keeps each
C     pair's native (T,wn) table and does a genuine bilinear lookup on
C     every call -- simpler and more accurate than forcing CIA's bands
C     (which can be far finer than XLA) onto a coarse pre-sampled grid.
C     No pressure axis: CIA has no real pressure dependence of its own
C     (that comes from the number-density product applied by the
C     caller in DETABS, not from this table) -- MarcsCIAWriter's dummy
C     p-grid is discarded here, only the first p-slot is kept.
         implicit real*8 (a-h,o-z)
         private
         public :: get_cia, read_cia
         include 'parameter.inc'

         double precision cia_data(maxcia,cia_maxwn,cia_maxt)
         double precision cia_tgrid(maxcia,cia_maxt)
         double precision cia_wngrid(maxcia,cia_maxwn)
         integer cia_ktemp(maxcia)
         integer cia_kwn(maxcia)

         contains

         subroutine read_cia(file_b, pair_i)
           integer, intent(in) :: pair_i
           character(len=*), intent(in) :: file_b

           character(len=:), allocatable :: file_nml
           character(len=:), allocatable :: file_data
           character(len=:), allocatable :: file_wnos
           character(len=4) :: spec1, spec2
           integer :: kpres, ktemp, nwnos
           double precision :: pmol_read(2)
           double precision :: tmol_read(cia_maxt)
           double precision, allocatable :: cread(:,:,:)
           double precision, allocatable :: wnmol(:)

           file_nml = trim(file_b) // "input.nml"
           file_data = trim(file_b) // "crossec.dat"
           file_wnos = trim(file_b) // "wn.dat"

           call read_cia_namelist(file_nml, kpres, ktemp, spec1,
     &        spec2, nwnos, pmol_read, tmol_read)

           if (ktemp .gt. cia_maxt) then
             write(*,*) 'ERROR: increase cia_maxt in parameter.inc,'
             write(*,*) 'need at least ',ktemp,' for ',trim(file_b)
             STOP
           endif
           if (nwnos .gt. cia_maxwn) then
             write(*,*) 'ERROR: increase cia_maxwn in parameter.inc,'
             write(*,*) 'need at least ',nwnos,' for ',trim(file_b)
             STOP
           endif

           cia_ktemp(pair_i) = ktemp
           cia_kwn(pair_i) = nwnos
           cia_tgrid(pair_i,1:ktemp) = tmol_read(1:ktemp)

           if (allocated(cread)) deallocate(cread)
           if (allocated(wnmol)) deallocate(wnmol)
           allocate(cread(nwnos,kpres,ktemp))
           allocate(wnmol(nwnos))

           call read_cia_data(file_data, file_wnos, nwnos, kpres,
     &        ktemp, cread, wnmol)

           cia_wngrid(pair_i,1:nwnos) = wnmol(1:nwnos)
C          Both dummy-pressure slots hold identical data (CIA has no
C          real pressure dependence -- see MarcsCIAWriter); keep slot 1.
           cia_data(pair_i,1:nwnos,1:ktemp) = cread(1:nwnos,1,1:ktemp)

           deallocate(cread)
           deallocate(wnmol)
         end subroutine read_cia

         subroutine get_cia(pair_i, temp, wn, coeff)
C          Bilinear interpolation in (T, wn). Wavenumber axis: zero
C          outside the tabulated range -- physically correct, CIA bands
C          are narrow and genuinely vanish far from them (this is also
C          how gaps between a file's own disjoint bands were already
C          zero-filled by HitranCIAOpacReader at conversion time).
C          Temperature axis: clamp/hold the nearest edge's spectrum
C          instead of zeroing -- CIA is a continuous function of T that
C          is just sparsely sampled, so an artificial opacity cliff at
C          the grid edge would be worse than flat extrapolation.
           integer, intent(in) :: pair_i
           double precision, intent(in) :: temp, wn
           double precision, intent(out) :: coeff

           integer :: ktemp, nwnos, iw1, iw2, it1, it2
           double precision :: w1, w2, t1, t2, fw, ft, tclamp
           double precision :: c11, c21, c12, c22

           ktemp = cia_ktemp(pair_i)
           nwnos = cia_kwn(pair_i)

           if (wn .lt. cia_wngrid(pair_i,1) .or.
     &         wn .gt. cia_wngrid(pair_i,nwnos)) then
             coeff = 0.
             return
           endif

           call cia_bracket(cia_wngrid(pair_i,1:nwnos), nwnos, wn, iw1)
           iw2 = min(iw1+1, nwnos)
           w1 = cia_wngrid(pair_i,iw1)
           w2 = cia_wngrid(pair_i,iw2)
           if (w2 .gt. w1) then
             fw = (wn-w1)/(w2-w1)
           else
             fw = 0.
           endif

           tclamp = max(cia_tgrid(pair_i,1),
     &                  min(temp, cia_tgrid(pair_i,ktemp)))
           call cia_bracket(cia_tgrid(pair_i,1:ktemp), ktemp, tclamp,
     &        it1)
           it2 = min(it1+1, ktemp)
           t1 = cia_tgrid(pair_i,it1)
           t2 = cia_tgrid(pair_i,it2)
           if (t2 .gt. t1) then
             ft = (tclamp-t1)/(t2-t1)
           else
             ft = 0.
           endif

           c11 = cia_data(pair_i,iw1,it1)
           c21 = cia_data(pair_i,iw2,it1)
           c12 = cia_data(pair_i,iw1,it2)
           c22 = cia_data(pair_i,iw2,it2)

           coeff = c11*(1.-fw)*(1.-ft) + c21*fw*(1.-ft)
     &           + c12*(1.-fw)*ft     + c22*fw*ft
         end subroutine get_cia

         subroutine cia_bracket(grid, n, val, ilo)
C          Bisection: finds ilo such that grid(ilo) <= val <= grid(ilo+1)
C          for a sorted-ascending grid. Caller is responsible for
C          clamping val into [grid(1),grid(n)] first.
           integer, intent(in) :: n
           double precision, intent(in) :: grid(n), val
           integer, intent(out) :: ilo
           integer :: ihi, imid

           ilo = 1
           ihi = n
           do while (ihi-ilo .gt. 1)
             imid = (ilo+ihi)/2
             if (grid(imid) .le. val) then
               ilo = imid
             else
               ihi = imid
             endif
           end do
         end subroutine cia_bracket

         subroutine read_cia_namelist(file_path, kpres, ktemp,
     &        spec1, spec2, nwnos, pmol, tmol)
           implicit none
           character(len=*), intent(in) :: file_path
           integer, intent(out) :: kpres, ktemp, nwnos
           character(len=4), intent(out) :: spec1, spec2
           double precision, intent(out) :: pmol(2)
           double precision, intent(out) :: tmol(cia_maxt)
           integer :: fu

           namelist /inputcia/ kpres, ktemp, spec1, spec2, nwnos,
     &        pmol, tmol

           tmol(:) = 0.0
           pmol(:) = 0.0

           open (action='read', file=file_path, newunit=fu)
           read (nml=inputcia, unit=fu)
           close (fu)
         end subroutine read_cia_namelist

         subroutine read_cia_data(file_data, file_wnos, nwnos, kpres,
     &        ktemp, crossec, wnmol)
           implicit none
           character(len=*), intent(in) :: file_data, file_wnos
           integer, intent(in) :: kpres, ktemp, nwnos
           double precision, intent(out) :: crossec(nwnos,kpres,ktemp)
           double precision, intent(out) :: wnmol(nwnos)

           integer :: fu, readin_size, freq_i, p_i, t_i, readin_index
           double precision, allocatable :: crossec_readin(:)

           readin_size = kpres*ktemp*nwnos
           if (allocated(crossec_readin)) deallocate(crossec_readin)
           allocate(crossec_readin(readin_size))

           open (action='read', file=file_data, newunit=fu,
     &        FORM='unformatted')
           read (unit=fu) crossec_readin
           close (fu)

           readin_index=1
           DO freq_i=1,nwnos
             DO p_i=1,kpres
               DO t_i=1,ktemp
                 readin_index = freq_i + nwnos * (p_i-1) +
     &                             nwnos * kpres * (t_i-1)
                 crossec(freq_i,p_i,t_i) =
     &                crossec_readin(readin_index)
               END DO
             END DO
           END DO

           open (action='read', file=file_wnos, newunit=fu,
     &        FORM='unformatted')
           read (unit=fu) wnmol
           close (fu)

           do freq_i=2,nwnos
             if ((wnmol(freq_i)-wnmol(freq_i-1)) .lt. 0) then
               write(*,*) 'ERROR: CIA wavenumbers need to be in'
               write(*,*) '  increasing sorted order: ',file_wnos
               STOP
             end if
           end do
         end subroutine read_cia_data

      END MODULE CIAMOD

      subroutine cia_wrapper_read(file_b, pair_i)
          use CIAMOD
          implicit real*8 (a-h,o-z)
          integer, intent(in) :: pair_i
          character(len=*), intent(in) :: file_b

          call read_cia(file_b, pair_i)

      end subroutine cia_wrapper_read

      subroutine cia_wrapper_interp(pair_i, temp, wn, coeff)
          use CIAMOD
          implicit real*8 (a-h,o-z)
          integer, intent(in) :: pair_i
          double precision, intent(in) :: temp, wn
          double precision, intent(out) :: coeff

          call get_cia(pair_i, temp, wn, coeff)

      end subroutine cia_wrapper_interp
C     End of CIA (collision-induced absorption) routines: module CIAMOD
C     and its two wrapper subroutines, mirroring OPAMOD's read/interp
C     split above but for HITRAN pair tables instead of OS molecular
C     cross sections -- added 2026-08-08, repurposing LIN_CIA.

      SUBROUTINE INITAB (IOUTS)
      implicit real*8 (a-h,o-z)
      include 'parameter.inc'
C
      CHARACTER MOLNAME*4,OSFIL*60,SAMPLING*3,INWNFIL*60

      NAMELIST /INPUTOS/ WNB,WNSTEP,WNEND
     *         ,INTVOS,nchrom,masabs
     *         ,losresl,osresl,wnos_first,wnos_last,kos_step
     *         ,LISTWN,INWNFIL,NEWC3
     *         ,newosatom,newosatomlist
      
      character(len=200) :: filebdir(maxosmol)
      character atnames*2, molnames*8, mol_file*20
      logical ggchem_mol(maxosmol), ggchem_index_read
      integer ggchem_index(maxosmol), molno
      character(len=20) molnames_new(maxosmol)
      character(len=250) molline
      integer mol_isp
      common /molupdate/ molnames_new,
     * ggchem_index,
     * molno, ggchem_mol, ggchem_index_read
      COMMON/COSWR/osresl,losresl,listwn
      COMMON/CNEWC3 /NEWC3
      COMMON /COSLIST/ WNB(25),WNSTEP(25),WNEND,INTVOS
      COMMON/COS/WNOS(NWL),CONOS(NDP,NWL),WLOS(NWL),WLSTEP(NWL)
     *    ,KOS_STEP,NWTOT,NOSMOL,NEWOSATOM,NEWOSATOMLIST
     *    ,nchrom,OSFIL(maxosmol),MOLNAME(maxosmol),SAMPLING
      COMMON/CA1/DUMA(120),IDUM(240),NEXTT,NUTZT
      COMMON/CFIL/IRESET(10),ISLASK,IREAT
      COMMON/CXLSET/XL(200,10),NSET,NL(10)
      COMMON /CROS/WROS(200)
      COMMON/UTPUT/IREAD,IWRIT
      COMMON/COUTR/NTO,NTPO(10)
      COMMON/CVAAGL/XLA(500),W(500),NLB
      COMMON/CLINE4/ILINE
      common /cmasabs/ masabs(3)
      common /cinos/resl,wnos_first,wnos_last,kstep
      COMMON /CLIN/lin_cia
      character(len=4) cia_spec1(maxcia), cia_spec2(maxcia)
      common /ciaspecs/ cia_spec1, cia_spec2
      integer cia_index1(maxcia), cia_index2(maxcia), ncia
      common /ciapairs/ cia_index1, cia_index2, ncia
      character(len=200) :: cia_dir(maxcia)
      character(len=20) :: cia_file
      character(len=250) :: cialine
      integer cia_isp1, cia_isp2
C
      resl = OSRESL
      kstep = kos_step
C
C LOGICAL UNITS
      ISLASK=11
      IREAT=9
      ISAVE=IWRIT
      DO 1 I=1,10
 1    IRESET(I)=10
C
C ZEROSET WEIGHTS
      DO 4 I=1,500
 4    W(I)=0.
      DO 5 I=1,200
 5    WROS(I)=0.
C
C WAVELENGTH SETS
C ROSSELAND
      CALL VAAGL(NLBRO,XL,WROS)
      NL(1)=NLBRO
      CALL VAAGL(NLB,XLA,W)
      LMAX=15
      IFIRST=2
      ILAST=10
      CALL SETDIS(NLB,XLA,LMAX,IFIRST,ILAST)
C 8000. $NGSTR@M STANDARD
      NL(1)=NL(1)+1
      NL1=NL(1)
      XL(NL1,1)=8000.
      IF(IOUTS.LT.0) IWRIT=4
      CALL INABS(IOUTS)
      IF(IOUTS.GE.-1)IWRIT=ISAVE
      NL(1)=NL(1)-1
C
C CONTROL PARAMETTERS
      NTO=0
      NEXTT=0
      NUTZT=0
C
C  Calculate the wave numbers, WN, for OS opacity and the total number, 
C  NWTOT, of OS frequency points used. This wavenumber scale should be 
C  identical to the one used when the OS-tables were created.
C
      READ(5,INPUTOS)
C     ADS: Note: mol_names.dat can be molecules or atoms
      mol_file = "./data/mol_names.dat"


      open(unit=7397, file=mol_file)
         read(7397, '(i3)') molno
         do n=1,molno
            read(7397, '(A)') molline
            molline = adjustl(molline)
            mol_isp = index(molline, ' ')
            molnames_new(n) = molline(1:mol_isp-1)
            filebdir(n) = adjustl(molline(mol_isp+1:))
            molname(n) = trim(molnames_new(n))
         end do
      close(7397)
      print*, "molecules/atoms included are: "
      print*, molname(1:molno)
      nosmol = molno
      write(7,396) nosmol
396   format("The model used",i4," molecules/atoms in the opacity"
     & ," computation. They were:")
C & /" (from mol_names.dat read in initab) really are: ")
      write(7,397) molname(1:molno)
397   format(18(x,a4))
C     Reminder: We need to match the ggchem_indices to our read in mols later!
      ggchem_index_read = .FALSE.

      IF(molno.GT.MAXOSMOL) STOP ' Increase dimension for MAXOSMOL'
C

C  Calculate (or read, if listwn=1) the wave numbers, WN, for OS opacity
C  If losresl = 1, the os wavenumbers are computed based on a specified
C  and the total number, NWTOT, of OS frequency points for the OS-tables.
C  spectral resolution, osresl. Else it is computed in fixed steps inside a
C  number of prespecified intervals.
C
C  compute an OS - wn list:

C  use OS list with fixed resolution, osresl, through spectrum:
      wnos(1) = wnos_first
      step = 1.d0 + 1.d0/osresl
      do 240 k = 1,nwl-1
      wnkj = wnos(k)
      do 242 kj = 1,kos_step
242   wnkj = wnkj * step
      nwtot = k + 1
      wnos(nwtot) = wnkj
      if (wnos(nwtot) .gt. wnos_last) then
            go to 241
      end if
240   continue
247   format('nwtot,wnos(1),wnos(nwtot):'i6,f6.1,f8.1)
C we come here only if dimension for the OS is too small:
      wnos1 = wnos_first
      step = 1.d0 + 1.d0/osresl
      do 740 k = 1,100000
      wnkj = wnos1
      do 742 kj = 1,kos_step
742   wnkj = wnkj * step
      nwtot = k + 1
      wnos1 = wnkj
      if (wnos1 .gt. wnos_last) go to 741
740   continue
741   continue
      print*,' given,needed dimensions -nwl,nwtot='
     &         ,nwl,nwtot
      stop ' error: increase dimension nwl in parameter.inc for wnos '
241   continue

      if (molno .GT. NOSPEC) then
      print*,' total molno=', molno
      stop ' error: increase dimension NOSPEC to molno in parameter.inc'
      endif

      do nm=1,molno
         call opac_wrapper_read(trim(filebdir(nm)), nm, wnos)
      end do

C     CIA (collision-induced absorption), repurposing LIN_CIA. File is
C     only opened/read when LIN_CIA=1 -- zero I/O and zero impact on
C     any of the existing .input files, which all default LINCIA=0.
      ncia = 0
      if (lin_cia.eq.1) then
        cia_file = "./data/cia_list.dat"
        open(unit=7398, file=cia_file)
          read(7398, '(i3)') ncia
          if (ncia.gt.maxcia) then
            write(*,*) 'ERROR: ncia=',ncia,' exceeds maxcia in'
            write(*,*) 'parameter.inc -- increase maxcia'
            STOP
          endif
          do n=1,ncia
            read(7398, '(A)') cialine
            cialine = adjustl(cialine)
            cia_isp1 = index(cialine, ' ')
            cia_spec1(n) = cialine(1:cia_isp1-1)
            cialine = adjustl(cialine(cia_isp1+1:))
            cia_isp2 = index(cialine, ' ')
            cia_spec2(n) = cialine(1:cia_isp2-1)
            cia_dir(n) = adjustl(cialine(cia_isp2+1:))
          end do
        close(7398)
        print*, "CIA pairs included are: "
        do n=1,ncia
          print*, trim(cia_spec1(n)), '-', trim(cia_spec2(n))
        end do
        do n=1,ncia
          call cia_wrapper_read(trim(cia_dir(n)), n)
        end do
      end if

      oskres = osresl/dfloat(kos_step)
      write(7,245) nwtot,wnos_first,wnos_last,1.e4/wnos_last,
     & 1.e4/wnos_first,kos_step,oskres
245   format('The OS cross sections (cm2/molecule) were read into',i6,
     &' wavenumbers between'/,f6.1,' and',f8.1,' cm-1 (=',f6.3,' to',
     & f5.0,' mu). We used only each',i3,'th in the radiative transfer',
     &/' of this model, resulting in a (statistical spectral) ',
     & 'OS-resolution of',f7.1)

      DO 103 I=1,NWTOT
      L=NWTOT-I+1
103   WLOS(L)=1.D8/WNOS(I)
      DO 104 L=2,NWTOT-1
      LP=L+1
      LM=L-1
104   WLSTEP(L) = ( WLOS(LP)-WLOS(LM) ) / 2.
      WLSTEP(1) = WLOS(2)-WLOS(1)
      WLSTEP(NWTOT) = WLOS(NWTOT)-WLOS(NWTOT-1)

      IF (NWTOT.GT.NWL)  STOP ' DIMENSION NWL TOO SMALL'
      
C
C The wavelengths for calculation of the line-opacity must be inside
C the vavelengths where the continuum-opacity is calculated.
C The first and last line-opacity wavelength are WLOS(1) and 
C WLOS(NWTOT), respectively.
C The first and last continuum-opacity wavelength are XL(1,2) and 
C XL(NL(NLB),NLB), respectively.
C
      IF (WLOS(1) .LE. XL(1,2)) THEN
           PRINT*, ' Error-message from INITAB.FOR:'
           PRINT*, ' WLOS(1) = ',WLOS(1)
           PRINT*, ' XL(1,2) = ',XL(1,2)
           STOP ' WLOS(1) < first cont. point'
      END IF
      IF (WLOS(NWTOT) .GT. XL(NL(NSET),NSET)) THEN
           PRINT*, ' Error-message from INITAB.FOR:'
           PRINT*, 'NLB = ',NLB
           PRINT*, 'NSET = ',NSET
           PRINT*, 'NL(NSET) = ',NL(NSET)
           PRINT*, 'XL(NL(NSET),NSET) = ',XL(NL(NSET),NSET)
           STOP ' WLOS(last) > last cont. point'
      END IF
C
      RETURN
      END

      SUBROUTINE init_thermo()
        implicit real*8 (a-h,o-z)
        include 'parameter.inc'
        character(len=200) line
        character(len=56) comments
        character(len=6) id
        character(len=10) spname
        character(len=2) el(5)
        integer type,ggi,ggindex,N_matched,i,j,nT
        logical species_found, atactive, molactive
        logical is_atom
        dimension st(5),ai(7),ci(7)
        
        character atnames*2, molnames*8
        common /ggchempp/ppallat(ndp,22),ppallmol(ndp,543)
     >                ,rhonallat(ndp,22),rhonallmol(ndp,543)
     >                ,gg_partpp(ndp,400)
     >                ,ppat(22),ppmol(543)
     >                ,idmarcspres(32),idggchempres(32)
     >                ,idmarcspart(75),idggchempart(75)
     >                ,atnames(22),molnames(543),molnames2(75)
! Output
        common / thermodata / xmoltha(543,3,7),xmolthTlim(543,4),
     >               xattha(22,3,7),xatthTlim(22,4), thexp(7),
     >               xtemplimlow,xtemplimup,molactive(543),
     >               atactive(22)
C LATENT: condensate gas/condensed-phase reference enthalpies (J/mol)
C and molar mass (g/mol), read from nasa9.dat below when latent=1.
C Up to 3 condensed-phase entries per condensate (e.g. solid+liquid),
C each with its own valid T-range -- picked by local layer T later.
        integer :: ivirga_on, cndnsa, clouds, latent
        common /virga/ ivirga_on, cndnsa, clouds, latent
        integer, parameter :: n_phase_max = 3
        character(len=50) latent_condensates(nr_cond)
        integer :: latent_cidx, latent_gidx
        real*8 lp_gas(nr_cond,3,8), lp_gas_tlim(nr_cond,4)
        real*8 lp_ph(nr_cond,n_phase_max,8)
        integer lp_gas_n(nr_cond), lp_ph_ok(nr_cond,n_phase_max)
        common /latent_poly/ lp_gas, lp_gas_tlim, lp_ph, lp_gas_n,
     >  lp_ph_ok
        logical :: latent_phase_match, exp_mismatch
        common /latent_thermo/ cond_heatf_gas(nr_cond),
     >    cond_molmass_gas(nr_cond), cond_n_phases(nr_cond),
     >    cond_heatf_phase(nr_cond,n_phase_max),
     >    cond_T_lo_phase(nr_cond,n_phase_max),
     >    cond_T_hi_phase(nr_cond,n_phase_max)
        integer :: cond_n_phases


        logical, save :: thermo_loaded = .false.
        if (thermo_loaded) return
        thermo_loaded = .true.

C       From nasa9.dat, temperature limits, sets default values
        xtemplimlow = 200.0d0
        xtemplimup = 20000.0d0
        xmolthTlim(:,1) = xtemplimlow
        xmolthTlim(:,2) = 1000.0d0
        xmolthTlim(:,3) = 6000.0d0
        xmolthTlim(:,4) = xtemplimup
        xatthTlim(:,1) = xtemplimlow
        xatthTlim(:,2) = 1000.0d0
        xatthTlim(:,3) = 6000.0d0
        xatthTlim(:,4) = xtemplimup

C      Set temperature exponents (for nasa-9 format):
        thexp(1) = -2.0d0
        thexp(2) = -1.0d0
        thexp(3) = 0.0d0
        thexp(4) = 1.0d0
        thexp(5) = 2.0d0
        thexp(6) = 3.0d0
        thexp(7) = 4.0d0

        xmoltha(:,:,:) = 0.0d0
        xattha(:,:,:) = 0.0d0
        molactive(:)=.FALSE.
        atactive(:)=.FALSE.

        if (latent.eq.1) then
          cond_heatf_gas = 0.d0
          cond_molmass_gas = 0.d0
          cond_n_phases = 0
          cond_heatf_phase = 0.d0
          cond_T_lo_phase = 0.d0
          cond_T_hi_phase = 0.d0
          lp_gas_n = 0
          lp_ph_ok = 0
          open(unit=23962, file='virga_condensates.dat', status='old')
          do i=1,nr_cond
            read(23962,'(A)') latent_condensates(i)
          enddo
          close(23962)
        endif

C       read comments
        open(8897, file='data/nasa9.dat',status='old')
        do i=1,58
            read(8897,*) line
        end do

c       Iteration over the content blocks
        N_matched = 0
        rloop: do
          read(8897, '(A10,A56)',end=3923) spname, comments
C         "END PRODUCTS" is a section divider, not EOF -- gas mixtures
C         like "Air" follow it, which aren't single species and would
C         misalign every subsequent header/data pair if read as one.
          if (trim(spname).eq.'END PRODUC') goto 3923
C         nT: number of temperature sub-ranges this species' polynomial
C         fit is split into (most species have 1-3; a few, like liquid
C         sulfur, need more -- see the i.le.3 storage guard below).
          read(8897, '(I2,A8,5(A2,F6.2),I2,F13.5,F13.5)') nT, id,
     &                               el(1), st(1),el(2),st(2),el(3),
     &                               st(3),el(4),st(4), el(5),st(5), 
     &                               type, xm, heatf
C         GGchem matching here 
          species_found=.FALSE.  
          atloop: do ggi=1,22
             if (upper(trim(atnames(ggi))).EQ.upper(trim(spname)))
     &          then
                ggindex = ggi
                species_found=.TRUE.
                is_atom=.TRUE.
                atactive(ggi)=.TRUE.
                exit atloop
             end if
          end do atloop
          if (.NOT. species_found) then
            molloop: do ggi=1,543
               if (upper(trim(molnames(ggi))).EQ.upper(trim(spname))) 
     &            then
                  ggindex = ggi
                  species_found=.TRUE.
                  is_atom=.FALSE.
                  molactive(ggi)=.TRUE.
                  exit molloop
               end if
            end do molloop
          endif
C
C         LATENT: does this entry match a condensate's gas phase
C         (exact name) or one of its condensed phases (name+"(...)")?
          latent_cidx = 0
          latent_gidx = 0
          latent_phase_match = .False.
          if (latent.eq.1) then
            do i=1,nr_cond
              if (trim(spname).eq.trim(latent_condensates(i))) then
                cond_heatf_gas(i) = heatf
                cond_molmass_gas(i) = xm
                latent_gidx = i
                exit
              else if (index(spname,trim(latent_condensates(i))//'(')
     >                 .eq.1) then
                latent_cidx = i
                latent_phase_match = .True.
                exit
              endif
            enddo
          endif
C
          if (type.NE.0 .and. latent.ne.1) goto 3923 ! Done with the readin

C         nT>3 is rare but real further into nasa9.dat (e.g. S(L), W(cr))
C         -- xmoltha/xattha only have room for 3 intervals, so storage
C         below is bounds-guarded by i.le.3 instead of refusing to read
C         the whole entry (LATENT only ever needs interval 1 anyway).

          do i=1,nT
            read(8897, '(2(F11.3),I1,8(F5.1),F15.3)') tlow,tup,ncoeff,
     &                            ci(1),ci(2),ci(3),ci(4),ci(5),
     &                            ci(6),ci(7),dump, dH0
            read(8897, '(5(D16.8))') ai(1),ai(2),ai(3),ai(4),ai(5)
            read(8897, '(5(D16.8))') ai(6),ai(7),dump,b1,b2

            exp_mismatch = .False.
            do j=1,7
               if(abs(ci(j)-thexp(j)).GT. 0.1d0) then
                  exp_mismatch = .True.
                  exit
               endif
            end do
C           Entries using a reduced/non-standard polynomial basis (a
C           real, if uncommon, case further into nasa9.dat -- e.g.
C           P4O10(cr)) can't be stored in this fixed 7-term layout.
C           Skip just this interval's data rather than crash the whole
C           run over an entry that's very likely irrelevant anyway.
            if (exp_mismatch) go to 3924

C           LATENT: only the first interval's own [tlow,tup] is kept --
C           a condensed phase's heatf/molar-mass-adjacent entries don't
C           need the full multi-range polynomial, just where it's valid.
            if (latent_phase_match .and. i.eq.1 .and.
     >          cond_n_phases(latent_cidx).lt.n_phase_max) then
              cond_n_phases(latent_cidx) = cond_n_phases(latent_cidx)+1
              cond_heatf_phase(latent_cidx,
     >          cond_n_phases(latent_cidx)) = heatf
              cond_T_lo_phase(latent_cidx,
     >          cond_n_phases(latent_cidx)) = tlow
              cond_T_hi_phase(latent_cidx,
     >          cond_n_phases(latent_cidx)) = tup
              lp_ph(latent_cidx,cond_n_phases(latent_cidx),1:7)=ai(1:7)
              lp_ph(latent_cidx,cond_n_phases(latent_cidx),8)=b1
              lp_ph_ok(latent_cidx,cond_n_phases(latent_cidx))=1
            endif
C LATENT: gas-phase NASA9 intervals of a condensate, for H_gas(T) in L(T)
            if (latent_gidx.gt.0 .and. i.le.3) then
              lp_gas(latent_gidx,i,1:7)=ai(1:7)
              lp_gas(latent_gidx,i,8)=b1
              if (i.eq.1) lp_gas_tlim(latent_gidx,1)=tlow
              lp_gas_tlim(latent_gidx,i+1)=tup
              lp_gas_n(latent_gidx)=i
            endif

            if (species_found .and. i.le.3) then
                if (is_atom) then
                   xattha(ggindex,i,:)=ai(:)
                   if(i.eq.1) xatthTlim(ggindex,1)=tlow
                   xatthTlim(ggindex,i+1)=tup
                else
                   xmoltha(ggindex,i,:)=ai(:)
                   if(i.eq.1) xmolthTlim(ggindex,1)=tlow
                   xmolthTlim(ggindex,i+1)=tup
                end if
            end if
3924        continue
          end do
        end do rloop
3923    continue

        close(8897)
C        print*, N_matched

        if (latent.eq.1) then
          open(unit=253, file='latent_thermo_diag.dat',
     >      status='replace')
          do i=1,nr_cond
            write(253,*) 'Condensate: ', trim(latent_condensates(i))
            write(253,*) 'gas heatf [J/mol]: ', cond_heatf_gas(i)
            write(253,*) 'gas molar mass [g/mol]: ',
     >        cond_molmass_gas(i)
            write(253,*) 'n_phases found: ', cond_n_phases(i)
            do j=1,cond_n_phases(i)
              write(253,*) '  phase ',j,' heatf [J/mol]: ',
     >          cond_heatf_phase(i,j),' T_lo: ',cond_T_lo_phase(i,j),
     >          ' T_hi: ',cond_T_hi_phase(i,j)
            enddo
          enddo
          close(253)
        endif

        contains
        function upper(strIn) result(strOut)
        ! Adapted from http://www.star.le.ac.uk/~cgp/fortran.html (25 May 2012)
        ! Original author: Clive Page

        implicit none
  
        character(len=*), intent(in) :: strIn
        character(len=len(strIn)):: strOut
        integer :: i,j
  
        do i = 1, len(strIn)
              j = iachar(strIn(i:i))
              if (j>= iachar("a") .and. j<=iachar("z") ) then
                    strOut(i:i) = achar(iachar(strIn(i:i))-32)
              else
                    strOut(i:i) = strIn(i:i)
              end if
        end do
      end function upper

      end subroutine init_thermo

C
      SUBROUTINE INITJN(IOUTS)
      implicit real*8 (a-h,o-z)
      include 'parameter.inc'
C
      COMMON /UTPUT/IREAD,IWRIT
C
C INITJN INITIATES THE JON BLOCK FROM LUN 9
C
      ISAVE=IREAD
      IREAD=9              !unit=9 is jonabs.dat
      CALL INJON(IOUTS)
      IREAD=ISAVE
      RETURN
      END
C
      SUBROUTINE INJON(IOUTS)
      implicit real*8 (a-h,o-z)
      include 'parameter.inc'
C
C
C        THIS ROUTINE READS DATA NECESSARY FOR THE COMPUTATION OF IONIZATION
C        EQUILIBRIA ETC. (IN SUBR. JON).
C        1. NEL= THE NUMBER OF CHEMICAL ELEMENTS CONSIDERED.
C           A=   THE RATIO OF THE NUMBER OF HYDROGEN NUCLEI TO THE NUMBER OF
C                NUCLEI OF METALLIC ELEMENTS.
C           NMET=THE NUMBER OF METALLIC ELEMENTS IN THE LIST OF CHEMICAL
C                ELEMENTS CONSIDERED. THE LAST NMET ELEMENTS OF THE LIST ARE
C                CONSIDERED TO BE METALLIC, FOR THE CALCULATION OF THE
C                QUANTITY A (DEFINED ABOVE).
C        2. IEL  IS THE ARRAY WHICH WILL CONTAIN THE SYMBOLS FOR THE CHEMICAL
C                ELEMENTS CONSIDERED.
C           ABUND IS THE ARRAY WHICH WILL CONTAIN THE PREVAILING ABUNDANCES
C                THE CHEMICAL ELEMENTS CONSIDERED AT INPUT. THESE ABUNDANCES
C                ARE EXPRESSED ON A LOGARITHMIC SCALE (BASE 10) AND NEED NOT BE
C                NORMALIZED. THE ABUNDANCES ARE MODIFIED IN THIS SUBROUTINE
C                SO THAT THE RIGHT VALUE OF A (DEFINED ABOVE) IS OBTAINED.
C        3. AI   IS THE ARRAY WHICH WILL CONTAIN THE ATOMIC WEIGHTS OF THE
C                ELEMENTS CONSIDERED.
C        4. DATA FOR THE COMPUTATION OF THE PARTITION FUNCTIONS IS READ NEXT
C           NJ(I)= THE NUMBER OF STAGES OF IONIZATION CONSIDERED FOR ELEMENT I.
C         FOR EACH STAGE OF IONIZATION JA THE FOLLOWING QUANTITIES ARE READ
C           G0(JA)=THE STATISTICAL WEIGHT OF THE GROUND LEVEL,
C           NK(JA)=THE NUMBER OF ELECTRON CONFIGURATIONS CONSIDERED.
C         FOR EACH ELECTRON CONFIGURATION JB THE FOLLOWING QUANTITIES ARE READ
C           XION(JB)=THE IONIZATION ENERGY IN ELECTRON VOLTS,
C           G2(JB)=THE STATISTICAL WEIGHT (2L+1)*(2J+1)
C           XL(JB)=THE LOWEST QUANTUM NUMBER OF THE ASYMPTOTIC (HYDROGENIC) PART
C                OF THE PARTITION FUNCTION,
C           NL(JB)=THE NUMBER OF TERMS IN THE (APPROXIMATE) EXPRESSION FOR THE
C                'MIDDLE PART' OF THE PARTITION FUNCTION ('QPRIME').
C           ALFA IS AN ARRAY WHICH WILL CONTAIN THE 'STATISTICAL WEIGHTS' OF
C                THE (APPROXIMATE) EXPRESSIONS FOR THE 'MIDDLE PARTS' OF THE
C                PARTITION FUNCTIONS.
C           GAMMA IS AN ARRAY CONTAINING THE CORRESPONDING 'EXCITATION
C                POTENTIALS' (EXPRESSED IN ELECTRON VOLTS).
C         FOR THE METHOD USED SEE TRAVING ET AL., ABH. HAMB. VIII, I (1966).
C        5. ELEMENTS AND STAGES OF IONIZATION THAT SHOULD BE DISREGARDED ARE
C           INDICATED BY IELEM(I)=0 FOR ELEMENT I AND BY ION(I,J)=0 FOR
C           IONIZATION STAGE J. OTHERWISE INDICATORS SHOULD BE = 1.
C        6. NQFIX IS THE NUMBER OF PARTITION FUNCTIONS THAT SHOULD BE CONSTANT.
C                THE VALUES ARE READ INTO THE VECTOR PARCO AND AN INDICATION IS
C                MADE IN IQFIX.  IQFIX(I,J)=0 MEANS THAT THE PARTITION FUNCTION
C                FOR ELEMENT I, STAGE OF IONIZATION J, IS CONSIDERED TO BE
C                CONSTANT.
C           NQTEMP IS THE NUMBER OF PARTITION FUNCTIONS  THAT SHOULD BE
C                PRESSURE-INDEPENDENT AND INTERPOLATED IN T. VALUES OF FOUR
C                TEMPERATURES (TPARF, THE SAME FOR ALL ELEMENTS) AND
C                CORRESPONDING PARTITION FUNCTIONS (PARF) ARE READ. IQFIX(I,J)=1
C                MEANS THAT A PRESSURE-INDEPENDENT PARTITION FUNCTION FOR INTER-
C                POLATION IN T IS GIVEN.
C        7. IFISH IS A PARAMETER FOR THE CHOICE OF THE ASYMPTOTIC PARTITION 
C                FUNCTION. IFISH=0 MEANS THAT THE ASYMPTOTIC PART WILL BE EVALU-
C                ATED FOLLOWING BASCHEK ET AL., ABH. HAMB. VIII,26 (1966). IFISH
C                =1 MEANS THAT IT WILL BE EVALUATED FOLLOWING FISCHEL AN SPARKS
C                ASTROPHYS. J. 164, 356 (1971).
C        8. TMOLIM IS THE HIGHER TEMPERATURE LIMIT BEYOND WHICH MOLECULES WILL
C                NOT BE CONSIDERED
C
C        MOREOVER SOME INITIATING WORK IS DONE FOR SUBR. JON. UNLOGARITHMIC
C        ABUNDANCES ARE NORMALIZED ON HYDROGEN, XMY AND SUMH (DEFINED BELOW)
C        ARE COMPUTED AND SOME FURTHER QUANTITIES ARE EVALUATED AT THE END.
C        A DETAILED PRINTOUT IS GIVEN IF IOUTS IS EQUAL TO ONE. AFTER INJON
C        HAS BEEN CALLED ONCE, A NEW DETAILED PRINTOUT IS OBTAINED IF
C        INJON IS CALLED WITH IOUTS GREATER THAN ONE.
C
C        DIMENSIONS NECESSARY
C        ABUND(NEL),AI(NEL),ALFA(LMAX),ANJON(NEL,MAX(NJ)),FL2(5),F1Q(3),
C        GAMMA(LMAX),G0(JMAX),G2(KMAX),H(5),IEL(NEL),IELEM(NEL),
C        ION(NEL,MAX(NJ)),IQFIX(NEL,MAX(NJ)),JAMEM(NEL,MAX(NJ)),JBBEG(JMAX)
C        JCBEG(JMAX),NJ(NEL),NK(JMAX),NL(KMAX),PARCO(JMAX),PARF(4*JMAX),
C        PARPP(4),PARPT(4),PARQ(4*JMAX),PART(NEL,MAX(NJ)),SHXIJ(5),TPARF
C        XION(KMAX),XIONG(NEL,MAX(NJ)),XL(KMAX)
C        THE DIMENSIONS ARE LOWER LIMITS
C        JMAX IS THE TOTAL NUMBER OF STAGES OF IONIZATION, INCLUDING NEU
C             ATOMS.
C        KMAX IS THE TOTAL NUMBER OF ELECTRON CONFIGURATIONS.
C        LMAX IS THE TOTAL NUMBER OF TERMS IN THE (APPROXIMATE) EXPRESSI
C             FOR THE MIDDLE PART OF THE PARTITION FUNCTIONS ('QPRIME'),
C             ACCORDING TO TRAVING ET AL., CITED ABOVE.
C        NEL  IS THE NUMBER OF CHEMICAL ELEMENTS.
C        NJ(I) IS THE NUMBER OF STAGES OF IONIZATION, INCLUDING THE NEUT
C             STAGE, FOR ELEMENT I.
C
      DIMENSION AI(16),F1Q(3),F2Q(2),PARF(180),PARPP(4),PARPT(4)
      DIMENSION JAMEM(16,5)
      character*4 abcname
      INTEGER K_RADEQ
      REAL*8 convec_efficiency, convec_flux, convec_grad_excess,
     &  convec_velocity, geom_height
      COMMON/CI1/FL2(5),PARCO(45),PARQ(180),SHXIJ(5),TPARF(4),
     *XIONG(16,5),EEV,ENAMN(ndp),SUMH(ndp),XKBOL,NJ(16),IEL(16),
     *SUMM(ndp),NEL
      COMMON/CI9/AI
      COMMON/CI3/ALFA(300),GAMMA(300),G0(45),G2(80),XION(80),XL(80),
     *JBBEG(45),JCBEG(45),NK(45),NL(80),IFISH
      COMMON/CI4/ TMOLIM,IELEM(16),ION(16,5),MOLH
      COMMON/CI5/abmarcs(18,ndp),ANJON(18,5),H(5),PART(18,5),
     *DXI,F1,F2,F3,F4,F5,XKHM,XMH,XMY(ndp)
      COMMON/CI6/TP,IQFIX(16,5),NQTEMP
      COMMON/UTPUT/IREAD,IWRIT
      common /tsuji/ nattsuji,nmotsuji,parptsuji(500)
      INTEGER MOLH
      character head_elabund*100
      common/cabinit/abinit(natms),kelem(natms),nelem
      common /statec/ppr(ndp),ppt(ndp),pp(ndp),convec_efficiency(ndp),
     &  geom_height(ndp),convec_grad_excess(ndp),
     *  convec_velocity(ndp),convec_flux(ndp),ppe(ndp),tt(ndp),
     &    tauln(ndp),ro(ndp),
     * ntau,iter
      dimension mx_elm(18),sum(ndp),fakt(ndp)
      namelist /abundances/zscale
      data mx_elm /1, 2,6,7,8,10,11,12,13,14,16,19,20,23,25,27,21,17/
C                  H He C N O Ne Na Mg Al Si  S K Ca Cr Fe Ni Ti Cl
      character*3 aifix
      common /pefix/xionfix,aifix
      common/cabnames/abcname(natms)
      common /cisph/isph
      COMMON /CSTYR/K_RADEQ,NOCONV 
      COMMON /CG/GRAV,KONSG 
      common /CTEFF/TEFF,FLUX
      COMMON /TAUC/TAU(NDP),DTAULN(NDP),JTAU
      character*4 osnames(54)
C The 54 molecules we have absorption coefficients for (March 2026) are:
      data osnames /
     & 'C2  ','CAH ','CH  ','CN  ','CO  ','CO2 ','FEH ','H2O ','HCN ',
     & 'MGH ','NH  ','OH  ','SIH ','SIO ','TIH ','TIO ','CRH ','NO  ',
     & 'LIH ','VO  ','ZRO ','H2  ','C2H2','C3  ','ALCL','ALF ','ALH ',
     & 'ALO ','BEH ','CAF ','CH3F','CH4 ','CP  ','CS  ','H2CO','HCL ',
     & 'HNO3','KCL ','KF  ','LICL','LIF ','MGF ','NACL','NAF ','NAH ',
     & 'NH3 ','SN  ','PH3 ','PN  ','PO  ','PS  ','HS  ','SIS ','SO2 '/
      common /metal_Z/metal_z
C
C
        IF(IOUTS.GT.1) GO TO 25
C
C        READING OF THE ABUNDANCES AND THEI ASSOCIATED QUANTITIES
C        **** 1 ****

       NEL = 16
       A = 0.
       NMET = 0
C
C        **** 2 ****
C

      READ(IREAD,110)(IEL(I),I=1,NEL)    !the 16 element names H - Ni

C The abundances are now read from elabund.dat i gem_init, and can be
C adjusted collectively or individually in input ($abundances). The 
C 17 abundances usually read here from input file are brought into injon
C and other routines from gem_init by common CI5.
      open(unit=2,file='data/elabund.dat',status='old',readonly)
      read(2,299) head_elabund
299   format(A100)
      natmsact = 0
      do i=1,200
        read(2,*,iostat=io) kelem(i), abinit(i), abcname(i)
        if(io .ne. 0) exit
        natmsact = natmsact + 1
      end do
      nelem = i-1

      WRITE(7,283)
      if (isph==0) write(7,181)teff,log10(grav)
      if (isph==1) write(7,182)teff,log10(grav)
181   format('   Plane-parallel Cool-MARCS (=MSG) model for Teff =',
     &   f6.0,' K, log(g) =',f4.1)
182   format('   Spherical Cool-MARCS (=MSG) model for Teff =',
     &   f6.0,' log(g) =',f4.1)
      WRITE(7,284)
  283 FORMAT(1X,81('*'))
  284 FORMAT(1X,81('*')/)

      write(7,270) jtau,log10(tau(1)),log10(tau(jtau))
270   format('The model is computed in',i3,
     &  ' layers from log_10(tau_ross)=',f6.2,' to',f6.2)

      read(5,abundances)
      !BCE (10.02.23 - introducing metallicity changes)
      !adds to the abundances of all elements but H and He log(zscale).
      print*, "Metallicity is ", zscale, " time(s) solar."
      metal_z=zscale !write out metallicity for use in other routines, e.g. VIRGA
      write(7,'(1X,2A)') 'This model has the elemental abundances ',
     >  'of the general type ', trim(head_elabund)
      do i=1, nelem
      if (i>2) then
            abinit(i) = abinit(i) + log10(zscale)
      end if
      end do
      if (zscale.ne.1.0) write(7,298) nelem-2,zscale
298   format("but thereafter scaled the",I3,
     &" elements that were not H or He with a factor",1Pe9.2)
      write(7,297)
297   format("meaning that at a scale where epsilon(H) = log(H)=12,",
     &     " epsilon(elm) included:") 
      write(7,296)abinit(1),abinit(2),(abinit(l),l=6,8),
     &  (abinit(l),l=11,14),(abinit(l),l=19,22),abinit(25),abinit(35)
296   format(2f6.2,13f5.2)
      write(7,295) abcname(1),abcname(2),(abcname(l),l=6,8),
     &(abcname(l),l=11,14),(abcname(l),l=19,22),abcname(25),abcname(35)
295   format(2(2x,a4),x,13(x,a4))
      do i=1,18
          abmarcs(i,1:ntau) = abinit(mx_elm(i))
      end do
      
C
C        **** 3 ****
C
      READ(IREAD,102)(AI(I),I=1,NEL)      !the atomic weight 1.0,4.0,...,58.7

      NU=NEL
      SUM(1:ntau)=0.
      SUMM(1:ntau)=0.
      FAKT(1:ntau)=1.
C
C        THE ABUNDANCES ARE CONVERTED FROM A LOGARITHMIC SCALE TO A DIRECT
C        SCALE, AND ARE THEN NORMALIZED ON HYDROGEN. XMY=GRAMS OF STELLAR MATTER
C        /GRAMS OF HYDROGEN. SUMH=NUMBER OF OTHER NUCLEI/NUMBER OF HYDROGEN
C        NUCLEI.
C        SUMM=NUMBER OF NUCLEI OTHER THAN H, C, N, O / NUMBER OF HYDROGEN
C
      if(nmet.le.0) go to 22      !->which seems to be always the case
      nu=nel-nmet+1
      do i=nu,nel
            abmarcs(i,1:ntau)=10.**abmarcs(i,1:ntau) 
            sum(1:ntau)=abmarcs(i,1:ntau)+sum(1:ntau)
      end do
      abmarcs(17,1:ntau)=10.**abmarcs(17,1:ntau)
      abmarcs(18,1:ntau)=10.**abmarcs(18,1:ntau)
      fakt(1:ntau)=sum(1:ntau)*a/10.**abmarcs(1,1:ntau)
      nu=nu-1
   22 do i=1,nu
         abmarcs(i,1:ntau)=10.**abmarcs(i,1:ntau)*fakt(1:ntau)  !->fakt==1., so this is just sum abund
         sum(1:ntau)=sum(1:ntau)+abmarcs(i,1:ntau)
      end do
      abmarcs(17,1:ntau)=10.**abmarcs(17,1:ntau)
      abmarcs(18,1:ntau)=10.**abmarcs(18,1:ntau)
      xmy(1:ntau)=0.
      aha=abmarcs(1,1)
      do3 i=1,nel
      abmarcs(i,1:ntau)=abmarcs(i,1:ntau)/aha
      summ(1:ntau)=summ(1:ntau)+abmarcs(i,1:ntau)
    3 xmy(1:ntau)=xmy(1:ntau)+abmarcs(i,1:ntau)*ai(i)   !AI(I)=atomic weight, so XMY=#AU/H_nuclei
      abmarcs(17,1:ntau)=abmarcs(17,1:ntau)/aha
      abmarcs(18,1:ntau)=abmarcs(18,1:ntau)/aha

      xmy(1:ntau)=xmy(1:ntau)/ai(1)            !AI(1) = 1.008, so on AU scale.
      sumh(1:ntau)=sum(1:ntau)/aha-1.
      summ(1:ntau)=summ(1:ntau)-abmarcs(1,1:ntau)-abmarcs(3,1:ntau)-
     &  abmarcs(4,1:ntau)-abmarcs(5,1:ntau)
C
C        **** 4 ****
C
C        READING OF DATA FOR THE PARTITION FUNCTIONS.
C        FOR THE SYMBOLS, SEE ABOVE.
C        28/10/21 as of this date this is only relevant to obtain
c        data of relevant constants for absorption coefficients 
c        computation. The partition functions are no longer used.

      READ(IREAD,103)(NJ(I),I=1,NEL)
      JA=1
      JB=1
      JC1=1
      DO11 I=1,NEL

      NJP=NJ(I)
      DO11 J=1,NJP
      JAMEM(I,J)=JA
      JBBEG(JA)=JB
      JCBEG(JA)=JC1
C        JBBEG AND JCBEG ARE INDICATORS USED BY FUNCTION QTRAV
C
      READ(IREAD,104)G0(JA),NK(JA)
      NKP=NK(JA)

      IQFIX(I,J)=2
C        IQFIX(I,J)=2 MEANS THAT A 'FULL' PARTITION FUNCTION SHOULD BE
C        COMPUTED. THIS MAY BE CHANGED UNDER **** 7 ****.
C
      JA=JA+1
      DO11 K=1,NKP
      READ(IREAD,105)XION(JB),G2(JB),XL(JB),NL(JB)

      IF(K.GT.1)GO TO 9
      XIONG(I,J)=XION(JB)
C        XIONG IS THE IONIZATION ENERGY IN ELECTRON VOLTS FOR THE GROUND STATE,
C        USED IN THE COMPUTATION OF IONIZATION EQUILIBRIA IN SUBROUTINE JON.
      if(i.eq.12 .and. j.eq.1) then
            iafix = iel(12)
            xionfix = xiong(i,j)
      end if
1105  format('ionization of element 12:',a3,' was read to',f8.3,' eV')
1106  format('ionization of element 12:',a3,' jon uses ',f8.3,' eV')
C
    9 CONTINUE
      JC2=NL(JB)+JC1-1
      JBM=JB
      JB=JB+1
      IF(NL(JBM).LE.0)GO TO 10
      READ(IREAD,106)(GAMMA(L),ALFA(L),L=JC1,JC2)
   10 JC1=JC2+1
   11 CONTINUE
C
C        **** 5 ****
C
C        READING OF THE INDICATORS OF THE ELEMENTS AND THE STAGES OF IONIZATION
C        TO BE DISREGARDED.
      DO12 I=1,NEL
      NJP=NJ(I)
      READ(IREAD,107)IELEM(I),(ION(I,J),J=1,NJP)

   12 CONTINUE
C
C        **** 6 ****
C
C        SPECIFICATION OF THOSE PARTITION FUNCTIONS GIVEN AS CONSTANTS.
C        INDICATION IN IQFIX.
      READ(IREAD,103)NQFIX
      IF(NQFIX.LE.0)GO TO 15
   13 DO14 I=1,NQFIX
      READ(IREAD,109)I1,J1,PARCOP
      JA=JAMEM(I1,J1)
      PARCO(JA)=PARCOP
   14 IQFIX(I1,J1)=0
   15 CONTINUE

C
C        SPECIFICATION OF THOSE PARTITION FUNCTIONS TO BE INTERPOLATED IN T.
C        INDICATION IN IQFIX.
      READ(IREAD,103)NQTEMP
      IF(NQTEMP.EQ.0)GO TO 20
      READ(IREAD,101)TPARF
      DO17 I=1,NQTEMP
      READ(IREAD,109)I1,J1,(PARPP(K),K=1,4)
      IQFIX(I1,J1)=1
C
C        PREPARATION FOR INTERPOLATION OF PARTITION FUNCTIONS IN T (CONCLUDED
C        IN SUBROUTINE JON).
      DO16 K=1,3
   16 F1Q(K)=(PARPP(K+1)-PARPP(K))/(TPARF(K+1)-TPARF(K))
      DO161 K=1,2
  161 F2Q(K)=(F1Q(K+1)-F1Q(K))/(TPARF(K+2)-TPARF(K))
      F3Q=(F2Q(2)-F2Q(1))/(TPARF(4)-TPARF(1))
      PARPT(1)=PARPP(1)
      PARPT(2)=F1Q(1)
      PARPT(3)=F2Q(1)
      PARPT(4)=F3Q
      JA=JAMEM(I1,J1)
      DO17 K=1,4
      JK=(JA-1)*4+K
      PARQ(JK)=PARPT(K)
   17 PARF(JK)=PARPP(K)
C        PARQ IS IN COMMON/CI1/ AND IS USED IN SUBROUTINE JON. PARF IS JUST
C        USED BELOW.
C
   20 CONTINUE
C
C        **** 7, 8 ****
C
C        THE PARAMETERS IFISH AND TMOLIM. INITIATING WORK FOR SUBROUTINE JON.
C        WHEN MOLH IS GREATER THAN ZERO THE MOLECULAR FORMATION WILL BE
C        IN SUBR. MOLEQ (ONLY H2 AND H2+), ELSE MORE COMPLETE MOLECULAR
C        FORMATION WILL BE EVALUATED IN SUBR. MOL.
C        --> not H too, because it is an atom !!
C
      READ(IREAD,100)IFISH

C TMOLIM, MOLH are given in JONABS.DAT
C here is set : IREAD=9 --> = JONABS.DAT
C we seemingly use (2023) tmolim=15000.   and molh=0

      READ(IREAD,4528) TMOLIM,MOLH
 4528 FORMAT(F10.0,I5)

      DO21 J=1,5
      FLJ=J
      FL2(J)=31.321*FLJ*FLJ
   21 SHXIJ(J)=SQRT(13.595*FLJ)
C
C        EEV=THE ELECTRON VOLT (EXPRESSED IN TERMS OF ERGS)
C        XMH=THE MASS OF THE HYDROGEN ATOM (EXPRESSED IN GRAMS)
C        XKBOL=BOLTZMANN'S CONSTANT (EXPRESSED IN ERGS PER KELVIN
      EEV=1.602095E-12
      XMH=1.67339E-24
      XKBOL=1.38053E-16
      enamn(1:ntau)=eev/(xmh*xmy(1:ntau))
      TP=0.
C        TP IS THE TEMPERATURE AT THE 'PRECEDING' CALL OF JON.
C
C        
      DO33 I=1,NEL
      NJP=NJ(I)
   33 CONTINUE
      JA=1
      DO32 I=1,NEL
      NJP=NJ(I)
      DO32 J=1,NJP
      JP=J-1
      JK1=(JA-1)*4+1
      JK2=(JA-1)*4+4
   32 JA=JA+1

      IF(IOUTS.LE.0)GO TO 40
   25 CONTINUE

   40 CONTINUE

C
      IWRIT=ISAVE
C
      RETURN
C
  100 FORMAT(I10,F10.4,I10)
  101 FORMAT(6F10.4)
  102 FORMAT(6F10.4)
  103 FORMAT(12I5)
  104 FORMAT(F5.0,I5)
  105 FORMAT(F6.3,F4.0,F5.1,I5)
  106 FORMAT(4(F10.3,F10.4))
  107 FORMAT(I10,5I5)
  108 FORMAT(2F10.4)
  109 FORMAT(2I5,4F10.4)
  110 FORMAT(16A3)
      END
C
      SUBROUTINE INP3(X,Y,XINT,YINT)
      implicit real*8 (a-h,o-z)
C
C        NEWTONINTERPOLATION, TREPUNKTS
C        OBS *** INGEN SPAERR MOT EXTRAPOLATION *****
C
      DIMENSION X(3),Y(3),F1(2)
      DO1 K=1,2
    1 F1(K)=(Y(K+1)-Y(K))/(X(K+1)-X(K))
      F2=(F1(2)-F1(1))/(X(3)-X(1))
      YINT=Y(1)+(XINT-X(1))*F1(1)+(XINT-X(1))*(XINT-X(2))*F2
      RETURN
      END
C
      SUBROUTINE JON(T,PE,IEPRO,PG,RO,E,IOUTR)
      implicit real*8 (a-h,o-z)
C
C
C        THIS ROUTINE COMPUTES IONIZATION EQUILIBRIA FOR A GIVEN TEMPERATURE 
C        (T, EXPRESSED IN KELVIN) AND A GIVEN ELECTRON PRESSURE (PE, IN
C        DYNES PER CM2). THE FRACTIONS OF IONIZATION ARE PUT IN THE ANJON VECTOR
C        AND THE PARTITION FUNCTIONS ARE PUT IN PART. IF IEPRO IS GREATER THAN
C        ZERO, THE GAS PRESSURE (PG,IN DYNES PER CM2), DENSITY (RO, IN GRAMS
C        PER CM3) AND INNER ENERGY (E, IN ERGS PER GRAM) ARE ALSO EVALUATED.
C        N O T E . RADIATION PRESSURE IS NOT INCLUDED IN E.
C
C        THE ENERGIES OF IONIZATION ARE REDUCED BY DXI, FOLLOWING BASCHEK ET 
C        AL., ABH. HAMB. VIII, 26 EQ. (10). THESE REDUCTIONS ARE ALSO MADE IN
C        THE COMPUTATION OF E.
C        THE ENERGY OF DISSOCIATION FOR H- HAS BEEN REDUCED BY 2*DXI, FOLLOWING
C        TARAFDAR AND VARDYA, THIRD HARV. SMITHS. CONF., PAGE 143. THE FORMATION
C        OF MOLECULES IS CONSIDERED FOR T LESS THAN TMOLIM.
C
C        IF IOUTR IS GREATER THAN ZERO, A DETAILED PRINT-OUT WILL BE GIVEN.
C
C
C        THE FUNCTION  QTRAV AND SUBROUTINE MOLEQ ARE CALLED.
C        THEY CALL QAS AND MOLFYS RESPECTIVELY.
C
C        DIMENSIONS NECESSARY
C        A(5),DQ(4),F(MAX(NJ)),PFAK(MAX(NJ)),RFAK(JMAX)
C        DIMENSIONS OF ARRAYS IN COMMONS /CI1/,/CI4/,/CI5/ AND /CI6/ ARE
C        COMMENTED ON IN SUBROUTINE INJON.
C        JMAX IS THE TOTAL NUMBER OF STAGES OF IONIZATION, INCLUDING NEUTRAL
C             ATOMS.
C        NJ(I) IS THE NUMBER OF STAGES OF IONIZATION, INCLUDING THE NEUTRAL
C             STAGE, FOR ELEMENT I.
C
C
      include 'parameter.inc'
      character atnames*2, molnames*8
C
      DIMENSION DQ(4),F(5),PFAK(5),RFAK(45)
      COMMON/CI1/FL2(5),PARCO(45),PARQ(180),SHXIJ(5),TPARF(4),
     *XIONG(16,5),EEV,ENAMN(ndp),SUMH(ndp),XKBOL,NJ(16),IEL(16),
     *SUMM(ndp),NEL
      COMMON/CI4/ TMOLIM,IELEM(16),ION(16,5),MOLH
      COMMON/CI5/abmarcs(18,ndp),ANJON(18,5),H(5),PART(18,5),
     *DXI,F1,F2,F3,F4,F5,XKHM,XMH,XMY(ndp)
      COMMON/CI6/TP,IQFIX(16,5),NQTEMP
      COMMON/CI7/A(5),PFISH,ITP
      COMMON/UTPUT/IREAD,IWRIT
      COMMON/RABELL/XXRHO(NDP),XYRHO
      COMMON/CI8/YYPG,YYRHO,YYE
      COMMON/CMOL1/EH,FE,FH,FHE,FC,FCE,FN,FNE,FO,FOE,FK,FKE,FS,FSE
     *             ,FT,FTE
      COMMON/CMOL2/PK(33),NMOL
      COMMON/CARC3/F1P,F3P,F4P,F5P,HNIC,PRESMO(33)
      common /fullequilibrium/ partryck(ndp,maxmol),
     & xmettryck(ndp,maxmet),xiontryck(ndp,maxmet),partpx(ndp,0:maxmol),
     &  partpp(ndp,0:maxmol)
C      common /fullequilibrium/ partryck(ndp,maxmol),
C     &  xmettryck(ndp,maxmet),xiontryck(ndp,maxmet)
      COMMON/CPHYDRO/PHYDRO
      common /cg/grav,konsg /cteff/teff,flux
      COMMON /CMETPE/ PPEL(NDP), METPE
      COMMON /CMOLRAT/ FOLD(NDP,8),MOLOLD,KL
      COMMON /PJONINF/ P_MOL(NDP), P_NEU_HCNO(NDP), P_ION_HCNO(NDP),
     & P_NEU_HE(NDP),P_ION_HE(NDP), P_NON_HHECNO(NDP), PG_JON(NDP), 
     & HN_JON(NDP), RO_JON(NDP), P6_JON(NDP)
      common /ggchempp/ppallat(ndp,22),ppallmol(ndp,543)
     >                ,rhonallat(ndp,22),rhonallmol(ndp,543)
     >                ,gg_partpp(ndp,400)
     >                ,ppat(22),ppmol(543)
     >                ,idmarcspres(32),idggchempres(32)
     >                ,idmarcspart(75),idggchempart(75)
     >                ,atnames(22),molnames(543),molnames2(75)
      
        INTEGER MOLH      

C      REAL PHYDRO
C        STATEMENT FUNCTION FOR 10.**
      EXP10(X)=EXP(2.302585*X)

CC     NOTE FOR PLANETS:     ! ADS, 31.07.2023
C      IF METPE=2 JON will use a simplified saha equation, which
C      results in a physically wrong electron pressure-pressure relation.
C      The physical electron pressure is the one from ggchem. The electron pressure
C      in solve is only useful for convergence of the model and SHALL NEVER BE USED ELSEWHERE
C
      ITP=1
C
C        IS T=THE TEMPERATURE OF THE PRECEDING CALL
      IF(ABS((T-TP)/T).LT.1.E-8)GO TO 53
   51 ITP=0
C
C        SOME QUANTITIES, ONLY DEPENDENT ON T
      TETA=5040./T
      TETA25=1.202D9/(TETA*TETA*SQRT(TETA))
      DO52 J=1,5
   52 A(J)=FL2(J)*TETA
C
      
      IF(NQTEMP.EQ.0)GO TO 53
C
C        PREPARATION FOR INTERPOLATION OF PARTITION FUNCTIONS IN T
      DQ(1)=1.
      DQ(2)=T-TPARF(1)
      DQ(3)=DQ(2)*(T-TPARF(2))
      DQ(4)=DQ(3)*(T-TPARF(3))
C
C        SOME QUANTITIES ALSO DEPENDENT ON PE
C        THE PFAK FACTORS ARE USED IN THE SAHA EQUATION. H(J) IS THE
C        QUANTUM NUMBER OF THE CUT OF THE PARTITION FUNCTIONS (ACCORDING
C        TO BASCHEK ET AL., CITED ABOVE) FOR J-1 TIMES IONIZED ATOMS. H IS
C        USED IN QAS.
C
C        XNEL= THE ELECTRON (NUMBER) DENSITY (PER CM3)
C        PFISH= P(FISCHEL AND SPARKS, ASTROPHYS. J. 164, 359 (1971)) IS USED IN
C        FUNCTION QAS.
C
   53 DXI=4.98E-4*TETA*SQRT(PE)
      DUM=TETA25/PE
      DIM=EXP10(DXI*TETA)
      PFAK(1)=DIM*DUM
      SQDXI=1./SQRT(DXI)
      H(1)=SHXIJ(1)*SQDXI
      DO54 J=2,5
      PFAK(J)=PFAK(J-1)*DIM
   54 H(J)=SHXIJ(J)*SQDXI
      XNEL=PE/(XKBOL*T)
      PFISH=4.2E3/XNEL**0.166666667
C
C        PARTITION FUNCTIONS AND IONIZATION EQUILIBRIA
C
      XNECNO=0.
      XNENH=0.
      EJON=0.
      JA=1

C     ADS: initialize calculation of pg-pe relation in simplified saha equation
      xpgpesumup = 0.0d0
      xpgpesumdown = 0.0d0
C
C        BEGINNING OF LOOP OVER ELEMENTS ('THE I-LOOP').
      DO24 I=1,NEL
      NJP=NJ(I)
C
C        SHOULD ELEMENT NO. I BE CONSIDERED
      IF(IELEM(I).GT.0)GO TO 9
      DO 55 J=1,NJP
      ANJON(I,J)=0.
      PART(I,J)=0.
   55 CONTINUE
      GO TO 23
C
C        BEGINNING OF LOOP OVER STAGES OF IONIZATION ('THE J-LOOP')
    9 DO19 J=1,NJP
      JM1=J-1

C
C        SHOULD STAGE OF IONIZATION NO. J BE CONSIDERED
      IF(ION(I,J).GT.0)GO TO 10
      ANJON(I,J)=0.
      PART(I,J)=0.
      GO TO 18
C
C        WHICH KIND OF PARTITION FUNCTION SHOULD BE COMPUTED

   10 IF(IQFIX(I,J)-1)14,11,13
   11 IF(T.LT.TPARF(1).OR.T.GT.TPARF(4))GO TO 13
      PARTP=PART(I,J)
      IF(ITP.GT.0)GO TO 15
C
C        PARTITION FUNCTIONS TO BE INTERPOLATED IN T
c      print *, "in interpolation of pf"
      JPARF=(JA-1)*4+1
      PARTP=0.
      DO12 IP=1,4
      PARTP=PARTP+PARQ(JPARF)*DQ(IP)
   12 JPARF=JPARF+1
      GO TO 15
C
C        PARTITION FUNCTIONS FOLLOWING TRAVING ET AL., ABH. HAMB. VIII,1 (1966)
  
   13 PARTP=QTRAV(TETA,H(J),J,JA)
      GO TO 15
C
C        THE PARTITION FUNCTION IS CONSTANT
   14  PARTP=PARCO(JA)
c      print *, "constant partition function"
   15 PART(I,J)=PARTP
C
C        IONIZATION EQUILIBRIA AND TOTAL NUMBER OF ELECTRONS
C
      IF(J.LE.1)GO TO 19
      IF(ITP.GT.0)GO TO 17
      RFAK(JA)=EXP10(-XIONG(I,JM1)*TETA)
   17 F(JM1)=PFAK(JM1)*RFAK(JA)*PARTP/PART(I,J-1)
      GO TO 19
   18 IF(J.GT.1)F(JM1)=0.
   19 JA=JA+1
C        END OF 'THE J-LOOP'
C
C     ADS: start here with code for planets, warning we are in loop of elements here
C     FOLLOWING GRAYS book, p.165  here

      IF(METPE.EQ.2) THEN 
        xphi = TETA25*PART(I,2)/PART(I,1)*EXP10(-TETA*XIONG(I,1)) 
        xmultfactor = (xphi/PE)/(1.0d0+xphi/PE)
        xpgpesumdown = xpgpesumdown + abmarcs(I,kl)*xmultfactor
        xpgpesumup = xpgpesumup + abmarcs(I,kl)*(1.0d0+xmultfactor)
      ENDIF

      FIL=1.
      DO20 J=2,NJP
      LL=NJP-J+1
   20 FIL=1.+F(LL)*FIL
      
      ANJON(I,1)=1./FIL
      XNEN=0.
      DO21 J=2,NJP
      JM1=J-1
      ANJON(I,J)=ANJON(I,JM1)*F(JM1)
      IF(I.LE.1)GO TO 24
      FLJM1=JM1
   21 XNEN=ANJON(I,J)*FLJM1+XNEN
      IF(I.GT.2.AND.I.LT.6) XNECNO=XNECNO+XNEN*abmarcs(I,kl)
      XNENH=XNEN*abmarcs(I,kl)+XNENH
C        XNENH=NUMBER OF ELECTRONS FROM ELEMENTS OTHER THAN HYDROGEN (Q IN
C        MIHALAS, METH. COMP. PHYS. 7, 1 (1967), EQ. (35))
C        XNECNO=NUMBER OF ELECTRONS FROM ELEMENTS OTHER THAN H, C, N, O
C        COMPUTATION OF THE ENERGY OF IONIZATION (EJON). HYDROGEN IS NOT
C        INCLUDED.
C
      XERG=0.
C        XERG= THE ENERGY OF IONIZATION PER ATOM (IN ELECTRON VOLTS)
C
      DO22 J=2,NJP
      JM1=J-1
      FLJM1=JM1
   22 XERG=ANJON(I,J)*(XIONG(I,JM1)-DXI*FLJM1)+XERG
      EJON=XERG*abmarcs(I,kl)+EJON
      GO TO 24
   23 JA=JA+NJP
   24 CONTINUE
C        END OF 'THE I-LOOP'
C
C
      XNECNO=XNENH-XNECNO
C now xnecno is all that is not from H, C, N, O.
      TP=T
      IF(IEPRO.LE.0)GO TO 71
C
C        COMP. OF PRESSURE, DENSITY AND INNER ENERGY
C
      XIH=XIONG(1,1)-DXI
      XIHM=0.747-2.*DXI
C        XIH AND XIHM ARE THE ENERGIES OF IONIZATION FOR H AND H- RESPECTIVELY
C        (IN ELECTRON VOLTS).
C
      XKHM=TETA25*2.*EXP10(-TETA*XIHM)
C        XKHM = THE 'DISSOCIATION CONSTANT' FOR H-.
C
      HJONH=ANJON(1,2)/ANJON(1,1)
C

C     ADS: We use a simplified saha equation for planets, when we use metpe=2, better for convergence
      IF(METPE.EQ.2 .and. t.le.2000.0) then
2421  format('teff,t,pe,ppel,pg = ',2f8.1,3e12.3)   
      GO TO 421
      end if
C     JUMP to no molecules, when temperature is highre than tmolim      
      IF(T.GT.TMOLIM)GO TO 42
      IF(MOLH.LE.0) GO TO 45


*********
C
C => if MOLH < or = 0 than is MOLEQ allways " overjumped " ( !! )
C                     and a more complete moleculare formation will
C                     be evaluated in MOL
C => if MOLH > 0  then only MOLEQ is supposed to work and only the 
C           (= 1) moleculare formation of H2 and H2+ is considered 
C                 ( => total hydrogen pressure [H, H2, H2+] 
C                   => possibility to use only Tsujis eqilibrium routines EQMOL,
C                      called in TEST_TSUJI )
*********
C
C        FORMATION OF MOLECULES. ONLY H2 AND H2+
      
   41 PRINT *, "moleq is called"
       CALL MOLEQ(T,PE,HJONH,XIH,XKHM,XIHM,XNENH,F1,F2,F3,F4,F5,FE,FSUM,
     *   EH)

*
* F1 = N(HI)/N(H)   ==> F1P = P(HI)
* F2 = N(HII)/N(H)  ==> F2P = P(HII)
* F3 = N(H-)/N(H)   ==> F3P = P(H-)
* F4 = N(H2+)/N(H)  ==> F4P = P(H2+)
* F5 = N(H2)/N(H)   ==> F5P = P(H2)
*

      FEPE=PE/FE
      F1P=F1*FEPE
      F3P=F3*FEPE
      F4P=F4*FEPE
      F5P=F5*FEPE
      PHYDRO=FSUM*PE/FE
      GO TO 43
C        FORMATION OF MOLECULES COMPOSED OF H,C,N,O
   45 IF(ANJON(3,1).LE.0..OR.ANJON(4,1).LE.0..OR.ANJON(5,1).LE.0.)
     * GOTO 41
*      print*,' now I am in MOL ,  jumped over MOLEQ'
      HJONC=ANJON(3,2)/ANJON(3,1)
      HJONN=ANJON(4,2)/ANJON(4,1)
      HJONO=ANJON(5,2)/ANJON(5,1)
      ABUC=abmarcs(3,kl)/abmarcs(1,kl)
      ABUN=abmarcs(4,kl)/abmarcs(1,kl)
      ABUO=abmarcs(5,kl)/abmarcs(1,kl)

      CALL MOL(T,PE,HJONH,HJONC,HJONN,HJONO,ABUC,ABUO,ABUN,XIH,XKHM,XIHM
     *,XNECNO,F1,F2,F3,F4,F5)

      SUMPMO=0.
      PRESMO(1)=FHE*PK(1)
      PRESMO(2)=FHE*FHE*PK(2)
      PRESMO(3)=FHE*FHE*HJONH*PK(3)
      PRESMO(4)=FHE*FHE*FOE*PK(4)
      PRESMO(5)=FHE*FOE*PK(5)
      PRESMO(6)=FHE*FCE*PK(6)
      PRESMO(7)=FCE*FOE*PK(7)
      PRESMO(8)=FCE*FNE*PK(8)
      PRESMO(9)=FCE*FCE*PK(9)
      PRESMO(10)=FNE*FNE*PK(10)
      PRESMO(11)=FOE*FOE*PK(11)
      PRESMO(12)=FNE*FOE*PK(12)
      PRESMO(13)=FNE*FHE*PK(13)
      PRESMO(14)=FCE*FCE*FHE*FHE*PK(14)
      PRESMO(15)=FHE*FCE*FNE*PK(15)
      PRESMO(16)=FCE*FCE*FHE*PK(16)
      PRESMO(17)=0.0
      PRESMO(18)=FHE*FSE*PK(18)
      PRESMO(19)=FKE*FHE*PK(19)
      PRESMO(20)=FCE*FCE*FCE*FHE*PK(20)
      PRESMO(21)=FCE*FCE*FCE*PK(21)
      PRESMO(22)=FCE*FSE*PK(22)
      PRESMO(23)=FKE*FCE*PK(23)
      PRESMO(24)=FKE*FCE*FCE*PK(24)
      PRESMO(25)=FNE*FSE*PK(25)
      PRESMO(26)=FKE*FNE*PK(26)
      PRESMO(27)=FKE*FOE*PK(27)
      PRESMO(28)=FSE*FOE*PK(28)
      PRESMO(29)=FSE*FSE*PK(29)
      PRESMO(30)=FKE*FSE*PK(30)
      PRESMO(31)=FTE*FOE*PK(31)
      PRESMO(32)=FTE*FOE*FOE*PK(32)
      PRESMO(33)=FTE*FCE*FCE*PK(33)
      DO 30 I=1,NMOL
      PRESMO(I)=PRESMO(I)*PE
   30 SUMPMO=SUMPMO+PRESMO(I)
      
C SUMPMO = sum partial pressures [dyn/cm2] of all molecules
C SUMPA = sum partial pressures of neutral atoms H,C,N,O not in molecules
C SUMPI = sum partial pressure from ionized H,C,N,O
C SUMM=SUMM-ABUND(1)-ABUND(3)-ABUND(4)-ABUND(5) in INJON is number
C of nuclei other than H,C,N,O per H atom (abund are normalized to abund(1) ).
C PE/FE = ro*k_boltz*T/(XMY*XMH) = conversion from #atoms/#H to P[dyn/cm3]
C PE*SUMM/FE = sum partial pressures from all nuclei not HCNO.

      SUMPA=PE*(FHE+FCE+FNE+FOE)
      SUMPI=PE*(FHE*HJONH+FCE*HJONC+FNE*HJONN+FOE*HJONO)
      HNIC=PE*FHE
      HPNIC=HNIC*HJONH
      PG=PE+SUMPMO+SUMPA+SUMPI+PE*SUMM(kl)/FE
      P_MOL(KL) = SUMPMO
      P_NEU_HCNO(KL) = SUMPA
      P_ION_HCNO(KL) = SUMPI
      P_NEU_HE(KL) = 
     &   PE*abmarcs(1,kl)*abmarcs(2,kl)/FE*ANJON(2,1)
      P_ION_HE(KL) = 
     &   PE*abmarcs(1,kl)*abmarcs(2,kl)/FE*ANJON(2,2)
      PHE = P_ION_HE(KL) + P_NEU_HE(KL)
      P_NON_HHECNO(KL) = PE*SUMM(kl)/FE-PHE
      PG_JON(KL) = PG
      HN_JON(KL) = 1./(XMH*XMY(kl))
      P6_JON(KL) = HNIC+0.42*PHE+0.85*PRESMO(2)
      GOTO 46
C
C     NO MOLECULES (high temperature)
   42 CONTINUE
      F2=ANJON(1,2)
      FE=XNENH+F2
      F1=ANJON(1,1)
      F3=0.
      F4=0.
      F5=0.
      FSUM=1.
      EH=-XIH*F1

      GOTO 43

  421 CONTINUE
C     planet (metpe=2, fake electron pressure)
C     Warning: at low temperature, we use a superficial/simplified saha relation for the pe-pg relation
      F1 = ANJON(1,1)
      F2 = 0.0d0
      F3 = 0.0d0
      F4 = 0.0d0
      F5 = 0.0d0
C This relation will be calculated:      
C PG = PE + PE*FSUM/FE + PE*SUMH/FE   ( = line 43 )      
C but we have pg = pgpesumup/pgpesumdown * pe
C setup FE so that equations match:
      FSUM=0.0d0
      FE = SUMH(kl)/(xpgpesumup/xpgpesumdown+1.0d0)
      EH=-XIH*F1

      PG = xpgpesumup/xpgpesumdown * PE

**********
C
C ==>
C
C PG = PE + PE*FSUM/FE + PE*SUMH/FE   ( = line 43 )
C    = PE + PHYDRO + PE*SUMH/FE
C
C SUMH = number of other nuclei / number of hydrogen nuclei
C   FE = PE/PH   with PH = NH*kT ( NH number of hydrogen nuclei per cm3 )
C   => FE = number of other nuclei * kT
C         = ficticious pressure of the other nuclei, except hydrogen and e-
C
C   => PE*SUMH/FE = gaspressure contributed by all the atomic species
C
C   PHYGRO = P(HI) + P(HII) + P(H-) + P(H2+) + P(H2) 
C          = P(H)  + P(H+)  + P(H-) + P(H2+) + P(H2)
C 
**********

 43   CONTINUE 

46    continue
C
      RO=PE*XMY(kl)*(XMH/XKBOL)/(FE*T)
      IF (MOLH.eq.1) THEN

       PG=PE*(1.+(FSUM+SUMH(kl))/FE)
           XNHE = abmarcs(2,kl) / (XMH*XMY(kl))
           PHE = ro * 1.38053e-16 * T * XNHE
       P6_JON(KL) = xmettryck(kl,1)+0.42*PHE+0.85*partryck(kl,2)
      
      P_NEU_HE(KL) = PE*abmarcs(1,kl)*abmarcs(2,kl)/FE*ANJON(2,1)/
     &  (ANJON(2,1)+ANJON(2,2))
      P_ION_HE(KL) = PE*abmarcs(1,kl)*abmarcs(2,kl)/FE*ANJON(2,2)/
     &  (ANJON(2,1)+ANJON(2,2))
      PHE = P_ION_HE(KL) + P_NEU_HE(KL)
      PG_JON(KL) = PG
      HN_JON(KL) = 1./(XMH*XMY(kl)) 
      ENDIF

      XYRHO=RO
      E=1.5*PG/RO+(EH+EJON)*ENAMN(kl)
      YYPG=PG
      YYRHO=RO
      YYE=E
      RO_JON(KL) = RO
C partial pressure of He is put into presmo(17)
        XNHE = abmarcs(2,kl) / (XMH*XMY(kl)) 
        PRESMO(17) = 1.38053d-16 * T * XNHE * RO



      IF(IOUTR.LE.0)GO TO 71
C
C        **** PRINT-OUT ****
C
* iwrit = 6 = mxms7.out
      WRITE(IWRIT,204)T,PE,PG,RO,E
      WRITE(IWRIT,201)
      WRITE(IWRIT,202)
      DO93 I=1,NEL
      NJP=NJ(I)
      WRITE(IWRIT,203)IEL(I),abmarcs(I,1),(ANJON(I,J),J=1,NJP)
      WRITE(IWRIT,207)(PART(I,J),J=1,NJP)
   93 CONTINUE
      IF(T.GT.TMOLIM)GO TO 44
      IF(MOLH.LE.0)GOTO 47
      WRITE(IWRIT,205)F1P,F3P,F5P,F4P
      GO TO 71
   47 CONTINUE

***************18.12.94 Ch.H

      WRITE(IWRIT,209) xmettryck(kl,1),(partryck(kl,I),I=1,2),
     &  (PARTRYCK(kl,I),I=4,13)

************************

      GOTO 71
   44 WRITE(IWRIT,206)
C
   71 CONTINUE
c
c      print*,'end of jon. fo,fe,foe ',fo,fe,foe
c
      RETURN
  201 FORMAT(1H0,'ELEMENT  ABUNDANCE  IONIZATION FRACTIONS',17X,
     *'PARTITION FUNCTIONS')
  202 FORMAT(1H ,23X,1HI,7X,2HII,6X,3HIII,5X,2HIV,12X,1HI,9X,2HII,8X,
     *3HIII,7X,2HIV)
  203 FORMAT(6H      ,A2,E12.4,4F8.4)
  204 FORMAT(3H0T=,F7.1,5X,3HPE=,E12.4,5X,3HPG=,E12.4,5X,3HRO=,E12.4,
     *5X,2HE=,E12.4)
  205 FORMAT(1H0,'PARTIAL PRESSURES'/4X,'H',8X,'H-',7X,'H2',7X,'H2+'/1X,
     *4(1PE9.2))
  206 FORMAT(1H0,'NO MOLECULES CONSIDERED IN MARCS-ROUTINES -- ', 
     *' Tsuji routine for molecules used')
  207 FORMAT(1H+,56X,4E10.3) 
  208 FORMAT(1H0,'PARTIAL PRESSURES'/4X,'H',8X,'H-',7X,'H2',7X,'H2+',6X,
     *'H2O',6X,'OH',7X,'CH',7X,'CO',7X,'CN',7X,'C2',7X,'N2',7X,'O2',7X,
     *'NO',7X,'NH'/1X,14(1PE9.2))
 209  FORMAT(1HO,'PARTIAL PRESSURES'/4X,'H',8X,'H-',7X,'H2',6X,
     *'H2O',6X,'OH',7X,'CH',7X,'CO',7X,'CN',7X,'C2',7X,'N2',7X,'O2',7X,
     *'NO',7X,'NH'/1X,13(1PE9.2))
      END
C
      SUBROUTINE KAP5(T,PE,ABSK,nlayer)
      implicit real*8 (a-h,o-z)
C
      COMMON /CXLSET/XL(200,10),NSET,NL(10)
C
C COMPUTE KAPPA(5000.). 73.10.17 *NORD*.
      CALL ABSKO(1,1,T,PE,1,NL(1)+1,ABSK,SPRID,nlayer)
      
      RETURN
      END
C
      SUBROUTINE LISTMO(MO,IARCH,ISPH)
      implicit real*8 (a-h,o-z)
C
C        THIS ROUTINE READS AND PRINTS A MODEL IN A READABLE FORMAT
C        AFTER IT HAS BEEN STORED ON FORTRAN UNIT IARCH.
C
      include 'parameter.inc'
      DIMENSION TKORRM(NDP),FCORR(NDP),TAU(NDP),TAUS(NDP),
     *PE(NDP),PG(NDP),PRAD(NDP),PTURB(NDP),XKAPR(NDP),RO(NDP),
     *CP(NDP),CV(NDP),AGRAD(NDP),Q(NDP),U(NDP),V(NDP),ANCONV(NDP),
     *PRESMO(33,NDP),FCONV(NDP),RR(NDP),EMU(NDP),HNIC(NDP)
     *,NJ(16),XLR(MAXWLSET),IEL(16),PROV(20,MAXWLSET),PALL(NDP)
     *,ABSKA(MAXWLSET),SPRIDA(MAXWLSET),XLB(500),PEP(16)
     *,ABNAME(30),SOURCE(30),ABSKTR(NDP),SPRTR(NDP)
C     *,ABNAME(30),SOURCE(30),ABSKTR(NDP),SPRTR(NDP),DUMMY(11*NDP+2)
      DIMENSION W(500),UW(12),BW(21),VW(25),SUMPMOL(NDP)
      dimension xdp(8),kdp(8)
C      REAL*8 ROSSO,PTAUO
      INTEGER K_RADEQ
      REAL*8 convec_efficiency, convec_flux, convec_grad_excess,
     &  convec_velocity, geom_height
      COMMON /CVAAGL/XLB,W,NLAM
      COMMON /CARC2/T(NDP),FC(NDP),FLUXME(NWL),TAU5(NDP),INORD
      CHARACTER*10 DAG,KLOCK
      CHARACTER*8 ABNAME,SOURCE
      DIMENSION WAVFLX(10)
      COMMON /COPINF/ SUMOP(maxosmol,NDP),SUMKAP(maxosmol,NDP)
      COMMON /UTPUT/IREAD,IWRIT
C PTOT-WRITEBACK-FIX: krome_ptot_out is only meaningful when krome
C actually ran (OSTABLOOK sets it to the ptot krome divided by) -- makes
C the species abundances written alongside it (from krome's num_den)
C consistent with the pressure krome actually used, instead of the
C later, fully-T-corrected PG that can differ by up to ~25% at depth.
      real*8 :: krome_ptot_out
      common /krome_ptot_out/ krome_ptot_out(ndp)
      COMMON/CI5/abmarcs(18,ndp),ANJON(18,5),H(5),PART(18,5),
     * DXI,F1,F2,F3,F4,F5,XKHM,XMH,XMY(ndp)
      COMMON /CLEVETAT/GEFF(NDP),PPRG(NDP),AMLOSS
      COMMON /CLEVPRINT/ PRJ2(NDP),masslinf
      CHARACTER MOLNAME*4,OSFIL*60,SAMPLING*3
      COMMON /COSLIST/ WNB(25),WNSTEP(25),WNEND,INTVOS
      COMMON/COS/WNOS(NWL),CONOS(NDP,NWL),WLOS(NWL),WLSTEP(NWL)
     *    ,KOS_STEP,NWTOT,NOSMOL,NEWOSATOM,NEWOSATOMLIST
     *    ,nchrom,OSFIL(maxosmol),MOLNAME(maxosmol),SAMPLING
      COMMON/COSWR/osresl,losresl,listwn
C      COMMON/COPPR/oppr(15,3,120,3),jvxmax,itxmax  !15mol,10dpt,100wn
C      COMMON/COPPRR/xconop(120,10),xlineop(120,10)    !100wn,10dpt
      COMMON /Cspec/spec(nwl,3),ispec
      COMMON /MASSE/RELM
      COMMON /CLIN/lin_cia
      COMMON /CNEWC3 /NEWC3
      COMMON /CG/GRAV,KONSG
      COMMON /CSTYR/K_RADEQ,NOCONV
      common /cirinp/steff,reflect,f_irrad,h_irrad,
     > wlambda,bstar,spectrum_scale,irrinp,irrin,input_star_spec
      common /irradcs/Pstar(ndp),rstar, semimajor,tbottom         !irrin=1~comp.irrad,steff=rad*
      COMMON /CXMAX/XMAX /CTAUM/TAUM
      COMMON /MIXC/PALFA,PBETA,PNY,PY /CVFIX/VFIX                          
      COMMON /CPOLY/FACPLY,MOLTSUJI
      COMMON /CROSSOS/ ROSSO(NDP),PTAUO(NDP)
      DATA UW/0.145,0.436,0.910,1.385,1.843,2.126,2.305,2.241,1.270,
     *0.360,0.128,0.028/,BW/0.003,0.026,0.179,0.612,1.903,2.615,2.912,
     *3.005,2.990,2.876,2.681,2.388,2.058,1.725,1.416,1.135,0.840,0.568,
     *0.318,0.126,0.019/,VW/0.006,0.077,0.434,1.455,2.207,2.703,2.872,
     *2.738,2.505,2.219,1.890,1.567,1.233,0.918,0.680,0.474,0.312,0.200,
     *0.132,0.096,0.069,0.053,0.037,0.022,0.012/
      common /fullequilibrium/ partryck(ndp,maxmol),
     &  xmettryck(ndp,maxmet),xiontryck(ndp,maxmet),partp(ndp,0:maxmol),
     &  partpp(ndp,0:maxmol)
      common /tsuji/ nattsuji,nmotsuji,parptsuji(500)
      COMMON/COPsum/ SSUM(NDP),XSUM(NDP),CONSUM(NDP)
      COMMON/CI4/ TMOLIM, IELEM(16), ION(16,5), MOLH
      COMMON /ROSSC/CXKAPR(NDP),CROSS(NDP)
      COMMON /COSEXP/ LOPS,NOPS
      DATA A,B/.34785485,.65214515/
      COMMON /PJONINF/ P_MOL(NDP), P_NEU_HCNO(NDP), P_ION_HCNO(NDP),
     & P_NEU_HE(NDP),P_ION_HE(NDP), P_NON_HHECNO(NDP), PG_JON(NDP), 
     & HN_JON(NDP), RO_JON(NDP), P6_JON(NDP)
      COMMON /CKMOL/KMOL(MAXOSMOL)   !connects OS-molecule with presmo-index
      data xdp / -5., -4., -3., -2., -1., 0., 1., 2./
      character*5 name_mol, name_listmo
      COMMON /CMOLNAME/NAME_MOL(maxmol),NAME_LISTMO(maxmol)
      COMMON /STATEC/PPR(NDP),PPT(NDP),PP(NDP),convec_efficiency(NDP),
     &  geom_height(NDP),convec_grad_excess(NDP),
     &convec_velocity(NDP),convec_flux(NDP),PPE(NDP),TT(NDP),TAULN(NDP),
     &  RO_ST(NDP),
     * NTAU,ITER
      common /cgem/pres_gem(ndp,nspec)
      common /cgemnames/natms_gem,nions_gem,nspec_gem,name_gem(nspec)
C atms,ions,spec ~ highest index of neutral atoms, ions, species total
      character name_gem*8
      common /cabink/abink(ndp,nspec)
      dimension phe(ndp), trpe(ndp), trphe(ndp)
      dimension printpp(ndp,nspec), printname(nspec)
      character printname*8
      dimension listpp(nspec)
      dimension ptot(ndp),pp_sum(ndp)
      dimension z(ndp)
      dimension pe_gem(ndp)
      COMMON /CMETPE/ PPEL(NDP), METPE
      common /dpeset/ dpein,dtin
      COMMON /CORRECT/TDIFF,TCONV,KORT
      common /ctcorlast/tcorlast   !the maximum temperature correction in last iteration 
      common /cu2warning/nu2warning
      common /ggchemmu/ggmu(NDP),ggrho(NDP),ppsum(ndp),ppappsum(ndp),
     &   ppnonappsum(ndp),tg(ndp),pges(ndp)
     &  ,ppat1sum(ndp),ppat2sum(ndp),ppmolsum(ndp),ppgs(ndp)
      
      character atnames*2, molnames*8
      
      common /ggchempp/ppallat(ndp,22),ppallmol(ndp,543)
     >                ,rhonallat(ndp,22),rhonallmol(ndp,543)
     >                ,gg_partpp(ndp,400)
     >                ,ppat(22),ppmol(543)
     >                ,idmarcspres(32),idggchempres(32)
     >                ,idmarcspart(75),idggchempart(75)
     >                ,atnames(22),molnames(543),molnames2(75)
      dimension ppm(ndp),ppp(ndp),ppnmol(ndp),ppamol(ndp),ppnat(ndp)
     &     ,pp24(ndp),pp54(ndp),pp24m(ndp),pp54m(ndp)
      common /consistlist/pgg(ndp)
      common /consistgginit/ttgg(ndp),ppgg(ndp),kk
      common /noneq/ conv_crit,krome_on,krome_photo_on,
     >  krome_photo_scale,mixing_on
C krome_photo_scale was implicitly INTEGER here; real*8 like MAINB.
      real*8 krome_photo_scale
      common /noneq_initabund/ krome_init_abund_on
      common /noneq_time/ dt_start,dt_max,dt_inc,krome_tmax
      common /noneq_output/ krome_debug,krome_return
      common /virga/ ivirga_on
      common /krome_solve_params/ initmd, conv_rate
      integer krome_on,krome_photo_on,krome_debug
      integer krome_return,krome_init_abund_on,ivirga_on
      real*8 dt_start,dt_max,dt_inc,krome_tmax
      COMMON /NATURE/BOLTZK,CLIGHT,ECHARG,HPLNCK,PI,PI4C,RYDBRG,
     *STEFAN
      integer krome_not_count
      real*8 krome_not_pp(ndp,1000)
      character*12 krome_not_cnames(1000)
      common /krome_not_nums/ krome_not_pp, krome_not_count
      common /krome_not_cname/ krome_not_cnames
      character*3 aifix
      common /pefix/xionfix,aifix
      dimension idplus(543),idminus(543),idmol(543),idos(543)
      character molnam4*4,molnam8*8
      character*4 osnames(54) !UNHARD CODE THIS
      real*8,dimension(ndp,543):: dummy_ppallmol
      real*8,dimension(ndp,22):: dummy_ppallat

C The 54 molecules we have absorption coefficients for (March 2026) are:
      data osnames /
     & 'C2  ','CAH ','CH  ','CN  ','CO  ','CO2 ','FEH ','H2O ','HCN ',
     & 'MGH ','NH  ','OH  ','SIH ','SIO ','TIH ','TIO ','CRH ','NO  ',
     & 'LIH ','VO  ','ZRO ','H2  ','C2H2','C3  ','ALCL','ALF ','ALH ',
     & 'ALO ','BEH ','CAF ','CH3F','CH4 ','CP  ','CS  ','H2CO','HCL ',
     & 'HNO3','KCL ','KF  ','LICL','LIF ','MGF ','NACL','NAF ','NAH ',
     & 'NH3 ','SN  ','PH3 ','PN  ','PO  ','PS  ','HS  ','SIS ','SO2 '/
C A full list of all molecules and atoms that can be included in the output can be found in at_and_mol_list.txt
C the 15 of the 22 neutral atoms we list in the output (...dat) are:
      dimension kpratoms(15)
      data kpratoms /1, 2,3,4,5,6, 7, 8,10,11,12,13,14,15,17/
C                    H He C N O Na Mg Si Fe Al Ca Cr Ti S  K
      dimension kions(15)
      data kions/15,46,389,414,453,456,462,22,55,447,454,463,466,2*0/
C               H2+ OH+ AL+ CA+ K+ Mg+ Na+ H2- OH- H- K- NA- O- sum+ pe 
C instead of the 3X15 ions we listed until "the-web-output-form" of
C marcs, we now list all the ones from GGchem in two large arrays,
C kionsm and kionsp, the negative (...m) and the positive (...p) ions, respectively.
C We list the sum of the positive (sum+) and negative (sum- and Pe),
C sum+, sum-, pe, separately in orde to make the electron budget clear.
C As a test, sum+ should be equal to Pe + sum-
C  There are 82 positive ions computed in GGchem:
      dimension kionsp(82)
      data kionsp /15,16,17,18,19,20,21,42,43,44,45,46,47,48,49,
     & 50,51,52,53,65,66,78,79,97,98,99,389,391,392,393,
     & 395,396,400,402,405,406,407,409,410,411,412,414,415,416,417,
     & 418,420,421,423,425,426,428,431,433,435,437,439,441,444,446,
     & 448,449,450,451,452,453,456,457,461,462,465,468,470,472,474,
     & 476,479,480,486,517,520,530/
C There are  52 negative ions:
      dimension kionsm(52)
      data kionsm /22,23,54,55,56,57,67,68,100,390,394,397,398,399,401,
     & 403,404,408,413,419,422,424,427,429,430,432,434,436,438,440,
     & 442,443,445,447,454,455,458,459,460,463,464,466,467,469,471,
     & 473,475,477,510,521,525,531/      
      dimension k1mol(15)
      data k1mol/1,3,4,5,26,58,59,192,350,185,354,173,205,214,92/
C   H2 C2 N2 O2 CH CN CO CO2 H2O CH4 NH3 HCN C2H2 C3 TiO
      dimension k2mol(15)
      data k2mol/28,31,32,35,36,122,37,38,222,39,40,41,86,61,212/
C   OH MgH AlH HS HCl NaCl KH CaH CaOH TiH CrH FeH SiO SiC SiC2
      dimension k3mol(15)
      data k3mol/63,93,94,95,96,115,141,337,336,353,351,355,374,376,532/
C   CS VO CrO FeO ZrO SiS AlOH KOH FeS H2S H2SO4 PH3 TiO2 O3 TiC

*
      FLUMAG(I)=-2.5*log10(FLUXME(I))-STMAGN
*
      ispec =1
      if (ispec.eq.1) then
       open (unit=29,file='spectrum.dat',status='unknown')
       do 290 i=1,nwtot
       write(29,295) (spec(i,k),k=1,3)
290    continue
       close(29)
295    format(f10.2,1p2e12.4)
      end if

      IREAD=5
      IWRIT=7
C
      REWIND IARCH
      DO 1 IMO=1,MO
      READ(IARCH) INORD,DAG,KLOCK
      READ(IARCH) TEFF,FLUX,G,PALFA,PNY,PY,PBETA,ILINE,ISTRAL,K_RADEQ,
     &            IDRAB1,IDRAB2,IDRAB3,IDRAB4,IDRAB5,IDRAB6,
     &            ITMAX,NEL,(abmarcs(I,1),I=1,NEL)

      GLOG=log10(G)
      FNORD=0.1*INORD
C        CONVERT TO 'PHYSICAL FLUX'
      FLUX=3.14159*FLUX

      WRITE(7,1011) palfa,pbeta,pny,py,NOCONV 
1011  format(/'Convection was computed based on the',
     & ' parameter choice:',
     & /'palfa, pbeta, pny, py =',3f4.1,f6.3,
     & /'(but convection was apriori considered irelevant for the',
     & ' uppermost',i3,' layers)')

      relmj = 1048.0*relm !mass of object in units of Jupiter-masses,  1.989e30/1.898e27
      relme = 318.0*relmj !mass of object in units of Earth-masses 
      IF (isph.eq.1) THEN 
      write(7,*) ' '
      write(7,*)'The model is computed in spherical geometry,',
     & ' based on the following parameters:'
      if(relm.ge.0.08) then       !mass greater than 0.08 M_sun = 80 M_jup
         write(7,1531)relm
      else if(relm.ge.0.0003) then !=0.3Mjup = M_saturn; 0.001 Msun = 1 Mjup
         write(7,1532)relmj        !i.e. M_saturn<relm<80M_jup
      else 
         write(7,1533)relme        !i.e. relm<M_saturn
      end if
      write(7,412) MMY,NCORE,KDIFF

412   format('The ray tracings parameters mmy,ncore,kdiff:',3i2)
1531  format('mass (in units of solar mass):', f6.3) 
1532  format('mass (in units of jupiter mass):', f6.3) 
1533  format('mass (in units of earth mass):', f6.3) 
      ENDIF
      IF (irrin == 1) THEN
        write(7,516)
516     FORMAT(/'The model takes irradiation into account,',
     &    ' based on the parameters:')
        write(7,406) f_irrad
406     format('  Irradiation redistribution factor: ',f6.3)
        if (input_star_spec == 1) then
          write(7,408) spectrum_scale
408       format('  Irradiation source: input spectrum',
     &      ' (data/stellar_spectrum.dat, scaling =',1pe10.3,')')
        else
          write(7,401) steff
401       format('  Irradiation source: blackbody, Teff(star) =',
     &      f8.0,' K')
        endif
          write(7,402) rstar
402       format('  Stellar radius: ',f7.2,' solar radii')
          write(7,403) semimajor
403       format('  Semi-major axis: ',f7.3,' AU')
        if (irrinp == 1) then
          write(7,404) tbottom, reflect
404       format('  Rocky or ocean planet with T_surface =',f6.0,
     &      ' K, and surface albedo =',f5.3)
        else
          write(7,*) '  Planet/BD type: gas planet, brown dwarf,',
     &      ' or star (no reflecting lower boundary)'
        end if
      ELSE
        write(7,*) 'Irradiation: off'
      END IF

      write(7,5300)
5300  FORMAT(/'Chemistry:')
      if (krome_on .eq. 1) then
        write(7,*) 'Disequilibirum Status: ON'
        if (krome_photo_on .eq. 1) then
          write(7,5310) krome_photo_scale
5310       format('  Photochemistry: ON (scaling =',1pe10.3,')')
        else
          write(7,*) '  Photochemistry: OFF'
        end if
        if (krome_init_abund_on .eq. 1) then
          write(7,*) '  Initial abundances: from krome_init_abund.dat'
        else
          write(7,*) '  Initial abundances: from GGchem'
        end if
        write(7,5320) conv_crit, conv_rate, initmd
5320     format('  Convergence criterion: ',1pe10.3,
     &    '  conv_rate=',1pe10.3,'  initmd=',i2)
        write(7,5330) dt_start,dt_max,krome_tmax,dt_inc
5330     format('  Time integration: dt_start=',1pe9.2,
     &    '  dt_max=',1pe9.2,'  t_max=',1pe9.2,'  dt_inc=',0pf5.2)
        write(7,5340) krome_debug,krome_return
5340     format('  I/O flags: krome_debug=',i2,
     &    '  krome_return=',i2)
      else
        write(7,*) 'Disequilibrium Status: OFF '
      end if
      if (ivirga_on .eq. 1) then
        !add a new line
        write(7,*) 'Cloud model: ON'
      else
        !add a new line    
        write(7,*) 'Cloud model: OFF'
      end if

      write(7,1540) tconv,abs(tcorlast) !look into this
1540  format(/'The convergence criterium was delta(T)=',f4.1,' K and ',
     & 'temp. corr. in the last iteration was',f5.2,' K'//)

      write(7,*) 'Technical settings:'
      write(7,517) dpein,dtin,metpe,xionfix,kort,TDIFF,K_RADEQ,lops,nops
517   FORMAT('dpein,dtin,method-pe,inz.K=12,kort,tdiff,k_radeq,',
     &    'lops,nops:',2F6.3,i2,f6.3,'eV',i2,f6.1,i3,i2,i3)

      if (lops.ne.0  .or.  nops.ne.1) write(7,2016)
2016  format (' the os-absorption was shifted',i3,' os-steps,',
     *    ' and only each',i4,' os-value was used (rest==0)')

      if(metpe.eq.2) write(7,*)
     &  '(listed Pe is from GGchem; Pe for converg. in colm Pturb)'

      write(7,2020)
2020  FORMAT(/1X,81('*')//)
      if (nu2warning .eq. 1) then
         write(7,*) 'WARNING: there were problems with convergence of',
     &   'some thermodynamical values (in TERMO), so do not use, or '
         write(7,*) 'at least use with care, Cp, Cv etc',
     &   '; see output block thermodynamical values below'
      endif
      READ(IARCH)JTAU,NCORE,DIFLOG,TAUM,RADIUS,(RR(K),K=1,JTAU)
      READ(IARCH)JTAU,(TKORRM(I),I=1,JTAU),(FCORR(K),K=1,JTAU)
      NTPO=0
      DO 3 K=1,JTAU
      READ(IARCH) KR,TAU(K),TAUS(K),Z(K),T(K),PE(K),PG(K),PRAD(K),
     &            PTURB(K),XKAPR(K),RO(K),EMU(K),CP(K),CV(K),
     &            AGRAD(K),Q(K),U(K),V(K),ANCONV(K),HNIC(K),NMOL,
     &            (PRESMO(J,K),J=1,NMOL)
      TAUK=log10(TAU(K))+10.01
      KTAU=TAUK
      IF(ABS(TAUK-KTAU).GT.0.02) GO TO 31
      IF(KTAU.EQ.10) K0=K
      NTPO=NTPO+1
   31 CONTINUE
    3 CONTINUE
      WRITE(7,204)
      WRITE(7,205)
      DO 4 I=1,JTAU
      FCONV(I)=ANCONV(I)*FLUX
      WRITE(7,206) I,log10(tau(i)),
     *      TAU(I),T(I),TKORRM(I),FCONV(I),FCORR(I),I
    4 CONTINUE
C
      WRITE(7,207)
      WRITE(7,208)
      Z0=Z(1)
      DO 5 I=1,JTAU
      Z(I)=Z(I)-Z0
      if(metpe.eq.1) then
      WRITE(7,209) I,TAU(I),TAUS(I),Z(I),T(I),PE(I),PG(I),PRAD(I),
     &             PTURB(I),XKAPR(I),I
      else if(metpe.eq.2) then
      WRITE(7,209) I,TAU(I),TAUS(I),Z(I),T(I),PPEL(I),PG(I),PRAD(I),
     &             PE(I),XKAPR(I),I
       end if
        ppallsum=ppappsum(i)+ppnonappsum(i)+ppat1sum(i)+ppel(i)
    5 CONTINUE
2085  FORMAT(' K',1X,'lg(tau)',2X,'T',3X,'Pe-solve',1X,
     & 'Pe-GGchm',1x,'Pg-solve',1x,'PPapsum',2x,'PPnon-ap',1x,
     & 'PPmolsum',1x,'PPatsum',2x,'PPallsum',3x,
     & 'roGG',3x,'muGG')
2095  FORMAT(I2,F6.2,F7.1,1P9E9.2,0pf5.2)

C      masslinf = 1                    !now (sept.2006) in namelist outlist 
      if (masslinf.eq.0) go to 4001
      WRITE(7,2071)
      WRITE(7,2081)
      DO 51 I=1,JTAU
      IF (I.LE.JTAU-1) THEN
      ROMIDT = (RO(I)+RO(I+1) )/2.
      DPGDZ = ( PG(I+1)-PG(I) ) / ( Z(I)-Z(I+1) ) / ROMIDT
      DPRDZ = ( PRAD(I+1)-PRAD(I) ) / ( Z(I)-Z(I+1) ) / ROMIDT
      END IF
      RO(I) = MAX (RO(I),1.D-99)
      RI = SQRT(RELM/G) * 1.152E13 + Z(JTAU) - Z(I)
      RILOG = LOG10(RI)
      VLOG = log10(AMLOSS) + 24.700 - 2.*RILOG - LOG10(RO(I))
      VLOSS = 10.**VLOG *1.e-5    !velocity in km/s
      ZINT = Z(IINT) - Z(I)
      WRITE(7,2091) I,TAU(I),LOG10(TAU(I)),RO(I),ZINT,T(I),PPRG(I),
     *         DPRDZ,VLOSS,ROSSO(I),PTAUO(I),cross(I)
   51 CONTINUE
4001  CONTINUE
      WRITE(7,210)
      WRITE(7,211)
      DO 6 I=1,JTAU
      WRITE(7,212) I,TAU(I),RO(I),EMU(I),CP(I),CV(I),AGRAD(I),Q(I),U(I),
     &             V(I),ANCONV(I),I
    6 CONTINUE
C
      DO 772 I=1,JTAU
        HNIC(I) = max(1.d-99,HNIC(I))
        HNIC(I)=LOG10(HNIC(I))
           SUMPMOL(I) = 0.
        DO 771 J=1,33
           PRESMO(J,I)=max(1.d-99,PRESMO(J,I))
           if(j.eq.1.or.j.eq.17.or.j.eq.32.or.j.eq.33) then
                 PRESMO(J,I)=LOG10(PRESMO(J,I))
                 go to 771   !(P_He is in presmo(17), 1 is H-, 32,33 extr)
           end if
           SUMPMOL(I) = SUMPMOL(I) + PRESMO(J,I)
           PRESMO(J,I)=LOG10(PRESMO(J,I))
771      CONTINUE
772   CONTINUE
C Molecular partial pressures from the Marcs equilibrium
2101  CONTINUE
C here: JF's/Tsuji's molecular partial pressures from JANAF polynomial fits:

C for Tsuji's eq names are not read in (MOL(J) as real*8...)

      open(unit=90,file='full_output.dat',status='unknown')

C Compute ion/molecule sums needed by unit 7 summary (ppp, ppm, ppnmol):
        natplus = 0
        do 3200 j=1,543
        ipos = 0
        ipos = index(molnames(j),'+')
        if (ipos.eq.0) go to 3200
        natplus = natplus + 1
        idplus(natplus) = j
3200    continue
        do 3220 i=1,jtau
        ppp(i) = 0.
        do 3221 j=1,natplus
        ppp(i) = ppp(i)+ppallmol(i,idplus(j))
3221    continue
3220    continue
        natminus = 0
        do 3203 j=1,543
        ipos = 0
        ipos = index(molnames(j),'-')
        if (ipos.eq.0) go to 3203
        natminus = natminus + 1
        idminus(natminus) = j
3203    continue
        do 3226 i=1,jtau
        ppm(i) = 0.
        do 3223 j=1,natminus
        ppm(i) = ppm(i)+ppallmol(i,idminus(j))
3223    continue
3226    continue
        neutralmol = 0
        do 3205 j=1,543
        ipos = 0
        ipos = index(molnames(j),'-')
        if (ipos.ne.0) go to 3205
        ipos = index(molnames(j),'+')
        if (ipos.ne.0) go to 3205
        neutralmol = neutralmol + 1
        idmol(neutralmol) = j
3205    continue
        do 3227 i=1,jtau
        ppnmol(i) = 0.
        do 3228 j=1,neutralmol
        ppnmol(i) = ppnmol(i)+ppallmol(i,idmol(j))
3228    continue
3227    continue

C --- Unit 90: Model atmosphere P/T table (same layout as marcs_output.dat) ---
      WRITE(90,207)
      WRITE(90,208)
      DO I=1,JTAU
        if (krome_on.eq.1) then
          ptot_col = krome_ptot_out(I)
        else
          ptot_col = PG(I)
        endif
        if(metpe.eq.1) then
          WRITE(90,209) I,TAU(I),TAUS(I),Z(I),T(I),PE(I),
     &        ptot_col,PRAD(I),PTURB(I),XKAPR(I),I
        else
          WRITE(90,209) I,TAU(I),TAUS(I),Z(I),T(I),PPEL(I),
     &        ptot_col,PRAD(I),PE(I),XKAPR(I),I
        end if
      END DO

C --- Unit 90: Single species-header line (22 atoms + 543 mols + KROME-only) ---
      WRITE(90,'(3x)',Advance='No')
      do J=1,22
        WRITE(90,'(a12)',Advance='No')
     &      repeat(' ',12-len_trim(atnames(J)))//trim(atnames(J))
      end do
      do J=1,543
        WRITE(90,'(a12)',Advance='No')
     &      repeat(' ',12-len_trim(molnames(J)))//trim(molnames(J))
      end do
      if (krome_on.eq.1) then
        do J=1,krome_not_count
          WRITE(90,'(a12)',Advance='No')
     &        repeat(' ',12-len_trim(krome_not_cnames(J)))//
     &        trim(krome_not_cnames(J))
        end do
      end if
      WRITE(90,'(a)') ' '

C --- Unit 90: One data row per atmospheric layer ---
      DO I=1,JTAU
        WRITE(90,'(i3)',Advance='No') I
        do J=1,22
          WRITE(90,'(f12.3)',Advance='No')
     &        log10(max(1.e-99,ppallat(i,j)))
        end do
        do J=1,543
          WRITE(90,'(f12.3)',Advance='No')
     &        log10(max(1.e-99,ppallmol(i,j)))
        end do
        if (krome_on.eq.1) then
          do J=1,krome_not_count
            WRITE(90,'(f12.3)',Advance='No')
     &          log10(max(1.e-99,krome_not_pp(i,j)))
          end do
        end if
        WRITE(90,'(a)') ' '
      END DO

        WRITE(7,2234)
2234    FORMAT(//' P A R T I A L  P R E S S U R E S   ',
     &  ' of 15 selected neutral atoms of the 22 calculated in GGchem')
      
        WRITE(7,3148) (atnames(kpratoms(j)),j=1,15)
        DO I=1,JTAU
                 WRITE(7,'(I3,15F8.3)')I,
     *          (log10(max(1.e-99,ppallat(i,kpratoms(j)))),J=1,15)
        END DO
3148    FORMAT(2x,15(3x,a2,3x))
3211    FORMAT(2x,15(1x,i6,1x))
        WRITE(7,2235)
2235    FORMAT(//' P A R T I A L  P R E S S U R E S   of ',
     &  '13 selected ions of the 82(+)+52(-)=134 calculated in GGchem')
        WRITE(7,2236) (molnames(kions(j)),j=1,13)
        DO I=1,JTAU
              patp=   log10(max(1.e-99,ppp(i)))
              patm =  log10(max(1.e-99,ppm(i)))
              ppelk = log10(max(1.e-99,ppel(i)))
              pelbal = log10(max(1.e-99,(ppel(i)+ppm(i))))
           WRITE(7,'(I3,15F8.3)')I,
     *     (log10(max(1.e-99,ppallmol(i,kions(j)))),J=1,13),patp,pelbal
        END DO
2236    FORMAT(5x,12(a8),a6,' ions+  pe+ions-')
        WRITE(7,2239)
2239    FORMAT(//' P A R T I A L  P R E S S U R E S   of 15 iselected ',
     &  'neutral molecules (k1mol) of the 409 calculated in GGchem')
        WRITE(7,2240) (molnames(k1mol(j)),j=1,15)
        DO I=1,JTAU
                 WRITE(7,'(I3,15F8.3)')I,
     *          (log10(max(1.e-99,ppallmol(i,k1mol(j)))),J=1,15)
        END DO
2240    FORMAT(5x,14a8,a6)
        WRITE(7,2241)
2241    FORMAT(//' P A R T I A L  P R E S S U R E S   of 15 selected ',
     &  'neutral molecules (k2mol) of the 409 calculated in GGchem')
        WRITE(7,2240) (molnames(k2mol(j)),j=1,15)
        DO I=1,JTAU
                 WRITE(7,'(I3,15F8.3)')I,
     *          (log10(max(1.e-99,ppallmol(i,k2mol(j)))),J=1,15)
        END DO
        WRITE(7,2242)
2242    FORMAT(//' P A R T I A L  P R E S S U R E S   of 15 iselected ',
     &  'neutral molecules (k3mol) of the 409 calculated in GGchem')
        WRITE(7,2240) (molnames(k3mol(j)),j=1,15)
        DO I=1,JTAU
                 WRITE(7,'(I3,15F8.3)')I,
     *          (log10(max(1.e-99,ppallmol(i,k3mol(j)))),J=1,15)
        END DO

           do 3229 i=1,jtau
           ppnat(i) = 0.
           do 3229 j=1,22
           ppnat(i) = ppnat(i)+ppallat(i,j)
3229       continue
        WRITE(7,2243)
2243    FORMAT(//' P A R T I A L  P R E S S U R E S  -- overview of all'
     &  ,' the 565 neutral and ionized species from GGchem'/
     &  ,10x,'22 neutral atoms (atnames), 409 neutral molecules, '
     &  ,'82 positive ions, 52 negative ions (molnames):')
 
        do 2245 jm=1,2
        jmin=(jm-1)*15 + 1
        jmax = jmin+14
        if(jmin.gt.22) go to 3150
        if(jmax.ge.22) jmax=22
        WRITE(7,3148) (atnames(j),j=jmin,jmax)
                WRITE(7,'(2x,15(2x,i3,3x))')((j),J=jmin,jmax)
        DO I=1,JTAU,jtau-1
                WRITE(7,'(I3,15F8.3)')I,
     *          (log10(max(1.e-99,(ppallat(i,j)))),J=jmin,jmax)
        end do
2245    continue
3150    continue
        do 3143 jm=1,37
        jmin=(jm-1)*15 + 1
        jmax = jmin+14
        if(jmin.gt.543) go to 3144
        if(jmax.ge.543) jmax=543
        WRITE(7,3153) (molnames(j),j=jmin,jmax)
                WRITE(7,'(2x,15(2x,i3,3x))')((j),J=jmin,jmax)
        DO I=1,JTAU
                if(i.eq.1 .or. i.eq.jtau)
     *          WRITE(7,'(I3,15F8.3)')I,
     *          (log10(max(1.e-99,(ppallmol(i,j)))),J=jmin,jmax)
        end do
3143    continue
3144    continue
2153    FORMAT(' K ',15a8)
3153    FORMAT(5x,15a8)
3253    FORMAT(15a8)
3147    FORMAT(/' TEFF=',F6.0,' LOG G=',F5.1,6X,'jm,jmin,jmax=',3i4/)
        WRITE(7,2247)
2247    FORMAT(//' P A R T I A L  P R E S S U R E S  -- '
     &      ,'illustrative sums')
         write(7,3238)
3238     format(/'positive ions   negative ions  neutral atoms '
     &  ,' neutral molecules  sum{el,at,mol}  electron pres '
     &  ,'  static el.pres' 
     &  ,/'  ppH2  ppCH4  ',
     &   'ppNH3  ppH2O  ppH  ppHe ')

         WRITE(7,2248)
2248     format(/' I   pat+    pat-    pnat    pnmol    psum    pel  ',
     &    'pel-stat   ppH2   ppCH4   ppNH3   ppH2O',
     &    '    ppH    ppHe')
           do 3231 i=1,jtau
           ppamol(i) = 0.
           do 3230 j=1,543
           ppamol(i) = ppamol(i)+ppallmol(i,j)
3230       continue
          patp=   log10(max(1.e-99,ppp(i)))
          patm =  log10(max(1.e-99,ppm(i)))
          pnmolk = log10(max(1.e-99,ppnmol(i)))
          pamolk = log10(max(1.e-99,ppamol(i)))
          pek = log10(max(1.e-99,pe(i)))
          ppelk = log10(max(1.e-99,ppel(i)))
          pelbal = log10(max(1.e-99,(ppel(i)+ppm(i))))
          ppnatk = log10(max(1.e-99,ppnat(i)))
          pgk = log10(max(1.e-99,pg(i)))
          psumk = log10(max(1.e-99,(ppel(i)+ppamol(i)+ppnat(i))))
          pp24k = log10(max(1.e-99,pp24(i)))
          pp54k = log10(max(1.e-99,pp54(i)))
          pp24mk = log10(max(1.e-99,pp24m(i)))
          pp54mk = log10(max(1.e-99,pp54m(i)))
          pph2k = log10(max(1.e-99,ppallmol(i,1)))
          ppch4k = log10(max(1.e-99,ppallmol(i,185)))
          ppnh3k = log10(max(1.e-99,ppallmol(i,354)))
          pph2ok = log10(max(1.e-99,ppallmol(i,350)))
          pphk = log10(max(1.e-99,ppallat(i,1)))
          pphek = log10(max(1.e-99,ppallat(i,2)))
          WRITE(7,'(I2,15F8.3)')I,patp,patm,ppnatk,pnmolk,
     &       psumk,ppelk,pek,pph2k
     &      ,ppch4k,ppnh3k
     &      ,pph2ok,pphk,pphek
3231       continue


      write(7,*)
      write(7,*)
      close(90)

!------------ END OF GGCHEM PARTIAL-PRESSURE WRITE-OUT -----------

2109  CONTINUE     ! go here when finished the partial pressure writing
1905  FORMAT(I3,18(2X,A4))
      write(7,*)' '
      write(7,*)' '
      WRITE(7,1904) NOSMOL
1904  FORMAT
     *(I3,' MOLECULES(/+ATOMS) HAVE BEEN CONSIDERED IN THE OPACITY')
      WRITE(7,1900)
1900  format(' A B S O R P T I O N   C O E F F I C I E N T S  [CM/MOL]')
      WRITE(7,1906) (MOLNAME(I),I=1,NOSMOL)
1906  FORMAT(' K',52(2X,A4))
      DO 2074 k=1,JTAU
      do 2076 i=1,nosmol
2076  SUMOP(I,K)= max(1.d-99, SUMOP(I,K) )
      write(7,2078) k,( log10(SUMOP(I,K)),I=1,NOSMOL )
2074  continue
2078  format(i3,52f6.2)
      write(7,*)' '
      write(7,*)' '
      WRITE(7,1901)
1901  format(' I N T E G R A T E D   O P A C I T Y   [CM/G*]')
C      WRITE(7,300) TEFF,GLOG,IDRAB1,IDRAB2,IDRAB3,IDRAB4,IDRAB5,IDRAB6

      WRITE(7,1906) (MOLNAME(I),I=1,NOSMOL)
      DO 2072 k=1,JTAU
      do 2077 i=1,nosmol
2077  SUMKAP(I,K)= max(1.d-99, SUMKAP(I,K) )
      write(7,2073) k,( log10(SUMKAP(I,K)),I=1,NOSMOL )
2072  continue
2073  format(i3,52f6.1)
C End of molecular partial pressures
      READ(IARCH)(NJ(I),I=1,NEL),NLP,(XLR(I),I=1,NLP)
     & ,NPROV,NPROVA,NPROVS,(ABNAME(KP),SOURCE(KP),KP=1,NPROV)
C
C
CUGJ STORE ABSORBTIONCOEFFICIENT, SCATTERING AND LAMBDA FOR SPECTRUM 
CUGJ CALCULATIONS
C
      WRITE(7,*) ' '
      WRITE(7,*) ' '
      WRITE(7,*) 'LAMBDA FOR ABS-. AND SCAT.COEF. = '
      WRITE(7,*) NLP
      WRITE(7,530) (XLR(KLAM),KLAM=1,NLP)
530   FORMAT(10F12.3)
531   FORMAT(I4,E12.3)
532   FORMAT(1P10E12.5)
      WRITE(7,*) ' '
      WRITE(7,*) 'ABSORBTION COEF. AND SCATTERING COEF. I EACH TAU:'
      WRITE(7,*) ' '
      DO 81 KT=1,JTAU
      READ(IARCH) (ABSKTR(KLAM),KLAM=1,NLP)
      READ(IARCH) (SPRTR(KLAM),KLAM=1,NLP)
      WRITE(7,531) KT,TAU(KT)
      WRITE(7,532) (ABSKTR(KLAM),KLAM=1,NLP)
      WRITE(7,532) (SPRTR(KLAM),KLAM=1,NLP)
81    CONTINUE
      WRITE(7,*) ' '
C
C first, identify the depth points where logtau_ross is -4, -3, ..., 2
C for printing of opacities
       kdp(1) = 1
       kn = 2
      DO 233 K=1,JTAU
       taul = log10(tau(k))
      if (taul.gt.xdp(kn)) then
       k1 = max(k-1,1)
       kdp(kn) = k
       if ( abs(taul-xdp(kn)) .gt. abs( xdp(kn)-log10(tau(k1)) )  )
     *     kdp(kn) = k1
       if (kn.eq.8) go to 234
       kn = kn + 1
      end if
233   continue
234   continue
       kdp(8) = jtau

      HCK=143922240.

      DO 22 KTAU=1,JTAU
      DO 20 IE=1,NEL
      NJP=NJ(IE)
      READ(IARCH) KR,TAUI,TI,PEI,IEL(IE),abmarcs(IE,1),
     &            (ANJON(IE,JJ),JJ=1,NJP),(PART(IE,JJ),JJ=1,NJP)
   20 CONTINUE
      DO 21 KLAM=1,NLP
      READ(IARCH) KR,TAUIL,(PROV(J,KLAM),J=1,NPROV),
     &            ABSKA(KLAM),SPRIDA(KLAM)
   21 CONTINUE

C write only for selected layers:
      do 236 kd=1,8
      if (ktau.eq.kdp(kd)) go to 238
236   continue
      go to 22
238   continue

      IF(KTAU.LE.1) WRITE(7,218)
      IF(KTAU.GT.1) WRITE(7,219)
      WRITE(7,220) TAUI
      WRITE(7,221) TI,PEI,kr,log10(tau(kr))
      WRITE(7,222)
      PESUM=0.
      DO 32 IE=1,NEL
      PEP(IE)=0.
      NJP=NJ(IE)
      IF(NJP.LT.2) GOTO 32
      DO 33 JJ=2,NJP
   33 PEP(IE)=PEP(IE)+abmarcs(IE,1)*ANJON(IE,JJ)*(JJ-1)
   32 PESUM=PESUM+PEP(IE)
      DO 19 IE=1,NEL
      NJP=NJ(IE)
      PEP(IE)=PEP(IE)/PESUM
      WRITE(7,223)IEL(IE),abmarcs(IE,1),PEP(IE),(ANJON(IE,JJ),JJ=1,NJP)

   19 CONTINUE
      WRITE(7,2250)
      WRITE(7,225) (ABNAME(KP),KP=1,NPROV)

      HCKT=HCK/TI
      DO 18 KLAM=1,NLP
      ABKLA=ABSKA(KLAM)
      STIM=1.-EXP(-HCKT/XLR(KLAM))
      DO 180 J=1,NPROVA-2
  180 PROV(J,KLAM)=PROV(J,KLAM)/ABKLA*STIM
      if (lin_cia.ne.1) 
     *   abkla = abkla+(prov(nprova,klam)+prov(nprova-1,klam))*stim
      DO 1801 J=NPROVA-1,NPROVA
 1801 PROV(J,KLAM)=PROV(J,KLAM)/ABKLA*STIM
      DO 181 J=1,NPROVS
  181 PROV(NPROVA+J,KLAM)=PROV(NPROVA+J,KLAM)/SPRIDA(KLAM)
      WRITE(7,226) XLR(KLAM),ABSKA(KLAM),SPRIDA(KLAM),
     &             (PROV(J,KLAM),J=1,NPROV)
   18 CONTINUE
   22 CONTINUE

C - skip output of colours:
      NOCOL=1
      IF(NOCOL.EQ.1) GO TO 1
C
C
      READ(IARCH) NLB,(XLB(J),FLUXME(J),J=1,NLB),(W(J),J=1,NLB)
C        CONVERT TO 'PHYSICAL' FLUXES
      DO 24 J=1,NLB
   24 FLUXME(J)=3.14159*FLUXME(J)
      DO 25 J=1,NLB
      JNORM=J
      IF(XLB(J).GT.5000.) GOTO 26
   25 CONTINUE
   26 STMAGN=-2.5*log10(FLUXME(JNORM))
C
C
      WRITE(7,521)
      N=0
      DO 52 I=1,NLB,4
      WAVFLX(N+1)=(XLB(I)+XLB(I+1)+XLB(I+2)+XLB(I+3))/4.
      WAVFLX(N+2)=100.*(A*(FLUXME(I)+FLUXME(I+3))+B*(FLUXME(I+1)
     1+FLUXME(I+2)))
      N=N+2
      IF(N.LT.10) GO TO 52
      WRITE(7,520) WAVFLX
      N=0
   52 CONTINUE
      IF(N.NE.0) WRITE(7,520)(WAVFLX(I),I=1,N)
  520 FORMAT(1X,5(F12.0,E13.5))
  521 FORMAT('1  BELL''S FLUX              (CENTER WAVE & FLUX)'//)
C
C
      WRITE(7,219)
      WRITE(7,227)
      LLB=NLB
   60 IF(LLB.LT.NLB) WRITE(7,219)
      IF(LLB.LT.NLB) WRITE(7,227)
      WRITE(7,228)
      IRAD = 0
      IF(LLB.LT.NLB) GOTO 65
      I=0
      I2=50
      I3=100
      I4=150
      GOTO 650
   65 CONTINUE
      I = I + 149
      I2 = I2 + 149
      I3 = I3 + 149
      I4 = I4 + 149
  650 CONTINUE
      ILI=2
      IF(LLB.GE.51) ILI=3
      IF(LLB.GE.101)ILI=4
      IF(LLB.GE.151)ILI=5
   66 I4=I4+1
   67 I3=I3+1
   68 I2=I2+1
   69 I=I+1
      IRAD = IRAD + 1
      IF(IRAD.GT.50) GOTO 70
      GOTO(70,61,62,63,64),ILI
   64 WRITE(7,229) XLB(I),FLUXME(I),FLUMAG(I),XLB(I2),FLUXME(I2),
     &             FLUMAG(I2),XLB(I3),FLUXME(I3),FLUMAG(I3),
     &             XLB(I4),FLUXME(I4),FLUMAG(I4)
      IF(I4.GE.NLB) ILI=4
      GOTO 66
   63 WRITE(7,229) XLB(I),FLUXME(I),FLUMAG(I),XLB(I2),FLUXME(I2),
     &             FLUMAG(I2),XLB(I3),FLUXME(I3),FLUMAG(I3)
      IF(I3.GE.NLB) ILI=3
      GOTO 67
   62 WRITE(7,229) XLB(I),FLUXME(I),FLUMAG(I),XLB(I2),FLUXME(I2),
     &             FLUMAG(I2)
      IF(I2.GE.NLB) ILI=2
      GOTO 68
   61 WRITE(7,229) XLB(I),FLUXME(I),FLUMAG(I)
      IF(I.GE.NLB) GOTO 70
      GOTO 69
   70 LLB = LLB - 200
      IF(LLB.GT.0) GOTO 60
C
C        COMPUTE U, B, V, R, I AND COLOURS
      SUMCOL=0.
      SUMNOR=0.
      WRITE(7,270)
      DO 40 I=1,NLB
      XXLB=XLB(I)
      IF(XXLB.LT.3000..OR.XXLB.GT.4200.) GOTO 40
      INDEXx=INT(XXLB/100.)-29
      VIKT=W(I)*UW(INDEXx)
      SUMNOR=SUMNOR+VIKT
      SUMCOL=SUMCOL+VIKT*FLUXME(I)
   40 CONTINUE
      UFLUX=SUMCOL/SUMNOR
      SUMCOL=0.
      SUMNOR=0.
      DO 41 I=1,NLB
      XXLB=XLB(I)
      IF(XXLB.LT.3500..OR.XXLB.GT.5600.) GOTO 41
      INDEXx=INT(XXLB/100.)-34
      VIKT=W(I)*BW(INDEXx)
      SUMNOR=SUMNOR+VIKT
      SUMCOL=SUMCOL+VIKT*FLUXME(I)
   41 CONTINUE
      BFLUX=SUMCOL/SUMNOR
      SUMCOL=0.
      SUMNOR=0.
      DO 42 I=1,NLB
      XXLB=XLB(I)
      IF(XXLB.LT.4700..OR.XXLB.GT.7200.) GOTO 42
      INDEXx=INT(XXLB/100.)-46
      VIKT=W(I)*VW(INDEXx)
      SUMNOR=SUMNOR+VIKT
      SUMCOL=SUMCOL+VIKT*FLUXME(I)
   42 CONTINUE
      VFLUX=SUMCOL/SUMNOR
      DO 43 I=1,NLB
      JNORM=I
      IF(XLB(I).GE.7000.) GOTO 44
   43 CONTINUE
   44 RFLUX=FLUXME(JNORM)
      XINTCALL = 9000.0D+0
      CALL TINT(NLB,XLB,FLUXME,XINTCALL,XIFLUX)
      UMAG=-2.5*log10(UFLUX)-STMAGN
      BMAG=-2.5*log10(BFLUX)-STMAGN
      VMAG=-2.5*log10(VFLUX)-STMAGN
      RMAG=-2.5*log10(RFLUX)-STMAGN
      XIMAG=-2.5*log10(XIFLUX)-STMAGN
      UB=UMAG-BMAG
      BV=BMAG-VMAG
      UV=UMAG-VMAG
      RI=RMAG-XIMAG
      VR=VMAG-RMAG
      VI=VMAG-XIMAG
      WRITE(7,2698)
      WRITE(7,271) UB,BV,UV
      WRITE(7,272) XLB(JNORM),RI,VR,VI
      WRITE(7,273) UMAG,BMAG,VMAG,RMAG,XIMAG
      do k=1,ntau
      pall(k) = pg(k)+pe(k)+prad(k)+pturb(k)
       if(k.ge.2 .and. k.le.ntau-1) then
         dz=(z(k+1)-z(k-1))/2.
         rho=ro(k)                        !(ro(k+1)+ro(k-1))/2.
         pall1 = pg(k+1)+pe(k+1)+prad(k+1)+pturb(k+1)
         pall2 = pg(k-1)+pe(k-1)+prad(k-1)+pturb(k-1)
         dp=(pall1-pall2)/2.
       else if (k.eq.1) then
         dz = z(2)-z(1)
         rho = (ro(2)+ro(1))/2.
         dp = pg(2)+pe(2)+prad(2)+pturb(2)
     &    -(pg(1)+pe(1)+prad(1)+pturb(1))
       else if (k.eq.ntau) then
         dz = z(ntau)-z(ntau-1)
         rho = (ro(ntau)+ro(ntau-1))/2.
         dp = pall(ntau)-pall(ntau-1)
       end if
      
      end do

   1  CONTINUE !read next archiv-file and write it in a formatted file.
5191  FORMAT(I3,f7.2,1P5E11.3,2x,4e11.3)
5190  FORMAT(//' H Y D R O S T A T I C    E Q U I L I B R I U M')
5192  FORMAT('  K log(tau)    z(k)     pall(k)    ro(k)     ',
     & 'dp/dz       ro*g      pall = pg +   pe     +  prad    +  pturb')

******* FORMAT SATS: *******************

  200 FORMAT(//' M O D E L  P A R A M E T E R S  E T C .'//)
  282 FORMAT(' * THE FOLLOWING MODEL WAS COMPUTED BY  S C M A R C S  ',
     & 'with Teff,log(g) = ',f6.0,f5.2)
  283 FORMAT(1X,81('*'))
  284 FORMAT(1X,81('*')////)
  201 FORMAT(' EFFECTIVE TEMPERATURE  ',F12.0,'  KELVIN'/' TOTAL ',
     +'FLUX (= SIGMA*TEFF**4)',1PE11.3,'  ERGS/S/CM**2'/' ACCELERATION',
     +' OF GRAVITY',0PF12.1,'  CM/S**2 (i.e., log(g) = ',f5.2,')'
     +/'Z/Zo (i.e. Oxygen/Oxygen_o) =',1PE8.1,'  C/O =',0PF6.2
     +//' CONVECTION PARAMETERS'/
     +' PALFA (L/HP)=',F5.2,',  PNY (NY)=',F5.2,',  PY (Y)=',F6.3)
 2017 FORMAT(' EFFECTIVE TEMPERATURE  ',F12.0,'  KELVIN'/' TOTAL ',
     +'FLUX (= SIGMA*TEFF**4)',1PE11.3,'  ERGS/S/CM**2'/' ACCELERATION',
     +' OF GRAVITY',0PF12.5,'  CM/S**2 (i.e., log(g) = ',f5.2,')'
     +/' Z/Zo (i.e. Oxygen/Oxygen_o) =',1PE8.1,'  C/O =',E8.1
     +//' CONVECTION PARAMETERS'/
     +' PALFA (L/HP)=',0PF5.2,',  PNY (NY)=',0PF5.2,',  PY (Y)=',0PF6.3)
 2011 FORMAT(' Convection was, however, excluded in the uppermost'
     +    'NOCONV=',I4,' layers')
 2010 FORMAT(' the Mihalas parameter was K_RADEQ=',I4,' layers')
 2012 FORMAT(' XMAX, TAUM, facply, moltsuji = ',1pe8.1,0p2f8.1,i3)
 2013 FORMAT(' Molecular equilibrium was treated by Tsujis routine')
 2014 FORMAT(' Molecular equilibrium was treated by the Marcs routin')
 2015 FORMAT(3x,A60)
 2018 FORMAT(' Molecular equilibrium was treated by JF fit to JANAF 99')
20181 FORMAT(' Molecular equilibrium was treated by GGChem')
20182 FORMAT(' Electronpressure for continuum opacities was',
     &          ' from GGChem')
 2019 FORMAT(' Molecular equilibrium was by Gibbs Energy Minimisation')
  256 FORMAT(' TURBULENCE PRESSURE IS NEGLECTED (PBETA<=0.)')
  257 FORMAT(' TURBULENCE PRESSURE IS INCLUDED AND PBETA=',F5.2)
  250 FORMAT(' CONVECTION HAS BEEN INCLUDED IN THIS MODEL; ISTRAL=',I3)
  251 FORMAT(' CONVECTION HAS  N O T  BEEN INCLUDED IN THIS MODEL; '
     *  ,'ISTRAL=',I3)
  252 FORMAT(' LINE BLANKETING HAS  N O T  BEEN INCLUDED IN THIS MODEL;'
     * ,' ILINE=',I3)
 2529 FORMAT(' CIA described by Linskys formulas was included')
  253 FORMAT(' LINE BLANKETING HAS BEEN INCLUDED IN THIS MODEL;'
     * ,' ILINE=',I3)
 2531 FORMAT(' THE MASS WAS ASSUMED TO BE RELM =',F5.1)
 2539 FORMAT(' -- but this computation is plane parallel ')
 2541 FORMAT(' For',f5.0'<T<',f5.0,'K',f6.1,
     * '-',f6.1,' % of C2H2 was assumed to be grains, and'/,
     *  ' for',f5.0'<T<',f5.0,'K',f6.1,
     * '-',f6.1,' % was assumed to be molcular C2H2')
 2534 FORMAT(' THE OS SAMPLING HAVE BEEN PERFORMED IN',I3,' INTERVALS')
 2535 FORMAT(' FROM',F6.1,' CM-1 TO',F9.1,' CM-1')
 2536 FORMAT(' (..which is identical to from',F9.1,'  to',F6.1,' mu)')
 2537 FORMAT(' THE CHOSEN INTERVAL-BEGINNING AND STEPLENGTH IN CM-1:')
 2538 FORMAT(8F9.1)
  254 FORMAT(' THE STROEMGREN EQUATION HAS BEEN USED FOR THE UPPERMOST',
     *I4,' POINTS')
  255 FORMAT(////' THE FOLLOWING MODEL WAS OBTAINED AFTER',I3,
     *' ITERATION(S)')
  202 FORMAT(//'  LOG. ABUNDANCES USED IN MODEL CALCULATIONS'/2X,'H'
     *,5X,'HE',4X,'C',5X,'N',5X,'O',5X,'NE',4X,'NA',4X,'MG',4X,'AL',4X,
     *'SI',4X,'S',5X,'K',5X,'CA',4X,'CR',4X,'FE',4X,'NI',4X,'TI')
  203 FORMAT (20F6.2)
  204 FORMAT(//' C O R R E C T I O N S  I N  T H E  L A S T ',
     *' I T E R A T I O N')
  205 FORMAT(' K',' LOG(TauR)',2X,'TAUROSS',6X,'T',7X,'DELTA(T)',5X,
     *'FCONV',4X,'DELTA(FCONV)',2X,'K')
  206 FORMAT(I3,F7.2,1PE11.2,0P2F11.2,1PE12.3,E12.2,I5)
  207 FORMAT(//' M O D E L  A T M O S P H E R E   (CGS UNITS)')
  208 FORMAT(3X,' K',4X,'TAUROSS',3X,'TAU(5000)',2X,'GEOM. DEPTH',5X,
     *'T',8X,'PE',10X,'PG',9X,'PRAD',8X,'PTURB',5X,'KAPPAROSS',5X,'K')
  209 FORMAT(I5,1P2E12.4,E13.4,0PF9.2,1P5E12.4,I4)
 2061 FORMAT(//' S U M   O F   P A R T I A L    P R E S S U R E S')
C23456789 123456789 123456789 123456789 123456789 123456789 123456789 123456789
 2063 FORMAT('  K  P_MOL, P_NEU_HCNO, P_ION_HCNO, P_NEU_HE'
     &,' P_ION_HE, P_NON_HHECNO, P6_ION PG_JON, P6 PHe')
 2071 FORMAT(//' M A S S  L O S S AND S P H E R E AND  L E V I T A T',
     *' I O N')
 2081 FORMAT(2X,' K',2X,'TauRoss',2X,'log(tau)',2X,'density,g/cm3',2X,
     *'Z,cm',2x,'T',7x,'arad',5X,'dpr/dz',4X,'V-loss,km/s',3x,'rossos'
     * ,4x,'p-rossos',6x,'cross')
 2091 FORMAT(I5,1PE11.2,0PF6.2,1P2E11.2,0PF7.0,1P2E11.2,0PF8.4,
     * 1P3E12.3)
  210 FORMAT(//' T H E R M O D Y N A M I C A L  Q U A N T I T I E S ',
     *' AND  C O N V E C T I O N  (CGS UNITS)')
  211 FORMAT(2X,' K',3X,'TAUROSS',3X,'DENSITY',5X,'MU',9X,'CP',10X,
     *'CV',7X,'ADGRAD',9X,'Q',7X,'SOUND VEL.',2X,'CONV. VEL.',1X,
     *'FCONV/F',3X,'K')
  212 FORMAT(I4,1P2E11.3,0PF8.3,6(1PE12.3),0PF9.5,I3)
  213 FORMAT(//' L O G A R I T H M I C  M O L E C U L A R ',
     *' P A R T I A L  P R E S S U R E S   (CGS UNITS)')
 2131 FORMAT(//' L O G A R I T H M I C  M O L E C U L A R ',
     *' P A R T I A L  P R E S S U R E S   (Tsuji)')
 2132 FORMAT(//' L O G A R I T H M I C  M O L E C U L A R ',
     *' P A R T I A L  P R E S S U R E S   (GGCHEM)')
 2133 FORMAT(//' SELECTED L O G A R I T H M I C  M O L E C U L A R ',
     *' P A R T I A L  P R E S S U R E S  from GGCHEM')
  214 FORMAT(' K',3X,'P(H)',2X,'P(H-)',2X,'P(H2)',2X,'P(H2+)',1X,
     *'P(H2O)',1X,'P(OH)',2X,'P(CH)',2X,'P(CO)',2X,'P(CN)',2X,'P(C2)',2X
     *,'P(N2)',2X,'P(O2)',2X,'P(NO)',2X,'P(NH)',1X,'P(TIO)',4X,'K')
  215 FORMAT(I3,15f8.3,2X,I3)
 2141 FORMAT(' K',2X,'TiO',5X,'TiO2',4X,'TiC2',4X,'TiO-KE',5X,
     *    'P(He)',3x,'P(HI)',3x,'P(Hx2)',3X,'P6',6X,'PG',5X,' K')
 2151 FORMAT(I3,9F8.3,2X,I3)
  216 FORMAT(' K',4X,'C2H2',4X,'HCN',5X,'C2H',5X,'HS',6X,'SIH',5X
     * ,'C3H',5X,'C3',6X,'CS',6X,'SIC',5X,'SIC2',4X,'NS',6X,'SIN',5X
     * ,'SIO',5X,'SO',6X,'S2',6X,'SIS',6X,'K')

 2161 FORMAT(' K',3x,' VO ',3x,'ZrO',4x,'CaH',4x,'LaO',5x,'CH4',4x
     * ,'CH2',4x,'CH3',4x,'NH3',4x,'CO2',4x,'Si2C',3x,'SiO2',3x
     * ,'H2S',4x,'CS2',4x,'CaOH',3x,'NO2',4x,'AlH',5x,'K ')

  217 FORMAT(I3,16F8.3,2X,I3)
 2171 FORMAT(' K',3x'AlO ',3x,'SiH4',3x,'SO2',4x,'YO',5x,'C5H',4x
     * ,'C4H',4x,'C4',5x,'C5 ',4x,'C6H ',3x,'C4H6',3x,'C6H2',3x,'C6H4'
     * ,3x,'C10H7',2x,'HC5N',3x,'HC7N',3x,'HC9N',3x,'K')

 2181 FORMAT(' K',3x,'HC11N',2x,'C4H4S',2x,'C4H4O',2x,'C5H5N',2x
     * ,'C6H4',3x,'C6H5O',2x,'C6H6O',2x,'C10H8',2x,'C10H16',1x,
     * 'C14H10a','C14H10p','C18H12t','C18H12b','C22H14c','C24H12'
     * ,1x,'C106H56','K')

  218 FORMAT(//' I O N I Z A T I O N  C O N D I T I O N S  AND ',
     *' A B S O R P T I O N  M E C H A N I S M S')
  219 FORMAT(1H1)
  220 FORMAT(/' ****************'/' * TAU=',F8.4,' *'/
     *' ****************')
  221 FORMAT(/' T=',F7.0,'  PE=',1PE9.2,' lag:',I3,' lg10_tau(kr)='
     #    ,0pf7.2)
  222 FORMAT(' ELEMENT  ABUNDANCE'
     *                      ,' ELCONT IONIZATION FRACTIONS',17X,
     *'PARTITION FUNCTIONS'/30X,'I',7X,'II',6X,'III',5X,'IV',12X,
     *'I',9X,'II',8X,'III',7X,'IV')
  223 FORMAT(6X,A2,1PE12.3,0PF6.3,4(F8.4))
  224 FORMAT(1H+,62X,4(1PE10.2))
 2250 FORMAT(////16X,'F R A C T I O N S  O F  C O N T I N U O U S  A B',
     *' S O R P T I O N  A N D  S C A T T E R I N G')
  225 FORMAT(' WAVELENGTH   ABS       SCAT    ',16(1X,A5))
2251  FORMAT('  W-mu log->ABS SCAT',3x,16A7)
2252  FORMAT(' k-depth-point in atmosphere:',i3,' ~log(tau_ross)=',f8.2)
2253  FORMAT(' Units: log_10 of values of opacity in cm^2/g*' )
  226 FORMAT(F11.0,1p2E10.3,0p16F6.3)
2261  FORMAT(F6.2,18f7.2)
2871  format(' wn_mu cont.op line-op. log_partp*akapmol for the',
     *        i4,' molecules:',15(2x,a4,1x))

288   format(///' O P A C I T Y   OF   O S - M O L E C U L E S',
     *  '  in log-cm^2/g-*')
287   format('  log(tau)  cont.op  line-op. partp*akapmol for:'
     *        ,15(2x,a4,1x))
286   format(i3,f7.2,15f7.2)
2861   format(i3,2f7.2,1p11e10.3,/10e10.3)
2862   format(1p13e10.3)
2863   format(f7.2,16f7.2)
285   format(' os-wn',i5,':',f8.1,' (=',f8.4,' mu)')
C285   format(' os-wn',i5,':',f8.1)
  227 FORMAT(//' F L U X E S (PHYSICAL FLUXES IN ERGS/S/CM**2/ANGSTROM)'
     */)
  228 FORMAT(4(6X,'LAMBDA',5X,'FLUX',7X,'MAGN'))
  229 FORMAT(4(F12.0,1PE11.2,0PF9.3))
  260 FORMAT(////' MOLECULES OTHER THAN H2 AND H2+ HAVE NOT BEEN',
     *' CONSIDERED IN THE TEMPERATURE - ELECTRON PRESSURE - PRESSURE',
     *' BALANCE')
 2698 FORMAT(1H0/' (UBV TRANSMISSION FUNCTIONS AFTER MATTHEWS +',
     *' SANDAGE.  AIR MASS = 1)')
  270 FORMAT(' G I A N T  L I N E  C O L O U R S')
  271 FORMAT(8X,'U - B =',F8.3//9X,'B - V =',F8.3//9X,'U - V =',F8.3
     *////)
  272 FORMAT(' TENTATIVE CONTINUUM COLOURS ',
     *' (R AT',F6.0,'A AND I AT 9000A)'//9X,
     *'R - I =',F8.3,//9X,'V - R =',F8.3//9X,'V - I =',F8.3)
  273 FORMAT(////' U =',F10.3,'  B =',F10.3,'  V =',F10.3,'  R =',F10.3,
     *'  I =',F10.3)
  300 FORMAT(/' TEFF=',F6.0,' LOG G=',F5.1,2X,6A4/)
      RETURN
         END
C
      SUBROUTINE MAINB
      implicit real*8 (a-h,o-z)
C     
      include 'parameter.inc'
C     
      real*8 krome_tmax,krome_photo_scale
      INTEGER K_RADEQ
      COMMON /UTPUT/IREAD,IWRIT
      COMMON /CG/GRAV,KONSG /CTEFF/TEFF,FLUX
      COMMON /CSTYR/K_RADEQ,NOCONV 
      COMMON /CXMAX/XMAX /CTAUM/TAUM
      COMMON /MIXC/PALFA,PBETA,PNY,PY /CVFIX/VFIX                          
      COMMON /CANGLE/XMY(6),XMY2(6),H(6),MMY
      COMMON /CARC1/ISTRAL,IDRAB1,IDRAB2,IDRAB3,IDRAB4,IDRAB5,IDRAB6,
     &              IARCH
      COMMON /CLINE4/ILINE
      COMMON /NATURE/BOLTZK,CLIGHT,ECHARG,HPLNCK,PI,PI4C,RYDBRG,
     *STEFAN
      COMMON /CSPHER/TAURAT,RADIUS,RR(NDP),NCORE 
      COMMON /CPOLY/FACPLY,MOLTSUJI
      COMMON /CMETBL/METBL
      COMMON /MASSE/RELM
      COMMON /CMETPE/ PPEL(NDP), METPE
      COMMON /CLEVETAT/GEFF(NDP),PPRG(NDP),AMLOSS
      COMMON /CLIN/lin_cia
      COMMON /CORRECT/TDIFF,TCONV,KORT
      COMMON /TAUC/TAU(NDP),DTAULN(NDP),JTAU
      COMMON /STATEC/DUM1(10*NDP),TAULN(NDP),RO(NDP),NTAU,ITER
      COMMON /Cspec/spec(nwl,3),ispec
      common /cosexp/ lops,nops
      common /dpeset/ dpein,dtin
      common /cirinp/steff,reflect,f_irrad,h_irrad,
     > wlambda,bstar,spectrum_scale,irrinp,irrin,input_star_spec
      common /irradcs/Pstar(ndp),rstar, semimajor,tbottom
      common /ch4/ nch4
      common /noneq/ conv_crit,krome_on,krome_photo_on,
     >  krome_photo_scale,mixing_on
      common /noneq_time/ dt_start,dt_max,dt_inc,krome_tmax
      common /noneq_output/ krome_debug,krome_return
      common /noneq_initabund/ krome_init_abund_on
      common /krome_solve_params/ initmd, conv_rate
      common /starspec/ stellar_spectrum(nwreal),index_wlambda
      common /conv_help/ abund_freq,icalc_abund
      integer :: ivirga_on, cndnsa, clouds, latent
      common /virga/ ivirga_on, cndnsa, clouds, latent
      DATA TSUN,GSUN,RSUN/5800.,4.44,7E10/
      character(len=200) :: spectrum_file
      character(len=200) :: readin_line
      character(len=1),parameter :: sep=' '
      real*8 :: dummy_wl, first_wl_spec
      integer :: ios_ab
      integer :: sep_pos
C INITIATIONS
      HPLNCK=6.62554E-27
      BOLTZK=1.38054E-16
      CLIGHT=2.997925E10
      ECHARG=4.80298E-10
      RYDBRG=1.097373E5
      STEFAN=5.675E-5
      PI=3.14159265
      PI4C=PI*4./CLIGHT
C
C LOGICAL UNITS
      IREAD=5
      IWRIT=7
C
C TEMPERATURE, GRAVITATION
      READ(5,62) TEFF,G,IDRAB1,IDRAB2,IDRAB3,IDRAB4,IDRAB5,IDRAB6,RELM
C KONV, K_RADEQ
      ISTRAL=0
      READ(5,631) NOCONV,XMAX,TAUM
      IF(TAUM.EQ.0.) TAUM=50.
      IF(XMAX.EQ.0.) XMAX=1.E10
      READ(5,63) AMLOSS,LIN_CIA
C ILINE removed as an input parameter 2026-08-20 (confirmed dead: the
C GLAMD/XLINLO/XLINUP-gated behavior it used to control in SETDIS was
C unreachable, XLINLO/XLINUP were never assigned anywhere in this file).
C Hardcoded to 1 (every existing deck's value) rather than dropped
C entirely, since it still round-trips through the binary .arciv archive
C format (WRITE(IARCH)/READ(IARCH) in ARCHIV/LISTMO/OLDARC) -- keeping
C this assignment preserves that binary layout unchanged.
      ILINE = 1
      READ(5,51) K_RADEQ,KONSG,KORT,TDIFF,TCONV
      read(5,635) nops,dpein,dtin,metpe
C CONVECTION PARAMETERS
      READ(5,50) PALFA,PBETA,PNY,PY,VFIX
C
C MY POINTS  (warning: there are other variables with the same names xmy,h...)
C                      
C
      READ(5,512) MMY,NCORE,KDIFF
      read(5,1233) abund_freq
      read(5, 1234) irrin,steff,rstar,semimajor,f_irrad,
     > input_star_spec,spectrum_scale

      if (irrin == 1) then
      print*, "Irradiation is turned on"
       if (input_star_spec==1) then
        print*, 'Using input spectrum for irradiation'
        spectrum_file = trim("./data/stellar_spectrum.dat")
        stellar_spectrum = 0.0d0
        print*, "Stellar specturm scaling set to", spectrum_scale    
        open(unit=20, file=spectrum_file, status='old', action='read')
        index_wlambda = 1
        do
        read(20,'(A200)',iostat=ios_ab) readin_line
        readin_line = trim(adjustl(readin_line))
        if (ios_ab /= 0) exit
        if (trim(readin_line(1:1)) == '#') cycle
        sep_pos = index(trim(readin_line), sep)
        if (sep_pos > 1) then
            read(readin_line(1:sep_pos-1), *) dummy_wl
            read(readin_line(sep_pos+1:), *)
     >       stellar_spectrum(index_wlambda)
            if (index_wlambda == 1) first_wl_spec = dummy_wl
            index_wlambda = index_wlambda + 1
        endif
        if (index_wlambda > nwreal+1) then
          print*, "Warning: more lines in stellar spectrum file than expected. ' 
     >     'Stopping reading at ", nwreal, " lines."
          exit

        end if
 
        enddo
        close(20)
        print*, "Stellar spectrum read:", index_wlambda-1, "points.",
     >    " First entry: wl =", first_wl_spec,
     >    " flux =", stellar_spectrum(1)

       else
      print*, 'Using blackbody spectrum for irradiation'
      print*, "Stellar effective temperature of ", steff, " Kelvin "
      print*, "Stellar radius of  ", rstar, " solar radii"
      print*, "Planet at ",semimajor, "AU from star" 
      
      endif
      
      else

      print*, "Irradiation is turned off" 
      end if   
      read(5, 1235) irrinp, tbottom, reflect, nch4
      if (irrinp == 1) then
      print*, "Modelling a rocky planet with a surface temperature of ", 
     * tbottom, " and a surface albedo of ", reflect
      end if
      read(5, 1236) krome_on, krome_photo_on, krome_photo_scale,
     > conv_crit, conv_rate, mixing_on
      read(5, 1240) krome_init_abund_on, initmd

      read(5, 1237) dt_start, dt_max, krome_tmax, dt_inc
      read(5, 1238) krome_debug,krome_return


      if (krome_on.eq.1) then
      print*, "Non-equilibrium Chemistry is turned on"
        if (krome_photo_on.eq.1) then
         print*, "Photorates included"
         print*, "with photo chemistry scaled by", krome_photo_scale
        endif
        if (mixing_on.eq.1) then
         print*, "Vertical mixing (eddy diffusion) is turned on"
        else
         print*, "Vertical mixing (eddy diffusion) is turned off"
        endif
      else
      print*, "Non-equilibrium Chemistry is turned off"
      endif
      if (krome_init_abund_on.eq.1) then
        print*, "Initial abund. mode on: Reading krome_init_abund.dat"
      else
        print*, "Initial abund. mode off: using GGchem abundances"
      endif
      read(5, 1239) ivirga_on, cndnsa, clouds, latent
      if (ivirga_on.eq.1) then
       print*, "Virga cloud model is turned on"
      else
       print*, "Virga cloud model is turned off"
      endif
      if (ivirga_on.eq.1 .and. cndnsa.eq.1) then
       print*, "Condensate elemental depletion (CNDNSA) is turned on"
      endif
      if (ivirga_on.eq.1 .and. clouds.eq.1) then
       print*, "Cloud opacity (CLOUDS, x_virga/s_virga) is turned on"
      endif
      if (ivirga_on.eq.1 .and. latent.eq.1) then
       print*, "Moist convection (LATENT) is turned on"
      endif
      FLUX=STEFAN*TEFF**4/PI
      GRAV=10.**G
      RELRAD=0.5*(log10(RELM)+GSUN-G)
      RELLUM=4.*log10(TEFF/TSUN)+2.*RELRAD
      RELATM=-3.+log10(TSUN/TEFF/RELM)+0.5*RELLUM
      BOLMAG=4.72-2.5*RELLUM
      RADIUS=RSUN*10.**RELRAD
      DO 100 K=1,NDP
100   RR(K)=RADIUS
      TAURAT=10.**(0.1*KDIFF-0.01)
      ACALL = 0.0D+0
      BCALL = 1.0D+0
      CALL GAUSI(MMY,ACALL,BCALL,H,XMY)
      DO 110 I=1,MMY
110   XMY2(I)=XMY(I)**2
C
C TAU SCALE
      CALL TAUSCA
C
C NTAU is number of depth points in input-model. JTAU is number of depth
C points demanded in the input-file (input tauscale). In most model
C computations, these two numbers will be identical, but if more (or
C less) depth points are wanted to be computed compared to the input model,
C the values from the ntau layers of the input model will be scaled
C (inter/extra-polated)to the jtau layers of the new model to estimate a
C new model as a starting model for the iterations.
C
      IF (NTAU.NE.JTAU) CALL SCALEMOD
      DO 200 K=1,NTAU
      TAULN(K)=log(TAU(K))
200   CONTINUE
C
      RETURN
50    FORMAT(5(7X,F8.0))
C K_RADEQ's value is typed one column further right than KONSG/KORT's
C (one space after '=' instead of two, e.g. "MIHAL = 101" vs
C "KONSG =  0"), so its field is unrolled here as 8X,I3,4X instead of
C the 7X,I3,5X used for KONSG/KORT. Previously all three shared 7X,I3,5X
C via the 3(...) repeat, which silently dropped K_RADEQ's last digit for
C any 3-digit value (101 read as 10, 124 read as 12, etc.) since the
C I3 window started one column before the digits actually began.
51    FORMAT(8X,I3,4X,7X,I3,5X,7X,I3,5X,7X,F8.0,7X,F8.0)
512   FORMAT(3(7X,I3,5X))
1233  FORMAT(7X,I3)
1234  format(1(7X,I4,4X), 4(7X, F8.0), 1(7X,I4,4X), 1(7X,E8.1))
1235  format(1(8X,I4,3X), 2(7X, F8.0), 1(7X, I2))
52    FORMAT(20X,'LOG G  =',F10.2,10X,'LOG (ATM/R) =',F5.2,10X,
     & 'LOG (R/RSUN)=',F5.2)
53    FORMAT(/20X,'PALFA  =',F10.2)
54    FORMAT(20X,'PBETA  =',F10.2)
55    FORMAT(20X,'PNY    =',F10.0)
56    FORMAT(20X,'PY     =',F10.3)
57    FORMAT(20X,'KRADEQ =',I5)
571   FORMAT(20X,'KONSG  =',I5,'  KORT  =',I5,'  TDIFF  =',F8.0)
58    FORMAT(20X,'MYPNTS =',I10,'(for spherical only)')
59    FORMAT(/20X,'NOCONV =',I10)
60    FORMAT('0* MODEL PARAMETERS')
61    FORMAT(/20X,'TEFF   =',F10.0,10X,'LOG (L/LSUN)=',F5.2,10X,
     & 'BOLOM. MAGN.=',F6.2)
62    FORMAT(2(7X,F8.0),7X,6A4,6X,F8.0)
621   FORMAT(2(7X,F8.1),7X,6A4,6X,F8.1)
631   FORMAT(7X,I3,12X,E8.1,7X,f8.0)
632   FORMAT(7X,I3,12X,1pE8.1,7X,0pf8.1,7x,f8.1,7x,I3)
63    FORMAT(7X,E8.1,12X,I3)
633   FORMAT(7X,I3,12X,1pE8.1,3(7X,I3))
634   FORMAT(2(7X,F8.1),2(7X,f8.4))
635   FORMAT(7x,i3,12x,f7.5,8x,f7.5,8x,i3)
64    FORMAT(/20X,'NCORE  =',I10/20X,'KDIFF  =',I10)
65    FORMAT(20X,'M/MSUN =',F10.1)
66    FORMAT(20X,'XMAX   =',1PE10.2)
67    FORMAT(20X,'TAUM   =',F10.2)
68    FORMAT(20X,'METBL  =',I10)
69    FORMAT(20X,'FACPLY =',F10.3)
1236  FORMAT(7X,I3,12X,I3,12X,E8.1,7X,E8.1,7X,E8.1,7X,I3)
1237  FORMAT(7X,E8.1,7X,E8.1,7X,E8.1,7X,F8.2)
1238  FORMAT(7X,I3,12X,I3)
1239  FORMAT(7X,I3,12X,I3,12X,I3,12X,I3)
1240  FORMAT(7X,I3,12X,I3)
      END
C
      SUBROUTINE MATINV(A,N)
      implicit real*8 (a-h,o-z)
C
C 'MATINV' IS A STANDARD ROUTINE FOR MATRIX INVERSION (USED IN THE
C MIHALAS CODE). 'MATINV' ASSUMES THAT A(J,J) IS NONZERO AND MAKES
C NO PIVOTING. THIS IS SOMETIMES ADVANTAGEOUS FOR THE NUMERICAL
C ACCURACY (IN THE MARCS CODE FOR INSTANCE).
C
      include 'parameter.inc'
      DIMENSION A(NDP,NDP)
C
      IF(N.EQ.1)GOTO 25
      DO 5 I=2,N
      IM1=I-1
      DO 2 J=1,IM1
      JM1=J-1
      if (A(J,J) == 0.0) A(J,J) = 1.0e-30
      DIV=A(J,J)
      SUM=.0
      IF(JM1.LT.1)GOTO 2
      DO 1 L=1,JM1
    1 SUM=SUM+A(I,L)*A(L,J)
    2 A(I,J)=(A(I,J)-SUM)/DIV
      DO 4 J=I,N
      SUM=.0
      DO 3 L=1,IM1
    3 SUM=SUM+A(I,L)*A(L,J)
      A(I,J)=A(I,J)-SUM
    4 CONTINUE
    5 CONTINUE
      DO 13  II=2,N
      I=N+2-II
      IM1=I-1
      IF(IM1.LT.1)GOTO 13
      DO 12 JJ=1,IM1
      J=I-JJ
      JP1=J+1
      SUM=.0
      IF(JP1.GT.IM1)GOTO 12
      DO 11 K=JP1,IM1
   11 SUM=SUM+A(I,K)*A(K,J)
   12 A(I,J)=-A(I,J)-SUM
   13 CONTINUE
      DO 17 II=1,N
      I=N+1-II
      DIV=A(I,I)
      IP1=I+1
      IF(IP1.GT.N)GOTO 17
      DO 16 JJ=IP1,N
      J=N+IP1-JJ
      SUM=.0
      DO 15 K=IP1,J
   15 SUM=SUM+A(I,K)*A(K,J)
      A(I,J)=-SUM/DIV
   16 CONTINUE
   17 A(I,I)=1./A(I,I)
      DO 24 I=1,N
      DO 23 J=1,N
      K0=MAX0(I,J)
      IF(K0.EQ.J)GOTO 22
      SUM=.0
   20 DO 21 K=K0,N
   21 SUM=SUM+A(I,K)*A(K,J)
      GOTO 23
   22 SUM=A(I,K0)
      IF(K0.EQ.N)GOTO 23
      K0=K0+1
      GOTO 20
   23 A(I,J)=SUM
   24 CONTINUE
      RETURN
   25 A(1,1)=1./A(1,1)
      RETURN
      END
C
      SUBROUTINE MODJON(JONTYP,IOUTS)
      implicit real*8 (a-h,o-z)
      include 'parameter.inc'
C
C 'JONTYP' DETERMINES THE QUALITY OF THE IONIZATION EQUILIBRIUM COMPUTED
C IN JON.
C
C JONTYP.LE.0  A NUMBER OF ELEMENTS AND IONIZATION STAGES ARE DISREGARDE
C        EQ.1  PARTITION FUNCTIONS ARE TAKEN CONSTANT OR TEMPERATURE DEP
C              ONLY, AS SPECIFIED IN INJON-DATA. ELEMENTS AND IONIZATION
C              STAGES AS SPECIFIED IN INJON-DATA.
C       .EQ.2  FULL PARTITION FUNCTIONS, ASYMTOTIC PART ACCORDING TO
C              BASHEK ET AL.
C       .GE.3  FULL PARTITION FUNCTIONS, ASYMTOTIC PART ACCORDING TO
C              FISCHEL ET AL. ALL POSSIBLE ELEMENTS AND IONIZATION STAGE
C              ARE TAKEN INTO ACCOUNT.
C
C EACH INCREASE OF JONTYP CORRESPONDS TO AN ADDING OF THE QUALITY CITED
C ON TOP OF PREVIOS ONES.
C
C IOUTS .EQ.0  NO PRINT OUT OF NEW JON-PARAMETERS
C       .GT.0  PRINTOUT OF NEW JON-PARAMETERS
C

      COMMON /CI3/DUM(885),IDUM(215),IFISH
      COMMON /CI4/TMOLIM,IELEM(16),ION(16,5),MOLH
      COMMON /CI6/TP,IQFIX(16,5),NQTEMP
      DIMENSION IELS(16),IONS(16,5),IQFS(16,5)
      DATA JONOLD/1/,IMAX/16/,JMAX/5/
      INTEGER MOLH
C
C CHECK IF READY
      IF(JONTYP.EQ.JONOLD) RETURN
      IF(JONTYP.GT.3.AND.JONOLD.EQ.3) RETURN
      IF(JONTYP.LT.0.AND.JONOLD.EQ.0) RETURN
      TP=0.
      IF(JONTYP.LT.JONOLD) GO TO 60
C
C ZERO TO ONE
      IF(JONOLD.GT.0) GO TO 20
      DO 10 I=1,IMAX
      IELEM(I)=IELS(I)
      DO 10 J=1,JMAX
      ION(I,J)=IONS(I,J)
10    CONTINUE
      JONOLD=1
      IF(JONOLD.EQ.JONTYP) GO TO 90
C
C ONE TO TWO
20    IF(JONOLD.GT.1) GO TO 30
      DO 21 I=1,IMAX
      DO 21 J=1,JMAX
      IQFS(I,J)=IQFIX(I,J)
      IQFIX(I,J)=2
21    CONTINUE
      IFISH=0
      JONOLD=2
      IF(JONOLD.EQ.JONTYP) GO TO 90
C
C TWO TO THREE
30    IF(JONOLD.GT.2) GO TO 90
      IFISH=1
      DO 31 I=1,IMAX
      IELS(I)=IELEM(I)
      IELEM(I)=1
      DO 31 J=1,JMAX
      IONS(I,J)=ION(I,J)
      ION(I,J)=1
31    CONTINUE
      JONOLD=3
      GO TO 90
C
C THREE TO TWO
60    IF(JONOLD.LT.3) GO TO 70
      IFISH=0
      DO 61 I=1,IMAX
      IELEM(I)=IELS(I)
      DO 61 J=1,JMAX
      ION(I,J)=IONS(I,J)
61    CONTINUE
      JONOLD=2
      IF(JONOLD.EQ.JONTYP) GO TO 90
C
C TWO TO ONE
70    IF(JONOLD.LT.2) GO TO 80
      DO 71 I=1,IMAX
      DO 71 J=1,JMAX
      IQFIX(I,J)=IQFS(I,J)
71    CONTINUE
      JONOLD=1
      IF(JONOLD.EQ.JONTYP) GO TO 90
C
C ONE TO ZERO
80    IF(JONOLD.LT.1) GO TO 90
      DO 81 I=1,IMAX
      IELS(I)=IELEM(I)
      DO 81 J=1,JMAX
      IONS(I,J)=ION(I,J)
81    CONTINUE
      ION(2,2)=0
      ION(3,3)=0
      IELEM(4)=0
      IELEM(6)=0
      IELEM(7)=0
      ION(8,3)=0
      ION(9,3)=0
      ION(9,4)=0
      ION(10,3)=0
      IELEM(11)=0
      IELEM(12)=0
      IELEM(13)=0
      IELEM(14)=0
      IELEM(16)=0
      ION(15,3)=0
      JONOLD=0
C
C RETURN
90    CONTINUE
      IF(IOUTS.GT.0) CALL INJON(2)
      RETURN
      END
C
      SUBROUTINE MOL(T,PE,G2,GC,GN,GO,ABUC,ABUO,ABUN,
     &               XIH,XKHM,XIHM,XNEN,F1,F2,F3,F4,F5)
      implicit real*8 (a-h,o-z)
      include 'parameter.inc'
C
C        THIS ROUTINE COMPUTES DISSOCIATION EQUILIBRIA FOR THE MOLECULES H2,H2+
C        H2O,OH,CH,CO,CN,C2,O2,N2,NH AND NO WITH H,H-,H+,C,C+,O,O+,N,N+ CON-
C        SIDERED, USING A NEWTON-RAPHSON SCHEME. SOME FEATURES COME FROM THE
C        MONSTER AND FROM MIHALAS, METH. COMP. PHYS. 7,1.
C
C        G2=N(HII)/N(HI), GC=N(CII)/N(CI) ETC.
C        ABUC= THE NUMBER OF CARBON NUCLEI PER HYDROGEN NUCLEUS, ABUO AND ABUN
C        ARE THE CORRESPONDING VALUES FOR OXYGEN AND NITROGEN.
C        XIH = THE IONIZATION ENERGY OF HYDROGEN
C        XIHM= THE 'DISSOCIATION ENERGY' OF H-
C        XKHM= THE 'DISSOCIATION CONSTANT' OF H-
C        XNEN= THE NUMBER OF ELECTRONS PER UNIT VOLUME FROM ELEMENTS OTHER THAN
C        HYDROGEN, CARBON, OXYGEN AND NITROGEN.
C
C        THE SUBSCRIPT IN AKD(I),PK(I)  HAS THE FOLLOWING MEANING
C        I=1 H-, 2 H2, 3 H2+, 4 H2O, 5 OH, 6 CH, 7 CO, 8 CN, 9 C2, 10 N2,
C         11 O2, 12 NO, 13 NH, 14 C2H2, 15 HCN, 16 C2H, 17 -, 18 HS
C         19 SIH, 20 C3H, 21 C3, 22 CS, 23 SIC, 24 SIC2, 25 NS
C         26 SIN, 27 SIO, 28 SO, 29 S2, 30 SIS, 31 TiO, 32 TiO2, 33 TiC2
C        WHEREAS AKA, AK1 - AK4  HAVE  I=I-1  (CF. LOOP 100)
C
C        NMOL IS THE NUMBER OF MOLECULES CONSIDERED
C
C        THIS ROUTINE CALLS MOLMAT AND AINV3
C        THE DATA FOR COMPUTING THE DISSOCIATION CONSTANTS ARE FROM TSUJI
C        (ASTRON. ASTROPHYS.  23,411 (1973))
C        WITH CORRECTIONS OF NH(TO D0=3.46 EV),
C        BG 831114.
C
C     841210 KE:  CHANGED DISS.EN. FOR CS  WITH -0.5 EV ( IN AK1 )
C     950625 UGJ: CHANGED DISS.EN. FOR TIO TO 6.89 EV (Costes 95) BY CHANGING
C                 AK1(30) FROM 8.5956 (Tsuji_73_D0=7.26eV) to 8.2256
C     950625 UGJ: CHANGED DISS.EN. FOR CN TO 7.77 EV (Costes 94) BY CHANGING
C                 AK1(6) FROM 8.2793 (Tsuji_73_D0=7.9eV) to 8.1493
C
C        THE ROUTINE GIVES FH, FC, FO, FN, FE. FH=P(HI)/PH, FC=P(CI)/PH ETC.,
C        WHERE PH=NH*KT (NH IS THE NUMBER OF HYDROGEN NUCLEI PER CM3).
C
      DOUBLE PRECISION AKA(32),AK1(32),AK2(32),AK3(32),AK4(32),AKD(33),
     & PK(33),TH,WKH,WKC,WKN,WKO,FH,FC,FN,FO,FE,FS,FK,FT,FF(8),
     & CAM,ROOT,EMAX,DIFF,A(8,8),F(8),D(8),S,R,PELLE(4),PALLE(4),
     & R1,R2,R3,R4,R5,ROT(4),ZIM(4),X02AAF
C     & CAM,ROOT,EMAX,DIFF,A(7,7),F(7),D(7),S,R,PELLE(4),PALLE(4),
C ARGUMENTS TO STATEMENT FUNCTION 880916, apollo
      DOUBLE PRECISION X,DX
      EQUIVALENCE (FF(1),FH),(FF(2),FC),(FF(3),FO),(FF(4),FN),
     & (FF(5),FE),(FF(6),FS),(FF(7),FK),(FF(8),FT)
      dimension qr(22),tqr(22),ptio(ndp)
     &          ,xnti1(ndp),xnti2(ndp)
      DIMENSION B1(5),B2(5),DIS(10)
      COMMON /CMOL1/EH,FFE,FFH,FHE,FFC,FCE,FFN,FNE,FFO,FOE,FFK,FKE,
     &              FFS,FSE,FFT,FTE
      COMMON /CMOL2/PPK(33),NMOL
      COMMON /CI5/ abmarcs(18,ndp),ANJON(18,5),DUMT(99)
      COMMON /CMOLRAT/ FOLD(NDP,8),MOLOLD,KL
      common /ggchembool/ iggcall
      data tqr/1000., 1500., 2000., 2500., 3000., 3500., 4000., 4500.,
     &         5000., 5500., 6000., 6500., 7000., 8000., 9000., 10000.,
     &        12000., 14000., 16000., 18000., 20000., 50000./
      data qr/1.708, 1.911, 2.035, 2.097, 2.112, 2.091, 2.042, 1.972,
     &        1.887, 1.789, 1.684, 1.574, 1.462, 1.241, 1.032, 0.884,
     &        0.541, 0.330, 0.194, 0.111, 0.062, 0.001/
      DATA B1/2.6757,1.4772,0.60602,0.12427,0.00975/,
     *B2/2.9216,2.0036,1.7231,0.82685,0.15253/,
     *DIS/9.50,4.38,3.47,11.11,7.90,6.12,9.76,5.12,6.51,3.21/
      DATA AKA/12.739D0,11.206998D0,25.420D0,12.371D0,12.135D0,13.820D0,
     *12.805D0,12.804D0,13.590D0,13.228D0,12.831D0,12.033D0,
     +38.184D0,25.635D0,25.063D0,
     +0.0D0,12.019D0,11.852D0,40.791D0,25.230D0,13.436D0,12.327D0,
     +25.623D0,12.543D0,12.399D0,13.413D0,12.929D0,12.960D0,
     +13.182D0,13.398D0,27.901D0,27.018D0/
      DATA AK1/5.1172D0,2.7942767D0,10.522D0,5.0578D0,4.0760D0,11.795D0,
     *8.1493D0,6.5178D0,10.585D0,5.5181D0,7.1964D0,4.0935D0,
     +17.365D0,13.833D0,12.291D0,
     +0.0D0,4.2922D0,3.7418D0,21.762D0,14.445D0,8.0574D0,5.0419D0,
     +13.085D0,5.9563D0,5.4876D0,8.8710D0,6.0100D0,5.0952D0,
     +7.1147D0,8.2256D0,14.031D0,13.534D0/
      DATA AK2/1.2572D-1,-7.9196803D-2,1.6939D-1,1.3822D-1,1.2768D-1,
     *1.7217D-1,6.4162D-2,9.7719D-2,2.2067D-1,6.9935D-2,1.7349D-1,
     +1.3629D-1,2.1512D-2,1.3827D-1,-1.9036D-2,
     +0.0000D+0,1.4913D-1,1.5999D-1,9.3377D-1,1.2547D-1,1.8754D-1,
     +1.3941D-1,-5.5227D-2,2.0901D-1,9.5301D-2,1.5042D-1,1.6253D-1,
     +1.8027D-1,1.9300D-1,0.40873D0,0.42156D0,0.45875D0/
      DATA AK3/1.4149D-2,-2.4790744D-2,1.8368D-2,1.6547D-2,1.5473D-2,
     *2.2888D-2,7.3627D-3,1.2739D-2,2.9997D-2,8.1511D-3,2.3065D-2,
     +1.6643D-2,8.8961D-5,1.8122D-2,-4.4498D-3,
     +0.0000D+0,1.8666D-2,2.0629D-2,1.3863D-1,1.7390D-2,2.5507D-2,
     +1.9363D-2,-9.3363D-3,2.8986D-2,1.3369D-2,1.9581D-2,2.1665D-2,
     +2.4324D-2,2.5826D-2,5.7937D-2,6.1271D-2,6.6158D-2/
      DATA AK4/6.3021D-4,0.D0,8.1730D-4,7.7224D-4,7.2661D-4,1.1349D-3,
     *3.4666D-4,6.2603D-4,1.4993D-3,3.7970D-4,1.1380D-3,7.8691D-4,
     +-2.8720D-5,9.1645D-4,-2.3073D-4,
     +0.0000D+0,8.9438D-4,9.9897D-4,7.4549D-3,8.8394D-4,1.2735D-3,
     +9.6202D-4,-4.9876D-4,1.4621D-3,6.9396D-4,9.4828D-4,1.0676D-3,
     +1.2049D-3,1.2648D-3,2.9287D-3,3.1476D-3,3.3834D-3/
C
C STATEMENT FUNCTION FOR CORRECTIONS LIMITED TO FACTOR TWO
      ASUM(X,DX)=DMIN1(2.D0*X,DMAX1(0.5D0*X,X+DX))
C COMPUTATION OF DISSOCIATION CONSTANTS K(AB) (AKD) AND PE/K(AB) (PK).
      TMEM=T
      TH=5040.D0/T
      AKD(1)=XKHM
      PK(1)=PE/XKHM
      PELOG=LOG10(PE)
      DO 100 J=2,33
        M=J-1
        AKD(J)=AKA(M)-(AK1(M)-(AK2(M)-(AK3(M)-AK4(M)*TH)*TH)*TH)*TH
        PK(J)=PELOG-AKD(J)
100   CONTINUE
      PK(4)=PELOG+PK(4)
      PK(14)=2.0*PELOG+PK(14)
      PK(15)=PELOG+PK(15)
      PK(16)=PELOG+PK(16)
      PK(20)=2.0*PELOG+PK(20)
      PK(21)=PELOG+PK(21)
      PK(24)=PELOG+PK(24)
      PK(32)=PELOG+PK(32)
      PK(33)=PELOG+PK(33)
      DO 101 J=2,33
101   PK(J)=10.D0**PK(J)

        thta=5040./t
*
* find the ratio  u(Ti II)/u(Ti I)  by interpolating in array qr
*
      
        j=1
        do 662 jj=1,22-1
          if(t.le.tqr(jj)) goto 663
          j=jj
662     continue
663     uratio=qr(j) + (qr(j+1)-qr(j))/(tqr(j+1)-tqr(j))*(t-tqr(j))
*
* q1 is the ratio  n(Ti II)/n(Ti I)
*
        q1=.6667*t**2.5*uratio*exp(-6.82*11605./t)/pe
*
*
* q2 is the ratio  n(TiO)/n(Ti I)
*
         tiokp = 10.**akd(31)
*
* xnti1 is n(Ti I)    (i.e. per cm**3)
*
         ptio(kl) =  0.
         xnti1(kl) = 0.
         xnti2(kl) = 0.
C
      ANJON(17,2) = 1./(1.+1./q1)
      ANJON(17,1) = 1./(1.+q1)

C COMPUTATION OF STARTING VALUES FOR FH,FC ETC.
      XNENSK=XNEN-abmarcs(11,kl)*ANJON(11,2)-abmarcs(10,kl)*ANJON(10,2)
      GS=ANJON(11,2)/ANJON(11,1)
      GK=ANJON(10,2)/ANJON(10,1)
      GT=ANJON(17,2)/ANJON(17,1)
      AS=abmarcs(11,kl)/abmarcs(1,kl)
      AK=abmarcs(10,kl)/abmarcs(1,kl)
      AT=abmarcs(17,kl)/abmarcs(1,kl)
C
C START WITH VALUES OF FH,FC,FN,FO,FS,FK,FE FROM LAST ITTERATION
      IF (MOLOLD.EQ.1) THEN
         FH = FOLD(KL,1)
         FC = FOLD(KL,2)
         FN = FOLD(KL,3)
         FO = FOLD(KL,4)
         FS = FOLD(KL,5)
         FK = FOLD(KL,6)
         FE = FOLD(KL,7)
         FT = FOLD(KL,8)
         GO TO 159
      END IF
C
C ...OR ESTIMATE THESE VALUES...
      WKH=1.D0+G2+PK(1)
      WKC=1.D0+GC
      WKO=1.D0+GO
      WKN=1.D0+GN
C
C FH, FROM H=HI+HII+H2+H-
      FE=XNENSK
      CAM=FE*WKH/(2.D0*PK(2))
      ROOT=DSQRT(DABS(CAM*CAM+FE/PK(2)))
      FH=-CAM+ROOT
      FE=FH*(G2-PK(1))+XNENSK
      IF (FE.GT.0.D0) GO TO 110
      R=PK(2)/PK(1)/PK(1)
      CAM=(WKH*XNENSK/PK(1)-1.D0-2.D0*XNENSK*R)
      S=R-WKH/PK(1)
      CAM=CAM/2.D0/S
      ROOT=DSQRT(CAM*CAM-R*XNENSK*XNENSK/S)
      FE=-CAM-ROOT
      IF (FE.LT.0.) FE=-CAM+ROOT
      FH=(XNENSK-FE)/PK(1)
110   CONTINUE
C
C FN, FROM N=NI+NII+N2
      R1=PK(10)/FE
      R2=WKN
      R3=-abmarcs(4,kl)
      FN=(-R2+DSQRT(R2*R2-4.D0*R1*R3))/(2.D0*R1)
C
C FC, FROM C=CI+CII+CO+C2+C2H2+HCN+CN AND O=OI+OII+CO+H2O
      NDEG =3
      IF (abmarcs(5,kl).GE.abmarcs(3,kl)) GO TO 130
      R1=PK(7)/(FE*WKO)
      R2=2.D0*FH*FH*PK(14)/(FE*FE*FE)+2.D0*PK(9)/FE
      R3=WKC+FN*PK(8)/FE+FH*FN*PK(15)/(FE*FE)
      R4=WKO+FH*FH*PK(4)/(FE*FE)
C                                  R4 = WATER CORRECTION, 4-JAN-82/NORDLUND
      R1LOG=LOG10(R1)
      R2LOG=LOG10(R2)
      SUMLOG=R1LOG+R2LOG
      IF (SUMLOG.GE.34.) THEN
         RADD=(34.-SUMLOG)/2.
         R1=R1*10.**RADD
         R2=R2*10.**RADD
      END IF
      PELLE(1)=R1*R2
      R1LOG=LOG10(R1)
      R2LOG=LOG10(R2)
      R3LOG=LOG10(R3)
      R4LOG=LOG10(R4)
      SUMLOG=R1LOG+R2LOG+R3LOG+R4LOG
      IF (SUMLOG.GE.34.) THEN
         RADD=(34.-SUMLOG)/4.

         R1=R1*10.**RADD
         R2=R2*10.**RADD
         R3=R3*10.**RADD
         R4=R4*10.**RADD
      END IF
      PELLE(2)=R2*R4+R1*R3
      PELLE(3)=R3*R4+R1*(abmarcs(5,kl)-abmarcs(3,kl))
      PELLE(4)=-abmarcs(3,kl)*R4

120   FORMAT(1X,5D10.3)
      DO 121 IP=1,4
        PALLE(IP)=PELLE(IP)
121   CONTINUE
      NPOL=NDEG+1
      IFAIL=0
      CALL C02AEF(PELLE,NPOL,ROT,ZIM,X02AAF(DUM),IFAIL)
      IFLAG=0
      DO 122 III=1,3
        IF (ROT(III).LE.0.D0.OR.ROT(III).GT.abmarcs(3,kl)) GO TO 122
        FC=ROT(III)
        IFLAG=IFLAG+1
122   CONTINUE
      FO=abmarcs(5,kl)/(R4+FC*R1)
      IF (IFLAG.EQ.1) GO TO 135
      IF (IFLAG.EQ.0) PRINT 123
      IF (IFLAG.GE.2) PRINT 124
123   FORMAT('0MOL: NO ROOT FOUND FOR CARBON INITIAL RATIO FC')
124   FORMAT('0MOL: SEVERAL ROOTS FOR CARBON INITIAL RATIO FC')
      STOP ' stop at loop 122 in mol: root problem in mol '
C
C FO, FROM O=OI+OII+CO+H2O+SIO, C=CI+CII+CO+CN+HCN, AND SI=SI(I)+SI(II)+SIO
130   CONTINUE
      R1=PK(7)/FE
      R2=PK(27)/FE
      R3=WKC+FN*PK(8)/FE+FH*FN*PK(15)/(FE*FE)
      R4=1.D0+GK
      R5=WKO+FH*FH*PK(4)/(FE*FE)
      R1LOG=LOG10(R1)
      R2LOG=LOG10(R2)
      R3LOG=LOG10(R3)
      R4LOG=LOG10(R4)
      R5LOG=LOG10(R5)
      SUMLOG=R1LOG+R2LOG+R5LOG
      IF (SUMLOG.GE.34.) THEN
         RADD=(34.-SUMLOG)/3.
         R1=R1*10.**RADD
         R2=R2*10.**RADD
         R5=R5*10.**RADD
      END IF
      PALLE(1)=R1*R2*R5
      SUMLOG=MAX(R1LOG+R4LOG,R2LOG+R3LOG)+R5LOG
      IF (SUMLOG.GE.34.) THEN
         RADD=(34.-SUMLOG)/3.
         R1=R1*10.**RADD
         R4=R4*10.**RADD
         R2=R2*10.**RADD
         R3=R3*10.**RADD
         R5=R5*10.**RADD
      END IF
      PALLE(2)=(R1*R4+R2*R3)*R5+R1*R2*
     *    (abmarcs(3,kl)+abmarcs(10,kl)-abmarcs(5,kl))
      SUMLOG=R3LOG+R4LOG+R5LOG
      IF (SUMLOG.GE.34.) THEN
         RADD=(34.-SUMLOG)/3.
         
         R3=R3*10.**RADD
         R4=R4*10.**RADD
         R5=R5*10.**RADD
      END IF
      PALLE(3)=R5*R4*R3-(R1*R4+R2*R3)*abmarcs(5,kl)+R1*R4*abmarcs(3,kl)
     & +R2*R3*abmarcs(10,kl)
      PALLE(4)=-R3*R4*abmarcs(5,kl)
      DO 131 IP=1,4
        PELLE(IP)=PALLE(IP)
131   CONTINUE
C.... PRINT 120,PELLE
      NPOL=NDEG+1
      IFAIL=0
      CALL C02AEF(PELLE,NPOL,ROT,ZIM,X02AAF(DUM),IFAIL)
      IFLAG=0
      DO 132 III=1,3
        IF (ROT(III).LE.0.D0.OR.ROT(III).GT.abmarcs(5,kl)) GO TO 132
        FO=ROT(III)
        IFLAG=IFLAG+1
132   CONTINUE
      FC=abmarcs(3,kl)/(WKC+R1*FO+FN*PK(8)/FE+FN*FH*PK(15)/(FE*FE))
      IF (IFLAG.EQ.1) GO TO 135
      IF (IFLAG.EQ.0) PRINT 133
      IF (IFLAG.GE.2) PRINT 134
133   FORMAT('0MOL: NO ROOT FOUND FOR OXYGEN INITIAL RATIO FO')
134   FORMAT('0MOL: SEVERAL ROOTS FOR OXYGEN INITIAL RATIO FO')
      STOP ' stop at loop 132 in mol;  root problems in mol '
135   CONTINUE
C
C FK, FROM SI=SI(I)+SI(II)+SIS+SIH+SIC2+SIO, AND S=S(I)+S(II)+CS+SIS
      R1=1.0D0+GS+FC*PK(22)/FE
      R2=PK(30)/FE
      R3=1.D0+GK+FH*PK(19)/FE+FC*FC*PK(24)/FE
      R4=PK(27)/FE
      R5=1.0D0+GO+FC*PK(7)/FE
      ALFA=abmarcs(10,kl)-abmarcs(11,kl)-abmarcs(5,kl)
      PALLE(1)=R2*R3*R4
      PALLE(2)=R3*(R1*R4+R2*R5)-ALFA*R2*R4
      PALLE(3)=R1*R3*R5-ALFA*(R1*R4+R2*R5)-abmarcs(11,kl)*R1*R4-
     &  abmarcs(5,kl)*R2*R5
      PALLE(4)=-R1*R5*abmarcs(10,kl)
      NDEG=3
      IFAIL=0
      NPOL=NDEG+1
      CALL C02AEF(PALLE,NPOL,ROT,ZIM,X02AAF(DUM),IFAIL)
      IFLAG=0
      DO 140 III=1,3
        IF (ROT(III).LE.0.D0.OR.ROT(III).GT.abmarcs(10,kl)) GO TO 140
        IFLAG=IFLAG+1
        FK=ROT(III)
140   CONTINUE
C
C FS, FROM S=S(I)+S(II)+SIS+CS
      FS=abmarcs(11,kl)/(R1+FK*R2)
      IF (IFLAG.EQ.1) GO TO 152
      IF (IFLAG.LE.0) PRINT 150
      IF (IFLAG.GT.1) PRINT 151
150   FORMAT('0MOL: NO ROOT FOUND FOR SILICON INITIAL RATIO FK')
151   FORMAT('0MOL: SEVERAL ROOTS FOR SILICON INITIAL RATIO FK')
      STOP ' stop at loop 140;  root problems in mol '
152   CONTINUE
C
159   CONTINUE  
C  if use of old FH,FC,.. go directly here
C
C NEWTON-RAPHSON IMPROVEMNT USING ALL RELEVANT MOLECULES, ATOMS AND IONS.
C DIFF GIVES THE APPROX. ACCURACY TO WHICH FH ETC. HAVE TO CONVERGE
C BEFORE THE ITERATIONS ARE STOPPED.
C
      DIFF=1.D-3
       M=8
      DO 163 J=1,500
c        
        CALL MOLMAT(PK,G2,GC,GN,GO,GS,GK,GT,ABUC,ABUN,ABUO
     &             ,AS,AK,AT,FH,FC,FN,FO,FS,FK,FT,FE,XNENSK,F,A)
        CALL AINV3(A,M)
        EMAX=0.D0
        DO 162 L=1,M
          D(L)=0.D0
          DO 161 LL=1,M
            D(L)=D(L)-A(L,LL)*F(LL)
161       CONTINUE
          FF(L)=ASUM(FF(L),D(L))
          FF(L) = max(FF(L),1.d-99)
          if (D(L).le.1.d-99) go to 162
          EMAX=DMAX1(DABS(D(L)/FF(L)),EMAX)

162     CONTINUE
C
163   CONTINUE
        GO TO 170
      write(7,*)' MOL: THE DESIRED ACCURACY WAS NOT ACHIEVED AFTER'
      WRITE(7,*)' 500 ITERATIONS. LAST VALUES AND DIFFERENCES WERE'
      WRITE(7,164) FF
      WRITE(7,164) D
164   FORMAT(1P8D10.3)
      STOP ' stop at molecular equilibrium iteration in mol '
C
C COMPUTATION OF THE INNER ENERGY. DEH2 AND DEH2P ARE THE SUM OF
C DISSOCIATION, ROTATION AND VIBRATION ENERGIES (IN EV PER MOLECULE) FOR
C H2 AND H2+. DIS(I) IS THE DISSOCIATION ENERGY FOR THE MOLECULE (I+3)
C IN THE LIST OF MOLECULES (VALUES ARE FROM TSUJI). FOR THESE MOLECULES
C THE ROTATION AND VIBRATION ENERGIES ARE NEGLECTED.
C
170   CONTINUE
c
c
   98 TETA=TH
      DEH2=(B1(1)-(B1(2)-(B1(3)-(B1(4)-B1(5)*TETA)*TETA)*TETA)*TETA)*
     *8.617E-5*T-4.476
      DEH2P=(B2(1)-(B2(2)-(B2(3)-(B2(4)-B2(5)*TETA)*TETA)*TETA)*TETA)*
     *8.617E-5*T-2.648
      FHE=FH/FE
      FCE=FC/FE
      FOE=FO/FE
      FNE=FN/FE
      FKE=FK/FE
      FSE=FS/FE
      FTE=FT/FE
      EH2=(-2.*XIH+DEH2)*FHE*FH*PK(2)
      EH2P=(DEH2P-XIH)*FHE*FH*G2*PK(3)
      EHM=-(XIHM+XIH)*FH*PK(1)
      EHJ=-XIH*FH
      EH2O=-(2.*XIH+DIS(1))*FHE*FH*FO*PK(4)
      EOH=-(XIH+DIS(2))*FOE*FH*PK(5)
      ECH=-(XIH+DIS(3))*FHE*FC*PK(6)
      ECO=-DIS(4)*FCE*FO*PK(7)
      ECN=-DIS(5)*FCE*FN*PK(8)
      EC2=-DIS(6)*FCE*FC*PK(9)
      EN2=-DIS(7)*FNE*FN*PK(10)
      EO2=-DIS(8)*FOE*FO*PK(11)
      ENO=-DIS(9)*FNE*FO*PK(12)
      ENH=-(DIS(10)+XIH)*FNE*FH*PK(13)
      EH=EH2+EH2P+EHM+EHJ+EH2O+EOH+ECH+ECO+ECN+EC2+EN2+EO2+ENO+ENH
C                            NOTE THAT ENERGIES INCLUDE ONLY MOLECULES 1-13
C
C PICK UP SINGLE PRECISION VALUES
      FFH=FH
      FFC=FC
      FFN=FN
      FFO=FO
      FFK=FK
      FFS=FS
      FFT=FT
      FFE=FE
c      PRINT*,' FFO,FFE,FOE ',FFO,FFE,FOE
      NMOL=33
      DO 180 I=1,NMOL
        PPK(I)=PK(I)
180   CONTINUE
      F1=FH
      F2=G2*FH
      F3=FH*PK(1)
      F4=FH*FHE*G2*PK(3)
      F5=FH*FHE*PK(2)
      T=TMEM
C
      FOLD(KL,1) = FH
      FOLD(KL,2) = FC
      FOLD(KL,3) = FN
      FOLD(KL,4) = FO
      FOLD(KL,5) = FS
      FOLD(KL,6) = FK
      FOLD(KL,7) = FE
      FOLD(KL,8) = FT
      RETURN
      END
C
      SUBROUTINE MOLEQ(T,PE,G2,XIH,XKHM,XIHM,XNENH,F1,F2,F3,
     &                    F4,F5,FE,FSUM,EH)
      implicit real*8 (a-h,o-z)
C
C        THIS ROUTINE COMPUTES DISSOCIATION EQUILIBRIA FOR THE MOLECULES
C        H2 AND H2+ WITH H+, H AND H- CONSIDERED. IT MAINLY FOLLOWS MIHA
C        METH. COMP. PHYS. 7, 1 (1967).
C
C        THE INNER ENERGY OF THE HYDROGEN GAS, EH, IS ALSO EVALUATED.
C
C        XIH=THE IONIZATION ENERGY OF HYDROGEN
C        XKHM=THE 'DISSOCIATION CONSTANT' OF H-
C        XIHM=THE 'DISSOCIATION ENERGY' OF H-.
C        XNENH=THE NUMBER OF ELECTRONS PER UNIT VOLUME FROM ELEMENTS OTH
C        HYDROGEN (Q IN MIHALAS'S ARTICLE)
C        G2,F1,F2 ETC. SEE REF.
C
C
      COMMON/UTPUT/IREAD,IWRIT
C
C        CALL MOLFYS FOR PHYSICAL DATA
      CALL MOLFYS(T,XKH2,XKH2P,DEH2,DEH2P)
C
C        CALCULATION OF THE EQUILIBRIUM
      G3=PE/XKHM
      G4=PE/XKH2P
      G5=PE/XKH2
      A=1.+G2+G3
      E=G2*G4/G5
      B=2.*(1.+E)
      C=G5
      D=G2-G3
      C1=C*B*B+A*D*B-E*A*A
      C2=2.*A*E-D*B+A*B*XNENH
      C3=-(E+B*XNENH)
      CAM=C2/(2.*C1)
      ROOT=SQRT(CAM*CAM-C3/C1)
      F1D=-CAM+ROOT
      IF(F1D.GT.1.0)F1D=-CAM-ROOT
      F5D=(1.0-A*F1D)/B
      F4D=E*F5D
      F3D=G3*F1D
      F2D=G2*F1D
      FED=F2D-F3D+F4D+XNENH
      FSUMD=F1D+F2D+F3D+F4D+F5D
      F1=F1D
      F2=F2D
      F3=F3D
      F4=F4D
      F5=F5D
      FE=FED
      FSUM=FSUMD
C
C        CALCULATION OF THE ENERGIES
      EH2=(-2.*XIH+DEH2)*F5
      EH2P=(-XIH+DEH2P)*F4
      EHM=-(XIHM+XIH)*F3
      EHJ=-XIH*F1
      EH=EHJ+EHM+EH2+EH2P
    1 CONTINUE
      RETURN
      END
C
      SUBROUTINE MOLFYS(T,XKH2,XKH2P,DEH2,DEH2P)
      implicit real*8 (a-h,o-z)
C
C        THIS ROUTINE GIVES DISSOCIATION CONSTANTS XKH2 (=N(H I)*N(H I)/(NH2))
C        AND XKH2P (=N(H I)*N(H II)/N(H2+)), EXPRESSED IN NUMBER PER CM3 AND
C        THE SUM OF DISSOCIATION, ROTATION AND VIBRATION ENERGIES, DEH2 AND
C        DEH2P FOR H2 AND H2+, RESPECTIVELY (EXPRESSED IN ERGS PER MOLECULE)
C        THE DATA ARE FROM VARDYA, M.N.R.A.S. 129, 205 (1965) AND EARLIER
C        REFERENCES. THE DISSOCIATION CONSTANT FOR H2 IS FROM TSUJI,
C        ASTRON. ASTROPHYS. 1973.
C
      DIMENSION A1(5),A2(4),B1(5),B2(5),TE(5)
      DATA A1/12.739,-5.1172,1.2572E-1,-1.4149E-2,6.3021E-4/,
     *A2/11.20699 ,-2.794276 ,-0.079196   ,0.024790   /,
     *B1/2.6757,-1.4772,0.60602,-0.12427,0.009750/,
     *B2/2.9216,-2.0036,1.7231,-0.82685,0.15253/

      TEX=5040./T
      TE(1)=1.
      DO1 K=1,4
    1 TE(K+1)=TE(K)*TEX
      XKH2=0.
      XKH2P=0.
      DEH2=0.
      DEH2P=0.
      DO2 K=1,4
      XKH2=A1(K)*TE(K)+XKH2
      XKH2P=A2(K)*TE(K)+XKH2P
      DEH2=B1(K)*TE(K)+DEH2
    2 DEH2P=B2(K)*TE(K)+DEH2P
      XKH2=A1(5)*TE(5)+XKH2
      DEH2=(B1(5)*TE(5)+DEH2)*8.617E-5*T-4.476
      DEH2P=(B2(5)*TE(5)+DEH2P)*8.617E-5*T-2.648
      XKH2=10.**XKH2
      XKH2P=10.**XKH2P
      RETURN
      END
C
      SUBROUTINE MOLMAT(PK,GGH,GGC,GGN,GGO,GGS,GGK,GGT,AAC,AAN,AAO,
     &               AAS,AAK,AAT,FH,FC,FN,FO,FS,FK,FT,FE,XYNEN,F,A)
      implicit real*8 (a-h,o-z)

      DIMENSION PK(33),F(8),A(8,8)


      GH=GGH
      GC=GGC
      GN=GGN
      GO=GGO
      GS=GGS
      GK=GGK
      GT=GGT
      XNEN=XYNEN
      AC=AAC
      AN=AAN
      AO=AAO
      AS=AAS
      AK=AAK
      AT=AAT
CCC
      FHE=FH/FE
      FCE=FC/FE
      FNE=FN/FE
      FOE=FO/FE
      FSE=FS/FE
      FKE=FK/FE
      FTE=FT/FE
      H=1.0+GH+PK(1)+FCE*PK(6)+FNE*PK(13)+FOE*PK(5)+FSE*PK(18)
     *  +FCE*FNE*PK(15)+FCE*FCE*(PK(16)+FCE*PK(20))+FKE*PK(19)
      HH=2.0*FHE*(PK(2)+GH*PK(3)+FCE*FCE*PK(14)+FOE*PK(4))
      C=1.0+GC+FHE*PK(6)+FNE*PK(8)+FOE*PK(7)+FSE*PK(22)+FKE*PK(23)+FHE*
     *  FNE*PK(15)
      CC=2.0*FCE*(PK(9)+FHE*FHE*PK(14)+FHE*PK(16)+FKE*PK(24)+FTE*PK(33))
      CCC=3.0*FCE*FCE*(PK(21)+FHE*PK(20))
      XN=1.0+GN+FHE*PK(13)+FCE*PK(8)+FOE*PK(12)+FSE*PK(25)+FKE*PK(26)+
     *   FHE*FCE*PK(15)
      XNN=2.0*FNE*PK(10)
      O=1.0+GO+FHE*PK(5)+FCE*PK(7)+FNE*PK(12)+FSE*PK(28)+FKE*PK(27)+
     *  FTE*PK(31)+FHE*FHE*PK(4)
      OO=2.0*FOE*(PK(11)+FTE*PK(32))
      S=1.0+GS+FHE*PK(18)+FCE*PK(22)+FNE*PK(25)+FOE*PK(28)+FKE*PK(30)
      SS=2.0*FSE*PK(29)
      XK=1.0+GK+FHE*PK(19)+FCE*PK(23)+FNE*PK(26)+FOE*PK(27)+FSE*
     *   PK(30)+FCE*FCE*PK(24)
      T=1.0+GT+FOE*PK(31)+FOE*FOE*PK(32)+FCE*FCE*PK(33)
      F(1)=FH*(H+HH)-1.0
      F(2)=FC*(C+CC+CCC)-AC
      F(3)=FO*(O+OO)-AO
      F(4)=FN*(XN+XNN)-AN
      F(5)=FH*(GH-PK(1)+FHE*GH*PK(3))+FC*GC+FN*GN+FO*GO+FS*GS+FK*GK
     *     +XNEN-FE
      F(6)=FS*(S+SS)-AS
      F(7)=FK*XK-AK
      F(8)=FT*T-AT
      A(1,1)=H+2.0*HH
      A(1,2)=FHE*(PK(6)+FNE*PK(15)+2.0*FCE*PK(16)+3.0*FCE*FCE*PK(
     *       20)+4.0*FCE*FHE*PK(14))
      A(1,3)=FHE*(PK(5)+2.0*FHE*PK(4))
      A(1,4)=FHE*(PK(13)+FCE*PK(15))
      A(1,5)=-FHE*(2.0*FHE*(PK(2)+GH*PK(3))+FCE*PK(6)+FNE*PK(13)+
     *       FOE*PK(5)+FSE*PK(18)+FKE*PK(19))-2.0*FHE*(FCE*(FNE*
     *       PK(15)+FCE*PK(16))+2.0*FHE*FOE*PK(4))-3.0*FCE*FCE*
     *       FHE*(FCE*PK(20)+2.0*FHE*PK(14))
      A(1,6)=FHE*PK(18)
      A(1,7)=FHE*PK(19)
      A(1,8)=0.
      A(2,1)=FCE*(PK(6)+FNE*PK(15)+FCE*(4.0*FHE*PK(14)+2.0*PK(16)+
     *       3.0*FCE*PK(20)))
      A(2,2)=C+2.0*CC+3.0*CCC
      A(2,3)=FCE*PK(7)
      A(2,4)=FCE*(PK(8)+FHE*PK(15))
      A(2,5)=-FCE*(2.0*FCE*PK(9)+FHE*PK(6)+FNE*PK(8)+FOE*PK(7)+
     *       FSE*PK(22)+FKE*PK(23))-2.0*FCE*(FHE*FNE*PK(15)+FCE*(3.0
     *       *FCE*PK(21)+2.0*FHE*PK(16)+2.0*FKE*PK(24)))-3.0*FCE
     *       *FCE*FHE*(2.0*FHE*PK(14)+3.0*FCE*PK(20))
      A(2,6)=FCE*PK(22)
      A(2,7)=FCE*(PK(23)+2.0*FCE*PK(24))
      A(2,8)=4.*FCE*PK(33)
      A(3,1)=FOE*(PK(5)+FHE*PK(4)*2.0)
      A(3,2)=FOE*PK(7)
      A(3,3)=O+2.0*OO
      A(3,4)=FOE*PK(12)
      A(3,5)=-FOE*(2.0*FOE*PK(11)+FHE*PK(5)+FCE*PK(7)+FNE*PK(12)+FSE
     *       *PK(28)+FKE*PK(27)+2.0*FHE*FHE*PK(4))
      A(3,6)=FOE*PK(28)
      A(3,7)=FOE*PK(27)
      A(3,8)=FOE*PK(31)+4.*FOE*PK(32)
      A(4,1)=FNE*(PK(13)+FCE*PK(15))
      A(4,2)=FNE*(PK(8)+FHE*PK(15))
      A(4,3)=FNE*PK(12)
      A(4,4)=XN+2.0*XNN
      A(4,5)=-FNE*(2.0*FNE*PK(10)+FHE*PK(13)+FCE*PK(8)+FOE*PK(12)+
     *       FSE*PK(25)+FKE*PK(26)+2.0*FHE*FCE*PK(15))
      A(4,6)=FNE*PK(25)
      A(4,7)=FNE*PK(26)
      A(4,8)=0.
      A(5,1)=GH*(1.0+2.0*FHE*PK(3))-PK(1)
      A(5,2)=GC
      A(5,3)=GO
      A(5,4)=GN
      A(5,5)=-GH*FHE*FHE*PK(3)-1.0
      A(5,6)=GS
      A(5,7)=GK
      A(5,8)=GT
      A(6,1)=FSE*PK(18)
      A(6,2)=FSE*PK(22)
      A(6,3)=FSE*PK(28)
      A(6,4)=FSE*PK(25)
      A(6,5)=-FSE*(2.0*FSE*PK(29)+FHE*PK(18)+FCE*PK(22)+FNE*PK(25)+
     *       FOE*PK(28)+FKE*PK(30))
      A(6,6)=S+2.0*SS
      A(6,7)=FSE*PK(30)
      A(6,8)=0.
      A(7,1)=FKE*PK(19)
      A(7,2)=FKE*(PK(23)+2.0*FCE*PK(24))
      A(7,3)=FKE*PK(27)
      A(7,4)=FKE*PK(26)
      A(7,5)=-FKE*(FHE*PK(19)+FCE*PK(23)+FNE*PK(26)+FOE*PK(27)+FSE*
     *       PK(30)+2.0*FCE*FCE*PK(24))
      A(7,6)=FKE*PK(30)
      A(7,7)=XK
      A(7,8)=0.
      A(8,1)=0.
      A(8,2)=FTE*FCE*PK(33)
      A(8,3)=FTE*(PK(31)+FOE*PK(32))
      A(8,4)=0.
      A(8,5)=-FTE*(FOE*PK(31)+2.*FOE*FOE*PK(32)+2.*FCE*FCE*PK(33))
      A(8,6)=0.
      A(8,7)=0.
      A(8,8)=T

CCC
      RETURN
      END
C
      SUBROUTINE MULT(A,B,C,D,N,M)
      implicit real*8 (a-h,o-z)
C
C MULT MULTIPLIES MATRIX C (N*M) WITH SQUARE MATRIX B (N*N) AND PLACES
C THE RESULT IN MATRIX A. MATRIX D (N*M) IS USED FOR SCRATCH.
C FIRST DIMENSION MUST BE NDP.
C TIMING 850 MS FOR 40*40 MATRICES AND FORH.
C
      include 'parameter.inc'
      DIMENSION A(NDP,M),B(NDP,N),C(NDP,M),D(NDP,M)
C
C ZEROSET
      DO 100 J=1,M
      DO 100 I=1,N
100   D(I,J)=0.
C
C MULTIPLY
      DO 200 J=1,M
      DO 200 I=1,N
      DO 200 K=1,N
200   D(I,J)=B(I,K)*C(K,J)+D(I,J)
C
C RESTORE
      DO 300 J=1,M
      DO 300 I=1,N
300   A(I,J)=D(I,J)
C
      RETURN
      END
C
      SUBROUTINE OLDARC(IARCH)
      implicit real*8 (a-h,o-z)
C
C OLDARC RESTARTS FROM OLD ARCHIV FILE ON LUN 'IARCH'
C
      include 'parameter.inc'
C
      INTEGER K_RADEQ
      REAL*8 convec_efficiency, convec_flux, convec_grad_excess,
     &  convec_velocity, geom_height
      COMMON /STATEC/PPR(NDP),PPT(NDP),PP(NDP),convec_efficiency(NDP),
     &  geom_height(NDP),convec_grad_excess(NDP),
     &   convec_velocity(NDP),convec_flux(NDP),PPE(NDP),TT(NDP),
     &     TAULN(NDP),RO(NDP),NTAU,ITER
      COMMON /ROSSC/ROSS(NDP),CROSS(NDP)
      COMMON /TAUC/TAU(NDP),DUMTAU(NDP),JTAU
      COMMON /CTEFF/TEFF,FLUX /CG/G,KONSG
      DIMENSION ABUND(20)
C
C READ OLD ARCHIV FILE
      READ(IARCH) DUM
      READ(IARCH) TEF,FLX,GD,PALFA,PNY,PY,PBETA,ILINE,ISTRAL,K_RADEQ,
     &            IDRAB1,IDRAB2,IDRAB3,IDRAB4,IDRAB5,IDRAB6,
     &            ITER,NEL,(ABUND(I),I=1,NEL)
      ITER=0
      READ(IARCH) DUM
      READ(IARCH) NTAU
      PI=3.14159
      DO 100 K=1,NTAU
      READ(IARCH) A,A,A,geom_height(K),TT(K),PPE(K),PG,PPR(K),PPT(K),
     &  ROSS(K)
C PE-FLOOR (2026-11-22): a restart archive can carry a layer-1 PPE as
C low as ~8.8D-50, which JON/DETABS can't handle (returns Infinity
C PG/RO -> NaN in opacity component 20) even though other converged
C decks run fine with PE as low as 1.6D-78 -- not a magnitude problem
C in general, just a bad value in that one archive. Pragmatic unblock,
C not a root-cause fix: substitute a known-good floor wherever PPE(K)
C looks pathologically tiny; normal layers are untouched.
      IF (PPE(K).LT.1.0D-20) THEN
        WRITE(*,97701) K,PPE(K)
97701   FORMAT('PEFLOOR: layer ',I4,' archive PPE=',E13.5,
     &    ' below floor, substituting 1.6D-78')
        PPE(K)=1.6D-78
      ENDIF
      PP(K)=PG+PPR(K)+PPT(K)
      convec_efficiency(K)=0.
      geom_height(K)=0.
      READ(IARCH) RRO,EMU,CP,CV,AGRAD,Q,U,V,ANCONV
      convec_flux(K)=FLUX*ANCONV
      convec_velocity(K)=V
      convec_grad_excess(K)=0.
      IF(convec_velocity(K).GT.0.) convec_grad_excess(K)=2.*PI
     &  *convec_flux(K)/(PALFA*RRO*CP*TT(K)*convec_velocity(K))
      READ(IARCH) DUM
      READ(IARCH) DUM
100   CONTINUE
C
C INTERPOLATE SURFACE TEMPERATURE
      YB=TAU(1)/TAU(2)
      YA=1.-YB
      TT(1)=YA*TT(1)+YB*TT(2)
C
C PRINT MODEL INFORMATION
      WRITE(7,51) IARCH
51    FORMAT('0MODEL FROM OLD ARCHIV FILE ON LUN',I3)
      GRAV=log10(G)
      WRITE(7,50) TEFF,GRAV,IDRAB1,IDRAB2,IDRAB3,IDRAB4,IDRAB5,IDRAB6
50    FORMAT(' TEFF=',F6.0,'  log10(G)=',F5.2,'  IDENTIFICATION ',6A4)
C
C MOVE INTEGERS TO HALF INTEGERS
      DO 110 K=2,NTAU
      convec_flux(NTAU+2-K)=0.5*(convec_flux(NTAU+2-K)
     &  +convec_flux(NTAU+1-K))
      convec_velocity(NTAU+2-K)=0.5*(convec_velocity(NTAU+2-K)
     &  +convec_velocity(NTAU+1-K))
      convec_grad_excess(NTAU+2-K)=0.5
     &  *(convec_grad_excess(NTAU+2-K)+convec_grad_excess(NTAU+1-K))
      geom_height(NTAU+2-K)=0.5*(geom_height(NTAU+2-K)
     &  +geom_height(NTAU+1-K))
110   CONTINUE
C
      REWIND IARCH
      RETURN
      END
C
      SUBROUTINE OLDSTA
      implicit real*8 (a-h,o-z)
      include 'parameter.inc'
C
C 'OLDSTA/NEWSTA' SAVES MODEL DATA ON AN ASCII FILE.
C
c      COMMON /STATEC/PPR(NDP),PPT(NDP),PP(NDP),convec_efficiency(NDP),geom_height(NDP),convec_grad_excess(NDP),
c     &      convec_velocity(NDP),convec_flux(NDP),PE(NDP),T(NDP),TAULN(NDP),RO(NDP),NTAU,ITER
      COMMON /STATEC/B(11*NDP),RO(NDP),NTAU,ITER
      COMMON /CMOLRAT/ FOLD(NDP,8),MOLOLD,KL
C
C READ OLD STATE FROM unit 16

      READ(16,*) NTAU,ITER
      ITER=0
      DO 100 I=1,11
      IST=(I-1)*NDP

      READ(16,*) (B(IK),IK=IST+1,IST+NTAU)

100   CONTINUE
C PE-FLOOR (2026-11-22): block I=9 of /STATEC/'s B() aliasing is PPE,
C same rationale as the archive-read PE-FLOOR above. Narrowed to K=1
C only (2nd pass): layers 2+ show a smooth, monotonically-increasing
C PE profile with depth (legitimate cold-upper-atmosphere physics) --
C a blanket floor there clobbered that real gradient. Only a layer-1
C value breaking the monotonic trend gets substituted.
      IF (B(8*NDP+1).LT.1.0D-20) THEN
        WRITE(*,97701) 1,B(8*NDP+1)
97701   FORMAT('PEFLOOR: layer ',I4,' archive PPE=',E13.5,
     &    ' below floor, substituting 1.6D-78')
        B(8*NDP+1)=1.6D-78
      ENDIF

      MINTAU=10.*NDP+1
      MAXTAU=10.*NDP+NTAU
      DO 104 IK=MINTAU,MAXTAU
104   B(IK)=2.3025851*B(IK)    
C transform tauscale to ln for use in SOLVE
      IF (MOLOLD.EQ.1) READ(16,*) ((FOLD(K,I),I=1,8),K=1,NTAU)

      RETURN
      END
C
C WRITE NEW STATE
      SUBROUTINE NEWSTA
      implicit real*8 (a-h,o-z)
      include 'parameter.inc'
C
C 'OLDSTA/NEWSTA' SAVES MODEL DATA ON AN ASCII FILE.
C
      COMMON /STATEC/B(11*NDP),RO(NDP),NTAU,ITER
      COMMON /CMOLRAT/ FOLD(NDP,8),MOLOLD,KL
      COMMON /TAUC/TAU(NDP),DTAULN(NDP),JTAU
      COMMON /CIT/IT,ITMAX
C
C      REWIND 17

      OPEN(UNIT=17,FILE='arcivaab.dat',STATUS='UNKNOWN')
      WRITE(17,*) NTAU,IT
      MINTAU=10.*NDP+1
      MAXTAU=10.*NDP+NTAU
      DO 104 IK=MINTAU,MAXTAU
      K=IK-MINTAU+1
      B(IK)=log(TAU(K))
      B(IK)=0.4342945*B(IK)    
C transform tauscale to log10 for store
104   CONTINUE
      DO 100 I=1,11
      IST=(I-1)*NDP
      WRITE(17,*) (B(IK),IK=IST+1,IST+NTAU)
100   CONTINUE
      do 120 K=1,NTAU
120   WRITE(17,122) (FOLD(K,I),I=1,8)
122   FORMAT (1P7E11.3)
      CLOSE(17)
      RETURN
      END
C
C
      SUBROUTINE ONFROM(LUN,LR)
      implicit real*8 (a-h,o-z)
C
      include 'parameter.inc'
C
      COMMON /STATEC/A(10*NDP),TAULN(NDP),RO(NDP),NTAU,ITER
      COMMON /SPACE1/APP(13*NDP),TAULNP(NDP),SP1DUM((2*NDP-5)*NDP)
     &     ,space1dum2(3*ndp),space1dum3(2*ndp*ndp)
      DIMENSION AP(10*NDP)
      EQUIVALENCE (AP(1),APP(1))
      DATA LREC/0/
C
C RESUME PERMITS RESTART WITH NEW TAU-SCALE.
C
      REWIND LUN
      LREC=0
1     READ(LUN,END=2,ERR=99) APP,TAULNP,NTAUP
C
C OLD RECORD FORMAT
      GO TO 98
C
C NEW RECORD FORMAT
99    BACKSPACE LUN
      READ(LUN,END=2) AP,TAULNP,NTAUP,ITER
98    CONTINUE
      LREC=LREC+1
      GO TO 1
2     BACKSPACE LUN
C
C PRINT HEADING
      WRITE(7,52) LUN,LREC
52    FORMAT('0SAVED VALUES FROM LUN',I3,', RECORD',I2)
C
201   CONTINUE
      KP=2
      DO 100 K=1,NTAU
C
101   IF(TAULN(K).LE.TAULNP(KP)) GO TO 102
      IF(KP.EQ.NTAUP) GO TO 102
      KP=KP+1
      GO TO 101
C
102   CONTINUE
      P=(TAULN(K)-TAULNP(KP-1))/(TAULNP(KP)-TAULNP(KP-1))
      Q=1.-P
C
      DO 100 I=1,10
      J=(I-1)*NDP
      B=AP(KP+J)
      C=AP(KP+J-1)
      IF(B.LE.0..OR.C.LE.0.) GO TO 103
      A(K+J)=EXP(P*log(B)+Q*log(C))
      GO TO 100
103   A(K+J)=P*B+Q*C
100   CONTINUE
C
      RETURN
C
C RESUME
      ENTRY RESUME(LUN,LR)
      DO 200 I=1,LR
200   READ(LUN) AP,TAULNP,NTAUP,ITER
      LREC=LR
      WRITE(7,52) LUN,LREC
      GO TO  201
C
      END
C
      SUBROUTINE OPAC(J,X,S)
      implicit real*8 (a-h,o-z)
C
C        THIS ROUTINE ADMINISTERS COMPUTATION OF OPACITIES.
C        J IS THE WAVELENGTH NUMBER (IN THE XL ARRAY), X AND S ARE THE
C        NORMALIZED ABSORPTION AND SCATTERING COEFFICIENTS, RESPECTIVELY
C
      include 'parameter.inc'
C
      DIMENSION PRXC(NDP),PRXO(NDP),PRXW(NDP),PRXT(NDP),PRSC(NDP)
      DIMENSION ABSK(NDP),SPRID(NDP),ABSK1(NDP),SPRID1(NDP)
      DIMENSION X(NDP),S(NDP)
      DIMENSION V(NDP),CON(NDP)
      EQUIVALENCE (V(1),CON(1))
      REAL*8 convec_efficiency, convec_flux, convec_grad_excess,
     &  convec_velocity, geom_height, teff_kzz
      common/carciv/ larciv    !=1 if called from arciv, otherwise = 0
      COMMON /TAUC/TAU(NDP),DUMT(NDP),JJTAU
      COMMON /STATEC/PPR(NDP),PPT(NDP),PP(NDP),convec_efficiency(NDP),
     &  geom_height(NDP),convec_grad_excess(NDP),
     &      convec_velocity(NDP),convec_flux(NDP),PE(NDP),T(NDP),
     &        TAULN(NDP),RO(NDP),
     & NTAU,ITER
      COMMON /ROSSC/XKAPR(NDP),CROSS(NDP)
      COMMON/CXLSET/XL(200,10),NSET,NL(10)
      COMMON /CVAAGL/XLB(500),W(500),NLB
      COMMON/CLINE1/XLINLO,XLINUP,TSKAL(30),
     &             PESKAL(30),IPEBEG(30),IPEEND(30),LINUN,NTSKAL,NPSKAL
      COMMON/CLINE2/FACTOR(NDP,2,2),IT(NDP),IPE1(NDP),IPE2(NDP)
       COMMON/CLINE4/ILINE
      COMMON /CXMAX/XMAX
      COMMON /ODFCD/  CONODF(NDP,8)
      COMMON /CPF/PF,PFE,PFD,FIXROS,ITSTOP
C
      COMMON /COPINF/ SUMOP(maxosmol,NDP),SUMKAP(maxosmol,NDP)
      COMMON /CMOL1/DMUDMU(9),FOE,XMUDMUD(6)
      COMMON /CI4/dumdum,IDUMDUM(96),MOLH
      COMMON /CARC3/ F1P,F3P,F4P,F5P,HNIC,PRESMO(33)
      COMMON /DENSTY/ BPZ(NDP),PRH2O(NDP)
      common/ci5/abmarcs(18,ndp),anjon(18,5),h(5),part(18,5),
     *dxi,f1,f2,f3,f4,f5,xkhm,xmh,xmy(ndp)
      INTEGER MOLH
      COMMON /CMETPE/ PPEL(NDP), METPE
      
      common /ggchemmu/ggmu(NDP),ggrho(NDP),ppsum(ndp),ppappsum(ndp),
     &   ppnonappsum(ndp),tg(ndp),pges(ndp)
     &  ,ppat1sum(ndp),ppat2sum(ndp),ppmolsum(ndp),ppgs(ndp)
      character atnames*2, molnames*8,molnames2*4
      common /ggchemresults/
     > tgk,pgesk,ppelGG,ggmuk,ggrhok,ppsumk,ppappsumk,ppnonappsumk,
     > ppat1sumk,ppat2sumk,ppmolsumk,ppgsk,rhon_total, f1gg, f5gg,
     > rCgg, rMggg, rAlgg, rSigg, rHegg
      common /ggchempp/ppallat(ndp,22),ppallmol(ndp,543)
     >                ,rhonallat(ndp,22),rhonallmol(ndp,543)
     >                ,gg_partpp(ndp,400)
     >                ,ppat(22),ppmol(543)
     >                ,idmarcspres(32),idggchempres(32)
     >                ,idmarcspart(75),idggchempart(75)
     >                ,atnames(22),molnames(543),molnames2(75)

      common /ggchemdetabs / f1_dt(ndp), f5_dt(ndp), 
     >                       rC(ndp), rMg(ndp), rAl(ndp), 
     >                       rSi(ndp), rHe(ndp), ro_dt(ndp)
C      
      common /dustplot/ x_gas(ndp,nwl), s_gas(ndp,nwl), gas_opac(ndp)
C
      dimension x_cloud(ndp,nwl), s_cloud(ndp,nwl),
     *  x_cont(ndp,nwl), s_cont(ndp,nwl), x_line(ndp,nwl)
      LOGICAL PF,PFE,PFD,FIXROS,ITSTOP,FIRST
C                                                              
      DIMENSION PELOG(NDP)
c
      CHARACTER MOLNAME*4,OSFIL*60,SAMPLING*3
      COMMON/COS/WNOS(NWL),CONOS(NDP,NWL),WLOS(NWL),WLSTEP(NWL)
     *    ,KOS_STEP,NWTOT,NOSMOL,NEWOSATOM,NEWOSATOMLIST
     *    ,nchrom,OSFIL(maxosmol),MOLNAME(maxosmol),SAMPLING
      COMMON/COPsum/ SSUM(NDP),XSUM(NDP),CONSUM(NDP)
C TYPEFIX (2026-11-26): cndnsa/clouds/latent default to real*8 here
C (implicit a-h,o-z) unless declared integer explicitly, same as every
C other routine that reads these flags (OSTABLOOK/MAINB/SOLVE/
C init_thermo) -- without this they're a different type at the same
C COMMON block offset, which silently broke the clouds.eq.1 gate below.
      integer :: cndnsa, clouds, latent
      common /virga/ ivirga_on, cndnsa, clouds, latent
      common /virgaopac/ x_virga(ndp,nwreal), s_virga(ndp,nwreal)
      common /eddy_diff/ K_zz(ndp),H_p(ndp),vert_mix_time(ndp),teff_kzz
C K_zz was implicitly INTEGER (name starts with K); typed real*8 in all 4 routines.
      real*8 K_zz
      common /conv_help/ abund_freq,icalc_abund
      common /virga_ramp/ virgaramp, virgaramp_min, virga_ramp_it,
     >   cond_strength(ndp), ramp_length(ndp), virga_frac_cond(ndp),
     >   virgaramp_clouds, ramp_length_clouds(ndp),
     >   virga_frac_clouds(ndp)
      integer :: virgaramp, virgaramp_min, virga_ramp_it, ramp_length,
     >   virgaramp_clouds, ramp_length_clouds
      real*8 :: cond_strength, virga_frac_cond, virga_frac_clouds
C Default effectively disables the clamp (min() always picks the
C ramped term) -- lower this to run the exploratory sweep.
      real*8, parameter :: cloud_opac_scale = 1.d30
c
       dimension tau_lambda(5)
       DATA JJ/4/
       DATA FIRST/.TRUE./
       data tau_lambda/ 8.0e+4, 9.0e+4,1.0e+5, 1.1e+5, 1.2e+5 /
      integer abund_freq,icalc_abund
C
      IF (J.EQ.1) THEN
         IF (WLOS(1).LT.XL(1,2)) THEN
           PRINT*,' WLOS(1),XL(1,2),XL(2,2) = ',WLOS(1),XL(1,2),XL(2,2)
           STOP ' WLOS(1) (==1.E8/WNEND) < first continuums point'
         END IF
         IF (NOSMOL.GT.0) THEN
            CALL OSTABLOOK
         END IF       !if nosmol > 0
      END IF          !if j=1 (i.e. calling OPAC(j,x,s) for first oswn)

c
C ROSSELAND OPACITY OR NOT
       JTAU=JJTAU
C
C MURIEL EST GENTILLE
C
C***********************************************************************
C SPECIAL
      IF (J.EQ.1) THEN
      DO 1234 K=1,JTAU
      PRXC(K)=0.0
      PRXO(K)=0.0
      PRXT(K)=0.0
      PRXW(K)=0.0
      PRSC(K)=0.0
 1234 CONTINUE
      ENDIF
C END OF SPECIAL
C
      IF(J.EQ.1) JJ=4
      IF(J.NE.1)GO TO 9
      ISWITCH=1
C        COMPUTATION OF CONTINUOUS ABSORPTION COEFFICIENTS AND INTERPOLATION
      NEWT=1
      JMEM=1
      IMEM=2
C   ******** HERE WE ASSUME THAT THE FIRST SET IS USED FOR ROSSELAND MEAN
      JMEM1=2
      IMEM1=2
      CALL ABSKO(NEWT,JTAU,T,PPEL,IMEM,JMEM,ABSK,SPRID,-1)
      NEWT=0
      do k=1,jtau
      if(metpe.eq.1) then
       CALL ABSKO(NEWT,JTAU,T(k),PE(k),IMEM1,JMEM1,ABSK1,SPRID1,-1)
      else if(metpe.eq.2) then
      if (T(k) .gt. 2000.) then 
       CALL ABSKO(NEWT,JTAU,T(k),PE(k),IMEM1,JMEM1,ABSK1,SPRID1,-1)
      else            
       CALL ABSKO(NEWT,JTAU,T(k),PPEL(k),IMEM1,JMEM1,ABSK1,SPRID1,-1)
      endif
      end if
      enddo
    9 IF(WLOS(J).LE.XL(JMEM1,IMEM1))GO TO 11
      JMEM=JMEM1
      IMEM=IMEM1
      JMEM1=JMEM1+1
C JMEM1 indexes XL(200,10) (COMMON/CXLSET/) -- check against that real
C capacity, not a hardcoded 20 unrelated to it (found 2026-10-22: with
C a wide enough temperature/wavelength range, legitimate searches need
C to probe past position 19 in the Rosseland set well before XL's
C actual 200-point capacity is reached).
      IF (IMEM.GT.10 .OR. JMEM1.GT.200)
     *                STOP ' WNOS(1) < last continuums point '
      DO8 K=1,JTAU
      ABSK(K)=ABSK1(K)
    8 SPRID(K)=SPRID1(K)
      IF(JMEM1.LE.NL(IMEM1))GO TO 10
      JMEM1=1
      IMEM1=IMEM1+1
10    continue
      do k=1,jtau
      if(metpe.eq.1) then
       CALL ABSKO(NEWT,JTAU,T(k),PE(k),IMEM1,JMEM1,ABSK1,SPRID1,-1)
      else if(metpe.eq.2) then
      if (T(k) .gt. 2000.) then
       CALL ABSKO(NEWT,JTAU,T(k),PE(k),IMEM1,JMEM1,ABSK1,SPRID1,-1)
      else
       CALL ABSKO(NEWT,JTAU,T(k),PPEL(k),IMEM1,JMEM1,ABSK1,SPRID1,-1)
      endif
      end if
      enddo
      GO TO 9
C        INTERPOLATION
11    CONTINUE

      DO12 K=1,JTAU
      DIFXL=(WLOS(J)-XL(JMEM,IMEM))/(XL(JMEM1,IMEM1)-XL(JMEM,IMEM))
      X(K)=(ABSK(K)+(ABSK1(K)-ABSK(K))*DIFXL)/XKAPR(K)
      x_cont(k,j) = x(k)*XKAPR(K)
      PRXC(K)=X(K)
      S(K)=(SPRID(K)+(SPRID1(K)-SPRID(K))*DIFXL)/XKAPR(K)
      s_cont(k,j) = s(k)*XKAPR(k)
      PRSC(K)=S(K)
   12 CONTINUE
C
C        COMPUTATION OF LINE-ABSORPTION COEFFICIENTS
C
      IF (J.EQ.1) THEN
      DO 19 K=1,JTAU
          CONSUM(K) = 0.
          XSUM(K) = 0.
          SSUM(K) = 0.
19    CONTINUE
      END IF
C
      DO 468 K=1,JTAU
          CONSUM(K) = CONSUM(K) + CONOS(K,J)/XKAPR(K)
          XSUM(K) = XSUM(K) + X(K)
          SSUM(K) = SSUM(K) + S(K)
          x_line(k,j) = CONOS(k,j)
          X(K)=X(K)+CONOS(K,J)/XKAPR(K)
468   CONTINUE
C
C
      do k=1, jtau
      x_gas(k,j) = x(k)*xkapr(k)
      s_gas(k,j) = s(k)*xkapr(k)
      end do
C VIRGA MERGE (2026-11-09, promoted from test): x_virga/s_virga are
C mass opacities (cm^2/g), same convention as X(K)/S(K) once divided
C by XKAPR(K) -- same pattern as CONOS(K,J)/XKAPR(K) just above. Gated
C on clouds.eq.1 only.
      IF (clouds.eq.1) THEN
        DO K=1,JTAU
          IF (XKAPR(K).LE.0.D0) THEN
            WRITE(*,9801) K, J, XKAPR(K)
 9801       FORMAT('VIRGAMERGE-BADXKAPR K=',I4,' J=',I6,
     &        ' XKAPR=',E13.5)
          ELSE
C CLOUDS_RAMP (2026-11-27): was applied at full strength the instant
C it was read -- now ramped like LATENT/CNDNSA already were.
C CLOUD_OPAC_SCALE (2026-11-27): experimental companion to the ramp --
C also cap the addition at this multiple of the local gas-only
C opacity, so the first injection is bounded by what's already there,
C not by the cloud physics itself. Edit and rebuild to test a larger
C scale (0.1 -> 1 -> 10 -> ...) until it stops being the binding
C constraint (i.e. the min below always picks the ramped term).
            X(K) = X(K) + min(virga_frac_clouds(k)*x_virga(k,j),
     >        cloud_opac_scale*x_gas(k,j))/XKAPR(K)
            S(K) = S(K) + min(virga_frac_clouds(k)*s_virga(k,j),
     >        cloud_opac_scale*s_gas(k,j))/XKAPR(K)
          END IF
          IF (X(K).NE.X(K) .OR. S(K).NE.S(K)) THEN
            WRITE(*,9802) K, J, X(K), S(K), x_virga(k,j),
     &        s_virga(k,j), XKAPR(K)
 9802       FORMAT('VIRGAMERGE-NAN K=',I4,' J=',I6,' X=',E13.5,
     &        ' S=',E13.5,' xv=',E13.5,' sv=',E13.5,
     &        ' XKAPR=',E13.5)
          END IF
        END DO
      END IF

   25 CONTINUE
      DO  K=1,JTAU
      X(K)=X(K)*XMAX/(X(K)+XMAX)
      end do
50    FORMAT(' X',6(' ***',1PE12.5))
C
C
      FIRST = .FALSE.
      RETURN
      END
C
C
      SUBROUTINE PEMAKE(T,PE,PG,PEX)
      implicit real*8 (a-h,o-z)
C
C 'PEMAKE-R' IS COMPATIBLE WITH 'PEMAKE' AND SOMEWHAT FASTER. A MODIFIED
C REGULA-FALSI PROCEDURE IS USED ON THE LOG-LOG PG-PE RELATION.
C 76.03.08  *NORD*
C
      DATA IT,N,EPS/0,20,1.E-3/
C
C START

      A=log(PE)
      PEX=PE
      CALL JON(T,PE,1,FA,RO,E,0)
C
40    FORMAT(' T,PG,PE,PGP=',4E11.4)
      IT=IT+1
      FA=log(FA/PG)
      IF(ABS(FA).LT.EPS) GOTO 101
      B=A-0.69*FA
      PEX=EXP(B)
C ONE PEMAKE ITERATION, CF. PEMAKE
      CALL JON(T,PEX,1,FB,RO,E,0)
C
      IT=IT+1
      FB=log(FB/PG)
      IF(ABS(FB).LT.EPS) GOTO 101
      X=B
C
C LOOP
      DO 100 I=1,N
      XOLD=X
C
C INTERPOLATE TO FIND NEW X
      X=A-(B-A)/(FB-FA)*FA
      PEX=EXP(X)
      IF(ABS(X-XOLD).LT.EPS) GOTO 101
      CALL JON(T,PEX,1,FX,RO,E,0)
C******WRITE(7,40) T,PG,PEX,FX
      IT=IT+1
      FX=log(FX/PG)
C
C CHECK IF A OR B CLOSEST TO X
      IF(ABS(A-X).LT.ABS(B-X)) GOTO 102
      A=X
      FA=FX
      GOTO 100
102   B=X
      FB=FX
C
C END OF LOOP
100   CONTINUE
      WRITE(7,51) N,T,PE,PG,A,B,FA,FB,EPS
51    FORMAT('0***PEMAKE, MAX ITER.: N,T,PE,PG,A,B,FA,FB,EPS=',
     * /,1X,I2,8E11.4)
      RETURN
C
C NORMAL END
101   CONTINUE
      RETURN
      END
C
      FUNCTION QAS(H,XL,A,Z,PFISH,IFISH)
      implicit real*8 (a-h,o-z)
C
C        THIS ROUTINE COMPUTES THE ASYMPTOTIC PARTS OF THE PARTITION
C        FUNCTIONS FOLLOWING
C           BASCHEK ET AL., ABH. HAMB. VIII, 26 (1966) IF IFISH = 0
C           FISCHEL AND SPARKS, AP. J. 164, 359 (1971) IF IFISH = 1
C           (APPROXIMATING THE ZETA FUNCTIONS BY INTEGRALS).
C
C        XL=QUANTUM NUMBER FOR THE FIRST LEVEL OF THE ASYMPTOTIC PART
C        H=QUANTUM NUMBER OF THE CUT (FOR IFISH=0)
C        A=DZ(FISCHEL AND SPARKS)=ALFA(BASCHEK ET AL.)
C        PFISH=P(FISCHEL AND SPARKS), ONLY NECESSARY IF IFISH = 1
C
C
      COMMON/UTPUT/IREAD,IWRIT
C
C        WHICH TYPE
      IF(IFISH.GT.0)GO TO 1
C
C        BASCHEK ET AL.
      QAS=0.333333*(H*(H+1.)*(H+0.5)-XL*(XL+1.)*(XL+0.5)) +
     *                       A*(H-XL)+0.5*A*A*(H-XL)/(H*XL)
      RETURN
C
C        FISCHEL AND SPARKS
    1 P=PFISH*Z
C
C        FISCHEL AND SPARKS, EQ. (26)
      P2=P*P
      P3=P2*P
      IF(P.LE.XL)GO TO 2
      XLM1=XL-1.
      R2=XLM1*XLM1
      R3=R2*XLM1
      QAS=1.3333333*P3+0.5*P2+0.16666667*P+1.33333333*A*P-0.4*A*A/P-
     *0.33333333*R3-0.5*R2-0.16666667*XLM1-A*XLM1+0.5*A*A/XL
      RETURN
C
C        FISCHEL AND SPARKS, EQ. (27)
    2 AXL2=A/(XL*XL)
      QAS=P3*P/XL*(1.+AXL2*(0.33333333+0.1*AXL2))
      RETURN
      END
C
      FUNCTION QTRAV(TETA,HP,J,JA)
      implicit real*8 (a-h,o-z)
C
C        HERE THE PARTITION FUNCTIONS ACCORDING TO TRAVING ET AL., ABH. HAMB.
C        STERNW. VIII, 1 (1966) ARE COMPUTED. THE SYMBOLS ARE GIVEN
C        IN THE COMMENTS AT THE BEGINNING OF SUBROUTINE INJON.
C        FUNCTION QAS IS CALLED.
C
C        DIMENSIONS NECESSARY
C        A(5),ASDE(KMAX),H(5),QPRIM(KMAX)
C        KMAX IS THE TOTAL NUMBER OF ELECTRON CONFIGURATIONS.
C        DIMENSIONS OF ARRAYS IN COMMON /CI3/ ARE COMMENTED ON IN SUBROUTINE
C        INJON.
C
      DIMENSION ASDE(80),H(5),QPRIM(80)
      COMMON/CI3/ALFA(300),GAMMA(300),G0(45),G2(80),XION(80),XL(80),
     *JBBEG(45),JCBEG(45),NK(45),NL(80),IFISH
      COMMON/CI7/A(5),PFISH,ITP
C
C
C        STATEMENT FUNCTION FOR 10.**
      EXP10(X)=EXP(2.302585*X)
C
      FLJ=J
      JB=JBBEG(JA)
      JC1=JCBEG(JA)
      NKP=NK(JA)
      QSUM=0.
C
C        WE START THE LOOP OVER DIFFERENT ELECTRON CONFIGURATIONS ('THE K-LOOP')
      DO5 K=1,NKP
      JC2=NL(JB)+JC1-1
C
C        IS TETA=PRECEDING TETA
      IF(ITP.GT.0)GO TO 4
      PRA=XION(JB)*TETA
      IF(PRA.LT.12.)GO TO 1
      ASDE(JB)=0.
      GO TO 2
    1 ASDE(JB)=G2(JB)*EXP10(-PRA)
C
    2 QPRIM(JB)=0.
      IF(NL(JB).LE.0)GO TO 4
      DO3 L=JC1,JC2
      PRE=GAMMA(L)*TETA
      IF(PRE.GT.12.)GO TO 3
      QPRIM(JB)=QPRIM(JB)+ALFA(L)*EXP10(-PRE)
    3 CONTINUE
    4 JC1=JC2+1
      QSUM=QPRIM(JB)+ASDE(JB)*QAS(HP,XL(JB),A(J),FLJ,PFISH,IFISH)
     *             +QSUM
    5 JB=JB+1
C        END OF 'THE K-LOOP'
      QTRAV=G0(JA)+QSUM
C
      RETURN
      END
C
      FUNCTION ROSSOP(T,PE, nlayer)
      implicit real*8 (a-h,o-z)
C
C 'ROSSOP' CALCULATES THE ROSSELAND MEAN OPACIY AS DEFINED ON THE
C FIRST WAVELENGTH SCALE IN 'INITAB' INPUT. THIS VERSION WITH
C SCATTERING.                     (13/02/89)
C
      COMMON /CPF/PF,PFE,PFD,FIXROS,ITSTOP
      
      LOGICAL PF,PFE,PFD,FIXROS,ITSTOP
      DATA NEWT/2/
C
      CALL ABSKO(NEWT,1,T,PE,1,0,RSP,DUM,nlayer)
      NEWT=1
      ROSSOP=RSP
      RETURN
C
      END
C
C
      SUBROUTINE SCALE(LUN)
      implicit real*8 (a-h,o-z)
C
C THIS ROUTINE SCALES THE MODEL PRESENTLY IN THE COMMON /STATEC/ (AND
C IN THE MODEL FILE) TO THE NEW EFFECTIVE TEMPERATURE AND GRAVITY GIVEN
C IN THE ORDINARY COMMON'S /CTEFF/ AND /CG/.
C
      include 'parameter.inc'
C
      INTEGER K_RADEQ
      REAL*8 convec_efficiency, convec_flux, convec_grad_excess,
     &  convec_velocity, geom_height
      COMMON /STATEC/PPR(NDP),PPT(NDP),PP(NDP),convec_efficiency(NDP),
     &  geom_height(NDP),convec_grad_excess(NDP),
     *convec_velocity(NDP),convec_flux(NDP),PPE(NDP),TT(NDP),TAULN(NDP),
     &  ROSTAT(NDP),
     *NTAU,ITER
      COMMON /ROSSC/ROSS(NDP),CROSS(NDP)
      COMMON /CTEFF/TEFF,FLUX /CG/GRAV,KONSG
      COMMON /CMETPE/ PPEL(NDP), METPE
      COMMON /NATURE/BOLTZK,CLIGHT,ECHARG,HPLNCK,PI,PI4C,RYDBRG,
     *STEFAN
      COMMON /MIXC/PALFA,PBETA,PNY,PY    /CSTYR/ K_RADEQ,NOCONV
      COMMON /TAUC/TAU(NDP),DTAULN(NDP),JTAU
      COMMON /CMOLRAT/ FOLD(NDP,8),MOLOLD,KL
      COMMON /CISPH/ISPH
C
C READ OLD MODEL
      CALL OLDSTA
      ITER=0
C
C TRY TO READ OLD MODEL FILE ARCHIV RECORDS
      READ(LUN,END=100,ERR=100) IDUM
      READ(LUN,END=100,ERR=100) TEFOLD,FDUM,GRVOLD
      GO TO 110
C
C UNSUCCESSFUL, NO OLD ARCHIV DATA
100   CONTINUE
      DO 101 K=1,NTAU
      IF(TAU(K).GE.0.95) GO TO 102
101   CONTINUE
102   TEFOLD=TT(K)/1.08
      GRVOLD=1.
C EMPIRICAL FITTING
C
C PRINT
110   G1=log10(GRAV)
      G2=log10(GRVOLD)
      WRITE(7,50) TEFF,G1,TEFOLD,G2
50    FORMAT('0SCALING TO TEFF=',F6.0,' log10(G)=',F5.2,' FROM TEFF='
     &,F6.0,' log10(G)=',F5.2)
C
C SCALE THE TEMPERATURE
      DO 111 K=1,NTAU
      PPR(K)=PPR(K)*(TEFF/TEFOLD)**4
      convec_flux(K)=convec_flux(K)*(TEFF/TEFOLD)**4
111   TT(K)=TT(K)*TEFF/TEFOLD
C
C TRY TO AVOID DIVIDE BY ZERO IN TRYCK
      DO 112 K=1,NTAU
        CROSS(K)=1.
  112 CONTINUE
C
C INTEGRATE PRESSURE EQUATION
        if (isph.eq.1) then 
          CALL TRYCK_sph
        else 
          CALL TRYCK
        end if
C
C SCALE convec_grad_excess AND convec_velocity
C NOCONV0: floor start at 2 (K=1 has no K-1) so NOCONV=0 is safe.
      DO 120 K=MAX(NOCONV,2),NTAU
      KL=K
      IF(convec_flux(K).EQ.0.) GO TO 120
      TMEAN=.5*(TT(K)+TT(K-1))

      PEMEAN=.5*(PPE(K)+PPE(K-1))
      PRMEAN=.5*(PPR(K)+PPR(K-1))
      ROSSMN=.5*(ROSS(K)+ROSS(K-1))
      CALL TERMON(K,TMEAN,PEMEAN,PRMEAN,PG,PGT,PGPE,RO,ROT,ROPE,
     &      CP,ADIA,Q)
      HSCALE=(PG+PRMEAN)/GRAV/RO
      OMEGA=PALFA*HSCALE*RO*ROSSMN
      THETA=OMEGA/(1.+PY*OMEGA**2)
      GAMMA=CP*RO/(8.*STEFAN*TMEAN**3*THETA)
      convec_grad_excess(K)=(GRAV*HSCALE*Q/PNY
     &  *(PALFA**2*RO*CP*TMEAN/(2.*PI*convec_flux(K)))**2
     &)**(-.333333)
      convec_velocity(K)=PALFA*SQRT(GRAV*HSCALE*Q/PNY
     &  *convec_grad_excess(K))
      convec_efficiency(K)=GAMMA*convec_velocity(K)
120   CONTINUE
      RETURN
      END
C 
      SUBROUTINE SETDIS(NLB,XLB,LMAX,IFIRST,ILAST)
      implicit real*8 (a-h,o-z)
C
C        THIS SUBROUTINE DISTRIBUTES THE NLB WAVELENGTHS GIVEN IN XLB IN
C        WAVELENGTH SETS, WITH MAX. LMAX WAVENLENGTHS IN EACH. THE FIRST
C        SET NUMBER IS IFIRST, THE LAST ILAST. IF MORE SETS ARE NECESSAR
C        EXECUTION IS STOPPED WITH A PRINT-OUT.
C
      DIMENSION XLB(500)
      COMMON/CXLSET/XL(200,10),NSET,NL(10)
      COMMON/UTPUT/IREAD,IWRIT
C
      NLP=1
      NSET=IFIRST
      DO2 J=1,NLB
      XL(NLP,NSET)=XLB(J)
      IF(J.EQ.NLB)GO TO 3
      NLP=NLP+1
      IF(NLP.LE.LMAX)GO TO 2
      NL(NSET)=NLP-1
      NLP=1
      NSET=NSET+1
      IF(NSET.GT.ILAST)GO TO 4
    2 CONTINUE
C
    4 WRITE(IWRIT,200)
      STOP 'SETDIS 1'
C
    3 NL(NSET)=NLP
      RETURN
C
  200 FORMAT(1H ,'TOO FEW SETS ALLOWED OR TOO MANY WAVELENGTH POINTS',
     &' WANTED IN SETDIS')
      END
C
      SUBROUTINE STARTM
      implicit real*8 (a-h,o-z)
C
C 'STARTM' FINDS A STARTING MODEL, WITH CONVECTIVE FLUX, AND WITH
C APPROXIMATELY THE CORRECT EFFECTIVE TEMPERATURE.
C
C DIMENSIONS
      include 'parameter.inc'
C
      DIMENSION PTAU(NDP)
C
C STATE VARIABLES
      INTEGER K_RADEQ
      REAL*8 convec_efficiency, convec_flux, convec_grad_excess,
     &  convec_velocity, geom_height
      COMMON /STATEC/PPR(NDP),PPT(NDP),PP(NDP),convec_efficiency(NDP),
     &               geom_height(NDP),convec_grad_excess(NDP),
     &                 convec_velocity(NDP),convec_flux(NDP),
     &               PPE(NDP),TT(NDP),TAULN(NDP),ROSTAT(NDP),NTAU,ITER
C
C CONNECTIONS VIA COMMON.
C THE COMMENTED COMMONS MUST BE INITIATED OUTSIDE THIS ROUTINE BEFORE IT
C IS CALLED.
C JTAU=NUMBER OF TAUPOINTS, TAU=TAUSCALE.
C K_RADEQ=LOWER LIMIT OF RADIATIVE EQUILIBRIUM CONDITION, TAUMAX NOT
C USED.
C PALFA,PBETA,PNY,PNY = MIXING LENGTH THEORY COEFFICIENTS.
C GRAV=SURFACE GRAVITY, TEFF=EFFECTIVE TEMPERATURE, FLUX=STEFAN*TEFF**4/
      COMMON /TAUC/TAU(NDP),DTAULN(NDP),JTAU
      COMMON /CSTYR/K_RADEQ,NOCONV /DEBUG/KDEBUG
      COMMON /MIXC/PALFA,PBETA,PNY,PY /CVFIX/VFIX
      COMMON /CG/GRAV,KONSG /CTEFF/TEFF,FLUX
      COMMON /NATURE/BOLTZK,CLIGHT,ECHARG,HPLNCK,PI,PI4C,RYDBRG,
     *STEFAN
C OWN COMMONS
      COMMON /ROSSC/ROSS(NDP),CROSS(NDP)
      COMMON /CARC1/ISTRAL,IDRAB1,IDRAB2,IDRAB3,IDRAB4,IDRAB5,
     &              IDRAB6,IARCH
      COMMON /CI8/PGC,RHOC,EC
      COMMON /CMOLRAT/ FOLD(NDP,8),MOLOLD,KL
      DATA IEDIT/8/
C
C STATEMENT FUNCTIONS
      TF(TAUX)=TEFF*EFF*(.75*(TAUCNV+TAUX))**.25-
     &          EFF*DTBLNK*(1.-2.*TAUX/(TAUBLN+TAUX))
C
C TIME

      !CALL CLOCK
C
C START UP
      READ(5,66) TAUCNV,DTBLNK,TAUBLN
      EFF=1.09*(0.75*(TAUCNV+1.))**(-0.25)
      TSURF=TF(TAU(1))
      IF(TSURF/TEFF.LT.0.60) EFF=EFF*0.60*TEFF/TSURF
      DT1=1.E10
      TEOLD=-DT1
94    CONTINUE
C
C THE PRESSURE BOUNDARY CONDITION IS PP(1)/PP(2) = PGFACT. TO FIND
C APPROXIMATE STARTING VALUES WE START WITH AN ARBITRARY ELECTRON PRESSU
C AND INTEGRATE THE PRESSURE EQUATION FROM 1 TO 2. THIS GIVES NEW GAS PR
C AND NEW ELECTRON PRESSURES. ITERATION IS PERFORMED UNTIL SUFFICIENT AC
C IS OBTAINED.
      TT(1)=TF(TAU(1))
      TT(2)=TF(TAU(2))
      PPR(1)=4./3.*STEFAN*TT(1)**4/CLIGHT
      PPR(2)=4./3.*STEFAN*TT(2)**4/CLIGHT
      PPE(1)=1.E-3
      PGFACT=(TAU(1)/TAU(2))**0.667
      PPE(2)=PPE(1)/SQRT(PGFACT)
      DPEL=0.
      DFDPEL=3.
      DO 90 K=1,20
      KL=1
      ROSS(1)=ROSSOP(TT(1),PPE(1),1)
      PG1=PGC
      PG2=PG1/PGFACT
      KL=2
      CALL PEMAKE(TT(2),PPE(2),PG2,PPE(2))
      ROSS(2)=ROSSOP(TT(2),PPE(2),2)
      DPG=GRAV*DTAULN(2)*.5*(TAU(1)/ROSS(1)+TAU(2)/ROSS(2))
      CALL ZEROF(log((PG2-PG1)/DPG),DPEL,DFDPEL)
      PPE(1)=PPE(1)*EXP(DPEL)
      IF(ABS(DPEL).LT.0.001) GOTO 88
90    CONTINUE
88    CONTINUE
      PP(1)=PG1+PPR(1)
      PP(2)=PG2+PPR(2)
      KL=1
      ROSS(1)=ROSSOP(TT(1),PPE(1),1)
      KL=2
      ROSS(2)=ROSSOP(TT(2),PPE(2),2)
      PTAU(1)=GRAV*TAU(1)/ROSS(1)
      PTAU(2)=GRAV*TAU(2)/ROSS(2)
C
C TAU LOOP
      RO=0.
      DO 99 K=1,NTAU
      KL=K
      PPT(K)=0.
      geom_height(K)=0.
      convec_efficiency(K)=0.
      convec_grad_excess(K)=0.
      convec_velocity(K)=0.
      convec_flux(K)=0.
      IF(K.LE.2) GO TO 99
C
C NEW TEMPERATURE
      TT(K)=TF(TAU(K))
      PPR(K)=1.33*STEFAN*TT(K)**4/CLIGHT
      PPE(K)=PPE(K-1)*TAU(K)/TAU(K-1)
      PPT(K)=PPT(K-1)
C
C ITERATE THREE TIMES
      DO 92 IT=1,3
C
C COMPUTE ROSSELAND MEAN AND NEW PRESSURE
      KL=K
      ROSS(K)=ROSSOP(TT(K),PPE(K),k)
      PTAU(K)=GRAV*TAU(K)/ROSS(K)
      PP(K)=PP(K-1)+.5*DTAULN(K)*(PTAU(K)+PTAU(K-1))
      DLNP=log(PP(K)/PP(K-1))
C
C NEW ELECTRON PRESSURE
      PPT(K)=MIN(0.5*PP(K),PPT(K))
      PG=PP(K)-PPR(K)-PPT(K)
      PPEK=PPE(K)
      KL=K
      CALL PEMAKE(TT(K),PPEK,PG,PPE(K))
      IF(K.LE.NOCONV) GO TO 97
C
C CONSIDER CONVECTION
      TMEAN=.5*(TT(K)+TT(K-1))
      PEMEAN=.5*(PPE(K)+PPE(K-1))
      PRMEAN=.5*(PPR(K)+PPR(K-1))
      KL=K
      CALL TERMON(K,TMEAN,PEMEAN,PRMEAN,PG,PGT,PGPE,RO,ROT,
     &      ROPE,CP,ADIA,Q)
      IF(IT.EQ.1) GO TO 95
C
C USE OLD GRAD-ADIA AT SECOND IT-LOOP
      IF(convec_flux(K).EQ.0.) GO TO 97
      GO TO 96
95    CONTINUE
      GRAD=log(TT(K)/TT(K-1))/DLNP
      IF((GRAD.LE.ADIA.AND.VFIX.EQ.0.).OR.K.LE.NOCONV.OR.PALFA.EQ.0.)
     * GOTO 97
C
C IF CONVECTION ACCORDING TO THESE CONDITIONS AND ESTIMATED CONVECTIVE
C FLUX GREATER THAN TOTAL FLUX, ADJUST GRADIENT UNTIL ESTIMATED CONVECTI
C FLUX EQUALS TOTAL FLUX.
      HSCALE=(PG+PRMEAN)/GRAV/RO
      OMEGA=PALFA*HSCALE*RO*ROSS(K-1)
      THETA=OMEGA/(1.+PY*OMEGA**2)
      GAMMA=CP*RO/(8.*STEFAN*TT(K-1)**3*THETA)
      convec_velocity(K)=VVMLT(GRAD-ADIA,GRAV*HSCALE*Q*PALFA**2/PNY,
     &  GAMMA**2)
      convec_efficiency(K)=GAMMA*convec_velocity(K)
      convec_grad_excess(K)=convec_efficiency(K)
     &  /(1.+convec_efficiency(K))*(GRAD-ADIA)
      convec_flux(K)=PALFA*RO*CP*TT(K-1)*convec_velocity(K)
     &  *convec_grad_excess(K)/2./PI
      FFCM=FLUX*TAU(K)/10.
      IF(FFCM.GT.FLUX) FFCM=FLUX
      IF(convec_flux(K).LT.FFCM.AND.VFIX.EQ.0.) GO TO 97
      convec_grad_excess(K)=(GRAV*HSCALE*Q/PNY
     &  *(PALFA**2*RO*CP*TT(K-1)/(2.*PI*FFCM))**2
     &)**(-.333333)
      convec_flux(K)=FFCM
      convec_velocity(K)=PALFA*SQRT(GRAV*HSCALE*Q/PNY
     &  *convec_grad_excess(K))
      convec_efficiency(K)=GAMMA*convec_velocity(K)
C
C ADJUST TT(K) TO GIVE GRAD-ADIA
96    CONTINUE
      GRAD=ADIA+(1.+convec_efficiency(K))/convec_efficiency(K)
     &  *convec_grad_excess(K)
      TT(K)=TT(K-1)*EXP(GRAD*DLNP)
      EFF=EFF*TT(K)/TF(TAU(K))
      PPR(K)=1.33*STEFAN*TT(K)**4/CLIGHT
      PPT(K)=MIN(0.5*PP(K),PBETA*RO*convec_velocity(K)**2)
      PG=PP(K)-PPR(K)-PPT(K)
      PPEK=PPE(K)
      KL=K
      CALL PEMAKE(TT(K),PPEK,PG,PPE(K))
C
97    CONTINUE
      IF(ABS(TAU(K)-1.).GT.0.01) GOTO 93
C
C IMPROVE FIT TO EFFECTIVE TEMPERATURE
      TE=TT(K)-1.07*TEFF-DTBLNK
      IF(ABS(TE).LT.100.) GOTO 93
      DT1=DT1*TE/(TEOLD-TE)
      TT(1)=TT(1)+DT1
      EFF=EFF*TT(1)/TF(TAU(1))
      TEOLD=TE
      GO TO 94
93    CONTINUE
C
C END OF IT-LOOP
92    CONTINUE
C
C END OF TAU LOOP, PRINT.
99    continue
C
C TIME
      !CALL CLOCK
C
      ITER=0
      RETURN
C
C FORMATS
45    FORMAT(' TIME',I6,' MSEC')
48    FORMAT('1',74X,'STARTM(',I1,')',5X,'ITERATION',I3,5X,6A4)
49    FORMAT(13('1234567890'),'123')
51    FORMAT(I8,1P10E12.4,I4)
52    FORMAT(T12,'TAU',T24,'PRAD',T36,'PTURB',T48,'PTOT',T60,'GAMMA',
     *T72,'DELTA',T84,'VCONV',T96,'FCONV',T108,'PE',T120,'TEMP')
61    FORMAT(' STARTING VALUES, TAUCNV,DTBLNK,TAUBLN,EFF=',4E10.3)
66    FORMAT(7(7X,F8.0))
      END
C
      SUBROUTINE TABS(NT,T)
      implicit real*8 (a-h,o-z)
C
C        THIS ROUTINE COMPUTES  FACTORS FOR INTERPOLATION IN T (TETA IF
C        ITETA(KOMP) IS GREATER THAN ZERO) IN THE ABKOF TABLE, INITIATED BY
C        SUBROUTINE INABS. CONCERNING THE OTHER CONTROL INTEGERS, SEE INABS.
C        THE RESULTING FACTORS ARE PUT IN AFAK. THE NUMBER OF FACTORS FOR
C        THE COMPONENT KOMP AT TEMPERATURE T(NTP) IS GIVEN IN
C        NOFAK((NKOMP-KOMPR)*(NTP-1)+KOMP-KOMPR). HERE KOMPR IS THE NUMBER
C        OF COMPONENTS WITH T-INDEP. COEFFICIENTS. NOFAK=0 MEANS THAT THE
C        ABSORPTION COEFFICIENT SHOULD BE =0. NPLATS (INDEX AS FOR NOFAK)
C        GIVES THE ARRAY INDEX OF THE TEMPERATURE POINT AT WHICH THE
C        INTERPOLATION IN ABKOF SHOULD START.
C
C        NT=NUMBER OF TEMPERATURES
C        T= ARRAY OF TEMPERATURES
C
C        DIMENSIONS NECESSARY
C        AFAK(KFADIM),NOFAK(IFADIM),NPLATS(IFADIM),T(1)
C        THE DIMENSIONS ARE LOWER LIMITS. DIMENSIONS OF ARRAYS IN COMMON /CA1/
C        AND /CA2/ ARE COMMENTED ON IN SUBROUTINE INABS.
C        IFADIM SHOULD BE AT LEAST =(NKOMP-KOMPR)*NT, WHERE NKOMP IS THE NUMBER
C               OF COMPONENTS, KOMPR THE NUMBER OF TEMPERATURE-INDEPENDENT
C               COMPONENTS AND NT THE NUMBER OF TEMPERATURE POINTS (IN THE PARA-
C               METER LIST).
C        KFADIM SHOULD BE AT LEAST =KOMPR*NT+(NKOMP-KOMPR)*NT*NUM, WHERE NUM IS
C               BETWEEN 2 AND 3 AND DEPENDENT ON THE TYPE OF TEMPERATURE
C               INTERPOLATION USED.
C
C
      include 'parameter.inc'
C
C      PARAMETER (IFADIM=1000,KFADIM=4000)
      DIMENSION T(NT)
      COMMON/UTPUT/IREAD,IWRIT
      COMMON/CA1/DELT(30,2),TBOT(30,2),IDEL(30),ISVIT(30),ITETA(30),
     *KVADT(30),MAXET(30),MINET(30),NTM(30,2),NEXTT,NUTZT
      COMMON/CA2/ABKOF(40000),KOMPLA(6000),KOMPR,KOMPS,NKOMP
      COMMON/CA4/AFAK(KFADIM),NOFAK(IFADIM),NPLATS(IFADIM)
C
      IFAK=1
      KFAK=1
      NSVIT=1
C        THIS IS JUST A DUMMY STATEMENT TO GIVE NSVIT A FORMAL VALUE
C
      DO81 NTP=1,NT
      TP=T(NTP)
      KFAK=KFAK+KOMPR
      DO81 KOMP=KOMPS,NKOMP
      IF(ISVIT(KOMP).GT.0)GO TO (51,61,70),NSVIT
      IF(ITETA(KOMP).LE.0)GO TO 2
    1 TS=5040./T(NTP)
      
      GO TO 3
    2 TS=T(NTP)
C
C        SEARCHING
    3 IF((TS-TBOT(KOMP,1)).GE.0.)GO TO 10
      IF(MINET(KOMP).LE.0)GO TO 70
C
C        EXTRAPOLATION DOWNWARDS
      IF(NEXTT.GT.0)WRITE(IWRIT,200)TS,KOMP
      INTA=1
      AP=(TS-TBOT(KOMP,1))/DELT(KOMP,1)
      IP=0
      GO TO 60
C
C        SEARCHING CONTINUES
   10 INTAP=1
      IDP=IDEL(KOMP)
      DO11 I=1,IDP
      AP=(TS-TBOT(KOMP,I))/DELT(KOMP,I)
      IP=INT(AP)
      INTA=IP+INTAP
      INAP=NTM(KOMP,I)-1+INTAP
      IF(INTA.LE.INAP) GO TO 20
   11 INTAP=INAP+1
      IF(MAXET(KOMP).LE.0)GO TO 70
C
C        EXTRAPOLATION DOWNWARDS
      
      IF(NEXTT.GT.0)WRITE(IWRIT,200)TS,KOMP
      INTA=INAP
      IP=NTM(KOMP,IDP)-1
      GO TO 60
C
   20 IF(KVADT(KOMP).LE.0)GO TO 60
C
C        QUADRATIC INTERPOLATION
   21 IF(INTA.LT.INAP)GO TO 50
      INTA=INTA-1
      IP=IP-1
C
   50 DXX1=AP-DFLOAT(IP)
      DXX2=DXX1-1.
      DXX3=DXX1-2.
      A1=DXX2*DXX3*0.5
      A2=-DXX1*DXX3
      A3=DXX1*DXX2*0.5
   51  AFAK(KFAK)=A1
      AFAK(KFAK+1)=A2
      AFAK(KFAK+2)=A3
      NPLATS(IFAK)=INTA
      NOFAK(IFAK)=3
      IFAK=IFAK+1
      KFAK=KFAK+3
      NSVIT=1
      GO TO 80
C
C        LINEAR INTER/EXTRAPOLATION
   60 A2=AP-DFLOAT(IP)
      A1=1.-A2
   61 AFAK(KFAK)=A1
      AFAK(KFAK+1)=A2
      NPLATS(IFAK)=INTA
      NOFAK(IFAK)=2
      IFAK=IFAK+1
      KFAK=KFAK+2
      NSVIT=2
      GO TO 80
C
C        OUTSIDE TABLE. ABS.COEFF. SHOULD BE = 0
   70 IF(NUTZT.GT.0)WRITE(IWRIT,201)TS,KOMP
      NOFAK(IFAK)=0
      IFAK=IFAK+1
      NSVIT=3
C
   80 CONTINUE
      IF(KFAK.GT.KFADIM)GO TO 90
      IF(IFAK.GT.IFADIM+1)GO TO 91
   81 CONTINUE
C
      GO TO 92
   90 WRITE(IWRIT,202)KFAK,KFADIM,NT
      STOP 'TABS 1'
   91 WRITE(IWRIT,203)IFAK,IFADIM,NT
      STOP 'TABS 2'
   92 CONTINUE
C
  200 FORMAT(33H EXTRAPOLATION IN TABS, T (TETA)=,E12.5,5X,
     *12HCOMPONENT NO,I5)
  201 FORMAT(24H ZERO IN TABS, T (TETA)=,E12.5,5X,12HCOMPONENT NO,I5)
  202 FORMAT(6H KFAK=,I5,5X,11H GT KFADIM=,I5,5X,12HIN TABS, NT=,I5)
  203 FORMAT(6H IFAK=,I5,5X,11H GT IFADIM=,I5,5X,12HIN TABS, NT=,I5)
      RETURN
      END
C
      SUBROUTINE TAET(T,PE,PG,RO,E)
      implicit real*8 (a-h,o-z)
C
C TAET SIMULATION
      
      CALL JON(T,PE,1,PG,RO,E,0)

      RETURN
      END
C
      SUBROUTINE TAUSCA
      implicit real*8 (a-h,o-z)
C
C 'TAUSCA' INITIATES A TAU SCALE FROM INPUT LOGTAU AND LOGTAU-DIFFERENCE
C *NORD*
C
      include 'parameter.inc'
C
      DIMENSION TAULNX(NDP)
      COMMON /TAUC/TAU(NDP),DTAULN(NDP),JTAU
      COMMON /STATEC/DUM1(10*NDP),TAULN(NDP),RO(NDP),NTAU,ITER
      K=1
C
C READ LOGTAU AND LOGTAU-DIFFERENCE
      READ(5,50) T1,D1
C
1     CONTINUE
      READ(5,50) T2,D2
      TLIM=T2-.5*D1
      T=T1
2     CONTINUE
C
C NEW TAU POINT
      TAU(K)=10.**T
      K=K+1
      T=T+D1
      IF(T.LT.TLIM) GO TO 2
C
C NEW LOGTAU-DIFFERENCE
      T1=T2
      D1=D2
      IF(D1.GT.0.) GO TO 1
C
C END OF TAU SCALE
      TAU(K)=10.**T
      JTAU=K
CUGJ      NTAU=JTAU  commented 12.6.90 to allow NTAU(input-model) .ne. JTAU
C
      DO 3 K=1,JTAU
3     TAULNX(K)=log(TAU(K))
      DO 4 K=2,JTAU
4     DTAULN(K)=TAULNX(K)-TAULNX(K-1)
C
      RETURN
50    FORMAT(5(7X,F8.0))
      END
C
      SUBROUTINE TERMO(k,T,PE,PRAD,P,RO,CP,CV,TGRAD,Q,U2)
      implicit real*8 (a-h,o-z)
       include 'parameter.inc'
C
C
C        RUTINEN BERAEKNAR  OVANSTAAENDE STORHETER UTGAAENDE
C        FRAAN T, PE OCH PRAD (STRAALNINGSTRYCKET). INGEN AV STOR-
C        HETERNA GES ELLER ERHAALLES LOGARITMERAD. METODEN MED DIF-
C        FERENSFORMLER AER VARDAYAS
C        VI ANVAENDER RUTINEN TAET.
C        *** OBSERVERA. OCKSAA TAET MAASTE ARBETA MED OCH GE
C        I C K E  L O G A R I T M E R A D E  S T O R H E T E R . *******
C
C VERSION OF 73.02.05. DOUBLE PRECISION ADDED. *NORD*
C
C 13-OCT-1998 14:19:53.82:
C vi fick negativa Cv i flera modeller. Det beror
C(troligen) paa att naer du beraeknar de partiella derivatorna du
C behoever foer att beraekna Cv saa tar man ett alltfoer kort steg
C ( 0.001 av T resp P ). Vi oekade till 0.005 eller 0.01 och daa gick
C det mycket baettre! (Antagligen fluktuerar part. deriv. starkt eller
C saa aer det helt enkelt numeriskt brus vid laaga temperaturer).
C Kjell

C
      DIMENSION PGH(4),ROH(4),TH(4),EH(4),HH(4),PH(4),EP(4),PRAH(4)
      REAL*8 convec_efficiency, convec_flux, convec_grad_excess,
     &  convec_velocity, geom_height
      COMMON /CMETPE/ PPEL(NDP), METPE
      COMMON /STATEC/PPR(NDP),PPT(NDP),PP(NDP),convec_efficiency(NDP),
     &  geom_height(NDP),convec_grad_excess(NDP),
     & convec_velocity(NDP),convec_flux(NDP),PPE(NDP),TT(NDP),
     &   TAULN(NDP),STATEC_RO(NDP),
     & NTAU,ITER
      real*8 mu_metpe(ndp)
      common /cmuk/ mu_metpe
      integer :: ivirga_on, cndnsa, clouds, latent
      common /virga/ ivirga_on, cndnsa, clouds, latent
      real*8 moist_grad_factor
      common /cu2warning/nu2warning
      nu2warning = 0
C
      xk_boltz=1.380649d-16
      xm_p=1.66053906660d-24 
      DEREP=0.01
      DERET=0.001
      DELPE=DEREP*PE
      DELT=DERET*T
      PINV=1./(2.*DELPE)
      TINV=1./(2.*DELT)
C     
      if (METPE .EQ. 2 .and. T.lt.2000.) then
C METPE=2, cool layer: use PG=PP(k) directly (JON's fake-Saha PG(PE)
C collapsed on tiny real PPEL, RO off by ~140 orders of magnitude); RO follows analytically from RO=PG*mu/(kB*T) at fixed mu_metpe.
        PG=PP(k)
        P=PRAD+PG
        call calc_adiaindex(k, PG, T, gamma, xmmw)
        cp = gamma/(gamma-1)*xk_boltz/mu_metpe(k)
        cv = cp/gamma
        RO=PG*mu_metpe(k)/(xk_boltz*T)
        DROT=-RO/T
        DROP=RO/PG
        DPT=0.D0
        DPP=1.D0
        DPGT=0.D0
        DPGP=1.D0
        HJALP=DROT-DROP*DPT/DPP
        TGRAD=-P*HJALP/(CP*RO*RO)
        Q=-T/RO*(DROT-DROP*DPGT/DPGP)
        U2=CP*DPP/(CV*DROP)
        if (latent.eq.1) then
          call MOIST_CP(k, T, PG, mu_metpe(k), CP, moist_grad_factor)
          TGRAD=-P*HJALP/(CP*RO*RO)*moist_grad_factor
        endif

      else
      CALL JON(T,PE,1,PG,RO,EPP,0)
      P=PRAD+PG
C
      PEP=PE-DELPE
      CALL JON(T,PEP,1,PGH(1),ROH(1),EP(1),0)
      PRAH(1)=PRAD
      TH(1)=T
      PEP=PE+DELPE
      CALL JON(T,PEP,1,PGH(2),ROH(2),EP(2),0)
      PRAH(2)=PRAD
      TH(2)=T
      TP=T-DELT
      CALL JON(TP,PE,1,PGH(3),ROH(3),EP(3),0)
      PRAH(3)=PRAD*(1.-4.*DERET)
      TH(3)=TP
      TP=T+DELT
      CALL JON(TP,PE,1,PGH(4),ROH(4),EP(4),0)
      PRAH(4)=PRAD*(1.+4.*DERET)
      TH(4)=TP
C     Case, where METPE not 2, normal stellar marcs
C
        DO1 I=1,4
        EH(I)=3.*PRAH(I)/ROH(I)+EP(I)
        PH(I)=PRAH(I)+PGH(I)
    1   HH(I)=EH(I)+PH(I)/ROH(I)
C
        DET=(EH(4)-EH(3))*TINV
        DEP=(EH(2)-EH(1))*PINV
        DROT=(ROH(4)-ROH(3))*TINV
        DROP=(ROH(2)-ROH(1))*PINV
        DHT=(HH(4)-HH(3))*TINV
        DHP=(HH(2)-HH(1))*PINV
        DPT=(PH(4)-PH(3))*TINV
        DPP=(PH(2)-PH(1))*PINV
        DPGT=(PGH(4)-PGH(3))*TINV
        DPGP=(PGH(2)-PGH(1))*PINV
C
        CV=DET-DEP*DROT/DROP
        CP=DHT-DHP*DPT/DPP
        HJALP=DROT-DROP*DPT/DPP
        TGRAD=-P*HJALP/(CP*RO*RO)
        Q=-T/RO*(DROT-DROP*DPGT/DPGP)
        U2=CP*DPP/(CV*DROP)
      end if  
      if (U2.lt.0.) then
           nu2warning = 1
           write(6,*) ' U2 becomes negative in TERMO '
           write(6,*) ' T,RO,PE,PRAD,P,CV,CP,Q,DPP,DROP,TGRAD,U2:'
           write(6,777) T,RO,PE,PRAD,P,CV,CP,Q,DPP,DROP,TGRAD,U2
777       format(1p6e12.3)
      end if
C
      RETURN
      END
C
      SUBROUTINE TERMON(k,T,PE,PRAD,PG,DPGT,DPGP,RO,DROT,
     &      DROP,CP,TGRAD,Q)
      implicit real*8 (a-h,o-z)
       include 'parameter.inc'
C
C
C        RUTINEN BERAEKNAR  OVANSTAAENDE STORHETER UTGAAENDE
C        FRAAN T, PE OCH PRAD (STRAALNINGSTRYCKET). INGEN AV STOR-
C        HETERNA GES ELLER ERHAALLES LOGARITMERAD. METODEN MED DIF-
C        FERENSFORMLER AER VARDAYAS
C        VI ANVAENDER RUTINEN TAET.
C        *** OBSERVERA. OCKSAA TAET MAASTE ARBETA MED OCH GE
C        I C K E  L O G A R I T M E R A D E  S T O R H E T E R . *******
C
C VERSION OF 73.02.05. DOUBLE PRECISION ADDED. *NORD*
C
C
      DIMENSION PGH(4),ROH(4),TH(4),EH(4),HH(4),PH(4),EP(4),PRAH(4)
      REAL*8 convec_efficiency, convec_flux, convec_grad_excess,
     &  convec_velocity, geom_height
      COMMON /CMETPE/ PPEL(NDP), METPE
      COMMON /STATEC/PPR(NDP),PPT(NDP),PP(NDP),convec_efficiency(NDP),
     &  geom_height(NDP),convec_grad_excess(NDP),
     & convec_velocity(NDP),convec_flux(NDP),PPE(NDP),TT(NDP),
     &   TAULN(NDP),STATEC_RO(NDP),
     & NTAU,ITER
      real*8 mu_metpe(ndp)
      common /cmuk/ mu_metpe
      integer :: ivirga_on, cndnsa, clouds, latent
      common /virga/ ivirga_on, cndnsa, clouds, latent
      real*8 moist_grad_factor
C
      xk_boltz=1.380649d-16
      xm_p=1.66053906660d-24
      DEREP=0.01
      DERET=0.001
      DELPE=DEREP*PE
      DELT=DERET*T
      PINV=1./(2.*DELPE)
      TINV=1./(2.*DELT)
C
      if (METPE .EQ. 2 .and. T.lt.2000.) then
C METPE=2, cool layer: same fix as TERMO -- PG is the real total
C pressure (already solved for by TRYCK), RO/derivatives follow
C analytically from RO=PG*mu/(kB*T), no JON/finite-difference calls.
        PG=PP(k)
        P=PRAD+PG
        call calc_adiaindex(k, PG, T, gamma, xmmw)
        cp = gamma/(gamma-1)*xk_boltz/mu_metpe(k)
        cv = cp/gamma
        RO=PG*mu_metpe(k)/(xk_boltz*T)
        DROT=-RO/T
        DROP=RO/PG
        DPT=0.D0
        DPP=1.D0
        DPGT=0.D0
        DPGP=1.D0
      else
      CALL JON(T,PE,1,PG,RO,EPP,0)
      P=PRAD+PG
C
      PEP=PE-DELPE
      CALL JON(T,PEP,1,PGH(1),ROH(1),EP(1),0)
      PRAH(1)=PRAD
      TH(1)=T
      PEP=PE+DELPE
      CALL JON(T,PEP,1,PGH(2),ROH(2),EP(2),0)
      PRAH(2)=PRAD
      TH(2)=T
      TP=T-DELT
      CALL JON(TP,PE,1,PGH(3),ROH(3),EP(3),0)
      PRAH(3)=PRAD*(1.-4.*DERET)
      TH(3)=TP
      TP=T+DELT
      CALL JON(TP,PE,1,PGH(4),ROH(4),EP(4),0)
      PRAH(4)=PRAD*(1.+4.*DERET)
      TH(4)=TP
C     Case, where METPE=2, normal stellar marcs

        DO1 I=1,4
        EH(I)=3.*PRAH(I)/ROH(I)+EP(I)
        PH(I)=PRAH(I)+PGH(I)
    1   HH(I)=EH(I)+PH(I)/ROH(I)
C
        DET=(EH(4)-EH(3))*TINV
        DEP=(EH(2)-EH(1))*PINV
        DROT=(ROH(4)-ROH(3))*TINV
        DROP=(ROH(2)-ROH(1))*PINV
        DHT=(HH(4)-HH(3))*TINV
        DHP=(HH(2)-HH(1))*PINV
        DPT=(PH(4)-PH(3))*TINV
        DPP=(PH(2)-PH(1))*PINV
        DPGT=(PGH(4)-PGH(3))*TINV
        DPGP=(PGH(2)-PGH(1))*PINV
C
        CV=DET-DEP*DROT/DROP
        CP=DHT-DHP*DPT/DPP
      end if      
      HJALP=DROT-DROP*DPT/DPP
      TGRAD=-P*HJALP/(CP*RO*RO)
      Q=-T/RO*(DROT-DROP*DPGT/DPGP)
      U2=CP*DPP/(CV*DROP)
      if (latent.eq.1 .and. METPE.EQ.2 .and. T.lt.2000.) then
        call MOIST_CP(k, T, PG, mu_metpe(k), CP, moist_grad_factor)
        TGRAD=-P*HJALP/(CP*RO*RO)*moist_grad_factor
      endif
C
      RETURN
      END

      SUBROUTINE calc_adiaindex(k, p, T, gamma, xmmw)
      implicit real*8 (a-h,o-z)
        include 'parameter.inc'
        integer i,j,k
        character atnames*2, molnames*8
        character diagempta*2(22), diagemptm*8(543)
        logical thermo_initialized, molactive, atactive
        logical:: warnnasa=.True.
      common /ggchempp/ppallat(ndp,22),ppallmol(ndp,543)
     >                ,rhonallat(ndp,22),rhonallmol(ndp,543)
     >                ,gg_partpp(ndp,400)
     >                ,ppat(22),ppmol(543)
     >                ,idmarcspres(32),idggchempres(32)
     >                ,idmarcspart(75),idggchempart(75)
     >                ,atnames(22),molnames(543),molnames2(75)
        common /ggchemresults/
     > tgk,pgesk,ppelGG,ggmuk,ggrhok,ppsumk,ppappsumk,ppnonappsumk,
     > ppat1sumk,ppat2sumk,ppmolsumk,ppgsk,rhon_total, f1gg, f5gg,
     > rCgg, rMggg, rAlgg, rSigg, rHegg
        
        DATA thermo_initialized / .FALSE. /
C     from init_thermo      
        common / thermodata / xmoltha(543,3,7),xmolthTlim(543,4),
     >               xattha(22,3,7),xatthTlim(22,4), thexp(7),
     >               xtemplimlow,xtemplimup,molactive(543),
     >               atactive(22)
        common /noneq/ conv_crit,krome_on,krome_photo_on,
     >  krome_photo_scale,mixing_on
C krome_photo_scale was implicitly INTEGER here; real*8 like MAINB.
      real*8 krome_photo_scale
        common /noneq_initabund/ krome_init_abund_on
        cpRsum=0.0d0
        psum=0.0d0
        diagempta(:)=''
        diagemptm(:)=''
        call ggchem(k, T, p, .False.)   ! sets ggmuk for here and for termo and termon
        xmmw = ggmuk

C       ADS: initialize thermodynamic data (NASA polynomials)      
        if (.NOT. thermo_initialized) then
          call init_thermo()
          thermo_initialized = .TRUE.
        end if
        
C       The nasa polynomials are only defined between 200K and 20000K        
C       We will use the boundary values if we cross this temperature
        TN = min(max(xtemplimlow+1.0d-60,T),xtemplimup-1.0d-60)

C       Molecules        
        do i=1,543
C         Determine the temperature regime of the nasa polynomial        
          if ((TN.ge.xmolthTlim(i,1)).and.(TN.lt.xmolthTlim(i,2))) 
     &    then 
             treg = 1
          elseif ((TN.ge.xmolthTlim(i,2)).and.(TN.lt.xmolthTlim(i,3))) 
     &    then
             treg = 2
          elseif ((TN.ge.xmolthTlim(i,3)).and.(TN.le.xmolthTlim(i,4))) 
     &    then
             treg = 3
          else 
             ! If the temperature is outside the defining range of the polynomial,
             ! we will not use it
             cycle 
          endif 
C         Calculate the polynomial
          if (molactive(i)) then
            polsum = 0.0d0
            do j=1,7
              polsum=polsum+xmoltha(i,treg,j)*TN**thexp(j)
            end do
            cpRsum=cpRsum+polsum*ppallmol(k,i)
            psum=psum+ppallmol(k,i)
          end if
        end do

C       ATOMS
        do i=1,22
C         Determine the temperature regime of the nasa polynomial        
          if ((TN.ge.xatthTlim(i,1)).and.(TN.lt.xatthTlim(i,2))) 
     &    then 
             treg = 1
          elseif ((TN.ge.xatthTlim(i,2)).and.(TN.lt.xatthTlim(i,3))) 
     &    then
             treg = 2
          elseif ((TN.ge.xatthTlim(i,3)).and.(TN.le.xatthTlim(i,4))) 
     &    then
             treg = 3
          else 
             ! If the temperature is outside the defining range of the polynomial,
             ! we will not use it
             cycle 
          endif 
C         Calculate the polynomial
          if (atactive(i)) then
            polsum = 0.0d0
            do j=1,7
              polsum=polsum+xattha(i,treg,j)*TN**thexp(j)
            end do
            cpRsum=cpRsum+polsum*ppallat(k,i)
            psum=psum+ppallat(k,i)
          end if
        end do
        if (warnnasa.ne..True.) then !skip comp. between calculated pressure using the nasa polynomials and pgesk for non_eq calcs because pgesk comes from ggchem and is wrong for non_eq calcs
        if (psum/pgesk .LT. 0.97d0) then
C         NOTE: if the code fails here, we need to change the matching between ggchem and nasa polynomials.
C           This can be easily done by diagnosing the here generated file and improving the matching in
C           init_thermo.        

          print*, 'ISSUE IN CALCULATING THERMODYNAMIC'
          print*, 'QUANTITIES (HEATCAPACITIES)!'
          print*, 'The matching between ggchem indexes and nasa9'
          print*, 'could not match a representative fraction.'
          print*, 'nasa9 file: data/nasa9.dat'
          print*, 'ggchem file: pp.dat'
          print*, 'Find the matched AND NOT MATCHED molecules/atoms'
          print*, 'here: nasa2ggchem.dat'          
          
          open(unit=8895, file='nasa2ggchem.dat', status='replace')
          write(8895, *) '# Matched elements:'
          write(8895, *) merge(atnames, diagempta, atactive)
          write(8895, *) '# UNmatched elements:'
          write(8895, *) merge(diagempta, atnames, atactive)
          write(8895, *) ''
          write(8895, *) '# Matched molecules:'
          write(8895, *) merge(molnames, diagemptm, molactive)
          write(8895, *) '# UNmatched molecules:'
          write(8895, *) merge(diagemptm, molnames, molactive)
          close(8895)
          warnnasa = .False.
          !stop
        endif
       endif
C       Final heat capacities        
        cpR = cpRsum/psum
        cvR = cpR - 1
        gamma = cpR/cvR

      END SUBROUTINE calc_adiaindex

C Moist convection (LATENT=1): c_p -> c_p+sum L^2 q_s/(R_v T^2) and
C ADIA numerator 1+sum L q_s/(R_d T) in saturated layers (Gamma_w).
      SUBROUTINE MOIST_CP(k, T, PG, xmu, cp, moist_grad_factor)
      implicit none
      include 'parameter.inc'
      integer k, i
      real*8 T, PG, xmu, cp, moist_grad_factor, cond_pvap
      real*8 dcp, dnum, rd, xmu_amu, psat, xs, w, xl, rv, qs
      character(len=50) moist_cond_names(nr_cond)
      integer :: moist_cond_idx(nr_cond)
      common /moist_reg/ moist_cond_idx
      common /moist_regc/ moist_cond_names
      integer, parameter :: n_phase_max = 3
      real*8 cond_heatf_gas(nr_cond), cond_molmass_gas(nr_cond)
      real*8 cond_heatf_phase(nr_cond,n_phase_max)
      real*8 cond_T_lo_phase(nr_cond,n_phase_max)
      real*8 cond_T_hi_phase(nr_cond,n_phase_max)
      integer cond_n_phases(nr_cond)
      common /latent_thermo/ cond_heatf_gas,
     >    cond_molmass_gas, cond_n_phases,
     >    cond_heatf_phase,
     >    cond_T_lo_phase,
     >    cond_T_hi_phase
      real*8 ppallat, ppallmol, rhonallat, rhonallmol, gg_partpp
      real*8 ppat, ppmol
      integer idmarcspres, idggchempres, idmarcspart, idggchempart
      common /ggchempp/ppallat(ndp,22),ppallmol(ndp,543)
     >                ,rhonallat(ndp,22),rhonallmol(ndp,543)
     >                ,gg_partpp(ndp,400)
     >                ,ppat(22),ppmol(543)
     >                ,idmarcspres(32),idggchempres(32)
     >                ,idmarcspart(75),idggchempart(75)
     >                ,atnames(22),molnames(543),molnames2(75)
      character atnames*2, molnames*8, molnames2*4
      real*8 moist_w(ndp), moist_lfrac(ndp)
      common /moist_conv/ moist_w, moist_lfrac
      real*8 moist_wc(ndp,nr_cond)
      common /moist_wcc/ moist_wc
      real*8 cond_lat
      real*8 moist_debug_array(ndp,8), wmx, xlx
      common /moist_dbg/ moist_debug_array
      dcp = 0.d0
      wmx = 0.d0
      xlx = 0.d0
      dnum = 0.d0
      rd = 1.380649d-16/xmu
      xmu_amu = xmu/1.66053906660d-24
      do i=1,nr_cond
        if (moist_cond_idx(i).le.0) cycle
        psat = cond_pvap(moist_cond_names(i), T)
        if (psat.le.0.d0 .or. cond_molmass_gas(i).le.0.d0) cycle
        xs = min(psat/PG, 1.d0)
C w frozen per layer (MOIST_W_SET), so T-derivatives follow saturation
        w = moist_wc(k,i)
        if (w.le.0.d0) cycle
        xl = cond_lat(i, T)
        if (xl.le.0.d0) cycle
        rv = 8.314462618d7/cond_molmass_gas(i)
        qs = xs*cond_molmass_gas(i)/xmu_amu
        wmx = max(wmx, w)
        xlx = xl
        dcp = dcp + w*xl*xl*qs/(rv*T*T)
        dnum = dnum + w*xl*qs/(rd*T)
      enddo
      moist_grad_factor = 1.d0 + dnum
      moist_debug_array(k,1:8) = (/T, PG, xmu, cp, cp+dcp,
     &  moist_grad_factor, wmx, xlx/)
      cp = cp + dcp
      moist_lfrac(k) = dcp/cp
      END SUBROUTINE MOIST_CP

C Per layer, frozen for one SOLVE pass: saturation weight w (0 at
C S=1-2*band, 1 at S>=1) and the moist buoyancy factor moist_buoyancy.
      SUBROUTINE MOIST_W_SET(ntau, TT, PP)
      implicit none
      include 'parameter.inc'
      integer ntau, k, i
      real*8 TT(ndp), PP(ndp), cond_pvap, psat, x_sat, sat, w_sat
      real*8, parameter :: sat_ramp_half = 0.05d0
      real*8 cond_lat, x_vap, molmass_mean, molmass_dry, molmass_vap
      real*8 q_sat, q_over_qcrit
      real*8 moist_buoyancy(ndp), moist_q_over_qcrit(ndp)
      common /moist_crit/ moist_buoyancy, moist_q_over_qcrit
      real*8 mu_metpe(ndp)
      common /cmuk/ mu_metpe
      integer, parameter :: n_phase_max = 3
      real*8 cond_heatf_gas(nr_cond), cond_molmass_gas(nr_cond)
      real*8 cond_heatf_phase(nr_cond,n_phase_max)
      real*8 cond_T_lo_phase(nr_cond,n_phase_max)
      real*8 cond_T_hi_phase(nr_cond,n_phase_max)
      integer cond_n_phases(nr_cond)
      common /latent_thermo/ cond_heatf_gas,
     >    cond_molmass_gas, cond_n_phases,
     >    cond_heatf_phase,
     >    cond_T_lo_phase,
     >    cond_T_hi_phase
      character(len=50) moist_cond_names(nr_cond)
      integer :: moist_cond_idx(nr_cond)
      common /moist_reg/ moist_cond_idx
      common /moist_regc/ moist_cond_names
      real*8 ppallat, ppallmol, rhonallat, rhonallmol, gg_partpp
      real*8 ppat, ppmol
      integer idmarcspres, idggchempres, idmarcspart, idggchempart
      common /ggchempp/ppallat(ndp,22),ppallmol(ndp,543)
     >                ,rhonallat(ndp,22),rhonallmol(ndp,543)
     >                ,gg_partpp(ndp,400)
     >                ,ppat(22),ppmol(543)
     >                ,idmarcspres(32),idggchempres(32)
     >                ,idmarcspart(75),idggchempart(75)
     >                ,atnames(22),molnames(543),molnames2(75)
      character atnames*2, molnames*8, molnames2*4
      real*8 moist_w(ndp), moist_lfrac(ndp)
      common /moist_conv/ moist_w, moist_lfrac
      real*8 moist_wc(ndp,nr_cond)
      common /moist_wcc/ moist_wc
      do k=1,ntau
        moist_w(k) = 0.d0
        moist_buoyancy(k) = 1.d0
        moist_q_over_qcrit(k) = 0.d0
        do i=1,nr_cond
          moist_wc(k,i) = 0.d0
          if (moist_cond_idx(i).le.0) cycle
          psat = cond_pvap(moist_cond_names(i), TT(k))
          if (psat.le.0.d0) cycle
          x_sat = min(psat/PP(k), 1.d0)
          sat = ppallmol(k,moist_cond_idx(i))/PP(k)/x_sat
          w_sat = (sat - (1.d0-2.d0*sat_ramp_half))
     >      /(2.d0*sat_ramp_half)
          w_sat = min(1.d0, max(0.d0, w_sat))
          moist_wc(k,i) = w_sat
          moist_w(k) = max(moist_w(k), moist_wc(k,i))
          if (cond_molmass_gas(i).le.0.d0) cycle
C q_over_qcrit = q/q_crit (Leconte+2017), with
C q_crit = Mv/(Mv-Md)*R*T/(L*Mv);
C negative if the vapour is lighter than the dry gas (Earth).
          molmass_vap = cond_molmass_gas(i)
          molmass_mean = mu_metpe(k)/1.66053906660d-24
          x_vap = min(ppallmol(k,moist_cond_idx(i))/PP(k), 0.99d0)
          molmass_dry = (molmass_mean - x_vap*molmass_vap)/(1.d0-x_vap)
          q_sat = x_sat*molmass_vap
     >      /(x_sat*molmass_vap + (1.d0-x_sat)*molmass_dry)
          q_over_qcrit = q_sat*(molmass_vap-molmass_dry)/molmass_vap
     >      *cond_lat(i,TT(k))*molmass_vap/(8.314462618d7*TT(k))
          moist_q_over_qcrit(k) = max(moist_q_over_qcrit(k),
     >      q_over_qcrit)
C Saturated parcel: drho/rho = -(1-q/q_crit)*dT/T, so buoyancy fades
C to zero at q_crit and moist convection stops above it.
          moist_buoyancy(k) = moist_buoyancy(k)
     >      *(1.d0 - w_sat*min(1.d0, max(0.d0, q_over_qcrit)))
        enddo
      enddo
      END SUBROUTINE MOIST_W_SET

C NASA9 H(T) [J/mol] from a1..a7 and b1 (a(8)).
      real*8 function cond_nasa_h(a, temp)
      implicit none
      real*8 a(8), temp
      cond_nasa_h = 8.314462618d0*temp*(-a(1)/temp**2
     >  + a(2)*log(temp)/temp + a(3) + a(4)*temp/2.d0
     >  + a(5)*temp**2/3.d0 + a(6)*temp**3/4.d0 + a(7)*temp**4/5.d0
     >  + a(8)/temp)
      end function cond_nasa_h

C Latent heat L(T) [erg/g] = (H_gas - H_cond)/M from NASA9 polynomials;
C phases blended linearly within lat_dtb K of a range edge, heatf fallback.
      real*8 function cond_lat(ic, temp)
      implicit none
      include 'parameter.inc'
      integer ic, j, ig
      real*8 temp, t, hg, hc, wj, wsum, lsum, tmin, tmax, cond_nasa_h
      real*8, parameter :: lat_dtb = 2.0d0
      integer, parameter :: n_phase_max = 3
      real*8 cond_heatf_gas(nr_cond), cond_molmass_gas(nr_cond)
      real*8 cond_heatf_phase(nr_cond,n_phase_max)
      real*8 cond_T_lo_phase(nr_cond,n_phase_max)
      real*8 cond_T_hi_phase(nr_cond,n_phase_max)
      integer cond_n_phases(nr_cond)
      common /latent_thermo/ cond_heatf_gas,
     >    cond_molmass_gas, cond_n_phases,
     >    cond_heatf_phase,
     >    cond_T_lo_phase,
     >    cond_T_hi_phase
      real*8 lp_gas(nr_cond,3,8), lp_gas_tlim(nr_cond,4)
      real*8 lp_ph(nr_cond,n_phase_max,8)
      integer lp_gas_n(nr_cond), lp_ph_ok(nr_cond,n_phase_max)
      common /latent_poly/ lp_gas, lp_gas_tlim, lp_ph, lp_gas_n,
     >  lp_ph_ok
      cond_lat = -1.d0
      if (cond_molmass_gas(ic).le.0.d0 .or. cond_n_phases(ic).le.0)
     >  return
      tmin = cond_T_lo_phase(ic,1)
      tmax = cond_T_hi_phase(ic,1)
      do j=2,cond_n_phases(ic)
        tmin = min(tmin, cond_T_lo_phase(ic,j))
        tmax = max(tmax, cond_T_hi_phase(ic,j))
      enddo
      t = min(max(temp, tmin), tmax)
      hg = cond_heatf_gas(ic)
      if (lp_gas_n(ic).gt.0) then
        ig = 1
        do j=1,lp_gas_n(ic)
          if (t.ge.lp_gas_tlim(ic,j)) ig = j
        enddo
        hg = cond_nasa_h(lp_gas(ic,ig,:), t)
      endif
      wsum = 0.d0
      lsum = 0.d0
      do j=1,cond_n_phases(ic)
        wj = min(1.d0, max(0.d0,
     >    (t-(cond_T_lo_phase(ic,j)-lat_dtb))/(2.d0*lat_dtb)))
     >     * min(1.d0, max(0.d0,
     >    ((cond_T_hi_phase(ic,j)+lat_dtb)-t)/(2.d0*lat_dtb)))
        if (wj.le.0.d0) cycle
        if (lp_gas_n(ic).gt.0 .and. lp_ph_ok(ic,j).eq.1) then
          hc = cond_nasa_h(lp_ph(ic,j,:), t)
          lsum = lsum + wj*(hg - hc)
        else
          lsum = lsum + wj*(cond_heatf_gas(ic)-cond_heatf_phase(ic,j))
        endif
        wsum = wsum + wj
      enddo
      if (wsum.gt.0.d0) cond_lat = lsum/wsum/cond_molmass_gas(ic)*1.d7
      end function cond_lat

C
      SUBROUTINE TINT(N,X,Y,XINT,YINT)
      implicit real*8 (a-h,o-z)
C
C        DENNA ENDIMENSIONELLA INTERPOLATIONSRUTIN ARBETAR MED SUCCESIV
C        HALVERING. I PRINCIP BAADE INTER- OCH EXTRAPOLERAR DEN VILLIGT.
C        VARNING SKRIVS DOCK UT VID EXTRAPOLATION. INTERPOLATIONERNA SKE
C        MED TREPUNKTSFORMEL, SUBR.  I N P 3  .
C        ***** OBSERVERA. TABELLERNA SKALL VARA V A E X A N D E ******
C
      DIMENSION X(N),Y(N),ARG(3),FUNK(3)
      COMMON/UTPUT/IREAD,IWRIT
C
      NOEV=N
      NED=1
    1 NP=(NED+NOEV)/2
      IF(XINT-X(NP))2,2,3
    2 NOEV=NP
      GO TO 4
    3 NED=NP
    4 IF(NOEV-NED-2)5,5,1
    5 IF(NOEV-2)7,7,6
    6 J=NOEV-3
      GO TO 8
    7 J=NOEV-2
    8 DO9 K=1,3
      JP=K+J
      ARG(K)=X(JP)
    9 FUNK(K)=Y(JP)
      IF(ARG(1)-XINT)11,11,12
   11 IF(ARG(3)-XINT)12,13,13
   12 WRITE(IWRIT,200)XINT,ARG
  200 FORMAT(37H VARNING. EXTRAPOLATION I TINT. XINT=,E12.5,3X,4HARG=,
     *3E12.5)
   13 CALL INP3(ARG,FUNK,XINT,YINT)
      RETURN
      END
C*
C*NEW PDS MEMBER FOLLOWS
C*
      SUBROUTINE SOLVE(NEW)
      implicit real*8 (a-h,o-z)
C TDWORK_FIX (2026-11-26): step_max/twant_prev (the KORT=4/5/6 damping
C ceiling) only seeds on IT.EQ.1, but that seed sits behind the same
C ".AND. .NOT. t_bad" guard added to protect it from corruption
C (6e877a6). An iteration-1 Newton rejection -- common on a cold or
C extreme-PE restart -- skips the seed entirely, leaving step_max at its
C zero-init default; 1.2*0 is a fixed point, so every later wanted
C correction clamps to 0.0 for the rest of the run. Seed once, the
C first time this block is actually reached, regardless of IT.
      logical, save :: step_max_set = .false.
      real*8 :: t_damp_bound
      logical :: guard_forced_stop
      INTEGER K_RADEQ, k_t_corr_max
      REAL*8 convec_efficiency, convec_flux, convec_grad_excess,
     &  convec_velocity, geom_height, t_corr_max, t_corr_max_lowest,
     &  t_corr_max_prev, t_corr_max_signed, t_step_bound,
     &  t_step_bound_prev, t_step_trigger, teff_kzz
      common /guard_stop/ guard_forced_stop
C
C SOLVE PERFORMS ONE NEWTON-RAPSON ITERATION ON THE MODELATMOSPHERE PROB
C INCLUDING LOCAL CONVECTION.THE STATE OF THE ATMOSPHERE IS DESCRIBED BY
C NUMBER OF VARIABLES SUCH AS TEMPERATURE,ELECTRON PRESSURE,TOTAL PRESSU
C CONVECTIVE FLUX ETC..TO EACH VARIABLE CORRESPONDS A CERTAIN CONDITIONA
C EQUATION WICH DETERMINES THAT VARIABLE,ASSUMING THE OTHER VARIABLES BE
C KNOWN.
C
C NAMING CONVENTION.THE VARIABLES HAVE NAMES WITH A DOUBLE OCCURANCE OF
C FIRST LETTER,CORRECTIONS (TO BEE COMPUTED IN THIS ITERATION) HAVE SING
C OCCURANCE OF FIRST LETTER.RIGHTHANDSIDENAMES BEGIN WITH R.
C
C VARIABLES ARE CENTERED ON INTEGER AND HALFINTEGER TAU-POINTS AS INDICA
C BY 'I' OR 'H' ON THE FOLLOWING COMMENT CARDS.
C
C VARIABLE CORRECTION                                           HALF-INT
C PPR      PR         RADIATION PRESSURE                             I
C PPT      PT         TURBULENT PRESSURE                        H
C PP       P          TOTAL PRESSURE                                 I
C convec_efficiency       G          CONVECTIVE EFFICIENCY,GAMMA
C H
C geom_height       Z          GEOMETRIC HEIGTH
C H
C convec_grad_excess       D          GRADIENT
C DIFFERENCE,DELTA-DELTAPRIME      H
C convec_velocity       V          CONVECTIVE VELOCITY
C H
C convec_flux      FC         CONVECTIVE FLUX
C H
C PPE      PE         ELECTRON PRESSURE                              I
C TT       T          TEMPERATURE                                    I
C XJ                  MEAN INTENSITY                                 I
C
C NAMES OF THE PARTIAL DERIVATIVES ARE FORMED WITH A FIRST PART FROM THE
C EQUATION TO WICH IT BELONGS,AND A SECOND PART WICH IS THE NAME OF THE
C VARIABLE WITH RESPECT TO WICH THE DERIVATIVE IS TAKEN.(DOUBLE OCCURANC
C IF NECESSARY TO AVOID CONFUSION).
C
C PRPR,PRT
C PTPT,PTV,PTPE,PTT
C PPP,PPPE,PPTT
C GGG,GV,GPE,GT
C ZZZ,ZPE,ZT
C DDD,DP,DG,DPE,DT
C VVV,VZ,VD,VPE,VT
C FCFC,FCP,FCD,FCV,FCPE,FCT
C PEPE,PEPR,PEPT,PEP,PET
C TXJ,TFC,TTT
C
C STATE VARIABLES
      include 'parameter.inc'
C Cloud-free (gas-only) Rosseland mean, for TRYCK's CLDOM pressure fix.
      DIMENSION ROSS_NC(NDP),ROSSP_NC(NDP)
      DIMENSION ROSS_BAND(NDP),ROSSP_BAND(NDP),SUMW_BAND(NDP)
      DIMENSION TTTDIAG_RAW(NDP),TTTSUB_RAW(NDP),RT_RAW(NDP)
      DIMENSION TTTDIAG_FIN(NDP),TTTSUB_FIN(NDP),RT_FIN(NDP)
      DIMENSION T_SNAP(NDP)
      INTEGER ibad_dbg
      LOGICAL :: trace_opened_dbg = .FALSE.
      LOGICAL :: mihal_opened_dbg = .FALSE.
      LOGICAL :: pepe_opened_dbg = .FALSE.
      LOGICAL :: ffcffl_opened_dbg = .FALSE.
C FRAD_DEBUG: live, per-layer bolometric radiative flux (Eq. 21 of
C VIRGA paper arXiv:2508.15102) -- not yet consumed anywhere, this is
C exploratory instrumentation towards an alternative Kzz formalism.
      DIMENSION F_RAD(NDP),F_CONV_EQ21(NDP),KZZ_EQ20(NDP)
      LOGICAL :: frad_opened_dbg = .FALSE.
      real*8 :: ffcffl_rt_before, ffcffl_ffl_k, ffcffl_ffl_k1
      real*8 :: ffcffl_ffc_k1
      COMMON /STATEC/PPR(NDP),PPT(NDP),PP(NDP),convec_efficiency(NDP),
     &  geom_height(NDP),convec_grad_excess(NDP),
     *convec_velocity(NDP),convec_flux(NDP),PPE(NDP),TT(NDP),TAULN(NDP),
     &  stro(ndp),
     *NTAU,ITER
      common /ckdtpe/dpex,kdtpe
      common /dpeset/ dpein,dtin, pe_corr(ndp)
C LATENT: cloud condensation heat flux, added into RT(K) below only
C when latent=1 -- see OSTABLOOK for how these commons are filled.
      integer :: cndnsa, clouds, latent
      integer, parameter :: n_phase_max = 3
      integer :: cond_n_phases
      common /latent_thermo/ cond_heatf_gas(nr_cond),
     >    cond_molmass_gas(nr_cond), cond_n_phases(nr_cond),
     >    cond_heatf_phase(nr_cond,n_phase_max),
     >    cond_T_lo_phase(nr_cond,n_phase_max),
     >    cond_T_hi_phase(nr_cond,n_phase_max)
      real*8 :: sedflux_in(ndp,nr_cond)
      common /latent_sedflux/ sedflux_in
      common /virga_ramp/ virgaramp, virgaramp_min, virga_ramp_it,
     >   cond_strength(ndp), ramp_length(ndp), virga_frac_cond(ndp),
     >   virgaramp_clouds, ramp_length_clouds(ndp),
     >   virga_frac_clouds(ndp)
      integer :: virgaramp, virgaramp_min, virga_ramp_it, ramp_length,
     >   virgaramp_clouds, ramp_length_clouds
      real*8 :: cond_strength, virga_frac_cond, virga_frac_clouds
      integer :: force_abund_next
      common /force_abund/ force_abund_next
      real*8 :: FFL(ndp), L_cond
      integer :: i_cond, j_phase
      real*8 cond_lat
      real*8 moist_debug_array(ndp,8)
      common /moist_dbg/ moist_debug_array
      real*8 moist_w(ndp), moist_lfrac(ndp)
      common /moist_conv/ moist_w, moist_lfrac
      real*8 moist_buoyancy(ndp), moist_q_over_qcrit(ndp)
      common /moist_crit/ moist_buoyancy, moist_q_over_qcrit
      real*8, parameter :: conv_relax = 0.5d0
      real*8 :: grad_mlt, vv_mlt, gg_mlt, dd_mlt, ffc_mlt
      real*8 :: vv_clip_min, ffc_clip_min
      integer :: n_vv_clip, n_ffc_clip, k_ffc_clip
      integer :: nchk
      logical :: t_bad
      real*8 :: tpe_incr
C Newton guard v2: relative limit, per-iteration log, stop after n_tbad_max
      integer, save :: n_tbad = 0
      integer, parameter :: n_tbad_max = 5
      real*8, parameter :: gdmax = 1.d4
C STRICT_GUARD (2026-11-27): alternative, more permissive guard mode --
C flip to .true. and rebuild to test it. Drops the magnitude-ratio
C check (gd_x.gt.gdmax) entirely and only rejects on NaN/Inf (already
C unconditional below) or a physically-positive-definite quantity
C (T, PE, P, PR) being driven to <=0. Default .false. keeps the
C existing ratio-based behavior completely unchanged.
      logical, parameter :: STRICT_GUARD = .false.
C VIRGA_FREEZE_LOCATION (2026-11-30): ON by default in this clean/
C production file. icalc_cloud fires once at it=1 and never again, so
C VIRGA's cloud is computed once at full physical magnitude and never
C relocated -- this is the validated converged configuration (jobs
C 1008770 / 1013953, marcs_full_numerics_doc.md section 6bis). Use
C marcs_clouds_debug.f instead if you need the dynamic/relocating
C cloud or the full diagnostic instrumentation.
      logical, parameter :: virga_freeze_location = .false.
      integer :: iv, gd_bk, gd_bv, gd_k(6)
      real*8 :: gd_c(6), gd_s(6), gd_r(6), gd_x
      real*8 :: step_scale, step_max, twant_max, twant_prev
      integer :: k_twant
      logical :: gd_bad
C
C DIMENSIONS
      DIMENSION PTAU(NDP),ROSSP(NDP),SUMW(NDP),ROSST(NDP),ROSSPE(NDP)
     *,XL(500),W(500)
     *,XJ1(NDP),XJ2(NDP),XJ3(NDP),XJT1(NDP),XJT2(NDP),XJT3(NDP)
     *,XJPE1(NDP),XJPE2(NDP),XJPE3(NDP)
     *,PR(NDP),PRT(NDP,NDP),PRJ(NDP)
     *,PT(NDP),PTV(NDP),PTPE(NDP),PTT(NDP)
     *,P(NDP),PPPE(2*NDP),PPTT(2*NDP)
     *,GV(NDP),GPE(NDP),GT(NDP)
     *,DP(2*NDP),DG(NDP),DPE(NDP,NDP),DT(NDP,NDP),DV(NDP)
      DIMENSION D(NDP),DTS(2*NDP),DPS(2*NDP),DPES(2*NDP)
     *,V(NDP),VD(NDP),VPE(NDP,NDP),VT(NDP,NDP)
     *,FC(NDP),FCD(NDP),FCV(NDP),FCPE(NDP,NDP),FCT(NDP,NDP)
     *,PE(NDP),PEPE(NDP,NDP),PET(NDP,NDP)
     *,T(NDP),TTT(NDP,NDP),TPE(NDP,NDP),TJ1(NDP),TJ2(NDP),TTTS(NDP)
     *,PRPE(NDP,NDP),RTS(NDP)
     *,SCRATC(NDP,NDP),DBPL(NDP)
     *,XT(NDP),ST(NDP),DLNX(NDP),XLOG(NDP)
     *,XPE(NDP),SPE(NDP)
     *,RPR(NDP),RP(NDP),RD(NDP),RV(NDP),RFC(NDP),RPE(NDP),RT(NDP)
     *,TAUTAU(NDP) 
      LOGICAL NEWV, exist
      real*8 a,b,c,aa,bb,cc,aaa,ccc,STBZ,IR,RS,R,TIR, bpl_var
      character*24 idmodl
      logical:: first_call_rad = .True.
      logical:: file_exists
      integer:: ios_fluxrad
      integer abund_freq,icalc_abund
      integer onemor
C
C CONNECTIONS VIA COMMON.
C THE COMMENTED COMMONS MUST BE INITIATED OUTSIDE THIS ROUTINE BEFORE IT
C IS CALLED.
C JTAU=NUMBER OF TAUPOINTS, TAU=TAUSCALE.
C NLAM=NUMBER OF LAMBDAPOINTS, XL=LAMBDAPOINTS, W=INTEGRATIONWEIGHTS.
C K_RADEQ=LOWER LIMIT OF RADIATIVE EQUILIBRIUM CONDITION, TAUMAX NOT
C USED.
C PALFA,PBETA,PNY,PNY = MIXING LENGTH THEORY COEFFICIENTS.
C GRAV=SURFACE GRAVITY, TEFF=EFFECTIVE TEMPERATURE, FLUX=STEFAN*TEFF**4/
      CHARACTER MOLNAME*4,OSFIL*60,SAMPLING*3
      COMMON/COS/WNOS(NWL),CONOS(NDP,NWL),WLOS(NWL),WLSTEP(NWL)
     *    ,KOS_STEP,NWTOT,NOSMOL,NEWOSATOM,NEWOSATOMLIST
     *    ,nchrom,OSFIL(maxosmol),MOLNAME(maxosmol),SAMPLING
      COMMON /CLEVETAT/GEFF(NDP),PPRG(NDP),AMLOSS
      COMMON /CMOLRAT/ FOLD(NDP,8),MOLOLD,KL
      common /CPRINT/NPRINT
      COMMON /TAUC/TAU(NDP),DTAULN(NDP),JTAU
      real*8 tau_beam,xj_beam
      integer i_mu
      COMMON /CVAAGL/XL,W,NLAM
      COMMON /CSTYR/K_RADEQ,NOCONV /DEBUG/KDEBUG
C MIHAL_GUARD: TAU above which radiative equilibrium (K<=K_RADEQ) is
C too deep -- flux constancy belongs there instead.
      real*8, parameter :: tau_thick_warn = 1.d0
      COMMON /MIXC/PALFA,PBETA,PNY,PY /CVFIX/VFIX
      COMMON /CG/GRAV,KONSG /CTEFF/TEFF,FLUX
      COMMON /CMETPE/ PPEL(NDP), METPE
      COMMON /NATURE/BOLTZK,CLIGHT,ECHARG,HPLNCK,PI,PI4C,RYDBRG,
     * STEFAN
      COMMON /CPF/PF,PFE,PFD,FIXROS,ITSTOP
      LOGICAL PF,PFE,PFD,FIXROS,ITSTOP
CUGJ FFR in excess     COMMON /CSPHER/DIFLOG,RADIUS,RR(NDP),NCORE,FFR(NDP)
      dimension ffr(ndp)
      COMMON /CSPHER/DIFLOG,RADIUS,RR(NDP),NCORE 
C OWN COMMONS
      COMMON /CTRAN/X(NDP),S(NDP),BPLAN(NDP),XJ(NDP),HFLUX(NDP),XK(NDP)
     & ,dumtran(4*ndp),idumtran(3)
      COMMON /CTRAN2/EJ(NDP),TOTEJ(NDP),TOTIR(NDP),E(NDP),TOTE(NDP),
     & E_P(NDP),EJ_P(NDP), EJ_PLANET(NDP), E_PLANET(NDP), f(nwl)
      COMMON /CANGLE/XMU(6),XMU2(6),H(6),MMU_PP
      COMMON /CSURF/HSURF,Y1(NRAYS)
      COMMON /ROSSC/ROSS(NDP),CROSS(NDP) /RHOC/RHO(NDP)
      COMMON /CARC1/ISTRAL,IDRAB1,IDRAB2,IDRAB3,IDRAB4,IDRAB5,IDRAB6,
     &              IARCH
      COMMON /CARC2/T,FC,FLUXME(NWL),TAU5(NDP),INORD
      COMMON /Cspec/spec(nwl,3),ispec
      COMMON /CI8/PGC,ROC,EC
      COMMON /NEWMO/NEWMOD
      COMMON /MASSE/RELM
      COMMON /CORRECT/TDIFF,TCONV,KORT
      COMMON /CIT/IT,ITMAX
C
C SPACE ALLOCATION
      COMMON /SPACE1/XJ1,XJ2,XJ3,TJ1,TJ2,XJT1,XJT2,XJT3,PRJ,TTT,PRT
     &  ,XJPE1,XJPE2,XJPE3,TPE,PRPE
      COMMON /SPACE2_PP/FCT,FCPE,PET,PEPE
! IRRADIATION
      COMMON /CROSSIR/ROSSIR(NDP),ROSSPIR(NDP),SUMWIR(NDP),TAURIR(NDP)
      COMMON /CPLANCKIR/PLANCKIR(NDP),PLANCKPIR(NDP),SUMWPIR(NDP),
     &     TAUPIR(NDP)
      COMMON /CIR/TAUIR(NDP),XIR(NDP,NWL),SIR(NDP,NWL),synspec(nwl),
     * DTAUIR(NDP), DTAUPLANET(NDP), DTAUP(NDP)
      common /cirinp/steff,reflect,f_irrad,h_irrad,
     > wlambda,bstar,spectrum_scale,irrinp,irrin,input_star_spec
      common /irradcs/Pstar(ndp),rstar, semimajor,tbottom         !irrin=1~comp.irrad,steff=rad*
      common /dustplot/ x_gas(ndp,nwl), s_gas(ndp,nwl), gas_opac(ndp)
      common /ch4/ nch4
      common /ctcorlast/tcorlast 
      DATA IVERS,IEDIT/21,1/
      common /noneq/ conv_crit,krome_on,krome_photo_on,
     >  krome_photo_scale,mixing_on
C krome_photo_scale was implicitly INTEGER here; real*8 like MAINB.
      real*8 krome_photo_scale
      common /noneq_output/ krome_debug,krome_return
      common /noneq_initabund/ krome_init_abund_on
      common /photochem/ FLUX_RAD(ndp,nwreal) !second dimension should be nwtot, in most cases 7949
      common /starspec/ stellar_spectrum(nwreal),index_wlambda
      common /eddy_diff/ K_zz(ndp),H_p(ndp),vert_mix_time(ndp),teff_kzz
C K_zz was implicitly INTEGER (name starts with K); typed real*8 in all 4 routines.
      real*8 K_zz
      common /virga/ ivirga_on, cndnsa, clouds, latent
      common /conv_help/ abund_freq, icalc_abund
      common /onemor_it/ onemor
C ICALC_CLOUD (2026-11-27): own cadence for VIRGA, decoupled from
C icalc_abund's general chemistry cadence. Declared/set here, not yet
C wired into the VIRGA call site below (still gated on icalc_abund).
      integer :: icalc_cloud
      common /conv_help2/ icalc_cloud

      if (krome_on.EQ.1) then
        if (krome_photo_on.EQ.1) then
        if (first_call_rad.eq..True.) then
         if (nwtot.ne.nwreal) then
         write(*,*) "Number of wavelengths after OS calc", nwtot, 
     >   "not the same as number of wavelengths for FLUX_RAD", nwreal,
     >   "please adjust nwreal to match nwtot"
         stop
         endif
        FLUX_RAD(:,:)=0 !initialize radiative flux array with zeros in case somethign goes wrong in the intensity calculations        
        inquire(file="krome_flux_rad.dat",exist=file_exists)

        if (file_exists) then
        write(*,*) "Found krome_flux_rad.dat, write data into FLUX_RAD"
        open(unit=7373,file="krome_flux_rad.dat",status='old',readonly)
        read(7373,*) !read first line before actually writing the data into FLUX_RAD
        ios_fluxrad=0
        fluxrad_layers: do k=1,ntau
         do j=1,nwreal
          read(7373,*,iostat=ios_fluxrad) dummy_k,dummy_wl,FLUX_RAD(k,j) !first two entries dont matter just dummies
          if (ios_fluxrad.ne.0) exit fluxrad_layers
         enddo
        enddo fluxrad_layers
        close(7373)
C krome_flux_rad.dat is a per-(layer,wavelength) cache carried over from
C a previous run to speed up convergence -- if the LOGTAU grid (ntau) or
C wavelength grid (nwreal) changed since it was written, the file is too
C short for the current run and the plain read above used to crash with
C an opaque "forrtl: severe (24): end-of-file during read, unit 7373"
C runtime error. Detect that here (iostat non-zero means EOF hit before
C all ntau*nwreal records were read) and fall back to the same
C zero-initialized FLUX_RAD used when the file is missing entirely,
C with a message that says exactly what to do about it.
        if (ios_fluxrad.ne.0) then
          write(*,*) "ERROR: krome_flux_rad.dat ended before supplying"
          write(*,*) "all ntau*nwreal records needed for this run's"
          write(*,*) "grid (ntau=",ntau,", nwreal=",nwreal,")."
          write(*,*) "This file was carried over from a previous run"
          write(*,*) "with a different LOGTAU/wavelength grid and no"
          write(*,*) "longer matches -- comment out the line copying"
          write(*,*) "krome_flux_rad.dat into TMPDIR in your runmarcs"
          write(*,*) "script so this run regenerates its own instead"
          write(*,*) "of reusing the stale, mismatched cache."
          FLUX_RAD(:,:)=0
        endif
        else
        write(*,*) "Did not find krome_flux_rad.dat, consider using
     > such a file for better convergence"
        endif  
C       
        first_call_rad=.False.
        endif
       endif
      endif       

      if (it.eq.1) then

C Start value for K_zz: converged Teff of Q5. The frozen cloud keeps
C the it=1 K_zz, so the old 400 K guess made it 3.2 times too high.
       teff_kzz=299.5d0
      else
       teff_kzz=teffp
      endif

      if (mod(it,abund_freq).eq.0) then !recalculate abundances every abund_freq iterations
       icalc_abund=1
      else !freeze abundance updates in between, to speed up convergence
       icalc_abund=0
      endif
      if (onemor.eq.1) then !calc abundances for one more iteration after convergence to ensure correct abundances are used in final iteration
        icalc_abund=1
      endif
      if (it.eq.1) then !first iteration, need to calculate abundances
       icalc_abund=1
      endif
      if (it.eq.itmax) then !last iteration, need to calculate abundances
       icalc_abund=1
      endif
C the previous iteration's Newton correction was rejected -- force a
C fresh chemistry/virga recompute now rather than reuse frozen inputs.
      if (force_abund_next.eq.1) then
       icalc_abund=1
       force_abund_next=0
      endif
C ICALC_CLOUD: mirrors icalc_abund's periodic/onemor/itmax rules, but
C deliberately NOT the force_abund_next-on-rejection rule -- isolates
C whether recomputing VIRGA on every Newton rejection matters.
      if (mod(it,abund_freq).eq.0) then
       icalc_cloud=1
      else
       icalc_cloud=0
      endif
      if (onemor.eq.1) then
        icalc_cloud=1
      endif
      if (it.eq.1) then
       icalc_cloud=1
      endif
      if (it.eq.itmax) then
       icalc_cloud=1
      endif
      if (virga_freeze_location .and. it.gt.1) then
       icalc_cloud=0
      endif
C
C IN THIS SECTION THE MEAN INTENSITY IS ELIMINATED IN THE TRANSPORT EQUA
C LEAVING THE EXPLICIT TEMPERATURE DEPENDANCE OF FLUX AND RADIATION PRES
C IN THE MATRICES TTT AND PRT.
C
      IF (mmu_pp.GT.nrays) STOP  
     & ' solve: increase nrays in parameter.inc'
      IF (mmu_pp.GT.6) STOP ' solve: increase dimension to mmu_pp'
      ITER=ITER+1
C MIHAL_GUARD: catch common K_RADEQ/NOCONV misconfigs, checked once.
      IF (ITER.EQ.1) THEN
        IF (K_RADEQ.GE.NTAU) THEN
          WRITE(*,9821) K_RADEQ,NTAU
9821      FORMAT('K_RADEQ_GUARD: K_RADEQ=',I4,' >= NTAU=',
     &      I4,' -- every',
     &      ' layer uses radiative equilibrium, flux constancy is',
     &      ' never reached.')
        ENDIF
        IF (NOCONV.NE.K_RADEQ) THEN
          WRITE(*,9822) NOCONV,K_RADEQ
9822      FORMAT('K_RADEQ_GUARD WARNING: NOCONV=',I4,' does not match',
     &      ' K_RADEQ=',I4,' -- these are normally set equal (no-',
     &      'convection and radiative-equilibrium should end at the',
     &      ' same layer). Check this is intentional.')
        ENDIF
        IF (K_RADEQ.GE.1 .AND. K_RADEQ.LE.NTAU) THEN
          IF (TAU(K_RADEQ).GT.tau_thick_warn) THEN
            WRITE(*,9823) K_RADEQ,TAU(K_RADEQ),tau_thick_warn
9823        FORMAT('K_RADEQ_GUARD WARNING: radiative equilibrium is',
     &        ' used up to K=K_RADEQ=',I4,' where TAU=',1PE10.3,
     &        ', above the optically-thick guard TAU=',1PE10.3,
     &        '. Flux constancy should normally be used this deep;',
     &        ' expect convergence trouble at the switch boundary.')
          ENDIF
        ENDIF
      ENDIF
      INORD=IEDIT+10*IVERS
      FNORD=.1*INORD
C
C ZEROSET
      DO 110 I=1,NTAU
      PPRG(I) = 0.
      RT(I)=0.
      RPR(I)=0.
      ROSSP(I)=0.
      SUMW(I)=0.
      DO 110 J=1,NTAU
      TTT(I,J)=0.
      TPE(I,J)=0.
      PRT(I,J)=0.
      PRPE(I,J)=0.
110   CONTINUE
      kdtpe = 0
C 
C CALCULATE DETAILED ROSSELAND MEAN
      REWIND 11
      KL=1
      DUMMY=ROSSOP(TT(1),PPE(1), 1)
      PGA=PGC
      DO 116 K=1,NTAU
        KL=K
        DUMMY=ROSSOP(TT(K),PPE(K), k)
        ROSS(K)=1.0
        RHO(K)=ROC
        SUMW(K)=0.
        ROSSP(K)=0.
        ROSSP_NC(K)=0.
        ROSSP_BAND(K)=0.
        SUMW_BAND(K)=0.
116   CONTINUE
      pe_corr(1:ntau) = 0.0
      DO 117 J=1,NWTOT
        CALL OPAC(J,X,S)
        WRITE(11) X,S
        Y=((WLOS(J)/1.E4)**2)**3
        DO 117 K=1,NTAU
          YA=EXP(-1.438E8/(TT(K)*WLOS(J)))
          YA=YA/(1.-YA)**2/Y
          SUMW(K)=SUMW(K)+WLSTEP(J)*YA
        if (wlos(j).le.5000. .or. wlos(j).ge.1.e5) go to 117
C GASGRID: tau scale and dP/dtau from the gas opacity only.
          ROSSP(K)=ROSSP(K)+WLSTEP(J)*YA/(ROSS(K)*
     &      (x_gas(K,J)+s_gas(K,J)))
          ROSSP_NC(K)=ROSSP_NC(K)+WLSTEP(J)*YA/
     &      (ROSS(K)*(x_gas(K,J)+s_gas(K,J)))
          IF (WLOS(J).GE.40000. .AND. WLOS(J).LE.50000.)
     &      ROSSP_BAND(K)=ROSSP_BAND(K)+WLSTEP(J)*YA/
     &      (ROSS(K)*(X(K)+S(K)))
          IF (WLOS(J).GE.40000. .AND. WLOS(J).LE.50000.)
     &      SUMW_BAND(K)=SUMW_BAND(K)+WLSTEP(J)*YA
117   CONTINUE
1171  format(i5,1p8e12.3)
      REWIND 11
C
C TEMPERATURE AND ELECTRON PRESSURE PERTURBATIONS.
C KEEP THEM SMALL, TO STAY ON THE LINEAR PART.
C      DTX=0.001
C      DPEX=0.001
      DTX=dtin
      DPEX=dpein
      DO 111 K=1,NTAU
        KL=K
        T(K)=TT(K)*DTX
        PE(K)=PPE(K)*DPEX
        TT(K)=TT(K)+T(K)
        ROSSP(K)=SUMW(K)/ROSSP(K)
        ROSS_NC(K)=SUMW(K)/ROSSP_NC(K)
        IF (ROSSP_BAND(K).GT.0.D0) THEN
          ROSS_BAND(K)=SUMW_BAND(K)/ROSSP_BAND(K)
        ELSE
          ROSS_BAND(K)=ROSS(K)
        ENDIF
        gas_opac(K)=ROSS_NC(K)
        SUMW(K)=0.
        ROSST(K)=0.
111   CONTINUE
      kdtpe = 1
C
C FIRST WAVELENGTH LOOP, TO CALCULATE XT,ST AND SAVE.
      REWIND 12
      pe_corr(1:ntau) = 0.0
      DO 112 J=1,NWTOT
        CALL OPAC(J,X,S)
        WRITE(12) X,S
        Y=((WLOS(J)/1.E4)**2)**3
        DO 112 K=1,NTAU
          YA=EXP(-1.438E8/(TT(K)*WLOS(J)))
          YA=YA/(1.-YA)**2/Y
          SUMW(K)=SUMW(K)+WLSTEP(J)*YA
          XIR(K,J)=X(K)
          SIR(K,J)=S(K)
        if (wlos(j).le.5000. .or. wlos(j).ge.1.e5) go to 112
          ROSST(K)=ROSST(K)+WLSTEP(J)*YA/(ROSS(K)*
     &      (x_gas(K,J)+s_gas(K,J)))
112   CONTINUE
      DO 113 K=1,NTAU
        ROSST(K)=SUMW(K)/ROSST(K)
        SUMW(K)=0.
        ROSSPE(K)=0.
        TT(K)=TT(K)-T(K)
        PPE(K)=PPE(K)+PE(K)
        pe_corr(k) = pe(k)
113   CONTINUE
        kdtpe = 2            !information to tstgem about computing dpg/dpe
      REWIND 12
C
C SECOND WAVELENGTH LOOP, TO CALCULATE XPE,SPE AND SAVE.
      REWIND 14
      KL=1
      DUMMY=ROSSOP(TT(1),PPE(1),1)
      PGPE=PGC
      DO 114 J=1,NWTOT
        CALL OPAC(J,X,S)
        WRITE(14) X,S
        Y=((WLOS(J)/1.E4)**2)**3
        DO 114 K=1,NTAU
          YA=EXP(-1.438E8/(TT(K)*WLOS(J)))
          YA=YA/(1.-YA)**2/Y
          SUMW(K)=SUMW(K)+WLSTEP(J)*YA
        if (wlos(j).le.5000. .or. wlos(j).ge.1.e5) go to 114
          ROSSPE(K)=ROSSPE(K)+WLSTEP(J)*YA/(ROSS(K)*
     &      (x_gas(K,J)+s_gas(K,J)))
114   CONTINUE
      kdtpe = 3
      REWIND 14
      !CALL CLOCK
C
C FROM THIS POINT ON, ROSS() HOLDS THE TRUE ROSSELAND MEAN.  CROSS HOLDS
C THE RATIO OF THE TRUE TO APPROXIMATE MEANS, WHICH ARE NEEDED IN TRYCK.
      DO 123 K=1,NTAU
        KL=K
        ROSSPE(K)=SUMW(K)/ROSSPE(K)
        PPE(K)=PPE(K)-PE(K)
        CROSS(K)=ROSSP(K)/ROSSOP(TT(K),PPE(K),k)
        ROSS(K)=ROSSP(K)
        PTAU(K)=GRAV*TAU(K)/ROSS(K)
123   CONTINUE
C PRESSURE-INTEGRATOR COMPARISON DUMP (2026-11-24, moved after ROSS(K)
C gets its real value -- the first dump point caught it still at the
C ROSS(K)=1.0 placeholder). One-shot, IT=1.
      IF (IT.EQ.1) THEN
        OPEN(UNIT=771,FILE='ross_nc_dump.dat',STATUS='REPLACE')
        WRITE(771,*) 'GRAV=',GRAV
        WRITE(771,'(A)') '  K  TAU  DTAULN  ROSS  ROSS_NC  PP  TT'
        DO 772 KDMP=1,NTAU
          WRITE(771,773) KDMP,TAU(KDMP),DTAULN(KDMP),ROSS(KDMP),
     &      ROSS_NC(KDMP),PP(KDMP),TT(KDMP)
773       FORMAT(I4,6E16.7)
772     CONTINUE
        CLOSE(771)
      ENDIF
      !CALL CLOCK
C
C RIGHT HAND SIDE IN PRESSURE EQUATION
        KL=1
      CALL TAET(TT(1),PPE(1),PG,RO,DUM)
      DLNP=1./(1.+(ROSSPE(1)-ROSS(1))/ROSS(1)*PGA/(PGPE-PGA))
      RP(1)=GRAV*TAU(1)/(ROSS(1)*DLNP)+PPR(1)-PP(1)
C SIMPSONS RULE
      DO 101 K=2,NTAU
      F0=PTAU(K-1)
      F1=FOUR(PTAU,TAULN,K,NTAU)
      F2=PTAU(K)
      RP(K)=(F0+4.*F1+F2)*DTAULN(K)/6.-(PP(K)-PP(K-1))
101   CONTINUE
C
C TIME
      MSA=0
C     CALL MSLEFT(MSA)
      open(unit=960,file='wlos.dat',status='replace')
C WAVELENGTH LOOP
      FTOT=0.
      DO 149 K=1,NTAU
149   F_RAD(K)=0.
      write(960,*) '  J,  wlos[mu],   wn[cm-1]'
      DO 150 J=1,NWTOT
      wlambda = wlos(j)
      wlam_mu = wlos(j)/1.e4
      wn_cm1 = 1.e8/wlos(j)
      if(J/10*10.eq.J) write(960,996) J, wlam_mu, wn_cm1
      index_wlambda = j
      write(960,996) K, J, wlos(J), WLSTEP(J), Y
996   FORMAT(i5, i6, f10.2, f10.2, f10.2) 
C
      DO K=1,NTAU
            BPLAN(K)=BPL(TT(K),WLOS(J))
            DBPL(K)=DIVBP(TT(K),WLOS(J))  
      END DO
C
C CALCULATE OPACITY DERIVATIVES AT CONSTANT GAS PRESSURE
      READ (11) X,S
      READ (12) XT,ST
      READ (14) XPE,SPE
      DO 131 K=1,NTAU
        X(K)=X(K)/ROSS(K)
        S(K)=S(K)/ROSS(K)
        XT(K)=XT(K)/ROSST(K)
        ST(K)=ST(K)/ROSST(K)
        XPE(K)=XPE(K)/ROSSPE(K)
        SPE(K)=SPE(K)/ROSSPE(K)
        XLOG(K)=log10(X(K))
        XT(K)=log(XT(K)/X(K))*X(K)/T(K)
        ST(K)=log(ST(K)/S(K))*S(K)/T(K)
        XPE(K)=log(XPE(K)/X(K))*X(K)/PE(K)
        SPE(K)=log(SPE(K)/S(K))*S(K)/PE(K)
C PEGUARD: tiny Pe (cold models) makes the log ratio pure roundoff;
C /PE then gives ~1e50 and NaNs the T matrix (same guard as ROSSPE).
        IF (PE(K).LT.1.0D-20) THEN
          XPE(K)=0.D0
          SPE(K)=0.D0
        END IF
        DLNX(K)=XT(K)*(TT(K)/2.3)/X(K)
131   CONTINUE
C
C TIME
      MS=MSA

      MSOPAC=MS-MSA
C
C SOLVE TRANSPORTEQUATION WITH OLD STRATIFICATION.
      CALL TRANEQ
      DO 132 K=1,NTAU
      IF(XT(K)*(XJ(K)-BPLAN(K)).GT.X(K)*DBPL(K))
     & XT(K)=X(K)*DBPL(K)/(XJ(K)-BPLAN(K))
132   CONTINUE
      MS=MSA
C     CALL MSLEFT(MSA)
      MSTRAN=MS-MSA
C
C FLUX TO PRINT
      HSURF=MAX(HSURF,1.D-99)
      HFLUX1=4.*PI*HSURF
      HFLUX2=4.*PI*HFLUX(NTAU-1)
      FLUXME(J)=HFLUX1/PI
      GFLUX1=4.*HSURF*WLOS(J)**2/CLIGHT
      GFLUX2=4.*HFLUX(NTAU-1)*WLOS(J)**2/CLIGHT
      FFLUX1=-2.5*log10(MAX(1.D-99,GFLUX1))
      FFLUX2=-2.5*log10(MAX(1.D-99,GFLUX2))
      spec(j,1) = wlos(j)
      spec(j,2) = hsurf
      spec(j,3) = fluxme(j)

C
C INITIATE MATRICES, TAU LOOP.
      DO 140 K=1,NTAU
C EQUATION OF RADIATIVE TRANSPORT
      IF(K.GT.1) GO TO 142
C UPPER BOUNDARY
      FKB=XK(1)/XJ(1)
      FKC=XK(2)/XJ(2)
      DC=(X(1)+X(2)+S(1)+S(2))*(TAU(2)-TAU(1))
      SQ3=SQRT(3.)
      SOURCE=(X(1)*BPLAN(1)+S(1)*XJ(1))/(X(1)+S(1))
      YA=0.
      YB=0.
      YC=0.
      DO 141 I=1,MMU_PP
      TAU1=TAU(1)*(X(1)+S(1))/XMU(I)
      EXP1=EXP(-TAU1)
      YA=YA+H(I)*XMU(I)*(1.-EXP1)
      YC=YC+H(I)*XMU(I)*EXP1*TAU1*(XPE(1)+SPE(1))/(X(1)+S(1))
141   YB=YB+H(I)*XMU(I)*EXP1*TAU1*(XT(1)+ST(1))/(X(1)+S(1))
      XG=HFLUX(1)+YA*SOURCE
      Y=DC**2*X(1)/(8.*(X(1)+S(1)))
      XJ1(K)=0.
      FH=HFLUX(1)/XJ(1)
      FG=XG/XJ(1)
      XJ2(K)=(FKC-FKB)-(.5*DC*(FG-YA*S(1)/(X(1)+S(1)))+Y)
      XJ3(K)=FKC
      XSC=X(2)+S(2)+X(1)+S(1)
      XJT2(1)=-(HFLUX(1)*.5*DC+Y*(XJ(K)-BPLAN(K))*2.)*(XT(1)+ST(1))/XSC
     * -Y*(XJ(1)-BPLAN(1))*(S(1)*XT(1)-X(1)*ST(1))/X(1)/(X(1)+S(1))
     * +(YA*0.5*DC*X(1)/(X(1)+S(1))+Y)*DBPL(1)
     * +YB*0.5*DC*SOURCE
     * -YA*.5*DC*(XJ(1)-BPLAN(1))*(S(1)*XT(1)-X(1)*ST(1))/(X(1)+S(1))**2
      XJT3(1)=-(HFLUX(1)*.5*DC+Y*(XJ(1)-BPLAN(1))*2.)/XSC*(XT(2)+ST(2))
      XJPE2(1)=-(HFLUX(1)*.5*DC+Y*(XJ(K)-BPLAN(K))*2.)*(XPE(1)+SPE(1))/
     * XSC
     * -Y*(XJ(1)-BPLAN(1))*(S(1)*XPE(1)-X(1)*SPE(1))/X(1)/(X(1)+S(1))
     * +YC*0.5*DC*SOURCE
     * -YA*.5*DC*(XJ(1)-BPLAN(1))*(S(1)*XPE(1)-X(1)*SPE(1))/(X(1)+S(1))
     * **2
      XJPE3(1)=-(HFLUX(1)*.5*DC+Y*(XJ(1)-BPLAN(1))*2.)/XSC*(XPE(2)+SPE(2
     *  ))
      GO TO 144
142   DA=DC
      FKA=FKB
      FKB=FKC
      IF(K.EQ.NTAU) GO TO 143
C INNER PARTS
      FKC=XK(K+1)/XJ(K+1)
      DC=(X(K+1)+S(K+1)+X(K)+S(K))*(TAU(K+1)-TAU(K))
      DB=DA+DC
C NOTE THAT DA AND DC ARE 2* AND DB 4* THE NORMAL DTAU'S
      A=8./(DA*DB)
      C=8./(DC*DB)
      B=-A-C
      AA=A*XK(K-1)
      BB=B*XK(K)
      CC=C*XK(K+1)
      AAA=-((AA+BB*A/(A+C))*(1.+DA/DB)+(CC+BB*C/(A+C))*DA/DB)
      CCC=-((CC+BB*C/(A+C))*(1.+DC/DB)+(AA+BB*A/(A+C))*DC/DB)
      XSA=X(K-1)+S(K-1)+X(K)+S(K)
      XSC=X(K+1)+S(K+1)+X(K)+S(K)
      ABK=X(K)/(X(K)+S(K))
      XJT1(K)=AAA/XSA*(XT(K-1)+ST(K-1))
      XJT2(K)=(AAA/XSA+CCC/XSC)*(XT(K)+ST(K))+ABK*DBPL(K)
     & +(XT(K)*S(K)-ST(K)*X(K))/(X(K)+S(K))**2*(BPLAN(K)-XJ(K))
      XJT3(K)=CCC/XSC*(XT(K+1)+ST(K+1))
      XJPE1(K)=AAA/XSA*(XPE(K-1)+SPE(K-1))
      XJPE2(K)=(AAA/XSA+CCC/XSC)*(XPE(K)+SPE(K))
     & +(XPE(K)*S(K)-SPE(K)*X(K))/(X(K)+S(K))**2*(BPLAN(K)-XJ(K))
      XJPE3(K)=CCC/XSC*(XPE(K+1)+SPE(K+1))
      XJ1(K)=FKA*8./DA/DB
      XJ2(K)=(FKA-FKB)*8./(DA*DB)+(FKC-FKB)*8./(DC*DB)-ABK
      XJ3(K)=FKC*8./DB/DC
      GO TO 144
143   CONTINUE
C LOWER BOUNDARY
      XJ1(K)=0.
      XJ2(K)=-1.
      XJ3(K)=0.
      XJT1(K)=0.
      XJT2(K)=DBPL(K)
      XJPE1(K)=0.
      XJPE2(K)=0.
      XJPE3(K)=0.
144   CONTINUE
C     
C TEMPERATURE EQUATION
C SURFACE ANCHOR (2026-08-12, reverted to the pre-2026-08 nested form
C per marcs.f.save/April 2025 -- confirmed with the user that the
C historically-successful run used K_RADEQ~NTAU, not K_RADEQ=1, so the
C anchor only needs to be reachable when K<=K_RADEQ as it was here
C originally; the "regardless of MIHAL" version tried earlier this
C session was a different, untested design). The SURFACE ANCHOR
C RE-ASSERT block below (before MATINV) is UNCHANGED/kept -- it's a
C separate, independently-motivated numerical fix (Gauss-Jordan
C elimination of column NTAU so every other row stays consistent with
C the anchor) that applies regardless of how/where the anchor is set
C here, and fixes a real dilution bug documented in its own comment.
C MIHAL0: K=1 has no K-1 (flux-constancy needs XK(K-1)), so force
C K=1 radiative regardless of K_RADEQ -- keeps K_RADEQ=0 safe.
      IF (K.GT.MAX(K_RADEQ,1)) GO TO 145
C
C RADIATIVE EQUILIBRIUM
      Y=-WLSTEP(J)*X(K)
      IF(K.GT.2) then
             Y=Y*DB/(X(K)+S(K))
      end if
      if((irrinp>0) .and. (k.eq.ntau) ) then
            RT(K)=-(TT(K) - tbottom)
            TTT(K,K)=1.0
            TPE(K,K)=1.0
        else
            RT(K)=RT(K)-Y*(XJ(K)-BPLAN(K))
C CLOUD_DEBUG: per-wavelength trace of the radiative-equilibrium RT
C build, watch-list layers bracketing the K=61/62 cloud onset.
      IF (K.EQ.60 .OR. K.EQ.61 .OR. K.EQ.62) THEN
        IF (.NOT. trace_opened_dbg) THEN
          OPEN(UNIT=775,FILE='rt_wavelength_trace.dat',
     &      STATUS='REPLACE')
          WRITE(775,'(A)') ' IT   J    WLOS      K BR     Y'//
     &    '           TERM1        TERM2        X            S'//
     &    '          CONTRIB      RT_RUN'
          trace_opened_dbg = .TRUE.
        ENDIF
        WRITE(775,9780) IT,J,WLOS(J),K,1,Y,XJ(K),BPLAN(K),X(K),S(K),
     &    (-Y*(XJ(K)-BPLAN(K))),RT(K)
      ENDIF
C MIHAL_BOUNDARY_DEBUG (2026-11-26): generalized, K_RADEQ-relative trace
C of the Y/DA/DB/absorption-fraction terms bracketing the radiative-
C equilibrium/flux-constancy switch itself, wherever K_RADEQ is set.
      IF (K.EQ.K_RADEQ-1 .OR. K.EQ.K_RADEQ) THEN
        IF (.NOT. mihal_opened_dbg) THEN
          OPEN(UNIT=780,FILE='mihal_boundary_dump.dat',
     &      STATUS='REPLACE')
          WRITE(780,'(A)') ' IT   J    WLOS      K BR     Y'//
     &    '           DA           DB           X            S'//
     &    '          ABSFRAC      WLSTEP       CONTRIB      RT_RUN'
          mihal_opened_dbg = .TRUE.
        ENDIF
        WRITE(780,9782) IT,J,WLOS(J),K,1,Y,DA,DB,X(K),S(K),
     &    X(K)/(X(K)+S(K)),WLSTEP(J),(-Y*(XJ(K)-BPLAN(K))),RT(K)
      ENDIF
            TJ2(K)=Y
            TJ1(K)=0.
C JACREG 2026-10-02: clip the destabilizing term2 so it can never
C exceed the always-stabilizing term1, fixing a single saturated CO2 line flipping TTT(K,K) negative and causing a layer 6-9 T-zigzag.
            RGT1=-Y*DBPL(K)
            RGT2=Y*(XJ(K)-BPLAN(K))*XT(K)/X(K)
            RGT2=MAX(RGT2,-RGT1)
            TTT(K,K)=TTT(K,K)+RGT1+RGT2
            if (x(k)==0.) then
                  print*, "X is zero at k ", k
            end if
            tpe_incr = Y*(XJ(K)-BPLAN(K))*XPE(K)/X(K)
            TPE(K,K)=TPE(K,K)+tpe_incr
      end if
      GO TO 146
145   CONTINUE
C FLUX CONSTANCY
      Y=8.*WLSTEP(J)/DA
      RT(K)=RT(K)-Y*(XK(K)-XK(K-1))
C CLOUD_DEBUG: same trace, flux-constancy branch, watch-list layers
C bracketing the K=73/74 bottom-boundary spike.
      IF (K.EQ.72 .OR. K.EQ.73 .OR. K.EQ.74) THEN
        IF (.NOT. trace_opened_dbg) THEN
          OPEN(UNIT=775,FILE='rt_wavelength_trace.dat',
     &      STATUS='REPLACE')
          WRITE(775,'(A)') ' IT   J    WLOS      K BR     Y'//
     &    '           TERM1        TERM2        X            S'//
     &    '          CONTRIB      RT_RUN'
          trace_opened_dbg = .TRUE.
        ENDIF
        WRITE(775,9780) IT,J,WLOS(J),K,2,Y,XK(K),XK(K-1),X(K),S(K),
     &    (-Y*(XK(K)-XK(K-1))),RT(K)
      ENDIF
9780  FORMAT(I4,I5,F10.1,I4,I3,1P6E13.4)
      IF (K.EQ.K_RADEQ+1 .OR. K.EQ.K_RADEQ+2) THEN
        IF (.NOT. mihal_opened_dbg) THEN
          OPEN(UNIT=780,FILE='mihal_boundary_dump.dat',
     &      STATUS='REPLACE')
          WRITE(780,'(A)') ' IT   J    WLOS      K BR     Y'//
     &    '           DA           DB           X            S'//
     &    '          ABSFRAC      WLSTEP       CONTRIB      RT_RUN'
          mihal_opened_dbg = .TRUE.
        ENDIF
        WRITE(780,9782) IT,J,WLOS(J),K,2,Y,DA,DB,X(K),S(K),
     &    X(K)/(X(K)+S(K)),WLSTEP(J),(-Y*(XK(K)-XK(K-1))),RT(K)
9782    FORMAT(I4,I5,F10.1,I4,I3,1P9E13.4)
      ENDIF
      TJ1(K)=-FKA*Y
      TJ2(K)=FKB*Y
      TTT(K,K-1)=TTT(K,K-1)-Y*(XK(K)-XK(K-1))*(XT(K-1)+ST(K-1))/XSA
      TTT(K,K)=TTT(K,K)-Y*(XK(K)-XK(K-1))*(XT(K)+ST(K))/XSA
      tpe_incr = Y*(XK(K)-XK(K-1))*(XPE(K-1)+SPE(K-1))/XSA
      TPE(K,K-1)=TPE(K,K-1)-tpe_incr
      tpe_incr = Y*(XK(K)-XK(K-1))*(XPE(K)+SPE(K))/XSA
      TPE(K,K)=TPE(K,K)-tpe_incr

146   CONTINUE
C
C EQUATION OF RADIATION PRESSURE
      Y=PI4C*WLSTEP(J)
      RPR(K)=RPR(K)+Y*XK(K)
      PRJ(K)=-Y*FKB
      PPRG(K) = PPRG(K) + Y*HFLUX(K)*(X(K)+S(K))*ROSS(K)
C
C END OF TAU LOOP
140   CONTINUE
C
C ELIMINATE THIS WAVELENGTH
      IF(NEW.EQ.1) CALL ALGEBN(NTAU)
C
C TIME
      MS=MSA
C     CALL MSLEFT(MSA)
      MS=MS-MSA
C
C END OF WAVELENGTH LOOP
      HW1=HFLUX1*WLSTEP(J)
      FTOT=FTOT+HW1
      HW2=HFLUX2*WLSTEP(J)
C FRAD_DEBUG: generalize the above to every layer (HW2/HFLUX2 above
C are computed but never accumulated into anything -- same quantity,
C just for K=NTAU-1 only; this does it for all K).
      DO 1491 K=1,NTAU
1491  F_RAD(K)=F_RAD(K)+4.*PI*HFLUX(K)*WLSTEP(J)
      WAVEN=1.E4/WLOS(J)
      HSURF=MAX(1.D-99,HSURF)
      TRAD1=1.438E8/(WLOS(J)*
     #   log(1.0D+0+1.191D7*0.25D+0/HSURF*WAVEN**5))
      X01=log10(X(01))
      X25=log10(X(25))
      S01=log10(S(01))
      S25=log10(S(25))
30    FORMAT(1X,26F5.2)


      if (krome_on.eq.1) then
       if (krome_photo_on.eq.1) then
            !calculate the radiative flux in eV cm-2 s-1 Hz-1 sr-1 from XJ with units erg s-1 cm-2 Å-1 for krome
            aa_to_cm_conv=1E-8 !converts Angstrom to centimeter
            ergs_to_eV_conv=6.242E11 !converts ergs to eV
C XJ per sr already holds the beam; KROME applies the 4 pi itself.
C The direct beam is a floor: XJ is too low where the column is thin.
            tau_beam=TAU(1)*(X(1)+S(1))
            do K=1, ntau
            if (K.gt.1) tau_beam=tau_beam+.5D0*
     >        (X(K-1)+S(K-1)+X(K)+S(K))*(TAU(K)-TAU(K-1))
            xj_beam=0.0D0
            if (irrin.gt.0) then
              do i_mu=1,MMU_PP
                xj_beam=xj_beam+0.5D0*exp(-tau_beam/XMU(i_mu))
              enddo
              xj_beam=xj_beam*bstar*(rstar*0.00465047D0/semimajor)**2
     >          /(4.0D0*f_irrad)
            endif
            FLUX_RAD(K,J)=max(0.0D0,XJ(K),xj_beam)*WLOS(J)*
     >       (WLOS(j)*aa_to_cm_conv/CLIGHT)*ergs_to_eV_conv
            enddo
       end if
      end if

150   CONTINUE
      close(960)
C FRAD_DEBUG: F_conv per VIRGA paper Eq. 21 (F_conv=sigma*Teff^4-F_rad)
C -- FTOT's own normalization makes FLUX*PI the matching bolometric
C target for F_RAD(K) (see TEFFP=TEFF*(FTOT/FLUX/PI)**.25 just below);
C ABS, not clip: a negative deficit isn't nonphysical here (live,
C non-equilibrium F_rad), just avoid feeding Eq.20's cube root a
C negative number for now (2026-11-26 discussion).
      IF (.NOT. frad_opened_dbg) THEN
        OPEN(UNIT=782,FILE='frad_dump.dat',STATUS='REPLACE')
        WRITE(782,'(A)') '  IT   K     F_RAD        FLUXPI'//
     &    '       F_CONV_EQ21'
        frad_opened_dbg = .TRUE.
      ENDIF
      DO 1492 K=1,NTAU
      F_CONV_EQ21(K)=ABS(FLUX*PI-F_RAD(K))
      IF (K.GE.1) THEN
        WRITE(782,9792) IT,K,F_RAD(K),FLUX*PI,F_CONV_EQ21(K)
9792    FORMAT(I4,I4,1P3E13.4)
      ENDIF
1492  CONTINUE
      ftot_a = 0.0
      do j=1, nwtot
            ftot_a = f(j) + ftot_a
      end do
      if (newmod .eq. 2) go to 900
      
      TEFFP=TEFF*(FTOT/FLUX/PI)**.25
      print*, "Current Teff... ", teffp
      !WRITE(7,65) FTOT,TEFFP
      DO 154 K=1,NTAU
      Y=0.
      DO 155 L=1,NTAU
155   Y=Y+TTT(K,L)
      IF(PFD) WRITE(7,151) K,Y,(TTT(K,L),L=1,NTAU)
      IF(K.LE.MAX(K_RADEQ,1).AND.Y.LE.0.)TTT(K,K)=TTT(K,K)-Y
  154 CONTINUE
C CLOUD_DEBUG checkpoint A: raw radiative TTT/RT, before PE-elim.
      DO 9601 K=1,NTAU
        TTTDIAG_RAW(K)=TTT(K,K)
        IF (K.GT.1) THEN
          TTTSUB_RAW(K)=TTT(K,K-1)
        ELSE
          TTTSUB_RAW(K)=0.D0
        ENDIF
        RT_RAW(K)=RT(K)
9601  CONTINUE
151   FORMAT(' TTT='/(I3,E11.4,4(/10E11.4)))
156   CONTINUE
C
C TIME
      !CALL CLOCK
C
C PRINT PRESSURE EQUATION
      IF(PF) WRITE(7,48) FNORD,ITER,idmodl
      IF(PF) WRITE(7,62)
      IF(PF) WRITE(7,63)
      DO 161 K=1,NTAU
        KL=K
      ROSST(K)=(ROSST(K)-ROSS(K))/T(K)
      ROSSPE(K)=(ROSSPE(K)-ROSS(K))/PE(K)
C PE(K)~1e-50..1e-78 in METPE=2 cool layers amplifies FP noise into
C ~1e70 nonsense here; force the same zero-sensitivity K<=61 already has.
      IF (METPE.EQ.2 .AND. PE(K).LT.1.0D-20) ROSSPE(K) = 0.D0
C
C TAU SCALES
      IF(K.GT.1) GO TO 162
      CALL KAP5(TT(1),PPE(1),ABSK,1)
      TAU5(1)=TAU(1)*ABSK/ROSS(1)
      TAUP=TAU(1)/CROSS(1)
      YC=ABSK/ROSS(K)
      YD=1./CROSS(K)
      GO TO 163
162   CONTINUE
      CALL KAP5(TT(K),PPE(K),ABSK,k)
      YA=ABSK/ROSS(K)
      YB=1./CROSS(K)
      TAU5(K)=TAU5(K-1)+.5*(YA+YC)*(TAU(K)-TAU(K-1))
      TAUP=TAUP+.5*(YB+YD)*(TAU(K)-TAU(K-1))
      YC=YA
      YD=YB
163   CONTINUE
      ROSPE=ROSSPE(K)*PPE(K)/ROSS(K)
      ROST=ROSST(K)*TT(K)/ROSS(K)
      IF(PF) WRITE(7,51) K,TAU(K),PTAU(K),ROSS(K),ROSPE,ROST
     * ,YC,YD,TAU5(K),TAUP,PT(K),K
161   CONTINUE
C TAU5/BAND DIAGNOSTIC DUMP (2026-11-24): every iteration, overwrite,
C so the file reflects the FINAL/converged state for the logtau-at-
C 1bar check (classic tau5000 vs the band-restricted ROSS_BAND vs the
C full Rosseland ROSS).
      OPEN(UNIT=772,FILE='tau5_band_dump.dat',STATUS='REPLACE')
      WRITE(772,*) 'GRAV=',GRAV,' IT=',IT
      WRITE(772,'(A)') '  K TAU PP TT ROSS ROSS_NC ROSS_BAND TAU5'
      DO 775 KDMP2=1,NTAU
        WRITE(772,776) KDMP2,TAU(KDMP2),PP(KDMP2),TT(KDMP2),
     &    ROSS(KDMP2),ROSS_NC(KDMP2),ROSS_BAND(KDMP2),TAU5(KDMP2)
776     FORMAT(I4,7E16.7)
775   CONTINUE
      CLOSE(772)
900   CONTINUE
      RETURN
C
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C+DEF,D=MATRIX
C
C IN THIS SECTION WE COMPUTE MATRIX ELEMENTS FOR THE REST OF THE PROBLEM
C
C
      ENTRY MATRIX
C TIME
C     CALL MSLEFT(MSA)
C
C ZEROSET
      IF(PF) WRITE(7,48) FNORD,ITER,idmodl
      IF(PF) WRITE(7,57)
      IF(PF) WRITE(7,55)
      GRAD=0.
      DO 201 I=1,NTAU
      DO 201 J=1,NTAU
      VT(I,J)=0.
      VPE(I,J)=0.
      FCT(I,J)=0.
      FCPE(I,J)=0.
      DT(I,J)=0.
      DPE(I,J)=0.
      PET(I,J)=0.
      PEPE(I,J)=0.
201   CONTINUE
C
C VFIX OPTION
      IF(VFIX.EQ.0.) GOTO 230
      DO 231 KK=1,NTAU
      K=(1+NTAU)-KK
      IF(K.LE.NOCONV) GOTO 230
231   convec_velocity(K)=VFIX*1.E5
230   CONTINUE
C
      moist_buoyancy(1:ndp) = 1.d0
      moist_q_over_qcrit(1:ndp) = 0.d0
      if (latent.eq.1) then
        call init_thermo()
        call MOIST_W_SET(NTAU, TT, PP)
      endif
C LATENT: latent heat rides in convec_flux via moist c_p/ADIA
C (MOIST_CP); FFL
C here is the prescribed VIRGA/noneq rate, diagnostic only (not in RT).
      FFL = 0.d0
      if (latent.eq.1) then
        do k=1,ntau
          do i_cond=1,nr_cond
            do j_phase=1,cond_n_phases(i_cond)
              if (TT(k).ge.cond_T_lo_phase(i_cond,j_phase) .and.
     >            TT(k).le.cond_T_hi_phase(i_cond,j_phase)) then
                L_cond = cond_lat(i_cond, TT(k))
                FFL(k) = FFL(k)
     >            + virga_frac_cond(k) * L_cond * sedflux_in(k,i_cond)
                exit
              endif
            enddo
          enddo
        enddo
        if (it.eq.1) then
          open(unit=255, file='ffl_diag.dat', status='replace')
        else
          open(unit=255, file='ffl_diag.dat', status='old',
     >      position='append')
        endif
        write(255,*) 'iteration ', it
        write(255,*) 'layer  TT[K]  FFC[F/pi]  FFL_prescr[erg/cm2/s]',
     >    '  virga_frac_cond  FFC_latent[F/pi]  w_sat',
     >    '  q/q_crit  buoyancy'
        do k=1,ntau
          write(255,*) k, TT(k), convec_flux(k), FFL(k),
     &      virga_frac_cond(k),
     >      convec_flux(k)*moist_lfrac(k), moist_w(k),
     &        moist_q_over_qcrit(k),
     >      moist_buoyancy(k)
        enddo
        close(255)
      endif

C TAU LOOP
      DO 200 K=1,NTAU
        KL=K
C
C TERMODYNAMICAL QUANTITIES WITH PARTIAL DERIVATIVES
      K1=MAX0(1,K-1)
      TMEAN=.5*(TT(K)+TT(K1))
      PEMEAN=.5*(PPE(K)+PPE(K1))
      PRMEAN=.5*(PPR(K)+PPR(K1))
      ROSSMN=.5*(ROSS(K)+ROSS(K1))
      IF(K.GT.NOCONV) GO TO 213
C NO CONVECTION
      CALL TERMON(K,TT(K),PPE(K),PPR(K),PG,PGT,PGPE,RO,ROT,
     &                  ROPE,CP,ADIA,Q)
      RO1=RO
      PG1=PG
      PG1T=0.
      PG1PE=0.
      CPT=0.
      CPPE=0.
      ADIAT=0.
      ADIAPE=0.
      QT=0.
      QPE=0.
      GO TO 212
C CONVECTION
213   CONTINUE
      DERET=.01
      DEREP=.15
      TDELT=TMEAN*DERET
      PEDELT=PEMEAN*DEREP
      T1=TMEAN+TDELT
      PE1=PEMEAN+PEDELT
      CALL TERMON(K,T1,PEMEAN,PRMEAN,Y,YA,YB,YC,YD,YE,CP1,
     &        ADIA1,Q1)
      CALL TERMON(K,TMEAN,PE1,PRMEAN,Y,YA,YB,YC,YD,YE,CP2,
     &        ADIA2,Q2)
      CALL TERMON(K,TMEAN,PEMEAN,PRMEAN,PG1,PG1T,PG1PE,RO,
     &        ROT,ROPE,CP,ADIA,Q)
      CALL TERMON(K,TT(K),PPE(K),PPR(K),PG,PGT,PGPE,RO1,Y,
     &        YA,YB,YC,YD)
      CPPE=(CP2-CP)/PEDELT
      ADIAPE=(ADIA2-ADIA)/PEDELT
      QPE=(Q2-Q)/PEDELT
      CPT=(CP1-CP)/TDELT
      ADIAT=(ADIA1-ADIA)/TDELT
      QT=(Q1-Q)/TDELT
212   CONTINUE
      RHO(K)=RO1
C
C DEPTH SCALE
      IF(K.EQ.1) geom_height(K)=0.
      IF(K.GT.1) geom_height(K)=geom_height(K-1)-.5*DTAULN(K)*
     & (TAU(K)/ROSS(K)/RHO(K)+TAU(K-1)/ROSS(K-1)/RHO(K-1))
      IF(TAULN(K).LT.0.0) KK0=K
C
C RADIATION PRESSURE
      RPR(K)=RPR(K)-PPR(K)
CC    PRJ IS NOW FREE
CC    PRT IS ALREADY INITIATED
CC    PRPR IS UNITY
C
C TOTAL PRESSURE
      IF(K.GT.1) GO TO 202
      Y=GRAV*TAU(1)/(ROSS(1)*DLNP)
      PPTT(1)=Y*ROSST(1)/ROSS(1)
      PPPE(1)=Y*ROSSPE(1)/ROSS(1)
      GO TO 203
202   Y=GRAV*DTAULN(K)*.5
      YY=Y*TAU(K)/ROSS(K)**2
      Y=Y*TAU(K-1)/ROSS(K-1)**2
      PPPE(K)=YY*ROSSPE(K)
      PPTT(K)=YY*ROSST(K)
      PPPE(K+NTAU-1)=Y*ROSSPE(K-1)
      PPTT(K+NTAU-1)=Y*ROSST(K-1)
203   CONTINUE
C
C CONVECTION EFFICIENCY GAMMA
      HSCALE=(PG1+PRMEAN)/GRAV/RO
      OMEGA=PALFA*HSCALE*RO*ROSSMN
      IF(PALFA.EQ.0.) OMEGA=HSCALE*RO*ROSSMN
      Y=PY*OMEGA**2
      YY=(Y-1.)/(Y+1.)
      THETA=OMEGA/(1.+Y)
      GAMMA=-CP*RO/(8.*STEFAN*TMEAN**3*THETA)
CC    GGG IS UNITY
      GV(K)=GAMMA
C CONV_RELAX: move convec_velocity, convec_grad_excess, convec_flux
C part of the way to the local MLT state
C of the current T profile, so convection does not lag the global step.
      IF (K.GT.NOCONV .AND. K.GT.2 .AND. VFIX.EQ.0.) THEN
        grad_mlt=log(TT(K)/TT(K-1))/log(PP(K)/PP(K-1))
        vv_mlt=0.D0
        IF (grad_mlt.GT.ADIA .AND. PALFA.GT.0.
     &    .AND. moist_buoyancy(K).GT.0.)
     &    vv_mlt=VVMLT(grad_mlt-ADIA,GRAV*HSCALE*Q*moist_buoyancy(K)
     &    *PALFA**2/PNY,GAMMA**2)
        gg_mlt=-GAMMA*vv_mlt
        dd_mlt=gg_mlt/(1.D0+gg_mlt)*(grad_mlt-ADIA)
        ffc_mlt=CP*RO*PALFA*TMEAN*vv_mlt*dd_mlt/(2.D0*PI)
        convec_velocity(K)=convec_velocity(K)+conv_relax
     &    *(vv_mlt-convec_velocity(K))
        convec_grad_excess(K)=convec_grad_excess(K)+conv_relax
     &    *(dd_mlt-convec_grad_excess(K))
        convec_flux(K)=convec_flux(K)+conv_relax
     &    *(ffc_mlt-convec_flux(K))
      ENDIF
      IF(PBETA.GT.0.) convec_velocity(K)=MIN(convec_velocity(K),
     &  SQRT(0.5*PP(K)/PBETA/RO))
      convec_efficiency(K)=-GAMMA*convec_velocity(K)
      ROSPEM=.5*(ROSSPE(K)+ROSSPE(K1))
      ROSSTM=.5*(ROSST(K)+ROSST(K1))
      GPE(K)=-convec_efficiency(K)*(CPPE/CP+ROPE/RO+YY
     &  *(ROSPEM/ROSSMN+PG1PE/PG1))
      GT(K)=-convec_efficiency(K)*(CPT/CP+ROT/RO-3./TMEAN+YY
     &  *(ROSSTM/ROSSMN+PG1T/PG1))
CC    RG IS ZERO
C
C GRADIENT DIFFERENCE
      IF(K.LE.NOCONV) GO TO 206
      DELP=PP(K)-PP(K-1)
      DELT=TT(K)-TT(K-1)
      PM=PP(K)+PP(K-1)
      TM=TT(K)+TT(K-1)
      Y=1.+convec_efficiency(K)
      YY=-convec_efficiency(K)/Y
      GRAD=log(TT(K)/TT(K-1))/log(PP(K)/PP(K-1))
C RE-CHECK CONVECTIVE STABILITY EVERY ITERATION: THE NEWV BOOTSTRAP
C BELOW ONLY RE-EVALUATES WHETHER A LAYER SHOULD START CONVECTING
C WHEN convec_velocity(K) IS ALREADY EXACTLY ZERO -- ONCE A LAYER HAS
C EVER
C TRIGGERED (convec_velocity(K).NE.0.), THERE WAS PREVIOUSLY NO
C CORRESPONDING
C CHECK TO TURN IT BACK OFF IF GRAD SUBSEQUENTLY DROPS BELOW ADIA
C AGAIN, SO IT KEPT EVOLVING convec_velocity/convec_grad_excess THROUGH
C THE CONTINUOUS BRANCH
C INDEFINITELY (CONFIRMED: convec_velocity GREW FROM 102 TO 1462 AT ONE
C LAYER
C EVEN AS GRAD DROPPED WELL BELOW ADIA). RESETTING
C convec_velocity/convec_grad_excess HERE MAKES
C THE SWITCH SYMMETRIC (ON AND OFF) SO THE BOOTSTRAP CAN CLEANLY
C RE-TRIGGER NEXT TIME THE LAYER GOES SUPERADIABATIC AGAIN. THE 1.00
C MULTIPLIER ON ADIA IS A HYSTERESIS MARGIN AND CAN BE TUNED (E.G.
C 0.98) IF THIS PROVES TOO CHATTERY.
      IF(.FALSE.) THEN
        convec_velocity(K)=0.
        convec_grad_excess(K)=0.
      ENDIF
      NEWV=convec_grad_excess(K).GT.0..AND.convec_velocity(K).EQ.0.
     &  .AND.PALFA.GT.0..AND.K.GT.2
     &  .AND.moist_buoyancy(K).GT.0.
      IF(.NOT.NEWV) GO TO 263
      convec_velocity(K)=SQRT(GRAV*HSCALE*Q*moist_buoyancy(K)*PALFA**2
     &  *convec_grad_excess(K)/PNY)
      IF(PF) WRITE(7,64) K,convec_velocity(K)
      GO TO 203
263   CONTINUE
      NEWV=GRAD.GE.ADIA.AND.convec_velocity(K).EQ.0..AND.PALFA.GT.0.
     &  .AND.K.GT.2
     &  .AND.moist_buoyancy(K).GT.0.
      IF(.NOT.NEWV) GO TO 204
      convec_velocity(K)=VVMLT(GRAD-ADIA,GRAV*HSCALE*Q*moist_buoyancy(K)
     &  *PALFA**2/PNY,GAMMA**2)
      IF(PF) WRITE(7,64) K,convec_velocity(K)
      GO TO 203
204   CONTINUE
      YYY=GRAD-ADIA
C DDD IS UNITY
C ******* NEXT STATEMENT FIXES T80G4M0 BUT NOT TESTED FOR ALL MODELS
      IF(convec_grad_excess(K).LE.0.
     &  .AND.convec_velocity(K).GT.0.) convec_grad_excess(K)=-YY*YYY
      RD(K)=-YY*YYY-convec_grad_excess(K)
      DG(K)=-YYY/Y**2
      DT(K,K)=YY*(GRAD*(1./DELT-1./TM)-.5*ADIAT)
      DT(K,K-1)=YY*(GRAD*(-1./DELT-1./TM)-.5*ADIAT)
      DP(K)=YY*GRAD*(1./PM-1./DELP)
      DP(K+NTAU-1)=YY*GRAD*(1./PM+1./DELP)
      DPE(K,K)=-.5*YY*ADIAPE
      DPE(K,K-1)=-.5*YY*ADIAPE
      GO TO 205
206   convec_grad_excess(K)=0.
      RD(K)=0.
      DG(K)=0.
      DP(K)=0.
      DP(K+NTAU-1)=0.
C NOCONV_FULLOFF_FIX (2026-11-30, scope-corrected 2026-12-01): this
C branch zeroed the D-equation outputs but never
C convec_velocity/convec_flux/convec_efficiency themselves
C -- those only reset via the hysteresis check below (K>NOCONV branch,
C never reached here). Harmless to leave stale when NOCONV is a normal
C value (layers 1..NOCONV sit above the convective zone and
C convec_velocity/convec_flux/convec_efficiency
C are already ~0 there), but when NOCONV>=NTAU -- the whole atmosphere
C -- those stale inherited values from a convection-active restart
C archive never get reset at all. Gate strictly to that regime: an
C earlier unconditional version of this fix changed normal-NOCONV
C decks' behavior too (e.g. NOCONV=16 cloud-free restarts stopped
C reconverging) because it zeroed layers that depend on their
C inherited convec_velocity/convec_flux/convec_efficiency even when not
C truly convection-free.
      IF (NOCONV.GE.NTAU) THEN
       convec_velocity(K)=0.D0
       convec_flux(K)=0.D0
       convec_efficiency(K)=0.D0
      ENDIF
205   CONTINUE
C
C VFIX OPTION
      IF(VFIX.EQ.0.) GOTO 280
      Y=0.
      IF(K.GT.NOCONV) Y=-convec_velocity(K)
      GOTO 207
280   CONTINUE
C
C CONVECTIVE VELOCITY
CC    VVV IS UNITY
      Y=0.
      IF(convec_grad_excess(K).LE.0.) GOTO 207
      Y=-SQRT(GRAV*HSCALE*Q*moist_buoyancy(K)*PALFA**2
     &  *convec_grad_excess(K)/PNY)
      VD(K)=Y*.5/convec_grad_excess(K)
      IF(-Y.GT.2.*convec_velocity(K)) VD(K)=VD(K)*2.
      VT(K,K)=.25*Y*(QT/Q+PGT/PG-ROT/RO)
      VT(K,K-1)=VT(K,K)
      VPE(K,K)=.25*Y*(QPE/Q+PGPE/PG-ROPE/RO)
      VPE(K,K-1)=VPE(K,K)
      GO TO 208
207   VD(K)=0.
208   CONTINUE
      RV(K)=-Y-convec_velocity(K)
C
C TURBULENT PRESSURE.
CC    PTPT IS UNITY
      Y=-PBETA*convec_velocity(K)**2
      PPT(K)=-RO*Y
      PTT(K)=Y*ROT
      PTPE(K)=Y*ROPE
      PTV(K)=-PBETA*2.*convec_velocity(K)*RO
C
C CONVECTIVE FLUX
      Y=-CP*RO*PALFA*TMEAN/2./PI
CC    FCFC IS UNITY
      YY=Y*convec_velocity(K)*convec_grad_excess(K)
      RFC(K)=-YY-convec_flux(K)
C MLT_DUMP: state and residuals of the convection equations.
      IF (K.GE.1) THEN
        OPEN(UNIT=783,FILE='mlt_dump.dat',POSITION='APPEND')
        WRITE(783,9793) 'M',IT,K,GRAD,ADIA,convec_efficiency(K),
     &    convec_grad_excess(K),convec_velocity(K),convec_flux(K),
     &    -YY,RD(K),RV(K),RFC(K),TT(K)
        CLOSE(783)
9793    FORMAT(A1,I5,I4,1P11E14.5)
      ENDIF
      FCD(K)=Y*convec_velocity(K)
      FCV(K)=Y*convec_grad_excess(K)
      IF(K.LE.NOCONV) GO TO 217
      FCT(K,K)=.5*YY*(CPT/CP+ROT/RO+1./TMEAN)
      FCT(K,K-1)=FCT(K,K)
      FCPE(K,K)=.5*YY*(CPPE/CP+ROPE/RO)
      FCPE(K,K-1)=FCPE(K,K)
217   CONTINUE
C
C ELECTRON PRESSURE
209   RPE(K)=PP(K)-PG-PPR(K)
      PET(K,K)=PGT
      PEPE(K,K)=PGPE
CC    PEPR=PEPT=1.  PEP=-1.
210   CONTINUE
C
C TEMPERATURE
CC    TTT IS ALREADY INITIATED
C FFCFFL_DEBUG: capture RT(K) before this block, at watch layers only.
      ffcffl_rt_before = RT(K)
      IF(K.GT.MAX(K_RADEQ,1)) GO TO 261
C STRMGREN CONDITION
      RT(K)=RT(K)+(convec_flux(K+1)-convec_flux(K))
      GO TO 262
261   CONTINUE
C FLUXCONSTANCY
      RT(K)=RT(K)+FLUX-convec_flux(K)
262   CONTINUE
      IF (K.GE.K_RADEQ-2 .AND. K.LE.K_RADEQ+2) THEN
        IF (.NOT. ffcffl_opened_dbg) THEN
          OPEN(UNIT=781,FILE='ffcffl_dump.dat',STATUS='REPLACE')
          WRITE(781,'(A)') '  IT   K BR   FFC(K)    FFC(K+1)'//
     &      '     FLUX        FFL(K)     FFL(K+1)'//
     &      '    RT_BEFORE    RT_AFTER     CONTRIB'
          ffcffl_opened_dbg = .TRUE.
        ENDIF
        ffcffl_ffl_k = 0.D0
        ffcffl_ffl_k1 = 0.D0
        IF (latent.eq.1) THEN
          ffcffl_ffl_k = FFL(K)
          IF (K.LT.NTAU) ffcffl_ffl_k1 = FFL(K+1)
        ENDIF
        ffcffl_ffc_k1 = 0.D0
        IF (K.LT.NTAU) ffcffl_ffc_k1 = convec_flux(K+1)
        WRITE(781,9791) IT,K,
     &    MERGE(1,2,K.LE.MAX(K_RADEQ,1)),convec_flux(K),ffcffl_ffc_k1,
     &    FLUX,ffcffl_ffl_k,ffcffl_ffl_k1,
     &    ffcffl_rt_before,RT(K),(RT(K)-ffcffl_rt_before)
9791    FORMAT(I4,I4,I3,1P7E13.4)
      ENDIF

C END OF TAU LOOP
      PGT=PGT*TT(K)/PG
      PGPE=PGPE*PPE(K)/PG
      IF(PF) WRITE(7,51) K,TAU(K),HSCALE,ADIA,GRAD,CP,Q,PG,RO,PGPE
     * ,PGT,K
200   CONTINUE
C moist_cp_diag.dat: last MOIST_CP inputs per layer (cgs; mu in g)
      if (latent.eq.1) then
        if (it.eq.1) then
          open(unit=260, file='moist_cp_diag.dat', status='replace')
        else
          open(unit=260, file='moist_cp_diag.dat', status='old',
     >      position='append')
        endif
        write(260,*) 'iteration ', it
        write(260,'(a)') ' k  T  PG  mu  cp_dry  cp_moist  xnum  w  L'
        do k=1,ntau
          write(260,'(i4,1p,8e13.5)') k, moist_debug_array(k,1:8)
        enddo
        close(260)
        moist_debug_array = 0.d0
      endif
C
C SUBTRACT CENTERED TURBULENT PRESSURE
      DO 216 K=2,NTAU
      K1=MIN0(K+1,NTAU)
216   RPE(K)=RPE(K)-.5*(PPT(K)+PPT(K1))
C
C SUBTRACT geom_height(TAU=1) FROM geom_height
      KK0 = MAX(1,KK0)
      ZZ0=geom_height(KK0)
      DO 283 K=1,NTAU
283   geom_height(K)=geom_height(K)-ZZ0
C
C TIME
      !CALL CLOCK
C
C PRINT
      IF(PFE.OR.PFD) WRITE(7,48) FNORD,ITER,idmodl
      IF(PFE.OR.PFD) WRITE(7,54)
      IF(PFE.OR.PFD) WRITE(7,52)
      IF(PFE.OR.PFD)WRITE(7,51)(I,TAU(I),RPR(I),PPT(I),RP(I),
     &  convec_efficiency(I),RD(I)
     * ,RV(I),RFC(I),RPE(I),RT(I),I,I=1,NTAU)
C
C SAVE convec_grad_excess-MATRICES
      DO 270 K=1,NTAU
      DPS(K)=DP(K)
      DPES(K)=DPE(K,K)
      DTS(K)=DT(K,K)
      D(K)=RD(K)
      IF(K.EQ.1) GO TO 270
      DPS(K+NTAU-1)=DP(K+NTAU-1)
      DPES(K+NTAU-1)=DPE(K,K-1)
      DTS(K+NTAU-1)=DT(K,K-1)
270   CONTINUE
C
C+DEF,D=ELIMIN
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C
C GAUSS ELIMINATION TO UPPER TRIANGULAR FORM.
C
C TIME
      !CALL CLOCK
C
C RADIATION PRESSURE
      RP(1)=RP(1)+RPR(1)
      DO 320 I=2,NTAU
      RPE(I)=RPE(I)-RPR(I)
      DO 301 J=1,NTAU
      PET(I,J)=PET(I,J)-PRT(I,J)
301   CONTINUE
C
C TURBULENT PRESSURE
      PET(I,I)=PET(I,I)-PTT(I)
      PEPE(I,I)=PEPE(I,I)-PTPE(I)
310   CONTINUE
C
C CONVECTIVE EFFICIENCY
      DT(I,I)=DT(I,I)-.5*DG(I)*GT(I)
      DT(I,I-1)=DT(I,I-1)-.5*DG(I)*GT(I)
      DPE(I,I)=DPE(I,I)-.5*DG(I)*GPE(I)
      DPE(I,I-1)=DPE(I,I-1)-.5*DG(I)*GPE(I)
      DV(I)=-DG(I)*GV(I)
C
C TOTAL PRESSURE
      DPI=-DP(I+NTAU-1)
      DPE(I,I-1)=DPE(I,I-1)-DPI*PPPE(I+NTAU-1)
      DT(I,I-1)=DT(I,I-1)-DPI*PPTT(I+NTAU-1)
      DPE(I,I)=DPE(I,I)-DPI*PPPE(I)
      DT(I,I)=DT(I,I)-DPI*PPTT(I)
      RD(I)=RD(I)-DPI*RP(I)
      DP(I)=DP(I)-DPI
320   CONTINUE
C
      RPI=0.
      DV(1)=0.
      DO 321 I=1,NTAU
C WE HAVE THE MATRICES       PPP       PPPE  PPTT
C AND                        PEPP      PEPE  PET
C WE WANT TO SUBTRACT FROM PEPE AND PET THE PRODUCTS OF PEPP*PPP-INVERS
C PPPE AND PET RESPECTIVELY. PPP IS BIDIAGONAL WITH UNITY ON THE DIAGONA
C MINUS UNITY ON THE SUBDIAGONAL. ITS INVERS IS A MATRIX WITH UNITY EVER
C UNDER AND ON THE DIAGONAL. PEPP IS MINUS UNITY. THUS THE PRODUCT OF PE
C INVERS WITH PPPE IS MATRIX OF THE FOLLOWING TYPE. IN EVERY COLUMN EACH
C ELEMENT IS THE SUM OF ALL ELEMENTS ABOVE THAT POINT (AND INCLUDING) IN
C PPPE MATRIX. SIMILARILY FOR THE PPTT-MATRIX.
      RPI=RPI+RP(I)
      RPE(I)=RPE(I)+RPI
      RD(I)=RD(I)-DP(I)*RPI
      Y=PPPE(I)
      YY=PPTT(I)
      YY=YY+PRT(1,I)
      JMIN=MAX0(I,1)
      DO 321 J=JMIN,NTAU
      IF(J.NE.I+1) GO TO 322
      Y=Y+PPPE(I+NTAU)
      YY=YY+PPTT(I+NTAU)
322   CONTINUE
      PEPE(J,I)=PEPE(J,I)+Y
      PET(J,I)=PET(J,I)+YY
      DPE(J,I)=DPE(J,I)-DP(J)*Y
      DT(J,I)=DT(J,I)-DP(J)*YY
321   CONTINUE
C
C GRADIENT DIFFERENCE
      DO 350 I=2,NTAU
      DVI=DV(I)
      VDI=VD(I)
      FCDI=FCD(I)
      RFC(I)=RFC(I)-FCDI*RD(I)
      RV(I)=RV(I)-VDI*RD(I)
      VVVI=MAX(0.5d+0,1.0D+0-VDI*DVI)
      FCV(I)=FCV(I)-FCDI*DVI
      DO 340 J=1,NTAU
      VT(I,J)=VT(I,J)-VDI*DT(I,J)
      VPE(I,J)=VPE(I,J)-VDI*DPE(I,J)
      FCT(I,J)=FCT(I,J)-FCDI*DT(I,J)
      FCPE(I,J)=FCPE(I,J)-FCDI*DPE(I,J)
340   CONTINUE
C
C TURBULENT VELOCITY
      PEVI=-PTV(I)
      RV(I)=RV(I)/VVVI
      FCVI=FCV(I)
      RFC(I)=RFC(I)-FCVI*RV(I)
      RPE(I)=RPE(I)-PEVI*RV(I)
      DO 350 J=1,NTAU
      VT(I,J)=VT(I,J)/VVVI
      VPE(I,J)=VPE(I,J)/VVVI
      FCT(I,J)=FCT(I,J)-FCVI*VT(I,J)
      FCPE(I,J)=FCPE(I,J)-FCVI*VPE(I,J)
      PET(I,J)=PET(I,J)-PEVI*VT(I,J)
      PEPE(I,J)=PEPE(I,J)-PEVI*VPE(I,J)
350   CONTINUE
C
C TIME
      !CALL CLOCK
C
C CONVECTIVE FLUX
      DO 360 I=1,NTAU
      RT(I)=RT(I)-RFC(I)
      DO 361 J=1,NTAU
      TTT(I,J)=TTT(I,J)-FCT(I,J)
      TPE(I,J)=TPE(I,J)-FCPE(I,J)
361   CONTINUE
      IF(I.GT.MAX(K_RADEQ,1)) GO TO 360
      RT(I)=RT(I)+RFC(I+1)
      DO 362 J=1,NTAU
      TTT(I,J)=TTT(I,J)+FCT(I+1,J)
      TPE(I,J)=TPE(I,J)+FCPE(I+1,J)
362   CONTINUE
360   CONTINUE
C
C ELECTRON PRESSURE
C CLOUD_DEBUG: PEPE diagonal before inversion -- checkpoint for the
C IT=1/2 RT_FIN blow-up (suspected near-singular PEPE, not a cloud/TTT
C effect since it also shows up away from the cloud deck).
      IF (.NOT. pepe_opened_dbg) THEN
        OPEN(UNIT=776,FILE='pepe_diag_dump.dat',STATUS='REPLACE')
        WRITE(776,'(A)') '  IT    K      PEPE_DIAG'
        pepe_opened_dbg = .TRUE.
      ENDIF
      DO 9606 K=1,NTAU
        WRITE(776,9781) IT,K,PEPE(K,K)
9606  CONTINUE
9781  FORMAT(I4,I5,1PE16.6)
      CALL MATINV(PEPE,NTAU)
      CALL MULT(PET,PEPE,PET,SCRATC,NTAU,NTAU)
      CALL MULT(RPE,PEPE,RPE,SCRATC,NTAU,1)
      DO 374 I=1,NTAU
      DO 374 J=1,NTAU
      SUMA=0.
      DO 375 L=1,NTAU
      SUMA=SUMA+TPE(I,L)*PET(L,J)
375   CONTINUE
      
      TTT(I,J)=TTT(I,J)-SUMA
      RT(I)=RT(I)-TPE(I,J)*RPE(J)
374   CONTINUE
C
C TIME
      !CALL CLOCK
C
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C
C BACKSUBSTITUTION IN GAUSS ELIMINATION SCHEME.
C
C SURFACE ANCHOR RE-ASSERT: the CONVECTIVE FLUX and ELECTRON PRESSURE
C coupling blocks above run unconditionally over ALL rows I=1,NTAU and
C subtract FCT/FCPE/TPE-PET terms into TTT(NTAU,*) and RT(NTAU),
C silently overwriting the clean RT(NTAU)=-(TT(NTAU)-tbottom),
C TTT(NTAU,NTAU)=1.0 constraint set earlier in the TEMPERATURE EQUATION
C section (inside the wavelength loop). That let the anchor's wanted
C correction be diluted to ~0 before it ever reached MATINV, so the
C solver never actually pulled T(NTAU) toward tbottom and falsely
C declared convergence with the bottom layer floating far from the
C intended surface temperature.
C
C Re-zeroing just the row is not enough: those same coupling blocks
C also left every OTHER row I with a nonzero TTT(I,NTAU), i.e. every
C row's equation still assumes it can freely trade correction with
C layer NTAU. Reasserting row NTAU alone made that column stale
C (computed against the contaminated, now-discarded row NTAU),
C producing a wildly inconsistent inversion elsewhere (observed:
C -14651 K "wanted" correction on iteration 1 with this fix half
C -applied). Pivot on the anchor row properly: fold each row's stale
C TTT(I,NTAU) coupling into its own RT (Gauss-Jordan elimination of
C column NTAU using row NTAU as pivot) before zeroing that column, so
C every other row's equation is self-consistent with the reasserted
C anchor rather than referencing a value that no longer exists.
      if (irrinp>0) then
            banchor=-(TT(NTAU) - tbottom)
            DO 9505 I=1,NTAU
            IF (I.EQ.NTAU) GO TO 9505
            RT(I)=RT(I)-TTT(I,NTAU)*banchor
            TTT(I,NTAU)=0.0
9505        CONTINUE
            DO 9506 J=1,NTAU
9506        TTT(NTAU,J)=0.0
            TTT(NTAU,NTAU)=1.0
            RT(NTAU)=banchor
      end if
C CLOUD_DEBUG checkpoint C: final TTT/RT, after PE-elim/boundary,
C right before MATINV destroys TTT in place.
      DO 9602 K=1,NTAU
        TTTDIAG_FIN(K)=TTT(K,K)
        IF (K.GT.1) THEN
          TTTSUB_FIN(K)=TTT(K,K-1)
        ELSE
          TTTSUB_FIN(K)=0.D0
        ENDIF
        RT_FIN(K)=RT(K)
9602  CONTINUE
C
C INITIATE
      CALL MATINV(TTT,NTAU)
C
      DO 400 I=1,NTAU
      PE(I)=RPE(I)
      FC(I)=RFC(I)
      V(I)=RV(I)
      PT(I)=0.
      PR(I)=RPR(I)
      P(I)=RP(I)
C
C
C SOLVE FOR TEMPERATURE CORRECTION
      T(I)=0.
      TTTS(I)=0.
      RTS(I)=0.
      DO 399 J=1,NTAU
      T(I)=T(I)+TTT(I,J)*RT(J)
399   CONTINUE
400   CONTINUE
C CLOUD_DEBUG checkpoint D: raw wanted T-correction, before the
C reject-guard below can zero it out.
      DO 9603 K=1,NTAU
        T_SNAP(K)=T(K)
9603  CONTINUE
C SAFETY GUARD: reject the whole Newton correction if the linear solve
C produced a non-finite or absurd result (e.g. ALGEBN/MATINV
C catastrophic cancellation) -- stall this iteration rather than
C propagate garbage into TT(k)/PPE(k)/convec_flux(k)/convec_velocity(k)/PPR(k)/PP(k). All
C five corrections share the same failed solve, so if any one of them
C is bad the whole set is suspect and gets zeroed together.
C v2: relative test (GDMAX x the layer's own state) instead of fixed
C absolute limits, so planets and stars are treated alike.
      gd_bk = 0
      gd_bv = 0
      gd_r(:) = 0.d0
      gd_k(:) = 0
      do nchk=1,ntau
        gd_c(1)=T(nchk)
C T gets damped by the KORT=4/5/6 ratchet before it's actually
C applied, so judge these checks (ratio below, non-positive-T check
C further down) against the value that will really reach TT(k) --
C same clamp bound the ratchet computes -- not the raw pre-damping
C solve. A huge raw T(nchk) that would be clamped down to a safe step
C shouldn't zero out the whole correction set.
        if (gd_c(1).eq.gd_c(1)) then
          if ((KORT.EQ.4.AND.IT.GE.4) .OR. KORT.EQ.5
     &        .OR. KORT.EQ.8) then
            t_damp_bound = TDIFF
            if (step_max_set) t_damp_bound = step_max
            gd_c(1) = SIGN(MIN(ABS(gd_c(1)),t_damp_bound),gd_c(1))
          else if (KORT.EQ.6) then
            if (step_max_set) then
              t_damp_bound = MIN(step_max,2.D0*t_corr_max_prev,
     &          t_corr_max_lowest)
            else
              t_damp_bound = MIN(TDIFF,1.D3)
            endif
            gd_c(1) = SIGN(MIN(ABS(gd_c(1)),t_damp_bound),gd_c(1))
          endif
        endif
        gd_s(1)=TT(nchk)
C Pe can be ~1e-78 at the top, so scale it by Pg (Pe <= Pg always)
        gd_c(2)=PE(nchk)
        gd_s(2)=PP(nchk)
        gd_c(3)=FC(nchk)
        gd_s(3)=max(abs(convec_flux(nchk)),1.d-4*FLUX)
        gd_c(4)=V(nchk)
        gd_s(4)=max(abs(convec_velocity(nchk)),1.d2)
        gd_c(5)=PR(nchk)
        gd_s(5)=PPR(nchk)
        gd_c(6)=P(nchk)
        gd_s(6)=PP(nchk)
        do iv=1,6
          gd_bad = .false.
          if (gd_c(iv).ne.gd_c(iv) .or. abs(gd_c(iv)).gt.1.d300) then
            gd_bad = .true.
          else
            gd_x = abs(gd_c(iv))/max(abs(gd_s(iv)),1.d-300)
            if (gd_x.gt.gd_r(iv)) then
              gd_r(iv) = gd_x
              gd_k(iv) = nchk
            endif
C FC, V are ~0 in radiative layers: huge steps there are harmless
            if (.not. STRICT_GUARD) then
              if (gd_x.gt.gdmax .and. iv.ne.3 .and. iv.ne.4)
     >          gd_bad = .true.
            endif
          endif
          if (gd_bad .and. gd_bk.eq.0) then
            gd_bk = nchk
            gd_bv = iv
          endif
        enddo
C T <= 0 is nonsense; big Pe/Pg steps are handled below (IPRESS, TRYCK)
C (gd_c(1) is the damping-aware estimate set above, not raw T(nchk))
        if (gd_bk.eq.0) then
          if (TT(nchk)+gd_c(1).le.0.d0) then
            gd_bk = nchk
            gd_bv = 0
          endif
        endif
C STRICT_GUARD: also catch PE/P/PR (physically positive-definite)
C being driven to <=0. FC/V deliberately excluded -- same reasoning
C as their exemption from the ratio check above.
        if (STRICT_GUARD .and. gd_bk.eq.0) then
          if (PPE(nchk)+PE(nchk).le.0.d0) then
            gd_bk = nchk
            gd_bv = 2
          else if (PPR(nchk)+PR(nchk).le.0.d0) then
            gd_bk = nchk
            gd_bv = 5
          else if (PP(nchk)+P(nchk).le.0.d0) then
            gd_bk = nchk
            gd_bv = 6
          endif
        endif
      enddo
      t_bad = gd_bk.gt.0
9931  format(' GUARD it=',I3,' max|corr|/state (layer) T,PE,FC,V,PR,P:',
     >  6(1PE9.2,'(',I2,')'))
      if (t_bad) then
C ratios are printed only for a rejected correction
        write(*,9931) it,(gd_r(iv),gd_k(iv),iv=1,6)
        n_tbad = n_tbad + 1
        write(*,*) 'WARNING: Newton correction rejected at iteration ',
     >    it,' (',n_tbad,' in a row): layer ',gd_bk,' variable ',gd_bv,
     >    ' (1=T 2=PE 3=FC 4=V 5=PR 6=P, 0=non-positive result)',
     >    ' T=',T(gd_bk),' PE=',PE(gd_bk),' FC=',FC(gd_bk),
     >    ' V=',V(gd_bk),' PR=',PR(gd_bk),' P=',P(gd_bk),
     >    '. Applying zero correction this iteration.'
        T = 0.d0
        PE = 0.d0
        FC = 0.d0
        V = 0.d0
        PR = 0.d0
        P = 0.d0
        if (n_tbad.ge.n_tbad_max) then
          write(*,*) 'Too many bad newton guesses, something could be',
     >      ' very wrong with your model parameters'
          write(*,*) n_tbad,' consecutive rejected Newton corrections;',
     >      ' stopping at iteration ',it
C GUARD_STOP (2026-11-27): set itstop/guard_forced_stop instead of a
C hard exit(3) here -- that call killed the process before archiv/
C listmo ever ran, so a guard-stopped run never got a full_output.dat
C to inspect. This lets the normal end-of-run path (one more "onemor"
C iteration, then archiv/listmo/stop) run its course; the actual
C exit(3) now happens at the very end of the program, after output is
C written, so a guard stop is still distinguishable from a converged
C run by exit code alone if needed.
          itstop = .true.
          guard_forced_stop = .true.
        endif
      else
        n_tbad = 0
      endif
C CLOUD_DEBUG combined dump: one row per layer per iteration, all four
C checkpoints together, appended across the run so the stall can be
C watched building up iteration-to-iteration.
      ibad_dbg=0
      if (t_bad) ibad_dbg=1
      OPEN(UNIT=774,FILE='cloud_debug_dump.dat',POSITION='APPEND',
     &     STATUS='UNKNOWN')
      IF (IT.EQ.1) THEN
        WRITE(774,'(A)') '  IT    K TBAD GBK  GBV TTCUR        '//
     &  'FFCCUR       VVCUR        PPECUR       PPRCUR       '//
     &  'PPCUR        ROSS         ROSST'//
     &  '        ROSSPE       GAS_OPAC     ROSS_NC      '//
     &  'TTT_RAW_D    TTT_RAW_S    RT_RAW       TTT_FIN_D'//
     &  '    TTT_FIN_S    RT_FIN       T_WANT'
      ENDIF
      DO 9604 K=1,NTAU
        WRITE(774,9779) IT,K,ibad_dbg,gd_bk,gd_bv,TT(K),convec_flux(K),
     &    convec_velocity(K),
     &    PPE(K),PPR(K),PP(K),ROSS(K),ROSST(K),ROSSPE(K),
     &    gas_opac(K),ROSS_NC(K),TTTDIAG_RAW(K),TTTSUB_RAW(K),
     &    RT_RAW(K),TTTDIAG_FIN(K),TTTSUB_FIN(K),RT_FIN(K),T_SNAP(K)
9604  CONTINUE
      CLOSE(774)
9779  FORMAT(I4,I5,I3,I4,I5,1P18E13.4)
C
C
999   FORMAT(I3,1P5E10.3)
C
C---
C If the maximum temperature correction the program suggest to any model layer
C is smaller than TCONV (from input), then we will finish with computing one 
C more iteration where we will write the output etc. 
C UGJ 25/11/2004:
C In order to save time in interpolating in two-dimensional (i.e. atomic) 
C absorption coefficient files and in order not to compute a new atomic
C absorption coefficient file for each iteration, we start with a one-dimesional
C atomic file for a model with near-by parameters, and then recompute a new 
C (possible temporary) 1D atomic file for the almost converged model and use that 
C in the final iteration (if this cause a total sum of t_corr_max of the following 
C iterations to be larger than 20.*TCONV then we repeat and make one more 
C atomic file for the more coverged model). In this way the opacity can be 
C calculated in the same way for the molecular (Doppler broadening only, and
C hence 1D absorption coefficients, dependent on temperature only) and the 
C atomic (T,Pg dependent Vogit profiles) absorption coefficient.

      t_corr_max=ABS(T(1))
      k_t_corr_max=1
      DO 405 I=2,NTAU
C SIGN(1.0D0,T(I)) instead of T(I)/ABS(T(I)): the division form is 0/0
C (NaN) whenever a layer's correction is exactly zero -- now a normal
C occurrence at the surface-anchor row once it has converged exactly
C to tbottom, which corrupted this signed diagnostic on every later
C iteration since I=NTAU is the loop's last pass.
      PM = SIGN(1.0D0,T(I))
      t_corr_max_signed=PM*MAX(ABS(t_corr_max),ABS(T(I)))
C k_t_corr_max: which depth layer (K=1 top .. NTAU bottom) owns the
C wanted
C correction below, so oscillation/instability can be traced to a
C layer instead of only a magnitude -- added to answer whether repeat
C large corrections keep landing on the same layer or move around.
      IF(ABS(T(I)).GT.t_corr_max) k_t_corr_max=I
 405  t_corr_max=MAX(t_corr_max,ABS(T(I)))
      IF(t_corr_max.LE. 5.*TCONV )  THEN 
         if(newosatom.eq.1) then 
                     newosatom = 2
         end if
      END IF
      IF(t_corr_max.LE. TCONV )  THEN
         ITSTOP=.TRUE.
      END IF
      IF(t_corr_max.GT.TCONV )  THEN !catch cases where in the onemor iteration TCORMX can become larger than TCONV
         ITSTOP=.FALSE.
      ENDIF
C A rejected correction means "unknown", not "zero" -- never let it
C look converged, and force a fresh chemistry recompute next iteration.
C GUARD_STOP (2026-11-27): except when the guard has already decided
C to stop (guard_forced_stop) -- without this exemption, this
C unconditional reset undid that decision on every single t_bad
C iteration from then on, so the program never actually left the
C iteration loop (confirmed: "Too many bad newton guesses" printed
C repeatedly instead of the program stopping after the first time).
      if (t_bad) then
        if (.not. guard_forced_stop) ITSTOP=.FALSE.
        force_abund_next = 1
      endif

      PRINT406, t_corr_max_signed,IT,k_t_corr_max,
     &  LOG10(TAU(k_t_corr_max))
      inquire(file="tcormx.dat", exist=exist)
      if (exist) then
      open(unit=987,file= 'tcormx.dat',status='replace')
      write(987, *) t_corr_max_signed
      close(987)
      else
      open(unit=987,file= 'tcormx.dat',status='new')
      write(987, *) t_corr_max_signed
      close(987)
      end if
406   FORMAT(' Max corr. to T wanted was ',F8.1,' K for iteration ',I3,
     &  ' (layer',I3,', logtau',F6.2,')')
C
C---
C
C CHECK T CORR
      IF(KORT.EQ.1) THEN
      DO 401 I=1,NTAU
      T(I)=T(I)/SQRT(1.+25.*(T(I)/TT(I))**2)
401   CONTINUE
      t_corr_max=ABS(T(1))
      DO 407 I=2,NTAU
      PM = SIGN(1.0D0,T(I))
 407  t_corr_max=MAX(t_corr_max,ABS(T(I)))
      PRINT4061, t_corr_max
4061  FORMAT(' Max corr. to T wanted for kort=1 was',F6.1)
      END IF
C
C KORT=8: T is not clipped per layer. step_scale shortens the whole
C Newton step (all variables, all layers) when it is applied below.
      step_scale = 1.D0
      IF (KORT.EQ.8 .AND. .NOT. t_bad) THEN
C twant_max: largest T correction the solver wants, with its sign.
        twant_max=T(1)
        k_twant=1
        DO 4014 I=2,NTAU
          IF (ABS(T(I)).GT.ABS(twant_max)) THEN
            twant_max=T(I)
            k_twant=I
          END IF
4014    CONTINUE
        IF (.NOT. step_max_set) THEN
C step_max: largest T change allowed now [K], starts at deck TDIFF.
          step_max=TDIFF
          twant_prev=0.
          step_max_set=.true.
        ENDIF
C Sign flip since the last iteration = overshoot: halve step_max.
        IF (twant_prev.NE.0. .AND. twant_max*twant_prev.LT.0.) THEN
          step_max=MAX(0.5D0*step_max,0.01D0*TCONV)
        ELSE
          step_max=MIN(1.2D0*step_max,TDIFF)
        END IF
        twant_prev=twant_max
        IF (ABS(twant_max).GT.step_max)
     &    step_scale=step_max/ABS(twant_max)
        PRINT 4084, step_scale,twant_max,k_twant
4084    FORMAT(' KORT=8: whole step scaled by',1PE10.3,
     &    ' (largest wanted',0PF9.1,' K, layer',I4,')')
      END IF
C
      IF (((KORT.EQ.4.AND.IT.GE.4) .OR. KORT.EQ.5)
     >    .AND. .NOT. t_bad) THEN
C NOTE (2026-11-05): .AND. .NOT. t_bad added -- on a NaN-catch
C iteration T(:) was just forced to all-zero (see the t_bad block
C above), so twant_max/t_corr_max computed below would be a false zero,
C not
C a real "no correction needed". Letting that flow into twant_prev would
C corrupt the sign-flip (oscillation) detector; skip the whole block
C instead and leave twant_prev/step_max exactly as they were, so the next
C genuine iteration resumes from its last real state.
C DAMP PERIOD-2 LIMIT CYCLES: A SIGN FLIP OF THE SIGNED MAX WANTED
C CORRECTION BETWEEN CONSECUTIVE ITERATIONS MEANS THE APPLIED STEP
C OVERSHOOTS THE EQUILIBRIUM (CYCLE AMPLITUDE SCALES WITH STEP SIZE).
C HALVE THE WORKING STEP (FLOOR TCONV); RECOVER X1.2 (CAP TDIFF)
C WHILE THE SIGN PERSISTS. step_max/twant_prev PERSIST VIA -save.
      twant_max=T(1)
      k_twant=1
      DO 4012 I=2,NTAU
      IF (ABS(T(I)).GT.ABS(twant_max)) then
        twant_max=T(I)
        k_twant=I
      end if
4012  CONTINUE
      IF (.NOT. step_max_set) THEN
        step_max=TDIFF
        twant_prev=0.
        step_max_set=.true.
      ENDIF
      IF (twant_prev.NE.0. .AND. twant_max*twant_prev.LT.0.) THEN
        step_max=MAX(0.5D0*step_max,0.01D0*TCONV)
      ELSE
        step_max=MIN(1.2D0*step_max,TDIFF)
      END IF
      twant_prev=twant_max
      t_step_bound = step_max
      DO 4011 I=1,NTAU
      if (abs(T(I)).GT.abs(t_step_bound))
     - T(I)=t_step_bound*t(i)/abs(t(i))
4011  CONTINUE
C
      t_corr_max=ABS(T(1))
      DO 4071 I=2,NTAU
      PM = SIGN(1.0D0,T(I))
      t_corr_max=MAX(t_corr_max,ABS(T(I)))
4071  t_corr_max_signed=PM*t_corr_max
      PRINT408, t_corr_max,KORT,k_twant
408   FORMAT(' Maximum correction applied was',F6.1,
     *     ' for applied kort =',I2,' (largest wanted was layer',I3,
     *     ')')
      END IF
      IF (KORT.EQ.6 .AND. .NOT. t_bad) THEN
C t_corr_max_prev/t_corr_max_lowest seeding moved into the shared
C step_max_set guard
C below (same bug as step_max: literal IT.EQ.1 behind ".AND. .NOT.
C t_bad" never fires if iteration 1 itself gets rejected, leaving
C these stuck at their zero-init default forever).
C NOTE (2026-11-05): .AND. .NOT. t_bad added -- see the matching note
C on the KORT=4/5 block above. Without this, a single NaN-catch
C iteration permanently ratchets t_corr_max_lowest/t_corr_max_prev to 0
C (T(:) is all-
C zero that iteration, so t_corr_max=0 feeds straight into both),
C clamping
C every later iteration's applied correction to 0 regardless of how
C reasonable the newly-wanted correction actually is -- confirmed as
C the cause of the wnos1 test runs stalling at a fixed layer for many
C iterations in a row after an isolated, otherwise-harmless NaN catch.
C DAMP PERIOD-2 LIMIT CYCLES (SAME SCHEME AS IN THE KORT=4/5 BLOCK):
C ON A SIGN FLIP OF THE SIGNED MAX WANTED CORRECTION BETWEEN
C CONSECUTIVE ITERATIONS, HALVE THE WORKING STEP CEILING (FLOOR
C TCONV); RECOVER X1.2 (CAP TDIFF) WHILE THE SIGN PERSISTS. THE
C CEILING FEEDS KORT=6'S OWN RATCHET (PPKK/TCORMIN) UNCHANGED.
      twant_max=T(1)
      DO 4013 I=2,NTAU
      IF (ABS(T(I)).GT.ABS(twant_max)) twant_max=T(I)
4013  CONTINUE
      IF (.NOT. step_max_set) THEN
        step_max=TDIFF
        twant_prev=0.
        t_corr_max_prev=1.D3
        t_corr_max_lowest=1.D3
        step_max_set=.true.
      ENDIF
      IF (twant_prev.NE.0. .AND. twant_max*twant_prev.LT.0.) THEN
        step_max=MAX(0.5D0*step_max,0.01D0*TCONV)
      ELSE
        step_max=MIN(1.2D0*step_max,TDIFF)
      END IF
      twant_prev=twant_max
      t_step_bound = step_max
      t_step_bound_prev = 2.D0*t_corr_max_prev
      t_step_bound = MIN(t_step_bound_prev,t_step_bound)
      t_step_trigger = MIN(t_corr_max_lowest,t_step_bound)
      t_corr_max=ABS(T(1))
      DO 4081 I=2,NTAU
      PM = SIGN(1.0D0,T(I))
      t_corr_max=MAX(t_corr_max,ABS(T(I)))
4081  t_corr_max_signed=PM*t_corr_max
        t_corr_max_prev=t_corr_max
        t_corr_max_lowest=min(t_corr_max,t_corr_max_lowest)
C       IF (t_corr_max.GT.t_step_bound) THEN
        IF (t_corr_max.GT.t_step_trigger) THEN
        DO 4082 I=1,NTAU
        if (abs(T(I)).GT.t_step_bound) then
C         T(I)=t_step_bound*t(i)/abs(t(i))
          T(I)=t_step_trigger*t(i)/abs(t(i))
          t_corr_max_prev=ABS(T(I))
        end if
4082    CONTINUE
        END IF
      PRINT4083, t_corr_max_prev,KORT
4083  FORMAT(' Maximum correction applied was',F6.1,
     *     ' for applied kort =',I2)
      END IF
C
C SUBTRACT TEMPERATURE
      DO 410 I=1,NTAU
      PT(I)=PT(I)-PTT(I)*T(I)
      P(I)=P(I)-PPTT(I)*T(I)
      IF(I.GT.1) P(I)=P(I)-PPTT(I+NTAU-1)*T(I-1)
      DO 410 J=1,NTAU
      V(I)=V(I)-VT(I,J)*T(J)
      PE(I)=PE(I)-PET(I,J)*T(J)
      FC(I)=FC(I)-FCT(I,J)*T(J)
      PR(I)=PR(I)-PRT(I,J)*T(J)
410   CONTINUE
C
C SUBTRACT ELECTRON PRESSURE
      DO 420 I=1,NTAU
      PT(I)=PT(I)-PTPE(I)*PE(I)
      P(I)=P(I)-PPPE(I)*PE(I)
      IF(I.GT.1) P(I)=P(I)-PPPE(I+NTAU-1)*PE(I-1)
      DO 420 J=1,NTAU
      V(I)=V(I)-VPE(I,J)*PE(J)
      FC(I)=FC(I)-FCPE(I,J)*PE(J)
420   CONTINUE
C
C TOTAL PRESSURE
      P(1)=P(1)+PR(1)-RPR(1)
      DO 425 I=2,NTAU
      P(I)=P(I)+P(I-1)
425   CONTINUE
C
C SUBTRACT VELOCITY
      DO 430 I=1,NTAU
      PT(I)=PT(I)-PTV(I)*V(I)
430   CONTINUE
C
      DO 440 I=1,NTAU
C
C SOLVE FOR CONVECTIVE EFFICIENCY AND GRADIENT DIFFERENCE
      I1=MAX0(I-1,1)
      GI=-.5*(GT(I)*(T(I)+T(I1))+GPE(I)*(PE(I)+PE(I1)))-GV(I)*V(I)
      convec_efficiency(I)=convec_efficiency(I)+GI
      D(I)=D(I)-DG(I)*GI-DPS(I)*P(I)-DPES(I)*PE(I)-DTS(I)*T(I)
      IF(I.GT.1) D(I)=D(I)-DPS(I+NTAU-1)*P(I-1)-DPES(I+NTAU-1)
     &*PE(I-1)-DTS(I+NTAU-1)*T(I-1)
c       IF(PFE.OR.PFD)WRITE(7,51)I,TAU(I),PR(I),PT(I),P(I),GI,D(I),V(I)
c      * ,FC(I),PE(I),T(I),I
440   CONTINUE
C
C TIME
      !CALL CLOCK
C
C APPLY CORRECTIONS
      IF (step_scale.LT.1.D0) THEN
        DO 449 I=1,NTAU
          T(I)=T(I)*step_scale
          PE(I)=PE(I)*step_scale
          P(I)=P(I)*step_scale
          PR(I)=PR(I)*step_scale
          PT(I)=PT(I)*step_scale
          V(I)=V(I)*step_scale
          D(I)=D(I)*step_scale
          FC(I)=FC(I)*step_scale
449     CONTINUE
      ENDIF
C MLT_DUMP: the corrections, after any scaling.
      OPEN(UNIT=783,FILE='mlt_dump.dat',POSITION='APPEND')
      DO 448 I=1,NTAU
        WRITE(783,9793) 'A',IT,I,D(I),V(I),FC(I),T(I),P(I),PE(I),
     &    step_scale,DG(I),VD(I),DT(I,I),FCT(I,I)
448   CONTINUE
      CLOSE(783)
      IPRESS=0
      n_vv_clip=0
      n_ffc_clip=0
      k_ffc_clip=0
      vv_clip_min=0.D0
      ffc_clip_min=0.D0
      DO 450 I=1,NTAU
      TT(I)=TT(I)+T(I)
C CONV_CLIP: convec_velocity and convec_flux cannot be negative; count
C and report clipping.
      IF (convec_velocity(I)+V(I).LT.0.D0) THEN
        n_vv_clip=n_vv_clip+1
        vv_clip_min=MIN(vv_clip_min,convec_velocity(I)+V(I))
      ENDIF
      convec_velocity(I)=MAX(convec_velocity(I)+V(I),0.0D+0)
      convec_flux(I)=convec_flux(I)+FC(I)
      IF (convec_flux(I).LT.0.D0) THEN
        n_ffc_clip=n_ffc_clip+1
        IF (convec_flux(I).LT.ffc_clip_min) THEN
          ffc_clip_min=convec_flux(I)
          k_ffc_clip=I
        ENDIF
        convec_flux(I)=0.D0
      ENDIF
      PPT(I)=MAX(PPT(I)+PT(I),0.0D+0)
      PPT(I)=MIN(PPT(I),0.5*PP(I))
      PPR(I)=PPR(I)+PR(I)
      convec_grad_excess(I)=convec_grad_excess(I)+D(I)
C
C IF TOO VIOLENT CHANGES TO PPE OR PP, SET IPRESS FOR AN EXTRA
C PRESSURE INTEGRATION AFTER CORRECTIONS HAVE BEEN APPLIED.
      IF(ABS(P(I)/PP(I)).LT.0.5.AND.ABS(PE(I)/PPE(I)).LT.0.5) GOTO 451
      IPRESS=1
      GOTO 450
C
451   PPE(I)=PPE(I)+PE(I)
      PP(I)=PP(I)+P(I)
450   CONTINUE
      IF (n_vv_clip+n_ffc_clip.GT.0) THEN
        OPEN(UNIT=7790,FILE='marcs_debug.log',POSITION='APPEND')
        WRITE(7790,9794) IT,n_vv_clip,vv_clip_min,n_ffc_clip,
     &    ffc_clip_min/FLUX,k_ffc_clip
9794    FORMAT('CONV_CLIP it',I5,':',I4,' layers VV<0 set to 0 (min',
     &    1PE10.2,' cm/s),',I4,' layers FFC<0 set to 0 (min',
     &    0PF9.2,' F, layer',I4,')')
        CLOSE(7790)
      ENDIF
      IF(IPRESS.EQ.1) CALL TRYCK
C
C PRINT PRESENT STATE OF THE ATMOSPHERE
      ENTRY PRESNT
      IF(.NOT.PFE) RETURN
      INORD=IEDIT+10*IVERS
      FNORD=.1*INORD
      WRITE(7,48) FNORD,ITER,idmodl
      WRITE(7,53)
      WRITE(7,52)
      I=0
      Y=0.
      TT0=(TAU(2)*TT(1)-TAU(1)*TT(2))/(TAU(2)-TAU(1))
      WRITE(7,51) I,Y,PPR(1),Y,PPR(1),Y,Y,Y,Y,Y,TT0,I
      WRITE(7,51) (I,TAU(I),PPR(I),PPT(I),PP(I),convec_efficiency(I),
     &  convec_grad_excess(I)
     * ,convec_velocity(I),convec_flux(I),PPE(I),TT(I),I,I=1,NTAU)
C
C TIME
      RETURN
C
C FORMATS
45    FORMAT(' TIME',I6,' MSEC')
48    FORMAT('1MARCS',F5.1,5X,'SOLVE(61) 12-NOV-80',5X,
     & '                   ',5X,'ITERATION',I3,5X,A24/)
49    FORMAT(13('1234567890'),'123')
50    FORMAT(4(/2X,1P10E13.5))
51    FORMAT(I3,1P10E12.4,I4)
52    FORMAT(7X,'TAU',9X,'PRAD',8X,'PTURB',7X,'PTOT',8X,'GAMMA',
     & 7X,'DELTA',7X,'VCONV',7X,'FCONV',7X,'PE',10X,'TEMP')
53    FORMAT(' STATE OF MODEL ATMOSPHERE')
54    FORMAT(' *=R.H. SIDES     *',23X,'*',23X,'*',
     ,11X,'*',11X,'*',11X,'*',11X,'*')
55    FORMAT(6X,'TAU',9X,'HSCALE',6X,'ADIA',8X,'GRAD',8X,'CP',10X,
     *'Q',11X,'PG',10X,'RO',10X,'PGPE',8X,'PGT')
56    FORMAT(' CORRECTIONS')
57    FORMAT(' THERMODYNAMICALS')
58    FORMAT(1X,I3,F9.1,F8.1,1P2E10.3,0PF6.3,1PE10.3,0PF8.3,
     * F7.0,4F5.1,1PE10.3,2(0PF6.1),2I5,I4)
59    FORMAT('   J',4X,'WAVEL',2X,'WEIGHT',2X,'F(WAVEL)',3X,
     * 'CONTRIB',1X,'WAVEN',2X,'F(WAVEN)',4X,'MAGN',2X,'TRAD',3X,
     * 'X01',2X,'X25',2X,'S01',2X,'S25',3X,'CONTRIB',2X,
     * 'DX01  DX25 OPAC TRAN ALGB')
60    FORMAT(' SAVED VALUES FROM LOGICAL UNIT',I3)
61    FORMAT(' STARTING VALUES, QTEMP=',F5.2)
62    FORMAT(' PRESSURE EQUATION')
63    FORMAT(6X,'TAU',9X,'PTAU',8X,'ROSS',8X,'ROSSPE',6X,'ROSST',7X,
     &'KAP5',8X,'ROSSP',7X,'TAU5',8X,'TAUP')
64    FORMAT(' K=',I2,4X,'NEW V =',1PE10.3)
65    FORMAT(' TOTAL FLUX=',1PE11.4,' ERGS/CM**2/S  TEFF=',0PF6.0,' K')
66    FORMAT(7X,F8.0)
67    FORMAT(1X,10F7.1)
68    FORMAT(' ITERATION',I3)
      END
C*
C*NEW PDS MEMBER FOLLOWS
C*
      SUBROUTINE TRANEQ
      implicit real*8 (a-h,o-z)
C
C TRANEQ SOLVES THE TRANSFER EQUATION INCLUDING CONTINUUM SCATTERING.
C FEATURES:
C
C 1. CANNONS PERTURBATION TECHNIQUE IS USED ON THE ANGULAR QUADRATURE.
C    THE BASIC IDEA IN THIS TECHNIQUE IS TO REPLACE THE INVERSION OF
C    A COMPLICATED (MMU_PP ORDER) OPERATOR WITH THE INVERSION OF A SIMPLE
C    OPERATOR (ONE POINT=EDDINGTON APPROXIMATION), PLUS ITERATION ON
C    THE ERROR.
C 2. AITKEN EXTRAPOLATION ACCELLERATES THE CONVERGENCE.
C 3. A TRICK DUE TO ROBERT STEIN (PRIV. COMM., 1979) IS USED TO
C    ELIMINATE THE NEED FOR DOUBLE PRECISION STORAGE OF THE MATRIX
C    ELEMENTS. THE IDEA IS TO STORE THE (SMALL) SUM OF THE THREE
C    MATRIX ELEMENTS ON A ROW, INSTEAD OF THE (LARGE) DIAGONAL ELE-
C    MENT.
C 4. THE SOLUTION IS A CUBIC SPLINE, RATHER THAN A PIECE-WISE
C    QUADRATIC FUNCTION. THIS IS ACCOMPLISHED WITH THE CORRECTION
C    TERMS AD AND BD IN SUBROUTINE TRANFR.
C 5. THE SCATTERING IS TREATED AS DIPOLE SCATTERING INSTEAD OF THE NORMA
C    USED ISOTROPIC APPROXIMATION. THIS CAN BE DONE VERY SIMPLY IN THE
C    ITERATING CANNON SCHEME.
C 6. A BOUNDARY CONDITION WHICH INCLUDES AN ESTIMATED INFALLING
C    RADIATION MAKES THE SOLUTION GOOD ALSO FOR VALUES OF X+S
C    LARGE COMPARED WITH 1./TAU(1). A LOGARITHMIC TAU-SCALE
C    SHOULD BE USED.
C
C THIS VERSION OF TRANEQ IS COMPATIBLE WITH PREVIOUS TRANEQS.
C 79.06.21 *NORD*
C
      include 'parameter.inc'
      COMMON /TAUC/TAU(NDP),DTAULN(NDP),JTAU
      COMMON /CANGLE/XMU(6),XMU2(6),H(6),MMU_PP
      COMMON/COS/WNOS(NWL),CONOS(NDP,NWL),WLOS(NWL),WLSTEP(NWL)
     *    ,KOS_STEP,NWTOT,NOSMOL,NEWOSATOM,NEWOSATOMLIST
     *    ,nchrom,OSFIL(maxosmol),MOLNAME(maxosmol),SAMPLING
      COMMON /CTRAN/X(NDP),S(NDP),BPLAN(NDP),XJ(NDP),XH(NDP),XK(NDP)
     & ,dumtran(4*ndp),idumtran(3)
      COMMON /SPACE2_PP/SOURCE(NDP),ERROR(NDP),DUM(3*NDP),P(NDP)
     & ,SP1(NDP,6),SP2(NDP,6),SP3(NDP,6),AN(NDP),AD(NDP),BD(NDP)
     & ,FACT(NDP),DSO(NDP),SP2DUM((4*NDP-29)*NDP)
      DIMENSION A(7)
      COMMON /CSURF/HSURF,Y1(NRAYS)
      common /cirinp/steff,reflect,f_irrad,h_irrad,
     > wlambda,bstar,spectrum_scale,irrinp,irrin,input_star_spec
      common /irradcs/Pstar(ndp),rstar, semimajor,tbottom
      common /starspec/ stellar_spectrum(nwreal),index_wlambda
C
C INITIATE
      if (irrin>0) then
        if (input_star_spec==1) then
        bstar = spectrum_scale*stellar_spectrum(index_wlambda)
        else
        bstar = bpl(steff, wlambda)
        endif
      end if
      DO  K=1,JTAU
      FACT(K)=1.
      DSO(K)=0.
      XJ(K)=0.
      XK(K)=0.
      ERROR(K)=BPLAN(K)*X(K)/(X(K)+S(K))
      SOURCE(K)=0.
      end do
C
C CALCULATE THE MATRIX ELEMENTS
      CALL TRANFR
      CALL TRANSC
C
C ITERATION LOOP
      ITMAX=7
      DO 110 IT=1,ITMAX
110   A(IT)=0.
      DO 140 IT=1,ITMAX
      ITM=IT
C
C SOLVE THE CONTINUUM SCATTERING PROBLEM IN THE EDDINGTON APPROXIMATION
      h_irrad = 1.0
      CALL SCATTR
      DO 120 K=1,JTAU
      if (irrin>0) then
       XJ(K)=XJ(K)+P(K)+Pstar(K)
       XK(K)=XK(K)+.333333*(P(K)+Pstar(K))
      else
       XJ(K)=XJ(K)+P(K)
       XK(K)=XK(K)+.333333*P(K)
      end if
C
C AITKEN EXTRAPOLATION USED FOR CONVERGENCE ACCELLERATION
      if (irrin>0)  then
      DS=ERROR(K)+(P(K)+Pstar(k))*S(K)/(X(K)+S(K))
      else
      DS=ERROR(K)+P(K)*S(K)/(X(K)+S(K))
      end if
      IF(DSO(K).NE.0.) 
     #   FACT(K)=MIN(1.25D+0,MAX(0.8D+0,FACT(K)-DS/DSO(K)))
      DS=DS/FACT(K)
      IF(IT.GE.2) DSO(K)=DS
120   SOURCE(K)=SOURCE(K)+DS
C
C SOLVE THE TRANSFER EQUATION WITH GIVEN SOURCE FUNCTION
      CALL FORMAL
C
C CHECK ERROR IN SOURCE FUNCTION
      DO 130 K=1,JTAU
130   A(IT)=MAX(A(IT),ABS(ERROR(K)/SOURCE(K)))
C
C END OF ITERATION LOOP
      IF(A(IT).LT.0.0001) GO TO 141
140   CONTINUE
      
50    FORMAT(' MAXFEL =',12F10.7)
141   CONTINUE
C     
      if (wlambda == wlos(1)) then
            open(unit=51298, file='flux_toa.dat', status='replace')
            write(51298, '(2e24.15)') wlambda, HSURF
            close(51298)
      else
            open(unit=51298, file='flux_toa.dat', status="old", 
     *       position="append", action="write")
            write(51298,'(2e24.15)') wlambda, HSURF
            close(51298)
      end if
      RETURN
      END
C*
C*NEW PDS MEMBER FOLLOWS
C
      SUBROUTINE TRANFR
      implicit real*8 (a-h,o-z)
C
C FORMAL SOLVES THE TRANSFER EQUATION WITH GIVEN SOURCE FUNCTION SOURCE
C ERROR IS THE RESULTING ERROR IN THE DEFINITION OF THE CONTINUUM
C SCATTERING SOURCE FUNCTION. TRANSFR CALCULATES THE MATRIX ELEMENTS
C OF THE PROBLEM. FLUX AND INTENSITIES AT TAU=0 ARE RETURNED IN /CSURF/.
C 79.06.21 *NORD*
C
      include 'parameter.inc'
      COMMON /CANGLE/XMU(6),XMU2(6),H(6),MMU_PP
      COMMON /CTRAN/X(NDP),S(NDP),BPLAN(NDP),XJ(NDP),XH(NDP),XK(NDP)
     & ,dumtran(4*ndp),idumtran(3)
      COMMON /TAUC/TAU(NDP),DTAULN(NDP),JTAU
      COMMON /SPACE2_PP/SOURCE(NDP),ERROR(NDP),DUM(3*NDP),P(NDP)
     *,SP1(NDP,6),SP2(NDP,6),SP3(NDP,6),AN(NDP),AD(NDP),BD(NDP)
     *,FACT(NDP),DSO(NDP),C(6),T(6),EX(6),SP2DUM((4*NDP-29)*NDP-18)
      COMMON /CSURF/HSURF,Y1(NRAYS)
      common /cirinp/steff,reflect,f_irrad,h_irrad,
     > wlambda,bstar,spectrum_scale,irrinp,irrin,input_star_spec
      common /irradcs/Pstar(ndp),rstar, semimajor,tbottom    
      real*8, parameter :: pi = 3.14159265
      real*8, parameter :: ratio_cap = 20.d0
C
C MU LOOP
      JTAU1=JTAU-1
      JTAU2=JTAU-2
      IF (mmu_pp.GT.nrays) STOP
     &    ' tranfr:increase nrays in parameter.inc'
      IF (mmu_pp.GT.6) STOP ' tranfr: increase dimensions incl mmu_pp'
      
      DO 110 I=1,MMU_PP

      DTAUB=.5*(X(1)+S(1)+X(2)+S(2))*(TAU(2)-TAU(1))/XMU(I)
      A=1./DTAUB
      B=A**2
      SP2(1,I)=1.+2.*A
      SP3(1,I)=-2.*B
C LET P BE THE EVEN PART OF THE INTENSITY, THEN
C
C         P(2)= P(1) + D*P'(1) + .5*D2*P''(1)
C OR      P(2)= P(1) + D*(P(1)-I(1,-MU)) + .5*D2*(P(1)-S(1)) .
C WHERE   I(1,-MU) = S(1)*(1.-EXP(-T))
C
C THE DIFFERENCE AS COMPARED TO THE USUAL SECOND ORDER BOUNDARY CONDITIO
C IS THE ADDITIONAL TERM   I(1,-MU)=S(1)*(1.-EXP(-T)). THUS THE COEFFICI
C FOR S(1) IN THE FIRST EQUATION SHOULD BE CHANGED AS FOLLOWS
C         S(1)=S(1)*(1.+C*(1.-EXP(-T))
C WHERE   C=2./D
C *NORD* 751009
      C(I)=2.*A
      T(I)=TAU(1)*(X(1)+S(1))/XMU(I)
      IF(T(I).LE.0.1) THEN
        EX(I)=T(I)*(1.-.5*T(I)*(1.-.3333*T(I)))
      ELSE IF(T(I).LE.675.0) THEN
        EX(I)=1.0-EXP(-T(I))
      ELSE IF(T(I).GT.675.0) THEN
        EX(I)=1.0
      END IF
C
C K=2,JTAU-1
      DO 100 K=2,JTAU1
      DTAUA=DTAUB
      DTAUB=.5*(X(K)+S(K)+X(K+1)+S(K+1))*(TAU(K+1)-TAU(K))/XMU(I)
C DTAUCAP (2026-11-25): SP1~-1/(DTAUA*DTAUC) [SP3 via DTAUB] is
C singular when one side of a layer sits on a sharp opacity cliff
C (cloud onset) and the other doesn't. Floor the smaller side relative
C to the larger one; inert in a smooth medium.
      DTAUA0=DTAUA
      DTAUB0=DTAUB
      DTAUA=MAX(DTAUA0,DTAUB0/RATIO_CAP)
      DTAUB=MAX(DTAUB0,DTAUA0/RATIO_CAP)
      DTAUC=.5*(DTAUA+DTAUB)
      AD(K)=.166667*DTAUA/DTAUC
      BD(K)=.166667*DTAUB/DTAUC
      SP1(K,I)=-1./(DTAUA*DTAUC)+AD(K)
      SP2(K,I)=1.
100   SP3(K,I)=-1./(DTAUB*DTAUC)+BD(K)
C
C K=JTAU
      SP2(JTAU,I)=1.
C
C END OF MU LOOP
110   CONTINUE
C
C ELIMINATE SUBDIAGONAL, SAVE FACTORS IN SP1
      DO 121 I=1,MMU_PP
      DO 120 K=1,JTAU2
      SP1(K,I)=-SP1(K+1,I)/(SP2(K,I)-SP3(K,I))
      SP2(K+1,I)=SP2(K+1,I)+SP1(K,I)*SP2(K,I)
120   SP2(K,I)=SP2(K,I)-SP3(K,I)
121   SP2(JTAU-1,I)=SP2(JTAU-1,I)-SP3(JTAU-1,I)
C
      RETURN
C
      ENTRY FORMAL
C
C ZEROSET
      DO 130 K=1,JTAU
      AN(K)=(3.*XK(K)-XJ(K))/8.*S(K)/(X(K)+S(K))
      XK(K)=0.
130   XJ(K)=0.
C
C MU LOOP
      XH(1)=0.
      HSURF=0.
      DO 170 I=1,MMU_PP
C
C INITIATE APPROXIMATIVE SOURCE FUNCTION
      P(1)=SOURCE(1)+AN(1)*(3.*XMU2(I)-1.)
C NOTE THE ANISOTROPIC SCATTERING CORRECTION
      S0=P(1)
      if (irrin>0) then
      Rsun_au=0.00465047
      Rstar_au= rstar*Rsun_au
      delta_omega = (Rstar_au/(semimajor))**2.0 /
     &  (4.0*(f_irrad))
      P_star=(delta_omega/H(i)) * bstar * 
     &  (C(i)*(1-EX(i)))
      P(1)=P(1) *(1.+C(I)*EX(I))*(1.-delta_omega)
      P(1) = P(1)+P_star
      else
      P(1)=P(1) *(1.+C(I)*EX(I))
      end if

      DO K=2,JTAU1
      P(K)=(1.-AD(K)-BD(K))*(SOURCE(K)+AN(K)*(3.*XMU2(I)-1.))
     & +AD(K)*(SOURCE(K-1)+AN(K-1)*(3.*XMU2(I)-1.))
     & +BD(K)*(SOURCE(K+1)+AN(K+1)*(3.*XMU2(I)-1.))
      end do 
      
      P(JTAU)=SOURCE(JTAU)
C
C ACCUMULATE RIGHT HAND SIDE
      DO 150 K=1,JTAU2
150   P(K+1)=P(K+1)+SP1(K,I)*P(K)
C
      
C BACKSUBSTITUTE
      DO 160 K=1,JTAU1
      P(JTAU-K)=(P(JTAU-K)-SP3(JTAU-K,I)*P(JTAU-K+1))/SP2(JTAU-K,I)
      XK(JTAU-K)=XK(JTAU-K)+H(I)*P(JTAU-K)*XMU2(I)
160   XJ(JTAU-K)=XJ(JTAU-K)+H(I)*P(JTAU-K)
C     
C END OF MU LOOP
      XK(JTAU)=XK(JTAU)+H(I)*P(JTAU)*XMU2(I)
      R1=P(1)-S0*EX(I)
      XH(1)=XH(1)+H(I)*XMU(I)*R1
      P0=P(1)*(1.-EX(I))+.5*S0*EX(I)**2
      HSURF=HSURF+H(I)*XMU(I)*P0
      Y1(I)=2.*P0
C HSURF AND Y1(6) ARE THE FLUX AND INTENSITIES AT THE SURFACE
170   CONTINUE
      XJ(JTAU)=P(JTAU)
C
C 'XJ' IS THE NEW MEAN INTENSITY
      DO 180 K=1,JTAU
180   ERROR(K)=(X(K)*BPLAN(K)+S(K)*XJ(K))/(X(K)+S(K))-SOURCE(K)
C
C FLUX AND SECOND MOMENT
      DO 190 K=2,JTAU
190   XH(K)=2.*(XK(K)-XK(K-1))/(X(K)+S(K)+X(K-1)+S(K-1))/
     /(TAU(K)-TAU(K-1))
C
      RETURN

      END
C*
C*NEW PDS MEMBER FOLLOWS
C*
      SUBROUTINE TRANSC
      implicit real*8 (a-h,o-z)
C
C SCATTR SOLVES THE TRANSFER EQUATION INCLUDING CONTINUUM SCATTERING
C IN THE EDDINGTON APPROXIMATION, I.E., USING ONLY ONE MU POINT.
C 'ERROR' IS THE INHOMOGENEOUS TERM OF THE EQUATION, AND 'P' CONTAINS
C THE ESTIMATED MEAN INTENSITY ON EXIT. TRANSC CALCULATES THE MATRIX
C ELEMENTS FOR SCATTR.
C 79.06.21 *NORD*
C
      include 'parameter.inc'
      COMMON /CTRAN/X(NDP),S(NDP),BPLAN(NDP),XJ(NDP),HFLUX(NDP),XK(NDP)
     & ,dumtran(4*ndp),idumtran(3)
      COMMON /TAUC/TAU(NDP),DTAULN(NDP),JTAU
      COMMON /SPACE2_PP/SOURCE(NDP),ERROR(NDP),SP1(NDP),SP2(NDP),
     +            SP3(NDP),P(NDP),SP2DUM((4*NDP-6)*NDP)
      common /cirinp/steff,reflect,f_irrad,h_irrad,
     > wlambda,bstar,spectrum_scale,irrinp,irrin,input_star_spec
      common /irradcs/Pstar(ndp),rstar, semimajor,tbottom
      COMMON /NATURE/BOLTZK,CLIGHT,ECHARG,HPLNCK,PI,PI4C,RYDBRG,
     * STEFAN
      common /cit/ it, itmax
      real*8, parameter :: ratio_cap = 20.d0
      DATA XMU,XMU2/0.5773503,0.3333333/
C
C K=1
      DTAUB=.5*(X(1)+S(1)+X(2)+S(2))*(TAU(2)-TAU(1))/XMU
      A=1./DTAUB
      B=A**2
      SP2(1)=2.*A+X(1)/(S(1)+X(1))
      SP3(1)=-2.*B
      C=2.*A
      T=TAU(1)*(X(1)+S(1))/XMU
      EX=T*(1.-.5*T*(1.-.33333*T))
      IF(T.GT.0.1) EX=1.-EXP(-T)
      SP2(1)=SP2(1)-C*S(1)/(X(1)+S(1))*EX
C
C K=2,JTAU-1
      JTAU1=JTAU-1
      DO 100 K=2,JTAU1
      DTAUA=DTAUB
      DTAUB=.5*(X(K)+S(K)+X(K+1)+S(K+1))*(TAU(K+1)-TAU(K))/XMU
C DTAUCAP (2026-11-25): same regularization as TRANFR -- TRANSC's
C SP1/SP3 have the identical singularity at a sharp opacity cliff, and
C feed the continuum-scattering source function (SCATTR).
      DTAUA0=DTAUA
      DTAUB0=DTAUB
      DTAUA=MAX(DTAUA0,DTAUB0/RATIO_CAP)
      DTAUB=MAX(DTAUB0,DTAUA0/RATIO_CAP)
      DTAUC=.5*(DTAUA+DTAUB)
      A=1./(DTAUA*DTAUC)
      B=1./(DTAUB*DTAUC)
      SP1(K)=-A
      SP2(K)=X(K)/(S(K)+X(K))
      SP3(K)=-B
100   CONTINUE
C
C K=JTAU
      SP2(JTAU)=X(JTAU)/(X(JTAU)+S(JTAU))
C
C ELIMINATE SUBDIAGONAL
      JTAU2=JTAU-2
      DO 110K=1,JTAU2
      SP1(K)=-SP1(K+1)/(SP2(K)-SP3(K))
      SP2(K+1)=SP2(K+1)+SP1(K)*SP2(K)
110   SP2(K)=SP2(K)-SP3(K)
      SP2(JTAU-1)=SP2(JTAU-1)-SP3(JTAU-1)
      RETURN
C
      ENTRY SCATTR
C
C INITIATE INHOMOGENOUS TERMS
      DO 120 K=1,JTAU
120   P(K)=ERROR(K)
C PRELIM
      if (irrin<=0) then
            P(1)=P(1)*(1.+C*EX)
      else if (irrin>0) then
      !IRRADIATION
      Rsun_au=0.00465047
      Rstar_au= rstar*Rsun_au
      delta_omega = (Rstar_au/(semimajor))**2.0 /
     & (4.0*(f_irrad))
      Pstar(1) = (C*(1-EX))*
     & (delta_omega/h_irrad) *bstar
      PSTARBND = ABS(Pstar(1))
C The beam already enters through FORMAL's top boundary, so keep it
C out of this correction (it was counted twice); PSTARBND=0 zeroes Pstar.
      P(1)=P(1)*(1.+C*EX)*(1.-delta_omega)
      PSTARBND=0.
      end if
C
C ACCUMULATE INHOMOGENOUS TERMS
      DO 130 K=1,JTAU2
130   P(K+1)=P(K+1)+SP1(K)*P(K)
      if (irrin>0) then
      do k=1, JTAU1
       Pstar(k+1) = SP1(k)*Pstar(k)
C PSTAR STABILITY CLAMP: Pstar represents the boundary-injected stellar
C beam attenuating as it penetrates the atmosphere. Unlike P (which
C gets a fresh local emission source added at every layer, regularizing
C it), Pstar is a bare recursive propagation with nothing anchoring it,
C so when the K=1 boundary's C=2/DTAUB term spikes (happens routinely
C for a molecule-opacity-rich, cold/temperate atmosphere -- verified via
C DIAGSCAT/DIAGXJ diagnostics: raw Pstar1 ~1e7-1e8 at some wavelengths,
C reaching *trillions* and flipping sign after this elimination, purely
C from numerical blowup, not real physics) it can catastrophically
C amplify through this chain. A beam can only attenuate on the way in,
C never exceed its own source strength or go negative, so clamp to
C [0, boundary magnitude] at every stage this array is touched.
       Pstar(k+1) = MAX(0.0D0, MIN(Pstar(k+1), PSTARBND))
      end do
      if (irrinp >0) then
       Pstar(JTAU) = Pstar(jtau) + reflect*Pstar(jtau)
       Pstar(JTAU) = MAX(0.0D0, MIN(Pstar(JTAU), PSTARBND))
      end if
      end if
C BACKSUBSTITUTE (P for every model, not only irradiated ones)
      P(JTAU)=P(JTAU)/SP2(JTAU)
      DO 140 K=1,JTAU1
140   P(JTAU-K)=(P(JTAU-K)-SP3(JTAU-K)*P(JTAU-K+1))
     >/MAX(SP2(JTAU-K),1.0D-10)
      if (irrin>0) then
      Pstar(jtau)=Pstar(jtau)/SP2(JTAU)
      Pstar(jtau)=MAX(0.0D0, MIN(Pstar(jtau), PSTARBND))
      DO 1401 K=1,JTAU1
      Pstar(JTAU-K)=(Pstar(JTAU-K)
     & -SP3(JTAU-K)*Pstar(JTAU-K+1))/MAX(SP2(JTAU-K),1.0D-10)
1401  Pstar(JTAU-K)=MAX(0.0D0, MIN(Pstar(JTAU-K), PSTARBND))
      end if
C BACKSUBSTITUTE PSTAR
C
      RETURN
      END
C*
C*NEW PDS MEMBER FOLLOWS
C*
      SUBROUTINE TRYCK
      implicit real*8 (a-h,o-z)
C UNIQUEMARKERTRYCK
C TRYCK IS A FAST PRESSURE INTEGRATION ROUITINE. IT IS FAST BECAUSE OF
C TWO REASONS: 1) IT INTEGRATES THE DIFFFERENTIAL EQUATION FOR LN(P)
C AS A FUNCTION OF LN(TAU). 2) IT ITERATES DIRECTLY ON THE ELECTRON
C PRESSURE, KEEPING THE NUMBER OF CALLS TO ABSKO TO A MINIMUM.
C ASSUMING A POWER LAW BEHAVIOUR OF PP,TT,PPE,ETC.: PP=C*TAU**DP,ETC., O
C CAN SHOW THAT DP=(1.+DT*(ROSSPE*PGT/PGPE-ROSST)/(1.+ROSSPE/PGPE).
C THE ANSATZ FOR PP IMPLIES PP(1)=TAU(1)*GRAV/(ROSS(1)*DP), WHICH
C SERVES AS A BOUNDARY CONDITION.
C 790516 *NORD*
C
C TRYCK/KOL IS A VERSION THAT USES CROSS(K) AS A FACTOR ON ROSSOP.
C 801105 *NORD*
C
      include 'parameter.inc'
      REAL*8 convec_efficiency, convec_flux, convec_grad_excess,
     &  convec_velocity, geom_height
      COMMON /STATEC/PPR(NDP),PPT(NDP),PP(NDP),convec_efficiency(NDP),
     &  geom_height(NDP),convec_grad_excess(NDP),
     & convec_velocity(NDP),convec_flux(NDP),PPE(NDP),TT(NDP),
     &   TAULN(NDP),RO(NDP),
     & NTAU,ITER
      COMMON /TAUC/TAU(NDP),DLNTAU(NDP),JTAU
      COMMON /CG/GRAV,KONSG
      COMMON /ROSSC/ROSS(NDP),CROSS(NDP)
      COMMON /CROSSOS/ ROSSO(NDP),PTAUO(NDP)
      COMMON /CI8/PGC,RHOC,EC
      COMMON /CSPHER/TAURAT,RADIUS,RR(NDP),NCORE
      COMMON /dustplot/ x_gas(ndp,nwl), s_gas(ndp,nwl), gas_opac(ndp)
      LOGICAL CLDOM
      COMMON /CMOLRAT/ FOLD(NDP,8),MOLOLD,KL
      COMMON /CMETPE/ PPEL(NDP), METPE
      COMMON /CIT/IT,ITMAX
      DATA EPS,RELT,RELPE,PEDEF/1.E-3,1.E-3,1.E-3,1./
      real*8 :: pe_save(NDP)
      logical :: pe_save_init = .False.
      save pe_save
C
C START
C     CALL MSLEFT(MSA)
      MSA=0
      EPS = 1.0e-3;
      DT=0.
C USE 'DLNT/DLNTAU'=DT=0. TO BE COMPATIBLE WITH SOLVE. OTHERWISE
C DT=(TT(2)/TT(1)-1.)/DLNTAU(2)
      NABSKO=0
      KK=1
      IF(PPE(1).LE.0.) PPE(1)=PEDEF
C
C ITERATE ON BOUNDARY CONDITION, USING PARTIAL DERIVATIVES
      i =0
      nrelax = 0
100   CONTINUE
      KL=1
      ROSS(1)=CROSS(1)*ROSSOP(TT(1),PPE(1),1)
      PP(1)=PGC+PPT(1)+PPR(1)
      PG=PGC
      ROSST=CROSS(1)*ROSSOP(TT(1)*(1.+RELT),PPE(1),1)
      PGT=PGC
      ROSSPE=CROSS(1)*ROSSOP(TT(1),PPE(1)*(1.+RELPE),1)
      PGPE=PGC
      PGT=(PGT/PG-1.)/RELT
      PGPE=(PGPE/PG-1.)/RELPE
      ROSST=(ROSST/ROSS(1)-1.)/RELT
      ROSSPE=(ROSSPE/ROSS(1)-1.)/RELPE
      NABSKO=NABSKO+3
      DP=(1.+DT*(ROSSPE*PGT/PGPE-ROSST))/(1.+ROSSPE/PGPE)
      DP=MAX(DP,0.1D+0)
      DLNPE=log(GRAV*TAU(1)/(PG*ROSS(1)*DP))/(PGPE+ROSSPE)
      PPE(1)=PPE(1)*EXP(DLNPE)
      IF(ABS(DLNPE).GT.EPS) then
      i = i+1
       if (i>200) then
        eps = eps*2.0
        i = 0
        nrelax = nrelax + 1
        if (nrelax.gt.20) then
          write(*,*) 'TRYCK: boundary condition did not converge',
     >      ' after repeated tolerance relaxation. DLNPE=',DLNPE,
     >      ' EPS=',EPS
          STOP 'TRYCK: non-convergence in boundary condition'
        end if
       end if
       GOTO 100
      else
        eps = 1.0e-3
      end if
C
C END BOUNDARY CONDITION
      ROSS(1)=CROSS(1)*ROSSOP(TT(1),PPE(1),1)
      NABSKO=NABSKO+1
      PP(1)=PGC+PPT(1)+PPR(1)
C
C TAU LOOP
      DPE=(DP-DT*PGT)/PGPE
      DEDLNP=-(PGPE*PG/PP(1)+.5*DLNTAU(2)*GRAV*TAU(1)/(PP(1)*ROSS(1))*
     & (PGPE*PG/PP(1)+ROSSPE))
      DO 110 K=2,NTAU
      IF (METPE.EQ.2 .AND. TT(K).LE.2000.D0) THEN
C METPE=2, cool layer: Pe is decoupled from opacity here (BISTAB-SCAN,
C 2026-09-24: a 12-dex Pe scan moved ROSSOP by zero), so use PPEL directly and Newton-solve PP(K), the real unknown, with an exact ROSS(K) derivative.
        PPE(K)=PPEL(K)
        KL=K
        ROSS(K)=CROSS(K)*ROSSOP(TT(K),PPE(K),k)
        NABSKO=NABSKO+1
C CLOUD-FREE PRESSURE SWAP (2026-11-24): dP/dtau=g/ROSS is exact, but
C real cloud opacity makes dP collapse to ~0 across many consecutive
C steps once deep enough in the cloud deck, which blows up GRAD
C downstream even though the gas structure barely cares about clouds'
C negligible mass. Whenever either endpoint of this step is cloud-
C opacity-dominated, integrate using gas_opac (cloud-free Rosseland
C mean, built in SOLVE from OPAC's own pre-merge opacity) instead of
C ROSS for THIS formula only -- ROSS(K) itself is untouched and still
C used everywhere else (flux residual, TRYCK's own normal branches).
        CLDOM=(ROSS(K)/MAX(gas_opac(K),1.D-30).GT.10.D0) .OR.
     &        (ROSS(K-1)/MAX(gas_opac(K-1),1.D-30).GT.10.D0)
        IF (CLDOM) THEN
          ROSSK=gas_opac(K)
          ROSSKM1=gas_opac(K-1)
        ELSE
          ROSSK=ROSS(K)
          ROSSKM1=ROSS(K-1)
        ENDIF
        DLNPP=0.D0
        DO ITRP=1,50
          PP(K)=PP(K-1)*EXP(DLNPP)
          ERROR=(.5*DLNTAU(K)*GRAV*(TAU(K-1)/(PP(K-1)*ROSSKM1)+
     &      TAU(K)/(PP(K)*ROSSK))-DLNPP)
          DERRDP=-.5*DLNTAU(K)*GRAV*TAU(K)/(PP(K)*ROSSK)-1.D0
          DSTEP=-ERROR/DERRDP
          DLNPP=DLNPP+DSTEP
          IF (ABS(DSTEP).LT.1.D-10) EXIT
        ENDDO
        PP(K)=PP(K-1)*EXP(DLNPP)
        DP=GRAV*TAU(K)/(PP(K)*ROSS(K))
        DPE=0.D0
      ELSE
      PPE(K)=PPE(K-1)*EXP(DPE*DLNTAU(K))
      NABSKO=0
C
C ITERATION LOOP
      DLNPE=0.
      i = 0 !counter for eps
      nrelax = 0
111   CONTINUE
      KL=K
      ROSS(K)=CROSS(K)*ROSSOP(TT(K),PPE(K),k)
      PP(K)=PGC+PPT(K)+PPR(K)
      NABSKO=NABSKO+1
      ERROR=(.5*DLNTAU(K)*GRAV*(TAU(K-1)/(PP(K-1)*ROSS(K-1))+
     & TAU(K)/(PP(K)*ROSS(K)))-log(PP(K)/PP(K-1)))
      !ERROR = ERROR - 1.D0 !fix attempt to avoid breaking of the code if error is the same between iterations
      CALL ZEROF(ERROR,DLNPE,DEDLNP)
      PPE(K)=PPE(K)*EXP(DLNPE)

      IF(ABS(DLNPE).GT.EPS) then
       i = i+1
       if (i>200) then
        eps = eps*2.0
        i = 0
        nrelax = nrelax + 1
        if (nrelax.gt.20) then
          write(*,*) 'TRYCK: layer K=',K,' did not converge after',
     >      ' repeated tolerance relaxation. DLNPE=',DLNPE,
     >      ' EPS=',EPS
          STOP 'TRYCK: non-convergence at layer K'
        end if
       end if
       GOTO 111
      else
        eps = 1.0e-3
      end if
C
C END TAU LOOP
      ROSS(K)=CROSS(K)*ROSSOP(TT(K),PPE(K),k)
      NABSKO=NABSKO+1
      PP(K)=PGC+PPT(K)+PPR(K)
      DP=GRAV*TAU(K)/(PGC*ROSS(K))
      DPE=log(PPE(K)/PPE(K-1))/DLNTAU(K)
      ENDIF

110   CONTINUE

      MSB=0
      MSB=MSA-MSB

      RETURN
      END
C
C
C
C ugj950523:  here the sphereical part begins @@@@@
C
C
      SUBROUTINE SOLVE_sph(NEW)
      implicit real*8 (a-h,o-z)
C TDWORK_FIX (2026-11-26): same fix as SOLVE -- see that routine.
      logical, save :: step_max_set = .false.
      real*8 :: step_max, twant_max, twant_prev
C
C SOLVE PERFORMS ONE NEWTON-RAPSON ITERATION ON THE MODELATMOSPHERE PROBLEM
C INCLUDING LOCAL CONVECTION.THE STATE OF THE ATMOSPHERE IS DESCRIBED BY A
C NUMBER OF VARIABLES SUCH AS TEMPERATURE,ELECTRON PRESSURE,TOTAL PRESSURE,
C CONVECTIVE FLUX ETC..TO EACH VARIABLE CORRESPONDS A CERTAIN CONDITIONAL
C EQUATION WICH DETERMINES THAT VARIABLE,ASSUMING THE OTHER VARIABLES BEEING
C KNOWN.
C
C NAMING CONVENTION.THE VARIABLES HAVE NAMES WITH A DOUBLE OCCURANCE OF THE
C FIRST LETTER,CORRECTIONS (TO BEE COMPUTED IN THIS ITERATION) HAVE SINGLE
C OCCURANCE OF FIRST LETTER.RIGHTHANDSIDENAMES BEGIN WITH R.
C
C VARIABLES ARE CENTERED ON INTEGER AND HALFINTEGER TAU-POINTS AS INDICATED
C BY 'I' OR 'H' ON THE FOLLOWING COMMENT CARDS.
C
C VARIABLE CORRECTION                                           HALF-INTEGER
C PPR      PR         RADIATION PRESSURE                             I
C PPT      PT         TURBULENT PRESSURE                        H
C PP       P          TOTAL PRESSURE                                 I
C convec_efficiency       G          CONVECTIVE EFFICIENCY,GAMMA
C H
C geom_height       Z          GEOMETRIC HEIGTH
C H
C convec_grad_excess       D          GRADIENT
C DIFFERENCE,DELTA-DELTAPRIME      H
C convec_velocity       V          CONVECTIVE VELOCITY
C H
C convec_flux      FC         CONVECTIVE FLUX
C H
C PPE      PE         ELECTRON PRESSURE                              I
C TT       T          TEMPERATURE                                    I
C XJ                  MEAN INTENSITY                                 I
C
C NAMES OF THE PARTIAL DERIVATIVES ARE FORMED WITH A FIRST PART FROM THE
C EQUATION TO WICH IT BELONGS,AND A SECOND PART WICH IS THE NAME OF THE
C VARIABLE WITH RESPECT TO WICH THE DERIVATIVE IS TAKEN.(DOUBLE OCCURANCE
C IF NECESSARY TO AVOID CONFUSION).
C
C PRPR,PRT
C PTPT,PTV,PTPE,PTT
C PPP,PPPE,PPTT
C GGG,GV,GPE,GT
C ZZZ,ZPE,ZT
C DDD,DP,DG,DPE,DT
C VVV,VZ,VD,VPE,VT
C FCFC,FCP,FCD,FCV,FCPE,FCT
C PEPE,PEPR,PEPT,PEP,PET
C TXJ,TFC,TTT
C
C  PARAMETRIZED VERSION (in NDP and NRAYS).     B.PLEZ 20-NOV-88. 
C
      include 'parameter.inc'
C
C STATE VARIABLES
      INTEGER K_RADEQ
      REAL*8 convec_efficiency, convec_flux, convec_grad_excess,
     &  convec_velocity, geom_height, t_corr_max, t_corr_max_signed,
     &  t_step_bound
      COMMON /STATEC/PPR(NDP),PPT(NDP),PP(NDP),convec_efficiency(NDP),
     &  geom_height(NDP),convec_grad_excess(NDP),
     & convec_velocity(NDP),convec_flux(NDP),PPE(NDP),TT(NDP),
     &   TAULN(NDP),ROSTATEC(NDP),
     & NTAU,ITER
      common /ckdtpe/dpex,kdtpe
      common /dpeset/ dpein,dtin

C
C DIMENSIONS
      DIMENSION PTAU(NDP),ROSSP(NDP),SUMW(NDP),ROSST(NDP),ROSSPE(NDP)
     *,XL(500),W(500)
     *,XJ1(NDP),XJ2(NDP),XJ3(NDP),XJT1(NDP),XJT2(NDP),XJT3(NDP)
     *,XJPE1(NDP),XJPE2(NDP),XJPE3(NDP)
     *,PR(NDP),PRT(NDP,NDP),PRJ(NDP)
     *,PRPE(NDP,NDP)
     *,PT(NDP),PTV(NDP),PTPE(NDP),PTT(NDP)
     *,P(NDP),PPPE(2*NDP),PPTT(2*NDP)
     *,GV(NDP),GPE(NDP),GT(NDP)
     *,DP(2*NDP),DG(NDP),DPE(NDP,NDP),DT(NDP,NDP),DV(NDP)
      DIMENSION D(NDP),DTS(2*NDP),DPS(2*NDP),DPES(2*NDP)
     *,V(NDP),VD(NDP),VPE(NDP,NDP),VT(NDP,NDP)
     *,FC(NDP),FCD(NDP),FCV(NDP),FCPE(NDP,NDP),FCT(NDP,NDP)
     *,PE(NDP),PEPE(NDP,NDP),PET(NDP,NDP)
     *,T(NDP),TTT(NDP,NDP),TPE(NDP,NDP),TJ1(NDP),TJ2(NDP)
     *,SCRATC(NDP,NDP),DBPL(NDP)
     *,XT(NDP),ST(NDP),DLNX(NDP),XLOG(NDP)
     *,XPE(NDP),SPE(NDP)
     *,RPR(NDP),RP(NDP),RD(NDP),RV(NDP),RFC(NDP),RPE(NDP),RT(NDP)
     *,TLAST(NDP),TVD(NDP),IA(5)
      LOGICAL NEWV, exist
C
C CONNECTIONS VIA COMMON.
C THE COMMENTED COMMONS MUST BE INITIATED OUTSIDE THIS ROUTINE BEFORE IT
C IS CALLED.
C JTAU=NUMBER OF TAUPOINTS, TAU=TAUSCALE.
C NLAM=NUMBER OF LAMBDAPOINTS, XL=LAMBDAPOINTS, W=INTEGRATIONWEIGHTS.
C K_RADEQ=LOWER LIMIT OF RADIATIVE EQUILIBRIUM CONDITION, TAUMAX NOT
C USED.
C PALFA,PBETA,PNY,PNY = MIXING LENGTH THEORY COEFFICIENTS.
C GRAV=SURFACE GRAVITY, TEFF=EFFECTIVE TEMPERATURE, FLUX=STEFAN*TEFF**4/PI
      CHARACTER MOLNAME*4,OSFIL*60,SAMPLING*3
      COMMON/COS/WNOS(NWL),CONOS(NDP,NWL),WLOS(NWL),WLSTEP(NWL)
     *    ,KOS_STEP,NWTOT,NOSMOL,NEWOSATOM,NEWOSATOMLIST
     *    ,nchrom,OSFIL(maxosmol),MOLNAME(maxosmol),SAMPLING
      COMMON /CLEVETAT/GEFF(NDP),PPRG(NDP),AMLOSS
      COMMON /CLEVPRINT/ PRJ2(NDP),masslinf
      COMMON /CMOLRAT/ FOLD(NDP,8),MOLOLD,KL
      common /CPRINT/NPRINT
      COMMON /TAUC/TAU(NDP),DTAULN(NDP),JTAU
      COMMON /CVAAGL/XL,W,NLAM
      COMMON /CSTYR/K_RADEQ,NOCONV /DEBUG/KDEBUG
      COMMON /MIXC/PALFA,PBETA,PNY,PY /CVFIX/VFIX
      COMMON /CG/GRAV,KONSG /CTEFF/TEFF,FLUX
      COMMON /NATURE/BOLTZK,CLIGHT,ECHARG,HPLNCK,PI,PI4C,RYDBRG,
     * STEFAN
      COMMON /CPF/PF,PFE,PFD,FIXROS,ITSTOP
      LOGICAL PF,PFE,PFD,FIXROS,ITSTOP
      dimension ffr(ndp)
      COMMON /CSPHER/DIFLOG,RADIUS,RR(NDP),NCORE 
C OWN COMMONS
      COMMON /CTRAN/X(NDP),S(NDP),BPLAN(NDP),XJ(NDP),HFLUX(NDP),XK(NDP)
     & ,FJ(NDP),SOURCE(NDP),TAUS(NDP),DTAUS(NDP),JTAU0,JTAU1,ISCAT
      COMMON /CSURF/HSURF,Y1(NRAYS)
      COMMON /ROSSC/ROSS(NDP),CROSS(NDP) /RHOC/RHO(NDP)
      COMMON /CARC1/ISTRAL,IDRAB1,IDRAB2,IDRAB3,IDRAB4,IDRAB5,IDRAB6,
     &              IARCH
      COMMON /CARC2/T,FC,FLUXME(NWL),TAU5(NDP),INORD
      COMMON /Cspec/spec(nwl,3),ispec
      COMMON /CI8/PGC,ROC,EC
      COMMON /NEWMO/NEWMOD
      COMMON /MASSE/RELM
      COMMON /CORRECT/TDIFF,TCONV,KORT
      COMMON /CIT/IT,ITMAX
C
C SPACE ALLOCATION
      COMMON /SPACE1/XJ1,XJ2,XJ3,TJ1,TJ2,XJT1,XJT2,XJT3,PRJ,TTT,PRT
     &  ,XJPE1,XJPE2,XJPE3,TPE,PRPE
      COMMON /SPACE2/ SPACEDUM1(NDP*7+NDP*NRAYS*5+NRAYS*2),
     &       SPACEDUM2(NDP*2),PFEAU(NRAYS,NDP),XMU(NRAYS,NDP),
     &       MMU(NDP),KSPACE2DUM(NRAYS+1)
C
C IN THIS SECTION THE MEAN INTENSITY IS ELIMINATED IN THE TRANSPORT EQUATIONS
C LEAVING THE EXPLICIT TEMPERATURE DEPENDANCE OF FLUX AND RADIATION PRESSURE
C IN THE MATRICES TTT AND PRT.
C
      ITER=ITER+1
      INORD=IEDIT+10*IVERS
      FNORD=.1*INORD
C
C
C ZEROSET
      DO 110 I=1,NTAU
      PPRG(I)=0.
      RT(I)=0.
      RPR(I)=0.
      FFR(I)=0.
      ROSSP(I)=0.
      SUMW(I)=0.
      DO 110 J=1,NTAU
        TTT(I,J)=0.
        TPE(I,J)=0.
        PRT(I,J)=0.
        PRPE(I,J)=0.
110   CONTINUE
      kdtpe = 0
C
C CALCULATE DETAILED ROSSELAND MEAN
      REWIND 11
      KL=1
      DUMMY=ROSSOP(TT(1),PPE(1),1)
      PGA=PGC
      DO 116 K=1,NTAU
        KL=K
	DUMMY=ROSSOP(TT(K),PPE(K),k)
	ROSS(K)=1.0
        RHO(K)=ROC
	SUMW(K)=0.
	ROSSP(K)=0.
116   CONTINUE
      DO 117 J=1,NWTOT
        CALL OPAC(J,X,S)
        WRITE(11) X,S
        Y=((WLOS(J)/1.E4)**2)**3
        DO 117 K=1,NTAU
          YA=EXP(-1.438E8/(TT(K)*WLOS(J)))
          YA=YA/(1.-YA)**2/Y
          SUMW(K)=SUMW(K)+WLSTEP(J)*YA
        if (wlos(j).le.5000. .or. wlos(j).ge.1.e5) go to 117
          ROSSP(K)=ROSSP(K)+WLSTEP(J)*YA/(ROSS(K)*(X(K)+S(K)))
117   CONTINUE
      REWIND 11
C
C TEMPERATURE AND ELECTRON PRESSURE PERTURBATIONS.
C KEEP THEM SMALL, TO STAY ON THE LINEAR PART.
C
      DTX=dtin
      DPEX=dpein
      DO 111 K=1,NTAU
        T(K)=TT(K)*DTX
        PE(K)=PPE(K)*DPEX
        TT(K)=TT(K)+T(K)
	ROSSP(K)=SUMW(K)/ROSSP(K)
	SUMW(K)=0.
	ROSST(K)=0.
111   CONTINUE
      kdtpe = 1
C
C FIRST WAVELENGTH LOOP, TO CALCULATE XT,ST AND SAVE.
      REWIND 12
      DO 112 J=1,NWTOT
        CALL OPAC(J,X,S)
        WRITE(12) X,S
        Y=((WLOS(J)/1.E4)**2)**3
        DO 112 K=1,NTAU
          YA=EXP(-1.438E8/(TT(K)*WLOS(J)))
          YA=YA/(1.-YA)**2/Y
          SUMW(K)=SUMW(K)+WLSTEP(J)*YA
        if (wlos(j).le.5000. .or. wlos(j).ge.1.e5) go to 112
          ROSST(K)=ROSST(K)+WLSTEP(J)*YA/(ROSS(K)*(X(K)+S(K)))
112   CONTINUE
      DO 113 K=1,NTAU
	ROSST(K)=SUMW(K)/ROSST(K)
	SUMW(K)=0.
	ROSSPE(K)=0.
        TT(K)=TT(K)-T(K)
        PPE(K)=PPE(K)+PE(K)
113   CONTINUE
        kdtpe = 2            !information to tstgem about computing dpg/dpe
      REWIND 12
      !CALL CLOCK
C
C SECOND WAVELENGTH LOOP, TO CALCULATE XPE,SPE AND SAVE.
      REWIND 14
      KL=1
      DUMMY=ROSSOP(TT(1),PPE(1),1)
      PGPE=PGC
      DO 114 J=1,NWTOT
        CALL OPAC(J,X,S)
        WRITE(14) X,S
        Y=((WLOS(J)/1.E4)**2)**3
        DO 114 K=1,NTAU
          YA=EXP(-1.438E8/(TT(K)*WLOS(J)))
          YA=YA/(1.-YA)**2/Y
          SUMW(K)=SUMW(K)+WLSTEP(J)*YA
        if (wlos(j).le.5000. .or. wlos(j).ge.1.e5) go to 114
          ROSSPE(K)=ROSSPE(K)+WLSTEP(J)*YA/(ROSS(K)*(X(K)+S(K)))
114   CONTINUE
      kdtpe = 3
      REWIND 14
      !CALL CLOCK
C
C FROM THIS POINT ON, ROSS() HOLDS THE TRUE ROSSELAND MEAN.  CROSS HOLDS
C THE RATIO OF THE TRUE TO APPROXIMATE MEANS, WHICH ARE NEEDED IN TRYCK.
      
      DO 123 K=1,NTAU
        KL=K
	ROSSPE(K)=SUMW(K)/ROSSPE(K)
        PPE(K)=PPE(K)-PE(K)
	CROSS(K)=ROSSP(K)/ROSSOP(TT(K),PPE(K),k)
        ROSS(K)=ROSSP(K)
        PTAU(K)=GRAV*TAU(K)/ROSS(K)
	
123   CONTINUE
      !CALL CLOCK
C
C RIGHT HAND SIDE IN PRESSURE EQUATION
      KL=1
      CALL TAET(TT(1),PPE(1),PG,RO,DUM)
      DLNP=1./(1.+(ROSSPE(1)-ROSS(1))/ROSS(1)*PGA/(PGPE-PGA))
      GRVR=GRAV*(RADIUS/RR(1))**2
      IF (KONSG.EQ.1) GRVR=GRAV   !test for effect of varying g
      RP(1)=GRVR*TAU(1)/(ROSS(1)*DLNP)+PPR(1)-PP(1)
C SIMPSONS RULE
      DO 101 K=2,NTAU
      F0=PTAU(K-1)
      F1=FOUR(PTAU,TAULN,K,NTAU)
      F2=PTAU(K)
      RP(K)=(F0+4.*F1+F2)*DTAULN(K)/6.-(PP(K)-PP(K-1))
101   CONTINUE
C
C CALCULATE RADII
      RR(1)=0.
      DO 102 K=2,NTAU
      IF (TAU(K).LT.0.67) K0=K
102   RR(K)=RR(K-1)-0.5*DTAULN(K)
     & *(TAU(K)/(ROSS(K)*RHO(K))+TAU(K-1)/(ROSS(K-1)*RHO(K-1)))
      Y=RADIUS-RR(K0)
      DO 103 K=1,NTAU
      RR(K)=RR(K)+Y
      IF (KONSG.EQ.1) RR(K)=RADIUS      !study effect of const R and g
103   PTAU(K)=PTAU(K)*(RADIUS/RR(K))**2
C
104   CONTINUE
C
C TIME
      MSA=0
C
C WAVELENGTH LOOP
      FTOT=0.
      DO 150 J=1,NWTOT
      DO 130 K=1,NTAU
      BPLAN(K)=BPL(TT(K),WLOS(J))
130   DBPL(K)=DIVBP(TT(K),WLOS(J))
C
C CALCULATE OPACITY DERIVATIVES AT CONSTANT GAS PRESSURE
      READ (11) X,S
      READ (12) XT,ST
      READ (14) XPE,SPE
      DO 131 K=1,NTAU
        X(K)=X(K)/ROSS(K)
        S(K)=S(K)/ROSS(K)
        XT(K)=XT(K)/ROSST(K)
        ST(K)=ST(K)/ROSST(K)
        XPE(K)=XPE(K)/ROSSPE(K)
        SPE(K)=SPE(K)/ROSSPE(K)
        XLOG(K)=log10(X(K))
        XT(K)=log(XT(K)/X(K))*X(K)/T(K)
        ST(K)=log(ST(K)/S(K))*S(K)/T(K)
        XPE(K)=log(XPE(K)/X(K))*X(K)/PE(K)
        SPE(K)=log(SPE(K)/S(K))*S(K)/PE(K)
C PEGUARD: tiny Pe (cold models) makes the log ratio pure roundoff;
C /PE then gives ~1e50 and NaNs the T matrix (same guard as ROSSPE).
        IF (PE(K).LT.1.0D-20) THEN
          XPE(K)=0.D0
          SPE(K)=0.D0
        END IF
        DLNX(K)=XT(K)*(TT(K)/2.3)/X(K)
131   CONTINUE
C TIME
      MS=MSA
      MSA=0
      MSOPAC=MS-MSA
C
C SOLVE TRANSPORTEQUATION WITH OLD STRATIFICATION.
      CALL TRANEQ_sph
C
      DO 132 K=1,NTAU
      IF(XT(K).LT.0.0.AND.XT(K)*(XJ(K)-BPLAN(K)).GT.X(K)*DBPL(K))
     & XT(K)=X(K)*DBPL(K)/(XJ(K)-BPLAN(K))
132   CONTINUE
      MS=MSA
      MSA=0
      MSTRAN=MS-MSA
C
C FLUX TO PRINT
      HFLUX1=4.*PI*HSURF
      HFLUX1=MAX(1.0D-99,HFLUX1)
      HFLUX2=4.*PI*HFLUX(NTAU)*(RR(NTAU)/RADIUS)**2
      FLUXME(J)=HFLUX1/PI
      GFLUX1=HFLUX1/PI*WLOS(J)**2/CLIGHT
      GFLUX2=HFLUX2/PI*WLOS(J)**2/CLIGHT
      FFLUX1=-2.5*log10(MAX(GFLUX1,1.0D-99))
      FFLUX2=-2.5*log10(MAX(GFLUX2,1.0D-99))
      spec(j,1) = wlos(j)
      spec(j,2) = hsurf
      spec(j,3) = fluxme(j)
C
C
C SUM UP RADIATIVE FLUXES
      DO 133 K=1,NTAU
      FFR(K)=FFR(K)+WLSTEP(J)*HFLUX(K)    
133   CONTINUE
C
C UPPER BOUNDARY
      DO 140 K=1,NTAU
      IF (K.GT.1) GO TO 143
      PB=XJ(1)/FJ(1)
      PC=XJ(2)/FJ(2)
      IF (TAUS(1).LT.0.1) GO TO 141
      EX=EXP(-TAUS(1))
      EX1=1.-EX
      GO TO 142
141   EX1=TAUS(1)*(1.-0.5*TAUS(1)*(1.-0.333333*TAUS(1)))
      EX=1.-EX1
142   YA=DTAUS(2)*(EX1+0.5*DTAUS(2))/(X(1)+S(1))
      YB=((1.+DTAUS(2))*(PB-SOURCE(1))+SOURCE(1)*EX)*DTAUS(2)
     & /(X(1)+S(1)+X(2)+S(2))
      XJ2(1)=DTAUS(2)+0.5*DTAUS(2)**2-YA*S(1)*FJ(1)
      XJ3(1)=-1.
      XJT2(1)=-YA*X(1)*DBPL(1)+YB*(XT(1)+ST(1))
     & -YA*(BPLAN(1)-XJ(1))/(X(1)+S(1))*(S(1)*XT(1)-X(1)*ST(1))
     & -DTAUS(2)*SOURCE(1)*EX*TAUS(1)/(X(1)+S(1))*(XT(1)+ST(1))
      XJT3(1)=YB*(XT(2)+ST(2))
      XJPE2(1)=YB*(XPE(1)+SPE(1))
     & -YA*(BPLAN(1)-XJ(1))/(X(1)+S(1))*(S(1)*XPE(1)-X(1)*SPE(1))
     & -DTAUS(2)*SOURCE(1)*EX*TAUS(1)/(X(1)+S(1))*(XPE(1)+SPE(1))
      XJPE3(1)=YB*(XPE(2)+SPE(2))
      GO TO 170
C
C INTERNAL POINTS
143   PA=PB
      PB=PC
      IF (K.EQ.JTAU) GO TO 144
      PC=XJ(K+1)/FJ(K+1)
      DTAUSK=0.5*(DTAUS(K+1)+DTAUS(K))
      XJ1(K)=1./DTAUS(K)
      XJ3(K)=1./DTAUS(K+1)
      XJ2(K)=-DTAUSK*(1.-FJ(K)*S(K)/(X(K)+S(K)))
      YA=((PB-PA)/DTAUS(K)-(PB-SOURCE(K))*0.5*DTAUS(K))
     & /(X(K)+S(K)+X(K-1)+S(K-1))
      YB=(-(PC-PB)/DTAUS(K+1)-(PB-SOURCE(K))*0.5*DTAUS(K+1))
     & /(X(K)+S(K)+X(K+1)+S(K+1))
      XJT1(K)=YA*(XT(K-1)+ST(K-1))
      XJT3(K)=YB*(XT(K+1)+ST(K+1))
      XJT2(K)=DTAUSK*X(K)/(X(K)+S(K))*DBPL(K)+(YA+YB)*(XT(K)+ST(K))
     & +DTAUSK*(BPLAN(K)-XJ(K))/(X(K)+S(K))**2*(S(K)*XT(K)-X(K)*ST(K))
      XJPE1(K)=YA*(XPE(K-1)+SPE(K-1))
      XJPE3(K)=YB*(XPE(K+1)+SPE(K+1))
      XJPE2(K)=(YA+YB)*(XPE(K)+SPE(K))
     & +DTAUSK*(BPLAN(K)-XJ(K))/(X(K)+S(K))**2*(S(K)*XPE(K)-X(K)*SPE(K))
      GO TO 170
C
C OPTICALLY THICK POINTS
144   XJ1(K)=0.
      XJ2(K)=-1.
      XJ3(K)=0.
      XJT1(K)=0.
      XJT2(K)=DBPL(K)
      XJT3(K)=0.
      XJPE1(K)=0.
      XJPE2(K)=0.
      XJPE3(K)=0.
C
C TEMPERATURE EQUATION
170   IF (K.GT.K_RADEQ) GO TO 171
      Y=WLSTEP(J)*X(K)
      IF (K.GT.2) Y=Y*((TAU(K+1)-TAU(K))*(X(K)+S(K)+X(K+1)+S(K+1))
     & +(TAU(K)-TAU(K-1))*(X(K)+S(K)+X(K-1)+S(K-1)))/(X(K)+S(K))
      RT(K)=RT(K)+Y*(XJ(K)-BPLAN(K))
      TJ2(K)=-Y*FJ(K)
      TJ1(K)=0.
      TTT(K,K)=TTT(K,K)+Y*DBPL(K)+Y*(BPLAN(K)-XJ(K))*XT(K)/X(K)
      TPE(K,K)=TPE(K,K)+Y*(BPLAN(K)-XJ(K))*XPE(K)/X(K)
      GO TO 172
171   Y=4.*WLSTEP(J)
      RT(K)=RT(K)-Y*HFLUX(K)
      XHK=0.557*(PB-PA)/DTAUS(K)
      FH=HFLUX(K)/XHK
C
C DEBUG
      IF (FH.GT.0.7.AND.FH.LT.1.4) GO TO 174
      IF (K.GT.JTAU1) GO TO 174
      NMU=MMU(K-1)
      NMU=MMU(K)
174   CONTINUE
C
      TJ1(K)=-Y*FH*0.557/DTAUS(K)
      TJ2(K)=Y*FH*0.557/DTAUS(K)
      TTT(K,K-1)=TTT(K,K-1)-Y*HFLUX(K)*(XT(K-1)+ST(K-1))
     & /(X(K)+S(K)+X(K-1)+S(K-1))
      TTT(K,K)=TTT(K,K)-Y*HFLUX(K)*(XT(K)+ST(K))
     & /(X(K)+S(K)+X(K-1)+S(K-1))
      TPE(K,K-1)=TPE(K,K-1)-Y*HFLUX(K)*(XPE(K-1)+SPE(K-1))
     & /(X(K)+S(K)+X(K-1)+S(K-1))
      TPE(K,K)=TPE(K,K)-Y*HFLUX(K)*(XPE(K)+SPE(K))
     & /(X(K)+S(K)+X(K-1)+S(K-1))
172   CONTINUE
C
C EQUATION OF RADIATIVE PRESSURE
      Y=PI4C*WLSTEP(J)
      RPR(K)=RPR(K)+Y*XK(K)
      PRJ(K)=-Y*XK(K)*FJ(K)/XJ(K)
      PRJ2(K)=PRJ(K)
CUGJ 900503: The gradient of the radiative pressure
      PPRG(K) = PI4C*WLSTEP(J)*HFLUX(K)*(X(K)+S(K))*ROSS(K) + PPRG(K)
C
C END OF TAU LOOP
140   CONTINUE

C
C ELIMINATE THIS WAVELENGTH
      IF(NEW.EQ.1) CALL ALGEBN(NTAU)
C
C TIME
      MS=MSA
      MSA=0
      MS=MS-MSA
C
C END OF WAVELENGTH LOOP
      HW1=HFLUX1*WLSTEP(J)
      FTOT=FTOT+HW1
      HW2=HFLUX2*WLSTEP(J)
      WAVEN=1.E4/WLOS(J)
      TRAD1=1.438E8/(WLOS(J)*
     #  log(1.0D+0+1.191D7*PI/HFLUX1*WAVEN**5))

150   CONTINUE
C
   
      TEFFP=TEFF*(FTOT/(FLUX*PI))**.25
      print*, "Current Teff... ", teffp
      Y=FTOT/PI
      
      DO 154 K=1,NTAU
      Y=0.
      DO 155 L=1,NTAU
155   Y=Y+TTT(K,L)
      
      IF (K.LE.K_RADEQ.AND.Y.LT.0.0) TTT(K,K)=TTT(K,K)-Y
154   CONTINUE
      DO 153 K=1,NTAU
153   FFR(K)=FFR(K)*4./FLUX*(RR(K)/RADIUS)**2

C
C TIME
      !CALL CLOCK
C
C PRINT PRESSURE EQUATION
      
      DO 161 K=1,NTAU
      KL=K
      ROSST(K)=(ROSST(K)-ROSS(K))/T(K)
      ROSSPE(K)=(ROSSPE(K)-ROSS(K))/PE(K)
C
C TAU SCALES
      IF(K.GT.1) GO TO 162

      CALL KAP5(TT(1),PPE(1),ABSK,1)
      TAU5(1)=TAU(1)*ABSK/ROSS(1)
      TAUP=TAU(1)*CROSS(1)
      YC=ABSK/ROSS(1)
      YD=CROSS(1)
      GO TO 163
162   CONTINUE
      CALL KAP5(TT(K),PPE(K),ABSK,k)
      YA=ABSK/ROSS(K)
      YB=CROSS(K)
      TAU5(K)=TAU5(K-1)+.5*(YA+YC)*(TAU(K)-TAU(K-1))
      TAUP=TAUP+.5*(YB+YD)*(TAU(K)-TAU(K-1))
      YC=YA
      YD=YB
163   CONTINUE
      ROSPE=ROSSPE(K)*PPE(K)/ROSS(K)
      ROST=ROSST(K)*TT(K)/ROSS(K)
     
161   CONTINUE
      !CALL CLOCK
900   CONTINUE

      RETURN
C
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C+DEF,D=MATRIX
C
C IN THIS SECTION WE COMPUTE MATRIX ELEMENTS FOR THE REST OF THE PROBLEM
C
C
      ENTRY MATRIX_sph
C TIME
      MSA=0
C
C ZEROSET
      
      GRAD=0.
      DO 201 I=1,NTAU
      DO 201 J=1,NTAU
      VT(I,J)=0.
      VPE(I,J)=0.
      FCT(I,J)=0.
      FCPE(I,J)=0.
      DT(I,J)=0.
      DPE(I,J)=0.
      PET(I,J)=0.
      PEPE(I,J)=0.
201   CONTINUE
C
C VFIX OPTION
      IF(VFIX.EQ.0.) GOTO 230
      DO 231 KK=2,NTAU
      K=(1+NTAU)-KK
      IF(K.LE.NOCONV) GOTO 230
231   convec_velocity(K)=MAX(convec_velocity(K+1)
     &  *EXP(-DTAULN(K+1)/VFIX),convec_velocity(K))
230   CONTINUE
C
C TAU LOOP
      DO 200 K=1,NTAU
      KL=K
C
C TERMODYNAMICAL QUANTITIES WITH PARTIAL DERIVATIVES
      K1=MAX0(1,K-1)
      TMEAN=.5*(TT(K)+TT(K1))
      PEMEAN=.5*(PPE(K)+PPE(K1))
      PRMEAN=.5*(PPR(K)+PPR(K1))
      ROSSMN=.5*(ROSS(K)+ROSS(K1))
      IF(K.GT.NOCONV) GO TO 213
C NO CONVECTION
      CALL TERMON(K,TT(K),PPE(K),PPR(K),PG,PGT,PGPE,RO,ROT,
     &                  ROPE,CP,ADIA,Q)
      RO1=RO
      PG1=PG
      PG1T=0.
      PG1PE=0.
      CPT=0.
      CPPE=0.
      ADIAT=0.
      ADIAPE=0.
      QT=0.
      QPE=0.
      GO TO 212
C CONVECTION
213   CONTINUE
      DERET=.01
      DEREP=.15
      TDELT=TMEAN*DERET
      PEDELT=PEMEAN*DEREP
      T1=TMEAN+TDELT
      PE1=PEMEAN+PEDELT
      CALL TERMON(K,T1,PEMEAN,PRMEAN,Y,YA,YB,YC,YD,YE,CP1,
     &        ADIA1,Q1)
      CALL TERMON(K,TMEAN,PE1,PRMEAN,Y,YA,YB,YC,YD,YE,CP2,
     &        ADIA2,Q2)
      CALL TERMON(K,TMEAN,PEMEAN,PRMEAN,PG1,PG1T,PG1PE,RO,
     &        ROT,ROPE,CP,ADIA,Q)
      CALL TERMON(K,TT(K),PPE(K),PPR(K),PG,PGT,PGPE,RO1,Y,
     &        YA,YB,YC,YD)   
      CPPE=(CP2-CP)/PEDELT
      ADIAPE=(ADIA2-ADIA)/PEDELT
      QPE=(Q2-Q)/PEDELT
      CPT=(CP1-CP)/TDELT
      ADIAT=(ADIA1-ADIA)/TDELT
      QT=(Q1-Q)/TDELT
212   CONTINUE
      RHO(K)=RO1
C
C DEPTH SCALE
      IF(K.EQ.1) geom_height(K)=0.
      IF(K.GT.1) geom_height(K)=geom_height(K-1)-.5*DTAULN(K)*
     & (TAU(K)/ROSS(K)/RHO(K)+TAU(K-1)/ROSS(K-1)/RHO(K-1))
      IF(TAULN(K).LT.0.0) KK0=K
C
C RADIATION PRESSURE
      RPR(K)=RPR(K)-PPR(K)
CC    PRJ IS NOW FREE
CC    PRT IS ALREADY INITIATED
CC    PRPR IS UNITY
C
C TOTAL PRESSURE
      GRVR=GRAV*(RADIUS/RR(K))**2
      GEFF(K)=GRVR
      IF (KONSG.EQ.1) GRVR=GRAV   !test for effect of varying g
      IF(K.GT.1) GO TO 202
      Y=GRVR*TAU(1)/(ROSS(1)*DLNP)
      PPTT(1)=Y*ROSST(1)/ROSS(1)
      PPPE(1)=Y*ROSSPE(1)/ROSS(1)
      GO TO 203
202   Y=GRVR*DTAULN(K)*.5
      YY=Y*TAU(K)/ROSS(K)**2
      Y=Y*TAU(K-1)/ROSS(K-1)**2
      PPPE(K)=YY*ROSSPE(K)
      PPTT(K)=YY*ROSST(K)
      PPPE(K+NTAU-1)=Y*ROSSPE(K-1)
      PPTT(K+NTAU-1)=Y*ROSST(K-1)
203   CONTINUE
C
C CONVECTION EFFICIENCY GAMMA
      HSCALE=(PG1+PRMEAN)/GRVR/RO
      OMEGA=PALFA*HSCALE*RO*ROSSMN
      IF(PALFA.EQ.0.) OMEGA=HSCALE*RO*ROSSMN
      Y=PY*OMEGA**2
      YY=(Y-1.)/(Y+1.)
      THETA=OMEGA/(1.+Y)
      GAMMA=-CP*RO/(8.*STEFAN*TMEAN**3*THETA)
CC    GGG IS UNITY
      GV(K)=GAMMA
      IF(PBETA.GT.0.) convec_velocity(K)=MIN(convec_velocity(K),
     &  SQRT(0.5*PP(K)/PBETA/RO))
      convec_efficiency(K)=-GAMMA*convec_velocity(K)
      ROSPEM=.5*(ROSSPE(K)+ROSSPE(K1))
      ROSSTM=.5*(ROSST(K)+ROSST(K1))
      GPE(K)=-convec_efficiency(K)*(CPPE/CP+ROPE/RO+YY
     &  *(ROSPEM/ROSSMN+PG1PE/PG1))
      GT(K)=-convec_efficiency(K)*(CPT/CP+ROT/RO-3./TMEAN+YY
     &  *(ROSSTM/ROSSMN+PG1T/PG1))
CC    RG IS ZERO
C
C GRADIENT DIFFERENCE

      IF(K.LE.NOCONV) GO TO 206
      DELP=PP(K)-PP(K-1)
      DELT=TT(K)-TT(K-1)
      PM=PP(K)+PP(K-1)
      TM=TT(K)+TT(K-1)
      Y=1.+convec_efficiency(K)
      YY=-convec_efficiency(K)/Y
      GRAD=log(TT(K)/TT(K-1))/log(PP(K)/PP(K-1))
      NEWV=convec_grad_excess(K).GT.0..AND.convec_velocity(K).EQ.0.
     &  .AND.PALFA.GT.0..AND.K.GT.2
      IF(.NOT.NEWV) GO TO 263
      convec_velocity(K)=SQRT(GRVR*HSCALE*Q*PALFA**2
     &  *convec_grad_excess(K)/PNY)
      
      GO TO 203
263   CONTINUE
      NEWV=GRAD.GE.ADIA.AND.convec_velocity(K).EQ.0..AND.PALFA.GT.0.
     &  .AND.K.GT.2
      IF(.NOT.NEWV) GO TO 204
      convec_velocity(K)=VVMLT(GRAD-ADIA,GRVR*HSCALE*Q*PALFA**2/PNY,
     &  GAMMA**2)
      
      GO TO 203
204   CONTINUE
      YYY=GRAD-ADIA
C DDD IS UNITY
C ******* NEXT STATEMENT FIXES T80G4M0 BUT NOT TESTED FOR ALL MODELS
      IF(convec_grad_excess(K).EQ.0.
     &  .AND.convec_velocity(K).GT.0.) convec_grad_excess(K)=-YY*YYY
      RD(K)=-YY*YYY-convec_grad_excess(K)
      DG(K)=-YYY/Y**2
      DT(K,K)=YY*(GRAD*(1./DELT-1./TM)-.5*ADIAT)
      DT(K,K-1)=YY*(GRAD*(-1./DELT-1./TM)-.5*ADIAT)
      DP(K)=YY*GRAD*(1./PM-1./DELP)
      DP(K+NTAU-1)=YY*GRAD*(1./PM+1./DELP)
      DPE(K,K)=-.5*YY*ADIAPE
      DPE(K,K-1)=-.5*YY*ADIAPE
      GO TO 205
206   convec_grad_excess(K)=0.
      RD(K)=0.
      DG(K)=0.
      DP(K)=0.
      DP(K+NTAU-1)=0.
C NOCONV_FULLOFF_FIX (2026-11-30, scope-corrected 2026-12-01): this
C branch zeroed the D-equation outputs but never
C convec_velocity/convec_flux/convec_efficiency themselves
C -- those only reset via the hysteresis check below (K>NOCONV branch,
C never reached here). Harmless to leave stale when NOCONV is a normal
C value (layers 1..NOCONV sit above the convective zone and
C convec_velocity/convec_flux/convec_efficiency
C are already ~0 there), but when NOCONV>=NTAU -- the whole atmosphere
C -- those stale inherited values from a convection-active restart
C archive never get reset at all. Gate strictly to that regime: an
C earlier unconditional version of this fix changed normal-NOCONV
C decks' behavior too (e.g. NOCONV=16 cloud-free restarts stopped
C reconverging) because it zeroed layers that depend on their
C inherited convec_velocity/convec_flux/convec_efficiency even when not
C truly convection-free.
      IF (NOCONV.GE.NTAU) THEN
       convec_velocity(K)=0.D0
       convec_flux(K)=0.D0
       convec_efficiency(K)=0.D0
      ENDIF
205   CONTINUE
C
C VFIX OPTION
      IF(VFIX.EQ.0.) GOTO 280
      Y=0.
      IF(K.GT.NOCONV) Y=-convec_velocity(K)
      GOTO 207
280   CONTINUE
C
C CONVECTIVE VELOCITY
CC    VVV IS UNITY
      Y=0.
      IF(convec_grad_excess(K).LE.0.) GOTO 207
      Y=-SQRT(GRVR*HSCALE*Q*PALFA**2*convec_grad_excess(K)/PNY)
      VD(K)=Y*.5/convec_grad_excess(K)
      IF(-Y.GT.2.*convec_velocity(K)) VD(K)=VD(K)*2.
      VT(K,K)=.25*Y*(QT/Q+PGT/PG-ROT/RO)
      VT(K,K-1)=VT(K,K)
      VPE(K,K)=.25*Y*(QPE/Q+PGPE/PG-ROPE/RO)
      VPE(K,K-1)=VPE(K,K)
      GO TO 208
207   VD(K)=0.
208   CONTINUE
      RV(K)=-Y-convec_velocity(K)
C
C TURBULENT PRESSURE.
CC    PTPT IS UNITY
      Y=-PBETA*convec_velocity(K)**2
      PPT(K)=-RO*Y
      PTT(K)=Y*ROT
      PTPE(K)=Y*ROPE
      PTV(K)=-PBETA*2.*convec_velocity(K)*RO
C
C CONVECTIVE FLUX
      Y=-CP*RO*PALFA*TMEAN/2./PI
CC    FCFC IS UNITY
      YY=Y*convec_velocity(K)*convec_grad_excess(K)
      RFC(K)=-YY-convec_flux(K)
      FCD(K)=Y*convec_velocity(K)
      FCV(K)=Y*convec_grad_excess(K)
      IF(K.LE.NOCONV) GO TO 217
      FCT(K,K)=.5*YY*(CPT/CP+ROT/RO+1./TMEAN)
      FCT(K,K-1)=FCT(K,K)
      FCPE(K,K)=.5*YY*(CPPE/CP+ROPE/RO)
      FCPE(K,K-1)=FCPE(K,K)
217   CONTINUE
C
C ELECTRON PRESSURE
209   RPE(K)=PP(K)-PG-PPR(K)
      PET(K,K)=PGT
      PEPE(K,K)=PGPE
CC    PEPR=PEPT=1.  PEP=-1.
210   CONTINUE
C
C TEMPERATURE
CC    TTT IS ALREADY INITIATED
      IF(K.GT.MAX(K_RADEQ,1)) GO TO 261
C STRMGREN CONDITION
      
      RT(K)=RT(K)+(convec_flux(K+1)-convec_flux(K))
      GO TO 262
261   CONTINUE
C FLUXCONSTANCY
      RT(K)=RT(K)+FLUX*(RADIUS/RR(K))**2-convec_flux(K)
262   CONTINUE
C
C END OF TAU LOOP
      PGT=PGT*TT(K)/PG
      PGPE=PGPE*PPE(K)/PG
      
200   CONTINUE
C
C SUBTRACT CENTERED TURBULENT PRESSURE
      DO 216 K=2,NTAU
      K1=MIN0(K+1,NTAU)
216   RPE(K)=RPE(K)-.5*(PPT(K)+PPT(K1))
C
C SUBTRACT geom_height(TAU=1) FROM geom_height
      KK0 = MAX(1,KK0)
      ZZ0=geom_height(KK0)
      DO 283 K=1,NTAU
283   geom_height(K)=geom_height(K)-ZZ0
C
C TIME

C SAVE convec_grad_excess-MATRICES
      DO 270 K=1,NTAU
      DPS(K)=DP(K)
      DPES(K)=DPE(K,K)
      DTS(K)=DT(K,K)
      D(K)=RD(K)
      IF(K.EQ.1) GO TO 270
      DPS(K+NTAU-1)=DP(K+NTAU-1)
      DPES(K+NTAU-1)=DPE(K,K-1)
      DTS(K+NTAU-1)=DT(K,K-1)
270   CONTINUE
C
C+DEF,D=ELIMIN
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C
C GAUSS ELIMINATION TO UPPER TRIANGULAR FORM.
C
C TIME
      !CALL CLOCK
C
C RADIATION PRESSURE
      RP(1)=RP(1)+RPR(1)
      DO 320 I=2,NTAU
      RPE(I)=RPE(I)-RPR(I)
      DO 301 J=1,NTAU
      PET(I,J)=PET(I,J)-PRT(I,J)
301   CONTINUE
C
C TURBULENT PRESSURE
      PET(I,I)=PET(I,I)-PTT(I)
      PEPE(I,I)=PEPE(I,I)-PTPE(I)
310   CONTINUE
C
C CONVECTIVE EFFICIENCY
      DT(I,I)=DT(I,I)-.5*DG(I)*GT(I)
      DT(I,I-1)=DT(I,I-1)-.5*DG(I)*GT(I)
      DPE(I,I)=DPE(I,I)-.5*DG(I)*GPE(I)
      DPE(I,I-1)=DPE(I,I-1)-.5*DG(I)*GPE(I)
      DV(I)=-DG(I)*GV(I)
C
C TOTAL PRESSURE
      DPI=-DP(I+NTAU-1)
      DPE(I,I-1)=DPE(I,I-1)-DPI*PPPE(I+NTAU-1)
      DT(I,I-1)=DT(I,I-1)-DPI*PPTT(I+NTAU-1)
      DPE(I,I)=DPE(I,I)-DPI*PPPE(I)
      DT(I,I)=DT(I,I)-DPI*PPTT(I)
      RD(I)=RD(I)-DPI*RP(I)
      DP(I)=DP(I)-DPI
320   CONTINUE
C
      RPI=0.
      DV(1)=0.
      DO 321 I=1,NTAU
C WE HAVE THE MATRICES       PPP       PPPE  PPTT
C AND                        PEPP      PEPE  PET
C WE WANT TO SUBTRACT FROM PEPE AND PET THE PRODUCTS OF PEPP*PPP-INVERS WITH
C PPPE AND PET RESPECTIVELY. PPP IS BIDIAGONAL WITH UNITY ON THE DIAGONAL AND
C MINUS UNITY ON THE SUBDIAGONAL. ITS INVERS IS A MATRIX WITH UNITY EVERYWHERE
C UNDER AND ON THE DIAGONAL. PEPP IS MINUS UNITY. THUS THE PRODUCT OF PEPP*PPP-
C INVERS WITH PPPE IS MATRIX OF THE FOLLOWING TYPE. IN EVERY COLUMN EACH
C ELEMENT IS THE SUM OF ALL ELEMENTS ABOVE THAT POINT (AND INCLUDING) IN THE
C PPPE MATRIX. SIMILARILY FOR THE PPTT-MATRIX.
      RPI=RPI+RP(I)
      RPE(I)=RPE(I)+RPI
      RD(I)=RD(I)-DP(I)*RPI
      Y=PPPE(I)
      YY=PPTT(I)
      YY=YY+PRT(1,I)
      JMIN=MAX0(I,1)
      DO 321 J=JMIN,NTAU
      IF(J.NE.I+1) GO TO 322
      Y=Y+PPPE(I+NTAU)
      YY=YY+PPTT(I+NTAU)
322   CONTINUE
      PEPE(J,I)=PEPE(J,I)+Y
      PET(J,I)=PET(J,I)+YY
      DPE(J,I)=DPE(J,I)-DP(J)*Y
      DT(J,I)=DT(J,I)-DP(J)*YY
321   CONTINUE
C
C GRADIENT DIFFERENCE
      DO 350 I=2,NTAU
      DVI=DV(I)
      VDI=VD(I)
      FCDI=FCD(I)
      RFC(I)=RFC(I)-FCDI*RD(I)
      RV(I)=RV(I)-VDI*RD(I)
      VVVI=MAX(0.5D+0,1.0D+0-VDI*DVI)
      FCV(I)=FCV(I)-FCDI*DVI
      DO 340 J=1,NTAU
      VT(I,J)=VT(I,J)-VDI*DT(I,J)
      VPE(I,J)=VPE(I,J)-VDI*DPE(I,J)
      FCT(I,J)=FCT(I,J)-FCDI*DT(I,J)
      FCPE(I,J)=FCPE(I,J)-FCDI*DPE(I,J)
340   CONTINUE
C
C TURBULENT VELOCITY
      PEVI=-PTV(I)
      RV(I)=RV(I)/VVVI
      FCVI=FCV(I)
      RFC(I)=RFC(I)-FCVI*RV(I)
      RPE(I)=RPE(I)-PEVI*RV(I)
      DO 350 J=1,NTAU
      VT(I,J)=VT(I,J)/VVVI
      VPE(I,J)=VPE(I,J)/VVVI
      FCT(I,J)=FCT(I,J)-FCVI*VT(I,J)
      FCPE(I,J)=FCPE(I,J)-FCVI*VPE(I,J)
      PET(I,J)=PET(I,J)-PEVI*VT(I,J)
      PEPE(I,J)=PEPE(I,J)-PEVI*VPE(I,J)
350   CONTINUE
C
C TIME
      !CALL CLOCK
C
C CONVECTIVE FLUX
      DO 360 I=1,NTAU
      RT(I)=RT(I)-RFC(I)
      DO 361 J=1,NTAU
      TTT(I,J)=TTT(I,J)-FCT(I,J)
      TPE(I,J)=TPE(I,J)-FCPE(I,J)
361   CONTINUE
      IF(I.GT.MAX(K_RADEQ,1)) GO TO 360
      RT(I)=RT(I)+RFC(I+1)
      DO 362 J=1,NTAU
      TTT(I,J)=TTT(I,J)+FCT(I+1,J)
      TPE(I,J)=TPE(I,J)+FCPE(I+1,J)
362   CONTINUE
360   CONTINUE
C
C ELECTRON PRESSURE
      CALL MATINV(PEPE,NTAU)
      CALL MULT(PET,PEPE,PET,SCRATC,NTAU,NTAU)
      CALL MULT(RPE,PEPE,RPE,SCRATC,NTAU,1)
      DO 374 I=1,NTAU
      DO 374 J=1,NTAU
      SUMA=0.
      DO 375 L=1,NTAU
      SUMA=SUMA+TPE(I,L)*PET(L,J)
375   CONTINUE
      TTT(I,J)=TTT(I,J)-SUMA
      RT(I)=RT(I)-TPE(I,J)*RPE(J)
374   CONTINUE
C
C TIME
      !CALL CLOCK
C
C
CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC
C
C BACKSUBSTITUTION IN GAUSS ELIMINATION SCHEME.
C
C INITIATE
      CALL MATINV(TTT,NTAU)
      DO 400 I=1,NTAU
      PE(I)=RPE(I)
      FC(I)=RFC(I)
      V(I)=RV(I)
      PT(I)=0.
      PR(I)=RPR(I)
      P(I)=RP(I)
C
C SOLVE FOR TEMPERATURE CORRECTION
      T(I)=0.
      DO 400 J=1,NTAU
      T(I)=T(I)+TTT(I,J)*RT(J)
400   CONTINUE
C---
      t_corr_max=ABS(T(1))
      DO 405 I=2,NTAU
 405  t_corr_max=MAX(t_corr_max,ABS(T(I)))
      IF(t_corr_max.LE. tconv)  ITSTOP=.TRUE.
      inquire(file="tcormx.dat", exist=exist)
      if (exist) then
      open(unit=987,file= 'tcormx.dat',status='replace')
      write(987, *) t_corr_max_signed
      close(987)
      else 
      open(unit=987,file= 'tcormx.dat',status='new')
      write(987, *) t_corr_max_signed
      close(987)
      end if
406   FORMAT(' Max corr. to T wanted was',F6.1,' K for iteration',I2)
C
C CHECK T CORR
C
      IF(KORT.LE.0) GO TO 412 !no limiting in temperature correction
C
C LIMITING T CORRECTION TO ONE TENTH OF THE LOCAL TEMPERATURE
C

      IF(KORT.EQ.1) THEN
      DO 401 I=1,NTAU
      T(I)=T(I)/SQRT(1.+25.*(T(I)/TT(I))**2)
401   CONTINUE
      t_corr_max=ABS(T(1))
      DO 407 I=2,NTAU
      PM = SIGN(1.0D0,T(I))
 407  t_corr_max=MAX(t_corr_max,ABS(T(I)))
      PRINT4061, t_corr_max
4061  FORMAT(' Max corr. to T wanted for kort=1 was',F6.1)
      END IF
C
      IF(KORT.LE.1) GO TO 412 !no temperature inversion fix in corr
C
C Make sure correction doesnt impose a temperature inversion 
C (UGJ/900614)
C
      if(kort.eq.2) then
      DO 402 I=2,NTAU
       IF (TT(I)+T(I).LE.TT(I-1)+T(I-1)) THEN
         IF (I.EQ.2) THEN
           T(I)=TT(I-1)+T(I-1)-TT(I)+2.
          ELSE
           T(I)=1.1*(TT(I-1)+T(I-1))-0.1*(TT(I-2)+T(I-2))-TT(I)
         END IF
       END IF

 402  CONTINUE
      
C
C
C Avoid growing oscillations in temperature correction
C (UGJ/900614)
C
C
      IF (NFIRST.eq.0) THEN
         DO 403 I=1,NTAU
403      TLAST(I)=T(I)
         NFIRST=1
      END IF
      DO 404 I=1,NTAU
      TAVDIF=0.
      IA(1)=MAX(1,I-2)
      IA(2)=MAX(2,I-1)
      IA(3)=MAX(3,I)
      IA(4)=MIN(MAX(4,I+1),NTAU)
      IA(5)=MIN(MAX(5,I+2),NTAU)
      DO 409 KIA=1,5
409   TAVDIF=TAVDIF+ABS( T(IA(KIA)) )
      TVD(I)=TAVDIF*0.2
      IF( T(I)/TLAST(I).LE.-1.0 .AND. ABS(T(I)).GT.TAVDIF ) THEN
        T(I)=-TLAST(I)
      END IF
404   CONTINUE
      endif
C
C
C
C Damp oscillations in temperature correction
C (UGJ/900719)
C
C407   CONTINUE
C

      IF (KORT.EQ.4.AND.IT.GE.4  .OR. KORT.EQ.5) THEN
C DAMP PERIOD-2 LIMIT CYCLES: A SIGN FLIP OF THE SIGNED MAX WANTED
C CORRECTION BETWEEN CONSECUTIVE ITERATIONS MEANS THE APPLIED STEP
C OVERSHOOTS THE EQUILIBRIUM (CYCLE AMPLITUDE SCALES WITH STEP SIZE).
C HALVE THE WORKING STEP (FLOOR TCONV); RECOVER X1.2 (CAP TDIFF)
C WHILE THE SIGN PERSISTS. step_max/twant_prev PERSIST VIA -save.
      twant_max=T(1)
      DO 4012 I=2,NTAU
      IF (ABS(T(I)).GT.ABS(twant_max)) twant_max=T(I)
4012  CONTINUE
      IF (.NOT. step_max_set) THEN
        step_max=TDIFF
        twant_prev=0.
        step_max_set=.true.
      ENDIF
      IF (twant_prev.NE.0. .AND. twant_max*twant_prev.LT.0.) THEN
        step_max=MAX(0.5D0*step_max,0.01D0*TCONV)
      ELSE
        step_max=MIN(1.2D0*step_max,TDIFF)
      END IF
      twant_prev=twant_max
      t_step_bound = step_max
      DO 4011 I=1,NTAU
      if (abs(T(I)).GT.abs(t_step_bound))
     - T(I)=t_step_bound*t(i)/abs(t(i))
4011  CONTINUE
C
      t_corr_max=ABS(T(1))
      DO 4071 I=2,NTAU
      PM = SIGN(1.0D0,T(I))
      t_corr_max=MAX(t_corr_max,ABS(T(I)))
4071  t_corr_max_signed=PM*t_corr_max
      PRINT408, t_corr_max,KORT
      

408   FORMAT(' Maximum correction applied was',F6.1,
     *     ' for applied kort =',I2)
      END IF

C
C Limit temperature correction to TDIFF
C (AB/950519)
C      
      t_step_bound = TDIFF
      DO  I=1,NTAU
      IF (ABS(T(I)).GT.ABS(t_step_bound)) 
     -     T(I)=t_step_bound*T(I)/ABS(T(I))
      end do
      
C 
C
412   continue
C
      t_corr_max=ABS(T(1))
      DO 414 I=2,NTAU
414   t_corr_max=MAX(t_corr_max,ABS(T(I)))
415   FORMAT(' Max corr. applied to T was',F6.1,' K for iteration ',I3)
C
C
      DO 4081 I=1,NTAU
4081   TLAST(I)=T(I)
C
C SUBTRACT TEMPERATURE
      DO 410 I=1,NTAU
      PT(I)=PT(I)-PTT(I)*T(I)
      P(I)=P(I)-PPTT(I)*T(I)
      IF(I.GT.1) P(I)=P(I)-PPTT(I+NTAU-1)*T(I-1)
      DO 410 J=1,NTAU
      V(I)=V(I)-VT(I,J)*T(J)
      PE(I)=PE(I)-PET(I,J)*T(J)
      FC(I)=FC(I)-FCT(I,J)*T(J)
      PR(I)=PR(I)-PRT(I,J)*T(J)
410   CONTINUE
C
C SUBTRACT ELECTRON PRESSURE
      DO 420 I=1,NTAU
      PT(I)=PT(I)-PTPE(I)*PE(I)
      P(I)=P(I)-PPPE(I)*PE(I)
      IF(I.GT.1) P(I)=P(I)-PPPE(I+NTAU-1)*PE(I-1)
      DO 420 J=1,NTAU
      V(I)=V(I)-VPE(I,J)*PE(J)
      FC(I)=FC(I)-FCPE(I,J)*PE(J)
420   CONTINUE
C
C TOTAL PRESSURE
      P(1)=P(1)+PR(1)-RPR(1)
      DO 425 I=2,NTAU
      P(I)=P(I)+P(I-1)
425   CONTINUE
C
C SUBTRACT VELOCITY
      DO 430 I=1,NTAU
      PT(I)=PT(I)-PTV(I)*V(I)
430   CONTINUE
C

      DO 440 I=1,NTAU
C
C SOLVE FOR CONVECTIVE EFFICIENCY AND GRADIENT DIFFERENCE
      I1=MAX0(I-1,1)
      GI=-.5*(GT(I)*(T(I)+T(I1))+GPE(I)*(PE(I)+PE(I1)))-GV(I)*V(I)
      convec_efficiency(I)=convec_efficiency(I)+GI
      D(I)=D(I)-DG(I)*GI-DPS(I)*P(I)-DPES(I)*PE(I)-DTS(I)*T(I)
      IF(I.GT.1) D(I)=D(I)-DPS(I+NTAU-1)*P(I-1)-DPES(I+NTAU-1)
     &*PE(I-1)-DTS(I+NTAU-1)*T(I-1)
      
440   CONTINUE
C
C TIME
      !CALL CLOCK
C
C APPLY CORRECTIONS
      IPRESS=0
      DO 450 I=1,NTAU
      TT(I)=TT(I)+T(I)
      convec_velocity(I)=MAX(convec_velocity(I)+V(I),0.0D+0)
      convec_flux(I)=convec_flux(I)+FC(I)
      PPT(I)=MAX(PPT(I)+PT(I),0.0D+0)
      PPT(I)=MIN(PPT(I),0.5*PP(I))
      PPR(I)=PPR(I)+PR(I)
      convec_grad_excess(I)=convec_grad_excess(I)+D(I)
C
C IF TOO VIOLENT CHANGES TO PPE OR PP, SET IPRESS FOR AN EXTRA
C PRESSURE INTEGRATION AFTER CORRECTIONS HAVE BEEN APPLIED.
      IF(ABS(P(I)/PP(I)).LT.0.5.AND.ABS(PE(I)/PPE(I)).LT.0.5) GOTO 451
      IPRESS=1
      GOTO 450
C
451   PPE(I)=PPE(I)+PE(I)
      PP(I)=PP(I)+P(I)
450   CONTINUE
C
C WE MUST NOT USE TRYCK TOWARDS THE END OF ITERATIONS, BECAUSE ROSS(K)
C IS DEFINED BY OPAC CALLS, RATHER THAN ROSSOP CALLS.
      IF(IPRESS.EQ.1) CALL TRYCK_sph
C
C PRINT PRESENT STATE OF THE ATMOSPHERE
*************************************************************************
      ENTRY PRESNT_sph
*
      IF(.NOT.PFE) RETURN
      INORD=IEDIT+10*IVERS
      FNORD=.1*INORD
      
      I=0
      Y=0.
      TT0=(TAU(2)*TT(1)-TAU(1)*TT(2))/(TAU(2)-TAU(1))
      
C
C TIME
      RETURN
C
C FORMATS
45    FORMAT(' TIME',I6,' MSEC')
48    FORMAT('1SCMARCS',F5.1,5X,'SOLVE/SPH(53)  7-NOV-80',5X,
     & '.....................................ITERATION',I3,
     & 5X,6A4/)
49    FORMAT(13('1234567890'),'123')
50    FORMAT(4(/2X,1P10E13.5))
51    FORMAT(I3,1P10E12.4,I4)
52    FORMAT(T7,'TAU',T19,'PRAD',T31,'PTURB',T43,'PTOT',T55,'GAMMA',
     *T67,'DELTA',T79,'VCONV',T91,'FCONV',T103,'PE',T115,'TEMP')
53    FORMAT(' STATE OF MODEL ATMOSPHERE')
54    FORMAT(' *=R.H. SIDES     *',23X,'*',23X,'*',
     ,11X,'*',11X,'*',11X,'*',11X,'*')
55    FORMAT(6X,'TAU',9X,'HSCALE',6X,'ADIA',8X,'GRAD',8X,'CP',10X,
     *'Q',11X,'PG',10X,'RO',10X,'PGPE',8X,'PGT')
56    FORMAT(' CORRECTIONS')
57    FORMAT(' THERMODYNAMICALS')
58    FORMAT(I4,F9.1,F8.1,1P2E10.3,0PF6.3,1PE10.3,0PF8.3,
     * F7.0,4F5.1,1PE10.3,2(0PF6.1),2I4,F6.3)
59    FORMAT('   J',4X,'WAVEL',2X,'WEIGHT',2X,'F(WAVEL)',3X,
     * 'CONTRIB',1X,'WAVEN',2X,'F(WAVEN)',4X,'MAGN',2X,'TRAD',3X,
     * 'X01',2X,'X25',2X,'S01',2X,'S25',3X,'CONTRIB',2X,
     * 'DX01  DX25 OPAC TRAN ALGB')
60    FORMAT('0SAVED VALUES FROM LOGICAL UNIT',I3)
61    FORMAT(' STARTING VALUES, QTEMP=',F5.2)
62    FORMAT(' PRESSURE EQUATION')
63    FORMAT(6X,'TAU',9X,'PTAU',8X,'ROSS',8X,'ROSSPE',6X,'ROSST',7X,
     &'KAP5',8X,'ROSSP',7X,'TAU5',8X,'TAUP',8X,'RADIUS')
64    FORMAT(' K=',I2,4X,'NEW V =',1PE10.3)
65    FORMAT('0TOTAL FLUX=',1PE11.4,' ERGS/CM**2/S    FLUX/PI=',1PE11.4,
     & ' ERGS/CM**2/S    TEFF=',0PF6.0,' K')
67    FORMAT(1X,10F7.1)
68    FORMAT(' ITERATION',I3,'     COMPUTED CORRECTION')
69    FORMAT(' ITERATION',I3,'     APPLIED  CORRECTION')
      END
C
      SUBROUTINE TRANEQ_sph
      implicit real*8 (a-h,o-z)
C
C TRANEQ SOLVES THE TRANSFER EQUATION INCLUDING CONTINUUM SCATTERING.
C FEATURES:
C
C 1. CANNONS PERTURBATION TECHNIQUE IS USED ON THE ANGULAR QUADRATURE.
C    THE BASIC IDEA IN THIS TECHNIQUE IS TO REPLACE THE INVERSION OF
C    A COMPLICATED (MMU ORDER) OPERATOR WITH THE INVERSION OF A SIMPLE
C    OPERATOR (ONE POINT=EDDINGTON APPROXIMATION), PLUS ITERATION ON
C    THE ERROR.
C 2. A TRICK DUE TO ROBERT STEIN (PRIV. COMM., 1979) IS USED TO
C    ELIMINATE THE NEED FOR DOUBLE PRECISION STORAGE OF THE MATRIX
C    ELEMENTS. THE IDEA IS TO STORE THE (SMALL) SUM OF THE THREE
C    MATRIX ELEMENTS ON A ROW, INSTEAD OF THE (LARGE) DIAGONAL ELE-
C    MENT.
C 3. THE SOLUTION IS A CUBIC SPLINE, RATHER THAN A PIECE-WISE
C    QUADRATIC FUNCTION. THIS IS ACCOMPLISHED WITH THE CORRECTION
C    TERMS AD AND BD IN SUBROUTINE TRANFR.
C 4. A BOUNDARY CONDITION WHICH INCLUDES AN ESTIMATED INFALLING
C    RADIATION MAKES THE SOLUTION GOOD ALSO FOR VALUES OF X+S
C    LARGE COMPARED WITH 1./TAU(1). A LOGARITHMIC TAU-SCALE
C    SHOULD BE USED.
C
C THIS VERSION OF TRANEQ IS COMPATIBLE WITH PREVIOUS TRANEQS.
C 79.06.21 *NORD*
C
      include 'parameter.inc'
C
      PARAMETER (ITMAX=12)
      COMMON /CTRAN/X(NDP),S(NDP),BPLAN(NDP),XJ(NDP),XH(NDP),XK(NDP)
     & ,FJ(NDP),SOURCE(NDP),TAUS(NDP),DTAUS(NDP),JTAU0,JTAU1,ISCAT
      COMMON /TAUC/TAU(NDP),DTAULN(NDP),JTAU   
      COMMON /ROSSC/ROSS(NDP),CDUMM(NDP) 
      COMMON /RHOC/RHO(NDP)
      COMMON /SPACE2/ERROR(NDP),FACT(NDP),DSO(NDP),
     &  P(NDP),DUM(NDP,3),
     &  SP1(NDP,NRAYS),SP2(NDP,NRAYS),SP3(NDP,NRAYS),AD(NDP,NRAYS),
     &  BD(NDP,NRAYS),EX(NRAYS),
     &  PIMPAC(NRAYS),
     &  TAUT(NDP),DTAUT(NDP),
     &  PFEAU(NRAYS,NDP),XMU(NRAYS,NDP),MMU(NDP),KIMPAC(NRAYS),NIMPAC
      COMMON /CSPHER/DIFLOG,RADIUS,RR(NDP),NCORE 
      COMMON /TRDBUG/IDEBUG
      LOGICAL DEBUG
      DIMENSION A(ITMAX)
      DATA DEBUG/.FALSE./
C
C INITIATE, XJ IS SET TO THE DIFFUSION LIMIT VALUE
109   IDEBUG=0
      DO 100 K=1,JTAU
      IF (K.GT.1) GO TO 101
      DTAUB=(TAU(2)-TAU(1))*0.5*(X(2)+S(2)+X(1)+S(1))
      DBPLB=(BPLAN(2)-BPLAN(1))/DTAUB
      D2BPL=0.
      GO TO 102
101   IF (K.EQ.JTAU) GO TO 102
      DTAUA=DTAUB
      DTAUB=(TAU(K+1)-TAU(K))*0.5*(X(K)+S(K)+X(K+1)+S(K+1))
      DBPLA=DBPLB
      DBPLB=(BPLAN(K+1)-BPLAN(K))/DTAUB
      DTAUC=0.5*(DTAUA+DTAUB)
      D2BPL=(DBPLB-DBPLA)/DTAUC
102   XH(K)=D2BPL
      XJ(K)=BPLAN(K)+0.333333*(X(K)+S(K))/X(K)*D2BPL
      XK(K)=0.333333*BPLAN(K)+(0.2+0.111111*S(K)/X(K))*D2BPL
      FJ(K)=1.
100   SOURCE(K)=BPLAN(K)

C CALCULATE THE MATRIX ELEMENTS
      CALL TRRAYS_sph
      CALL TRANFR_sph
      CALL FORMAL_sph
      NIMP1=NIMPAC+1
      IF (IDEBUG.GT.1) GO TO 150
C
C ITERATION LOOP
      DO 110 IT=1,ITMAX
110   A(IT)=0.
      DO 140 IT=1,ITMAX
      ITM=IT
C
C SOLVE THE CONTINUUM SCATTERING PROBLEM IN THE EDDINGTON APPROXIMATION
      CALL TRANSC_sph
      CALL SCATTR_sph
C
C CORRECTION TO THE SOURCE FUNCTION
      DO 120 K=1,JTAU1
      P(K)=ERROR(K)+P(K)*FJ(K)*S(K)/(X(K)+S(K))
      A(IT)=MAX(A(IT),ABS(P(K)/SOURCE(K)))
120   CONTINUE
C
C CHECK ERROR IN SOURCE FUNCTION
      IF (A(IT).LT.0.001) GO TO 141
      DO 130 K=1,JTAU1
130   SOURCE(K)=SOURCE(K)+P(K)
C
C SOLVE THE TRANSFER EQUATION WITH GIVEN SOURCE FUNCTION
      CALL FORMAL_sph
      NTAU=KIMPAC(ISCAT)
C
C NOTE THAT FJ() SHOULD ONLY BE PICKED UP ABOVE JTAU0.  THE ISCAT
C BECOMES TO INCLINED BELOW JTAU0.
      DO 131 K=1,JTAU0
131   FJ(K)=XJ(K)/PFEAU(ISCAT,K)

132   FORMAT(' XJ,SO,ERR,FJ,PF='/(/4(1X,1P,10E12.4/)))
      IF (IDEBUG.GT.1) GO TO 150
C
C END OF ITERATION LOOP
140   CONTINUE
C
C NOT CONVERGED
      IDEBUG=1
C
C CONVERGED, IF IN FIRST ITERATION, HAVE TO CALCULATE FJ().
141   IF (ITM.GT.1) GO TO 143
      NTAU=KIMPAC(ISCAT)
      DO 144 K=1,NTAU
144   FJ(K)=XJ(K)/PFEAU(ISCAT,K)
143   CONTINUE
C
C CALCULATE MOMENTS, AND CHECK DEBUG CONTROL
C
      CALL TRMOM_sph

      IF (DEBUG.AND.IDEBUG.GT.1) STOP ' stop in traneq_sph at 150 '
150   continue
      IF (DEBUG.AND.IDEBUG.EQ.1) IDEBUG=0
      DEBUG=IDEBUG.GT.1
      IF (DEBUG) GO TO 109
C
      RETURN
      END
C
      SUBROUTINE TRANFR_sph
      implicit real*8 (a-h,o-z)
C
C FORMAL SOLVES THE TRANSFER EQUATION WITH GIVEN SOURCE FUNCTION 'SOURCE'.
C 'ERROR' IS THE RESULTING ERROR IN THE DEFINITION OF THE CONTINUUM
C SCATTERING SOURCE FUNCTION. TRANSFR CALCULATES THE MATRIX ELEMENTS
C OF THE PROBLEM. INTENSITIES AT TAU=0 ARE RETURNED IN /CSURF/.
C 80.08.05 *NORD*
C
      include 'parameter.inc'
C
      COMMON /CTRAN/X(NDP),S(NDP),BPLAN(NDP),XJ(NDP),XH(NDP),XK(NDP),
     &  FJ(NDP),SOURCE(NDP),TAUS(NDP),DTAUS(NDP),JTAU0,JTAU1,ISCAT
      COMMON /TAUC/TAU(NDP),DTAULN(NDP),JTAU
      COMMON /SPACE2/ERROR(NDP),FACT(NDP),DSO(NDP),
     &  P(NDP),DUM(NDP,3),
     &  SP1(NDP,NRAYS),SP2(NDP,NRAYS),SP3(NDP,NRAYS),AD(NDP,NRAYS),
     &  BD(NDP,NRAYS),EX(NRAYS),
     &  PIMPAC(NRAYS),
     &  TAUT(NDP),DTAUT(NDP),
     &  PFEAU(NRAYS,NDP),XMU(NRAYS,NDP),MMU(NDP),KIMPAC(NRAYS),NIMPAC
      COMMON /CSPHER/DIFLOG,RADIUS,RR(NDP),NCORE 
      COMMON /CSURF/HSURF,YSURF(NRAYS)
      COMMON /ROSSC/ROSS(NDP),CDUMM(NDP) /RHOC/RHO(NDP)
      COMMON /TRDBUG/IDEBUG
C
      DIMENSION FUN(NRAYS),DER(NRAYS*2),DMU(NRAYS+1)
      DIMENSION TAULOG(NDP)
C
C MU LOOP
      DO 131 I=1,NIMPAC

      NTAU=KIMPAC(I)
      NTAU1=NTAU-1
C
C CALCULATE DTAUT ALONG THE RAY
      ZOLD=0.0
      DO 100 K=1,NTAU
      Z=SQRT(RR(NTAU-K+1)**2-PIMPAC(I)**2)
      XMU(I,NTAU-K+1)=-Z/RR(NTAU-K+1)
      IF (K.EQ.1) GO TO 100
      DZ=Z-ZOLD
      DZDR=DZ/(RR(NTAU-K+1)-RR(NTAU-K+2))
      DTAUT(NTAU-K+2)=DZDR*0.5*(X(NTAU-K+1)+S(NTAU-K+1)
     & +X(NTAU-K+2)+S(NTAU-K+2))*(TAU(NTAU-K+2)-TAU(NTAU-K+1))
100   ZOLD=Z
      TAUT(1)=DZDR*(X(1)+S(1))*TAU(1)
      DO 101 K=2,NTAU
101   TAUT(K)=TAUT(K-1)+DTAUT(K)
C
C SAVE THE TAU SCALE FOR THE RADIAL RAY (I=1).  THIS IS USED IN
C THE EXTRA/INTERPOLATION OF THE PFEAU FOR MU=0., FURTHER DOWN.
C
      IF (I.EQ.1) THEN
        DO 102 K=1,NTAU
102       TAULOG(K)=log(TAUT(K))
      ENDIF
C
C K=1
      A=1./DTAUT(2)
      B=A**2
      SP2(1,I)=1.+2.*A
      SP3(1,I)=-2.*B
      EX(I)=TAUT(1)*(1.-0.5*TAUT(1)*(1.-0.333333*TAUT(1)))
      IF (TAUT(1).GT.0.1) EX(I)=1.-EXP(-TAUT(1))
      SP2(1,I)=SP2(1,I)/(1.+2.*A*EX(I))
      SP3(1,I)=SP3(1,I)/(1.+2.*A*EX(I))
C
C K=2,NTAU-1
      DO 110 K=2,NTAU1
      DTAUC=0.5*(DTAUT(K)+DTAUT(K+1))
      AD(K,I)=0.
      BD(K,I)=0.
      SP1(K,I)=-1./(DTAUT(K)*DTAUC)+AD(K,I)
      SP2(K,I)=1.
110   SP3(K,I)=-1./(DTAUT(K+1)*DTAUC)+BD(K,I)
C
C K=NTAU
      AD(NTAU,I)=0.0
      BD(NTAU,I)=0.0
      SP1(NTAU,I)=0.0
      SP2(NTAU,I)=1.0
      SP3(NTAU,I)=0.0
      IF (I.LE.NCORE) GO TO 120
      AD(NTAU,I)=0.3333333
      SP1(NTAU,I)=0.3333333-2./DTAUT(NTAU)**2
120   CONTINUE
C
C ELIMINATE SUBDIAGONAL
      DO 130 K=1,NTAU1
      SP1(K,I)=-SP1(K+1,I)/(SP2(K,I)-SP3(K,I))
      SP2(K+1,I)=SP2(K+1,I)+SP1(K,I)*SP2(K,I)
130   SP2(K,I)=SP2(K,I)-SP3(K,I)
131   CONTINUE
C
C FIND A GOOD RAY FOR TRANSC.  THE XMU VALUES ARE INCREASING FROM
C -1.0 TOWARDS 0.0, AND WE THUS ALWAYS FIND A VALUE FOR ISCAT.
C
C NCORE MUST BE SMALLER THAN MMU(K) FOR ALL K, SO EFFECTIVELY THE
C MIN0(MMU(),NCORE) IS EQUAL TO NCORE.  SHOULD ONE REQUIRE ISCAT TO
C BE A CORE RAY?  PROBABLY NOT, SINCE WITH A LARGE TAUM (ALLOWED),
C THE ISCAT RAY IS FORCED TOWARDS SMALLER IMPACT PARAMETERS, WHICH
C DEGRADES PERFORMANCE.
C
      IMAX=MMU(JTAU0)
      TMP1=1.
      DO 132 I=1,IMAX
C
C  Better to look for the ray which is closest to the Eddington angle
C
	TMP2=ABS(XMU(I,JTAU0)+0.577)
	IF (TMP2.LT.TMP1) THEN
	  TMP1=TMP2
	  ISCAT=I
	ENDIF
132   CONTINUE

      RETURN
C---------------------------------------------------------------------
C
      ENTRY FORMAL_sph
C
C MU LOOP
      DO 170 I=1,NIMPAC
      NTAU=KIMPAC(I)
      NTAU1=NTAU-1
C
C INITIATE
      P(1)=SOURCE(1)
      DO 140 K=2,NTAU
140   P(K)=(1.-AD(K,I)-BD(K,I))*SOURCE(K)+AD(K,I)*SOURCE(K-1)+
     & BD(K,I)*SOURCE(K+1)
      IF(I.LE.NCORE) P(JTAU1)=SOURCE(JTAU1)+XMU(I,JTAU1)**2*XH(JTAU1)
C
C ACCUMULATE RIGHT HAND SIDE
      DO 150 K=1,NTAU1
150   P(K+1)=P(K+1)+SP1(K,I)*P(K)
C
C BACKSUBSTITUTE
      PFEAU(I,NTAU)=P(NTAU)/SP2(NTAU,I)
      DO 160 K=1,NTAU1
      PFEAU(I,NTAU-K)=(P(NTAU-K)-
     & SP3(NTAU-K,I)*PFEAU(I,NTAU-K+1))/SP2(NTAU-K,I)
      IF (PFEAU(I,NTAU-K).LE.0.0) GO TO 230
160   CONTINUE
C
C END MU LOOP
      YSURF(I)=2.*(1.-EX(I))*PFEAU(I,1)+EX(I)**2*SOURCE(1)
      FUN(I)=-XMU(I,1)*(PFEAU(I,1)-SOURCE(1)*EX(I))
      IF (YSURF(I).LE.0.0) GO TO 231
170   CONTINUE
C
      IF (NCORE.EQ.NIMPAC) THEN
C
C  TEMPORARY SECURITY TO AVOID DIVIDE BY ZERO ERRORS IN COMPUTATION OF PX,
C  WHEN THE OPACITY IS SO LARGE THAT THERE ARE ONLY NCORE RAYS.
C  IN THAT CASE, ONE USES THE OLD INTERPOLATION ROUTINE
C
      DO 1810 K=1,JTAU1
        II=MMU(K)
        IF (KIMPAC(II).EQ.K) GO TO 1810
        PX=-XMU(II-2,K)/(XMU(II-1,K)-XMU(II-2,K))
        QX=1.-PX
        PFEAU(II,K)=EXP(log(PFEAU(II-2,K))*QX+log(PFEAU(II-1,K))*PX)
      
1810   CONTINUE

      ELSE
C
C HERE IS THE NORMAL ONE.  EXTRAPOLATE FOR K<4, THEN INTERPOLATE
C
      I=NIMPAC
      DO 181 K=1,JTAU1
        IF (K.NE.KIMPAC(I)) THEN
          PX=(TAULOG(K)-TAULOG(KIMPAC(I)))/
     &       (TAULOG(KIMPAC(I-1))-TAULOG(KIMPAC(I)))
          QX=1.-PX

          IF ( (PFEAU(MMU(KIMPAC(I)),KIMPAC(I)).LE.1.E-20) .OR.
     &    (PFEAU(MMU(KIMPAC(I-1)),KIMPAC(I-1)).LE.1.E-20) ) THEN

             PFEAU(MMU(KIMPAC(I)),KIMPAC(I))=
     &                MAX(1.0D-99,PFEAU(MMU(KIMPAC(I)),KIMPAC(I)))
             PFEAU(MMU(KIMPAC(I-1)),KIMPAC(I-1))=
     &                MAX(1.0D-99,PFEAU(MMU(KIMPAC(I-1)),KIMPAC(I-1)))
          END IF
          PFEAU(MMU(K),K)=log( PFEAU(MMU(KIMPAC(I)),KIMPAC(I)) )
     &       *QX + log( PFEAU(MMU(KIMPAC(I-1)),KIMPAC(I-1)) )*PX
          IF(PFEAU(MMU(K),K).GE.85.) THEN

1812         FORMAT(5I3,1P7E9.2)
             PFEAU(MMU(K),K)=85.
          END IF
          PFEAU(MMU(K),K)=EXP( PFEAU(MMU(K),K) )
        ENDIF
        IF (K.EQ.(KIMPAC(I-1)-1)) THEN
          I=I-1
        ENDIF
181   CONTINUE

      ENDIF
C
C CALCULATE MEAN INTENSITY
      DO 190 K=1,JTAU1
      XJ(K)=0.
      NMU=MMU(K)
      DO 191 I=2,NMU
      DMU(I)=XMU(I,K)-XMU(I-1,K)
      DER(I)=(PFEAU(I,K)-PFEAU(I-1,K))/DMU(I)
191   XJ(K)=XJ(K)+DMU(I)*(PFEAU(I,K)+PFEAU(I-1,K))
      XJ(K)=XJ(K)*6.
      NMU1=NMU-1
      DO 192 I=2,NMU1
192   XJ(K)=XJ(K)+(DMU(I+1)-DMU(I))*(DMU(I)*DER(I+1)+DMU(I+1)*DER(I))
      XJ(K)=XJ(K)+DMU(2)**2*DER(2)-DMU(NMU)**2*DER(NMU)
      XJ(K)=XJ(K)*0.083333333
      ERROR(K)=(XJ(K)*S(K)+BPLAN(K)*X(K))/(X(K)+S(K))-SOURCE(K)
190   CONTINUE
      RETURN
C--------------------------------------------------------------------
C
      ENTRY TRMOM_sph
C
C FLUX AT TAU(1)

      XH(1)=TRQUAD_sph(MMU(1),XMU,FUN,DER)
C
C  CALCULATE SECOND MOMENT XK
C
      DO 201 K=1,JTAU1
      NMU=MMU(K)
      DO 200 I=1,NMU
200   FUN(I)=PFEAU(I,K)*XMU(I,K)**2

201   XK(K)=TRQUAD_sph(NMU,XMU(1,K),FUN,DER)
C
C CALCULATE FIRST MOMENT, XH, FROM MOMENT RELATION
      DO 211 K=JTAU1+1,JTAU
211   XH(K)=( XK(K)-XK(K-1)+
     &       (XJ(K)+XJ(K-1)-3.*(XK(K)+XK(K-1)))*
     &       (RR(K-1)-RR(K))/(RR(K)+RR(K-1))    )*2.0/
     &          ( (TAU(K)-TAU(K-1)) * (X(K)+S(K)+X(K-1)+S(K-1)) )
C
C CALCULATE FIRST MOMENT BY USING R=DP/DTAU.  THIS IS MORE ACCURATE
C IN THE OPTICALLY THIN PARTS.
      ZOLD=0.0
      DO 212 K=2,JTAU1
        NMU=MMU(K)
        DO 213 I=1,NMU-1
          DZDR=(XMU(I,K)*RR(K)-XMU(I,K-1)*RR(K-1))/(RR(K-1)-RR(K))
          DTAU=DZDR*0.5*(X(K-1)+S(K-1)+X(K)+S(K))*(TAU(K)-TAU(K-1))
          DMU(I)=
     &      -(XMU(I,K)*RR(K)+XMU(I,K-1)*RR(K-1))/(RR(K)+RR(K-1))
          FUN(I)=DMU(I)*(PFEAU(I,K)-PFEAU(I,K-1))/DTAU
213     CONTINUE
        FUN(NMU)=0.
        DMU(NMU)=0.

        XH(K)=-TRQUAD_sph(NMU,DMU,FUN,DER)
212   CONTINUE
C
C SURFACE FLUX
      NMU=MMU(1)
      PX=-XMU(NMU-2,1)/(XMU(NMU-1,1)-XMU(NMU-2,1))
      QX=1.-PX
      YSURF(NMU)=EXP(log(YSURF(NMU-2))*QX+log(YSURF(NMU-1))*PX)
      DO 220 I=1,NMU
220   FUN(I)=-XMU(I,1)*YSURF(I)

      HSURF=0.5*TRQUAD_sph(NMU,XMU,FUN,DER)

      RETURN
C------------------------------------------------------------------
C
C EMERGENCY EXIT
230   KK=NTAU-K
      IDEBUG=2
      GO TO 233
231   KK=0
      IDEBUG=3
233   continue
237   FORMAT(' NCORE,ISCAT,DIFLOG,RADIUS,EX(I)=',2I3,3G12.3)
236   FORMAT('0TAU=',4(/10E12.4)/'0X=',4(/10E12.4)/'0S=',4(/10E12.4)
     & /'0BPLAN=',4(/10E12.4)/'0RR=',4(/10E12.4)/'0RHO=',4(/10E12.4)
     & /'0ROSS=',4(/10E12.4)/'0SOURCE=',4(/10E12.4)
     & /'0YSURF,PFEAU='/(10E12.4))
      
      RETURN
      END
C
      SUBROUTINE TRANSC_sph
      implicit real*8 (a-h,o-z)
C
C SCATTR SOLVES THE TRANSFER EQUATION INCLUDING CONTINUUM SCATTERING
C IN THE EDDINGTON APPROXIMATION, I.E., USING ONLY ONE RAY.
C 'ERROR' IS THE INHOMOGENEOUS TERM OF THE EQUATION, AND 'P' GIVES THE
C ESTIMATED MEAN INTENSITY CORRECTION (FJ*P). TRANSC CALCULATES THE MATRIX
C ELEMENTS FOR SCATTR.
C 79.06.21 *NORD*
C
      include 'parameter.inc'
C
      COMMON /CTRAN/X(NDP),S(NDP),BPLAN(NDP),XJ(NDP),XH(NDP),XK(NDP)
     & ,FJ(NDP),SOURCE(NDP),TAUS(NDP),DTAUS(NDP),JTAU0,JTAU1,ISCAT
      COMMON /TAUC/TAU(NDP),DTAULN(NDP),JTAU
      COMMON /SPACE2/ERROR(NDP),FACT(NDP),DSO(NDP),
     &  P(NDP),SP1(NDP),SP2(NDP),SP3(NDP),
     &  DUM(NDP,NRAYS,3),AD(NDP,NRAYS),BD(NDP,NRAYS),EX(NRAYS),
     &  PIMPAC(NRAYS),
     &  TAUT(NDP),DTAUT(NDP),
     &  PFEAU(NRAYS,NDP),XMU(NRAYS,NDP),MMU(NDP),KIMPAC(NRAYS),NIMPAC
      COMMON /CSPHER/DIFLOG,RADIUS,RR(NDP),NCORE 
C
C MU LOOP
      NTAU=KIMPAC(ISCAT)
      NTAU1=NTAU-1
C
C CALCULATE TAUS ALONG THE RAY, SPIRAL AT EDDINGTON ANGLE AT DEPTH.
      Z=SQRT(RR(JTAU0)**2-PIMPAC(ISCAT)**2)
      ZOLD=Z
      DO 101 K=2,JTAU
      IF (JTAU-K+2.GT.JTAU0) GO TO 103
      Z=SQRT(RR(JTAU-K+1)**2-PIMPAC(ISCAT)**2)
      DZ=Z-ZOLD
      DZDR=DZ/(RR(JTAU-K+1)-RR(JTAU-K+2))
      GO TO 104
103   DZDR=1.732
104   DTAUS(JTAU-K+2)=DZDR*0.5*(X(JTAU-K+1)+S(JTAU-K+1)
     & +X(JTAU-K+2)+S(JTAU-K+2))*(TAU(JTAU-K+2)-TAU(JTAU-K+1))
101   ZOLD=Z
C
      TAUS(1)=DZDR*(X(1)+S(1))*TAU(1)
C
C K=1
      A=1./DTAUS(2)
      B=A**2
      SP2(1)=1.-FJ(1)*S(1)/(X(1)+S(1))+2.*A
      SP3(1)=-2.*B
      T=TAUS(1)
      EX(ISCAT)=TAUS(1)*(1.-0.5*TAUS(1)*(1.-0.333333*TAUS(1)))
      IF (TAUS(1).GT.0.1) EX(ISCAT)=1.-EXP(-TAUS(1))
      SP2(1)=SP2(1)-2.*A*EX(ISCAT)*FJ(1)*S(1)/(X(1)+S(1))
      SP2(1)=SP2(1)/(1.+2.*A*EX(ISCAT))
      SP3(1)=SP3(1)/(1.+2.*A*EX(ISCAT))
C
C K=2,NTAU-1
      DO 100 K=2,NTAU1
      DTAUC=0.5*(DTAUS(K)+DTAUS(K+1))
      SP1(K)=-1./(DTAUS(K)*DTAUC)
      SP2(K)=1.-FJ(K)*S(K)/(X(K)+S(K))
100   SP3(K)=-1./(DTAUS(K+1)*DTAUC)
C
C K=NTAU
      SP1(NTAU)=0.0
      SP2(NTAU)=X(NTAU)/(X(NTAU)+S(NTAU))
      SP3(NTAU)=0.0
C
C ELIMINATE SUBDIAGONAL
      DO 120 K=1,NTAU1
      SP1(K)=-SP1(K+1)/(SP2(K)-SP3(K))
      SP2(K+1)=SP2(K+1)+SP1(K)*SP2(K)
120   SP2(K)=SP2(K)-SP3(K)
121   CONTINUE
      RETURN
C--------------------------------------------------------------------
C
      ENTRY SCATTR_sph
C
C MU LOOP
      NTAU=KIMPAC(ISCAT)
      NTAU1=NTAU-1
C
C ACCUMULATE RIGHT HAND SIDE
      P(1)=ERROR(1)
      DO 150 K=1,NTAU1
150   P(K+1)=ERROR(K+1)+SP1(K)*P(K)
C
C BACKSUBSTITUTE
      P(NTAU)=P(NTAU)/SP2(NTAU)
      DO 160 K=1,NTAU1
160   P(NTAU-K)=(P(NTAU-K)-SP3(NTAU-K)*P(NTAU-K+1))/SP2(NTAU-K)
C
      RETURN
      END
C
      SUBROUTINE TRYCK_sph
      implicit real*8 (a-h,o-z)
C
C TRYCK IS A FAST PRESSURE INTEGRATION ROUITINE. IT IS FAST BECAUSE OF
C TWO REASONS: 1) IT INTEGRATES THE DIFFFERENTIAL EQUATION FOR LN(P)
C AS A FUNCTION OF LN(TAU). 2) IT ITERATES DIRECTLY ON THE ELECTRON
C PRESSURE, KEEPING THE NUMBER OF CALLS TO ABSKO TO A MINIMUM.
C ASSUMING A POWER LAW BEHAVIOUR OF PP,TT,PPE,ETC.: PP=C*TAU**DP,ETC., ONE
C CAN SHOW THAT DP=(1.+DT*(ROSSPE*PGT/PGPE-ROSST)/(1.+ROSSPE/PGPE).
C THE ANSATZ FOR PP IMPLIES PP(1)=TAU(1)*GRVR/(ROSS(1)*DP), WHICH
C SERVES AS A BOUNDARY CONDITION.
C 790516 *NORD*
C
      include 'parameter.inc'
C
      REAL*8 convec_efficiency, convec_flux, convec_grad_excess,
     &  convec_velocity, geom_height
      COMMON /STATEC/PPR(NDP),PPT(NDP),PP(NDP),convec_efficiency(NDP),
     &  geom_height(NDP),convec_grad_excess(NDP),
     & convec_velocity(NDP),convec_flux(NDP),PPE(NDP),TT(NDP),
     &   TAULN(NDP),RO(NDP),
     &NTAU,ITER
      COMMON /TAUC/TAU(NDP),DLNTAU(NDP),JTAU 
      COMMON /CG/GRAV,KONSG
      COMMON /ROSSC/ROSS(NDP),CROSS(NDP)
      COMMON /CI8/PGC,RHOC,EC
      COMMON /CSPHER/TAURAT,RADIUS,RR(NDP),NCORE 
      COMMON /CMOLRAT/ FOLD(NDP,8),MOLOLD,KL
      DATA EPS,RELT,RELPE,PEDEF/1.E-3,1.E-3,1.E-3,1./
C
C START
      MSA=0
      EPS = 1.0e-3
      DT=0.
      NABSKO=0
      KK=1
      IF(PPE(1).LE.0.) PPE(1)=PEDEF
C
C ITERATE ON BOUNDARY CONDITION, USING PARTIAL DERIVATIVES
      GRVR=GRAV*(RADIUS/RR(1))**2
C test for effect of constant gravity...
      IF (KONSG.EQ.1) GRVR=GRAV
      i = 0
      nrelax = 0
100   CONTINUE
      KL=1
      ROSS(1)=CROSS(1)*ROSSOP(TT(1),PPE(1),1)
      PP(1)=PGC+PPT(1)+PPR(1)
      PG=PGC
      ROSST=CROSS(1)*ROSSOP(TT(1)*(1.+RELT),PPE(1),1)
      PGT=PGC
      ROSSPE=CROSS(1)*ROSSOP(TT(1),PPE(1)*(1.+RELPE),1)
      PGPE=PGC
      PGT=(PGT/PG-1.)/RELT
      PGPE=(PGPE/PG-1.)/RELPE
      ROSST=(ROSST/ROSS(1)-1.)/RELT
      ROSSPE=(ROSSPE/ROSS(1)-1.)/RELPE
      NABSKO=NABSKO+3
      DP=(1.+DT*(ROSSPE*PGT/PGPE-ROSST))/(1.+ROSSPE/PGPE)
      DP=MAX(DP,0.1D+0)
      DLNPE=log(GRVR*TAU(1)/(PG*ROSS(1)*DP))/(PGPE+ROSSPE)
      PPE(1)=PPE(1)*EXP(DLNPE)
      IF(ABS(DLNPE).GT.EPS) then
      i = i+1
       if (i>200) then
        eps = eps*2.0
        i = 0
        nrelax = nrelax + 1
        if (nrelax.gt.20) then
          write(*,*) 'TRYCK_sph: boundary condition did not converge',
     >      ' after repeated tolerance relaxation. DLNPE=',DLNPE,
     >      ' EPS=',EPS
          STOP 'TRYCK_sph: non-convergence in boundary condition'
        end if
       end if
       GOTO 100
      else
        eps = 1.0e-3
      end if
C
C END BOUNDARY CONDITION
      ROSS(1)=CROSS(1)*ROSSOP(TT(1),PPE(1),1)
      NABSKO=NABSKO+1
      PP(1)=PGC+PPT(1)+PPR(1)
C
C TAU LOOP
      DPE=(DP-DT*PGT)/PGPE
      DEDLNP=-(PGPE*PG/PP(1)+.5*DLNTAU(2)*GRVR*TAU(1)/(PP(1)*ROSS(1))*
     & (PGPE*PG/PP(1)+ROSSPE))
      DO 110 K=2,NTAU
      GRVR=GRAV*(RADIUS/RR(K))**2
C test for effect of constant gravity....
      IF (KONSG.EQ.1) GRVR=GRAV   
      PPE(K)=PPE(K-1)*EXP(DPE*DLNTAU(K))
      NABSKO=0
C
C ITERATION LOOP
      DLNPE=0.
      i = 0 !counter for eps
      nrelax = 0
111   CONTINUE
      KL=K
      ROSS(K)=CROSS(K)*ROSSOP(TT(K),PPE(K),k)
      PP(K)=PGC+PPT(K)+PPR(K)
      NABSKO=NABSKO+1
      ERROR=(.5*DLNTAU(K)*GRVR*(TAU(K-1)/(PP(K-1)*ROSS(K-1))+
     & TAU(K)/(PP(K)*ROSS(K)))-log(PP(K)/PP(K-1)))
C       print*,'error,dedlnp ', error,dedlnp
      !ERROR = ERROR - 1.D0 !fix attempt to avoid breaking of the code if error is the same between iterations
      CALL ZEROF(ERROR,DLNPE,DEDLNP)
      PPE(K)=PPE(K)*EXP(DLNPE)
      IF(ABS(DLNPE).GT.EPS) then
       i = i+1
       if (i>200) then
        eps = eps*2.0
        i = 0
        nrelax = nrelax + 1
        if (nrelax.gt.20) then
          write(*,*) 'TRYCK_sph: layer K=',K,' did not converge after',
     >      ' repeated tolerance relaxation. DLNPE=',DLNPE,
     >      ' EPS=',EPS
          STOP 'TRYCK_sph: non-convergence at layer K'
        end if
       end if
       GOTO 111
      else
        eps = 1.0e-3
      end if
C
C END TAU LOOP
      ROSS(K)=CROSS(K)*ROSSOP(TT(K),PPE(K),k)
      NABSKO=NABSKO+1
      PP(K)=PGC+PPT(K)+PPR(K)
      DP=GRVR*TAU(K)/(PGC*ROSS(K))
      DPE=log(PPE(K)/PPE(K-1))/DLNTAU(K)
110   CONTINUE
C
C END
      MSB=0
      MSB=MSA-MSB
120   FORMAT(' TRYCK_sph TIME=',I5,' MS')
      RETURN
      END
C
      FUNCTION TRQUAD_sph(N,X,F,W)
      implicit real*8 (a-h,o-z)
C
      DIMENSION X(N),F(N),W(2*N)
C was : dim x(1) etc...
C
C TRAPEZOIDAL QUADRATURE PLUS NEXT ORDER CORRECTION FOR NON-
C -EQUIDISTANT GRID
      N1=N-1
      Q=0.
      DO 100 K=2,N
      W(K)=X(K)-X(K-1)
      W(N+K)=(F(K)-F(K-1))/W(K)
100   Q=Q+W(K)*(F(K-1)+F(K))
      Q=Q*6.
      DO 101 K=2,N1

101   Q=Q+(W(K+1)-W(K))*(W(K)*W(N+K+1)+W(K+1)*W(N+K))
      W1=((W(2)+0.5*W(3))*W(N+2)-0.5*W(2)*W(N+3))*2.0/(W(2)+W(3))
      WN=((W(N)+0.5*W(N1))*W(N+N)-0.5*W(N)*W(N+N1))*2.0/(W(N)+W(N1))
      Q=0.083333333*(Q+W(2)**2*W1-W(N)**2*WN)

      TRQUAD_sph=Q
      RETURN
      END
C
C
      SUBROUTINE TRRAYS_sph
      implicit real*8 (a-h,o-z)
C
      include 'parameter.inc'
C
      INTEGER K_RADEQ
      COMMON /CTRAN/X(NDP),S(NDP),BPLAN(NDP),XJ(NDP),XH(NDP),XK(NDP)
     & ,FJ(NDP),SOURCE(NDP),TAUS(NDP),DTAUS(NDP),JTAU0,JTAU1,ISCAT
      COMMON /TAUC/TAU(NDP),DTAULN(NDP),JTAU
      COMMON /SPACE2/ERROR(NDP),FACT(NDP),DSO(NDP),
     &  P(NDP),DUM(NDP,3),
     &  SP1(NDP,NRAYS),SP2(NDP,NRAYS),SP3(NDP,NRAYS),AD(NDP,NRAYS),
     &  BD(NDP,NRAYS),EX(NRAYS),
     &  PIMPAC(NRAYS),
     &  TAUT(NDP),DTAUT(NDP),
     &  PFEAU(NRAYS,NDP),XMU(NRAYS,NDP),MMU(NDP),KIMPAC(NRAYS),NIMPAC
      COMMON /CSPHER/TLIM,RADIUS,RR(NDP),NCORE 
      COMMON /CSTYR/K_RADEQ,NOCONV
      COMMON /CTAUM/TAUM
*
*  Distribute rays, based on two depth indices, JTAU0 and JTAU1.
*
*  JTAU0 is the largest depth index for which TAU < SQRT((X+S)/X),
*  and represents the "surface", where radiation is released.
*  Above JTAU0, linearized perturbations in the radiation field are
*  represented by a single ray, which is chosen in TRANFR as the ray
*  which is closest to the Eddington angle 1./sqrt(3.) at JTAU0.
*
*  JTAU1 is the largest depth index for which TAU < TAUM*SQRT((X+S)/X),
*  and represents the border to the "core", where diffusion is a good
*  approximation.  The detailed formal solution of the radiative transfer
*  on a set of parallel rays is only performed above JTAU1.  TAUM should
*  be at least 50 to 100.
*
      TAUT(1)=TAU(1)*(X(1)+S(1))
      JTAU0=1
      JTAU1=1
      ICASE=1
      DO 100 K=2,JTAU
      
      TAUT(K)=TAUT(K-1)+0.5*(X(K)+S(K)+X(K-1)+S(K-1))*(TAU(K)-TAU(K-1))
      GO TO (101,102,103,104,105),ICASE
101   IF (TAUT(K).LT.1.0) GO TO 105
      ICASE=2
102   IF (TAUT(K).LT.SQRT((X(K)+S(K))/X(K))) GO TO 105
      ICASE=3
103   IF (TAUT(K).LT.TAUM) GO TO 105
      ICASE=4
104   IF (TAUT(K).LT.TAUM*SQRT((X(K)+S(K))/X(K))) GO TO 105
      ICASE=5
105   IF (ABS(XH(K))/BPLAN(K).GT.0.10) ICASE=MIN0(ICASE,4)
      GO TO (106,106,107,107,100),ICASE
106   JTAU0=K
107   JTAU1=K
100   CONTINUE
      JTAU1=MAX0(JTAU1,3)
*
*  Distribute rays in the core.  This is done in such a way that the
*  mu values at depth JTAU0 are equidistant.  The rationale for this
*  is to get a good representation of the the "core" part of the
*  radiation as a function of mu, in the optically thin regions.
*
      RRK=RR(JTAU0)
      NCORE1=NCORE-1
      IF (NCORE1.EQ.0) PRINT*,' NCORE1= ',NCORE1
      DR=(RR(JTAU0)-SQRT(RR(JTAU0)**2-RR(JTAU1)**2))/NCORE1
      DO 110 I=1,NCORE1
      PIMPAC(I)=SQRT(RR(JTAU0)**2-RRK**2)
      RRK=RRK-DR
110   KIMPAC(I)=JTAU1
C
C RAYS IN ATMOSPHERE
      I=NCORE
      KI=JTAU1
120   KIMPAC(I)=KI
      PIMPAC(I)=RR(KI)
      KIP=KI
121   KI=KI-1
      
      IF (TAU(KIP)/TAU(KI).LT.TLIM.AND.KI.GT.1) GO TO 121
      I=I+1
      IF (KI.GE.3) GO TO 120
      KIMPAC(I)=0
      PIMPAC(I)=RR(1)
      NIMPAC=I-1
      IF (NIMPAC.LT.NRAYS) GO TO 131
      PRINT 122,NIMPAC,NRAYS,NCORE,TLIM
122   FORMAT(' ** NMBR OF RAYS (NIMPAC) TOO LARGE =',I3
     &  ,' parameter NRAYS= ',I3,'  NCORE,TLIM =',
     & I3,F6.3)
      STOP ' stop in trrays_sph at 122 '
C
C FIND THE NUMBER OF MU-PNTS FOR EACH K, PLUS ONE EXTRA FOR MU=0.0
131   II=NIMPAC+1
      DO 130 K=1,JTAU1
      MMU(K)=II
      XMU(II,K)=0.0
      IF (K+1.EQ.KIMPAC(II-1)) II=II-1
130   CONTINUE
      RETURN
      END
C
C_ugj950523:  here the sphereical part ends@@@@@
C
      SUBROUTINE VAAGL(NLB,XL,W)
      implicit real*8 (a-h,o-z)
C
C        DENNA RUTIN BERAEKNAR VAAGLAENGDSPUNKTER OCH MOTSVARANDE
C        VIKTER.  GLAMD(I),I=1,JLBDS  AER DISKONTINUITETER ELLER DEL-
C        NINGSPUNKTER I VAAGLAENGDSLED, INKLUSIVE VAAGLAENGDSSKALANS
C        AENDPUNKTER.  MLD(I), I=1,JLBDS-1   AER DET OENSKADE ANTALET
C        VAAGLAENGDSPUNKTER I RESP. INTERVALL.   DESSA STORHETER
C        INLAESES I RUTINEN.
C        VI ANVAENDER SUBR.  G A U S I .
C        ****   OBSERVERA. JLBDS FAAR HOEGST VARA 15 MED HAER BRUKADE DI
C        OCH FORMATSATSEN 100 ******
C
      DIMENSION XL(500),W(500),GLAMD(100),MLD(100),XLP(10),WP(10)
      COMMON/UTPUT/IREAD,IWRIT
      COMMON/CLINE3/GLAMD,JLBDS
      COMMON/LDOPAC/ ALES,BLES
C

      READ(IREAD,100)JLBDS,ALESX,BLESX

      IF(JLBDS.GT.1) GOTO 31
C ALLOW ONE POINT STANDARD OPACITY
      READ(IREAD,102)XL(1)

      W(1)=1.
      NLB=1
      RETURN
31    CONTINUE
      IF(JLBDS.GT.10)  GO TO 77
C SET UV OPACITY CONSTANTS
      ALES=ALESX
      BLES=BLESX
   77 CONTINUE
      JP=JLBDS-1
      DO3 K=1,JP 
   3   READ(IREAD,102)GLAMD(K),MLD(K)
      READ(IREAD,102)GLAMD(JLBDS)
      I=0
      DO2 K=1,JP
      IF(MLD(K).GT.0)GO TO 21
      JIP=2
      XLP(1)=GLAMD(K)
      WP(1)=(GLAMD(K+1)-GLAMD(K))*0.5
      XLP(2)=GLAMD(K+1)
      WP(2)=WP(1)
      MLD(K)=1
      IF(K.EQ.JP)GO TO 22
      IF(MLD(K+1).EQ.0)GO TO 23
   22 MLD(K)=2
      GO TO 23
   21 CONTINUE
      CALL GAUSI(MLD(K),GLAMD(K),GLAMD(K+1),WP,XLP)
      JIP=MLD(K)
   23 CONTINUE
      DO1 J=1,JIP
      IP=I+J
      XL(IP)=XLP(J)
      W(IP)=WP(J)+W(IP)
    1 CONTINUE
    2 I=I+MLD(K)
      NLB=I

  100 FORMAT(I5,5X,2F10.0)
  102 FORMAT(F10.5,I5)
      RETURN
      END
C
      FUNCTION VVMLT(A,B,C)
      implicit real*8 (a-h,o-z)
C
C COMPUTE SQRT(B*(A+.5/B/C-SQRT(.5/B/C*(2.*A+.5/B/C)))) WITH SPECIAL
C CONSIDERATION ON SMALL C-VALUES. 73.12.02  *NORD*
C
      D=.5/B/C
      IF(D.GT.20.*A) GO TO 1
      E=A+D-SQRT(D*(2.*A+D))
      GO TO 2
1     E=.5*MAX(A,0.0D+0)**2/D
2     VVMLT=SQRT(B*E)
      RETURN
      END
C
      DOUBLE PRECISION   FUNCTION X02AAF(X)
      implicit real*8 (a-h,o-z)
C
C  RETURNS THE SMALLEST VALUE X02AAF SUCH THAT 1+X02AAF>1
      X02AAF = 1.0D-15

      RETURN
          END

      SUBROUTINE ZEROF(F,DX,DFDX)
      implicit real*8 (a-h,o-z)
C
C FIND DX=-F/DFDX, TO MAKE F ZERO. IF DX=0 AT ENTRY, THEN DFDX IS A
C START APPROXIMATION, AND IT IS THE FIRST CALL. OTHERWISE USE OLD
C INFO.  780926/NORDLUND.
C
      IF (DX.NE.0. .and. F.eq.FOLD) THEN
C RESIDUAL DID NOT CHANGE SINCE THE LAST CALL, SO THE SECANT DERIVATIVE
C CANNOT BE UPDATED FROM THIS STEP. FLAG IT (SO A STALLED ITERATION IS
C VISIBLE IN THE LOG) AND FALL THROUGH REUSING THE PREVIOUS DFDX.
        WRITE(*,*) 'ZEROF: F equals FOLD (stalled derivative),',
     >    ' reusing previous DFDX. F=',F
      ELSE IF(DX.NE.0.) THEN
        DFDX=(F-FOLD)/DXOLD
      END IF
C
C GUARD AGAINST A ZERO/UNDEFINED DERIVATIVE (E.G. A ZERO START
C APPROXIMATION ON THE FIRST CALL) TO AVOID DIVIDING BY ZERO.
      IF (DFDX.EQ.0.) THEN
        WRITE(*,*) 'ZEROF: DFDX is zero, using bounded fallback step.'
        DX=SIGN(0.1D0,-F)
      ELSE
        DX=-F/DFDX
      END IF
C NOTE: the one-sided clamp below only catches DX.GT.2 -- a large
C negative DX passes through unclamped (pre-existing, left as-is).
C
C TRY TO AVOID OVERFLOW WHEN A JUMP IN TEMPERATURE IS PRESENT
      IF (DX.GT.2.) DX=2.
C
      FOLD=F
      DXOLD=DX
      RETURN
      END

      SUBROUTINE OSTABLOOK

      implicit real*8 (a-h,o-z)
       !use omp_lib
       include 'parameter.inc'
       character atnames*2, molnames*8, molnames2*4, shn*20
       character(len=100) :: mol_file
       !BCE November 2022 - routine is being revamped for correct consideration
       !of molecular opacities.


      DIMENSION OPJV(NWL,NDP),AKAPMOL(NDP)
     *      ,opav(20,nwl),wnav(nwl)
     *      ,TMOL(MTEMP),OPLN(MTEMP),FXLN(MTEMP)
     *      ,reliso(15),OPT(MTEMP),DADT(MTEMP),WT(3,MTEMP)
      dimension xx(ndp), yy (ndp)

      dimension fxi(ndp), fyi(ndp), fxyi(ndp)
      CHARACTER MOLNAME*4,OSFIL*60,MOLID*4,SAMPLING*3
      LOGICAL FIRST

      NAMELIST /INPUTOSMOL/ MOLID, KTEMP, TMOL, NWNOS
     &   ,VKMS, KISO, RELISO, RATIS, JDERIV, L_PER_STELLAR, lchrom

      REAL*8 convec_efficiency, convec_flux, convec_grad_excess,
     &  convec_velocity, geom_height, teff_kzz
      COMMON /COPINF/ SUMOP(maxosmol,NDP),SUMKAP(maxosmol,NDP)
      common/carciv/ larciv    !=1 if called from arciv, otherwise = 0
      common/eostab/ xmin, ymin, dx, dy, f(mtemp,mpe)
     *       , fx(mtemp,mpe), fy(mtemp,mpe), fxy(mtemp,mpe), nx, ny
      COMMON /STATEC/PPR(NDP),PPT(NDP),PP(NDP),convec_efficiency(NDP),
     &  geom_height(NDP),convec_grad_excess(NDP),
     & convec_velocity(NDP),convec_flux(NDP),PE(NDP),T(NDP),TAULN(NDP),
     &   RO(NDP),
     & NTAU,ITER
      COMMON /CMETPE/ PPEL(NDP), METPE
      !COMMON /ROSSC/XKAPR(NDP),CROSS(NDP)
      !COMMON/CXLSET/XL(200,10),NSET,NL(10)
      !COMMON /CVAAGL/XLB(500),W(500),NLB
      COMMON/COS/WNOS(NWL),CONOS(NDP,NWL),WLOS(NWL),WLSTEP(NWL)
     *    ,KOS_STEP,NWTOT,NOSMOL,NEWOSATOM,NEWOSATOMLIST
     *    ,nchrom,OSFIL(maxosmol),MOLNAME(maxosmol),SAMPLING
      !COMMON/CARC3/F1P,F3P,F4P,F5P,HNIC,PRESMO(33)
      COMMON/CI4/ TMOLIM,IELEM(16),ION(16,5),MOLH
      common/ci5/abmarcs(18,ndp),anjon(18,5),h(5),part(18,5),
     *dxi,f1,f2,f3,f4,f5,xkhm,xmh,xmy(ndp)
      COMMON /CMOLRAT/ FOLD(NDP,8),MOLOLD,KL
      COMMON /CPOLY/FACPLY,MOLTSUJI
      common /fullequilibrium/ partryck(ndp,maxmol),
     &  xmettryck(ndp,maxmet),xiontryck(ndp,maxmet),partp(ndp,0:maxmol),
     &  partpp(ndp,0:maxmol)
      common /cmasabs/ masabs(3)
      common /cosexp/ lops,nops
      common /catoms_head/ p6(9),t_at(17)
      COMMON /PJONINF/ P_MOL(NDP), P_NEU_HCNO(NDP), P_ION_HCNO(NDP),
     & P_NEU_HE(NDP),P_ION_HE(NDP), P_NON_HHECNO(NDP), PG_JON(NDP), 
     & HN_JON(NDP), RO_JON(NDP), P6_JON(NDP)
      COMMON /CKMOL/KMOL(MAXOSMOL)

C     parameter(nspec=892)
      common /cgem/pres_gem(ndp,nspec)
      common /cgemnames/natms_gem,nions_gem,nspec_gem,name_gem(nspec)
C atms,ions,spec ~ highest index of neutral atoms, ions, species total
      character name_gem*8
      common /cabink/abink(ndp,nspec)
      common /ch4/ nch4
      dimension ptot(ndp),pp_sum(ndp),pg(ndp)
C PTOT-WRITEBACK-FIX: ptot(k) here is the ONLY pressure krome_solve ever
C sees -- every pinned species' num_den is seeded directly from it. Save
C it so LISTMO can write the self-consistent value for unit 90 only; PG
C itself is untouched everywhere else.
      real*8 :: krome_ptot_out
      common /krome_ptot_out/ krome_ptot_out(ndp)
      real*8 mu_metpe(ndp)
      common /cmuk/ mu_metpe
      dimension trpe(ndp), trphe(ndp),akapmax(ndp)
      dimension pe_gem(ndp),ptot1(ndp),dptot(ndp)
     &  ,pe1(ndp),dptot2(ndp),dpe2(ndp),dpe(ndp)
      integer krome_photo_on,call_counter
      INTEGER MOLH
      DATA FIRST/.TRUE./

      common /ggchemmu/ggmu(NDP),ggrho(NDP),ppsum(ndp),ppappsum(ndp),
     &   ppnonappsum(ndp),tg(ndp),pges(ndp)
     &  ,ppat1sum(ndp),ppat2sum(ndp),ppmolsum(ndp),ppgs(ndp)
      common /ggchemresults/
     > tgk,pgesk,ppelGG,ggmuk,ggrhok,ppsumk,ppappsumk,ppnonappsumk,
     > ppat1sumk,ppat2sumk,ppmolsumk,ppgsk,rhon_total, f1gg, f5gg,
     > rCgg, rMggg, rAlgg, rSigg, rHegg
      !integer, dimension(75) :: idmarcspart, idggchempart

      common /ggchempp/ppallat(ndp,22),ppallmol(ndp,543)
     >                ,rhonallat(ndp,22),rhonallmol(ndp,543)
     >                ,gg_partpp(ndp,400)
     >                ,ppat(22),ppmol(543)
     >                ,idmarcspres(32),idggchempres(32)
     >                ,idmarcspart(75),idggchempart(75)
     >                ,atnames(22),molnames(543),molnames2(75)
      common /ggchemdetabs / f1_dt(ndp), f5_dt(ndp), 
     >                       rC(ndp), rMg(ndp), rAl(ndp), 
     >                       rSi(ndp), rHe(ndp), ro_dt(ndp)
      logical ggchem_mol(maxosmol), ggchem_index_read, species_found
      integer ggchem_index(maxosmol), molno
      character(len=20) molnames_new(maxosmol)
      common /molupdate/ molnames_new,
     * ggchem_index,
     * molno, ggchem_mol, ggchem_index_read
      logical is_krome_not(maxosmol)
      integer krome_not_idx(maxosmol)
      common /krome_os_match/ krome_not_idx, is_krome_not
      integer krome_not_count
      real*8 krome_not_pp(ndp,1000)
      character*12 krome_not_cnames(1000)
      common /krome_not_nums/ krome_not_pp, krome_not_count
      common /krome_not_cname/ krome_not_cnames
      common /dpeset/ dpein,dtin, pe_corr(ndp)
      common /noneq/ conv_crit,krome_on,krome_photo_on,
     >  krome_photo_scale,mixing_on
C krome_photo_scale was implicitly INTEGER here; real*8 like MAINB.
      real*8 krome_photo_scale
      common /noneq_initabund/ krome_init_abund_on
      character*20 file_id, file_name
      character*8 it_str
      character*80 virga_cmd
      dimension nmid(20)
      data nmid/3,4,16,29,33,34,37,39,44,53,59,62,8*1/
      integer :: ivirga_on, cndnsa, clouds, latent
      common /virga/ ivirga_on, cndnsa, clouds, latent
      common /virgaopac/ x_virga(ndp,nwreal), s_virga(ndp,nwreal)
      common /virga_depl/ abundforgg_depleted(natms,ndp),
     > elem_depletion(natms,ndp), ppallmol_cond(ndp,543),
     > ppallat_cond(ndp,22)
      common/cabinit/abinit(natms),kelem(natms),nelem
      character*4 abcname
      common/cabnames/abcname(natms)
      common /nat_const/ avogadro, atomic_mass(natms), mean_mass_per_H
      common /eddy_diff/K_zz(ndp),H_p(ndp),vert_mix_time(ndp),teff_kzz
C K_zz was implicitly INTEGER (name starts with K); typed real*8 in all 4 routines.
      real*8 K_zz
      COMMON /CG/GRAV,KONSG
      COMMON /NATURE/BOLTZK,CLIGHT,ECHARG,HPLNCK,PI,PI4C,RYDBRG,
     * STEFAN
      common /metal_Z/metal_z
      common /conv_help/ abund_freq,icalc_abund
      integer :: icalc_cloud
      common /conv_help2/ icalc_cloud
C it_outer/itmax_outer alias /CIT/IT,ITMAX under safe local names --
C this subroutine's own "it" (below) is an unrelated loop index.
      common /CIT/ it_outer, itmax_outer
      common /onemor_it/ onemor
      common /virga_ramp/ virgaramp, virgaramp_min, virga_ramp_it,
     >   cond_strength(ndp), ramp_length(ndp), virga_frac_cond(ndp),
     >   virgaramp_clouds, ramp_length_clouds(ndp),
     >   virga_frac_clouds(ndp)
      integer :: virgaramp, virgaramp_min, virga_ramp_it,
     >   ramp_length, it_outer, itmax_outer,
     >   target_length, iterations_remaining, onemor,
     >   virgaramp_clouds, ramp_length_clouds, target_length_clouds
      real*8 :: cond_strength, virga_frac_cond, cond_strength_max,
     >   virga_frac_clouds
      logical :: warn_truncated
C PARAMETERs are per-routine in Fortran, not shared via COMMON -- must
C match SOLVE's value (marcs_clouds_clean.f default: .true.).
      logical, parameter :: virga_freeze_location = .false.

      character(len=50) condensates(nr_cond)
      real*8 :: cond_pp_init(nr_cond)
      integer :: cond_molidx(nr_cond)
C Copies for MOIST_CP/MOIST_W_SET (LATENT=1 moist convection)
      integer :: moist_cond_idx(nr_cond)
      character(len=50) moist_cond_names(nr_cond)
      common /moist_reg/ moist_cond_idx
      common /moist_regc/ moist_cond_names
      character(len=100) dummy_header
      real*8 :: dummy_wn, dummy_P
      integer abund_freq,icalc_abund
      integer virga_ios
      character(len=200) virga_dummy_line
C CNDNSA depletion locals
      character(len=20) stoich_name, elem_sym_tmp, mmr_name
      real*8 :: stoich_molmass, mmr_c_in(ndp,nr_cond), f_gas_val
      real*8, parameter :: cloud_blend_weight = 0.3d0
      real*8, allocatable, save :: blend_mmr_cond(:,:)
      real*8, allocatable, save :: blend_mmr_total(:,:)
      real*8, allocatable, save :: blend_sedflux(:,:)
      real*8, allocatable, save :: blend_x_cloud(:,:)
      real*8, allocatable, save :: blend_s_cloud(:,:)
      real*8 :: cloud_change_opac, cloud_change_cond
      real*8 :: mmr_t_in(ndp,nr_cond), qt_deep, mmr_lost
      real*8 :: sedflux_in(ndp,nr_cond)
C Shared with SOLVE, which computes FFL(k) from this + /latent_thermo/.
      common /latent_sedflux/ sedflux_in
      integer :: n_elem_this, ie, eindex, elem_count_tmp
C Known element symbols (atomic masses, g/mol) for nat_const's
C atomic_mass(natms) -- matched by name since abinit/abcname indices
C are whatever a given elabund_*.dat file assigns, not fixed by Z.
C Covers every element seen across all elabund*.dat files in this repo
C (swept 2026-10-20) plus D (deuterium, tracked in several Earth/Mars/
C K2-18b decks) -- if a future deck uses one not in this list, the loop
C below prints a warning instead of silently leaving its mass at zero.
      character*4 mass_sym(48)
      real*8 mass_val(48)
      logical found_mass
      data mass_sym /'H','He','Li','Be','B','C','N','O','F','Ne',
     > 'Na','Mg','Al','Si','P','S','Cl','Ar','K','Ca','Ti','V','Cr',
     > 'Mn','Fe','Co','Ni','Cu','Zn','Ga','Br','Kr','Rb','Sr','Zr',
     > 'Nb','Mo','Cs','Ba','Hf','Ta','W','Hg','Pb','I','Xe','U','D'/
      data mass_val /1.008d0,4.003d0,6.94d0,9.012d0,10.81d0,12.011d0,
     > 14.007d0,15.999d0,18.998d0,20.180d0,22.990d0,24.305d0,26.982d0,
     > 28.085d0,30.974d0,32.06d0,35.45d0,39.948d0,39.098d0,40.078d0,
     > 47.867d0,50.942d0,51.996d0,54.938d0,55.845d0,58.933d0,58.693d0,
     > 63.546d0,65.38d0,69.723d0,79.904d0,83.798d0,85.468d0,87.62d0,
     > 91.224d0,92.906d0,95.95d0,132.905d0,137.327d0,178.49d0,
     > 180.948d0,183.84d0,200.592d0,207.2d0,126.904d0,131.293d0,
     > 238.029d0,2.014d0/
      if (first) then
      TOSREAD = 0.
      TPART = 0.
      call_counter = 0
      avogadro = 6.02214076d23
      atomic_mass = 0.d0
C Bounded by nelem, not natms -- common-block storage beyond nelem is
C zero-initialized (null bytes), which len_trim does not treat as
C blank, so natms would have warned on every unused slot.
      do n=1,nelem
        if (len_trim(abcname(n)).eq.0) cycle
        found_mass = .False.
        do j=1,48
          if (trim(abcname(n)).eq.trim(mass_sym(j))) then
            atomic_mass(n) = mass_val(j)
            found_mass = .True.
            exit
          endif
        enddo
        if (.not.found_mass) then
          write(*,*) 'WARNING: no atomic mass known for element ',
     >      trim(abcname(n)),' (abinit index ',n,') -- nat_const',
     >      ' atomic_mass left at 0, add it to mass_sym/mass_val',
     >      ' in OSTABLOOK if this element matters for CNDNSA.'
        endif
      enddo
C Mean atomic mass per H nucleus, from the bulk (undepleted) composition
C -- a single run constant, used to turn condensate mass fractions into
C number densities relative to N_H for the CNDNSA depletion calc.
      mean_mass_per_H = 0.d0
      do n=1,natms
        mean_mass_per_H = mean_mass_per_H
     >    + 10.d0**(abinit(n)-12.d0) * atomic_mass(n)
      enddo
      end if
      do it=1,ntau
         do jv=1,nwtot
            conos(it,jv) = 0.
         end do
      end do
C
C CALCULATE THE PARTIAL PRESSURE
      TBPART=SECOND()
      MOLM=MOLH
      MOLH=0
      div = 1./(xmy(1)*xmh)
      
      do k=1,ntau
        ptot(k)=pp(k)-ppr(k)-ppt(k)+pe_corr(k)
        krome_ptot_out(k) = ptot(k)
      end do

C Ramp counter: counts iterations since the last VIRGA recompute.
C RAMP_RESET_FIX (2026-11-27): was keyed on icalc_abund -- now that
C icalc_cloud can be 0 while icalc_abund is 1 (e.g. a Newton-rejection
C forces icalc_abund without forcing a cloud recompute), that reset
C fired on iterations where VIRGA never actually ran, corrupting the
C ramp. Keyed on icalc_cloud, the gate VIRGA's own call site uses.
      if (ivirga_on.eq.1) then
        if (icalc_cloud.eq.1) then
          virga_ramp_it = 1
        else
          virga_ramp_it = virga_ramp_it + 1
        endif
      endif

      if (icalc_abund .eq. 1) then
C Reset to the full (undepleted) abundance every cycle -- virga_depl
C only overwrites specific elements below, once virga has run.
      do k=1,ntau
        do n=1,natms
          abundforgg_depleted(n,k) = abinit(n)
        end do
      end do
      DO  K=1,NTAU
        KL=K

C ------------ USING GGCHEM TO COMPUTE PARTIALPRESSURES ------------
          
! use here ggrho(k) from GGchem instead ro(k) from jon and skip calling
! jon here
            call GGCHEM(k,t(k),ptot(k),.True.)
            ppel(k) = ppelGG
C PE-FLOOR (2026-11-22, pass 2): ppel(1) is independently recomputed
C here by GGCHEM every cycle, so the OLDSTA-level archive floor above
C never reaches it. Same extreme top-boundary corner, same fix.
      IF (K.EQ.1 .AND. ppel(1).LT.1.0D-20) THEN
        open(unit=7790, file='marcs_debug.log', position='append')
        WRITE(7790,97702) ppel(1)
        close(7790)
97702   FORMAT('PEFLOOR2: layer 1 ggchem ppel=',E13.5,
     &    ' below floor, substituting 1.6D-78')
        ppel(1)=1.6D-78
      ENDIF
            ggmu(k) = ggmuk
C           METPE=2 default mu (mass/particle, grams): GGchem equilibrium.
C           Overwritten with the true non-eq value in krome_solve when
C           krome_on=1 (this call always runs first, before krome_solve).
            mu_metpe(k) = ggmuk * 1.66053906660d-24
            ggrho(k) = ggrhok
            ppsum(k) = ppsumk
            ppappsum(k) = ppappsumk
            ppnonappsum(k) = ppnonappsumk
            ppat1sum(k) = ppat1sumk
            ppat2sum(k) = ppat2sumk
            ppmolsum(k) = ppmolsumk
            ppgs(k) = ppgsk
            tg(k) = tgk
            pges(k) = pgesk
            ro(k) = ggrho(k)
            f1_dt(k) = f1gg
            f5_dt(k) = f5gg
            rC(k) = rCgg
            rMg(k) = rMggg
            rAl(k) = rAlgg
            rSi(k) = rSigg
            rHe(k) = rHegg
            ro_dt(k) = ggrhok
      enddo

C Uses ggmu from the seed pass here, not the depleted one below --
C a known, deliberate, and very minor mismatch.
      h1mbar=0
      p1mbar=1d99
      amu=1.66053906660e-24
      do k=1,ntau
        H_p(k)=boltzk*t(k)/(grav*ggmu(k)*amu) !pressure scale height
        p1mbar_diff=abs(ptot(k)*1e-6-1e-3)
        if (p1mbar_diff.lt.p1mbar) then !find 1mbar level needed for Kzz calc
          p1mbar = p1mbar_diff
          h1mbar = H_p(k)
        end if
      end do
      do k=1,ntau !calc Kzz from Moses et al. 2022 Equation 1
       K_zz(k)=5e8*(ptot(k)*1e-6)**(-0.5)
     >       *h1mbar/(620e5)*(teff_kzz/1450)**4
       vert_mix_time(k) = H_p(k)**2 / K_zz(k)
      enddo

C ICALC_CLOUD gate: VIRGA's write/call/read only run when icalc_cloud
C allows it -- otherwise everything it produces stays frozen.
      if (ivirga_on.eq.1 .and. icalc_cloud.eq.1) then
C Ramp length for the worst-condensing layer (iterations); weaker
C layers ramp proportionally faster. Floor avoids a rounded-to-zero ramp
C (div-by-zero in virga_frac_cond below) -- 1 is the lowest safe value, not
C 2: that extra floor was silently capping weak layers at 50% (2026-12-02).
      virgaramp = 10
      virgaramp_min = 1
C CLOUDS_SEPARATE_RAMP (2026-11-27): own ramp rate for CLOUDS opacity,
C decoupled from CNDNSA/LATENT's shared virgaramp -- edit and rebuild
C to test a different CLOUDS ramp rate in isolation.
      virgaramp_clouds = 10
      if (nwtot.gt.nwreal) then
       write(*,*) "Number of wavelengths after OS calc", nwtot,
     >  "exceeds virga opacity array dimension nwreal", nwreal,
     >  "please adjust nwreal in parameter.inc to match nwtot"
       stop
      endif

      open(unit=23961, file='virga_condensates.dat', status='old')!read in condensates to be considered in virga
      do i=1,nr_cond
       read(23961,'(A)') condensates(i)
      molnames_index=777
       do j=1,543 !number of molecues in molnames
       if (trim(molnames(j)).eq.trim(condensates(i))) then
            molnames_index=j
            cond_pp_init(i) = ppallmol(ntau,molnames_index)
            cond_molidx(i) = molnames_index
            moist_cond_idx(i) = molnames_index
            moist_cond_names(i) = condensates(i)
       exit
       endif
       !double check to also check for krome species that are not in molnames.dat but are in virga_condensates.dat
      enddo
      if (molnames_index.eq.777) then
       write(*,*) 'condensate not found in molnames: ',
     >        trim(condensates(i))
       stop 'check virga_condensates.dat and molnames.dat'
      endif

      enddo
C     Guard against more condensates in the file than nr_cond allows
C     (parameter.inc) -- read one more line; if it succeeds, the file
C     has extra entries that would otherwise be silently ignored.
      read(23961,'(A)',iostat=virga_ios) virga_dummy_line
      if (virga_ios.eq.0) then
       write(*,*) 'virga_condensates.dat has more entries than',
     >  ' nr_cond =',nr_cond,' allows; extra condensates would be',
     >  ' silently ignored. Increase nr_cond in parameter.inc.'
       stop 'check virga_condensates.dat against nr_cond'
      endif
      close(23961)

      open(unit=369, file='marcs2virga.dat', status='replace')!generate input file for virga
      write(369,*) '# mean molecular weight',ggmu(ntau)
      write(369,*) '# metallicity',metal_z
      write(369,*) '# surface gravity',grav
      write(369,*) '# Begin Condensates'
C cond_pp_init is a partial pressure (dyn/cm^2) at the bottom/reference
C layer -- for a dominant condensable (e.g. H2O in a deep, high-metallicity
C atmosphere) this can exceed F12.4's ~1E7 capacity, printing asterisks
C instead of a value and crashing call_virga.py's float() parse
C (ValueError: could not convert string to float: '************').
C ES scientific notation has no such ceiling and also preserves precision
C for trace condensates F12.4 would otherwise round to 0.0000.
      do i=1,nr_cond
            write(369,'(A2,A20,A1,ES16.6)') '# '
     >       , adjustl(condensates(i)), ':', cond_pp_init(i)
      enddo
      write(369,*) '# End Condensates'
      write(369,*) '# T[K] ', 'Ptot[dyne/cm^2] ', 'K_zz[cm^2/s]'
      do k=1,ntau
       write(369,*) t(k), ptot(k), K_zz(k)
      enddo
      close(369)

C     Wavenumber grid (cm^-1) MARCS actually uses, so the python driver
C     can interpolate virga's own Mie-table grid onto it instead of
C     assuming the two grids already line up.
      open(unit=370, file='marcs_wnos.dat', status='replace')
      write(370,*) nwtot
      do j=1,nwtot
       write(370,*) wnos(j)
      enddo
      close(370)

      write(it_str,'(I0)') it_outer
      virga_cmd='MARCS_VIRGA_IT='//trim(it_str)//
     >  ' python3 call_virga.py >> marcs_debug.log'
      call system(trim(virga_cmd)) !runs virga on the PT/condensate profile

C Single unified read: Virga always writes all three sections (CNDNSA
C qc+qt, LATENT sedflux, CLOUDS opacity) regardless of which of these
C flags are on, only readin to MARCS is goverend by the flags
      open(unit=255, file='virga_output.dat', status='old')
      read(255,*) dummy_header

      read(255,*) dummy_header
      do i=1,nr_cond
        read(255,'(A)') mmr_name
        if (trim(mmr_name).ne.trim(condensates(i))) then
          write(*,*) 'virga_output.dat (CNDNSA) order mismatch: ',
     >      'expected ',trim(condensates(i)),' got ',trim(mmr_name)
          stop 'check virga_output.dat against virga_condensates.dat'
        endif
        do k=1,ntau
          read(255,*,iostat=virga_ios) mmr_c_in(k,i), mmr_t_in(k,i)
          if (virga_ios.ne.0) then
            write(*,*) 'error reading virga_output.dat (CNDNSA) for ',
     >        trim(condensates(i)),' depth',k,' of',ntau
            stop 'virga_output.dat is malformed or truncated (CNDNSA)'
          endif
        enddo
      enddo
      read(255,*) dummy_header

      read(255,*) dummy_header
      do i=1,nr_cond
        read(255,'(A)') mmr_name
        if (trim(mmr_name).ne.trim(condensates(i))) then
          write(*,*) 'virga_output.dat (LATENT) order mismatch: ',
     >      'expected ',trim(condensates(i)),' got ',trim(mmr_name)
          stop 'check virga_output.dat against virga_condensates.dat'
        endif
        do k=1,ntau
          read(255,*,iostat=virga_ios) sedflux_in(k,i)
          if (virga_ios.ne.0) then
            write(*,*) 'error reading virga_output.dat (LATENT) for ',
     >        trim(condensates(i)),' depth',k,' of',ntau
            stop 'virga_output.dat is malformed or truncated (LATENT)'
          endif
        enddo
      enddo
      read(255,*) dummy_header

      if (clouds.eq.1) then
      read(255,*) dummy_header
      x_virga = 0.
      s_virga = 0.
      do j=1,nwtot
        do k=1,ntau
          read(255,*,iostat=virga_ios) dummy_wn,dummy_P,
     >     x_virga(k,j), s_virga(k,j)
          if (virga_ios.ne.0) then
           write(*,*) 'error reading virga_output.dat (CLOUDS) at',
     >      ' wavelength',j,' of',nwtot,' depth',k,' of',ntau,
     >      ' iostat=',virga_ios
           stop 'virga_output.dat is malformed, truncated, or the'//
     >      ' wrong shape (expected nwtot*ntau rows) -- check the'//
     >      ' virga run that produced it'
          endif
C WAVENUMBER-GRID GUARD (2026-11-24): dummy_wn should equal wnos(j)
C exactly -- virga2marcs_script.py echoes marcs_wnos.dat back
C unchanged -- so this catches a stale/mismatched virga_output.dat
C silently merging cloud opacity at the wrong wavelength.
          if (abs(dummy_wn-wnos(j)).gt.1.d-6*abs(wnos(j))) then
            write(*,*) 'VIRGA WAVENUMBER-GRID MISMATCH at j=',j,
     >        ' k=',k,': file has',dummy_wn,' marcs expects',wnos(j)
            stop 'virga_output.dat wavenumber grid does not match'//
     >        ' marcs wnos -- stale or mismatched virga_output.dat'
          endif
        end do
      enddo
      read(255,*) dummy_header
      endif
C x_virga/s_virga are now ramped by virga_frac_cond at the OPAC merge
C (~line 7392), same as LATENT/CNDNSA -- done, 2026-11-27.
C TODO (later, not yet useful without a converged model to restart):
C persist x_virga_old/s_virga_old to disk like krome_flux_rad.dat, so
C the blend above survives across separate SLURM invocations too.
      close(255)
C CLOUD_BLEND: in use = (1-b)*in use + b*new for all VIRGA outputs, so
C a cloud fades in/out over several updates; no effect once converged.
      if (.not.allocated(blend_mmr_cond)) then
        allocate(blend_mmr_cond(ndp,nr_cond))
        allocate(blend_mmr_total(ndp,nr_cond))
        allocate(blend_sedflux(ndp,nr_cond))
        allocate(blend_x_cloud(ndp,nwreal), blend_s_cloud(ndp,nwreal))
        blend_mmr_cond = mmr_c_in
        blend_mmr_total = mmr_t_in
        blend_sedflux = sedflux_in
        blend_x_cloud = x_virga
        blend_s_cloud = s_virga
      endif
C Largest change of the new VIRGA cloud against the one in use,
C relative to the largest value in use: 0 means the cloud has settled.
      cloud_change_opac = maxval(abs(x_virga-blend_x_cloud))
     >  /max(maxval(blend_x_cloud),1.d-300)
      cloud_change_cond = maxval(abs(mmr_c_in-blend_mmr_cond))
     >  /max(maxval(blend_mmr_cond),1.d-300)
      blend_mmr_cond = (1.d0-cloud_blend_weight)*blend_mmr_cond
     &  + cloud_blend_weight*mmr_c_in
      blend_mmr_total = (1.d0-cloud_blend_weight)*blend_mmr_total
     &  + cloud_blend_weight*mmr_t_in
      blend_sedflux = (1.d0-cloud_blend_weight)*blend_sedflux
     &  + cloud_blend_weight*sedflux_in
      blend_x_cloud = (1.d0-cloud_blend_weight)*blend_x_cloud
     &  + cloud_blend_weight*x_virga
      blend_s_cloud = (1.d0-cloud_blend_weight)*blend_s_cloud
     &  + cloud_blend_weight*s_virga
      mmr_c_in = blend_mmr_cond
      mmr_t_in = blend_mmr_total
      sedflux_in = blend_sedflux
      x_virga = blend_x_cloud
      s_virga = blend_s_cloud
      open(unit=7790, file='marcs_debug.log', position='append')
      write(7790,'(A,I5,A,1P2E11.3)') 'CLOUD_BLEND it',it_outer,
     >  ' max rel change new vs in use: opacity, condensate',
     >  cloud_change_opac, cloud_change_cond
      close(7790)

C Ramp length from condensate strength (floored, capped to iterations
C left), then virga_frac_cond. Driven by CNDNSA's condensate mmr when it's
C on; falls back to LATENT's sedimentation flux (same underlying virga
C output, just a different proportional quantity) when only LATENT is.
      if (cndnsa.eq.1) then
        do k=1,ntau
          cond_strength(k) = sum(mmr_c_in(k,:))
        enddo
      else if (latent.eq.1) then
        do k=1,ntau
          cond_strength(k) = sum(abs(sedflux_in(k,:)))
        enddo
C CLOUDS-only runs never set virga_frac_clouds (stayed 0 = no cloud
C opacity); mmr_c_in is always read, so ramp from it here too.
      else if (clouds.eq.1) then
        do k=1,ntau
          cond_strength(k) = sum(mmr_c_in(k,:))
        enddo
      endif
      if (cndnsa.eq.1 .or. latent.eq.1 .or. clouds.eq.1) then
      cond_strength_max = maxval(cond_strength)
      iterations_remaining = itmax_outer - it_outer + 1
      warn_truncated = .false.
      do k=1,ntau
        if (cond_strength(k).le.0.d0) then
          target_length = 1
        else
          target_length = max(virgaramp_min,
     >      nint(virgaramp * cond_strength(k) / cond_strength_max))
        endif
        ramp_length(k) = min(target_length, iterations_remaining)
        if (ramp_length(k).lt.target_length) warn_truncated = .true.
      enddo
      if (warn_truncated) then
        open(unit=7790, file='marcs_debug.log', position='append')
        write(7790,*) 'WARNING: virga ramp truncated below its target',
     >    ' at iteration',it_outer,'/',itmax_outer,' --',
     >    iterations_remaining,'iterations remained.'
        close(7790)
      endif
      do k=1,ntau
        virga_frac_cond(k) = min(1.0d0,
     >    dble(virga_ramp_it)/dble(ramp_length(k)))
      enddo
C CLOUDS_SEPARATE_RAMP: same per-layer condensate-strength scaling,
C own target rate (virgaramp_clouds) -- CNDNSA/LATENT keep using
C virga_frac_cond above, unaffected.
      do k=1,ntau
        if (cond_strength(k).le.0.d0) then
          target_length_clouds = 1
        else
          target_length_clouds = max(virgaramp_min,
     >      nint(virgaramp_clouds * cond_strength(k)
     >      / cond_strength_max))
        endif
        ramp_length_clouds(k) = min(target_length_clouds,
     >    iterations_remaining)
        virga_frac_clouds(k) = min(1.0d0,
     >    dble(virga_ramp_it)/dble(ramp_length_clouds(k)))
      enddo
C onemor confirmation pass: test real, full-strength physics before
C letting the model declare convergence, regardless of ramp progress.
C ONEMOR_FREEZE (2026-12-01): onemor never fires for frozen-location
C runs (icalc_cloud forced 0 for it>1 below), so this override never
C reached them -- the single it=1 computation stayed at whatever the
C ramp's first rung gave, not full magnitude. Bypass the ramp outright
C when frozen; it's a one-shot computation, not a multi-iteration one.
C DYNAMIC: no ramp, the recomputed cloud always has full strength.
      if (.true.) then
        virga_frac_cond = 1.0d0
        virga_frac_clouds = 1.0d0
      endif
      endif

      if (latent.eq.1) then
      open(unit=254, file='sedflux_diag.dat', status='replace')
      write(254,*) 'layer T[K] ptot[dyn/cm2]'
      do i=1,nr_cond
        write(254,*) 'Condensate: ', trim(condensates(i))
        write(254,*) 'layer  sedflux[g/cm2/s]'
        do k=1,ntau
          write(254,*) k, sedflux_in(k,i)
        enddo
      enddo
      close(254)
      endif

      if (cndnsa.eq.1) then
C Static per-condensate molar mass + elemental stoichiometry.
      elem_depletion = 0.d0
      open(unit=250, file='virga_condensate_stoich.dat',status='old')
      do i=1,nr_cond
        read(250,*) stoich_name, stoich_molmass, n_elem_this
        if (trim(stoich_name).ne.trim(condensates(i))) then
          write(*,*) 'virga_condensate_stoich.dat order mismatch:',
     >      ' expected ',trim(condensates(i)),' got ',
     >      trim(stoich_name)
          stop 'check virga_condensate_stoich.dat against'//
     >     ' virga_condensates.dat'
        endif
        do ie=1,n_elem_this
          read(250,*) elem_sym_tmp, elem_count_tmp
          eindex=0
          do n=1,natms
            if (trim(abcname(n)).eq.trim(elem_sym_tmp)) then
              eindex=n
              exit
            endif
          enddo
          if (eindex.eq.0) then
            write(*,*) 'depletion element not in abcname: ',
     >        trim(elem_sym_tmp)
            stop 'check virga_condensate_stoich.dat against abcname'
          endif
C Ackerman & Marley (2001): qt (vapor+condensate) only ever decreases
C with altitude above the cloud base -- nothing makes it recover. So
C depletion = deep total minus CURRENT vapor (qt-qc), not local
C condensate alone, or layers above the cloud wrongly see full
C strength again the moment local condensate happens to be zero.
          qt_deep = mmr_t_in(ntau,i)
          do k=1,ntau
            mmr_lost = qt_deep - (mmr_t_in(k,i) - mmr_c_in(k,i))
            mmr_lost = max(mmr_lost, 0.d0)
            elem_depletion(eindex,k) = elem_depletion(eindex,k)
     >        + virga_frac_cond(k) * elem_count_tmp * mmr_lost
     >          * avogadro / stoich_molmass
          enddo
        enddo
      enddo
      close(250)

C f_gas(n,k) and the depleted elemental abundance GGCHEM will read.
      do k=1,ntau
        do n=1,natms
          if (atomic_mass(n).le.0.d0) cycle
          f_gas_val = 1.d0 - elem_depletion(n,k) * xmh
     >      * mean_mass_per_H / 10.d0**(abinit(n)-12.d0)
          f_gas_val = max(f_gas_val, 1.d-10)
          abundforgg_depleted(n,k) = abinit(n) + log10(f_gas_val)
        enddo
      enddo

C ------------ SECOND GGCHEM PASS, DEPLETED ABUNDANCES ------------
C Live: ppallmol_cond/ppallat_cond keep the pre-depletion (seed) values
C for diagnostics, then GGCHEM is called again with abundforgg_depleted
C and its full set of outputs (ppel/ggmu/ggrho/ro/ppallmol/ppallat/etc,
C same copy-out as the seed pass above) is kept -- so KROME/opacity/the
C rest of the model now see the depleted chemistry for this cycle.
      DO K=1,NTAU
        KL=K
        ppallmol_cond(k,:) = ppallmol(k,:)
        ppallat_cond(k,:) = ppallat(k,:)
            call GGCHEM(k,t(k),ptot(k),.True.)
            ppel(k) = ppelGG
C PE-FLOOR (2026-11-22, pass 2): same fix as above -- see that note.
      IF (K.EQ.1 .AND. ppel(1).LT.1.0D-20) THEN
        open(unit=7790, file='marcs_debug.log', position='append')
        WRITE(7790,97703) ppel(1)
        close(7790)
97703   FORMAT('PEFLOOR2b: layer 1 ggchem ppel=',E13.5,
     &    ' below floor, substituting 1.6D-78')
        ppel(1)=1.6D-78
      ENDIF
            ggmu(k) = ggmuk
            mu_metpe(k) = ggmuk * 1.66053906660d-24
            ggrho(k) = ggrhok
            ppsum(k) = ppsumk
            ppappsum(k) = ppappsumk
            ppnonappsum(k) = ppnonappsumk
            ppat1sum(k) = ppat1sumk
            ppat2sum(k) = ppat2sumk
            ppmolsum(k) = ppmolsumk
            ppgs(k) = ppgsk
            tg(k) = tgk
            pges(k) = pgesk
            ro(k) = ggrho(k)
            f1_dt(k) = f1gg
            f5_dt(k) = f5gg
            rC(k) = rCgg
            rMg(k) = rMggg
            rAl(k) = rAlgg
            rSi(k) = rSigg
            rHe(k) = rHegg
            ro_dt(k) = ggrhok
      enddo

C Diagnostic dump: per-layer f_gas/abundance shift for every depleted
C element, plus the condensate's own gas partial pressure before/after
C depletion (ppallmol_cond is now the pre-depletion seed value, and
C live ppallmol is the post-depletion value actually used downstream).
      open(unit=252, file='cndnsa_diag.dat', status='replace')
      write(252,*) 'layer T[K] ptot[dyn/cm2]'
      do n=1,natms
        if (maxval(elem_depletion(n,:)).gt.0.d0) then
          write(252,*) 'Element: ', trim(abcname(n))
          write(252,*) 'layer  f_gas  abinit  abundforgg_depleted',
     >      '  virga_frac_cond'
          do k=1,ntau
            f_gas_val = 1.d0 - elem_depletion(n,k) * xmh
     >        * mean_mass_per_H / 10.d0**(abinit(n)-12.d0)
            write(252,*) k, max(f_gas_val,1.d-10), abinit(n),
     >        abundforgg_depleted(n,k), virga_frac_cond(k)
          enddo
        endif
      enddo
      do i=1,nr_cond
        write(252,*) 'Condensate: ', trim(condensates(i))
        write(252,*) 'layer  ppallmol_seed  ppallmol_depleted'
        do k=1,ntau
          write(252,*) k, ppallmol(k,cond_molidx(i)),
     >      ppallmol_cond(k,cond_molidx(i))
        enddo
      enddo
      close(252)
C ------------ DEPLETED RECALC DONE ------------
      endif
      endif
C     Header Pressure WAbs. Coeff Sca. Coeff
C     Updating stuff for ggchem
      DO K=1,NTAU
        partpp(k,0) = ppallat(k,1)
         partpp(k,2) = (ppallmol(k,1) /3.7095D3/T(K) )**2 /RO(K)
         XNHE = abmarcs(2,k) / (XMH*XMY(k))

         partpp(k,17) = 1.38053e-16 * T(K) * XNHE
         partpp(k,17)=
     *     partpp(k,2)*partpp(k,17)/( 3.7095D3 * T(K) )**2
         partpp(k,17) = partpp(k,17) * RO(K)
         PHE = partpp(K,17)
         P6_JON(K) = xmettryck(k,1)+0.42*PHE+0.85*ppallmol(k,1)     
      end do
C ------------ USING KROME TO COMPUTE NON-EQ CHEMISTRY------------

      if (krome_on.eq.1) then
       call krome_solve(ntau,T,ptot)
      endif
      endif
C ------------ KROME DONE------------

      !MOLH=MOLM
      molh=0


C     ADS: Code that matches the ggchem index to the read in molnames
C     Idea: call ggchem once to generate ggchem index of molnames and atnames for partial pressures
C     in ggchem. We will then try to match these to those in mol_names.dat, where we could have 
C     molnames or atomnames inside. The order defined there is the order in which the opacities are
C     processed and read in. The order in mol_names.dat can be whatever.

C     Lets now search for the ggchem index of our species      
      if (.not. ggchem_index_read) then
C           Note: we only need to do this once!!
      do nm=1,molno
        is_krome_not(nm) = .FALSE.
        krome_not_idx(nm) = 0
      end do
      do nm=1, molno
          species_found = .FALSE.
C         We first try to match the species to a molecule
C         Species can be in mixed uppercase and lowercase to be matched to GGchem
          molloop: do imol = 1, 543
             shn = trim(upper(molnames_new(nm)))
             if (trim(molnames(imol)) == shn) then
                  ggchem_index(nm) = imol
                  ggchem_mol(nm) = .TRUE.
                  species_found = .TRUE.
                  exit molloop
             endif
          end do molloop
C         We then check if our species is an atom          
          atmloop: do iatm = 1, 22
             shn = trim(molnames_new(nm))
             if (trim(atnames(iatm)) == shn) then
                  ggchem_index(nm) = iatm
                  if (.not. species_found) then
                        ggchem_mol(nm) = .FALSE.
                        species_found = .TRUE.
                  else
                        print*,' Species could be ',
     &                     'atom or molecule! Check: '
     &                     ,nm,molnames_new(nm)                    
                        STOP 'Check species name in mol_names.dat'
                  endif
                  exit atmloop
             endif
          end do atmloop
          if (.not. species_found) then
            if (krome_on.eq.1) then
              kromeloop: do ikn=1,krome_not_count
                if (trim(upper(krome_not_cnames(ikn))) .eq.
     &              trim(upper(molnames_new(nm)))) then
                  is_krome_not(nm) = .TRUE.
                  krome_not_idx(nm) = ikn
                  species_found = .TRUE.
                  exit kromeloop
                end if
              end do kromeloop
            end if
            if (.not. species_found) then
              print*,' species not in ggchem or krome-only list: '
     &           ,nm,molnames_new(nm)
              print*,' Species not found in krome or ggchem.',
     &           ' Potential solutions:'
              print*,' 1) turn on NONEQ=1 if it is 0 by accident',
     &           ' (krome-only species are only recognized when',
     &           ' krome_solve has run at least once)'
              print*,' 2) use a krome network that contains',
     &           ' this species'
              print*,' 3) remove this species from mol_names.dat',
     &           ' if you intend to run only equilibrium chemistry'
              STOP 'Check species name in mol_names.dat'
            end if
          endif
      end do
      ggchem_index_read = .TRUE.
      endif
      write(file_id,'(i2)') iter
      file_name = 'ppress_' // trim(adjustl(file_id)) // '.dat'
      open(unit=23962, file=file_name, status='replace')
      file_name = 'sumop_' // trim(adjustl(file_id)) // '.dat'
      open(unit=23963, file=file_name, status='replace')
C      open(unit=23975, file='osplots.dat', status='replace')

      if(larciv.eq.1)then
               open(unit=424,file='kappa_plot.dat',status='replace')
               open(unit=430,file='opplot.dat',status='replace')
               ltop = 44
               write(424,426)ltop, t(ltop), nwtot
426            format(' ltop =',i3,' temp = ',f8.2,' nwtot =',i9)
               write(424,*)' molecule number and name etc in OS list:'
            write(424,428)
428         format
     *      ('name nm jvmax wl_mu{op_first/last/max}',
     *       ' wnmax_cm-1 akapmax sumop:')
      end if

      do nm=1, molno
       write(23962,*) molnames_new(nm)
       write(23963,*) molnames_new(nm)
          do it=1, ntau
            sumop(nm,it) = 0.
            sumkap(nm,it) =0.
            akapmax(it) = 0.
          end do
          
          opjv(:,:) = 0.
          call opac_wrapper_interp(ptot, t, nm, opjv, ntau)
          if (molnames_new(nm)=='CH4') then
          if (nch4 == 1) then
            open(unit=423, file='fch4.dat', readonly)
            read(423, *) fch4
            close(423)
            opjv(:,:) = fch4 * opjv(:,:)
          end if
          end if
          jvfirst = 0
          jvlast = 0
          locfirst = 0
          lop10 = 0
          do  jv=1,nwtot
            jvn = min(nwtot-1,jv)
            jvpr = max(1,jv-1)
            dw = (wnos(jvn)-wnos(jvpr))/2.

C ....printout for understanding and plotting the opacities
            if(larciv.eq.1)then
              if(opjv(jv,ltop).gt.0.0 .and. locfirst.eq.0) then   ! first opacity gt 0
                       jvfirst = jv
                       locfirst = 1
              end if
                        do i=1,11
                        nmi = i
                        if(nm.eq.nmid(i)) go to 3401
                        go to 3402
                        end do
3401                    continue
                       if(lop10.eq.50) then !average over say 10 frequencies
                       write(430,*) 'nmi,iop wnav(iop),opav(nmi,iop) = '
                       iop = iop+1
                       opav(nmi,iop) = 0.
                       wnav(iop) = 0.
                       lop10 = 0
                       do jop = 0,49
                       opav(nmi,iop) = 
     &                         opav(nmi,iop) + opjv(jvn-jop,ltop)
                       wnav(iop) = wnav(iop) + wnos(jvn-jop)
                       end do
                       opav(nmi,iop) = opav(nmi,iop)/50.
                       wnav(iop) = wnav(iop)/50.
                       write(430,3410) 
     *                    nmi,iop,wnav(iop),1.e4/wnav(iop),opav(nmi,iop)
3410                   format('1.loop',2i4,f10.2,f10.6,1pe12.3)
                       end if
                       lop10 = lop10 + 1
3402                    continue
              if(opjv(jv,ltop) .eq. 0.0) jvlast = jv    ! when the rest of opacities are 0
            end if
C ....the plot            

            jvs=nwtot
            jvl = nwtot-jv + 1
            if (jvl/nops*nops == jvl) jvs = jvl

            do it=1, ntau
                  TRIX=T(it)*RO(it)
                  if (is_krome_not(nm)) then
                      if (jv==1) then
                       write(23962,*) krome_not_pp(it,krome_not_idx(nm))
                      end if
                        ppx_os = krome_not_pp(it,krome_not_idx(nm))
                  else if (ggchem_mol(nm)) then
                        if (jv==1) then
                        write(23962,*) ppallmol(it,ggchem_index(nm))
                        end if
                        ppx_os = ppallmol(it,ggchem_index(nm))
                  else
                        ppx_os = ppallat(it,ggchem_index(nm))
                  endif
                  px_os = ppx_os / TRIX*1.20274D-8

                  akapmol(it) = opjv(jv,it)
                  if(it.eq.ltop .and. akapmol(it) .gt. akapmax(it)) then
                        akapmax(it) = akapmol(it)
                        jvmax = jvn
                        wnmax = wnos(jvn)
                  end if
                  sumop(nm,it) = sumop(nm,it) + akapmol(it)*dw
                  conos(it,jvl) =
     &            px_os*akapmol(it) + conos(it,jvl)
                  sumkap(nm,it) =
     &            sumkap(nm,it) + akapmol(it)*px_os*dw
            end do
          end do 

          write(23962, *) 
          do it=1, ntau
          write(23963, *) sumop(nm, it)
          end do
           if (larciv.eq.1) then
            write(424,427)molnames_new(nm),nm,jvmax
     &            ,1.e4/wnos(jvfirst),1.e4/wnos(jvlast),1.e4/wnmax
     &            ,wnmax,akapmax(ltop),sumop(nm,ltop)
           end if
      end do
           if (larciv.eq.1) then
              do i=1,11
              write(430,432)molnames_new(nmid(i)),nmid(i)
     &            ,1.e4/wnos(jvfirst),1.e4/wnos(jvlast)
     &            ,opav(i,1)
              write(430,*) 'i,iop = ',i,iop
              do j=1,50
              if (j.le.50)
     &          write(430,431)i,nmid(i),1.e4/wnav(j),wnav(j),opav(i,j)    
              end do
              end do
           end if  
        close(424)
        close(430)
        write(23963,*) 
      close(23962)
      close(23963)
427           format(2x,a4,1x,i3,i6,3f10.6,f10.2,1p2e12.3)
431           format(2i3,f10.6,f10.2,1p11e12.3)
432           format(2x,a4,1x,i3,3f10.6,f10.2,1p2e12.3)

      FIRST = .FALSE.

      contains
      function upper(strIn) result(strOut)
      ! Adapted from http://www.star.le.ac.uk/~cgp/fortran.html (25 May 2012)
      ! Original author: Clive Page

      implicit none

      character(len=*), intent(in) :: strIn
      character(len=len(strIn)):: strOut
      integer :: i,j

      do i = 1, len(strIn)
            j = iachar(strIn(i:i))
            if (j>= iachar("a") .and. j<=iachar("z") ) then
                  strOut(i:i) = achar(iachar(strIn(i:i))-32)
            else
                  strOut(i:i) = strIn(i:i)
            end if
      end do

      end function upper

      END
C
C
      FUNCTION TG01B(II,ND,N,X,F,D,XX)
      implicit real*8 (a-h,o-z)
c      IMPLICIT REAL*8 (A-H),(O-Z)
      DIMENSION X(ND),F(ND),D(ND)
      COMMON /TG01BA/I1,IN,KK
      DATA I1,IN/1,1/
C ROUTINE TO CALCULATE VALUE FXX OF SPLINE IN POINT XX WHEN N KNOTS
C (XI,FI) WITH DERIVATIVE DI ARE GIVEN.
C II<0 => SEARCH THE WHOLE RANGE. II >= 0 => FUNCTION HAS PREVIOUSLY 
C BEEN ENNTERED WITH A SMALLER VALUE OF XX.
C COMMON VALUES I1 AND IN CONTROLS WHAT TO DO IF XX IS OUTSIDE X INTERVAL.
C
C II NEGATIVE, RESET
      IF(II.LT.0) KK=2  
C   
C CHECK IF OUTSIDE  
      IF(XX.LT.X(1)) GOTO 110   
      IF(XX.GT.X(N)) GOTO 120   
      DO 100 K=KK,N 
      IF(XX.LT.X(K)) GOTO 101   
100   CONTINUE  
      KK=N  
      GOTO 102  
101   KK=K  
C   
C CALCULATE FUNCTION
102   DX=X(KK)-X(KK-1)  
      DF=F(KK)-F(KK-1)  
      P=(XX-X(KK-1))/DX 
      Q=1.-P
      TG01B=Q*F(KK-1)+P*F(KK)+P*Q*  
     & (Q*(D(KK-1)*DX-DF)-P*(D(KK)*DX-DF))
1021  FORMAT(I3,1P5E13.5)
      RETURN
C   
C BEFORE X(1)   
110   TG01B=0.  
      IF(I1.LE.0) RETURN
      TG01B=F(1)
      IF(I1.EQ.1) RETURN
      TG01B=TG01B+(XX-X(1))*D(1)
      IF(I1.EQ.2) RETURN
      DX=X(2)-X(1)  
      D2=2.*(3.*(F(2)-F(1))/DX**2-(2.*D(1)+D(2))/DX)
      TG01B=TG01B+.5*(XX-X(1))**2*D2
      IF(I1.EQ.3) RETURN
      D36=(D(1)+D(2)-2.*(F(2)-F(1))/DX)/DX**2   
      TG01B=TG01B+(XX-X(1))*(XX-X(1))**2*D36
      RETURN
C   
C AFTER X(N)
120   TG01B=0.  
      IF(IN.LE.0) RETURN
      TG01B=F(N)
      IF(IN.EQ.1) RETURN
      TG01B=TG01B+(XX-X(N))*D(N)
      IF(IN.EQ.2) RETURN
      DX=X(N)-X(N-1)
      D2=2.*(-3.*(F(N)-F(N-1))/DX**2+(2.*D(N)+D(N-1))/DX)   
      TG01B=TG01B+.5*(XX-X(N))**2*D2
      IF(IN.EQ.3) RETURN
      D36=(D(N)+D(N-1)-2.*(F(N)-F(N-1))/DX)/DX**2   
      TG01B=TG01B+(XX-X(N))*(XX-X(N))**2*D36
      END
C
C
C
      function second()
      implicit real*8 (a-h,o-z)
c  Added by Bjorn S. Nilsson, nbi, on 19-Feb-1991;  for DEC-stations
c      real times(2)
c      second = etime(times)
      second=0
      return
      end
C
C
C      FUNCTION SECOND(TIME0)
C  This routine returns seconds used in floating format.
C  The routine is highly machine dependent !
C  This version is for VAX.
C
C      DATA ICALL/0/ 
C      IF(ICALL.EQ.0) CALL LIB$INIT_TIMER()  
C      ICALL=1
C      CALL LIB$STAT_TIMER(2,LCSEC)  
C      SECOND=0.01*DFLOAT(LCSEC)  
C      RETURN
C      END
C
!-----------------------------------------------------------------------
! GETTIME: Prints total accumulated time and time spent since last call
! Juncher 2015
! UGJ, 2019: etime is a real*4 routine and variables have to be defined
! as such implicit as well as explicit in order to work.
!-----------------------------------------------------------------------
      subroutine gettime(io)
      
      implicit real*4 (a-h,o-z)
      include 'parameter.inc'
      integer :: tot_hour, tot_min, tot_sec
      real*4, save, dimension(2):: time_0, time_last, time_now
      
      if(io .eq. 0) then
        call etime(time_last)
        time_0 = time_last
      else
        call etime(time_now)

        tot_hour = int((time_now(1)-time_0(1))/3600.)
        tot_min  = int((time_now(1)-time_0(1)-tot_hour*3600.)/60.)
        tot_sec  = int(time_now(1)-time_0(1)-tot_hour*3600.-tot_min*60.)
        
        time_last = time_now
        
        if(io .eq. 1) then
          write(*,'(a19,i2,2(a1,i2.2))')' Total time spent: ',
     *      tot_hour, ':', tot_min, ':', tot_sec
        end if
      end if

      return
      end


      SUBROUTINE SCALEMOD
      implicit real*8 (a-h,o-z)
C
C This routine scales all parameters in one model to a model with another
C number of depth points. The (new) tau-scale from the input file is in
C common TAUC, and the variables to be scaled are those in common STATEC
C
      include 'parameter.inc'
C
      DIMENSION W(3,NDP),SX(NDP),SXDER(NDP)
C
      COMMON /STATEC/PR(NDP),PT(NDP),P(NDP),G(NDP),Z(NDP),D(NDP),
     &V(NDP),FC(NDP),PE(NDP),T(NDP),TAULN(NDP),ROSTAT(NDP),
     &NTAU,ITER
      COMMON /TAUC/TAU(NDP),DTAULN(NDP),JTAU
      COMMON /TG01BA/I1,IN,KK
      COMMON /CMOLRAT/ FOLD(NDP,8),MOLOLD,KL
C
C      DATA I1,IN/2,2/ !0~F==0. outside interpolation interval
C                      1~F==value in first (last) point -||-
C                      2~F from linear extrapolation -||-
C ---------------- ***************** ----------------------------  
C CALCULATE log-log SPLINE DERIVATIVES of variables in STATEC
C
C SxDER IS THE DERIVATIVE IN ALL NTAU NODES WHEN
C TAULN AND SxK ARE GIVEN 
C Calculate interpolated values at depths of new tauscale. Save
C in STATEC and TAUC

      
      if (ntau.gt.ndp) STOP  ' increase dimension ndp '
      I1 = 2
      IN = 2
          DO 1 K=1,NTAU
1         Sx(K) = LOG(P(K))
          CALL TB04A(NTAU,tauln,SX,SXDER,W)
          DO 11 K=1,JTAU
          X = LOG(TAU(K))
11        P(K)=EXP(TG01B(-1,NDP,NTAU,TAULN,SX,SXDER,X))
          DO 4 K=1,NTAU
4         Sx(K) = LOG(PE(K))
          CALL TB04A(NTAU,tauln,SX,SXDER,W)
          DO 14 K=1,JTAU
          X = LOG(TAU(K))
14        PE(K)=EXP(TG01B(-1,NDP,NTAU,TAULN,SX,SXDER,X))
C
          DO 5 K=1,NTAU
5         Sx(K) = LOG(T(K))
          CALL TB04A(NTAU,tauln,SX,SXDER,W)
          DO 15 K=1,JTAU
          X = LOG(TAU(K))
15        T(K)=EXP(TG01B(-1,NDP,NTAU,TAULN,SX,SXDER,X))
C
C
      IF (MOLOLD.EQ.1) THEN
         DO 26 M=1,8
          DO 6 K=1,NTAU
6         Sx(K) = LOG(FOLD(K,M))
          CALL TB04A(NTAU,tauln,SX,SXDER,W)
          DO 16 K=1,JTAU
          X = LOG(TAU(K))
16        FOLD(K,M)=EXP(TG01B(-1,NDP,NTAU,TAULN,SX,SXDER,X))
26       CONTINUE
      END IF
C
      NTAU=JTAU
      DO 20 K=1,NTAU
20    G(K)=G(1)
C20    TAULN(K)=LOG(TAU(K))
C
      
      
301   FORMAT(I3,1P5E11.3,0PF8.0)
C
      RETURN
      END
c
c
      SUBROUTINE TB04A(N,X,F,D,W)
      implicit real*8 (a-h,o-z)
C
      DIMENSION X(N),F(N),D(N),W(3,N)   
C   
C THIS VERSION OF TB04A IS COMPATIBLE WITH RKU*HARWELL.TB04A, BUT   
C FOR UNKNOWN REASONS 30 % FASTER.  770815
C INPUT ARE X(I), FUNCTION VALUE IN N KNOTS. THEN THE DERIVATIVE IS 
C CALCULATED IN THE KNOTS. W=0 AT SUCCESFULL RETURN, OTHERWISE W=1.
C X(I) SHOULD BE IN STRICTH INCREASING ORDER, X1<X2<...<XN.
C         
C FIRST POINT   
      CXB=1./(X(2)-X(1))
      CXC=1./(X(3)-X(2))
      DFB=F(2)-F(1) 
      DFC=F(3)-F(2) 
      W(1,1)=CXB*CXB
      W(3,1)=-CXC*CXC   
      W(2,1)=W(1,1)+W(3,1)  
      D(1)=2.*(DFB*CXB*CXB*CXB-DFC*CXC*CXC*CXC) 
C   
C INTERIOR POINTS   
      N1=N-1
      DO 100 K=2,N1 
      CXA=CXB   
      CXB=1./(X(K+1)-X(K))  
      DFA=DFB   
      DFB=F(K+1)-F(K)   
      W(1,K)=CXA
      W(3,K)=CXB
      W(2,K)=2.*(CXA+CXB)   
      D(K)=3.*(DFB*CXB*CXB+DFA*CXA*CXA) 
100   CONTINUE  
C   
C LAST POINT
      W(1,N)=CXA*CXA
      W(3,N)=-CXB*CXB   
      W(2,N)=W(1,N)+W(3,N)  
      D(N)=2.*(DFA*CXA*CXA*CXA-DFB*CXB*CXB*CXB) 
C   
C ELIMINATE AT FIRST POINT  
      C=-W(3,1)/W(3,2)  
      W(1,1)=W(1,1)+C*W(1,2)
      W(2,1)=W(2,1)+C*W(2,2)
      D(1)=D(1)+C*D(2)  
      W(3,1)=W(2,1) 
      W(2,1)=W(1,1) 
C   
C ELIMINATE AT LAST POINT   
      C=-W(1,N)/W(1,N-1)
      W(2,N)=W(2,N)+C*W(2,N-1)  
      W(3,N)=W(3,N)+C*W(3,N-1)  
      D(N)=D(N)+C*D(N-1)
      W(1,N)=W(2,N) 
      W(2,N)=W(3,N) 
C   
C ELIMINATE SUBDIAGONAL 
      DO 110 K=2,N  
      C=-W(1,K)/W(2,K-1)
      W(2,K)=W(2,K)+C*W(3,K-1)  
      D(K)=D(K)+C*D(K-1)
110   CONTINUE  
C   
C BACKSUBSTITUTE
      D(N)=D(N)/W(2,N)  
      DO 120 KK=2,N 
      K=(N+1)-KK
      D(K)=(D(K)-W(3,K)*D(K+1))/W(2,K)  
120   CONTINUE  
C   
      RETURN
      END

************************************************************************
c routine that calls GGChem
c updated jan 2021
c BCE
c Takes as arguments:
c k - the atmosphere layer number
c temp - temperature of the atmospheric layer (Kelvin)
c pgas - gas pressures at the layer
c
c Input for GGchem is written in marcs2ggchem.in file.
c GGchem is called with model dimension 0, with a single temperature
c and pressure. For now it is also called with a typical solar
c abundance initially.
c 
c marcs2gg_presmo.dat and marcs2gg_part.dat have correspondence
c between molecular ids in MARCS and GGchem for the PRESMO array
c and the PARTP/PARTPP arrays.
c 
c GGchem_ppel contains overall output from GGchem (it is written in
c ggchems main.f ) such as total electron pressure, total atom pressure
c and total molecular pressure. 
!
! Updated by BCE oct 22 to compute atomic fractions for continuum
! correctly
!
************************************************************************

      subroutine GGCHEM(k,temp,pgas,update_abund)
      
      implicit real*8 (a-h, o-z)
      include 'parameter.inc'     
      character*2, dimension(17) :: atmarcsnames
      character*2, dimension(83) :: atnames_gg
      character*4 abcname
      real*8, dimension(48) :: abundforgg
      real*8,intent(in) :: temp,pgas
      logical, intent(in) :: update_abund
      real*8 :: pphsum
      character atnames*2, molnames*8, molnames2*4
      character(len=2) :: Al, He, Si, C, Mg
      integer, dimension(500) :: Al_id, He_id, Si_id, 
     > C_id, Mg_id,H_id
      real*8, dimension(500) :: Al_x, He_x, Si_x, C_x, 
     > Mg_x, H_x 
      character*2000 pprdline
      character(len=200) :: ggline
      integer :: ggios
      integer :: dbg_ggchem_count
      character(len=40) :: dbg_ggchem_fname, dbg_ggchem_abfname
      save dbg_ggchem_count
      data dbg_ggchem_count /0/
      common /ggchemresults/
     > tgk,pgesk,ppelGG,ggmuk,ggrhok,ppsumk,ppappsumk,ppnonappsumk,
     > ppat1sumk,ppat2sumk,ppmolsumk,ppgsk,rhon_total, f1gg, f5gg,
     > rCgg, rMggg, rAlgg, rSigg, rHegg
      common /ggchempp/ppallat(ndp,22),ppallmol(ndp,543)
     >                ,rhonallat(ndp,22),rhonallmol(ndp,543)
     >                ,gg_partpp(ndp,400)
     >                ,ppat(22),ppmol(543)
     >                ,idmarcspres(32),idggchempres(32)
     >                ,idmarcspart(75),idggchempart(75)     
     >                ,atnames(22),molnames(543),molnames2(75)
      common /ggchembool/ iggcall

      common/ci5/abmarcs(18,ndp),anjon(18,5),h(5),part(18,5),dxi,
     *           f1,f2,f3,f4,f5,xkhm,xmh,xmy(ndp)
      common/ci1/fl2(5),parco(45),parq(180),shxij(5),tparf(4),
     *  xiong(16,5),eev,enamn(ndp),sumh(ndp),xkbol,nj(16),iel(16),
     *  summ(ndp),nel
      common/cabinit/abinit(natms),kelem(natms),nelem
      common/cabnames/abcname(natms)
      common /virga_depl/ abundforgg_depleted(natms,ndp),
     > elem_depletion(natms,ndp)
      logical ggchem_mol(maxosmol), ggchem_index_read
      integer ggchem_index(maxosmol), molno
      character(len=20) molnames_new(maxosmol)
      common /molupdate/ molnames_new,
     * ggchem_index,
     * molno, ggchem_mol, ggchem_index_read
      bar=1.Q+6
C abundforgg_depleted(n,k) defaults to abinit(n) every cycle (OSTABLOOK)
C and only differs where CNDNSA=1 has actually applied depletion.
      do n=1, 48
            abundforgg(n) = abundforgg_depleted(n,k)
      end do
      
      
      open(unit=546, file='abund_drift.in', status='replace')
      do n=1, 48
            if (n <36  .or. n==44 ) then
C more decimals: f6.2 rounding shifted N and O by about 1%
            write(546,'(a5,f12.6)') (abcname(n),abundforgg(n))
            
            end if
      end do
      close(546)
      
      open(unit=70, file='marcs2ggchem.in', status='replace')
      open(unit=71, file='marcs2ggchem_template.in', status='old')
      do
        read(71,'(a)',iostat=ggios) ggline
        if (ggios /= 0) exit
        write(70,'(a)') trim(ggline)
      end do
      close(71)
      write(70,*) temp, '                ! Tmax [K]'
      write(70,*) pgas/bar,'                   ! pmax [bar]'
      close(70)

C DBG-GGCHEMCOLD: capture the exact marcs2ggchem.in/abund_drift.in
C GGchem receives at suspiciously cold/tenuous conditions (matching the
C extrapolated top-layer regime where pp.dat later comes back with
C impossible exponents, e.g. E-460/E-931), so an isolated standalone
C GGchem run can be reproduced offline against the identical input.
      if (temp.lt.300.0d0) then
        dbg_ggchem_count = dbg_ggchem_count + 1
        if (dbg_ggchem_count.le.30) then
          write(dbg_ggchem_fname,'(A,I0,A)') 'ggchem_debug_',
     >      dbg_ggchem_count,'.in'
          call system('cp marcs2ggchem.in '//trim(dbg_ggchem_fname))
          write(dbg_ggchem_abfname,'(A,I0,A)') 'ggchem_debug_abund_',
     >      dbg_ggchem_count,'.in'
          call system('cp abund_drift.in '//trim(dbg_ggchem_abfname))
        endif
      endif

      call system('./GGchem/ggchem marcs2ggchem.in > ggchem_out.txt')

      open(unit=990,file='GGchem_ppel')
        read(990,*) Tg,pgesk,ppelGG,ggmuk,ggrhok,ggrhodust,ppsumk
     &     ,ppappsumk,ppnonappsumk,ppat1sumk,ppat2sumk,ppmolsumk
     &     ,ppgsk,rhon_total
      close(990)
      open(unit=809, file='./marcs2gg_partpp.dat')
             read(809,124) 
     * ((idmarcspart(m), idggchempart(m),molnames2(m)), m=1, 75)
124          format(i4,3x,i3,4x,a4)
      close(809)  
      if (update_abund) then
        !open(unit=321, file='ndensity.dat')
        !    read(321,*) (rhonallat(k,m),m=1,22)
        !    read(321,*) (rhonallmol(k,m), m=1,543)
        !close(321)
      !inrd — count of values successfully read so far; the outer loop runs until this reaches 22 (or 543)
      !iosrd — I/O status flag from each read call; non-zero means an error or end-of-file
      !ilenrd — length of the current line after stripping trailing spaces (len_trim)
      !ipprd — current position (character index) within the line; advances left-to-right as tokens are consumed
      !iqrd — end position of the current token; scans forward from ipprd until a space is hit, so pprdline(ipprd:iqrd-1) is the token text
      open(unit=707,file='pp.dat')
      inrd=0
      do while (inrd.lt.22)
        read(707,'(a)',iostat=iosrd) pprdline
        if (iosrd.ne.0) exit
        ilenrd=len_trim(pprdline)
        if (ilenrd.eq.0) cycle
        ipprd=1
        do while (ipprd.le.ilenrd.and.inrd.lt.22)
          do while (ipprd.le.ilenrd.and.
     >               pprdline(ipprd:ipprd).eq.' ')
            ipprd=ipprd+1
          end do
          if (ipprd.gt.ilenrd) exit
          iqrd=ipprd
          if (pprdline(iqrd:iqrd).eq.'*') then
            do while (iqrd.le.ilenrd.and.
     >                 pprdline(iqrd:iqrd).eq.'*')
              iqrd=iqrd+1
            end do
          else
            do while (iqrd.le.ilenrd.and.
     >                 pprdline(iqrd:iqrd).ne.' '.and.
     >                 pprdline(iqrd:iqrd).ne.'*')
              iqrd=iqrd+1
            end do
          end if
          inrd=inrd+1
          if (index(pprdline(ipprd:iqrd-1),'*').gt.0) then
            ppallat(k,inrd)=2.2D-308
          else
            read(pprdline(ipprd:iqrd-1),*,iostat=iosrd)
     >        ppallat(k,inrd)
            if (iosrd.ne.0) ppallat(k,inrd)=2.2D-308
          end if
          ipprd=iqrd
        end do
      end do
      inrd=0
      do while (inrd.lt.543)
        read(707,'(a)',iostat=iosrd) pprdline
        if (iosrd.ne.0) exit
        ilenrd=len_trim(pprdline)
        if (ilenrd.eq.0) cycle
        ipprd=1
        do while (ipprd.le.ilenrd.and.inrd.lt.543)
          do while (ipprd.le.ilenrd.and.
     >               pprdline(ipprd:ipprd).eq.' ')
            ipprd=ipprd+1
          end do
          if (ipprd.gt.ilenrd) exit
          iqrd=ipprd
          if (pprdline(iqrd:iqrd).eq.'*') then
            do while (iqrd.le.ilenrd.and.
     >                 pprdline(iqrd:iqrd).eq.'*')
              iqrd=iqrd+1
            end do
          else
            do while (iqrd.le.ilenrd.and.
     >                 pprdline(iqrd:iqrd).ne.' '.and.
     >                 pprdline(iqrd:iqrd).ne.'*')
              iqrd=iqrd+1
            end do
          end if
          inrd=inrd+1
          if (index(pprdline(ipprd:iqrd-1),'*').gt.0) then
            ppallmol(k,inrd)=2.2D-308
          else
            read(pprdline(ipprd:iqrd-1),*,iostat=iosrd)
     >        ppallmol(k,inrd)
            if (iosrd.ne.0) ppallmol(k,inrd)=2.2D-308
          end if
          ipprd=iqrd
        end do
      end do
                read(707,708) ((km,atnames(m)),m=1,22)
                read(707,*)
c               ifort mishandles format reversion across many records
c               when a single READ's final group is a partial multiple
c               of the repeat count (543 = 54*10 + 3) -- split into
c               full groups of 10 plus one trailing partial read.
                nfull=543/10
                nrem=543-nfull*10
                do jgrp=1,nfull
                  read(707,709,iostat=iosrd)
     >              (molnames((jgrp-1)*10+jj),jj=1,10)
                end do
                if (nrem.gt.0) then
                  read(707,709,iostat=iosrd)
     >              (molnames(nfull*10+jj),jj=1,nrem)
                end if

708             format(i4,18x,a2)
709             format(10a8)
              
        close(707)
      endif
        Al = 'AL'
        He = 'HE'
        Si = 'SI'
        Mg = 'MG'
        C = 'C'

        iAl = 1
        iHe = 1
        iSi = 1
        iMg = 1
        iC = 1
        iH = 1
        

        do m=1, 543
            if (index(molnames(m), 'H') /= 0 ) then
              if (index(molnames(m), "HE") == 0 ) then
              indH = index(molnames(m), 'H')
              if (molnames(m) == 'SI(CH3)4') then
                  H_x(iH) = 12.0
              else if (molnames(m)(indH:indH+1) == 'H2') then
                  H_x(iH) = 2.0
              else if (molnames(m)(indH:indH+1) == 'H3') then
                  H_x(iH) = 3.0
              else if (molnames(m)(indH:indH+1) == 'H4') then
                  H_x(iH) = 4.0
              else if (molnames(m)(indH:indH+1) == 'H5') then
                  H_x(iH) = 5.0
              else if (molnames(m)(indH:indH+1) == 'H6') then
                  H_x(iH) = 6.0
              else if (molnames(m)(indH:indH+1) == 'H7') then
                  H_x(iH) = 7.0
              else if (molnames(m)(indH:indH+2) == 'H)2') then
                  H_x(iH) = 2.0
              else
                  H_x(iH) = 1.0
              end if

               H_id(iH) = m  
               iH = iH +1
              end if
            end if

            if (index(molnames(m), Al) /= 0 ) then
              if (index(molnames(m), "AL2") /= 0 ) then
                  Al_x(iAl) = 2.0
              else if (index(molnames(m), ")2") /= 0 ) then 
                  Al_x(iAl) = 2.0
              else 
                  Al_x(iAl) = 1.0
              end if
              Al_id(iAl) = m  
              iAl = iAl +1
               
            end if
            if (index(molnames(m), He) /= 0 ) then
              if (index(molnames(m), "HE2") /= 0 ) then
                  He_x(iHe) = 2.0
              else if (index(molnames(m), ")2") /= 0 ) then 
                  He_x(iHe) = 2.0
              else 
                  He_x(iHe) = 1.0
              end if
               He_id(iHe) = m
              iHe = iHe +1
              
            end if
            if (index(molnames(m), Mg) /= 0 ) then
              if (index(molnames(m), "MG2") /= 0 ) then
                  Mg_x(iMg) = 2.0
              else 
                  Mg_x(iMg) = 1.0
              end if
                  
              Mg_id(iMg) = m 
              iMg = iMg +1
            end if
            if (index(molnames(m), Si) /= 0 ) then
              if (index(molnames(m), "SI2") /= 0 ) then
                  Si_x(iSi) = 2.0
              else 
                  Si_x(iSi) = 1.0
              end if

              Si_id(iSi) = m    
              iSi = iSi +1
               
            end if
            if (index(molnames(m), 'C') /= 0 ) then
              indC = index(molnames(m), 'C')
              if (molnames(m) == 'CRC2') then
                  C_x(iC) = 2.0
                  C_id(iC) = m
                  iC = iC +1
              else if ((molnames(m)(indC:indC+1) /= 'CL') 
     &         .and. (molnames(m)(indC:indC+1) /= 'CA')          
     &         .and. (molnames(m)(indC:indC+1) /= 'CR')) 
     &          then
              if (molnames(m)(indC:indC+1) == 'C5') then
                  C_x(iC) = 5.0
              else if (molnames(m)(indC:indC+3) == 'CO)5') then
                  C_x(iC) = 5.0
              else if (molnames(m)(indC:indC+1) == 'C4') then 
                  C_x(iC) = 4.0
              else if (molnames(m)(indC:indC+4) == 'CH3)4') then 
                  C_x(iC) = 4.0
              else if (molnames(m)(indC:indC+1) == 'C3') then 
                  C_x(iC) = 3.0
              else if (molnames(m)(indC:indC+1) == 'C2') then
                  C_x(iC) = 2.0
              else if (molnames(m)(indC:indC+3) == 'CN)2') then
                  C_x(iC) = 2.0
              else
                  C_x(iC) = 1.0
              end if
              C_id(iC) = m
              iC = iC +1
              end if
            end if
        end do 
        
        
        pp_C_tot = ppallat(k,3)
        do m =1, iC-1
            pp_C_tot = pp_C_tot + C_x(m)*ppallmol(k,C_id(m))
        end do        
        rCgg = ppallat(k,3) / pp_C_tot

        pp_Mg_tot = ppallat(k,7)
        do m =1, iMg-1
            pp_Mg_tot = pp_Mg_tot + Mg_x(m)*ppallmol(k,Mg_id(m))
        end do       
        rMggg = ppallat(k,7) / pp_Mg_tot 

        pp_Si_tot = ppallat(k,8)
        do m =1, iSi-1
            pp_Si_tot = pp_Si_tot + Si_x(m)*ppallmol(k,Si_id(m))
        end do        
        rSigg = ppallat(k,8) / pp_Si_tot
        
        pp_Al_tot = ppallat(k,11)
        do m =1, iAl-1
            pp_Al_tot = pp_Al_tot + Al_x(m)*ppallmol(k,Al_id(m))
        end do        
        rAlgg = ppallat(k,11) / pp_Al_tot

        pp_He_tot = ppallat(k, 2)
        do m =1, iHe-1
            pp_He_tot = pp_He_tot + He_x(m)*ppallmol(k,He_id(m))
        end do        

        rHegg = ppallat(k,2) / pp_He_tot

        phydrototal = ppallat(k,1) 
        do m=1, iH-1
         phydrototal = phydrototal + H_x(m)*ppallmol(k,H_id(m))
        end do
        f1gg = ppallat(k,1) / phydrototal
        f2gg = ppallmol(k,446) / phydrototal
        f3gg = ppallmol(k,447) / phydrototal
        f4gg = ppallmol(k,15) / phydrototal
        f5gg = ppallmol(k,1) / phydrototal

C       do n =1,imarcs2gg
C              gg_partpp(k,idmarcspart(n)) = ppallmol(k,idggchempart(n))
C       enddo
      
        iggcall = 1
      return
      end

!--------------------------------------------
      subroutine krome_solve(ntau,T,ptot)
!--------------------------------------------
      !TODO/TO CONSIDER
      !what if some speciesnames have capitals in them
      !what if speciesnames are ordered differently

      use krome_main !use krome (mandatory)
      use krome_user !use utility (for krome_idx_* constants and others)
      use krome_commons, only: nspec_krome=>nspec !renamed: parameter.inc
                         !already declares its own (unrelated, GGchem) nspec
      use krome_getphys !for get_names(): species names/order compiled
                         !directly from whichever krome build is linked

      implicit real*8 (a-h,o-z)
      include 'parameter.inc'

C      implicit none
      integer,parameter::nsp=krome_nmols !number of species (common) 
      integer::ntau, i,j,k, istep,header_size,buffer
      integer::ss_istep(ntau)
      integer,dimension(22,2) :: index_at  !indices of atomic specs, first index marcs, second index krome
      integer,dimension(543,2):: index_mol !indices of mol specs, first index marcs, second index krome   
      integer,dimension(75,2) :: index_mol2!indices of mol specs, first index marcs, second index krome        
      integer,dimension(1000) :: index_not !indices of species NOT found in marcs mols and atoms, only krome index needed
      integer:: M_index
C BURIED: generic one-way gas-phase sink for any "<name>_BURIED"
C species detected in the network (e.g. C_BURIED), so a future network can add more with no Fortran changes.
      integer,parameter :: n_buried_max = 10
      integer :: n_buried_species
      integer :: buried_idx(n_buried_max)
      integer :: i_bur             ! loop index over buried species
      real*8 :: mass(nsp)          ! per-species mass [g], krome_get_mass() order
      real*8 :: n_tot_ne, mass_tot_ne  ! non-eq total number/mass density [layer]
C AQUA_TRANSFER: generic ocean-atmosphere two-film exchange for any
C "<name>_AQUA" species, paired with its atmospheric counterpart by name; physical params come from data/aqua_species_params.dat.
      integer,parameter :: n_aqua_max = 10
      integer :: n_aqua_pairs
      integer :: aqua_idx(n_aqua_max), aqua_atm_idx(n_aqua_max)
      character(len=20) :: aqua_base_name
      real*8 :: aqua_H298(n_aqua_max), aqua_dHR(n_aqua_max)
      real*8 :: aqua_sc(n_aqua_max,4), aqua_mld_m(n_aqua_max)
      logical, save :: aqua_params_read = .False.
      integer :: p, ilentmp
      real*8 :: aqua_TC, aqua_scv, aqua_kw_cmhr, aqua_ktrans, aqua_H
      real*8 :: aqua_dz, aqua_mld_cm, aqua_nwater, aqua_nwater_eq
      real*8 :: aqua_flux, aqua_dn
      real*8, parameter :: aqua_U10 = 7.5D0  ! m/s, representative
                                              ! global-mean ocean wind
      real*8, parameter :: aqua_xkb = 1.380649D-16  ! erg/K
      real*8 :: mu_metpe(ndp)
      REAL*8 teff_kzz
      common /cmuk/ mu_metpe       ! METPE=2: mean mass PER PARTICLE [g]
                                    ! (i.e. RO=n_tot*mu_metpe directly, no mp
                                    ! factor needed). Set from GGchem
                                    ! equilibrium by default, overwritten here
                                    ! with the true non-eq value when
                                    ! krome_on=1 -- shared with TRYCK/TERMO.
      integer:: atom_counter,mol_counter,mol2_counter,not_counter !counters for different kinds of species
      logical:: not_found
      logical:: first_call = .True.
      logical:: first_not_call = .True.
      integer:: krome_photo_on
C INITAB per layer: an entry holds from its start layer to the next
      real*8, save :: init_vmr(ndp,nsp)
      logical, save :: init_set(ndp,nsp)
      integer, save :: init_start(ndp,nsp)
      logical, save :: init_abund_mask(nsp)
      integer :: k_a
      logical :: chg
      real*8 :: accounted_sum, notfound_sum, remaining_budget
      character(len=100) :: abund_line
      character(len=20)  :: spec_read
      real*8 :: abun_read
      integer :: pin_read, ios_pin
      integer :: ios_ab
      real*8::Tgas,dt,num_den(ntau,nsp)
      real*8::R, R_cgs,Na, Pcon(ntau), T(ntau), ptot(ndp)
      real*8::num_den_mol(ndp,543), num_den_at(ndp,22)
      real*8::mix_rat(ntau,nsp)
      real*8::num_den_cont(100000,nsp),time_cont(100000)
      real*8::time,dt_max,dt_inc
      real*8::ss_time(ntau)
      real*8::krome_tmax
      real*8::conv_crit
      real*8::conv_rate
      logical::use_conv = .True.
      logical::is_conv
      logical::unlimited_evolve
      real*8,dimension(nwreal)::FLUX_RAD_eV
      real*8::photo_bins_high,photo_bins_low,photo_bins_nominator
      real*8::aa_to_m_conv,J_to_eV_conv,HC_to_SI_conv
      character(len=100)::spec_name
      character(len=12),dimension(nsp)::chem_spec
      character(len=16)::names_tmp(nspec_krome) !sized to match get_names()
      character atnames*2, molnames*8, molnames2*4
      integer krome_not_count
      real*8 krome_not_pp(ndp,1000)
      character*12 krome_not_cnames(1000)
      common /krome_not_nums/ krome_not_pp, krome_not_count
      common /krome_not_cname/ krome_not_cnames
      real*8 :: krome_photo_scale
      real*8 :: num_den_save(ndp,nsp)
      real*8 :: num_den_diff(nsp)
      real*8 :: msum_chk            ! MIXRESCALE: sum of non-M, non-buried
                                     ! num_den(k,:)
      real*8 :: rescale_factor      ! MIXRESCALE: target(k)/msum_chk
      logical :: is_buried_sp       ! MIXRESCALE: per-species buried check
      real*8 :: rate_diff(nsp)      ! num_den_diff normalized by dt, for the
                                     ! rate-of-change convergence criterion
      real*8 :: max_rate
      integer :: conv_streak        ! consecutive passing convergence checks
      real*8 :: num_den_pre(nsp)    ! abundances before KROME, for tau_chem
      real*8 :: num_den_premix(ntau,nsp) ! DECOUPLE: every layer's full
                                     ! species state right after its own
                                     ! chemistry+AQUA, before ANY layer's
                                     ! mixing has run this call -- the one
                                     ! shared snapshot every layer's flux
                                     ! is computed from, so the result no
                                     ! longer depends on loop order.
      real*8 :: time_premix(ntau)   ! this layer's own chemistry-loop
                                     ! "time" at the point num_den_premix
                                     ! was taken (the plain scalar "time"
                                     ! only holds the LAST layer processed
                                     ! by the time the mixing pass runs).
      logical :: do_mix(ntau,nsp)   ! DECOUPLE: mixing eligibility
                                     ! (tau_chem_i vs vert_mix_time(k)) --
                                     ! a purely per-layer-k decision with
                                     ! no cross-layer dependency, decided
                                     ! here while this layer's own
                                     ! num_den_pre/time are in scope, then
                                     ! applied later in a separate pass.
      logical :: mixing_enabled     ! now driven by the MIXING= input flag
                                     ! (mixing_on, /noneq/ common) instead
                                     ! of a hardcoded compile-time switch.
      real*8 :: pin_sum_chk       ! sum of INITAB mixing ratios
      real*8 :: tau_chem_i          ! chemical timescale for species i [s]
      real*8 :: dz_k                ! vertical layer spacing [cm]
      real*8 :: flux_up             ! upward eddy flux [cm^-2 s^-1]
      real*8 :: delta_n_mix         ! abundance transferred upward [cm^-3]
      real*8 :: mix_frac            ! time/vert_mix_time(k), capped at 1
                                     ! [dimensionless] -- replaces the old
                                     ! flat 50% stability clamp
      real*8 :: dt_max_loc, dt_inc_loc ! per-layer working copies; dt_max/dt_inc
                                        ! (common block) are never written to,
                                        ! so a retry on one layer can't leak
                                        ! into later layers or later iterations
      logical :: extend_time           ! true when time>tmax but we're resuming
                                        ! with a larger tmax instead of exiting
      save num_den_save
      integer ,parameter:: output_freq=10
      integer :: it,itmax
      logical :: ITSTOP
      common/cos/wnos(nwl),conos(ndp,nwl),wlos(nwl),wlstep(nwl),
     *    kos_step,nwtot
      COMMON/COSWR/osresl
      COMMON /CPF/PF,PFE,PFD,FIXROS,ITSTOP
      COMMON /NATURE/BOLTZK,CLIGHT,ECHARG,HPLNCK,PI,PI4C,RYDBRG,
     *STEFAN
      common /cit/it,itmax
      common /ggchempp/ppallat(ndp,22),ppallmol(ndp,543)
     >                ,rhonallat(ndp,22),rhonallmol(ndp,543)
     >                ,gg_partpp(ndp,400)
     >                ,ppat(22),ppmol(543)
     >                ,idmarcspres(32),idggchempres(32)
     >                ,idmarcspart(75),idggchempart(75)
     >                ,atnames(22),molnames(543),molnames2(75)
      common /noneq/ conv_crit,krome_on,krome_photo_on,
     >  krome_photo_scale,mixing_on
      common /noneq_time/ dt_start,dt_max,dt_inc,krome_tmax
      common /noneq_output/ krome_debug,krome_return
      common /noneq_initabund/ krome_init_abund_on
      common /photochem/ FLUX_RAD(ndp,nwreal) !second dimension should be nwtot, in most cases 7949
      common /eddy_diff/ K_zz(ndp),H_p(ndp),vert_mix_time(ndp),teff_kzz
C K_zz was implicitly INTEGER (name starts with K); typed real*8 in all 4 routines.
      real*8 K_zz
      integer initmd
      common /krome_solve_params/ initmd, conv_rate
      logical:: initmd_init_done = .False.
      real*8 :: mdens_true, mdens_scale
      integer, save :: idx_ch4_d=-1,idx_oh_d=-1,idx_o_d=-1,idx_h2o_d=-1
      call krome_init() !init krome (mandatory)
      mixing_enabled = (mixing_on.eq.1)

      R = 8.31446261815324 !Gas constant in m^3 Pa K^-1 mol^-1
      R_cgs = 8.31446261815324E-3
      Na = 6.02214076D23 !Avogadros number in mol^-1
      default_abun=1D-20 !default abundance in relative terms for species not found in MARCS/GGchem
      if (conv_crit.eq.0) then !conv_crit=0 is the sentinel to turn off convergence checking
        use_conv=.False.
      endif
C conv_crit=0 EXACTLY is a further sentinel on top of the trick above:
C it not only disables the convergence check (already true for
C conv_crit=0) but also switches the per-layer tmax below from
C MIN(vert_mix_time,krome_tmax) to just krome_tmax (input tMAX) alone,
C ignoring vert_mix_time entirely, so integration length is set
C directly and predictably via the input file instead of being
C dictated by whichever of the two timescales happens to be shorter
C (or, in an earlier version of this feature, longer -- vert_mix_time
C was found to reach millions of seconds for some layers, which made
C MAX(vert_mix_time,krome_tmax) impractically expensive). Added
C 2026-08-11 to explore longer integration windows as a lever on O3
C abundance. Any conv_crit~=0 (including the small positive values,
C e.g. 1e-8, used by every existing input file) is unaffected and
C keeps the original MIN(vert_mix_time,krome_tmax) behaviour.
      unlimited_evolve = (conv_crit.eq.0)
      !Convert pressures in dyne/cm^2 to number densities in molecules/cm^3
      !write relevant species out from info.log
      if (first_call.eq..True.) then !initialization of krome. Checking for molecules in MARCS and finding their indices, setting Photobins if photochem is needed
C     --- OLD MECHANISM (kept for reference, superseded below): parsed
C     --- species names by opening a hardcoded './krome/MARCS_build/info.log'
C     --- and text-scanning it, regardless of which krome build was actually
C     --- linked in (Makefile_v2/_stand/_vulcan link a different build/*.dat
C     --- and info.log). If that path's info.log has a different species
C     --- count/order than the linked build (e.g. an older or differently
C     --- configured network), this silently mislabels species -- including
C     --- the third-body species 'M', which corrupts termolecular rates.
C     header_size=5 !info.log header size
C     open(unit=12,file='./krome/MARCS_build/info.log',status = 'old')
C     do i=1,nsp+header_size
C       read(unit=12,fmt='(A100)') spec_name
C       if (i-header_size.lt.10) buffer=3
C       if ((i-header_size.ge.10).and.(i-header_size.lt.100)) buffer=4
C       if ((i-header_size.ge.100)) buffer=5
C       if (i.gt.header_size) then
C        do j=buffer,len(chem_spec)+buffer
C         if (spec_name(j:j)=='k') exit !k starts the id part of the species in info.log
C         write(chem_spec(i-header_size)(j-(buffer-1):j-(buffer-1)),
C    >       '(A1)') spec_name(j:j)
C        enddo
C        chem_spec(i-header_size)=chem_spec(i-header_size)(1:j-buffer-1)!cut down empty ends of the string
C       endif
C     enddo
C     close(12)
C     --- NEW MECHANISM: get_names() (in krome_getphys.f90) is generated by
C     --- KROME straight from the same network file that defines nspec and
C     --- the krome_idx_* constants, so it is always in sync with whichever
C     --- build is actually linked -- no file path, no text parsing, no risk
C     --- of reading a different build's species list/order.
      names_tmp = get_names()
      chem_spec(1:nsp) = names_tmp(1:nsp)
        write(*,*) 'The following',nsp,
     >   'species are found in your krome build'
        write(*,*) chem_spec(1:nsp)
C ITER-CHEM-DIAG 2026-10-13: locate CH4/OH/O/H2O indices once, for the
C per-iteration diagnostic write below.
      do i=1,nsp
        if (trim(chem_spec(i)).eq.'CH4') idx_ch4_d=i
        if (trim(chem_spec(i)).eq.'OH') idx_oh_d=i
        if (trim(chem_spec(i)).eq.'O') idx_o_d=i
        if (trim(chem_spec(i)).eq.'H2O') idx_h2o_d=i
      enddo
      !check if species is in atomnames, molnames, molnames2 and safe indices
      !check also if species not in MARCS database
      atom_counter=0
      mol_counter=0
      mol2_counter=0
      not_counter=0
      n_buried_species=0
      n_aqua_pairs=0
      do i=1,krome_nmols
       not_found=.True.
       do k=1,22 !number of atoms
        if (trim(atnames(k)).eq.trim(chem_spec(i))) then
         atom_counter=atom_counter+1
         index_at(atom_counter,1)=k
         index_at(atom_counter,2)=i
         not_found=.False.
         cycle
        endif
       enddo
       do k=1,543 !number of molecules in molnames
        if (trim(molnames(k)).eq.trim(chem_spec(i))) then
         mol_counter=mol_counter+1
         index_mol(mol_counter,1)=k
         index_mol(mol_counter,2)=i
         not_found=.False.
         cycle
        endif
       enddo
       do k=1,75 !number of molecules in molnames2
        if (trim(molnames2(k)).eq.trim(chem_spec(i))) then
         mol2_counter=mol2_counter+1
         index_mol2(mol2_counter,1)=k
         index_mol2(mol2_counter,2)=i
         not_found=.False.
         cycle
        endif
       enddo
       ilentmp = len_trim(chem_spec(i))
       if (ilentmp.gt.7) then
        if (chem_spec(i)(ilentmp-6:ilentmp).eq.'_BURIED') then
         n_buried_species = min(n_buried_species+1,n_buried_max)
         buried_idx(n_buried_species) = i
         not_found=.False.
         cycle
        endif
       endif
       if (ilentmp.gt.5) then
        if (chem_spec(i)(ilentmp-4:ilentmp).eq.'_AQUA') then
         aqua_base_name = chem_spec(i)(1:ilentmp-5)
         do j=1,nsp
           if (trim(chem_spec(j)).eq.trim(aqua_base_name)) then
             n_aqua_pairs = n_aqua_pairs + 1
             aqua_idx(n_aqua_pairs) = i
             aqua_atm_idx(n_aqua_pairs) = j
             exit
           endif
         enddo
         if (n_aqua_pairs.eq.0 .or. aqua_idx(n_aqua_pairs).ne.i) then
           write(*,*) 'WARNING: AQUA species ',trim(chem_spec(i)),
     >       ' has no matching atmospheric species ',
     >       trim(aqua_base_name),' -- ignored'
         endif
         not_found=.False.
         cycle
        endif
       endif
       if (trim(chem_spec(i)).eq.'M') then
        M_counter=1
        M_index = i
        not_found=.False.
        cycle
       endif
       if (not_found==.True.) then
        not_counter=not_counter+1
        index_not(not_counter)= i
       endif
      enddo

      if (not_counter.gt.0) then
       if (first_not_call.eq..True.) then
       write(*,*) 'Species not found in MARCS or initial abundances',
     >  'will be set to default abundance ',default_abun
       write(*,'(8(1X,A12))') (chem_spec(index_not(j)),j=1,not_counter)
       first_not_call=.False.
       endif
      endif
      krome_not_count = not_counter
      do i=1,not_counter
        krome_not_cnames(i) = chem_spec(index_not(i))
      enddo
      if (n_buried_species.gt.0) then
        write(*,*) 'BURIED: found',n_buried_species,
     >    '"_BURIED" sink species:'
        do i=1,n_buried_species
          write(*,*) '  ',trim(chem_spec(buried_idx(i)))
        enddo
      endif

      if (krome_photo_on.eq.1) then !initializing of photobins
         J_to_eV_conv=6.242E18!Joule to eV
         HC_to_SI_conv=1E-9 !convert hplanck and clight to SI from CGS
         aa_to_m_conv=1E-10 !Angstrom to meters for wavelenths
         photo_bins_nominator=HPLNCK*CLIGHT*HC_to_SI_conv
         photo_bins_low=photo_bins_nominator/(WLOS(nwtot)*aa_to_m_conv)
         photo_bins_high=photo_bins_nominator/(WLOS(1)*aa_to_m_conv)
         photo_bins_low=photo_bins_low*J_to_eV_conv
         photo_bins_high=photo_bins_high*J_to_eV_conv
         call krome_set_photobinE_log(photo_bins_low,photo_bins_high)
         
       if (krome_debug.eq.1) then
         open(unit=3535,file='krome_bins_rates.dat')
       endif
      endif
C ITER-CHEM-DIAG 2026-10-13: per-iteration CH4/OH/O/H2O num_den across
C all layers, appended every outer T-iteration (no it<=100 cap unlike
C krome_bins_rates.dat), to compare "good" vs "bad" T-correction
C iterations after the fact instead of only ever seeing the last one.
      if (krome_debug.eq.1) then
        open(unit=4141,file='iteration_chem_diag.dat')
      endif

      if (krome_init_abund_on.eq.1) then
        init_vmr(:,:) = default_abun
        init_set(:,:) = .False.
        init_start(:,:) = 0
        init_abund_mask(:) = .False.
        open(unit=88, file='./data/krome_init_abund.dat',
     >       status='old', action='read')
        do
          read(88,'(A)',iostat=ios_ab) abund_line
          if (ios_ab /= 0) exit
          if (len_trim(abund_line).eq.0) cycle
          if (abund_line(1:1).eq.'#') cycle
          read(abund_line,*,iostat=ios_ab) spec_read, abun_read
          if (ios_ab /= 0) cycle
C         3rd column (optional): first layer of the entry, counted from the
C         top; empty or <=1 = whole column. An entry holds down to the next.
          pin_read = -1
          read(abund_line,*,iostat=ios_pin) spec_read, abun_read,
     >      pin_read
          k_pin_lo = 1
          if (pin_read.gt.1) k_pin_lo = pin_read
          if (k_pin_lo.gt.ntau) then
            write(*,*) 'WARNING: INITAB start layer > ntau, ignored: ',
     >        trim(spec_read),pin_read
            cycle
          endif
          do i=1,nsp
            if (trim(spec_read).eq.trim(chem_spec(i))) then
              init_abund_mask(i) = .True.
              do k=k_pin_lo,ntau
                if (.not.init_set(k,i) .or. k_pin_lo.ge.init_start(k,i))
     >            then
                  init_vmr(k,i) = abun_read
                  init_set(k,i) = .True.
                  init_start(k,i) = k_pin_lo
                endif
              enddo
              exit
            endif
          enddo
        enddo
        close(88)
        write(*,*) 'krome_init_abund.dat: loaded initial mixing ratios'
C INITAB check: a large pinned fraction can unbalance the closure
        pin_sum_chk = 0.0d0
        do i=1,nsp
          if (init_abund_mask(i)) then
            if (any(init_set(1:ntau,i))) pin_sum_chk = pin_sum_chk
     >        + maxval(init_vmr(1:ntau,i),mask=init_set(1:ntau,i))
          endif
        enddo
C log the applied layer profile of every pinned species
        do i=1,nsp
          if (.not.init_abund_mask(i)) cycle
          write(*,'(A,A12,A)',advance='no') 'INITAB ',chem_spec(i),':'
          k_a = 1
          do k=2,ntau+1
            chg = .True.
            if (k.le.ntau) chg = (init_set(k,i).neqv.init_set(k-1,i))
     >        .or. (init_vmr(k,i).ne.init_vmr(k-1,i))
            if (chg) then
              if (init_set(k_a,i)) write(*,'(A,I3,A,I3,A,ES9.2)',
     >          advance='no') ' L',k_a,'-',k-1,'=',init_vmr(k_a,i)
              k_a = k
            endif
          enddo
          write(*,*)
        enddo
        if (pin_sum_chk .gt. 1.0d-2) then
          write(*,*) 'WARNING: INITAB pins sum to',pin_sum_chk,
     >      ' of the gas (>1%).'
          write(*,*) '  Use with caution: can cause imbalances.'
        endif
      endif
      if (n_aqua_pairs.gt.0 .and. .not.aqua_params_read) then
        open(unit=89, file='./data/aqua_species_params.dat',
     >       status='old', action='read')
        do
          read(89,'(A)',iostat=ios_ab) abund_line
          if (ios_ab /= 0) exit
          if (len_trim(abund_line).eq.0) cycle
          if (abund_line(1:1).eq.'#') cycle
          do p=1,n_aqua_pairs
            if (index(abund_line,
     >          trim(chem_spec(aqua_atm_idx(p)))//' ').eq.1) then
              read(abund_line,*,iostat=ios_ab) spec_read,
     >          aqua_H298(p), aqua_dHR(p), aqua_sc(p,1),
     >          aqua_sc(p,2), aqua_sc(p,3), aqua_sc(p,4), aqua_mld_m(p)
              exit
            endif
          enddo
        enddo
        close(89)
        aqua_params_read = .True.
        write(*,*) 'aqua_species_params.dat: loaded',n_aqua_pairs,
     >    ' AQUA species pair(s)'
        do p=1,n_aqua_pairs
          write(*,*) '  ',trim(chem_spec(aqua_atm_idx(p))),' <-> ',
     >      trim(chem_spec(aqua_idx(p))),' H298=',aqua_H298(p),
     >      ' MLD_m=',aqua_mld_m(p)
        enddo
      endif
      first_call=.False.
      endif
      do k = 1,ntau
        Pcon(k) = 0.1*Na/(R*T(k))*1E-6
      enddo

      ! INITMD=0: reset every call (default). INITMD=1: reset once only.
      if (initmd.eq.0 .or. .not.initmd_init_done) then
      ! GGchem abundances: convert equilibrium partial pressures to number densities
      do k=1,ntau
        num_den_mol(k,:)=ppallmol(k,:)*Pcon(k)
        num_den_at(k,:)=ppallat(k,:)*Pcon(k)
      enddo
      do k=1,ntau
        do i=1,atom_counter
         num_den(k,index_at(i,2)) = num_den_at(k,index_at(i,1))
        enddo
        do i=1,mol_counter
         num_den(k,index_mol(i,2)) = num_den_mol(k,index_mol(i,1))
        enddo
        do i=1,mol2_counter
         num_den(k,index_mol2(i,2)) = num_den_mol(k,index_mol2(i,1))
        enddo
        do i=1,not_counter
         num_den(k,index_not(i)) = default_abun*ptot(k)*Pcon(k)
        enddo
        if (M_counter.eq.1) num_den(k,M_index) = ptot(k)*Pcon(k)
        mix_rat(k,:) = num_den(k,:)/(ptot(k)*Pcon(k))
      enddo
      initmd_init_done = .True.
      else
      ! INITMD=1 continuation: reuse previous call's mixing ratios,
      ! rescaled by how much M changed since then (caught N2 exceeding 1 without this).
      do k=1,ntau
        mdens_true = ptot(k)*Pcon(k)
        mdens_scale = 1.0
        if (M_counter.eq.1 .and. num_den_save(k,M_index).gt.0.0) then
          mdens_scale = mdens_true/num_den_save(k,M_index)
        endif
        if (abs(mdens_scale-1.0).gt.0.01) then
C chemistry statistics go to the debug file
          open(unit=7790, file='marcs_debug.log', position='append')
          write(7790,*) 'INITMD mass-conservation rescale at layer',k,
     >     ': factor=',mdens_scale
          close(7790)
        endif
        num_den(k,:) = num_den_save(k,:)*mdens_scale
        if (M_counter.eq.1) num_den(k,M_index) = mdens_true
        mix_rat(k,:) = num_den(k,:)/mdens_true
      enddo
      endif

      ! Initial abundance mode: overwrite listed species, restricted to
      ! each one's own pin depth. Outside the INITMD branch -- reapplies every call, regardless of INITMD (see 2026-10-09 discussion on this).
      if (krome_init_abund_on.eq.1) then
        do i=1,nsp
          if (init_abund_mask(i)) then
            do k=1,ntau
              if (init_set(k,i))
     >          num_den(k,i) = init_vmr(k,i) * (ptot(k)*Pcon(k))
            enddo
          endif
        enddo
      endif
C PIN-DIAG 2026-10-09: dump num_den right after pinning, before any
C krome() call, to check the true pre-integration state (same column
C layout as krome_full_output.dat, dt column repurposed to hold "it").
      if (krome_debug.eq.1) then
        open(unit=7171,file='pin_diag.dat')
        write(7171,'(A6,A9,A13,A16)',Advance = 'No') 'Layer ',
     >'Time [s] ','Timestep [s] ','Temperature [K] '
        do i=1,nsp
         write(7171,'(A12,A9)',Advance = 'No') chem_spec(i),' [cm^-3] '
        enddo
        write(7171,'(A,/)') ' '
        do k=ntau,1,-1
          write(7171,'(I3,4(999E17.8e3))') k,0.d0,dble(it),T(k),
     >      num_den(k,:)
        enddo
        close(7171)
      endif
      !write header of full output file
      if (krome_debug.eq.1) then
        open(unit=13,file='krome_full_output.dat')
        write(13,'(A6,A9,A13,A16)',Advance = 'No') 'Layer ','Time [s] ',
     >'Timestep [s] ','Temperature [K] '
        do i=1,nsp
         write(13,'(A12,A9)',Advance = 'No') chem_spec(i),' [cm^-3] '
        enddo
         write(13,'(A,/)') ' '
      endif

      !main loop (bottom-to-top so mixed abundances feed upward into next layer)
      do k=ntau,1,-1
        if (unlimited_evolve) then
C conv_crit=0: use krome_tmax directly, ignoring vert_mix_time (found
C 2026-08-11 to reach millions of seconds for some layers, making a single outer iteration impractically slow with a fixed DTMAX ceiling).
          tmax= krome_tmax
        else
          tmax= min(vert_mix_time(k),krome_tmax) !setting maximum time to be the minimum of the user defined and the vertical mixing timescale for that layer
        endif
        is_conv = .False.
        conv_streak = 0
        dt_max_loc = dt_max !seed local working copies from the (read-only) common block
        dt_inc_loc = dt_inc
        istep = 1
        dt = dt_start
        time=0.0
        FLUX_RAD_eV=FLUX_RAD(k,nwreal:1:-1) !invert FLUX_RAD to align with energies as KROME requires it

        if (krome_photo_on.eq.1) then
         call krome_set_photoBinJ(FLUX_RAD_eV(:))
         call krome_photoBin_scale(krome_photo_scale)

         if (krome_debug.eq.1 .and. it.le.100) then
          write(3535,'(A3,I3,A4,I3)') 'it=',it,' k=',k
          call krome_explore_flux(num_den(k,:),T(k),3535,FLUX_RAD_eV(k))
         endif
         
        endif

        num_den_pre(:) = num_den(k,:)  ! snapshot before KROME for tau_chem

        do
         call krome(num_den(k,:), T(k), dt) !call KROME

         num_den_cont(istep,:) = num_den(k,:)
         time_cont(istep) = time
         if (krome_debug.eq.1) then
          if(istep==1 .or. istep==2 .or. 
     & mod(istep,output_freq)==0) then
           write(13,'(I3,4(999E17.8e3))') k,time,dt,T(k),
     >     num_den(k,:)     
          end if
         end if
         dt = min(dt*dt_inc_loc,dt_max_loc)
       if (use_conv.eqv..True.) then
C Checked every step (not just at dt_max): magnitude (conv_crit) +
C rate (conv_rate, optional) + 3 consecutive passes to exit.
         if (istep.ge.2) then
            num_den_tot=0.0
            num_den_diff(:)=0.0
            rate_diff(:)=0.0
            do j=1,nsp
            num_den_tot=num_den_tot+
     >       num_den_cont(istep,j)
            enddo
            is_conv=.True.
            do j=1,nsp
            if (num_den_cont(istep,j).lt.default_abun*num_den_tot) cycle !skip convergence check for species with very low abundance to avoid division by small numbers and noisy convergence behaviour
            conv_denominator = max(num_den_cont(istep,j),
     >       default_abun*num_den_tot)
            num_den_diff(j) = abs(num_den_cont(istep,j)-
     >       num_den_cont(istep-1,j))
            num_den_diff(j) = num_den_diff(j)/conv_denominator
            rate_diff(j) = num_den_diff(j)/dt
            enddo
            max_diff = maxval(num_den_diff(:))
            max_rate = maxval(rate_diff(:))
            if (max_diff.ge.conv_crit) is_conv=.False.
            if (conv_rate.gt.0.0 .and. max_rate.ge.conv_rate)
     >       is_conv=.False.
            if (is_conv.eqv..True.) then
              conv_streak = conv_streak + 1
            else
              conv_streak = 0
            endif
            is_conv = (conv_streak.ge.3)
            if (is_conv.eqv..True.) then
              if (krome_debug.eq.1) then
                  write(13,'(I3,4(999E17.8e3))') k,time,dt,T(k),
     >            num_den(k,:)
              endif
              exit
            endif
          endif
         endif
         if(time>tmax) then !break loop if maximum time is reached
           extend_time = .False.
           if (use_conv.eqv..True.) then
            if (is_conv.eqv..False.) then
              tmax_new=max(vert_mix_time(k),krome_tmax) !if not converged, increase tmax to the maximum of the current tmax, vertical mixing timescale and user defined tmax

              if (tmax_new.eq.tmax) then
                  open(7790, file='marcs_debug.log',
     >              position='append')
                  write(7790,*) 'Convergence not reached for layer ',k,
     >             'in time ', tmax
                  close(7790)
              else
C                Extend the time budget and resume from the current
C                (time,dt,num_den) state instead of restarting from time=0 -
C                avoids redoing the whole dt_start->dt_max ramp from scratch.
                  tmax=tmax_new
                  dt_max_loc = max(dt_max_loc,tmax_new/10.0) !allow a bigger timestep ceiling to reach the new tmax
                  dt_inc_loc = dt_inc_loc*2 !ramp faster towards the new ceiling
                  extend_time = .True.
              endif
            endif
           endif
           if (.not. extend_time) then
           if (krome_debug.eq.1) then
            write(13,'(I3,4(999E17.8e3))') k,time,dt,T(k),
     >      num_den(k,:)
           endif
          exit
           endif
         endif
         time = time + dt !increase time
         istep = istep + 1 !increase timestep
        end do
C ------ AQUA_TRANSFER: ocean-atmosphere two-film exchange ------
C Bottom layer only: exchange each <name>_AQUA<->  <name> pair via Fung et al. (2022) Eq. (1)-(2), generalized via data/aqua_species_params.dat.
      if (k.eq.ntau .and. n_aqua_pairs.gt.0 .and. time.ge.tmax) then
        aqua_TC = T(k) - 273.15D0
        do p = 1, n_aqua_pairs
          aqua_scv = aqua_sc(p,1) - aqua_sc(p,2)*aqua_TC
     >      + aqua_sc(p,3)*aqua_TC**2 - aqua_sc(p,4)*aqua_TC**3
          aqua_kw_cmhr = (0.222D0*aqua_U10**2 + 0.333D0*aqua_U10)
     >      * (aqua_scv/600.0D0)**(-0.5D0)
          aqua_ktrans = aqua_kw_cmhr/3600.0D0
          aqua_H = aqua_H298(p)*exp(aqua_dHR(p)
     >      *(1.0D0/T(k) - 1.0D0/298.0D0))
          aqua_dz = H_p(k)*log(ptot(k)/ptot(k-1))
          aqua_mld_cm = aqua_mld_m(p)*100.0D0
          aqua_nwater = num_den(k,aqua_idx(p))*aqua_dz/aqua_mld_cm
          aqua_nwater_eq = num_den(k,aqua_atm_idx(p))*aqua_H*aqua_xkb
     >      *T(k)*Na/(1.01325D6*1000.0D0)
          aqua_flux = aqua_ktrans*(aqua_nwater - aqua_nwater_eq)
          aqua_dn = aqua_flux/aqua_dz*time
          if (aqua_dn.gt.0.0D0) then
            aqua_dn = min(aqua_dn, 0.5D0*num_den(k,aqua_idx(p)))
          else
            aqua_dn = max(aqua_dn,
     >        -0.5D0*num_den(k,aqua_atm_idx(p)))
          endif
          num_den(k,aqua_atm_idx(p)) = num_den(k,aqua_atm_idx(p))
     >      + aqua_dn
          num_den(k,aqua_idx(p)) = num_den(k,aqua_idx(p)) - aqua_dn
        enddo
      endif
C ------ END AQUA_TRANSFER ------
C ------ UPWARD EDDY MIXING DECISION (Eq. 2 term 1, Bangera et al. 2025) ------
C       Phi = -K_zz * (dn_i/dz + n_i/H_p), Bangera et al. 2025
C       Applied per species when tau_chem > tau_mix.
C
      do_mix(k,:) = .False.
      if (k .gt. 1 .and. time .ge. tmax) then
        do i = 1, nsp
C         M is the bath density, not transported -- was wrongly read
C         as "infinite timescale" -> always mixed -> halved M every layer boundary every call (found 2026-09-24).
          if (i .eq. M_index) cycle
C         Chemical timescale: n_i / |dn_i/dt_net| from KROME integration
          if (abs(num_den(k,i) - num_den_pre(i)) .gt. 0.0d0) then
            tau_chem_i = abs(num_den(k,i))
     >        / (abs(num_den(k,i) - num_den_pre(i)) / time)
          else
            tau_chem_i = 1.0d30
          end if
          do_mix(k,i) = (tau_chem_i .gt. vert_mix_time(k))
        end do
      end if
      num_den_premix(k,:) = num_den(k,:)
      time_premix(k) = time
C ------ END EDDY MIXING DECISION ------
      end do
C ------ MIXAPPLY: decoupled mixing application pass ------
C Applies do_mix using the frozen num_den_premix snapshot for both
C neighbors (order-independent); updates accumulate onto the live num_den array since each layer is touched twice (as k and as k-1).
      if (mixing_enabled) then
      do k = 2, ntau
        dz_k = H_p(k) * log(ptot(k) / ptot(k-1))
        do i = 1, nsp
          if (.not. do_mix(k,i)) cycle
C MIXFORM 2026-10-07: reformulated in mixing-ratio terms f_i=n_i/M
C (Bangera et al. 2025 Eq. 2 term 1, restoring a dropped (1/T)dT/dz piece) -- also makes a well-mixed species exactly zero-flux by construction.
          flux_up = -K_zz(k) * num_den_premix(k,M_index) * (
     >        num_den_premix(k-1,i)/num_den_premix(k-1,M_index)
     >      - num_den_premix(k,i)/num_den_premix(k,M_index) ) / dz_k
C         Amount transferred upward over the chemistry time step
          delta_n_mix = flux_up * time_premix(k) / dz_k
C         Stability guard: at most 50% of either layer per step
          if (delta_n_mix .gt. 0.0d0) then
            delta_n_mix = min(delta_n_mix, 0.5d0 * num_den_premix(k,i))
          else
            delta_n_mix = max(delta_n_mix,
     >        -0.5d0 * num_den_premix(k-1,i))
          end if
C         Conserving transport: layer k loses, layer k-1 gains
          num_den(k,i)   = num_den(k,i)   - delta_n_mix
          num_den(k-1,i) = num_den(k-1,i) + delta_n_mix
        end do
      end do
      end if
C ------ END MIXAPPLY ------
C MIXRESCALE 2026-10-08: replaces MASSRENORM/CORRECTED (2026-10-06).
C Rescales real species back onto the hydrostatic target (one factor per layer, preserving relative shares) instead of redefining M to match their post-mixing drift.
      if (M_counter.eq.1) then
        do k=1,ntau
          msum_chk = sum(num_den(k,:)) - num_den(k,M_index)
          do i_bur=1,n_buried_species
            msum_chk = msum_chk - num_den(k,buried_idx(i_bur))
          enddo
          rescale_factor = (ptot(k)*Pcon(k)) / msum_chk
          do i=1,nsp
            if (i.eq.M_index) cycle
            is_buried_sp = .False.
            do i_bur=1,n_buried_species
              if (i.eq.buried_idx(i_bur)) is_buried_sp = .True.
            enddo
            if (is_buried_sp) cycle
            num_den(k,i) = num_den(k,i) * rescale_factor
          enddo
        end do
      endif
C Non-eq mean mass/particle for METPE=2 (mu_metpe, common /cmuk/):
C overwrite OSTABLOOK's GGchem-equilibrium default with the true, fully-settled value. M and any "<name>_BURIED" species are excluded.
      if (krome_on.eq.1) then
        mass(:) = krome_get_mass()
        do k=1,ntau
          n_tot_ne = sum(num_den(k,:))
          mass_tot_ne = sum(num_den(k,:)*mass(:))
          if (M_counter.eq.1) then
            n_tot_ne = n_tot_ne - num_den(k,M_index)
            mass_tot_ne = mass_tot_ne - num_den(k,M_index)*mass(M_index)
          endif
          do i_bur=1,n_buried_species
            n_tot_ne = n_tot_ne - num_den(k,buried_idx(i_bur))
            mass_tot_ne = mass_tot_ne
     >        - num_den(k,buried_idx(i_bur))*mass(buried_idx(i_bur))
          enddo
          if (n_tot_ne.gt.0.0) mu_metpe(k) = mass_tot_ne/n_tot_ne
        enddo
      endif
      if (krome_debug.eq.1) then
C Only close on the final outer iteration: closing every call (unit
C 3535 opens once, in first_call) made Fortran silently reopen it as fort.3535, freezing krome_bins_rates.dat at iteration 1 (confirmed 2026-08-12).
       if (it.eq.itmax) close(3535)
       if (it.eq.itmax) close(4141)
      endif
      !final output
        open(unit=77,file='krome_final_output.dat')
        write(77,'(A6,A9,A16)',Advance = 'No') 'Layer ','Time [s] '
     >,'Temperature [K] '
        do i=1,nsp
         write(77,'(A12,A9)',Advance = 'No') chem_spec(i),' [cm^-3] '
        enddo
         write(77,'(A,/)') ' '
        do k = 1,ntau
          write(77,'(I3,3(999E17.8e3))') k,time,T(k),
     >    num_den(k,:)
        enddo

C ITER-CHEM-DIAG 2026-10-13: append this iteration's CH4/OH/O/H2O
C across all layers (unit 4141 opened once in first_call, see above).
      if (krome_debug.eq.1 .and. idx_ch4_d.gt.0) then
        do k=1,ntau
          write(4141,'(I4,I4,4E17.8e3)') it,k,
     >      num_den(k,idx_ch4_d),num_den(k,idx_oh_d),
     >      num_den(k,idx_o_d),num_den(k,idx_h2o_d)
        enddo
      endif

C Returning the krome values to MARCS
      if (krome_return == 1) then
        do k=1,ntau
          do i=1,atom_counter
           num_den_at(k,index_at(i,1)) = num_den(k,index_at(i,2))
          enddo
          do i=1,mol_counter
           num_den_mol(k,index_mol(i,1)) = num_den(k,index_mol(i,2))
          enddo
          ppallmol(k,:) = num_den_mol(k,:)/Pcon(k)
          ppallat(k,:) = num_den_at(k,:)/Pcon(k)
          num_den_save(k,:) = num_den(k,:)
          do i=1,not_counter
            krome_not_pp(k,i) = num_den(k,index_not(i))/Pcon(k)
          enddo
        enddo
      endif

      if (krome_photo_on.eq.1) then
        !if ((ITSTOP.eq..True.).or.(it.eq.ITMAX)) then !write out all of fluxrad at the end of the iteration
         open(unit=7070,file='krome_flux_rad.dat')
         write(7070,'(A6,A17,A15,A24)') 'Layer ','Wavelength Index '
     >          ,'Wavelength [A] ','Fluxrad [eV/s/hz/cm2/sr]'
         do k=1,ntau
          do j=1,nwreal
              write(7070,'(I3,2(999E17.8e3))') k,WLOS(j)
     >         ,FLUX_RAD(k,j)
         enddo
        enddo
        close(7070)
       !endif
      endif
      return      
      end

      real*8 function cond_pvap(name, temp_k)
C Saturation vapour pressure [dyn/cm2] as VIRGA's pvaps.py (Buck 1981,
C do_buck=True); -1 for a condensate without a curve here.
      implicit none
      character(len=*) name
      real*8 temp_k, tc
      cond_pvap = -1.0d0
      if (trim(name).eq.'H2O') then
        tc = temp_k - 273.16d0
        if (temp_k.lt.273.16d0) then
          cond_pvap = 6.1115d3*exp((23.036d0 - tc/333.7d0)*tc
     >      /(tc + 279.82d0))
        else if (temp_k.lt.1048.0d0) then
          cond_pvap = 6.1121d3*exp((18.729d0 - tc/227.3d0)*tc
     >      /(tc + 257.87d0))
        else
          cond_pvap = 600.0d6
        endif
      endif
      return
      end
