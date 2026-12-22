      SUBROUTINE SETUPRAD_SIMPLE(Beta_V, Beta_IR, t, pr, P_PASS,
     &                           incident_starlight_fraction,TAURAY,TAUL,TAUGAS,TAUAER,
     &                           solar_calculation_indexer, DPG,
     &             ifsetup, ibinm, rfluxes_aerad, psol_aerad, heati_aerad, heats_aerad,
     &             fsl_up_aerad, fsl_dn_aerad, fir_up_aerad, fir_dn_aerad, fir_net_aerad, fsl_net_aerad,
     &             pbar, dpgsub, pbarsub,
     &           LLA, LLS, JDBLE, JDBLEDBLE, JN, JN2, iblackbody_above, ISL, IR, IRS,
     &           EMISIR, EPSILON, HEATI, HEATS, HEAT, SOLNET, TPI, SQ3, SBK, AM, AVG, ALOS,
     &  SCDAY,RGAS,GANGLE,GWEIGHT,GRATIO,EMIS,RSFX,NPROB,SOL,RAYPERBAR,WEIGHT,
     &  GOL,WOL,WAVE,TT,Y3,U0,FDEGDAY,
     &  WOT,GOT,PTEMPG,PTEMPT,G0,OPD,PTEMP,
     &  uG0,uTAUL,W0,uW0,uopd,U1S,
     &  U1I,TOON_AK,B1,B2,EE1,EM1,
     &  EM2,EL1,EL2,GAMI,AF,
     &  BF,EF,SFCS,B3,CK1,CK2,
     &  CP,CPB,CM,CMB,DIRECT,EE3,
     &  EL3,FNET,TMI,AS,DF,
     &  DS,XK,DIREC,DIRECTU,DINTENT,
     &  UINTENT,TMID,TMIU,tslu,total_downwelling,alb_tot,
     &  tiru,firu,fird,fsLu,fsLd,fsLn,alb_toa,fupbs,
     &  fdownbs,fnetbs,fdownbs2,fupbi,fdownbi,fnetbi,
     &  qrad,alb_tomi,alb_toai, num_layers, SLOPE,
     &  dpe, Pl, Tl, pe,
     &  k_IR, k_lowP, k_hiP, Tin, Pin, Freedman_met,
     &  Freedman_T, Freedman_P, Tl10, Pl10, temperature_val, pressure_val, tau_IRe, tau_Ve, k_IRl, k_Vl, tau_ray_temp,
     &  iband)

!     *********************************************************
!     *  Purpose            :  Defines all constants, and     *
!     *                        calculates pressure averaged   *
!     *                        absorption coefficients.       *
!     *                                                       *
!     *       THIS IS A SIMPLER VERSION OF SETUPRAD           *
!     * If you are attempting to add complexity to the model, *
!     * Such as adding more wavelength bins or mie calculations
!     * then consult that program first.                      *
!     * *******************************************************
      use corrkmodule, only : corrk_setup, TS_CORRK, PS_CORRK, TS_LOG_CORRK, 
     &           PS_LOG_CORRK, WGTS_CORRK, WNO_EDGES, WNO_CTRS, STEL_SPEC, INT_SPEC, TAURAY_PER_DPG,
     &           OPAC_CORRK, PLANCK_INTS, PLANCK_TS, MINWNOSTEL
      include 'rcommons.h'
      ! KENNEDY NOTES: Changing the hardcoded stuff to be dependent on channel numbers
      ! This block is repeated throughout the radiative transfer stuff, but I'm first changing here
      ! WEIGHT doesn't seem to be used anywhere
      ! WAVE depends on NPROB, which is definitely NTOTAL shaped, but it's not clear to me how it's used
      INTEGER LLA, LLS, JDBLE, JDBLEDBLE, JN, JN2, iblackbody_above, ISL, IR, IRS
      REAL EMISIR, EPSILON, HEATI(NLAYER), HEATS(NLAYER), HEAT(NLAYER), SOLNET
      REAL TPI, SQ3, SBK,AM, AVG, ALOS
C     Fraction of the stellar constant the column absorbs (picket Teff).
      REAL FLXFRAC
      REAL SCDAY, RGAS, GANGLE(3), GWEIGHT(3), GRATIO(3), EMIS(NBATCH), RSFX(NBATCH),NPROB(NBATCH),SOL(NBATCH)
      REAL RAYPERBAR(NBATCH),WEIGHT(NBATCH)
      REAL GOL(NBATCH,2*NL+2), WOL(NBATCH,2*NL+2), WAVE(5+1), TT(NL+1), Y3(NBATCH,3,2*NL+2), U0, FDEGDAY
      REAL WOT, GOT, PTEMPG(NBATCH), PTEMPT(NBATCH), G0(NBATCH,2*NL+2), OPD( NBATCH,2*NL+2), PTEMP(NBATCH,2*NL+2)
      REAL uG0(NBATCH,2*NL+2), uTAUL(NBATCH,2*NL+2), W0(NBATCH,2*NL+2), uW0(NBATCH,2*NL+2), uopd(NBATCH,2*NL+2),  U1S( NBATCH)
      REAL U1I(NBATCH), TOON_AK(NBATCH,2*NL+2), B1(NBATCH,2*NL+2), B2(  NBATCH,2*NL+2), EE1( NBATCH,2*NL+2), EM1(NBATCH,2*NL+2)
      REAL EM2(NBATCH,2*NL+2), EL1( NBATCH,2*NL+2), EL2(NBATCH,2*NL+2), GAMI(NBATCH,2*NL+2), AF(NBATCH,4*NL+4)
      REAL BF(NBATCH,4*NL+4), EF(NBATCH,4*NL+4), SFCS(NBATCH), B3(NBATCH,2*NL+2), CK1(NBATCH,2*NL+2), CK2(NBATCH,2*NL+2)
      REAL CP(NBATCH,2*NL+2), CPB(NBATCH,2*NL+2), CM(NBATCH,2*NL+2), CMB(NBATCH,2*NL+2), DIRECT(NBATCH,2*NL+2), EE3(NBATCH,2*NL+2)
      REAL EL3(NBATCH,2*NL+2), FNET(NBATCH,2*NL+2), TMI(NBATCH,2*NL+2), AS(NBATCH,4*NL+4), DF(NBATCH,4*NL+4)
      REAL DS(NBATCH,4*NL+4), XK(NBATCH,4*NL+4), DIREC(NBATCH,2*NL+2), DIRECTU(NBATCH,2*NL+2), DINTENT(NBATCH,3,2*NL+2)
      REAL UINTENT(NBATCH,3,2*NL+2), TMID(NBATCH,2*NL+2), TMIU(NBATCH,2*NL+2), tslu,total_downwelling,alb_tot
      REAL tiru, firu(NKGAUSS),fird(NKGAUSS),fsLu(NKGAUSS), fsLd(NKGAUSS),fsLn(NKGAUSS),alb_toa(NKGAUSS), fupbs(NL+1)
      REAL fdownbs(NL+1),fnetbs(NL+1),fdownbs2(NL+1), fupbi(NL+1),fdownbi(NL+1),fnetbi(NL+1)
      REAL qrad(NL+1),alb_tomi,alb_toai, SLOPE(NBATCH,2*NL+2)

      REAL tau_IRe(NKGAUSS,NL+1), tau_Ve(NKGAUSS,NL+1), tau_ray_temp(NKGAUSS, NL+1)
      real, dimension(NL+1) :: dpe, Pl, Tl, pe
      real :: k_IR, k_lowP, k_hiP, Tin, Pin, Freedman_met
      real :: Freedman_T, Freedman_P, Tl10, Pl10, temperature_val, pressure_val

      real, dimension(NKGAUSS, NL+1) :: k_IRl
      real, automatic, dimension(NKGAUSS, 2*NL+2) :: k_irl_doubled, k_ray_doubled
      real, dimension(NKGAUSS, NL+1) :: k_Vl
      ! New variables for calculating the IR absorbtion coefficient as a power law
      real, dimension(NDBL) :: IR_ABS_COEFFICIENT

! **********************************************************************
!
!           LOCAL DECLARATIONS
!
! **********************************************************************
      integer :: L, J, K, solar_calculation_indexer, I, iband
      REAL G,WVO, incident_starlight_fraction
      real, dimension(NKGAUSS)  :: Beta_IR
      real, dimension(NKGAUSS) :: Beta_V
      dimension rup_1(NGROUP)
      dimension rhoi(NRAD), dbnds(NRAD+1)
      dimension zbnds(6), pbnds(6), rn2ds(NRAD,6)
      ! these three arent used?
      dimension tauem(5,NBATCH), ssam(5,NBATCH), asmm(5,NBATCH)
      dimension temparr(6,NBATCH)
      dimension pbndsm(6)
      real, dimension(NBATCH,2*NL+2) :: TAURAY,TAUL, TAUGAS,TAUAER
      real dpg(nl+1), pbar(nl+1)
      real dpgsub(2*nl+2), pbarsub(2*nl+2)
      real t(NLAYER), pr(NLAYER)
      ! indorder not used
      integer i1, i2, indorder(5)
      logical all_ok
      integer ifsetup
      real ibinm
      real rfluxes_aerad(2,2,2)
      real psol_aerad
      real heati_aerad(NL+1)
      real heats_aerad(NL+1)
      real fsl_up_aerad(NL+1)
      real fsl_dn_aerad(NL+1)
      real fir_up_aerad(NL+1)
      real fir_dn_aerad(NL+1)
      real fir_net_aerad(NL+1)
      real fsl_net_aerad(NL+1)
      ! Corr-K common block:
    !   COMMON/CORRKGAS/OPAC_CORRK, TS_CORRK, PS_CORRK, TS_LOG_CORRK, PS_LOG_CORRK, WGTS_CORRK, WNO_EDGES, WNO_CTRS, STEL_SPEC,
    !  &      INT_SPEC, TAURAY_PER_DPG
    !   REAL :: OPAC_CORRK(NTGRID, NPGRID, NWNO, 8)
    !   REAL :: TS_CORRK(NTGRID), PS_CORRK(NPGRID), TS_LOG_CORRK(NTGRID), PS_LOG_CORRK(NPGRID), WGTS_CORRK(8) 
    !   REAL :: WNO_EDGES(NWNO+1), WNO_CTRS(NWNO), STEL_SPEC(NWNO), INT_SPEC(NWNO)
    !   REAL :: TAURAY_PER_DPG(NTGRID, NPGRID, NWNO)
      integer, AUTOMATIC :: stel_idx, chan_idx

      ! For getting a doubled grid for the IR channels
      REAL, AUTOMATIC :: LOG_START, LOG_END, LOG_STEP
      REAL, DIMENSION(NLAYER) :: P_PASS
      REAL, DIMENSION(2*NLAYER) :: P_PASS_SUB
! ******************************************
!            DEFINE CONSTANTS
! *****************************************
!
!     UNITS ARE (CM**2)/GM
!
!     ***********************
!     *  DATA FOR INFRARED  *
!     ***********************
!
!     GAUSS ANGLES AND GAUSS WEIGHTS FOR GAUSSIAN INTEGRATION
!     MOMENTS (USE FIRST MOMENT VALUES) N=3

      DATA PI     /3.14159265359/
!     ALOS   - LOCSHMIDT'S NUMBER (#/CM**3)
!     AM     - MOLECULAR WEIGHT OF AIR (G/MOL)
!     AVG    - AVAGODROS' NUMBER (#/MOL)
!     G      - GRAVITY (CM/S**2)
!     PI     - PI
!     RGAS   - UNIVERSAL GAS CONSTANT (ERG / MOL K)
!     SCDAY  - NUMBER OF SECONDS IN ONE DAY (S)
      AM= RGAS/R_AIR
      G = GA*100.
      AM= RGAS/R_AIR

      SQ3     =   SQRT(3.)
      JDBLE   =   2*NLAYER
      JDBLEDBLE = 2*JDBLE
      JN      =   JDBLE-1
      JN2     =   2*JDBLE-1
      TPI     =   2.*PI
      CPCON   =   GASCON/AKAP/1000.  ! Cp in J/gm/K
      FDEGDAY =   1.0E-4*G*SCDAY/CPCON

!     Get scalars from interface common block:
!     ISL        - do solar calculations when = 1
!     IR         - do infrared calculations when = 1
!     IRS        - do infrared scattering when = 1
!     FLXLIMDIF  - do flux limited diffusion correction = 1 ~MTR
!     UO         - SOLAR ZENITH ANGLE
!     EMISIR     - SURFACE IR EMISSIVITY
!     SFC_WIND   - wind speed at 10 m altitude (m/s)

      ISL          = 0
      IR           = 0
      IRS          = 0
      IF(DOSWRAD) THEN
        ISL = 1
      ENDIF
      IF(DOLWRAD) THEN
        IR  = 1
      ENDIF
      IF(LWSCAT) THEN
        IRS  = 1
      ENDIF

      ! SET WAVELENGTH LIMITS LLA AND LLS BASED ON VALUES OF ISL AND IR
      LLA = NBATCH
      LLS = 1

      IF(ISL .EQ. 0) THEN
          LLS = NKGAUSS+1
      ENDIF

      IF(IR .EQ. 0) THEN
          LLA = NKGAUSS
      ENDIF

      EMISIR       = SURFEMIS

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!    SET UP THE LAYER TEMPS     !!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      DO J = 2, NVERT
          TT(J) = T(J-1) * (P_PASS(J)/pr(J-1)) ** (log(T(J)/T(J-1))/log(pr(J)/pr(J-1)))
      END DO

      TT(1)=((T(1)-TT(2))/log(pr(1)/P_PASS(2)))*log(P_PASS(1)/pr(1))+T(1)
C     The linear extrapolation goes negative once the top layer is much
C     colder than the layer below it.
      IF (TT(1) .LT. 1.0) THEN
          TT(1) = T(1) * (P_PASS(1)/pr(1)) **
     &            (log(T(2)/T(1))/log(pr(2)/pr(1)))
      ENDIF

      TT(NLAYER) = T(NVERT) * ((P_PASS(NLAYER)*10)/(pr(NVERT)*10.0)) **
     &             (log(T(NVERT)/T(NVERT-1))/log((pr(NVERT)*10.0)/(pr(NVERT-1)*10.0)))

    !     The layer thickness in pressure should be the difference between
    !     the top and bottom edge of the layer.  Eg. So for layer 3, the layer thickness
    !     is the pressure at the boundaries 4 minus at the boundary 3.
    !     These boundary pressures are given in p_full (NZ+1 of them).
    !     The mass of these layers is this pressure thickness divide by G.
    !
    !     (NOTE - THE TOP LAYER IS FROM PTOP TO 0, SO AVERAGE = PTOP/2)
    !     P_PASS=PRESSURE AT EDGES OF LAYERS (PASCALS)
    !     PRESS - PRESSURE AT EDGE OF LAYER (dyne/cm^2)
    !     DPG   - MASS OF LAYER (G / CM**2)!    D PBAR
    !     PBARS - THICKNESS OF LAYER IN PRESSURE (BARS)
      P_PASS(1) = 10.0 ** (LOG10(P_PASS(2)) - (LOG10(P_PASS(3)) - LOG10(P_PASS(2))))

      DO J  = 2,NLAYER
          PBAR(J)  = (P_PASS(J)-P_PASS(J-1))*1e-5
          DPG(J)   = ((P_PASS(J) * 10.0)-(P_PASS(J-1)*10.0)) / G
      END DO

      PBAR(1)  = 10.0 ** (LOG10(PBAR(2)) - (LOG10(PBAR(3)) - LOG10(PBAR(2))))
      DPG(1)   = 10.0 ** (LOG10(DPG(2))  - (LOG10(DPG(3))  - LOG10(DPG(2))))

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !!!!!! LW sublayers: each RT layer split at its level  !!!!!!
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
C     The doubled LW grid takes its structure from the RT itself: flux
C     index k is the bottom of sublayer k, odd boundaries 2K-1 are the
C     RT layer edges p_pass(K) (where radtran reads the layer-edge
C     fluxes back) and even boundaries 2K are the GCM levels pr(K)
C     (where the Planck function uses T(K); the odd ones use TT(K)). So
C     RT layer 1 is sublayer 1, and RT layer K+1 (edges p_pass(K) to
C     p_pass(K+1), holding level K) is sublayers 2K (p_pass(K) to
C     pr(K)) and 2K+1 (pr(K) to p_pass(K+1)). The last sublayer, from
C     p_pass(NL+1) to pr(NL+1), both the surface, is empty. P_PASS_SUB(k) is the pressure at the bottom
C     of sublayer k.
      DPGSUB(1)     = DPG(1)
      PBARSUB(1)    = PBAR(1)
      P_PASS_SUB(1) = P_PASS(1)
      DO K = 1, NL+1
          DPGSUB(2*K)      = ((pr(K) - P_PASS(K)) * 10.0) / G
          PBARSUB(2*K)     = (pr(K) - P_PASS(K)) * 1e-5
          P_PASS_SUB(2*K)  = pr(K)
          IF (K .LE. NL) THEN
              DPGSUB(2*K+1)     = ((P_PASS(K+1) - pr(K)) * 10.0) / G
              PBARSUB(2*K+1)    = (P_PASS(K+1) - pr(K)) * 1e-5
              P_PASS_SUB(2*K+1) = P_PASS(K+1)
          END IF
      END DO

      TAURAY(:,:) = 0.0
      TAUAER(:,:) = 0.0
      TAUGAS(:,:) = 0.0
      TAUL(:,:)   = 0.0

      WOL(:,:)    = 0.0
      GOL(:,:)    = 0.0

      IF (opacity_method .EQ. 'picket') THEN
          IF (NIR .EQ. 1) THEN
              WRITE(*,*) 'Stopping! Running picket fence gas optics with the wrong number of channels'
              STOP
          ENDIF
      ENDIF

      IF (opacity_method .EQ. 'picket') THEN
C       Picket-fence Teff needs the fraction of SOLC_IN*(1-TOAALB) the
C       column absorbs, mu*PSOL/SOLC: mu itself in 3-D (PSOL=SOLC), but
C       0.25 with L1DZENITH (SOLC/4*sqrt(3) along mu = 1/sqrt(3)).
        FLXFRAC = incident_starlight_fraction
        IF (SOLC_IN*(1.0-TOAALB) .GT. 0.0) FLXFRAC =
     &      incident_starlight_fraction*PSOL_aerad/(SOLC_IN*(1.0-TOAALB))
        CALL opacity_wrapper(t, P_PASS, tau_IRe, tau_Ve, Beta_V, Beta_IR, GA, FLXFRAC,
     &           LLA, LLS, JDBLE, JDBLEDBLE, JN, JN2, iblackbody_above, ISL, IR, IRS,
     &           EMISIR, EPSILON, HEATI, HEATS, HEAT, SOLNET, TPI, SQ3, SBK, AM, AVG, ALOS,
     &  SCDAY,RGAS,GANGLE,GWEIGHT,GRATIO,EMIS,RSFX,NPROB,SOL,RAYPERBAR,WEIGHT,
     &  GOL,WOL,WAVE,TT,Y3,U0,FDEGDAY,
     &  WOT,GOT,PTEMPG,PTEMPT,G0,OPD,PTEMP,
     &  uG0,uTAUL,W0,uW0,uopd,U1S,
     &  U1I,TOON_AK,B1,B2,EE1,EM1,
     &  EM2,EL1,EL2,GAMI,AF,
     &  BF,EF,SFCS,B3,CK1,CK2,
     &  CP,CPB,CM,CMB,DIRECT,EE3,
     &  EL3,FNET,TMI,AS,DF,
     &  DS,XK,DIREC,DIRECTU,DINTENT,
     &  UINTENT,TMID,TMIU,tslu,total_downwelling,alb_tot,
     &  tiru,firu,fird,fsLu,fsLd,fsLn,alb_toa,fupbs,
     &  fdownbs,fnetbs,fdownbs2,fupbi,fdownbi,fnetbi,
     &  qrad,alb_tomi,alb_toai, num_layers,
     &  dpe, Pl, Tl, pe,
     &  k_IR, k_lowP, k_hiP, Tin, Pin, Freedman_met,
     &  Freedman_T, Freedman_P, Tl10, Pl10, temperature_val, pressure_val, k_IRl, k_Vl)
        
        ! Thomas Hack to get consistency between DG and PF column densities starts here
        DO L = solar_calculation_indexer,NKGAUSS
          DO J     =   1,NLAYER
            TAUGAS(L,J) = k_VL(L,J)*10. * DPG(J)
          END DO
        END DO
        k_irl_doubled = 0.0
C       Each LW sublayer takes the opacity of the RT layer it belongs to:
C       sublayer 1 is layer 1, sublayers 2K and 2K+1 are layer K+1, and
C       the empty last sublayer takes the bottom layer's.
        DO L = NKGAUSS+1,NBATCH
          DO J     =   1,NDBL
            k = MIN(J/2+1, NLAYER)
            k_irl_doubled(L-NKGAUSS,J) = k_irl(L-NKGAUSS, k)
          END DO
        END DO
        DO L  = NKGAUSS+1,NBATCH
          DO J     =   1,NDBL
            TAUGAS(L,J) = k_irl_doubled(L-NKGAUSS,J)*10. * DPGSUB(J)
            ! write(*,*) J
          END DO
        END DO
        ! Thomas Hack to get consistency between DG and PF column densities ends here

    !     Old code for smoothing and stuff:
    !     DO L = solar_calculation_indexer, NSOL
    !       tau_Ve(L,NLAYER) = 10.0**(LOG10(tau_Ve(L,NLAYER-1))+(LOG10(tau_Ve(L,NLAYER-1)) - LOG10(tau_Ve(L,NLAYER-2))))
    !     END DO

    !     DO L = NSOL+1, NTOTAL
    !       tau_IRe(L-NSOL,NLAYER) = 10.0 ** (LOG10(tau_IRe(L-NSOL,NLAYER-1))+
    !  &            (LOG10(tau_IRe(L-NSOL,NLAYER-1))-LOG10(tau_IRe(L-NSOL,NLAYER-2))))
    !     END DO

    !     DO L = solar_calculation_indexer, NSOL
    !         DO J = 1,NLAYER
    !             TAUGAS(L,J) = tau_Ve(L,J)
    !         END DO
    !     END DO

    !     DO L = NSOL+1, NTOTAL
    !         k  =  1
    !         DO  J = 1,NDBL,2
    !             TAUGAS(L, J)   = tau_IRe(L - NSOL, k)
    !             TAUGAS(L, J+1) = tau_IRe(L - NSOL, k)+ ABS(tau_IRe(L - NSOL,k) - tau_IRe(L - NSOL,k+1)) / 2.0
    !             k = k + 1
    !         END DO
    !     END DO
      ELSE IF (opacity_method .EQ. 'dogray') THEN
          if (NSOL .gt. 1) then
              Beta_V(1) = 1.0
              Beta_V(2) = 0.0
              Beta_V(3) = 0.0

              Beta_IR(1) = 1.0
              Beta_IR(2) = 0.0
          else
              Beta_V(1)  = 1.0
              Beta_IR(1) = 1.0
          end if

          ! Calculate the opacity power law
          ! Split it up into if statements for better efficiency
          ! If the opacity power law is zero, resume using double gray


          IF (OPACIR_POWERLAW.eq.0) THEN
            DO J  = 1,(2*nl+2)
              IR_ABS_COEFFICIENT(J) = ABSLW
            END DO
          ELSE IF (OPACIR_POWERLAW.eq.1) THEN
            DO J  = 1,(2*nl+2)
              IR_ABS_COEFFICIENT(J) = ABSLW
     &        * MAX(1e-6, (P_PASS_SUB(J) / OPACIR_REFPRES))
            END DO
          ELSE IF (OPACIR_POWERLAW.eq.2) THEN
            DO J  = 1,(2*nl+2)
              IR_ABS_COEFFICIENT(J) = ABSLW
     &        * MAX(1e-6, (P_PASS_SUB(J) / OPACIR_REFPRES))
     &        * MAX(1e-6, (P_PASS_SUB(J) / OPACIR_REFPRES))
            END DO
          ELSE IF (OPACIR_POWERLAW.eq.3) THEN
            DO J  = 1,(2*nl+2)
              IR_ABS_COEFFICIENT(J) = ABSLW
     &        * MAX(1e-6, (P_PASS_SUB(J) / OPACIR_REFPRES))
     &        * MAX(1e-6, (P_PASS_SUB(J) / OPACIR_REFPRES))
     &        * MAX(1e-6, (P_PASS_SUB(J) / OPACIR_REFPRES))
            END DO
          ELSE
            DO J  = 1,(2*nl+2)
              IR_ABS_COEFFICIENT(J) = ABSLW * MAX(1e-6, ((P_PASS_SUB(J) / OPACIR_REFPRES) ** OPACIR_POWERLAW))
            END DO
          END IF

          ! Set the tau gas equal to the absorbtion coefficient times dpg
          DO L = solar_calculation_indexer,NKGAUSS
              DO J     =   1,NLAYER
                  TAUGAS(L,J) = ABSSW * DPG(J)
              END DO
          END DO

          DO L  = NKGAUSS+1,NBATCH
             DO J     =   1,NDBL
                 TAUGAS(L,J)=IR_ABS_COEFFICIENT(J)*DPGsub(J)
             END DO
          END DO
      ELSE IF (opacity_method .EQ. 'correk') THEN
        CALL opacity_wrapper_corrk(t, P_PASS, tau_IRe, tau_Ve, Beta_V, Beta_IR, GA, incident_starlight_fraction,
     &           LLA, LLS, JDBLE, JDBLEDBLE, JN, JN2, iblackbody_above, ISL, IR, IRS,
     &           EMISIR, EPSILON, HEATI, HEATS, HEAT, SOLNET, TPI, SQ3, SBK, AM, AVG, ALOS,
     &  SCDAY,RGAS,GANGLE,GWEIGHT,GRATIO,EMIS,RSFX,NPROB,SOL,RAYPERBAR,WEIGHT,
     &  GOL,WOL,WAVE,TT,Y3,U0,FDEGDAY,
     &  WOT,GOT,PTEMPG,PTEMPT,G0,OPD,PTEMP,
     &  uG0,uTAUL,W0,uW0,uopd,U1S,
     &  U1I,TOON_AK,B1,B2,EE1,EM1,
     &  EM2,EL1,EL2,GAMI,AF,
     &  BF,EF,SFCS,B3,CK1,CK2,
     &  CP,CPB,CM,CMB,DIRECT,EE3,
     &  EL3,FNET,TMI,AS,DF,
     &  DS,XK,DIREC,DIRECTU,DINTENT,
     &  UINTENT,TMID,TMIU,tslu,total_downwelling,alb_tot,
     &  tiru,firu,fird,fsLu,fsLd,fsLn,alb_toa,fupbs,
     &  fdownbs,fnetbs,fdownbs2,fupbi,fdownbi,fnetbi,
     &  qrad,alb_tomi,alb_toai, num_layers,
     &  dpe, Pl, Tl, pe,
     &  k_IR, k_lowP, k_hiP, Tin, Pin, Freedman_met,
     &  Freedman_T, Freedman_P, Tl10, Pl10, temperature_val, pressure_val, k_IRl, k_Vl, tau_ray_temp,
     &  iband)
        ! WRITE(*,*) solar_calculation_indexer
        ! solar calculation indexer is 1 when mu>0, NSOL+1 when mu==0, so we skip this loop
        ! when starlight is a non-issue
        ! Thomas Hack to get consistency between DG and PF column densities starts here
        DO L = solar_calculation_indexer,NKGAUSS
          DO J     =   1,NLAYER
            TAUGAS(L,J) = k_VL(L,J)*10. * DPG(J)
            TAURAY(L,J) = tau_ray_temp(L,J)*10. * DPG(J)
          END DO
        END DO
        k_irl_doubled = 0.0
        k_ray_doubled = 0.0
        DO L = NKGAUSS+1,NBATCH
          DO J     =   1,NDBL
            k = MIN(J/2+1, NLAYER)
            k_irl_doubled(L-NKGAUSS,J) = k_irl(L-NKGAUSS, k)
            k_ray_doubled(L-NKGAUSS,J) = tau_ray_temp(L-NKGAUSS, k)
          END DO
        END DO
        ! multiply opacities by deltaP/g to get optical depths
        DO L  = NKGAUSS+1,NBATCH
          DO J     =   1,NDBL
            TAUGAS(L,J) = k_irl_doubled(L-NKGAUSS,J)*10. * DPGSUB(J)
            TAURAY(L,J) = k_ray_doubled(L-NKGAUSS,J)*10. * DPGSUB(J)
          END DO
        END DO
        ! Thomas Hack to get consistency between DG and PF column densities ends here

    !     Old code for smoothing and stuff (in case we need it later):
    !     DO L = MAX(solar_calculation_indexer,MINWNOSTEL*8),NSOL
    !       tau_Ve(L,NLAYER) = 10.0**(LOG10(tau_Ve(L,NLAYER-1))+(LOG10(tau_Ve(L,NLAYER-1)) - LOG10(tau_Ve(L,NLAYER-2))))
    !       tau_ray_temp(L, NLAYER) = 10.0**(LOG10(tau_ray_temp(L, NLAYER-1))+(LOG10(tau_ray_temp(L, NLAYER-1)) 
    !  &         - LOG10(tau_ray_temp(L, NLAYER-2))))
    !     END DO

    !     DO L = NSOL+1, NTOTAL
    !       tau_IRe(L-NSOL,NLAYER) = 10.0 ** (LOG10(tau_IRe(L-NSOL,NLAYER-1))+
    !  &            (LOG10(tau_IRe(L-NSOL,NLAYER-1))-LOG10(tau_IRe(L-NSOL,NLAYER-2))))
    !     END DO

    !     DO L = MAX(solar_calculation_indexer,MINWNOSTEL*8),NSOL
    !         DO J = 1,NLAYER
    !             TAUGAS(L,J) = tau_Ve(L,J)
    !             TAURAY(L,J) = tau_ray_temp(L,J)
    !         END DO
    !     END DO
        
    !     ! smooth out the IR optical depths to twice the resolution (linear interpolation)
    !     DO L = NSOL+1, NTOTAL
    !         k  =  1
    !         DO  J = 1,NDBL,2
    !             TAUGAS(L, J)   = tau_IRe(L - NSOL, k)
    !             TAUGAS(L, J+1) = tau_IRe(L - NSOL, k)+ ABS(tau_IRe(L - NSOL,k) - tau_IRe(L - NSOL,k+1)) / 2.0

    !             TAURAY(L, J)   = tau_ray_temp(L-NSOL, k)
    !             TAURAY(L, J+1) = tau_ray_temp(L-NSOL, k)+ ABS(tau_ray_temp(L-NSOL,k) - tau_ray_temp(L-NSOL,k+1)) / 2.0
    !             k = k + 1
    !         END DO
    !     END DO
      END IF

      FNET(:,:)   = 0.0
      TMI(:,:)    = 0.0
      DIRECT(:,:) = 0.0

!     @@@@@@@@@    RAYLEIGH SCATTERING CONDITIONAL    @@@@@@@@@@@@@@@
!     WAVE MUST BE IN MICRONS
!     CALCULATE RAYLEIGH OPTICAL DEPTH PARAMETERS.

      IF (RAYSCAT) THEN
        if ((opacity_method .EQ. 'picket') .or. (opacity_method .EQ. 'dogray')) then
          DO J = 1,NLAYER
            ! Calculate the rayleigh scattering
            DO L = 1,NBATCH
              if( L .LE. NKGAUSS )then
                TAURAY(L,J) = RAYPERBARCONS(L) * PBAR(J)
              else
                TAURAY(L,J)= 0.0
              endif
            END DO
          END DO
        else if (opacity_method .EQ. 'correk') then
          ! already done a few lines up
          continue
          ! DO J = 1, NLAYER
          !   DO L = 1, NTOTAL
          !     TAURAY(L,J) = 0.0
          !   END DO
          ! END DO
        END IF
        
      ELSE
C       All of it: the corr-k IR Rayleigh depths above fill the doubled
C       grid, 1..NDBL, not only 1..NLAYER.
        TAURAY(:,:) = 0.0
      ENDIF
      if ((opacity_method .EQ. 'picket') .or. (opacity_method .EQ. 'dogray')) then
        DO L   =   1,NKGAUSS
          SOL(L)  = PSOL_aerad
        END DO
      else if (opacity_method .EQ. 'correk') then
        DO L   =   1,NKGAUSS
          SOL(L)  = PSOL_aerad * STEL_SPEC(iband)
        END DO
      END IF

! *********************************************************************
!
!     COMPUTE PLANCK FUNCTION TABLE. WAVE IS IN UNITS OF MICRONS.
!
! **********************************************************************
!     Set <iblackbody_above> = 1 to include a source of radiation
!     at the top of the radiative transfer model domain

      iblackbody_above = 0.0

!     Set <ibeyond_spectrum> = 1 to include blackbody radiation at
!     wavelengths longer than WAVE(NWAVE+1) in PLANK(NWAVE+1-NSOL) and
!     at wavelengths shorter than WAVE(NSOL+1) in PLANK(1)

      ibeyond_spectrum = 0

      RETURN
      END
