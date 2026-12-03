C**********************************************************
C             MODULE RTSPLIT
C**********************************************************
      MODULE rtsplit
C
C     Split radiation time step (INVARPARAM; corr-k only). With NUP > 0
C     the top NUP levels get new heating rates every NTSTEPIN_UP steps
C     and the levels below every NTSTEPIN_DEEP (a multiple of it).
C     NUP=0 (default): the whole column every NTSTEP_IN steps.
C
C     A full call solves the whole column, and saves what the
C     atmosphere below the cut does to the part above it. The cut is
C     edge NUP+1, the bottom of level NUP. To the two-stream equations
C     the deep part is a floor,
C        (flux up) = R*(flux down) + S,
C     where R and S follow exactly from the bottom-up sweep in ADD: for
C     the first layer below the cut, CK2 = DS - AS*CK1 (row 2J), so
C        R = (EL2+AS*EM2)/(EL1+AS*EM1)
C        S = CP - DS*EM2 - R*(CM - DS*EM1).
C     An upper call solves only the layers above the cut, with R and S
C     in place of the surface's RSFX and SFCS. NEWFLUX1 starts from the
C     saved upward intensities at the cut. For an unchanged column the
C     two kinds of call agree to rounding.
C
      include 'params.i'
      SAVE
      INTEGER NUP,NTSTEPIN_UP,NTSTEPIN_DEEP
C     Column solved by this thread's current RT call: RT layers (NLRT of
C     NL+1), LW sublayers (NDRT of 2*NL+2), column and band numbers.
C     LUPRT: upper call. LSVRT: full call that saves the cut.
      INTEGER :: NLRT=NL+1,NDRT=2*NL+2,ICRT=1,IBRT=1
      LOGICAL :: LUPRT=.FALSE.,LSVRT=.FALSE.
!$OMP THREADPRIVATE(NLRT,NDRT,ICRT,IBRT,LUPRT,LSVRT)
C     Saved at the cut, per g-point, band and column (allocated only if
C     NUP > 0). LW: R, S and 3 upward intensities (UINTENT); SW: R and
C     S per unit direct beam.
      REAL, ALLOCATABLE :: CUTLW(:,:,:,:),CUTSW(:,:,:,:)
C     Net flux (LW+SW, up, W/m2) at the cut: last full call, and the
C     change since then that the deep heating rates do not know about.
      REAL, ALLOCATABLE :: FCUT(:),DFCUT(:)
      CONTAINS
C
      SUBROUTINE SPLITCOL(LUP,LSV,IC)
C     Set this thread up for an RT call on column IC.
      LOGICAL LUP,LSV
      INTEGER IC
      LUPRT=LUP
      LSVRT=LSV
      ICRT=IC
      IF (LUP) THEN
         NLRT=NUP+1
         NDRT=2*NUP+1
      ELSE
         NLRT=NL+1
         NDRT=2*NL+2
      ENDIF
      END SUBROUTINE SPLITCOL
      END MODULE rtsplit
