C**********************************************************
C             MODULE RUNOPTS
C**********************************************************
      MODULE runopts
C     Run-wide fort.7 options that belong to no single subsystem (the
C     subsystems keep their own: cloud settings in cloudsettings, dye
C     settings in tracerclds). PRIVATE apart from the listed variables,
C     so a "use" never exports the params.i constants.
      include 'params.i'
      SAVE
      PRIVATE
      PUBLIC :: DATA_DIR, NSNAPORB, NSNAPRUN, LBENCH, L1COLRT, ZEN1COL,
     &          T1COL, LTFRCEDDY
C
C     --- &INVARPARAM ---------------------------------------------------
C     Where the input data live: DATA_DIR holds CLOUD_DATA/ and the
C     corr-k band sets (11bands/, 30bands/, ...), absolute or relative to
C     the run directory. Default '../', the repository when the run
C     directory is one level below it; INIVARPARAM adds a trailing '/'.
      CHARACTER(len=256) :: DATA_DIR = '../'
C
C     Snapshot files: NSNAPORB over the last orbit, fort.26xx/50xx/64xx
C     (default 90, at most 100, the unit range 2600-2699); NSNAPRUN over
C     the whole run, fort.27xx/70xx/90xx, plus one of the initial state
C     (default 100, at most 2000, before unit 5000). 0 = off.
      INTEGER :: NSNAPORB = 90
      INTEGER :: NSNAPRUN = 100
C
C     Benchmark mode: T skips both snapshot series, so timings are not
C     dominated by output. Default F.
      LOGICAL :: LBENCH = .FALSE.
C
C     Single-column RT mode: T runs the RT once, for one column with the
C     initial-condition profile (RESTTT of fort.7, via TRS in SETZT) at
C     p*=P0 and stellar zenith angle ZEN1COL (degrees; with L1DZENITH=T
C     the planet-average geometry instead), writes rt1col.txt and
C     rt1col_bands.txt, and stops. Default F. T1COL: that profile in K,
C     top to bottom.
      LOGICAL :: L1COLRT = .FALSE.
      REAL :: ZEN1COL = 0.0
      REAL T1COL(NL)
C
C     --- &INPRSIJ ------------------------------------------------------
C     LTFRCEDDY: T applies the TFRC Rayleigh friction to the eddies only
C     (zonal wavenumber m>0), leaving the zonal-mean wind and so the
C     axial angular momentum undamped; F (default) damps the whole wind
C     toward rest.
      LOGICAL :: LTFRCEDDY = .FALSE.
      END MODULE runopts
