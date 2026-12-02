C**********************************************************
C             MODULE OUTPUTOPTS
C**********************************************************
      MODULE outputopts
C     How many snapshot files the run writes (fort.7 &INVARPARAM):
C     NSNAPORB  snapshots over the last orbit, fort.26xx/50xx/64xx
C               (default 90, at most 100, the unit range 2600-2699)
C     NSNAPRUN  snapshots over the whole run, fort.27xx/70xx/90xx, plus
C               one of the initial state
C               (default 100, at most 2000, before unit 5000)
C     0 switches a series off.
      SAVE
      INTEGER :: NSNAPORB = 90
      INTEGER :: NSNAPRUN = 100
      END MODULE outputopts
