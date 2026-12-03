C**********************************************************               
C             SUBROUTINE FINALORB
C**********************************************************               
      SUBROUTINE FINALORB(KOUNT,KTOTAL,TSPO,ITSOUT,IFTOUT,ISFOUT,NORB)
C     Writes NORB snapshots spread over the last orbit (TSPO steps), or
C     one every step if the orbit has no more than NORB steps.
      INTEGER NORB

      REAL FK,CHECK

      IF (TSPO.LE.REAL(NORB)) THEN
         CALL XSECT2
         CALL FILECOPY(ITSOUT,IFTOUT,ISFOUT)
         ITSOUT=ITSOUT+1
         IFTOUT=IFTOUT+1
         ISFOUT=ISFOUT+1
      ELSE
         FK=KOUNT-(KTOTAL-TSPO+1)
         CHECK=MOD(FK,TSPO/REAL(NORB))
         IF (INT(CHECK).EQ.0) THEN
            CALL XSECT2
            CALL FILECOPY(ITSOUT,IFTOUT,ISFOUT)
            ITSOUT=ITSOUT+1
            IFTOUT=IFTOUT+1
            ISFOUT=ISFOUT+1
         ENDIF
      ENDIF

      RETURN
      END
