C
C-------------------------------------------------------------------------
C                   Main program
C-------------------------------------------------------------------------
C
        PROGRAM FOLLOWBODIES

        include 'swift.inc'

        REAL*4, DIMENSION(:,:,:), ALLOCATABLE :: DATA4
        INTEGER*4, PARAMETER :: NFOLMAX = 20
        REAL*4, DIMENSION(:,:), ALLOCATABLE :: TT,TA,TINC,TE,
     &                                       TCAPOM,TOMEGA,TCAPM
        INTEGER*4 :: NTUSED

        INTEGER*4 NB(-NPLMAX:NFOLMAX),NBMAX,NT
        INTEGER*4 NBC(-NPLMAX:NFOLMAX),NCG,J,JFOL
        REAL*8 XJ(NPLMAX),YJ(NPLMAX),ZJ(NPLMAX),MASS(NPLMAX)
        REAL*8 VXJ(NPLMAX),VYJ(NPLMAX),VZJ(NPLMAX),TTINC(NTPMAX)
        REAL*8 TTX(NTPMAX),TTY(NTPMAX),TTZ(NTPMAX)
        INTEGER*4 NPFOL,IDFOL(NFOLMAX)
        REAL*8 TTA(NTPMAX),TTE(NTPMAX)
        INTEGER*4 NBOD,NTP,IERR
        INTEGER*4 IFLGCHK,IU,NLEFT,I,ID
        INTEGER*4 IO_READ_HDR,IO_READ_LINE,IREAD
        INTEGER*4 IO_READ_HDR_R,IO_READ_LINE_R

        REAL*8 T0,TSTOP,DT,DTOUT,DTDUMP,DR,TTCAPOM(NTPMAX),IMOY
        REAL*8 T,AMOY,EMOY
        REAL*8 OR2,IR2
        REAL*8 IRMOY,OMOY,KXMOY,KYMOY,KZMOY
        REAL*8 RHA,SIGA

        REAL*8 RMIN,RMAX,RMAXU,QMIN,RPLSQ(NPLMAX),KX,KY,KZ,KXR,KYR
        LOGICAL COLL
        LOGICAL*2 LCLOSE,OK
        REAL*8 A,E,INC,CAPOM,OMEGA,CAPM,J2RP2,J4RP4,KZR,SIGI,SIGO
        REAL*8 ORMOY,RHO

        CHARACTER*256 OUTFILE,INPARFILE,INPLFILE,FOPENSTAT,
     &               DIRO,DIRS,GNAME,FOLLOWBODIES_OUTPUT,COUNTFILE

        COLL=.FALSE.

        WRITE(*,*) 'Enter name of outfile:'
        READ(*,'(A)') FOLLOWBODIES_OUTPUT
              PRINT*,FOLLOWBODIES_OUTPUT
        WRITE(*,*) 'Enter name of particle-count file:'
        READ(*,'(A)') COUNTFILE
        PRINT*,TRIM(COUNTFILE)

        WRITE(*,*) 'Enter name of parameter data file : '
        READ(*,'(a)') inparfile
        call io_init_param_multirun(inparfile,t0,tstop,dt,dtout,dtdump,
     &         iflgchk,rmin,rmax,rmaxu,qmin,lclose,diro,dirs,gname,
     &         outfile,fopenstat)

        WRITE(*,*) 'Enter final time (estimated) :'
        READ(*,*)TSTOP
        NT=NINT(TSTOP/DTOUT)
        print*,nt
        WRITE(*,*) 'One data over :'
        READ(*,*)NCG

        WRITE(*,*) ' '
        WRITE(*,*) 'Enter name of planet data file : '
        READ(*,'(A)') INPLFILE
        call io_init_pl(inplfile,lclose,iflgchk,nbod,mass,xj,yj,zj,
     &     vxj,vyj,vzj,rplsq,j2rp2,j4rp4)
        IU = 20
        NB = 0
        NBC = 0
        DR = 180.0D0/PI
        T=-1.0d0

        NPFOL = 0
        WRITE(*,*) ' '

C---------------------------------------------------------------------
C     Allocate orbital element time-series arrays.
C     NTUSED = NT/NCG + 1: actual stored time steps per body (NT output
C     steps downsampled by NCG, plus 1 for integer rounding guard).
C     Second dimension spans -NBOD:NPFOL, sized to the actual number
C     of planets including Sun (NBOD, negative indices), swarm average
C     (index 0), and individually followed test particles (NPFOL,
C     positive indices).
C     Arrays are:
C     TT=time, TA=semi-major axis, TE=eccentricity, TINC=inclination,
C     TCAPOM=longitude of ascending node, TOMEGA=argument of perihelion,
C     TCAPM=mean anomaly.
C---------------------------------------------------------------------
        NTUSED = NT / NCG + 1
        ALLOCATE(TT(NTUSED, -NBOD:NPFOL), source=0.0)
        ALLOCATE(TA(NTUSED, -NBOD:NPFOL), source=0.0)
        ALLOCATE(TE(NTUSED, -NBOD:NPFOL), source=0.0)
        ALLOCATE(TINC(NTUSED, -NBOD:NPFOL), source=0.0)
        ALLOCATE(TCAPOM(NTUSED, -NBOD:NPFOL), source=0.0)
        ALLOCATE(TOMEGA(NTUSED, -NBOD:NPFOL), source=0.0)
        ALLOCATE(TCAPM(NTUSED, -NBOD:NPFOL), source=0.0)

        IF (BTEST(IFLGCHK,0)) THEN
           WRITE(*,*) ' Reading an INTEGER*2 binary file '
        ELSE IF(BTEST(IFLGCHK,1)) THEN
           WRITE(*,*) ' Reading a REAL*4 binary file '
        ELSE
           WRITE(*,*) ' Error: no binary file format specified '
           WRITE(*,*) '        in param file '
           STOP 1
        ENDIF

        NTP=0

        OPEN(UNIT=IU, FILE=TRIM(DIRO)//'/'//OUTFILE,
     &                    STATUS='OLD',FORM='UNFORMATTED')
        open(unit=10,file=COUNTFILE,status='UNKNOWN')
        IREAD = 0
        MAIN_LOOP: DO WHILE (T.LT.TSTOP)
          IF (BTEST(IFLGCHK,0))  THEN        ! Bit 0 i set = Integer*2
            IERR = IO_READ_HDR(IU,T,NBOD,NLEFT)
          ELSE
            IERR = IO_READ_HDR_R(IU,T,NBOD,NLEFT)
          ENDIF
          IF (IERR.NE.0) EXIT MAIN_LOOP
          if (mod(iread,50).eq.0) print*,'T = ',t,' NBOD=',nbod
          iread = iread+1
          write(10,*)sngl(T),nleft
          DO I=2,NBOD
            IF (BTEST(IFLGCHK,0))  THEN    ! Bit 0 i set = Integer*2
              IERR = IO_READ_LINE(IU,ID,A,E,INC,CAPOM,OMEGA,CAPM)
            ELSE
              IERR = IO_READ_LINE_R(IU,ID,A,E,INC,CAPOM,OMEGA,CAPM)
            ENDIF
            IF(IERR.NE.0) EXIT MAIN_LOOP
            IF (NBC(ID).EQ.0) THEN
              NB(ID)=NB(ID)+1
              TT(NB(ID),ID)=SNGL(T)
              TA(NB(ID),ID)=SNGL(A)
              TE(NB(ID),ID)=SNGL(E)
              TINC(NB(ID),ID)=SNGL(INC*DR)
              TCAPOM(NB(ID),ID)=SNGL(CAPOM*DR)
              TOMEGA(NB(ID),ID)=SNGL(OMEGA*DR)
              TCAPM(NB(ID),ID)=SNGL(CAPM*DR)
            END IF
            NBC(ID)=NBC(ID)+1
            IF (NBC(ID).EQ.NCG) NBC(ID)=0
          END DO
          NTP=0
          DO I=1,NLEFT
            IF(BTEST(IFLGCHK,0))  THEN ! BIT 0 IS SET
              IERR = IO_READ_LINE(IU,ID,A,E,INC,CAPOM,OMEGA,CAPM)
            ELSE
              IERR = IO_READ_LINE_R(IU,ID,A,E,INC,CAPOM,OMEGA,CAPM)
            ENDIF
            IF(IERR.NE.0) EXIT MAIN_LOOP
            IF ((E.LT.1.0d0).and.(e.gt.0.0d0)) THEN
              NTP=NTP+1
              TTA(NTP)=A
              TTE(NTP)=E
              TTINC(NTP)=INC
              TTCAPOM(NTP)=CAPOM
              CALL KEPLER_STUFF(A,E,INC,CAPOM,OMEGA,CAPM,
     &                          TTX(NTP),TTY(NTP),TTZ(NTP))
            END IF
            OK = .FALSE.
            DO J=1,NPFOL
              IF (ID.EQ.IDFOL(J)) THEN
                JFOL = J
                OK = .TRUE.
              END IF
            END DO
            IF (OK) THEN
              IF (NBC(ID).EQ.0) THEN
                NB(JFOL)=NB(JFOL)+1
                TT(NB(JFOL),JFOL)=SNGL(T)
                TA(NB(JFOL),JFOL)=SNGL(A)
                TE(NB(JFOL),JFOL)=SNGL(E)
                TINC(NB(JFOL),JFOL)=SNGL(INC*DR)
                TCAPOM(NB(JFOL),JFOL)=SNGL(CAPOM*DR)
                TOMEGA(NB(JFOL),JFOL)=SNGL(OMEGA*DR)
                TCAPM(NB(JFOL),JFOL)=SNGL(CAPM*DR)
              END IF
              NBC(JFOL)=NBC(JFOL)+1
              IF (NBC(JFOL).EQ.NCG) NBC(JFOL)=0
            END IF
          END DO

          IF ((NTP.GT.0).AND.(NBC(0).EQ.0)) THEN
            NB(0)=NB(0)+1
            TT(NB(0),0)=SNGL(T)
            AMOY = 0.0D0
            EMOY = 0.0D0
            KXMOY = 0.0d0
            KYMOY = 0.0d0
            KZMOY = 0.0d0
            OMOY = 0.0D0
            DO I = 1,NTP
              AMOY = AMOY+TTA(I)
              EMOY = EMOY+TTE(I)
              KXMOY = KXMOY+SIN(TTINC(I))*SIN(TTCAPOM(I))
              KYMOY = KYMOY-SIN(TTINC(I))*COS(TTCAPOM(I))
              KZMOY = KZMOY+COS(TTINC(I))
            END DO
            AMOY = AMOY/NTP
            EMOY = EMOY/NTP
            KXMOY = KXMOY/NTP
            KYMOY = KYMOY/NTP
            KZMOY = KZMOY/NTP
            IMOY = ACOS(KZMOY)
            OMOY = ATAN2(KXMOY,-KYMOY)
            IRMOY = 0.0D0
            ORMOY = 0.0D0
            DO I = 1,NTP
              KX = SIN(TTINC(I))*SIN(TTCAPOM(I))
              KY = -SIN(TTINC(I))*COS(TTCAPOM(I))
              KZ = COS(TTINC(I))
              KXR = KX+KX*KZMOY-KX*KXMOY*KXMOY-KXMOY*KYMOY*KY
     &                          -KXMOY*KZ-KXMOY*KZ*KZMOY
              KYR = KXMOY*KYMOY*KX-KY-KY*KZMOY+KY*KYMOY*KYMOY
     &                          +KYMOY*KZ+KYMOY*KZ*KZMOY
              KZR = KX*KXMOY+KY*KYMOY+KZ*KZMOY
              IRMOY = IRMOY+ACOS(KZR)
              ORMOY = ORMOY+ATAN2(KXR,KYR)
              TTX(I) = ACOS(KZR)
              TTY(I) = ATAN2(KXR,KYR)
            END DO
            IRMOY = IRMOY/NTP
            ORMOY = ORMOY/NTP
            SIGI = 0.0D0
            SIGO = 0.0D0
            SIGA = 0.0d0
            DO I = 1,NTP
              KX = SIN(TTINC(I))*SIN(TTCAPOM(I))
              KY = -SIN(TTINC(I))*COS(TTCAPOM(I))
              KZ = COS(TTINC(I))
              KXR = KX+KX*KZMOY-KX*KXMOY*KXMOY-KXMOY*KYMOY*KY
     &                          -KXMOY*KZ-KXMOY*KZ*KZMOY
              KYR = KXMOY*KYMOY*KX-KY-KY*KZMOY+KY*KYMOY*KYMOY
     &                          +KYMOY*KZ+KYMOY*KZ*KZMOY
              KZR = KX*KXMOY+KY*KYMOY+KZ*KZMOY
              IR2 = ACOS(KZR)-IRMOY
              SIGI = SIGI+IR2*IR2
              OR2 = ATAN2(KXR,KYR)-ORMOY
              SIGO = SIGO+OR2*OR2
            END DO
            SIGI = SQRT(SIGI/NTP)
            SIGO = SQRT(SIGO/NTP)
            RHO = 0.0D0
            RHA = 0.d0
c           Correlation undefined if a spread is zero (e.g. NTP <= 2):
c           write RHO = 0 instead of 0/0.
            IF ((SIGI.GT.0.0D0).AND.(SIGO.GT.0.0D0)) THEN
              DO I = 1,NTP
                KX = SIN(TTINC(I))*SIN(TTCAPOM(I))
                KY = -SIN(TTINC(I))*COS(TTCAPOM(I))
                KZ = COS(TTINC(I))
                KXR = KX+KX*KZMOY-KX*KXMOY*KXMOY-KXMOY*KYMOY*KY
     &                            -KXMOY*KZ-KXMOY*KZ*KZMOY
                KYR = KXMOY*KYMOY*KX-KY-KY*KZMOY+KY*KYMOY*KYMOY
     &                            +KYMOY*KZ+KYMOY*KZ*KZMOY
                KZR = KX*KXMOY+KY*KYMOY+KZ*KZMOY
                RHO = RHO+((ACOS(KZR)-IRMOY)/SIGI)
     &                         *((ATAN2(KXR,KYR)-ORMOY)/SIGO)
              END DO
              RHO = RHO/NTP
            END IF

            TA(NB(0),0)=SNGL(RHO)
            TE(NB(0),0)=SNGL(EMOY)
            TINC(NB(0),0)=SNGL(IMOY*DR)
            TCAPOM(NB(0),0)=SNGL(OMOY*DR)
            TOMEGA(NB(0),0)=SNGL(IRMOY*DR)
            TCAPM(NB(0),0)=REAL(NTP)
          END IF
          NBC(0)=NBC(0)+1
          IF (NBC(0).EQ.NCG) NBC(0)=0
        END DO MAIN_LOOP
        close(10)
        CLOSE(IU)
        NBMAX=MAXVAL(NB)
        print*,'nbmax=',nbmax,nb
        ALLOCATE(DATA4(NBMAX,7,NBOD+NPFOL))
        DATA4=0.
        DO I=-2,-NBOD,-1
          DATA4(1:NB(I),1,-I-1)=TT(1:NB(I),I)
          DATA4(1:NB(I),2,-I-1)=TA(1:NB(I),I)
          DATA4(1:NB(I),3,-I-1)=TE(1:NB(I),I)
          DATA4(1:NB(I),4,-I-1)=TINC(1:NB(I),I)
          DATA4(1:NB(I),5,-I-1)=TCAPOM(1:NB(I),I)
          DATA4(1:NB(I),6,-I-1)=TOMEGA(1:NB(I),I)
          DATA4(1:NB(I),7,-I-1)=TCAPM(1:NB(I),I)
        END DO
        DATA4(1:NB(0),1,NBOD)=TT(1:NB(0),0)
        DATA4(1:NB(0),2,NBOD)=TA(1:NB(0),0)
        DATA4(1:NB(0),3,NBOD)=TE(1:NB(0),0)
        DATA4(1:NB(0),4,NBOD)=TINC(1:NB(0),0)
        DATA4(1:NB(0),5,NBOD)=TCAPOM(1:NB(0),0)
        DATA4(1:NB(0),6,NBOD)=TOMEGA(1:NB(0),0)
        DATA4(1:NB(0),7,NBOD)=TCAPM(1:NB(0),0)
        DO I=1,NPFOL
          print*,I,ta(1:nb(i),i)
          DATA4(1:NB(I),1,NBOD+I)=TT(1:NB(I),I)
          DATA4(1:NB(I),2,NBOD+I)=TA(1:NB(I),I)
          DATA4(1:NB(I),3,NBOD+I)=TE(1:NB(I),I)
          DATA4(1:NB(I),4,NBOD+I)=TINC(1:NB(I),I)
          DATA4(1:NB(I),5,NBOD+I)=TCAPOM(1:NB(I),I)
          DATA4(1:NB(I),6,NBOD+I)=TOMEGA(1:NB(I),I)
          DATA4(1:NB(I),7,NBOD+I)=NB(I)
        END DO

        OPEN(18,FILE=FOLLOWBODIES_OUTPUT,STATUS='UNKNOWN')
        WRITE(18,*)NBMAX,7,NBOD+NPFOL
        WRITE(18,*)DATA4
        CLOSE(18)

        DEALLOCATE(TT)
        DEALLOCATE(TA)
        DEALLOCATE(TE)
        DEALLOCATE(TINC)
        DEALLOCATE(TCAPOM)
        DEALLOCATE(TOMEGA)
        DEALLOCATE(TCAPM)
        DEALLOCATE(DATA4)

        CONTAINS



C--------------------------------------------------------------------
C               Keplerian orbit stuff
C--------------------------------------------------------------------
C
        SUBROUTINE KEPLER_STUFF(A,E,INC,CAPOM,OMEGA,CAPM,CX,CY,CZ)

        include 'swift.inc'

        REAL*8 A,E,INC,CAPOM,OMEGA,CAPM
        REAL*8 R,RX,RY,CX,CY,CZ
        REAL*8 EX,EY,EZ,EPX,EPY,EPZ,U,F,F1,F2,F3,DELA
        LOGICAL OK
        INTEGER*4 I

        EX = COS(OMEGA)*COS(CAPOM)-SIN(OMEGA)*COS(INC)*SIN(CAPOM)
        EY = COS(OMEGA)*SIN(CAPOM)+SIN(OMEGA)*COS(INC)*COS(CAPOM)
        EZ = SIN(OMEGA)*SIN(INC)
        EPX = -SIN(OMEGA)*COS(CAPOM)-COS(OMEGA)*COS(INC)*SIN(CAPOM)
        EPY = -SIN(OMEGA)*SIN(CAPOM)+COS(OMEGA)*COS(INC)*COS(CAPOM)
        EPZ = COS(OMEGA)*SIN(INC)
        U = CAPM
        OK = .FALSE.
        I=0
        DO WHILE (.NOT.OK)
          F = U-E*SIN(U)-CAPM
          F1 = 1.-E*COS(U)
          F2 = U-CAPM-F
          F3 = 1.-F1
          DELA = -F/F1
          DELA = -F/(F1+0.5*DELA*F2)
          DELA = -F/(F1+0.5*DELA*F2+DELA*DELA*F3/6.)
          U = U+DELA
          I = I+1
          OK = ((ABS(DELA).LT.1e-12).OR.(I.GE.500))
        END DO
        R = A*(1.-E*COS(U))
        RX = A*(COS(U)-E)
        RY = A*SQRT(1.-E*E)*SIN(U)
        CX = EX*RX+EPX*RY
        CY = EY*RX+EPY*RY
        CZ = EZ*RX+EPZ*RY

        END subroutine

        end program followbodies
