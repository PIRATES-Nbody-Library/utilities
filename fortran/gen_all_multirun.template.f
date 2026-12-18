C
C-------------------------------------------------------------------------
C                   Main program
C-------------------------------------------------------------------------
C
        PROGRAM GEN_ALL_MULTIRUN

        include 'swift.inc' ! defines implicit none

        REAL*8, PARAMETER :: SMASSYR = TWOPI*TWOPI,
     &          DR = 1.7453292519943294d-2,      ! 180/pi
     &          EPOCH = 2449101.0d0,
     &          YEAR = 365.2422d0,
     &          AU = 1.495978707d8               ! km

        REAL*8 MASS(NPLMAX),PERIOD,JDPERI,Q,RPLSQ(NPLMAX),
     &         XH(NPLMAX),YH(NPLMAX),ZH(NPLMAX),
     &         VXH(NPLMAX),VYH(NPLMAX),VZH(NPLMAX),
     &         XB(NPLMAX),YB(NPLMAX),ZB(NPLMAX),
     &         VXB(NPLMAX),VYB(NPLMAX),VZB(NPLMAX),EBOD(NPLMAX),
     &         XCM,YCM,ZCM,DT,DTTRY,DTMIN,DT0,ABOD(NPLMAX),
     &         VXCM,VYCM,VZCM,FDT,X,CPUTIME,CPUREF,
     &         MASSO(NPLMAX),RPLSQO(NPLMAX),J2RP2,J4RP4,
     &         XHO(NPLMAX),YHO(NPLMAX),ZHO(NPLMAX),
     &         VXHO(NPLMAX),VYHO(NPLMAX),VZHO(NPLMAX),
     &         XBO(NPLMAX),YBO(NPLMAX),ZBO(NPLMAX),
     &         VXBO(NPLMAX),VYBO(NPLMAX),VZBO(NPLMAX),
     &         MSYS,FACHILL,R2HILL(NPLMAX),DTBOD(NPLMAX)

        INTEGER*4	NDATA          ! Taille du tableau de donnees.
        REAL*8 XHT(NTPMAX),YHT(NTPMAX),ZHT(NTPMAX),
     &         VXHT(NTPMAX),VYHT(NTPMAX),VZHT(NTPMAX),
     &         BETAHT(NTPMAX),BETAMIN,BETAMAX,GME,
     &         GM,E,INC,CAPOM,OMEGA,CAPM,AMIN,AMAX,DA,
     &         RSTAT(NTPMAX,NSTATR),MSUN,RMIN,RMAX,RMIN25,RMAX25,
     &         CIMAX,IMAX,DE,EMAX,EMIN,WIMPMFP(NTPMAX),rand,
     &         peri_comet
        REAL*4 SEED

        INTEGER*4 ISTAT(NTPMAX,NSTAT),IPOINT,IPAR,NBIN
        INTEGER*4 IFILE
        INTEGER*4 NTP,NTPFIRST,I,J,K,ISEED,LLM,IND,NTPT,CNTFILE,NTPFILE
        INTEGER*4, PARAMETER :: NFILEMAX = 999 ! I3.3 file-name limit
        INTEGER*4 NTPTOT                       ! particles, all grids
        REAL*8, ALLOCATABLE :: A(:)
        INTEGER*4, ALLOCATABLE :: IT(:),MT(:)
        LOGICAL OK,WIMPS,OKC
        CHARACTER*256 INTPFILE,TPFILE,INPARFILE,PARFILE,OUTFILE
        CHARACTER*256 DIRO,DIRS,GNAME,FOPENSTAT,MVSFILE,RUNNAME
        CHARACTER*256 MEXTRFILE,FNAME
        CHARACTER*1024 SIMUDIR        ! absolute simulation folder
        CHARACTER*1 PR
        real*8 t0,tstop
        real*8 dtout,dtdump
        real*8 rmaxu,qmin
        REAL*8 STARMSUN          ! star mass as read, in Msun
        REAL*8 MASSFAC           ! mass unit factor: SMASSYR or 1
        CHARACTER*32 NUMSTR      ! number text for TOML output

C
C...  Inverse mass of planets in 1/solar masses and physical radii in km
C
        INTEGER, PARAMETER :: NPLR = 9           ! Number of planets
        REAL*8, DIMENSION(NPLR), PARAMETER ::
     &                      RMASS = (/ 6023600.0d0,     ! Mercury
     &                                 408524.0d0,      ! Venus
     &                                 328900.0d0,      ! Earth
     &                                 3098710.0d0,     ! Mars
     &                                 1047.355d0,      ! Jupiter
     &                                 3498.5d0,        ! Saturn
     &                                 22869.0d0,       ! Uranus
     &                                 19424.0d0,       ! Neptune
     &                                 135300000.0d0 /),! Pluto
     &                      RPHY =  (/ 2339.0d0,        ! Mercury
     &                                 6052.0d0,        ! Venus
     &                                 6378.0d0,        ! Earth
     &                                 3397.0d0,        ! Mars
     &                                 71390.0d0,       ! Jupiter
     &                                 60000.0d0,       ! Saturn
     &                                 25400.0d0,       ! Uranus
     &                                 25225.0d0,       ! Neptune
     &                                 600.0d0 /)       ! Pluto

        LOGICAL*2 LCLOSE
        INTEGER IFLGCHK
        CHARACTER*1 :: REP
        CHARACTER*32 NAME
        CHARACTER*256 INPLFILE
        CHARACTER*65 FPLANETS
        INTEGER*4 NBOD,IALPHA,IP1,IP2,IUFLG,ICFLG,IRFLG
        INTEGER*4 NNN1,NNN2

c Setting up used writing formats
c I3.3 limits the number of sub-runs to NFILEMAX = 999. Change NFILEMAX
c together with the field width of the formats below.
c All files are written relative to the simulation folder (the working
c directory): input files in input/, logs in log/.

2000    FORMAT((a),'_',I3.3,'.in')
4000    FORMAT('run_',I3.3)
5000    FORMAT('input/mvs_',I3.3,'.in')
2001    FORMAT('input/',(a),'_',I3.3,'.in')
2201    FORMAT(I0)
2202    FORMAT('tfin="',F0.2,'"')
2203    FORMAT(F0.2)
2204    FORMAT(ES25.17E3)

c     Input parameters to create simulation files (reads the gen_all_multirun.sh script

        OK=.FALSE.
        DO WHILE(.NOT.OK)
          WRITE(*,*) ' Units menu (G=1) : '
          WRITE(*,*) '       0 ==> Solar masses and AU '
          WRITE(*,*) '       1 ==> AU and years '
          READ(*,*) IUFLG
          WRITE(*,*) ' Your choice : ',IUFLG
          OK = ((IUFLG.EQ.0).OR.(IUFLG.EQ.1))
        END DO

        OK=.FALSE.
        DO WHILE(.NOT.OK)
          WRITE(*,*) ' Coordinate Menu: '
          WRITE(*,*) '       0 ==> Ecliptic '
          WRITE(*,*) '       1 ==> Invariable plane '
          READ(*,*) ICFLG
          WRITE(*,*) ' Your choice : ',ICFLG
          OK = ((ICFLG.EQ.0).OR.(ICFLG.EQ.1))
        END DO

        OK=.FALSE.
        DO WHILE(.NOT.OK)
          WRITE(*,*) ' Planetary radius menu: '
          WRITE(*,*) '       0 ==> Do not include a radius '
          WRITE(*,*)
     &'       1 ==> Include the physical radius of planet '
          WRITE(*,*)
     &'       2 ==> Include a multiple of the Hill radius '
          READ(*,*) IRFLG
          write(*,*) ' Your choice : ',IRFLG
          OK=((IRFLG.EQ.0).OR.(IRFLG.EQ.1).OR.(IRFLG.NE.2))
        END DO

        IF(IRFLG.EQ.2) THEN
          WRITE(*,*) ' What is that multiple ? '
          READ(*,*) FACHILL
          print*,fachill
        END IF

        WRITE(*,*)' Give mass of the star in solar masses '
        READ(*,*)MASS(1)
        print*,mass(1)
        STARMSUN = MASS(1)       ! in Msun, before SMASSYR scaling
        WRITE(*,*)'Give number of massive planets '
        READ(*,*)NBOD
        print*,nbod
        NBOD=NBOD+1

        IF(IUFLG.EQ.1) MASS(1) = MASS(1)*SMASSYR

        WRITE(*,*) ' Mass of the Sun is : ',MASS(1)

        XH(1) = 0.0
        YH(1) = 0.0
        ZH(1) = 0.0
        VXH(1) = 0.0
        VYH(1) = 0.0
        VZH(1) = 0.0

        DO I=2,NBOD
          WRITE(*,*)' Information relative to planet #',I-1,':'
          WRITE(*,*)' Give mass in Jupiter masses '
          READ(*,*)MASS(I)
          print*,mass(i)
          MASS(I)=MASS(I)/RMASS(5) ! donne la masse de la planète en Msol
          WRITE(*,*) 'Give its orbital parameters (a,e,i,Omega,omega,M)'
          READ(*,*)ABOD(I),EBOD(I),INC,CAPOM,OMEGA,CAPM
          print*,ABOD(I),EBOD(I),INC,CAPOM,OMEGA,CAPM
          IF(IUFLG.EQ.1) MASS(I) = MASS(I)*SMASSYR
          CAPM = DR*CAPM    ! convert angles in degrees
          OMEGA = DR*OMEGA
          CAPOM = DR*CAPOM
          INC = DR*INC
          GM = MASS(1)+MASS(I)
          IALPHA = -1
          CALL ORBEL_EL2XV(GM,IALPHA,ABOD(I),EBOD(I),INC,CAPOM,
     &          OMEGA,CAPM,XH(I),YH(I),ZH(I),VXH(I),VYH(I),VZH(I))
        END DO

C...  Calc the radii
        RPLSQ(1) = 0.0D0
        CALL UTIL_HILLS(NBOD,MASS,XH,YH,ZH,VXH,VYH,VZH,R2HILL)
        IF(IRFLG.EQ.0) THEN !IRFLG selection type radius
          LCLOSE = .FALSE.
          RPLSQ(1:NBOD) = 0.d0 ! because no radius
        ELSE IF(IRFLG.EQ.1) THEN
          LCLOSE = .TRUE.
          DO I=2,NBOD
            RPLSQ(I) = (RPHY(I-1)/AU)**2
          END DO
        ELSE
          LCLOSE = .TRUE.
          RPLSQ(2:NBOD) = (FACHILL*SQRT(R2HILL(2:NBOD)))**2
        ENDIF

        CALL COORD_H2B(NBOD,MASS,XH,YH,ZH,VXH,VYH,VZH,
     &     XB,YB,ZB,VXB,VYB,VZB,MSYS)

        IF(ICFLG.EQ.1) CALL INVAR(NBOD,MASS,XB,YB,ZB,VXB,VYB,VZB)

        CALL COORD_B2H(NBOD,MASS,XB,YB,ZB,VXB,VYB,VZB,
     &      XH,YH,ZH,VXH,VYH,VZH)

        WRITE(*,*) ' '
        WRITE(*,*) 'Enter name of planet data file : '
        READ(*,'(a)')INPLFILE
        print*,trim(inplfile)
        IFLGCHK = 0
        J2RP2 = 0.0D0
        J4RP4 = 0.0D0
        FNAME = 'input/'//TRIM(INPLFILE)
        CALL IO_DUMP_PL(TRIM(FNAME),NBOD,MASS,XH,YH,ZH,
     &       VXH,VYH,VZH,LCLOSE,IFLGCHK,RPLSQ,J2RP2,J4RP4)

        WIMPMFP=0.0d0

        WRITE(*,*) ' '
        WRITE(*,*) 'Enter periastron value : '
        READ(*,*)peri_comet
        print*,peri_comet


        OKC = .TRUE.
        WRITE(*,*) ' Input ISEED: large and odd '
        READ(*,*) ISEED
        print*,iseed
        SEED=FLOAT(ISEED)
        CALL RANDOM_SEED()
c        print*,seed
c     Absolute path of the simulation folder; only used as cd target
c     in the extraction script.
        READ (*,'(a)')SIMUDIR
        IF (LEN_TRIM(SIMUDIR).GE.LEN(SIMUDIR)) THEN
          WRITE(*,*) ' ERROR: simulation folder path too long (max.',
     &               LEN(SIMUDIR)-1,' characters).'
          STOP 1
        END IF
        print*,trim(simudir)
        WRITE(*,*) 'Enter name of test particle data file : '
        READ(*,'(a)')INTPFILE
        print*,trim(intpfile)
        IPOINT = INDEX(INTPFILE,'.',BACK=.TRUE.)
        IF (IPOINT.EQ.0) IPOINT = LEN_TRIM(INTPFILE)+1
        WRITE(*,*) 'Enter name of parameter file : '
        READ(*,'(a)')INPARFILE
        print*,trim(inparfile)
        FNAME = 'input/'//TRIM(INPARFILE)
        call io_init_param_multirun(trim(fname),t0,tstop,dtmin,dtout,
     &         dtdump,iflgchk,rmin,rmax,rmaxu,qmin,lclose,diro,dirs,
     &         gname,outfile,fopenstat)
        DO I=2,NBOD
          DTBOD(I) = DTMIN*2.d0*PI*SQRT(ABOD(I)**3/(MASS(I)+MASS(1)))
          DTBOD(I) = DTBOD(I)*(1.d0-EBOD(I))**1.5d0/SQRT(1.d0+EBOD(I))
          print*,'dtmbod',dtbod(i)
        END DO

        IPAR = INDEX(INPARFILE,'.',BACK=.TRUE.)
        IF (IPAR.EQ.0) IPAR = LEN_TRIM(INPARFILE)+1
        CNTFILE = 0
        NTPTOT = 0
        CPUTIME = 0.d0
        NTPT = 0

        WRITE(*,*) ' Input size of grid for particles '
        DO WHILE(OKC)
          READ(*,*) NTP
c          print*,ntp
          OKC = (NTP.NE.0)
          IF (OKC) THEN
            print*,ntp
            NTPTOT = NTPTOT+NTP
            IF (ALLOCATED(A)) DEALLOCATE(A,IT,MT)
            ALLOCATE(A(NTP),IT(NTP),MT(NTP))
            WRITE(*,*) ' Input number of tp of first file '
            READ(*,*) NTPFIRST
            print*,ntpfirst
            WRITE(*,*) ' Input limits for eccentricities'
            READ(*,*)RMIN25,RMAX25
            print*,rmin25,rmax25
            WRITE(*,*) ' Input max inc of particles (in deg) '
            READ(*,*) IMAX
            print*,imax
            WRITE(*,*) ' Input min and max values of A'
            READ(*,*) AMIN,AMAX
            print*,amin,amax
            DT0 = DTMIN*2.d0*PI*SQRT(AMIN**3/MASS(1))

            E=EMIN
            CIMAX = COS(IMAX/DEGRAD)
            GM = MASS(1)
            WRITE(*,*) ' Test particles: '
c            WRITE(*,*) '   A      E      I    CAPOM  OMEGA    M '

            WRITE(*,*)'File, Last #TP, #TP_tot, a, t_step, cputime'
            DO I=1,NTP
              call random_number(rand)
c classical distrib
              A(I) = AMIN + (AMAX - AMIN)*rand
c  even a-spacing for surface density power law -1 as in kirsh 2009
c              A(I) = AMIN + (AMAX-AMIN)*(I-1)/NTP
            END DO
c to generate a constant surface density
c            A(1) = AMIN
c            DA=6.4D-3
c            DO I=2,NTP
c                  A(I)=A(I-1)+DA
c                  DA=(A(I-1)*DA)/A(I)
c                  print*,A(I)*DA
c            END DO

            CALL ORDREB(A,IT,MT,NTP)
            IFILE = 1
            OPEN(12,FILE='log/correspondance.dat',status='UNKNOWN')
            DO I=1,NTP
              IALPHA = -1
              call random_number(rand)
c classical distrib
              INC = ACOS( 1.0D0 - (1.0D0-CIMAX)*rand)
c Rayleigh distrib test hahn 2009
c              INC = ASIN(5.0D-5*sqrt(-2.0D0*log(rand)))
cDispersion regime i=e/2
c              INC = 2.0D-2
              call random_number(rand)
              CAPM = 0.*TWOPI*rand
              call random_number(rand)
              OMEGA = TWOPI*rand
              call random_number(rand)
              CAPOM = TWOPI*rand
              call random_number(rand)
              J = NTPT+1
              IF (J.GT.NTPMAX) THEN
                WRITE(*,*) ' ERROR: more than NTPMAX =',NTPMAX,
     &                     ' particles in one sub-run.'
                WRITE(*,*) ' Reduce NTPFIRST or increase NTPMAX',
     &                     ' in swift.inc and rebuild.'
                STOP 1
              END IF
              call random_number(rand)
c classical distrib
              E = RMIN25 + (RMAX25-RMIN25)*RAND
c Rayleigh distrib kirsh 2009
c              E = 1.0D-4*sqrt(-2.0D0*log(rand))
c Constant distrib (power law index 0 to test Ormel et al. 2012
c               E = 4.0D-2

C              Write(*,1000) J,A,E,INC,CAPOM,OMEGA,CAPM
c              WRITE(12,*) A(IT(I)),E,INC,CAPOM,OMEGA,CAPM
              GME=GM
              CALL ORBEL_EL2XV(GME,IALPHA,A(IT(I)),E,INC,CAPOM,
     &          OMEGA,CAPM,XHT(J),YHT(J),ZHT(J),VXHT(J),
     &          VYHT(J),VZHT(J))
c              WRITE(*,1000) I,A,E,INC,XHT(J),YHT(J),ZHT(J)
              DO K=1,NSTAT
                ISTAT(J,K) = 0
              END DO
              DO K=1,NSTATR
                RSTAT(J,K) = 0.0D0
              END DO
              NTPT = NTPT+1
c     Estimate timestep at a given distance
              DTTRY = DT0*(A(IT(I))/AMIN)**1.5d0
              DO K=2,NBOD
                DTTRY = DTTRY*(1.d0
     &         -0.9d0*EXP(-0.5d0*(A(IT(I))-ABOD(K))**2/R2HILL(K)))
              END DO
              DO K=2,NBOD
                DTTRY = MIN(DTTRY,DTBOD(K))
              END DO
              DTTRY = DTOUT/NINT(DTOUT/DTTRY)
c
              IF ((NTPT.EQ.1).OR.(DTTRY.LT.DT)) THEN
                DT = DTTRY
              END IF
              CPUTIME = CPUTIME + 1.d0/DT
c
              IF (CNTFILE.EQ.0) THEN
                CPUREF = CPUTIME
                OK = (NTPT.EQ.NTPFIRST)
              ELSE
                OK = ((CPUTIME.GT.CPUREF).OR.(I.EQ.NTP))
              END IF
              IF (OK) THEN
                CNTFILE = CNTFILE+1
                IF (CNTFILE.GT.NFILEMAX) THEN
                  WRITE(*,*) ' ERROR: more than ',NFILEMAX,
     &                       ' sub-runs required.'
                  WRITE(*,*) ' Increase NTPFIRST or reduce the',
     &                       ' number of particles.'
                  STOP 1
                END IF
                IFILE = IFILE+1
                WRITE(TPFILE,2000)INTPFILE(1:IPOINT-1),CNTFILE
                FNAME = 'input/'//TRIM(TPFILE)
                CALL IO_DUMP_TP(TRIM(FNAME),NTPT,XHT,YHT,ZHT,
     &              VXHT,VYHT,VZHT,ISTAT,RSTAT)
c     Per-run parameter file: dirs = snapshots_swift_pirates (from the
c     master file), gname = run_NNN, so SWIFT writes to
c     snapshots_swift_pirates/run_NNN/ (relative path).
                WRITE(PARFILE,2000)INPARFILE(1:IPAR-1),CNTFILE
                WRITE(RUNNAME,4000)CNTFILE
                FNAME = 'input/'//TRIM(PARFILE)
                CALL IO_DUMP_PARAM_MULTIRUN(TRIM(FNAME),T0,TSTOP,DT,
     &           DTOUT,DTDUMP,IFLGCHK,RMIN,RMAX,RMAXU,QMIN,
     &           LCLOSE,TRIM(DIRS),TRIM(RUNNAME),TRIM(OUTFILE))
c     SWIFT reads exactly three file names
                WRITE(MVSFILE,5000)CNTFILE
                OPEN(31,FILE=MVSFILE,STATUS='UNKNOWN')
                WRITE(31,'(a)')'input/'//TRIM(PARFILE)
                WRITE(31,'(a)')'input/'//TRIM(INPLFILE)
                WRITE(31,'(a)')'input/'//TRIM(TPFILE)
                CLOSE(31)

                print*,tpfile,i,ntpt,
     &               sngl(a(it(i))),sngl(dt),sngl(cputime)
               WRITE(12,*)'File ',TRIM(tpfile),' nb parts ',ntpt,
     &               'derniere part :',i,'a=',sngl(a(it(i))),
     &               'step :',sngl(dt),'cpu : ',sngl(cputime)
                NTPT = 0
                CPUTIME = 0.d0
              END IF
            END DO
          endif
        enddo
        CLOSE(12)
        IF (ALLOCATED(A)) DEALLOCATE(A,IT,MT)

c     No sub-run completed: NTPFIRST < 1 or larger than the total
c     number of particles (the first file never filled up).
        IF (CNTFILE.EQ.0) THEN
          WRITE(*,*) ' ERROR: no sub-run written. NTPFIRST =',NTPFIRST,
     &               ' must be between 1 and the total number of',
     &               ' particles =',NTPTOT
          STOP 1
        END IF

c-----------------------------------------------------------------------
c     Extraction script. Written only after all sub-runs, so no partial
c     script is left if gen_all_multirun stops with an error. All data
c     paths are relative to simdir; the script cd's there first.
c     Program output goes to log/<program>.log.
c     No single quotes in the generated shell code.
c-----------------------------------------------------------------------
        MEXTRFILE='mextract_all_multirun.sh'
        OPEN(51,FILE=MEXTRFILE,STATUS='UNKNOWN')
        WRITE(51,'(a)')'#!/bin/sh'
        WRITE(51,'(a)')'# mextract_all_multirun.sh -- generated by'//
     &    ' gen_all_multirun'
        WRITE(51,'(a)')'# Extracts the results of all sub-runs.'
        WRITE(51,'(a)')'# Run it after all sub-runs have finished.'
        WRITE(51,'(a)')'# Options: ./mextract_all_multirun.sh --help'
        WRITE(PARFILE,2202)SNGL(TSTOP)
        WRITE(51,'(a)')TRIM(PARFILE)
        WRITE(PARFILE,2203)SNGL(T0)
        WRITE(51,'(a)')'tdeb="'//TRIM(PARFILE)//'"'
        WRITE(PARFILE,2203)SNGL(0.1d0*TSTOP)
        WRITE(51,'(a)')'dtsnap="'//TRIM(PARFILE)//'"'
        WRITE(51,'(a)')'bindir="'//'__BIN_DIR__"'
        WRITE(51,'(a)')'simdir="'//TRIM(SIMUDIR)//'"'

c     Help and options
        WRITE(51,'(a)')'usage() {'
        WRITE(51,'(a)')'    echo "Usage: $0 [--overwrite] [--help]"'
        WRITE(51,'(a)')'    echo "  --overwrite  Delete'//
     &    ' extraction/*, log/toto.dat"'
        WRITE(51,'(a)')'    echo "               and the'//
     &    ' extraction logs first."'
        WRITE(51,'(a)')'    echo "               Running jobs'//
     &    ' are not detected."'
        WRITE(51,'(a)')'    echo "  --help, -h   Show this help'//
     &    ' and exit."'
        WRITE(51,'(a)')'}'
        WRITE(51,'(a)')'DO_OVERWRITE=0'
        WRITE(51,'(a)')'for arg in "$@"; do'
        WRITE(51,'(a)')'    case "$arg" in'
        WRITE(51,'(a)')'        --overwrite) DO_OVERWRITE=1 ;;'
        WRITE(51,'(a)')'        --help|-h)   usage; exit 0 ;;'
        WRITE(51,'(a)')'        *)'
        WRITE(51,'(a)')'            echo "[ERROR] Unknown option:'//
     &    ' $arg" >&2'
        WRITE(51,'(a)')'            usage >&2'
        WRITE(51,'(a)')'            exit 1 ;;'
        WRITE(51,'(a)')'    esac'
        WRITE(51,'(a)')'done'
        WRITE(51,'(a)')'cd "${simdir}" || exit 1'
        WRITE(51,'(a)')'[ -f input/mvs_001.in ] || {'
        WRITE(51,'(a)')'    echo "[ERROR] Not a simulation folder:'//
     &    ' ${simdir}" >&2; exit 1; }'

c     Existing extraction output
        WRITE(51,'(a)')'outputs="extraction/* log/toto.dat'
        WRITE(51,'(a)')'log/mbodies_multirun.log log/followbodies.log'
        WRITE(51,'(a)')'log/mbodies_comet_multirun.log"'
        WRITE(51,'(a)')'existing=0'
        WRITE(51,'(a)')'for p in $outputs; do'
        WRITE(51,'(a)')'    [ -e "$p" ] && existing=1'
        WRITE(51,'(a)')'done'
        WRITE(51,'(a)')'if [ "$existing" -eq 1 ]; then'
        WRITE(51,'(a)')'    if [ "$DO_OVERWRITE" -eq 1 ]; then'
        WRITE(51,'(a)')'        # shellcheck disable=SC2086'
        WRITE(51,'(a)')'        rm -f -- $outputs'
        WRITE(51,'(a)')'        echo "[WARN]  Removed existing'//
     &    ' extraction output in ${simdir}"'
        WRITE(51,'(a)')'    else'
        WRITE(51,'(a)')'        echo "[ERROR] Extraction output'//
     &    ' already exists in ${simdir}" >&2'
        WRITE(51,'(a)')'        echo "        Remove or move it,'//
     &    ' or rerun with --overwrite." >&2'
        WRITE(51,'(a)')'        exit 1'
        WRITE(51,'(a)')'    fi'
        WRITE(51,'(a)')'fi'
        WRITE(51,'(a)')'mkdir -p extraction log || exit 1'
        WRITE(51,'(a)')'fail() {'
        WRITE(51,'(a)')'    echo "[ERROR] $1 failed, see'//
     &    ' ${simdir}/log/$1.log" >&2'
        WRITE(51,'(a)')'    exit 1'
        WRITE(51,'(a)')'}'

c     mbodies_multirun
        WRITE(51,'(a)')'echo "[INFO]  Running mbodies_multirun"'
        WRITE(51,'(a)')'"${bindir}/mbodies_multirun"'//
     &    ' > log/mbodies_multirun.log 2>&1'//
     &    ' <<! || fail mbodies_multirun'
        WRITE(51,2201)CNTFILE
        DO I=1,CNTFILE
          WRITE(PARFILE,2001)INPARFILE(1:IPAR-1),I
          WRITE(51,'(a)')TRIM(PARFILE)
        END DO
        WRITE(51,'(a)')'${tdeb}'
        WRITE(51,'(a)')'${tfin}'
        WRITE(51,'(a)')'${dtsnap}'
        WRITE(51,'(a)')'input/'//TRIM(INPLFILE)
        WRITE(51,'(a)')'extraction/mextract.dat'
        DO I=1,CNTFILE
          WRITE(TPFILE,2001)INTPFILE(1:IPOINT-1),I
          WRITE(51,'(a)')TRIM(TPFILE)
        END DO
        WRITE(51,'(a)')'!'

c     mbodies_comet_multirun
        WRITE(51,'(a)')'echo "[INFO]  Running mbodies_comet_multirun"'
        WRITE(51,'(a)')'"${bindir}/mbodies_comet_multirun"'//
     &    ' > log/mbodies_comet_multirun.log 2>&1'//
     &    ' <<! || fail mbodies_comet_multirun'
        WRITE(51,'(a)')'extraction/cometfile.dat'
        WRITE(51,2203)peri_comet
        WRITE(51,2201)CNTFILE
        DO I=1,CNTFILE
          WRITE(PARFILE,2001)INPARFILE(1:IPAR-1),I
          WRITE(51,'(a)')TRIM(PARFILE)
        END DO
        WRITE(51,'(a)')'${tdeb}'
        WRITE(51,'(a)')'${tfin}'
        WRITE(51,'(a)')'${dtsnap}'
        WRITE(51,'(a)')'input/'//TRIM(INPLFILE)
        DO I=1,CNTFILE
          WRITE(TPFILE,2001)INTPFILE(1:IPOINT-1),I
          WRITE(51,'(a)')TRIM(TPFILE)
        END DO
        WRITE(51,'(a)')'!'

c     followbodies (first sub-run only, see known bugs)
        WRITE(51,'(a)')'echo "[INFO]  Running followbodies"'
        WRITE(51,'(a)')'"${bindir}/followbodies"'//
     &    ' > log/followbodies.log 2>&1 <<! || fail followbodies'
        WRITE(51,'(a)')'extraction/followbodies.dat'
        WRITE(51,'(a)')'log/toto.dat'
        I=1
        WRITE(PARFILE,2001)INPARFILE(1:IPAR-1),I
        WRITE(51,'(a)')TRIM(PARFILE)
        WRITE(51,'(a)')'${tfin}'
        WRITE(51,'(a)')'1'
        WRITE(51,'(a)')'input/'//TRIM(INPLFILE)
        WRITE(51,'(a)')'!'
        WRITE(51,'(a)')'echo "[INFO]  Extraction finished:'//
     &    ' ${simdir}/extraction"'
        CLOSE(51)
        CALL SYSTEM('chmod ogu+x '//TRIM(MEXTRFILE))

c-----------------------------------------------------------------------
c     Simulation metadata for python/swift2rebound.py. Written last,
c     after the extraction script. Reals use ES25.17E3: 18 significant
c     digits, exact round trip. TOML allows leading zeros in the
c     exponent (E+000). The strings need no escaping: dirs is fixed in
c     gen_all_multirun.sh, and SIMU_NAME allows only [A-Za-z0-9._-].
c-----------------------------------------------------------------------
        IF (IUFLG.EQ.1) THEN
          MASSFAC = SMASSYR
        ELSE
          MASSFAC = 1.0D0
        END IF
        OPEN(52,FILE='input/simulation_info.toml',STATUS='UNKNOWN')
        WRITE(52,'(a)')'# Generated by gen_all_multirun.'//
     &    ' Read by python/swift2rebound.py.'
        WRITE(52,'(a)')'format_version = 1'
        WRITE(NUMSTR,2201)IUFLG
        WRITE(52,'(a)')'iuflg = '//TRIM(NUMSTR)
        WRITE(NUMSTR,2201)ICFLG
        WRITE(52,'(a)')'icflg = '//TRIM(NUMSTR)
        WRITE(NUMSTR,2204)TWOPI
        WRITE(52,'(a)')'twopi = '//TRIM(ADJUSTL(NUMSTR))
        WRITE(NUMSTR,2204)MASSFAC
        WRITE(52,'(a)')'mass_factor = '//TRIM(ADJUSTL(NUMSTR))
        WRITE(NUMSTR,2204)STARMSUN
        WRITE(52,'(a)')'star_mass_msun = '//TRIM(ADJUSTL(NUMSTR))
        WRITE(52,'(a)')'dirs = "'//TRIM(DIRS)//'"'
        WRITE(52,'(a)')'outfile = "'//TRIM(OUTFILE)//'"'
        WRITE(NUMSTR,2201)CNTFILE
        WRITE(52,'(a)')'n_subruns = '//TRIM(NUMSTR)
        CLOSE(52)

c Telling the program contains subroutines

        CONTAINS

C
C--------------------------------------------------------------------
C               For invariable plane
C--------------------------------------------------------------------
C
        SUBROUTINE INVAR(NBOD,MASS,X,Y,Z,VX,VY,VZ)

        include 'swift.inc'

        INTEGER*4 I,NBOD

        REAL*8 MASS(NBOD),X(NBOD),Y(NBOD),Z(NBOD),
     &                    VX(NBOD),VY(NBOD),VZ(NBOD),
     &                    XT,YT,ZT,VXT,VYT,VZT,
     &                    C1,C2,C3,C,BOT,A(3,3)

        C1 = SUM(MASS(1:NBOD)*
     &           (Y(1:NBOD)*VZ(1:NBOD)-Z(1:NBOD)*VY(1:NBOD)))
        C2 = SUM(MASS(1:NBOD)*
     &           (Z(1:NBOD)*VX(1:NBOD)-X(1:NBOD)*VZ(1:NBOD)))
        C3 = SUM(MASS(1:NBOD)*
     &           (X(1:NBOD)*VY(1:NBOD)-Y(1:NBOD)*VX(1:NBOD)))

        WRITE(*,*) ' C1,C2,C3 ',C1,C2,C3

        C = SQRT( C1*C1 + C2*C2 + C3*C3 )
        C1 = C1/C
        C2 = C2/C
        C3 = C3/C
        BOT = 1.0D0/(1.0D0 + C3)

        A(1,1) = 1.0D0 - C1*C1*BOT
        A(1,2) = -1.0D0*C1*C2*BOT
        A(1,3) = -1.0D0*C1

        A(2,1) = -1.0D0*C1*C2*BOT
        A(2,2) = 1.0D0 - C2*C2*BOT
        A(2,3) = -1.0D0*C2

        A(3,1) = C1
        A(3,2) = C2
        A(3,3) = C3

        DO I=1,NBOD
          XT = A(1,1)*X(I) + A(1,2)*Y(I) + A(1,3)*Z(I)
          YT = A(2,1)*X(I) + A(2,2)*Y(I) + A(2,3)*Z(I)
          ZT = A(3,1)*X(I) + A(3,2)*Y(I) + A(3,3)*Z(I)
          X(I) = XT
          Y(I) = YT
          Z(I) = ZT
          VXT = A(1,1)*VX(I) + A(1,2)*VY(I) + A(1,3)*VZ(I)
          VYT = A(2,1)*VX(I) + A(2,2)*VY(I) + A(2,3)*VZ(I)
          VZT = A(3,1)*VX(I) + A(3,2)*VY(I) + A(3,3)*VZ(I)
          VX(I) = VXT
          VY(I) = VYT
          VZ(I) = VZT
        END DO

C..    Check

        C1 = SUM(MASS(1:NBOD)*
     &           (Y(1:NBOD)*VZ(1:NBOD)-Z(1:NBOD)*VY(1:NBOD)))
        C2 = SUM(MASS(1:NBOD)*
     &           (Z(1:NBOD)*VX(1:NBOD)-X(1:NBOD)*VZ(1:NBOD)))
        C3 = SUM(MASS(1:NBOD)*
     &           (X(1:NBOD)*VY(1:NBOD)-Y(1:NBOD)*VX(1:NBOD)))
        WRITE(*,*) ' C1,C2,C3 ',C1,C2,C3

        END SUBROUTINE

c**********************************************************************
c		      ORDREB.F
c**********************************************************************
c
c  Sorting routine.  Given an array a(n) of n numbers, it sorts
c  it by ascending order. a itself is not modified, but the output
c  is two integer arrays it(n) and mt(n)
c      it(m) = # in array a() of number classified at rank m
c      mt(i) = rank of number a(i)
c
c Author:  Michel Henon,
c Note : Modified by Herve Beust
c Date:    10/23/2000

      subroutine ordreb(a,it,mt,n)

      implicit none

      integer*4 it(n),mt(n)
      integer*4 ngi,k,j,m,i2,i1,ng,i,n,jmax,imax,lg
      real*8 a(n)
      logical ok

      if (n.le.0) return
      if (n.eq.1) then
        it(1) = 1
        mt(1) = 1
        return
      end if

c classement initial par paires.
      i=1
      it(n)=n
      do while(i.lt.n)
        if (a(i).gt.a(i+1)) then
          it(i)=i+1
          it(i+1)=i
        else
          it(i)=i
          it(i+1)=i+1
        end if
        i=i+2
      end do

      if(n.eq.2) then
        do m=1,n
          i=it(m)
          mt(i)=m
        end do
        return
      end if

c... interclassement.la table it contient ng groupes de longueur lg(sauf le
c... dernier qui peut etre plus court). ces groupes sont interclasses deux
c... a deux et les groupes resultants sont transferes dans la table mt.
c... imax et jmax sont les adresses finales des groupes en cours d'inter-
c... classement. i et j sont les adresses des deux nombres presentement
c... compares dans la table it. k est l'adresse dans la nouvelle table mt.

      ng=(n+1)/2
      lg=2
      do
        imax=lg
        jmax=min0(2*lg,n)
        i=1
        j=lg+1
        k=0
        ngi=0

        do while (ng-ngi.ge.2)
          i1=it(i)
          i2=it(j)
          ok=.false.
          do while (.not.ok)
            k=k+1
            if (a(i1).gt.a(i2)) then
              mt(k)=i2
              if (j.eq.jmax) then
                do while (i.le.imax)
                  k=k+1
                  mt(k)=it(i)
                  i=i+1
                end do
                ok=.true.
              else
                j=j+1
                i2=it(j)
              end if
            else
              mt(k)=i1
              if(i.eq.imax) then
                do while (j.le.jmax)
                  k=k+1
                  mt(k)=it(j)
                  j=j+1
                end do
                ok=.true.
              else
                i=i+1
                i1=it(i)
              end if
            end if
          end do
          ngi=ngi+2

c... on passe aux deux groupes suivants
          if (ng-ngi.ge.2) then
            i=jmax+1
            j=i+lg
            imax=jmax+lg
            jmax=min0(imax+lg,n)
          end if
        end do

c... ng est impair. le dernier groupe est transfere tel quel.
        if (ng.ne.ngi) then
          i=jmax
          do while (i.lt.n)
            i=i+1
            mt(i)=it(i)
          end do
        end if

        if (ng.eq.2) then
          do m=1,n
            it(m)=mt(m)
          end do
          do m=1,n
            i=it(m)
            mt(i)=m
          end do
          exit
        end if

c... on passe a l'interclassement suivant.transfert de mt a it.
        ng=(ng+1)/2
        lg=2*lg
        imax=lg
        jmax=min0(2*lg,n)
        i=1
        j=lg+1
        k=0
        ngi=0
        do while (ng-ngi.ge.2)
          i1=mt(i)
          i2=mt(j)
          ok=.false.
          do while (.not.ok)
            k=k+1
            if (a(i1).gt.a(i2)) then
              it(k)=i2
              if (j.eq.jmax) then
                do while (i.le.imax)
                  k=k+1
                  it(k)=mt(i)
                  i=i+1
                end do
                ok=.true.
              else
                j=j+1
                i2=mt(j)
              end if
            else
              it(k)=i1
              if (i.eq.imax) then
                do while (j.le.jmax)
                  k=k+1
                  it(k)=mt(j)
                  j=j+1
                end do
                ok=.true.
              else
                i=i+1
                i1=mt(i)
              end if
            end if
          end do
          ngi=ngi+2

          if (ng-ngi.ge.2) then
            i=jmax+1
            j=i+lg
            imax=jmax+lg
            jmax=min0(imax+lg,n)
          end if
        end do

        if (ng.ne.ngi) then
          i=jmax
          do while (i.lt.n)
            i=i+1
            it(i)=mt(i)
          end do
        end if

        if (ng.eq.2) then

c... formation de la table inverse mt(i).
          do m=1,n
            i=it(m)
            mt(i)=m
          end do
          exit
        end if

c... on passe a l'interclassement suivant.
        ng=(ng+1)/2
        lg=2*lg
      end do
      return
      end subroutine   ! ordreb.f
c-----------------------------------------------------------------------

        end program gen_all_multirun
