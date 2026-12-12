C
C-------------------------------------------------------------------------
C                   Main program
C-------------------------------------------------------------------------
C
        PROGRAM GEN_MULTIRUN_REPRISE

        include 'swift.inc'

        INTEGER*4 NFILE,I

        CHARACTER*256 GOFILE,MVSFILE,PARAMFILE,PLFILE,TPFILE
        CHARACTER*1024 SIMUDIR        ! absolute simulation folder

c Run from inside the simulation folder. The mvs files go to input/ and
c hold paths relative to the simulation folder; the go scripts cd there
c first. Run folders are snapshots_swift_pirates/run_NNN (I3.3).

5000    FORMAT('input/mvs_reprise_',I2.2,'.in')
6000    FORMAT('go_rmvs3_reprise_',I2.2,'.sh')
7001    FORMAT('snapshots_swift_pirates/run_',I3.3,'/dump_param.dat')
7002    FORMAT('snapshots_swift_pirates/run_',I3.3,'/dump_pl.dat')
7003    FORMAT('snapshots_swift_pirates/run_',I3.3,'/dump_tp.dat')


c ........entree des parametres

        READ (*,'(a)')SIMUDIR
        READ(*,*) NFILE

        DO I=1,NFILE

           WRITE(MVSFILE,5000)I
           WRITE(PARAMFILE,7001)I
           WRITE(PLFILE,7002)I
           WRITE(TPFILE,7003)I
           OPEN(31,FILE=MVSFILE,STATUS='UNKNOWN')
           WRITE(31,'(a)')TRIM(PARAMFILE)
           WRITE(31,'(a)')TRIM(PLFILE)
           WRITE(31,'(a)')TRIM(TPFILE)
           WRITE(31,'(a)')'1d-8'
           CLOSE(31)

           WRITE(GOFILE,6000)I
           OPEN(31,FILE=GOFILE,STATUS='UNKNOWN')
           WRITE(31,'(a)')'#!/bin/bash'
           WRITE(31,'(a)')'#SBATCH --account=__SBATCH_ACCOUNT__'
           WRITE(31,'(a)')'#SBATCH --job-name=go_rmvs'
           WRITE(31,'(a)')'#SBATCH --mail-type=ALL'
           WRITE(31,'(a)')'#SBATCH --mail-user=__SBATCH_EMAIL__'
     &
           WRITE(31,'(a)')'#SBATCH --partition=__SBATCH_PARTITION__'
           WRITE(31,'(a)')'#SBATCH --ntasks=1'
           WRITE(31,'(a)')'#SBATCH --nodes=1'
           WRITE(31,'(a)')'#SBATCH --mem=__SBATCH_MEM__'
           WRITE(31,'(a)')'#SBATCH --time=__SBATCH_TIME__'
           WRITE(31,'(a)')' '
           WRITE(31,'(a)')'cd "'//TRIM(SIMUDIR)//'" || exit 1'
           WRITE(31,'(a)')'__SWIFT_DIR__/main'
     &     //'/swift_rmvs3 < '//TRIM(MVSFILE)
           CLOSE(31)
           CALL SYSTEM('chmod ogu+x '//TRIM(GOFILE))

            END DO

        end program gen_multirun_reprise
