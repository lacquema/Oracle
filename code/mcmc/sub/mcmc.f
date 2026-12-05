C
C   Common MCMC routines 
C      
C
C -----------------------------------------------------------------------------
C       General MCMC routine (sequential)
C -----------------------------------------------------------------------------
C

        SUBROUTINE MCMC(NMOD,NEW,FILES)

        USE DATA

        IMPLICIT NONE
     
        CHARACTER*(*),DIMENSION(NFIL) :: FILES
c>>> [MOD M049] Statut du dump (WRITE_DUMP)
        LOGICAL ::      OKD          ! True if the dump was written
c<<< [MOD M049]

        TYPE(CHAIN), DIMENSION(NCH) :: CHN
        TYPE(CHAIN) ::  CH0,CHC      ! Starting & current chain  
        INTEGER*4 ::    ERROR,
     &                  C,IU,JU,I,K, ! Indexes
     &                  COUNTOK,     ! Counter
     &                  LL(NPAR),    ! Permutation of integers
     &                  NMOD         ! # of models
        INTEGER*8 ::    LONG,
     &                  NGEL        ! Time for Gelman-Rubin
        LOGICAL ::      NEW,         ! True if new computation
     &                  ACC,         ! Acceptance flag
     &                  VERBOSE,     ! Flag for print
     &                  INFER,       ! Inference flag
     &                  INFCRIT,     ! Instantaneous inference flag
     &                  OK           ! Convergence flag
        REAl*8 ::       PROBINFER,   ! Probability of retaining a model
     &                  DIRS(NPAR,NPAR), ! Directions
     &                  DP(NPAR)     ! Departure from model

        CALL INIT_MCMC(PROBINFER,CHN,CH0,DIRS,
     &              NMOD,COUNTOK,LONG,NGEL,INFER,NEW)
        ALLOCATE(CHC%P(NPAR))
        ALLOCATE(CHC%MOY(NPAR))
        ALLOCATE(CHC%BETA(NPAR))        
        ALLOCATE(CHC%COV(NPAR,NPAR))
        
        DO WHILE ((COUNTOK.LT.5).OR.(NMOD.LT.NMAX))  
          CALL PERMUTATION(NPAR,LL)          
          DO C = 1,NCH
            DO I = 1,NPAR
              CALL METRO_STEP(CHN(C)%P,DIRS(1:NPAR,LL(I)),
     &                        CHN(C)%CHI2,CHN(C)%BETA(LL(I)),ACC)       
            END DO
            DP = CHN(C)%P-CHN(C)%MOY
            CHN(C)%MOY = CHN(C)%MOY+DP/(LONG+1_8)
            DO IU=1,NPAR          
              DO JU=1,IU
                IF (LONG.EQ.1_8) THEN
                  CHN(C)%COV(IU,JU) = DP(IU)*DP(JU)
                ELSE
                  CHN(C)%COV(IU,JU) = (LONG-1_8)*CHN(C)%COV(IU,JU)/LONG 
     &                           + DP(IU)*DP(JU)/(LONG+1_8)
                END IF
                CHN(C)%COV(JU,IU) = CHN(C)%COV(IU,JU)
              END DO
            END DO            
          END DO
          LONG = LONG+1_8

c....  Gelman-Rubin statistics

          IF (LONG.EQ.NGEL) THEN
            CALL GELMAN_RUBIN(PROBINFER,CHN,NMOD,LONG,INFER,OK,FILES)

            IF (.NOT.OK) THEN
              NGEL = LONG+100_8
              COUNTOK = 0
            ELSE
              IF (COUNTOK.LT.10) THEN
                NGEL = NINT(LONG*1.01d0,KIND=8)
              ELSE
                NGEL = MIN(LONG+100_8,NINT(LONG*1.01d0,KIND=8))
              END IF
              COUNTOK = COUNTOK+1
              WRITE(SD,*)'countok = ',countok
            END IF
          END IF

c...  Compute new directions          

          IF ((NDIAG.GT.0).AND.(MOD(LONG,NDIAG).EQ.0)) THEN
             CALL CHANGE_DIRS(LONG,CHN,DIRS)
          END IF
          
c......... Resume current status => dump file

          IF (MOD(LONG,FREQDUMP).LE.1) THEN
            WRITE(SD,'(a)',ADVANCE='NO')'Dump file created...'
c>>> [MOD M049] ok ecrit seulement si le dump l'est (M041)
c    AVANT :     &         PROBINFER,CHN,DIRS,CH0%BETA,FILES)
c    AVANT :            WRITE(SD,*)'ok'
            CALL  WRITE_DUMP(NMOD,COUNTOK,LONG,NGEL,INFER,
     &         PROBINFER,CHN,DIRS,CH0%BETA,FILES,OKD)
            IF (OKD) WRITE(SD,*)'ok'
c<<< [MOD M049]
          END IF

        END DO

        DO C = 1,NCH
           DEALLOCATE(CHN(C)%P)
           DEALLOCATE(CHN(C)%MOY)
           DEALLOCATE(CHN(C)%BETA)
           DEALLOCATE(CHN(C)%COV)
        END DO
        DEALLOCATE(CH0%P)
        DEALLOCATE(CH0%MOY)
        DEALLOCATE(CH0%BETA)        
        DEALLOCATE(CH0%COV)
        DEALLOCATE(CHC%P)
        DEALLOCATE(CHC%MOY)
        DEALLOCATE(CHC%BETA)        
        DEALLOCATE(CHC%COV)                
        END


C     
C -----------------------------------------------------------------------------
C       General MCMC routine (parallel version OPEN-MP)
C -----------------------------------------------------------------------------
C
      
        SUBROUTINE MCMCP(NMOD,NEW,FILES)

        USE DATA

        IMPLICIT NONE

        CHARACTER*(*),DIMENSION(NFIL) :: FILES

        TYPE(CHAIN), DIMENSION(NCH) :: CHN
        TYPE(CHAIN) ::  CH0          ! Starting chain   
        INTEGER*4 ::    ERROR,
     &                  C,IU,JU,I,J,K, ! Indexes
     &                  COUNTOK,     ! Counter
     &                  LL(NPAR,200),! Permutation of integers
     &                  LLC(NPAR),
     &                  NMOD         ! # of models
        INTEGER*8 ::    LONG,
     &                  NGROUP,JGROUP,! Number of grouped steps (=NGEL..)
     &                  NGEL         ! Time for Gelman-Rubin
        LOGICAL ::      NEW,         ! True if new computation
     &                  ACC,         ! Acceptance flag
     &                  VERBOSE,     ! Flag for print
     &                  INFER,       ! Inference flag
     &                  INFCRIT,     ! Instantaneous inference flag
     &                  OK           ! Convergence flag
        REAl*8 ::       PROBINFER,   ! Probability of retaining a model
     &                  DIRS(NPAR,NPAR), ! Directions
     &                  DIRC(NPAR,NPAR), ! Directions
     &                  DMOY(NPAR),! Mean of chains
     &                  DP(NPAR) ! Departure from model
c>>> [MOD M070] B41 : position repliee
        REAL*8 ::       PF(NPAR)     ! Position, mirror removed
c<<< [MOD M070]
        REAL*8 :: CHCMOY(NPAR),CHCBETA(NPAR),CHCP(NPAR) ! Current partial chain
        REAL*8 :: CHCCOV(NPAR,NPAR),CHCCHI2
c>>> [MOD M015] B12 : chauffe faite ou non
        LOGICAL ::      BURNT        ! True once burn-in is over
c<<< [MOD M015]
c>>> [MOD M039] Arret demande par le fichier stop.flag
        LOGICAL ::      STOPREQ      ! True if a stop is requested
c<<< [MOD M039]
c>>> [MOD M049] Statut du dump (WRITE_DUMP)
        LOGICAL ::      OKD          ! True if the dump was written
c<<< [MOD M049]

        CALL INIT_MCMC(PROBINFER,CHN,CH0,DIRS,
     &              NMOD,COUNTOK,LONG,NGEL,INFER,NEW)
c>>> [MOD M047] A4 : taille des groupes fixe. Elle venait de NGEL, lu
c    dans le dump a la reprise : un dump d'avant M016 (NGEL = 0) donnait
c    une division par zero, NGEL > 200 un debordement de LL(NPAR,200).
c    Le code ecrit toujours NGEL = 100 : sans effet sur un run normal.
c    AVANT :        NGROUP = NGEL
        NGROUP = 100_8
        IF (NGEL.NE.NGROUP) NGEL = NGROUP
c<<< [MOD M047]
c>>> [MOD M015] B12 : une reprise (dump) a deja fait sa chauffe
        BURNT = .NOT.NEW
c<<< [MOD M015]
        DO WHILE ((COUNTOK.LT.5).OR.(NMOD.LT.NMAX))
           JGROUP = NGEL/NGROUP
           DO J = 1,JGROUP
              DO K = 1,NGROUP
                 CALL PERMUTATION(NPAR,LL(1:NPAR,K))
              END DO
!$omp parallel do
!$omp& default(shared)
!$omp& private(i,k,iu,ju,acc,dirc,dmoy,llc,dp)
!$omp& private(chcmoy,chcbeta,chcp,chccov,chcchi2)
c>>> [MOD M070] B41 : position repliee
!$omp& private(pf)
c<<< [MOD M070]
              DO C = 1,NCH
                 CHCMOY = 0.d0
                 CHCCOV = 0.d0
                 CHCP = CHN(C)%P
                 CHCCHI2 = CHN(C)%CHI2
c                 write(sd,*)'ps ',sngl(chn(c)%p)
                 DO K = 1,NGROUP
                    LLC(1:NPAR) = LL(1:NPAR,K)
                    DO I = 1,NPAR
                       DIRC(1:NPAR,I) = DIRS(1:NPAR,LLC(I))
                       CHCBETA(I) = CHN(C)%BETA(LLC(I))
                    END DO
                    DO I = 1,NPAR
                       CALL METRO_STEP(CHCP,DIRC(1:NPAR,I),
     &                      CHCCHI2,CHCBETA(I),ACC)       
                    END DO
c>>> [MOD M070] B41 : moyennes et covariances (Gelman-Rubin, directions)
c    sur la position repliee ; la chaine elle-meme n'est pas touchee
c    AVANT :                    DP = CHCP-CHCMOY
                    CALL MIRROR_FOLD(CHCP,CH0%P,PF)
                    DP = PF-CHCMOY
c<<< [MOD M070]
                    CHCMOY = CHCMOY+DP/K
                    IF (K.GT.1) THEN
                       DO IU=1,NPAR 
                          DO JU=1,IU
                             CHCCOV(IU,JU) = (K-2)*CHCCOV(IU,JU)/(K-1)
     &                            + DP(IU)*DP(JU)/K
                             CHCCOV(JU,IU) = CHCCOV(IU,JU)
                          END DO
                       END DO                
                    END IF
                 END DO 
                 CHN(C)%P = CHCP
                 CHN(C)%CHI2 = CHCCHI2
                 DMOY = CHCMOY-CHN(C)%MOY
                 CHN(C)%MOY = CHN(C)%MOY+NGROUP*DMOY/(NGROUP+LONG)
                 DO IU=1,NPAR  
                    DO JU=1,IU
                       CHN(C)%COV(IU,JU) = ((LONG-1_8)*CHN(C)%COV(IU,JU)
     &                    + (NGROUP-1_8)*CHCCOV(IU,JU)
     &                    + DMOY(IU)*DMOY(JU)*NGROUP*LONG/(NGROUP+LONG))
     &                    /(NGROUP+LONG-1_8)
                       CHN(C)%COV(JU,IU) = CHN(C)%COV(IU,JU)
                    END DO
                 END DO
              END DO
!$omp end parallel do
              LONG = LONG+NGROUP
           END DO

c....  Gelman-Rubin statistics

c>>> [MOD M015] B12 : pendant la chauffe (NBURN balayages), ni Gelman-Rubin
c    ni solution gardee. A la fin, moyennes et covariances cumulees sont
c    remises a zero et LONG repart de 1 : le critere ne porte plus que sur
c    la suite, une fois les chaines detachees de leurs points de depart.
c    AVANT :   CALL GELMAN_RUBIN(PROBINFER,CHN,NMOD,LONG,INFER,OK,FILES)
           IF (BURNT) THEN
              CALL GELMAN_RUBIN(PROBINFER,CHN,NMOD,LONG,INFER,OK,FILES)
           ELSE
              OK = .FALSE.
              IF (LONG.GE.NBURN) THEN
c...  M024 : directions recomputed at the end of burn-in
                 CALL CHANGE_DIRS(LONG,CHN,DIRS)
                 DO C = 1,NCH
c<<< [MOD M015]
c>>> [MOD M070] B41 : idem
c    AVANT :                    CHN(C)%MOY = CHN(C)%P
                    CALL MIRROR_FOLD(CHN(C)%P,CH0%P,PF)
                    CHN(C)%MOY = PF
c<<< [MOD M070]
c>>> [MOD M015] (suite)
                    CHN(C)%COV = 0.d0
                 END DO
                 WRITE(SD,*)'Burn-in over after ',long,' sweeps'
                 LONG = 1_8
                 BURNT = .TRUE.
              END IF
           END IF
c<<< [MOD M015]
c>>> [MOD M017] F3 : fichier provisoire pour suivre le run
           CALL WRITE_PARTIAL(CHN,NMOD,LONG,INFER,FILES,.FALSE.)
c<<< [MOD M017]

c.......
           IF (.NOT.OK) THEN
              NGEL = 100_8
              COUNTOK = 0
           ELSE
c              IF (COUNTOK.LT.10) THEN
c                 NGEL = NINT(LONG*1d-2/NGROUP,KIND=8)*NGROUP
c              ELSE
c>>> [MOD M016] B15 : pour LONG < 5000, l'ancienne formule donnait NGEL = 0,
c    donc aucun pas entre deux controles : les memes 8 positions etaient
c    gardees a chaque controle jusqu'a remplir la reserve.
c    AVANT :                  NGEL = MIN(NGROUP,NINT(LONG*1d-2/NGROUP,KIND=8)*NGROUP)
                 NGEL = NGROUP
c<<< [MOD M016]
c              END IF
              COUNTOK = COUNTOK+1
              WRITE(SD,*)'countok = ',countok
           END IF

c...  Compute new directions

c>>> [MOD M024] Directions recalculees aussi a 10 000 et 100 000
c    balayages apres la chauffe (et en fin de chauffe, bloc M015)
c    AVANT :            IF ((NDIAG.GT.0).AND.(MOD(LONG,NDIAG).LT.10)) THEN
           IF (((NDIAG.GT.0).AND.(MOD(LONG,NDIAG).LT.10)).OR.
     &         (BURNT.AND.(LONG.GE.NDIAG1).AND.(LONG-NGROUP.LT.NDIAG1))
     &    .OR.(BURNT.AND.(LONG.GE.NDIAG2).AND.(LONG-NGROUP.LT.NDIAG2)))
     &         THEN
c<<< [MOD M024]
             CALL CHANGE_DIRS(LONG,CHN,DIRS)
           END IF

c......... Resume current status => dump file

          IF (MOD(LONG,FREQDUMP).LT.10) THEN
            WRITE(SD,'(a)',ADVANCE='NO')'Dump file created...'
c>>> [MOD M049] ok ecrit seulement si le dump l'est (M041)
c    AVANT :     &           PROBINFER,CHN,DIRS,CH0%BETA,FILES)
c    AVANT :            WRITE(SD,*)'ok'
            CALL  WRITE_DUMP(NMOD,COUNTOK,LONG,NGEL,INFER,
     &           PROBINFER,CHN,DIRS,CH0%BETA,FILES,OKD)
            IF (OKD) WRITE(SD,*)'ok'
c<<< [MOD M049]
          END IF

c>>> [MOD M039] Arret demande : un fichier stop.flag dans le dossier
c    du run (cree par oracle run, ou a la main). Apres la chauffe, le
c    dump est ecrit, le fichier retire, puis arret : la reprise part
c    de cet etat, sans rien refaire. Pendant la chauffe, il attend.
          IF (BURNT) THEN
            INQUIRE(FILE='stop.flag',EXIST=STOPREQ)
            IF (STOPREQ) THEN
              WRITE(SD,'(a)',ADVANCE='NO')'Dump file created...'
c<<< [MOD M039]
c>>> [MOD M049] Dump non ecrit (M041) : on le dit et on s'arrete en
c    erreur ; oracle run ne voit pas sa phrase de succes et annonce un
c    arret sans sauvegarde (reprise depuis le dump precedent).
c    AVANT :     &             PROBINFER,CHN,DIRS,CH0%BETA,FILES)
c    AVANT :              WRITE(SD,*)'ok'
              CALL  WRITE_DUMP(NMOD,COUNTOK,LONG,NGEL,INFER,
     &             PROBINFER,CHN,DIRS,CH0%BETA,FILES,OKD)
              OPEN(19,FILE='stop.flag',STATUS='OLD')
              CLOSE(19,STATUS='DELETE')
              IF (.NOT.OKD) THEN
                 WRITE(SD,*)'Stopped on request, dump file could not',
     &                      ' be written : previous dump kept'
                 STOP 1
              END IF
              WRITE(SD,*)'ok'
c<<< [MOD M049]
c>>> [MOD M039] (suite)
              WRITE(SD,*)'Stopped on request, dump file written'
              STOP
            END IF
          END IF
c<<< [MOD M039]
        END DO
c>>> [MOD M017] F3 : le fichier provisoire est retire a la fin
        CALL WRITE_PARTIAL(CHN,NMOD,LONG,INFER,FILES,.TRUE.)
c<<< [MOD M017]

        DO C = 1,NCH
           DEALLOCATE(CHN(C)%P)
           DEALLOCATE(CHN(C)%MOY)
           DEALLOCATE(CHN(C)%BETA)
           DEALLOCATE(CHN(C)%COV)
        END DO
        DEALLOCATE(CH0%P)
        DEALLOCATE(CH0%MOY)
        DEALLOCATE(CH0%BETA)        
        DEALLOCATE(CH0%COV)
        
        END
C     
C -----------------------------------------------------------------------------
C       Initialization of MCMC
C -----------------------------------------------------------------------------
C
      
        SUBROUTINE INIT_MCMC(PROBINFER,CHN,CH0,DIRS,
     &              NMOD,COUNTOK,LONG,NGEL,INFER,NEW)

        USE DATA

        IMPLICIT NONE

        TYPE(CHAIN), DIMENSION(NCH) :: CHN
        TYPE(CHAIN)     CH0          ! Starting chain   
        INTEGER*4 ::    C,I,         ! Indexes
     &                  COUNTOK,     ! Counter
     &                  NMOD         ! # of models
        INTEGER*8 ::    LONG,
     &                  NGEL         ! Time for Gelman-Rubin
        LOGICAL ::      INFER,       ! Inference flag
     &                  FAIL,        ! True if serach beta failed
     &                  NEW          ! True if new simulation
        REAl*8 ::       PROBINFER,   ! Probability of retaining a model
     &                  DIRS(NPAR,NPAR)  ! Directions
c>>> [MOD M015] B12 : variables des departs disperses
        REAL*8 ::       PTRY(NPAR),  ! Trial start
     &                  R,RAPQ       ! Gaussian number, prior ratio
        INTEGER*4 ::    NTRY         ! Number of trials
        LOGICAL ::      OKSTART,BAD  ! Valid start, unreal solution
c<<< [MOD M015]
c>>> [MOD M035] B23 : depart hors des bornes
        LOGICAL ::      OUT          ! Start out of bounds (MRQCHECK)
c<<< [MOD M035]
c>>> [MOD M055] C1 : nombre d'echecs de la recherche des pas
        INTEGER*4 ::    NFAIL        ! Failed step searches
c<<< [MOD M055]

        write(sd,*)'init_mcmc'
c>>> [MOD P002] Parametres lineaires integres (drapeaux PLIN, LININT)
        CALL LIN_INIT()
c<<< [MOD P002]
        DO C = 1,NCH
           ALLOCATE(CHN(C)%P(NPAR))
           ALLOCATE(CHN(C)%MOY(NPAR))
           ALLOCATE(CHN(C)%BETA(NPAR))
           ALLOCATE(CHN(C)%COV(NPAR,NPAR))
        END DO
        ALLOCATE(CH0%P(NPAR))
        ALLOCATE(CH0%MOY(NPAR))
        ALLOCATE(CH0%BETA(NPAR))        
        ALLOCATE(CH0%COV(NPAR,NPAR))
        
        IF (NEW) THEN
           FAIL = .TRUE.
c>>> [MOD M055] C1 : compteur des echecs
           NFAIL = 0
c<<< [MOD M055]
           DO WHILE(FAIL)
              DIRS = 0.d0
              DO I=1,NPAR
                 DIRS(I,I) = 1.d0
              END DO
              CH0%BETA = 0.5d0
              CH0%P = PSTART(1:NPAR)
              CH0%MOY = PSTART(1:NPAR)
              CH0%COV = 0.d0
c>>> [MOD P002] -2 ln L integree sur les parametres lineaires, tires
c    ensuite dans P (CHI2MARG ; CHI2SEUL si aucun n'est integre)
c    AVANT :               CALL CHI2SEUL(CH0%P,CH0%CHI2)
              CALL CHI2MARG(CH0%P,CH0%CHI2)
c<<< [MOD P002]
c              print*,'chi2seul',ch0%chi2
c>>> [MOD M035] B23 : un depart hors des bornes (elements, masses,
c    prior plat) n'accepte aucun pas : SEARCH_BETA bouclait sans fin,
c    sans message. Arret explique.
c<<< [MOD M035]
c>>> [MOD M036] B26 : controle fait par RATIO_PRIORS, dans les
c    parametres du MCMC. MRQCHECK lit ceux du L-M, differents en
c    variables universelles (P6, P7) : masses fausses, refus a tort
c    avec un prior plat sur une masse dynamique.
c    AVANT :              CALL MRQCHECK(NPAR,CH0%P,OUT)
              BAD = .FALSE.
              CALL RATIO_PRIORS(CH0%P,CH0%P,RAPQ,BAD)
              OUT = (BAD.OR.(.NOT.(RAPQ.GT.0.d0)))
c<<< [MOD M036]
c>>> [MOD M035] B23 (suite) : arret explique
              IF (OUT) THEN
                 WRITE(SD,*)'Error : the starting point of the MCMC is'
                 WRITE(SD,*)'outside the bounds (P, a, e, masses or a'
                 WRITE(SD,*)'Linear mass prior). Check the starting'
                 WRITE(SD,*)'orbit, the bounds and the priors.'
                 WRITE(SD,*)'Parameters :',SNGL(CH0%P(1:NPAR))
                 STOP 1
              END IF
c<<< [MOD M035]
              CALL SEARCH_BETA(CH0%P,DIRS(1:NPAR,1:NPAR),CH0%BETA,FAIL)
c>>> [MOD M055] C1 : un pas qui depasse BETAMAX a chaque essai signale
c    un parametre que ni les donnees ni les priors ne limitent ; la
c    boucle recommencait sans fin (7 millions de lignes en 45 min).
c    Arret explique apres 20 essais.
              IF (FAIL) NFAIL = NFAIL+1
              IF (NFAIL.GE.20) THEN
                 WRITE(SD,*)'Error : no step size found for the MCMC'
                 WRITE(SD,*)'(20 tries). Parameters with an unbounded'
                 WRITE(SD,*)'step (not constrained by the data nor the'
                 WRITE(SD,*)'priors) :'
                 DO I = 1,NPAR
                    IF (ABS(CH0%BETA(I)).GT.BETAMAX) WRITE(SD,*)I
                 END DO
                 STOP 1
              END IF
c<<< [MOD M055]
           END DO
           WRITE(SD,*)'beta initiation successful ! '
           WRITE(SD,*)'beta values = ',sngl(ch0%beta)
c>>> [MOD M015] B12 : departs disperses. La chaine 1 reste au point du L-M,
c    les autres en sont decalees de KDISP*BETA*N(0,1) le long de chaque
c    direction. Un depart impossible (BAD ou prior nul) est retire (au plus
c    100 essais, sinon la chaine part du point du L-M). Gelman-Rubin
c    suppose des departs plus disperses que la distribution cherchee.
c    AVANT :      DO C=1,NCH
c    AVANT :         CHN(C) = CH0             
c    AVANT :      END DO
           DO C=1,NCH
              CHN(C) = CH0
              IF (C.GT.1) THEN
                 OKSTART = .FALSE.
                 NTRY = 0
                 DO WHILE ((.NOT.OKSTART).AND.(NTRY.LT.100))
                    NTRY = NTRY+1
                    PTRY = CH0%P
                    DO I = 1,NPAR
                       CALL GASDEV(R)
                       PTRY = PTRY+KDISP*CH0%BETA(I)*R*DIRS(1:NPAR,I)
                    END DO
                    BAD = .FALSE.
                    CALL RATIO_PRIORS(CH0%P,PTRY,RAPQ,BAD)
                    OKSTART = ((.NOT.BAD).AND.(RAPQ.GT.0.d0))
                 END DO
                 IF (OKSTART) THEN
                    CHN(C)%P = PTRY
                    CHN(C)%MOY = PTRY
c<<< [MOD M015]
c>>> [MOD P002]
c    AVANT :                     CALL CHI2SEUL(CHN(C)%P,CHN(C)%CHI2)
                    CALL CHI2MARG(CHN(C)%P,CHN(C)%CHI2)
c<<< [MOD P002]
c>>> [MOD M015] (suite)
                 END IF
              END IF
           END DO
c<<< [MOD M015]
           LONG = 1_8
           INFER = .FALSE.
c>>> [MOD M034] B25 : PROBINFER recoit une valeur des le depart. Il
c    n'etait fixe qu'a la convergence (GELMAN_RUBIN), mais ecrit dans
c    dump.dat avant. Il ne sert qu'une fois INFER vrai.
           PROBINFER = 0.d0
c<<< [MOD M034]
           NGEL = 100_8
           COUNTOK = 0
           NMOD = 0
           WRITE(SD,*)'Starting MCMC...'
           WRITE(SD,*)sngl(chn(1:nch)%chi2)
        ELSE
           CALL READ_DUMP(NMOD,COUNTOK,LONG,NGEL,INFER,
     &        PROBINFER,CHN,DIRS,CH0%BETA)
           CH0%P = PSTART(1:NPAR)
           CH0%MOY = PSTART(1:NPAR)
           CH0%COV = 0.d0
c>>> [MOD P002] Reprise : le chi2 des chaines lu dans le dump est
c    remplace par -2 ln L integree (un dump d'avant P002 garde le chi2)
c    AVANT :            CALL CHI2SEUL(CH0%P,CH0%CHI2)
           CALL CHI2MARG(CH0%P,CH0%CHI2)
           IF (LININT) THEN
              DO C = 1,NCH
                 CALL CHI2MARG(CHN(C)%P,CHN(C)%CHI2)
              END DO
           END IF
c<<< [MOD P002]
           WRITE(SD,*)"Here we go again, folks !"
        END IF

        END  
C     
C -----------------------------------------------------------------------------
C       Gelman-Rubin statistics & inference 
C -----------------------------------------------------------------------------
C
      
        SUBROUTINE GELMAN_RUBIN(PROBINFER,CHN,NMOD,LONG,INFER,OK,FILES)

        USE DATA

        IMPLICIT NONE

        CHARACTER*(*),DIMENSION(NFIL) :: FILES

        TYPE(CHAIN), DIMENSION(NCH) :: CHN
        INTEGER*4 ::    C,I,IU,JU,   ! Indexes
     &                  NMOD         ! # of models
        INTEGER*8 ::    LONG
        LOGICAL ::      INFER,       ! Inference flag
     &                  VERBOSE,     ! Flag for print
     &                  INFCRIT,     ! Instantaneous inference criterion 
     &                  OK           ! True if convergence reached
        REAL*8 ::       PROBINFER,   ! Probability of retaining a model
     &                  COMPUTE_MAP, ! Function => MAP
     &                  R,W,B,VARP,TS,     ! TEsts for Gelman-Rubin
     &                  RR,RS,          ! Random number
     &                  MOYY(NPAR)         ! Global mean over chains
c>>> [MOD M019] reserve remplie a ce controle
        LOGICAL ::      FULL         ! True if refill just completed
c<<< [MOD M019]
c>>> [MOD P002] Chi2 du modele garde
        REAL*8 ::       CHI2V        ! Chi2 of the retained model
c<<< [MOD P002]
      
        OK = .TRUE.
c>>> [MOD M019]
        FULL = .FALSE.
c<<< [MOD M019]
        VERBOSE = (MOD(LONG,VERBFREQ).LT.2)
        INFCRIT = .TRUE.
        DO IU = 1,NPAR
           MOYY(IU) = 0.d0
           DO I = 1,NCH              
              MOYY(IU) = MOYY(IU)+CHN(I)%MOY(IU)
           END DO
           MOYY(IU) = MOYY(IU)/NCH
           W = 0.d0
           B = 0.d0
           DO I = 1,NCH
              B = B+(CHN(I)%MOY(IU)-MOYY(IU))**2
              W = W+CHN(I)%COV(IU,IU)
           END DO
           W = W/NCH
           B = B*LONG/(NCH-1)
           VARP = (LONG-1_8)*W/LONG+B/LONG
           R = SQRT(VARP/W)  ! Gelman-Rubin Criterion
           TS = LONG*NCH*MIN(VARP/B,1.d0)
           IF (VERBOSE) WRITE(SD,*)iu,'r',sngl(r),'ts',sngl(ts)
c>>> [MOD M019] convergence sur R seul (Gelman & Rubin 1992, Stat. Sci.
c    7, 457). TS (Ford 2006, ApJ 642, 505) vaut environ NCH/(R**2-1) :
c    TS > 1000 revenait a R < 1,004 sans mesurer l'echantillon garde.
c    La qualite de l'echantillon est controlee par ESS_RESERVE.
c    AVANT :           OK = OK.AND.((R.LT.RCONV).AND.(TS.GT.TSCONV))
           OK = OK.AND.(R.LT.RCONV)
c<<< [MOD M019]
           INFCRIT = INFCRIT.AND.((R.LT.RINF).AND.(TS.GT.TSINF))
        END DO
        IF (VERBOSE) THEN
           WRITE(SD,*)'nmod = ',nmod,
     &          'long = ',long,' chi2 = ',sngl(chn(1:nch)%chi2)
c           WRITE(SD,*)'exc 1',
c     &          (sngl(sqrt(chn(i)%p(2)**2+chn(i)%p(3)**2)),i=1,nch)
c           WRITE(SD,*)'exc 2',
c     &      (sngl(sqrt(chn(i)%p(9)**2+chn(i)%p(10)**2)),i=1,nch) 
        end if
        
        IF (INFCRIT.AND.(.NOT.INFER)) THEN
           INFER = .TRUE.
           PROBINFER = MAX(NINFER*100.d0/(4.d0*LONG),MINPROB)
           WRITE(SD,*)
     &          'Inference now, sampling probability = ',probinfer
        END IF
c>>> [MOD M015] B12 : au premier passage a la convergence, la reserve est
c    remplie a nouveau dans l'ordre (NMOD = 0), en un temps KREFILL fois
c    celui mis pour converger. A l'arret, toutes les solutions gardees
c    datent d'apres la convergence. Celles d'avant restent visibles dans
c    les cases pas encore reecrites (fichier provisoire, F3).
        IF (OK.AND.INFER.AND.(.NOT.REFILL)) THEN
           REFILL = .TRUE.
           NMOD = 0
           PROBINFER = MAX(NINFER*100.d0/(KREFILL*LONG),MINPROB)
           WRITE(SD,*)'Convergence reached, models refilled, ',
     &          'sampling probability = ',probinfer
        END IF
c<<< [MOD M015]
        
c...  Inférence quand le critère est atteint

        IF (INFCRIT) THEN
           CALL RANDOM_NUMBER(RR)
           IF (RR.LT.PROBINFER) THEN
              DO C = 1,NCH
                 IF (NMOD.LT.NMAX) THEN
                    NMOD = NMOD+1
                    I = NMOD
                    if (mod(nmod,1000).eq.0)
     &                    WRITE(SD,*)'modele ',nmod
c>>> [MOD M019] reserve pleine a la fin du second remplissage
                    FULL = (REFILL.AND.(NMOD.EQ.NMAX))
c<<< [MOD M019]
                 ELSE
                    CALL RANDOM_NUMBER(RS)
                    I = FLOOR(RS*NINFER)*NCH+C
                 END IF
                 PSAV(1:NPAR,I) = CHN(C)%P
c>>> [MOD P002] Chi2 et MAP du modele garde, parametres lineaires tires :
c    le chi2 de la chaine est -2 ln L integree (CHI2MARG)
c    AVANT :                  PSAV(NPAR+1,I) = CHN(C)%CHI2
c    AVANT :                  PSAV(NPAR+2,I) = COMPUTE_MAP(CHN(C)%P,CHN(C)%CHI2)
                 CHI2V = CHN(C)%CHI2
                 IF (LININT) CALL CHI2SEUL(CHN(C)%P,CHI2V)
                 PSAV(NPAR+1,I) = CHI2V
                 PSAV(NPAR+2,I) = COMPUTE_MAP(CHN(C)%P,CHI2V)
c<<< [MOD P002]
c>>> [MOD M017] F3 : nombre de solutions gardees, pour le fichier provisoire
                 NHARV = NHARV+1_8
c<<< [MOD M017]
              END DO
c>>> [MOD M019] ESS de la reserve ; si trop faible, nouveau remplissage
              IF (FULL) CALL ESS_RESERVE(PROBINFER,NMOD)
c<<< [MOD M019]
           END IF
           IF ((MOD(LONG,WRITFREQ).LT.10).AND.(NMOD.EQ.NMAX)) THEN
              WRITE(SD,*)'Creating an output file...'
              IF (RADVEL) THEN
                 CALL WRITE_DISTRIB(NMOD,FILES(1))
              ELSE
                 CALL WRITE_DISTRIB_DOUBLING(NMOD,FILES(1))
              END IF          
           END IF
        END IF

        END

C     
C -----------------------------------------------------------------------------
C       Changing the directions
C -----------------------------------------------------------------------------
C
        SUBROUTINE CHANGE_DIRS(LONG,CHN,DIRS)

        USE DATA

        IMPLICIT NONE
     
        TYPE(CHAIN), DIMENSION(NCH) :: CHN ! The chains
        INTEGER*4 ::    C,IU,JU,NROT,I      ! Indexes
        INTEGER*8 ::    LONG
        REAl*8 ::       W,B,               ! Means
     &                  COVP(NPAR,NPAR),   ! Averaged covariances
     &                  MOYY(NPAR),   ! Global means over chains
     &                  VP(NPAR),        ! Eigenvalues
     &                  DIRS(NPAR,NPAR) ! Directions
        LOGICAL ::      FAIL            ! True if search beta failed
c>>> [MOD M042] Pas d'avant et nombre d'essais
        REAL*8 ::       BSAV(NPAR)      ! Steps before the search
        INTEGER*4 ::    NTRY            ! Number of tries
c<<< [MOD M042]
        
c...  Computing averaged covariances

        DO IU = 1,NPAR
           MOYY(IU) = 0.d0
           DO I = 1,NCH              
              MOYY(IU) = MOYY(IU)+CHN(I)%MOY(IU)
           END DO
           MOYY(IU) = MOYY(IU)/NCH           
        END DO
c        
        DO IU = 1,NPAR
           DO JU = 1,IU
              W = 0.d0
              B = 0.d0
              DO I = 1,NCH              
                 W = W+CHN(I)%COV(IU,JU)
                 B = B+(CHN(I)%MOY(IU)-MOYY(IU))
     &                       *(CHN(I)%MOY(JU)-MOYY(JU))
              END DO
              W = W/NCH
              B = B*LONG/(NCH-1)
              COVP(IU,JU) = (LONG-1_8)*W/LONG+B/LONG
              COVP(JU,IU) = COVP(IU,JU)
           END DO
        END DO
c>>> [MOD P002] Parametres lineaires integres : directions dans le seul
c    sous-espace des autres (lignes et colonnes des lineaires nulles ;
c    JACOBI garde alors les deux blocs separes, lineaires = vecteurs
c    unite, sans effet dans METRO_STEP)
        IF (LININT) THEN
           DO IU = 1,NPAR
              IF (PLIN(IU)) THEN
                 COVP(IU,1:NPAR) = 0.d0
                 COVP(1:NPAR,IU) = 0.d0
              END IF
           END DO
        END IF
c<<< [MOD P002]
              
c...    Computing eigenvectors of COVP matrix => new directions

        WRITE(SD,*)'******************************************'
        WRITE(SD,*)'Changing directions :'
        CALL JACOBI(COVP,NPAR,NPAR,VP,DIRS,NROT)
        WRITE(SD,'(a)',ADVANCE='NO')'beta ok..'
        DO C = 1,NCH
c>>> [MOD M042] A3 (suite) : l'echec de SEARCH_BETA (un pas au-dela
c    de BETAMAX) etait ignore, la chaine gardait ce pas. Nouvel essai
c    depuis les pas d'avant, comme au depart (INIT_MCMC), au plus 10
c    fois ; sinon les pas d'avant sont gardes, avec un avertissement.
c    AVANT :           CALL SEARCH_BETA(CHN(C)%P,DIRS,CHN(C)%BETA,FAIL)
           BSAV(1:NPAR) = CHN(C)%BETA(1:NPAR)
           FAIL = .TRUE.
           NTRY = 0
           DO WHILE (FAIL.AND.(NTRY.LT.10))
              CHN(C)%BETA(1:NPAR) = BSAV(1:NPAR)
              CALL SEARCH_BETA(CHN(C)%P,DIRS,CHN(C)%BETA,FAIL)
              NTRY = NTRY+1
           END DO
           IF (FAIL) THEN
              CHN(C)%BETA(1:NPAR) = BSAV(1:NPAR)
              WRITE(SD,*)'Warning : step search failed for chain',C,
     &                   ', previous steps kept'
           END IF
c<<< [MOD M042]
           WRITE(SD,'(I3)',ADVANCE='NO')C
        END DO
        WRITE(SD,*)' '
        WRITE(SD,*)'******************************************'

        END
      
C     
C -----------------------------------------------------------------------------
C       1 Step of Metropolis-Hastings algorithm
C -----------------------------------------------------------------------------
C

        SUBROUTINE METRO_STEP(P,DIR,CHI2,BETA,ACC)

        USE DATA

        IMPLICIT NONE
     
        INTEGER*4 ::    IU           ! # of parameter updated
        LOGICAL ::      ACC,         ! Acceptance flag
     &                  BAD          ! True if unreal solution
        REAL*8, DIMENSION(NPAR) :: P, ! Parameters
     &                  DIR,          ! Direction vector       
     &                  PTRY  ! Trial model
        REAl*8 ::       R,           ! Random number
     &                  ALPHA,       ! Acceptance probability                  
     &                  BETA,        ! Scale parameter vector
     &                  RAPQ,        ! q(x|x')/q(x'|q) (eq.42 Ford 06)
     &                  CHI2,        ! Chi^2
     &                  CHI2TRY      ! Trial CHi2    
c>>> [MOD P002] Direction purement lineaire (fonction)
        LOGICAL ::      DIR_LIN
c<<< [MOD P002]

c...   alpha = min(p(d|orb')/p(d|orb)*q(orb|orb')/q(orb'|orb), 1)     
c...        p(d|orb')|p(d|orb) = Product((j^2+s_i^2)/(j'^2+s_i^2))^(1/2)
c...                              *exp(-(Chi2'-Chi2)/2)
c...            "Product" incorporated into RAPQ         
c...      RAPQ = (Jacobian / Prior) / (Jacobian' / Prior')
c...      alpha = MAP(orbit')/MAP(orbit)*Jacobian/Jacobian'             
c...
        
c>>> [MOD P002] Parametres lineaires integres : une direction qui ne
c    touche qu'eux ne fait rien (ils sont tires par CHI2MARG a chaque pas
c    accepte) ; dans les autres, le pas ne les change pas
        ACC = .FALSE.
        IF (DIR_LIN(DIR)) RETURN
c<<< [MOD P002]
C     PTRY(1:NPAR) = P(1:NPAR)
        CALL GASDEV(R)
        PTRY(1:NPAR) = P(1:NPAR)+BETA*R*DIR(1:NPAR)
C        DO IU = 1,NPAR
C          PTRY(IU) = PTRY(IU)+BETA*R*DIR(IU)
C        END DO
c>>> [MOD P002]
        IF (LININT) WHERE (PLIN(1:NPAR)) PTRY(1:NPAR) = P(1:NPAR)
c<<< [MOD P002]
        BAD = .FALSE.
        CALL RATIO_PRIORS(P,PTRY,RAPQ,BAD)
        IF (BAD) THEN
          ALPHA = 0.d0
        ELSE
c>>> [MOD P002]
c    AVANT :            CALL CHI2SEUL(PTRY,CHI2TRY)
           CALL CHI2MARG(PTRY,CHI2TRY)
c<<< [MOD P002]
c>>> [MOD M038] B28 : un chi2 d'essai NaN etait accepte (MIN(NaN,1)
c    vaut 1 avec gfortran). Refuse, comme un rapport NaN ou 0*infini.
c    Si le chi2 courant est lui-meme NaN, tout essai fini est accepte
c    (comme avant), pour en sortir.
c    AVANT :           ALPHA = MIN(EXP(-0.5d0*(CHI2TRY-CHI2))*RAPQ,1.d0)
           IF ((CHI2TRY.NE.CHI2TRY).OR.(RAPQ.NE.RAPQ)) THEN
              ALPHA = 0.d0
           ELSE IF (CHI2.NE.CHI2) THEN
              ALPHA = 1.d0
           ELSE
              ALPHA = EXP(-0.5d0*(CHI2TRY-CHI2))*RAPQ
              IF (ALPHA.NE.ALPHA) THEN
                 ALPHA = 0.d0
              ELSE
                 ALPHA = MIN(ALPHA,1.d0)
              END IF
           END IF
c<<< [MOD M038]
        END IF
        CALL RANDOM_NUMBER(R)
        ACC = .FALSE.
c        WRITE(SD,*)sngl(alpha),sngl(chi2try),sngl(chi2),bad,sngl(RAPQ)
        
        IF (R.LT.ALPHA) THEN
          P(1:NPAR) = PTRY(1:NPAR)
          CHI2 = CHI2TRY
          ACC = .TRUE.
        END IF
c        write(sd,*)sngl(alpha),acc
        END         

c>>> [MOD P002] nouvelle routine
C
C -----------------------------------------------------------------------------
C       True if the direction moves only integrated linear parameters
C       (LININT) : such a step does nothing
C -----------------------------------------------------------------------------
C
        LOGICAL FUNCTION DIR_LIN(DIR)

        USE DATA

        IMPLICIT NONE

        REAL*8 ::       DIR(NPAR)    ! Direction vector

        DIR_LIN = LININT
        IF (LININT) DIR_LIN = ALL(PLIN(1:NPAR).OR.(DIR(1:NPAR).EQ.0.d0))

        END
c<<< [MOD P002]
C
C -----------------------------------------------------------------------------
C       Routine to fix the scale parameters
C -----------------------------------------------------------------------------
C

        SUBROUTINE SEARCH_BETA(PTRY,DIRS,BETA,FAIL)

        USE DATA

        IMPLICIT NONE
     
        INTEGER*4 ::    I,           ! Index
     &                  IU,          ! # of parameter updated
     &                  LL(NPAR),    ! Permutation on integers
     &                  NS,          ! Number of steps
     &                  NSL(NPAR),   ! # of steps since last update
     &                  NACC(NPAR)   ! # of accepted steps per parameter
        LOGICAL ::      ACC(NPAR),   ! Acceptance flags
     &                  OK(NPAR),    ! Convergence flags per parameter
     &                  FAIL,        ! True if process failed => retry
     &                  SOK          ! Global convergence flag
        REAl*8 ::       P(NPAR),     ! Parameter vector
     &                  PTRY(NPAR),  ! Starting vector
     &                  DIRS(NPAR,NPAR),   ! Directions
     &                  CHI2,        ! CHi2
     &                  BETA(NPAR),  ! Scale vector
     &                  BETAM1(NPAR),BETAM2(NPAR), ! Idem
     &                  S2(NPAR),    ! Frequency parameter
     &                  PSI(NPAR),   ! Acceptance rates
     &                  R,           ! Ratio
     &                  LASTBETA     ! Saving variable
c>>> [MOD P002] Direction purement lineaire (fonction)
        LOGICAL ::      DIR_LIN
c<<< [MOD P002]

c        CALL PRIOR(N,P)
c        p(1) = 1.d0/22.581947d0
c        p(2) = 0.21907479d0*cos(132.8643*PI/180.d0)
c        p(3) = 0.21907479d0*sin(132.8643*PI/180.d0)
c        p(4) = (T0-2005.9468)*DPI*p(1)+(132.8643*PI/180.d0)
c        WRITE(SD,*)p(1:n)
c        CALL CHI2SEUL(P,CHI2)
c        WRITE(SD,*)'chi2init = ',chi2
c        DIRS = 0.d0
c        DO I=1,N
c          DIRS(I,I) = 1.d0
c        END DO
        FAIL = .FALSE.
        P(1:NPAR) = PTRY(1:NPAR)
c        WRITE(SD,*)'p = ',sngl(p(1:npar))        
c>>> [MOD P002]
c    AVANT :         CALL CHI2SEUL(P,CHI2)
        CALL CHI2MARG(P,CHI2)
c<<< [MOD P002]
c        WRITE(SD,*)'chi2init = ',sngl(chi2)
        NS = 0
        NSL(1:NPAR) = 0
        BETAM1(1:NPAR) = BETA(1:NPAR)
        BETAM2(1:NPAR) = BETA(1:NPAR)
        OK(1:NPAR) = .FALSE.
        S2(1:NPAR)= 2.d0
        SOK = .FALSE.
        PSI(1:NPAR) = 0.d0
        NACC(1:NPAR) = 0
        DO WHILE (.NOT.(SOK.OR.FAIL))
c          CALL RANDOM_NUMBER(R)
c          I = FLOOR(R*FACTN)
          CALL PERMUTATION(NPAR,LL)
          DO I=1,NPAR
            CALL METRO_STEP(P,DIRS(1:NPAR,LL(I)),
     &                       CHI2,BETA(LL(I)),ACC(LL(I)))
         END DO
         NS = NS+1
         DO IU = 1,NPAR
c>>> [MOD P002] Direction purement lineaire : pas sans objet, garde
            IF (DIR_LIN(DIRS(1:NPAR,IU))) THEN
               OK(IU) = .TRUE.
               CYCLE
            END IF
c<<< [MOD P002]
            NSL(IU) = NSL(IU)+1
            IF (ACC(IU)) NACC(IU) = NACC(IU)+1
            PSI(IU) = DBLE(NACC(IU))/DBLE(NS)
            LASTBETA = BETA(IU)
            CALL UPDATE_BETA(NSL(IU),S2(IU),PSI(IU),BETA(IU),OK(IU))
            IF (BETA(IU).NE.LASTBETA) THEN
              BETAM2(IU) = BETAM1(IU)
              BETAM1(IU) = LASTBETA
              R = (BETAM1(IU)-BETAM2(IU))*(BETA(IU)-BETAM1(IU))
              IF (R.LT.0.d0) S2(IU) = S2(IU)+1.d0
            END IF
          END DO
          SOK = .TRUE.
          FAIL = .FALSE.
          DO IU=1,NPAR
            SOK = (SOK.AND.OK(IU))
            FAIL = (FAIL.OR.(ABS(BETA(IU)).GT.BETAMAX))           
          END DO
c>>> [MOD M040] A3 : un depart interdit (prior nul, hors bornes, chi2
c    NaN) n'accepte aucun pas ; les pas tendent vers 0 et la boucle
c    tournait sans fin sans message (B23). Arret explique.
          IF (MINVAL(ABS(BETA(1:NPAR))).LT.1.d-30) THEN
            WRITE(SD,*)'Error : no MCMC step accepted (step size -> 0)'
            WRITE(SD,*)'forbidden starting point (priors, bounds)',
     &                 ' or chi2 not a number'
            STOP 1
          END IF
c<<< [MOD M040]
          IF (FAIL)
     &          WRITE(SD,*)'Beta initiation process failed. Retrying...'
          
c        if (mod(ns,1).eq.0) then
c            WRITE(SD,*)ns,'beta',sngl(beta(1:npar)),ok(1:npar)
c            WRITE(SD,*)'psi',sngl(psi(1:npar))
c            print*,HUGE(r),beta(npar)
c            if (beta(npar).gt.HUGE(r)) stop
c         end if
        END DO
c        WRITE(SD,*)ns,'beta',sngl(beta(1:npar)),ok(1:npar)
c        WRITE(SD,*)'psi',sngl(psi(1:npar))
c        WRITE(SD,*)'chi2',chi2
c        WRITE(SD,*)'p',sngl(p(1:npar)),1.d0/p(1)
        END


C
C -----------------------------------------------------------------------------
C       Routine to update the beta's
C -----------------------------------------------------------------------------
C

        SUBROUTINE UPDATE_BETA(NSL,S2,PSI,BETA,OK)

        USE DATA

        IMPLICIT NONE
     
        REAL*8, PARAMETER :: PSI0 = 0.44d0
        INTEGER*4 ::    NSL          ! NUmber of steps per parameter
        LOGICAL ::      OK           ! Validity test
        REAl*8 ::       PSI,         ! Acceptance rate
     &                  BETA,        ! Scale parameter
     &                  RHO,         ! Rapport
     &                  S2           ! Frequency parameter

        RHO = PSI/PSI0
        IF ((PSI-PSI0)**2.GT.S2*PSI0*(1.d0-PSI0)/NSL) THEN
          NSL = 0
          IF (PSI.GT.0.5d0*PSI0) THEN
            BETA = BETA*RHO
          ELSE IF (PSI.GT.0.2*PSI0) THEN
            BETA = BETA*RHO*SQRT(RHO)
          ELSE IF (PSI.GT.0.1*PSI0) THEN
            BETA = BETA*RHO*RHO
          ELSE
            BETA = BETA*0.01d0
          END IF
        END IF
c        print*,beta,PSI,PSI0,RHO
        OK = (ABS(RHO-1.d0).LT.1d-1)

        END


C -----------------------------------------------------------------------------
C       Taking info account user supplied priors on masses in MAP (log)
C -----------------------------------------------------------------------------
C

        SUBROUTINE USER_PRIOR_MAP(IV,FMAP,EX)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    IV              ! # of variable
        REAL*8 ::       FMAP,           ! MAP to modify
     &                  X,              ! ln(mass)
     &                  EX,             ! mass,
     &                  XBAR,SIGMA,    ! Mean and standard deviation
     &                  S               ! Auxiliary variable

        SELECT CASE (MPRIOR(IV)%TYP)
           CASE (0)               ! Logarithmic prior (default)
             X = LOG(EX)
             FMAP = FMAP-X     
           CASE (1)                ! Normal (Gaussian) prior
             XBAR = MPRIOR(IV)%MEAN
             SIGMA = MPRIOR(IV)%SDEV
             S = (EX-XBAR)/SIGMA
             FMAP = FMAP-0.5d0*S*S
           CASE (2)           ! Log-normal prior                    
             X = LOG(EX)
             XBAR = MPRIOR(IV)%MEAN
             SIGMA = MPRIOR(IV)%SDEV
             S = (X-XBAR)/SIGMA
             FMAP = FMAP-0.5d0*S*S-X
c>>> [MOD M010] B13 : type 3, masse hors des bornes tres defavorisee
c    (le rapport du MCMC vaut 0 hors des bornes ; plat entre les bornes)
c    AVANT : pas de cas 3 (aucun terme, bornes ignorees)
           CASE (3)    ! Linear (uniform between bounds)
             IF ((EX.LT.MPRIOR(IV)%BOUND(1)).OR.
     &           (EX.GT.MPRIOR(IV)%BOUND(2))) FMAP = FMAP-1.d30
c<<< [MOD M010]
c>>> [MOD M010] B13 : commentaire mis a jour (largeur 1d-6, ci-dessous)
c    AVANT :           CASE (4)    ! Fixed value (treated as steep gaussian 0.1%)
           CASE (4)    ! Fixed value (treated as steep gaussian 1d-6)
c<<< [MOD M010]
             XBAR = MPRIOR(IV)%MEAN
c>>> [MOD M010] B13 : type 4, meme largeur que le MCMC et le L-M (1d-6)
c    AVANT :      SIGMA = 1d-3*XBAR
             SIGMA = 1d-6*XBAR
c<<< [MOD M010]
             S = (EX-XBAR)/SIGMA
             FMAP = FMAP-0.5d0*S*S
           CASE (6)    ! Heaviside
c>>> [MOD M010] B13 : type 6, X n'etait pas initialise et EX etait ecrase.
c    Pour une masse tres negative, -LOG(1+EXP(-S)) ~ S (evite EXP infini)
c    AVANT :      EX = EXP(X)
c    AVANT :      FMAP = FMAP-LOG(1.d0+EXP(-S))
             SIGMA = MPRIOR(IV)%SDEV
             XBAR = MPRIOR(IV)%MEAN
             S = (EX-XBAR)/SIGMA
             IF (S.LT.-1d3) THEN
                FMAP = FMAP+S
             ELSE
                FMAP = FMAP-LOG(1.d0+EXP(-S))
             END IF
c<<< [MOD M010]
          END SELECT
        END
C     
C -----------------------------------------------------------------------------
C       Taking info account user supplied priors on masses in prior ratio
C -----------------------------------------------------------------------------
C

        SUBROUTINE USER_PRIOR_RATIO(IV,RAPQ,EX,EXTRY)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    IV              ! # of variable
        REAL*8 ::       RAPQ,           ! Prior ratio
     &                  X,XTRY,         ! ln(mass) & ln(mass_try)
     &                  EX,EXTRY,       ! masses,
     &                  XBAR,SIGMA,      ! Mean and standard deviation
     &                  S,ST            ! Auxiliary variables

        SELECT CASE (MPRIOR(IV)%TYP)
           CASE(0)
c>>> [MOD M010] B13 : type 0, prior en 1/m : rapport m/m_try
c    AVANT :      X = LOG(EX)
c    AVANT :      XTRY = LOG(EXTRY)
c    AVANT :      EXTRY = EXP(XTRY)
c    AVANT :      RAPQ = X/XTRY ! log prior (default)
              RAPQ = EX/EXTRY ! log prior (default)
c<<< [MOD M010]
           CASE (1)                ! Normal (Gaussian) prior
             XBAR = MPRIOR(IV)%MEAN
             SIGMA = MPRIOR(IV)%SDEV
             S = (EX-XBAR)/SIGMA
             ST = (EXTRY-XBAR)/SIGMA
             RAPQ = EXP(0.5d0*(S*S-ST*ST))
           CASE (2)           ! Log-normal prior                    
             X = LOG(EX)
             XTRY = LOG(EXTRY)
             XBAR = MPRIOR(IV)%MEAN
             SIGMA = MPRIOR(IV)%SDEV
             S = (X-XBAR)/SIGMA
             ST = (XTRY-XBAR)/SIGMA
             RAPQ = EXP(0.5d0*(S*S-ST*ST))*EX/EXTRY
           CASE(3)      ! Linear
c>>> [MOD M010] B13 : type 3, les bornes lues sont appliquees
c    AVANT :      RAPQ = 1.d0
              IF ((EXTRY.LT.MPRIOR(IV)%BOUND(1)).OR.
     &            (EXTRY.GT.MPRIOR(IV)%BOUND(2))) THEN
                 RAPQ = 0.d0
              ELSE
                 RAPQ = 1.d0
              END IF
c<<< [MOD M010]
           CASE(4)               ! Fixed
             XBAR = MPRIOR(IV)%MEAN
             SIGMA = XBAR*1d-6
             S = (EX-XBAR)/SIGMA
             ST = (EXTRY-XBAR)/SIGMA
             RAPQ = EXP(0.5d0*(S*S-ST*ST))
           CASE(6)    ! Heaviside
             XBAR = MPRIOR(IV)%MEAN
             SIGMA = MPRIOR(IV)%SDEV
             S = (EX-XBAR)/SIGMA
             ST = (EXTRY-XBAR)/SIGMA
             IF (ST.LT.-1d3) THEN
                RAPQ = 0.d0
             ELSE                
c>>> [MOD M030] Heaviside : meme rapport, sans EXP(-S) infini quand le
c...  point de depart a une masse tres negative
c    AVANT :      RAPQ = (1.d0+EXP(-S))/(1.d0+EXP(-ST))
                RAPQ = EXP(MAX(-S,0.d0)+LOG(1.d0+EXP(-ABS(S)))
     &                -MAX(-ST,0.d0)-LOG(1.d0+EXP(-ABS(ST))))
c<<< [MOD M030]
             END IF
c             print*,'xb',iv,sngl(extry),
c     &             sngl(s),sngl(st),sngl(rapq)
c             if (xtry.ne.xtry) stop
          END SELECT
        END
              
C
C -----------------------------------------------------------------------------
C     Taking info account user supplied priors on masses into FMAP
C     FMAP = -2*ln(prior) (F(X), dF/DX,d2f/DX^2)
C -----------------------------------------------------------------------------
C

        SUBROUTINE FMAP_PRIOR(IV,EX,F,DF,D2F)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    IV
        REAL*8 ::       F,              ! Function to add into Map
     &                  X,EX,           ! ln(mass) & mass
     &                  DF,D2F,         ! dF/dX, d2F/dX^2
     &                  XBAR,SIGMA,     ! Mean and standard deviation
     &                  S,ES,FF         ! Auxiliary quantities

        SELECT CASE (MPRIOR(IV)%TYP)
          CASE (0)  ! Logarithmic prior (default) (~ 1/X)
             X = LOG(EX)
             F = 2.d0*X
             DF = 2.d0
             D2F = 0.
          CASE (1) ! Gaussian (Normal) prior  (~ exp(X^2/2))
             XBAR = MPRIOR(IV)%MEAN
             SIGMA = MPRIOR(IV)%SDEV
             S = (EX-XBAR)/SIGMA
             F = S*S
             DF = 2.d0*S*EX/SIGMA
             D2F = 2.d0*EX*(2.d0*EX-XBAR)/(SIGMA*SIGMA)
          CASE (2)              ! Log-normal prior (~ exp(-lnX^2/2)/X)
             X = LOG(EX)
             XBAR = MPRIOR(IV)%MEAN
             SIGMA = MPRIOR(IV)%SDEV
             S = (X-XBAR)/SIGMA
             F = S*S+2.d0*X
             DF = 2.d0*S/SIGMA+2.d0
             D2F = 2.d0/(SIGMA*SIGMA)
          CASE (3)               ! Linear prior (constant)
             F = 0.d0
             DF = 0.d0
             D2F = 0.d0
          CASE (4)      ! Fixed value (treated as steep gaussian 1d-6)
             XBAR = MPRIOR(IV)%MEAN
             SIGMA = 1.d-6*XBAR
             S = (EX-XBAR)/SIGMA
             F = S*S
             DF = 2.d0*S*EX/SIGMA
             D2F = 2.d0*EX*(2.d0*EX-XBAR)/(SIGMA*SIGMA)
          CASE(6)       ! Heaviside (1/(1+exp(-k*X)))
             SIGMA = MPRIOR(IV)%SDEV
             XBAR = MPRIOR(IV)%MEAN
             S = (EX-XBAR)/SIGMA
c>>> [MOD M030] Heaviside : memes formules, ecrites sans EXP(-S) infini
c...  pour une masse tres negative (S < -709 donnait F, DF et D2F infinis
c...  ou NaN). G = ES/(1+ES) = 1/(1+EXP(S)), H = 1-G.
c    AVANT :      ES = EXP(-S)
c    AVANT :      F = 2.d0*LOG(1.d0+ES)
c    AVANT :      FF = (1.d0+ES)*SIGMA
c    AVANT :      DF = -2.d0*EX*ES/FF
c    AVANT :      D2F = 2.d0*(EX-FF)*EX*ES/(FF*FF)
             F = 2.d0*(MAX(-S,0.d0)+LOG(1.d0+EXP(-ABS(S))))
             ES = 1.d0/(1.d0+EXP(S))
             FF = 1.d0-ES
             DF = -2.d0*EX*ES/SIGMA
             D2F = 2.d0*EX*ES*(EX*FF-SIGMA)/(SIGMA*SIGMA)
c<<< [MOD M030]
          END SELECT
        END

      
c>>> [MOD M017] F3 : nouvelle routine
C
C -----------------------------------------------------------------------------
C       Partial output file, to follow a run in real time
C -----------------------------------------------------------------------------
C
c...  Called at each Gelman-Rubin check. Keeps the recent positions of the
c...  chains (NPARTIAL per chain) and writes every TPARTIAL seconds (more
c...  if writing is long : at most 5% of the time is spent on it), in the
c...  same format as the final output file, xxx_partial.dat.gz (during
c...  inference, only if FPARTIAL of the models are new since last time) :
c...  the recent positions of the chains before inference (not converged),
c...  the models already retained after. xxx_partial.txt gives the status
c...  (LONG, inference flag, # of models, # of recent positions).
c...  Both files are removed at the end of the run.

        SUBROUTINE WRITE_PARTIAL(CHN,NMOD,LONG,INFER,FILES,FINAL)

        USE DATA

        IMPLICIT NONE

        CHARACTER*(*),DIMENSION(NFIL) :: FILES
        TYPE(CHAIN), DIMENSION(NCH) :: CHN
        INTEGER*4 ::    NMOD,        ! # of models
     &                  C,L,         ! Indexes
     &                  LOG_TO_INT   ! Conversion function
        INTEGER*8 ::    LONG,        ! Length of chains
     &                  TNOW,TEND,RATE ! Clock
        LOGICAL ::      INFER,       ! Inference flag
     &                  FINAL        ! True at the end => remove files
        REAL*8 ::       COMPUTE_MAP  ! Function => MAP
        CHARACTER*512 :: BASE        ! Root of file names
c<<< [MOD M017]
c>>> [MOD M060] C3 : fichiers retires et renommes sans le shell
c    AVANT :        CHARACTER*1600 :: LINE       ! Command line
        INTEGER*4 ::    K,           ! Index of the file to remove
     &                  IOS          ! I/O status
        CHARACTER*20, DIMENSION(4), PARAMETER :: SUFX = ! Partial files
     &       (/ '_partial.dat.gz     ','_partial_tmp.dat    ',
     &          '_partial_tmp.dat.gz ','_partial.txt        ' /)
c<<< [MOD M060]
c>>> [MOD M017] (suite)
        REAL*8, DIMENSION(:,:), ALLOCATABLE :: PTMP ! For swapping
        REAL*8, DIMENSION(:,:), ALLOCATABLE, SAVE :: PREC ! Recent pos.
        INTEGER*4, SAVE :: IREC = 0  ! Last stored position
        INTEGER*4, SAVE :: NREC = 0  ! # of stored positions
        INTEGER*4, SAVE :: NSEEN = 0 ! # of filled slots of PSAV
        INTEGER*8, SAVE :: TLAST = -1_8 ! Clock at last writing
        REAL*8, SAVE :: WAIT = TPARTIAL ! Time between writings (s)
        INTEGER*8, SAVE :: NHLAST = 0_8 ! NHARV at last writing
c<<< [MOD M017]
c>>> [MOD P002] Chi2 du modele garde
        REAL*8 ::       CHI2V        ! Chi2 of the stored model
c<<< [MOD P002]
c>>> [MOD M074] Traces des chaines : a chaque controle, les positions
c    des chaines ; les NTRACE0 premiers controles en entier, puis tout le
c    run en au plus KTRACE points par chaine (un controle sur STEP ; plein,
c    un point sur deux est garde et STEP double). Ecrites avec le fichier
c    provisoire et a la fin dans traces.dat.gz (dossier des resultats),
c    meme format que les resultats (disposition dans TRHEAD). Un run
c    continue recommence ses traces.
        REAL*8, DIMENSION(:,:,:), ALLOCATABLE, SAVE :: T0,TK ! Traces
        INTEGER*4, SAVE :: NCHK = 0  ! # of checks since start
        INTEGER*4, SAVE :: NK = 0    ! # of points in TK
        INTEGER*4, SAVE :: STEP = 1  ! Checks between points of TK
        INTEGER*4, SAVE :: CHARV = 0 ! Check at which inference began
        INTEGER*4 ::    I0           ! First of the last positions
c<<< [MOD M074]
c>>> [MOD M075] Reserve remise a zero : le provisoire l'oublie
        INTEGER*4, SAVE :: NMLAST = 0 ! NMOD at the last call
c<<< [MOD M075]
c>>> [MOD M017] (suite)

        L = LEN_TRIM(FILES(1))
        BASE = FILES(1)(1:L)
        IF (L.GT.4) THEN
           IF (FILES(1)(L-3:L).EQ.'.dat') BASE = FILES(1)(1:L-4)
        END IF

        IF (FINAL) THEN
c<<< [MOD M017]
c>>> [MOD M074] Traces completes a la fin
           IF (NCHK.GT.0) CALL WRITE_TRACES
           IF (ALLOCATED(T0)) DEALLOCATE(T0)
           IF (ALLOCATED(TK)) DEALLOCATE(TK)
c<<< [MOD M074]
c>>> [MOD M060] C3 : chaque fichier retire par CLOSE(STATUS='DELETE'),
c    sans passer son nom au shell (un nom avec une espace effacait un
c    autre fichier)
c    AVANT :           LINE = 'rm -f '//TRIM(BASE)//'_partial.dat.gz '
c    AVANT :     &                    //TRIM(BASE)//'_partial_tmp.dat* '
c    AVANT :     &                    //TRIM(BASE)//'_partial.txt'
c    AVANT :           CALL SYSTEM(LINE)
           DO K = 1,4
              OPEN(15,FILE=TRIM(BASE)//TRIM(SUFX(K)),STATUS='OLD',
     &             IOSTAT=IOS)
              IF (IOS.EQ.0) CLOSE(15,STATUS='DELETE')
           END DO
c<<< [MOD M060]
c>>> [MOD M017] (suite)
           IF (ALLOCATED(PREC)) DEALLOCATE(PREC)
           RETURN
        END IF

c...  Store the current positions (circular buffer)

        IF (.NOT.ALLOCATED(PREC)) ALLOCATE(PREC(NPAR+2,NCH*NPARTIAL))
        DO C = 1,NCH
           IREC = MOD(IREC,NCH*NPARTIAL)+1
           PREC(1:NPAR,IREC) = CHN(C)%P
c<<< [MOD M017]
c>>> [MOD P002] Chi2 du modele, parametres lineaires tires (voir
c    GELMAN_RUBIN)
c    AVANT :            PREC(NPAR+1,IREC) = CHN(C)%CHI2
c    AVANT :            PREC(NPAR+2,IREC) = COMPUTE_MAP(CHN(C)%P,CHN(C)%CHI2)
           CHI2V = CHN(C)%CHI2
           IF (LININT) CALL CHI2SEUL(CHN(C)%P,CHI2V)
           PREC(NPAR+1,IREC) = CHI2V
           PREC(NPAR+2,IREC) = COMPUTE_MAP(CHN(C)%P,CHI2V)
c<<< [MOD P002]
c>>> [MOD M017] (suite)
        END DO
        NREC = MIN(NREC+NCH,NCH*NPARTIAL)
c<<< [MOD M017]
c>>> [MOD M075] La reserve repart de zero a la convergence (M015) et
c    quand son ESS est trop faible (M019) : le provisoire n'ecrit plus
c    que les modeles gardes depuis, et des la prochaine ecriture
        IF (NMOD.LT.NMLAST) THEN
           NSEEN = 0
           NHLAST = 0_8
        END IF
        NMLAST = NMOD
c<<< [MOD M075]
c>>> [MOD M074] Traces ; fichier provisoire des resultats seulement
c    pendant l'inference (avant, les traces le remplacent), au moins TMINW
c    secondes entre deux ecritures au lieu de TPARTIAL
c    AVANT :c...  Write every WAIT seconds (TPARTIAL, or 20 times the writing time)
c    AVANT :
c    AVANT :        CALL SYSTEM_CLOCK(TNOW,RATE)
c    AVANT :        IF (TLAST.LT.0_8) TLAST = TNOW
c    AVANT :        IF (DBLE(TNOW-TLAST).LT.WAIT*DBLE(RATE)) RETURN
c    AVANT :        NSEEN = MAX(NSEEN,NMOD)
c    AVANT :        IF (INFER.AND.(NSEEN.GT.0)) THEN
c    AVANT :c...  During inference, rewrite only if FPARTIAL of the models are new
c    AVANT :           IF ((NHLAST.EQ.0_8).OR.
c    AVANT :     &         (DBLE(NHARV-NHLAST).GE.FPARTIAL*DBLE(NMAX))) THEN
c    AVANT :              CALL WRITE_ONE(NSEEN)      ! Models already retained
c    AVANT :              NHLAST = NHARV
c    AVANT :           END IF
c    AVANT :        ELSE
c    AVANT :           CALL MOVE_ALLOC(PSAV,PTMP)    ! Recent positions => PSAV
c    AVANT :           CALL MOVE_ALLOC(PREC,PSAV)
c    AVANT :           CALL WRITE_ONE(NREC)
c    AVANT :           CALL MOVE_ALLOC(PSAV,PREC)
c    AVANT :           CALL MOVE_ALLOC(PTMP,PSAV)
c    AVANT :        END IF

c...  Traces : the last positions of the chains (the last NCH of PREC)
        IF (.NOT.ALLOCATED(T0)) THEN
           ALLOCATE(T0(NPAR+2,NCH,NTRACE0))
           ALLOCATE(TK(NPAR+2,NCH,KTRACE))
        END IF
        I0 = IREC-NCH+1
        NCHK = NCHK+1
        IF (INFER.AND.(CHARV.EQ.0)) CHARV = NCHK
        IF (NCHK.LE.NTRACE0) THEN
           T0(:,:,NCHK) = PREC(:,I0:IREC)
        ELSE IF (MOD(NCHK-NTRACE0,STEP).EQ.0) THEN
           IF (NK.EQ.KTRACE) THEN      ! Full : one point out of two
              TK(:,:,1:KTRACE/2) = TK(:,:,2:KTRACE:2)
              NK = KTRACE/2
              STEP = 2*STEP
           END IF
           IF (MOD(NCHK-NTRACE0,STEP).EQ.0) THEN
              NK = NK+1
              TK(:,:,NK) = PREC(:,I0:IREC)
           END IF
        END IF

c...  Write every WAIT seconds (TMINW, or 20 times the writing time)

        CALL SYSTEM_CLOCK(TNOW,RATE)
        IF (TLAST.LT.0_8) THEN
           TLAST = TNOW
           WAIT = TMINW
        END IF
        IF (DBLE(TNOW-TLAST).LT.WAIT*DBLE(RATE)) RETURN
        NSEEN = MAX(NSEEN,NMOD)
        IF (INFER.AND.(NSEEN.GT.0)) THEN
c...  During inference, rewrite only if FPARTIAL of the models are new
           IF ((NHLAST.EQ.0_8).OR.
     &         (DBLE(NHARV-NHLAST).GE.FPARTIAL*DBLE(NMAX))) THEN
              CALL WRITE_ONE(NSEEN)      ! Models already retained
              NHLAST = NHARV
           END IF
        END IF
        CALL WRITE_TRACES
c<<< [MOD M074]
c>>> [MOD M073] Etat dans xxx_partial.txt retire : rien ne le lisait,
c    status.json d'oracle run dit la meme chose. Encore efface a la fin
c    (liste SUFX), pour un run d'avant continue.
c    AVANT :        OPEN(15,FILE=TRIM(BASE)//'_partial.txt',STATUS='UNKNOWN')
c    AVANT :        WRITE(15,*)LONG,LOG_TO_INT(INFER),NMOD,NREC
c    AVANT :        CLOSE(15)
c<<< [MOD M073]
c>>> [MOD M074] Au moins TMINW secondes, au plus 5 % du temps
c    AVANT :        CALL SYSTEM_CLOCK(TEND,RATE)
c    AVANT :        WAIT = MAX(TPARTIAL,20.d0*DBLE(TEND-TNOW)/DBLE(RATE))
c    AVANT :        TLAST = TEND
        CALL SYSTEM_CLOCK(TEND,RATE)
        WAIT = MAX(TMINW,20.d0*DBLE(TEND-TNOW)/DBLE(RATE))
        TLAST = TEND
c<<< [MOD M074]
c>>> [MOD M017] (suite)

        CONTAINS

        SUBROUTINE WRITE_ONE(N)

          IMPLICIT NONE

          INTEGER*4 :: N          ! # of solutions to write

c...  Written under a temporary name then renamed : a reader never
c...  sees a file being written
          IF (RADVEL) THEN
             CALL WRITE_DISTRIB(N,TRIM(BASE)//'_partial_tmp.dat')
          ELSE
             CALL WRITE_DISTRIB_DOUBLING(N,
     &                              TRIM(BASE)//'_partial_tmp.dat')
          END IF
c<<< [MOD M017]
c>>> [MOD M060] C3 : renommage par RENAME (rename(2), atomique), sans
c    passer les noms au shell
c    AVANT :          LINE = 'mv -f '//TRIM(BASE)//'_partial_tmp.dat.gz '
c    AVANT :     &                   //TRIM(BASE)//'_partial.dat.gz'
c    AVANT :          CALL SYSTEM(LINE)
          CALL RENAME(TRIM(BASE)//'_partial_tmp.dat.gz',
     &                TRIM(BASE)//'_partial.dat.gz')
c<<< [MOD M060]
c>>> [MOD M017] (suite)

          END SUBROUTINE WRITE_ONE
c<<< [MOD M017]
c>>> [MOD M074] Ecriture des traces : chaine apres chaine, les premiers
c    controles puis les suivants, dans traces.dat.gz du dossier des
c    resultats (nom provisoire puis RENAME, comme WRITE_ONE)

        SUBROUTINE WRITE_TRACES

          IMPLICIT NONE

          REAL*8, DIMENSION(:,:), ALLOCATABLE :: PTR ! Traces, in order
          INTEGER*4 :: N0,NT,J,K  ! # of first checks, # of points, Indexes
          CHARACTER*512 :: DIR    ! Directory of the results

          N0 = MIN(NCHK,NTRACE0)
          NT = N0+NK
          ALLOCATE(PTR(NPAR+2,NCH*NT))
          J = 0
          DO C = 1,NCH
             DO K = 1,N0
                J = J+1
                PTR(:,J) = T0(:,C,K)
             END DO
             DO K = 1,NK
                J = J+1
                PTR(:,J) = TK(:,C,K)
             END DO
          END DO
          K = INDEX(BASE,'/',BACK=.TRUE.)
          DIR = ''
          IF (K.GT.0) DIR = BASE(1:K)
c...  Points per chain, first checks in full, step after, sweeps per
c...  check (NGROUP), check at which inference began (0 : not yet)
          TRHEAD = (/ NT,N0,STEP,100,CHARV /)
          CALL MOVE_ALLOC(PSAV,PTMP)     ! Traces => PSAV
          CALL MOVE_ALLOC(PTR,PSAV)
          CALL WRITE_DISTRIB(NCH*NT,TRIM(DIR)//'traces_tmp.dat')
          CALL MOVE_ALLOC(PSAV,PTR)
          CALL MOVE_ALLOC(PTMP,PSAV)
          TRHEAD = 0
          DEALLOCATE(PTR)
          CALL RENAME(TRIM(DIR)//'traces_tmp.dat.gz',
     &                TRIM(DIR)//'traces.dat.gz')

          END SUBROUTINE WRITE_TRACES
c<<< [MOD M074]
c>>> [MOD M017] (suite)

        END
c<<< [MOD M017]
c>>> [MOD M019] ESS de la reserve, a la fin du second remplissage
C     
C -----------------------------------------------------------------------------
C       Effective sample size of the reserve (batch means)
C -----------------------------------------------------------------------------
C
        SUBROUTINE ESS_RESERVE(PROBINFER,NMOD)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    NMOD         ! # of models
        REAL*8 ::       PROBINFER    ! Probability of retaining a model
        INTEGER*4 ::    C,I,J,IU,    ! Indexes
     &                  NB,          ! Batch size
     &                  NA,          ! # of batches
     &                  N            ! # of values used per chain
        REAL*8 ::       X(NINFER),   ! Successive values in one chain
     &                  XM,S2,       ! Mean & variance in one chain
     &                  BM,VBM,      ! Batch mean & variance of those
     &                  TAU,         ! Integrated autocorrelation time
     &                  ESS,         ! ESS of one parameter
     &                  ESSM         ! Minimum ESS over parameters
c<<< [MOD M019]
c>>> [MOD M070] B41 : position repliee
        REAL*8 ::       PF(NPAR)     ! Model, mirror removed
c<<< [MOD M070]
c>>> [MOD M019] (suite)

c...  Slot (J-1)*NCH+C holds the J-th model kept from chain C (refill
c...  done in order). ESS = sum over chains of N/TAU, TAU = NB*VBM/S2.
c...  A chain that does not move counts for 1.

        NB = INT(SQRT(DBLE(NINFER)))
        NA = NINFER/NB
        N = NA*NB
        ESSM = HUGE(1.d0)
        DO IU = 1,NPAR
           ESS = 0.d0
           DO C = 1,NCH
              DO J = 1,N
c<<< [MOD M019]
c>>> [MOD M070] B41 : ESS sur les modeles replies, comme Gelman-Rubin
c    AVANT :                 X(J) = PSAV(IU,(J-1)*NCH+C)
                 CALL MIRROR_FOLD(PSAV(1:NPAR,(J-1)*NCH+C),
     &                            PSTART(1:NPAR),PF)
                 X(J) = PF(IU)
c<<< [MOD M070]
c>>> [MOD M019] (suite)
              END DO
              XM = SUM(X(1:N))/N
              S2 = SUM((X(1:N)-XM)**2)/(N-1)
              VBM = 0.d0
              DO I = 1,NA
                 BM = SUM(X((I-1)*NB+1:I*NB))/NB
                 VBM = VBM+(BM-XM)**2
              END DO
              VBM = VBM/(NA-1)
              IF (S2.GT.0.d0) THEN
                 TAU = MAX(NB*VBM/S2,1.d0)
              ELSE
                 TAU = DBLE(N)
              END IF
              ESS = ESS+N/TAU
           END DO
           WRITE(SD,*)iu,'ess',sngl(ess)
           ESSM = MIN(ESSM,ESS)
        END DO

c...  Too low : sampling probability lowered (aiming at twice ESSMIN),
c...  below MINPROB if needed, and reserve refilled. Accepted with a
c...  warning if already at PESSMIN (chains that hardly move).

        IF (ESSM.GE.ESSMIN) THEN
           WRITE(SD,*)'Effective sample size ok : ',sngl(essm)
        ELSE IF (PROBINFER.LE.PESSMIN) THEN
           WRITE(SD,*)'Warning : effective sample size ',sngl(essm),
     &          ' below ',sngl(essmin),', minimal sampling probability'
        ELSE
           PROBINFER = MAX(MIN(PROBINFER,1.d0)*ESSM/(2.d0*ESSMIN),
     &          PESSMIN)
           NMOD = 0
           WRITE(SD,*)'Effective sample size ',sngl(essm),
     &          ' too low, models refilled, sampling probability = ',
     &          probinfer
        END IF

        END
c<<< [MOD M019]
c>>> [MOD M070] B41 : nouvelle routine
C
C -----------------------------------------------------------------------------
C       Mirror of the cartesian orbits without radial velocities :
C       (z,vz) -> (-z,-vz), i.e. (Omega,omega)+180 deg, changes neither
C       the model nor the prior. PF = image of P on the side of PREF, for
C       the statistics only (folding the chain itself would break the
C       detailed balance, the directions are not mirrored). Side : sign
C       of z*z0+tau^2*vz*vz0, tau = r0/v0 of the orbit in PREF.
C -----------------------------------------------------------------------------
C
        SUBROUTINE MIRROR_FOLD(P,PREF,PF)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    I,           ! Orbit index
     &                  K            ! Shift in the parameters
        REAL*8 ::       P(NPAR),     ! Parameters
     &                  PREF(NPAR),  ! Reference parameters (start)
     &                  PF(NPAR),    ! Parameters, mirror removed
     &                  TAU2,        ! (r0/v0)^2
     &                  S            ! Side with respect to PREF

        PF = P
        IF (RADVEL) RETURN
        DO I = 1,NPLA
           IF ((PTYP(I).EQ.40).OR.(PTYP(I).EQ.50)) THEN
              K = NEL*(I-1)
              TAU2 = SUM(PREF(K+1:K+3)**2)/SUM(PREF(K+4:K+6)**2)
              S = P(K+3)*PREF(K+3)+TAU2*P(K+6)*PREF(K+6)
              IF (S.LT.0.d0) THEN
                 PF(K+3) = -P(K+3)
                 PF(K+6) = -P(K+6)
              END IF
           END IF
        END DO

        END
c<<< [MOD M070]
