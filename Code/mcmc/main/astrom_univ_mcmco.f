c 10h30 v3/3
        MODULE DATA
        
        PUBLIC
        
        INCLUDE '../sub/commons.f'

        END MODULE DATA

c-------------------------------------------------------------------------
       
        PROGRAM ASTROM_UNIV_MCMCO

        USE DATA

        IMPLICIT NONE

        INTEGER*4        I,DKAL,mm,yy,
     &       NMOD               ! Nombre de modeles
        REAL*8, DIMENSION(:), ALLOCATABLE :: P ! Parameters
        REAL*8, DIMENSION(:,:), ALLOCATABLE :: COV ! Covariance matrix
	REAL*8 ::
     &       CHI2,FMAP,         ! CHI2
     &       UP,                ! 1/period
     &       MASS,              ! Dynamical mass
     &       COMPUTE_MAP,       ! Function to compute MAP
     &       SI2,               ! sin(i/2)
     &       M0,                ! Anomalie moyenne de reference
     &       HH2,               ! -2xEnergie = alpha de kepu
     &       S,                 ! niversal variable
     &       C0,SC1,S2C2,S3C3   ! Fonctions de Stumpff

        CHARACTER*80 ::  LIG
c>>> [MOD M020] B18 : noms de fichiers longs (au-dela de 80 caracteres)
c    AVANT :         CHARACTER*80, DIMENSION(NFIL) :: FILES ! #1 = output, #2 = dump,
        CHARACTER*512, DIMENSION(NFIL) :: FILES ! #1 = output, #2 = dump,
c                                                #3 = data
c<<< [MOD M020]
        INTEGER*4 ::         CNEW
c>>> [MOD G016] C8 : jitter initial des VR donne par l'utilisateur
        REAL*8 ::            SJV0
c<<< [MOD G016]
        LOGICAL ::          OK,NEW
c>>> [MOD G018] Parallaxe libre : indice (fonction)
        INTEGER*4 ::        IPLX
c<<< [MOD G018]
c>>> [MOD M011] Lambda : position a T0 dans la base propre
        REAL*8 ::           RX,RY,RR,CL,SL
c<<< [MOD M011]
c>>> [MOD P003] Parametrisations polaires
        REAL*8 ::           SIGP,       ! Mass inside the orbit
     &                      INC,OMW,OMG,OMN ! i, w+O, omega, Omega
        CHARACTER*80 ::     ENV         ! ORACLE_PTYP
        INTEGER*4 ::        LENV,IOS
        LOGICAL ::          PTYP_POLAIRE ! Polar type (function)
c<<< [MOD P003]
c>>> [MOD P009] Types donnes : nom de chaque orbite ; -1 = orbite
c    laissee au choix automatique
        CHARACTER*16 ::     PTYP_NOM    ! Name of a type (function)
        INTEGER*4, DIMENSION(:), ALLOCATABLE :: PTYPD ! Types given
c<<< [MOD P009]

        METHOD = 2
        CALL INIT_SIMU(CNEW,NMOD,FILES,NEW)
c>>> [MOD M029] B14 : graine tiree (ou donnee par ORACLE_SEED) et ecrite
        CALL INIT_SEED()
c<<< [MOD M029]
c>>> [MOD M068] Loi a priori des orbites non liees : ORACLE_FLYBY_EPS,
c    ORACLE_FLYBY_SIGMA (flyby.f)
        CALL INIT_FLYBY()
c<<< [MOD M068]
        
        IF (CNEW.EQ.5) THEN
           CALL SIMUL_DATA(1,FILES)
           CALL UTIL_EXIT()
           STOP
        END IF       

        ALLOCATE(P(NPAR))
        ALLOCATE(COV(NPAR,NPAR))  
       
        CALL INIT_DATA(NPAR,P,COV,FILES,NEW)

        IF (NEW) THEN           
           COV = 0.d0
c>>> [MOD G016] C8 : jitter initial garde avant le premier passage du
c    L-M (MRQELEMENTS relit ensuite la case du jitter, qui contient
c    alors le premier parametre Gaia, ou la masse) ; 0 -> SIGV0
           SJV0 = STAR%SIGJV
           IF (SJV0.LE.0.d0) SJV0 = SIGV0
c<<< [MOD G016]
           IF ((CNEW.EQ.2).OR.(CNEW.EQ.4)) THEN
              IF (ISDATA(2).AND.(JITNUM.EQ.1)) THEN 
c...  If RV & jitter, first perform a L-M fit with no Jitter
c>>> [MOD G013] Gaia : jitter Gaia fige aussi pendant ce premier passage
c    (G005 le figeait seulement au passage suivant)
                 FREEJW = .FALSE.
c<<< [MOD G013]
                 CALL MRQMIN(NPAR-1,P,COV,CHI2,FMAP)
c>>> [MOD G013]
                 FREEJW = .TRUE.
c<<< [MOD G013]
                 WRITE(SD,*)'Chi2+Fmap =',SNGL(CHI2),
     &             'Chi2 =',SNGL(CHI2-FMAP),
     &             'Fmap =',SNGL(FMAP)         
                 CALL MRQELEMENTS(P,COV)
                 WRITE(SD,*)'q',sngl(pla(1:npla)%q)
                 WRITE(SD,*)'exc',sngl(pla(1:npla)%exc)
                 WRITE(SD,*)'i',sngl(pla(1:npla)%inc)
                 WRITE(SD,*)'tp',sngl(pla(1:npla)%tp)
c...  Then use the result of the first L-M fit as starting point for
c..   a new fit including jitter                 
c>>> [MOD G002] Gaia : les parametres apres V0 avancent d'une place
c    AVANT :                  P(NPAR) = P(NPAR-1)
                 P(NEL*NPLA+3:NPAR) = P(NEL*NPLA+2:NPAR-1)
c<<< [MOD G002]
c>>> [MOD G016] C8 : depart du second passage au jitter donne
c    AVANT :                  P(NEL*NPLA+2) = LOG(STAR%SIGJV)
                 P(NEL*NPLA+2) = LOG(SJV0)
c<<< [MOD G016]
              END IF
c>>> [MOD G005] Gaia : premier passage avec le jitter Gaia fige, comme
c    le premier passage sans jitter des vitesses ci-dessus
              IF (ISDATA(4).AND.(JITWNUM.EQ.1)) THEN
                 FREEJW = .FALSE.
                 CALL MRQMIN(NPAR,P,COV,CHI2,FMAP)
                 FREEJW = .TRUE.
              END IF
c<<< [MOD G005]
              CALL MRQMIN(NPAR,P,COV,CHI2,FMAP)
              WRITE(SD,*)'Chi2+Fmap =',SNGL(CHI2),
     &             'Chi2 =',SNGL(CHI2-FMAP),
     &             'Fmap =',SNGL(FMAP)         
           END IF
c>>> [MOD G016] C8 : choix 3 (sans L-M) : P est encore range comme
c    pour le premier passage ; remis en place (bloc Gaia et masse
c    avancent d'une case), jitter des VR au jitter donne
           IF ((CNEW.EQ.3).AND.ISDATA(2).AND.(JITNUM.EQ.1)) THEN
              P(NEL*NPLA+3:NPAR) = P(NEL*NPLA+2:NPAR-1)
              P(NEL*NPLA+2) = LOG(SJV0)
           END IF
c<<< [MOD G016]

           CALL MRQELEMENTS(P,COV)

c>>> [MOD P003] Type de parametrisation de chaque orbite donne par
c    ORACLE_PTYP (liste, une valeur par orbite ; 0 par defaut), en
c    attendant le choix automatique (P005)
           ENV = ' '
           CALL GET_ENVIRONMENT_VARIABLE('ORACLE_PTYP',ENV,LENV,IOS)
           IF ((IOS.EQ.0).AND.(LEN_TRIM(ENV).GT.0)) THEN
              READ(ENV,*,IOSTAT=IOS)PTYP(1:NPLA)
              IF (IOS.NE.0) THEN
                 WRITE(SD,*)'Error : ORACLE_PTYP needs one type',
     &                      ' per orbit'
                 STOP 1
              END IF
c<<< [MOD P003]
c>>> [MOD P009] Types donnes (fichier d'entree, ORACLE_PTYP) : nom de
c    chaque orbite ecrit comme par CHOIX_PTYP (lu par oracle run) ;
c    orbite non liee au depart : type polaire impossible, type 0 avec
c    un avertissement. Type -1 : orbite laissee au choix automatique
c    (CHOIX_PTYP pour toutes, puis les types donnes remis)
c    AVANT :              WRITE(SD,*)'Parametrisation types :',
c    AVANT :     &             PTYP(1:NPLA)
              ALLOCATE(PTYPD(NPLA))
              PTYPD = PTYP(1:NPLA)
              IF (ANY(PTYPD.LT.0)) CALL CHOIX_PTYP()
              DO I = 1,NPLA
                 IF (PTYPD(I).LT.0) CYCLE
                 PTYP(I) = PTYPD(I)
                 IF ((PLA(I)%EXC.GE.1.d0).AND.(PTYP(I).NE.0)
     &                .AND.(PTYP(I).NE.40).AND.(PTYP(I).NE.50)) THEN
                    WRITE(SD,*)'Warning : orbit',I,' unbound at the',
     &                   ' start, former parametrisation kept'
                    PTYP(I) = 0
                 END IF
                 WRITE(SD,*)'Orbit',I,' : parametrisation ',
     &                TRIM(PTYP_NOM(PTYP(I))),' (type',PTYP(I),')'
              END DO
              DEALLOCATE(PTYPD)
c<<< [MOD P009]
c>>> [MOD P005] Sans ORACLE_PTYP : choix automatique, orbite par orbite
           ELSE
              CALL CHOIX_PTYP()
c<<< [MOD P005]
c>>> [MOD P003] (suite)
           END IF
c<<< [MOD P003]
           DO I = 1,NPLA
              DKAL = NEL*(I-1)
c>>> [MOD P003] Parametrisations polaires : elements du L-M ->
c    parametres du MCMC (ORB_PARAM). SIGP = masse a l'interieur de
c    l'orbite I (etoile et compagnons interieurs)
c    AVANT :               IF (PTYP(I).NE.0) CALL PARAM_ABSENTE(I)
              SIGP = STAR%MASS
              IF (I.GT.1) SIGP = (DPI/PLA(I-1)%PER)**2*PLA(I-1)%Q**3
              IF (PTYP(I).NE.0) THEN
                 IF (.NOT.PTYP_POLAIRE(PTYP(I))) CALL PARAM_ABSENTE(I)
                 MASS = (DPI/PLA(I)%PER)**2*PLA(I)%Q**3
                 INC = 2.d0*ATAN(PLA(I)%TI)
                 OMW = ATAN2(PLA(I)%SW,PLA(I)%CW)
                 IF (RADVEL) THEN
                    OMN = ATAN2(PLA(I)%SO,PLA(I)%CO)
                    OMG = OMW-OMN
                 ELSE
                    OMG = 0.5d0*(OMW+ATAN2(PLA(I)%SP,PLA(I)%CP))
                    OMN = OMW-OMG
                 END IF
                 CALL ORB_PARAM(PTYP(I),PLA(I)%Q,PLA(I)%EXC,INC,OMG,
     &                OMN,STAR%T0-PLA(I)%TP,MASS,SIGP,
     &                PSTART(DKAL+1:DKAL+NEL),OK)
c<<< [MOD P003]
c>>> [MOD P005] Depart impossible dans ce type : on previent et l'orbite
c    garde la parametrisation d'avant (type 0), au lieu d'arreter
c    AVANT :                  IF (.NOT.OK) THEN
c    AVANT :                     WRITE(SD,*)'Error : orbit',I,' cannot start in',
c    AVANT :      &                   ' parametrisation',PTYP(I),' (e >= 1, or',
c    AVANT :      &                   ' companion mass <= 0 with EA).'
c    AVANT :                     STOP 1
c    AVANT :                  END IF
c    AVANT :                  CYCLE
                 IF (OK) CYCLE
                 WRITE(SD,*)'Warning : orbit',I,' cannot start in',
     &                ' parametrisation',PTYP(I),' (e >= 1, or',
     &                ' companion mass <= 0 with EA) : former',
     &                ' parametrisation kept'
                 PTYP(I) = 0
c<<< [MOD P005]
c>>> [MOD P003] (suite)
              END IF
c<<< [MOD P003]
              UP = 1.d0/PLA(I)%PER
              SI2 = PLA(I)%TI/SQRT(1.d0+PLA(I)%TI*PLA(I)%TI) ! sin(i/2) 
              PSTART(DKAL+2) = PLA(I)%EXC*PLA(I)%CW ! Par 2 = e*cos(w)
              PSTART(DKAL+3) = PLA(I)%EXC*PLA(I)%SW ! Par 3 = e*sin(w)
              IF (RADVEL) THEN
                 PSTART(DKAL+4) = SI2*PLA(I)%CO ! Par 4 = sin(i/2)*cos(O)
                 PSTART(DKAL+5) = SI2*PLA(I)%SO ! Par 5 = sin(i/2)*sin(O)
              ELSE
                 PSTART(DKAL+4) = SI2*PLA(I)%CP ! Par 4 = sin(i/2)*cos(phi)
                 PSTART(DKAL+5) = SI2*PLA(I)%SP ! Par 5 = sin(i/2)*sin(phi)
              END IF

c              MASS = (DPI*UP)**2*PLA(I)%Q**3
c              HH2 = -(PLA(I)%EXC-1.d0)*MASS/PLA(I)%Q
c...                                hh2 = -2xEnergie = alpha pour kepu          
c              M0 =  STAR%T0-P(DKAL+6)
c              CALL KEP_UNIV(M0,PLA(I)%Q,MASS,HH2,S,C0,SC1,S2C2,S3C3)
              PSTART(DKAL+1) = LOG(PLA(I)%Q)           ! Par 1 = ln(q)
c>>> [MOD M011] Lambda : Par 6,7 = (cos,sin)(lambda)/Pq, lambda = w+nu(T0)
c    AVANT :               PSTART(DKAL+6) = LOG(PLA(I)%PER)         ! Par 6 = ln(perq)
c    AVANT :               PSTART(DKAL+7) = P(DKAL+7) ! Par 7=f(E)*S=f(E)*univ.var@t=T0    
              MASS = (DPI*UP)**2*PLA(I)%Q**3
              HH2 = -(PLA(I)%EXC-1.d0)*MASS/PLA(I)%Q
              M0 = STAR%T0-PLA(I)%TP
              CALL KEP_UNIV(M0,PLA(I)%Q,MASS,HH2,S,C0,SC1,S2C2,S3C3)
              RX = PLA(I)%Q-MASS*S2C2
              RY = SQRT(PLA(I)%Q*MASS*(1.d0+PLA(I)%EXC))*SC1
              RR = SQRT(RX*RX+RY*RY)
              CL = (RX*PLA(I)%CW-RY*PLA(I)%SW)/RR
              SL = (RX*PLA(I)%SW+RY*PLA(I)%CW)/RR
              PSTART(DKAL+6) = CL*UP
              PSTART(DKAL+7) = SL*UP
c<<< [MOD M011]
           END DO
           IF (MULTIPLA) PSTART(NPAR) = LOG(STAR%MASS) ! Stellar mass
           IF (ISDATA(2)) THEN
              PSTART(NEL*NPLA+1) = STAR%V0 !  Offset velocity
              IF (JITNUM.EQ.1) PSTART(NEL*NPLA+2) = LOG(STAR%SIGJV) ! Jitter
           END IF
           
c>>> [MOD G002] Gaia : depart des parametres Gaia, orbites fixees
           IF (ISDATA(4)) THEN
              PSTART(NPAR-NGAIA:NPAR-1) = P(NPAR-NGAIA:NPAR-1)
              CALL GAIA_START(PSTART(1:NPAR))
           END IF
c<<< [MOD G002]
c>>> [MOD G018] Parallaxe libre : depart du MCMC a celle du L-M
           IF (PLXLIB) PSTART(IPLX(NPAR)) = P(IPLX(NPAR))
c<<< [MOD G018]
           CALL CHI2SEUL(PSTART(1:NPAR),CHI2)
c...  Store CHi2 and MAP in additional variables
           PSTART(NPAR+1) = CHI2
           PSTART(NPAR+2) = COMPUTE_MAP(PSTART(1:NPAR),CHI2)

           WRITE(SD,*)'chi2init = ',chi2,'map = ', pstart(npar+2)
           WRITE(SD,*)'q',sngl(pla(1:npla)%q)
           WRITE(SD,*)'exc',sngl(pla(1:npla)%exc)
           WRITE(SD,*)'i',sngl(pla(1:npla)%inc)
           WRITE(SD,*)'tp',sngl(pla(1:npla)%tp)
           IF (ISDATA(2).AND.(JITNUM.EQ.1))
     &                WRITE(SD,*)'jitter',sngl(star%sigjv/mps)
           WRITE(SD,*)'M*',sngl(STAR%mass/smas)
        END IF

        IF (CNEW.LT.4) THEN
          CALL MCMCP(NMOD,NEW,FILES)
          IF (RADVEL) THEN
             CALL WRITE_DISTRIB(NMOD,FILES(1))
          ELSE
             CALL WRITE_DISTRIB_DOUBLING(NMOD,FILES(1))
          END IF          
        ELSE
          CALL DISPLAY_SOLUTION()
c>>> [MOD G013] Gaia : parametres Gaia et leurs erreurs (L-M seul)
          IF (ISDATA(4)) CALL GAIA_DISPLAY(P,COV)
c<<< [MOD G013]
c>>> [MOD G018] Parallaxe libre et son erreur (L-M seul)
          IF (PLXLIB) CALL PLX_DISPLAY(P,COV)
c<<< [MOD G018]
        END IF
       
        CALL UTIL_EXIT()
        END
