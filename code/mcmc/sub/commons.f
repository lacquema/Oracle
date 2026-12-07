c
C...  Definition of constants and structures common to all versions of the code.
C...  To be included into the module 'DATA' in every version 

        INTEGER*4, PARAMETER :: NDATATYP = 4 ! # of data types
        INTEGER*4, PARAMETER :: NCH = 8 ! Nombre de chaines
c>>> [MOD M064] Nombre de modeles gardes reglable (ORACLE_NMODELS, lu
c    par INIT_NMODELS ; relu dans le dump) ; 50 000 par defaut
c    AVANT :        INTEGER*4, PARAMETER :: NINFER = 50000
c    AVANT :        INTEGER*4, PARAMETER :: NMAX = NINFER*NCH
        INTEGER*4 :: NINFER = 6250      ! Models kept per chain
        INTEGER*4 :: NMAX = 6250*NCH    ! Models kept (reserve)
c<<< [MOD M064]
        INTEGER*8, PARAMETER :: NDIAG = 500000_8
c>>> [MOD M024] Directions recalculees tot apres la chauffe
        INTEGER*8, PARAMETER :: NDIAG1 = 10001_8  ! 1st early recompute
        INTEGER*8, PARAMETER :: NDIAG2 = 100001_8 ! 2nd early recompute
c<<< [MOD M024]
        INTEGER*8, PARAMETER :: SD0 = 6
        INTEGER*8, PARAMETER :: SDL = 35
c>>> [MOD M073] logfile.dat seulement si SD = SDL (developpeurs)
c    AVANT :        INTEGER*4, PARAMETER :: SD = SD0   ! ou SD0
        INTEGER*4, PARAMETER :: SD = SD0   ! ou SDL : tout dans logfile.dat
c...  (developpeurs : oracle run et Follow ne voient alors plus rien)
c<<< [MOD M073]
        INTEGER*8, PARAMETER :: VERBFREQ = 100000_8  ! ou 1000_8
        INTEGER*8, PARAMETER :: WRITFREQ = 10000000_8
c>>> [MOD M017] F3 : fichier provisoire pour suivre le run
        INTEGER*4, PARAMETER :: NPARTIAL = 1000 ! Recent positions/chain
        REAL*8, PARAMETER :: TPARTIAL = 300.d0  ! Writing period (s)
        REAL*8, PARAMETER :: FPARTIAL = 0.05d0  ! Renewed fraction
        INTEGER*8 :: NHARV = 0_8 ! # of models harvested since start
c<<< [MOD M017]
c>>> [MOD M074] Traces des chaines (traces.dat.gz), ecritures plus
c    frequentes du fichier provisoire
        INTEGER*4, PARAMETER :: NTRACE0 = 100 ! First checks, in full
        INTEGER*4, PARAMETER :: KTRACE = 1000 ! Whole run, thinned
        REAL*8, PARAMETER :: TMINW = 10.d0    ! Min. time between writings (s)
        INTEGER*4 :: TRHEAD(5) = 0 ! Header of traces (0 : results)
c<<< [MOD M074]
        REAL*8, PARAMETER :: BETAMAX = 1.d10
        REAL*8, PARAMETER :: PI = 3.14159265358979323846d0     
        REAL*8, parameter :: AU = 1.495978707d8  ! (km)      
        REAL*8, PARAMETER :: DAY = 86400.d0
        REAL*8, PARAMETER :: YJD = 365.25636042d0 ! Sideral year
        REAL*8, PARAMETER :: YEAR = YJD*DAY       
        REAL*8, PARAMETER :: DR = 180.d0/PI
        REAL*8, PARAMETER :: DPI = 2.d0*PI
        REAL*8, PARAMETER :: LDPI = LOG(DPI)
        REAL*8, PARAMETER :: RCONV = 1.01d0
        REAL*8, PARAMETER :: KG = 0.01720209895d0 ! Gauss' constant
        REAL*8, PARAMETER :: KG2 = KG*KG   ! KG ~ 2*Pi/YJD
        REAL*8, PARAMETER :: SMAS = KG2 ! (mass unit)^(-1) = Solar mass
c...      Time Unit = day, length unit = ua, mass unit = 1/KG^2 Msun => G=1
        REAL*8, PARAMETER :: MPS = DAY/AU
c...  (Velocity unit)^(-1) = 1 km/s expressed in AU per DAY
        REAL*8, PARAMETER :: MJUP = SMAS/1047.355d0
        REAL*8, PARAMETER :: MTINY = 1d-6*MJUP
        REAL*8, PARAMETER :: MHUGE = 100.d0*SMAS
        REAL*8, PARAMETER :: TSCONV = 1d3
        REAL*8, PARAMETER :: RINF = 1.1d0
        REAL*8, PARAMETER :: TSINF = 1d2
        REAL*8, PARAMETER :: MINPROB = 1.d-1
c>>> [MOD M015] B12 : chauffe, dispersion des departs des chaines, et
c    reserve remplie a nouveau une fois la convergence atteinte
        INTEGER*8, PARAMETER :: NBURN = 1000_8 ! Burn-in (sweeps), no G-R
        REAL*8, PARAMETER :: KDISP = 2.d0 ! Start offsets, in units of BETA
        REAL*8, PARAMETER :: KREFILL = 1.d0 ! Refill time / time to conv.
        LOGICAL :: REFILL = .FALSE. ! True once refill has started
c<<< [MOD M015]
c>>> [MOD M019] arret sur l'ESS de la reserve au lieu de TS (TSCONV
c    n'est plus utilise). Seuil : Vehtari et al. 2021, Bayesian Anal.
c    16, 667 (R < 1,01 et ESS > 400). Moyennes de lots de taille
c    sqrt(n) : Flegal & Jones 2010, Ann. Stat. 38, 1034.
        REAL*8, PARAMETER :: ESSMIN = 400.d0 ! Min. effective sample size
        REAL*8, PARAMETER :: PESSMIN = 1.d-2 ! Min. prob. for ESS refill
c<<< [MOD M019]
c>>> [MOD G002] Gaia : parametres P(NPAR-NGAIA:NPAR-1), juste avant la masse
        INTEGER*4 :: NGAIA = 5 ! dRA*,dDec,muRA*,muDec,plx[,dnu][,lnj]
        REAL*8, PARAMETER :: YJUL = 365.25d0 ! Julian year (days)
c<<< [MOD G002]
c>>> [MOD G005] Gaia : jitter et terme de couleur en option
        INTEGER*4 :: JITWNUM = 0 ! 1 = Gaia jitter (last Gaia param.)
        INTEGER*4 :: COLNUM = 0  ! 1 = colour term (after plx)
        REAL*8 :: SIGJW = 0.d0   ! Initial Gaia jitter (mas)
        REAL*8, PARAMETER :: SIGJW0 = 0.01d0 ! Gaia jitter norm (mas)
        LOGICAL :: FREEJW = .TRUE. ! False : Gaia jitter frozen in L-M
c<<< [MOD G005]
c>>> [MOD G012] Gaia : fraction du flux (bande G) de chaque compagnon,
c    pour le photocentre (0 = compagnon sombre)
        REAL*8, DIMENSION(:), ALLOCATABLE :: GBETA ! F(i)/F(total)
c<<< [MOD G012]
c>>> [MOD G024] Gaia : fraction du flux libre, loi a priori gaussienne
c    (GBETA0 moyenne ou valeur fixee, GBSIG ecart-type, 0 = fixee) ;
c    les NBFREE fractions libres sont dans le bloc Gaia (gaia.f)
        REAL*8, DIMENSION(:), ALLOCATABLE :: GBETA0 ! Mean or fixed value
        REAL*8, DIMENSION(:), ALLOCATABLE :: GBSIG  ! Prior sigma (0 fixed)
        INTEGER*4, DIMENSION(:), ALLOCATABLE :: IBFREE ! Companions, free
        INTEGER*4 :: NBFREE = 0 ! # of free flux fractions
c<<< [MOD G024]
c>>> [MOD P001] Parametrisation du MCMC, orbite par orbite. 0 = celle
c    d'avant la serie P (seule ecrite pour l'instant) ; les autres types
c    arrivent avec P003 et P004
        INTEGER*4, DIMENSION(:), ALLOCATABLE :: PTYP ! Type per orbit
c<<< [MOD P001]
c>>> [MOD P002] Parametres lineaires integres dans le MCMC (V0, les 5 ou
c    6 parametres lineaires de Gaia) : drapeaux par parametre (LIN_INIT)
        LOGICAL :: LININT = .FALSE. ! True : linear parameters integrated
        LOGICAL, DIMENSION(:), ALLOCATABLE :: PLIN ! True if integrated
c<<< [MOD P002]
c>>> [MOD G018] Parallaxe libre sans Gaia : loi a priori gaussienne,
c    moyenne STAR%PARX, ecart-type SIGPLX (mas) ; parametre juste avant
c    la masse (dernier sans MULTIPLA), indice IPLX (plx.f)
        REAL*8 :: SIGPLX = 0.d0     ! Prior std of the parallax (mas)
        LOGICAL :: PLXLIB = .FALSE. ! True : free parallax without Gaia
c<<< [MOD G018]
c>>> [MOD G020] SIGPLX > 0 : loi a priori gaussienne, aussi sur la
c    parallaxe de Gaia ; SIGPLX < 0 : libre sans loi a priori (sans
c    Gaia, PLXLIB vrai) ; 0 : fixee, ou seulement mesuree par Gaia.
c    Fixee avec Gaia : loi a priori de largeur relative 1e-6
c<<< [MOD G020]
c>>> [MOD M068] Loi a priori des orbites non liees (flyby.f, lue par
c    INIT_FLYBY dans ORACLE_FLYBY_EPS et ORACLE_FLYBY_SIGMA)
        LOGICAL :: FLYON = .TRUE.   ! True : unbound orbits weighted
        REAL*8 :: FLYLNE = -9.210340371976184d0 ! ln(eps), eps = 1e-4
        REAL*8 :: FLYSIG = 1.1550966547198d-3 ! sigma (au/day), 2 km/s
c<<< [MOD M068]
c>>> [MOD M078] Termes de forme de la loi a priori dans le L-M : non
c    par defaut (ORACLE_LM_SHAPE = 1 pour les garder, lu par MRQMIN)
        LOGICAL :: LMSHAPE = .FALSE. ! True : shape priors in the L-M
c<<< [MOD M078]
        REAL*8, PARAMETER :: SIGV0 = 0.1d0*MPS ! Jitter norm = 0.1 km/s
        CHARACTER*80, PARAMETER :: LOGFILE = 'logfile.dat'
        INTEGER*4 :: FREQDUMP     ! Saving frequency
        REAL*8 :: EPS
        CHARACTER*1 :: CRR
        INTEGER*4, DIMENSION(NDATATYP) :: DATATYP ! Type data line
        LOGICAL, DIMENSION(NDATATYP) :: ISDATA ! types of data present
        LOGICAL :: RADVEL
        INTEGER*4 :: JITNUM     ! 1 if Jitter to be considered
        INTEGER*4, PARAMETER :: NFIL = 3 ! # of files
        INTEGER*4, PARAMETER :: NLIM = 3
        INTEGER*4, PARAMETER :: NEL = 7 ! # of elements to fit per planet
        
        TYPE CHAIN
          REAL*8, DIMENSION(:), ALLOCATABLE ::
     &       MOY,                ! Means of chain
     &       BETA,               ! Scaling vector
     &       P                   ! Parameters of last model            
          REAL*8, DIMENSION(:,:), ALLOCATABLE ::
     &       COV                 ! Covariance matrix
          REAL*8 :: CHI2         ! Chi2 of last model
        END TYPE CHAIN               

        TYPE PLANET
          INTEGER*4 :: NDATAS,NDATVR ! # of data of each kind 
          REAL*8, DIMENSION(:), ALLOCATABLE :: X,Y,TAS ! Astrometric data
          REAL*8, DIMENSION(:), ALLOCATABLE :: SIGX,SIGY,SIGXM2,SIGYM2,
     &                     SIGXM1,SIGYM1,RHOXY,UFAC ! Errors in ast. data
          REAL*8, DIMENSION(:), ALLOCATABLE ::
     &                      TVR,V,SIGV,SIGV2,SIGVM2 ! Pl. RV data
          REAL*8 ::  MU,DMU,        ! mass = m_i
     &               MUNIT,         ! Unit mass (Solar or Jovian)
     &               MDYN,DMDYN,    ! Dynamical mass = sum(m_j,j=0..i)
     &               A,DA,          ! Semi-major axis                    
     &               Q,DQ,          ! Periastron
     &               PER,DPER,      ! Period
     &               EXC,EXQ,DEXC,  ! Eccentricity
     &               INC,DINC,TI,   ! Inclination & tan(i/2)
     &               O,DOO,CO,SO,   ! Long. of ascending node
     &               OM,DOM,COM,SOM,! Arg. of periastron
     &               W,DW,CW,SW,    ! W = OM+O
     &               PHI,CP,SP,DPHI,! PHI = OM-O
     &               TP,DTP         ! Time of periastron      
        END TYPE PLANET

        TYPE STARDATA
          INTEGER*4 :: NDATAS,NDATVR ! # of data of each kind 
c>>> [MOD G001] Gaia : mesures 1D le long du balayage (type 4)
c    AVANT :           REAL*8, DIMENSION(:), ALLOCATABLE :: X,Y,TAS ! Abs. Astrometric data
c    AVANT :           REAL*8, DIMENSION(:), ALLOCATABLE :: SIGX,SIGY,SIGXM2,SIGYM2,
c    AVANT :      &                     SIGXM1,SIGYM1,RHOXY,UFAC ! Errors in ast. data
          REAL*8, DIMENSION(:), ALLOCATABLE ::
     &                      TAS,           ! Gaia data : dates
     &                      W,SIGW,SIGWM2, ! along-scan pos. & error (mas)
     &                      SPSI,CPSI,     ! sin,cos(scan angle)
     &                      FPLX,          ! along-scan parallax factor
     &                      COLW           ! colour factor
c<<< [MOD G001]
          REAL*8, DIMENSION(:), ALLOCATABLE ::
     &                      TVR,V,SIGV,SIGV2,SIGVM2   ! Stel. RV data
          REAL*8 ::  MASS,DMASS,    ! Mass & error
     &               V0,DV0,        ! Velocity offset & error
     &               SIGJV,DSIGJV,  ! Vec. Jitter & error
     &               JDOFFSET       ! Julian day offset
          REAL*8 :: DIST,PARX       ! Distance, parallax
          REAL*8 :: T0              ! Refrence time for mean logitude
        END TYPE STARDATA
        
        TYPE PRIOR             ! Priors for masses 
          INTEGER*4 :: TYP     ! Type of prior : 0 = logarithmic (default)
!c    1 = Gaussian, 2 = Gauss-Normal, 3 = linear, 4 = fixed, 5 = sin        
!c    6 = haeviside
          REAL*8, DIMENSION(2) :: BOUND ! Bounds
          REAL*8 :: MUNIT,MEAN,SDEV     ! Mass unit, mean & standard deviation
          REAL*8, DIMENSION(:), ALLOCATABLE :: ACOF,BCOF
!c           Prior on sum(acof(i)*m(i))=sum(bcof(i)*mdyn(i))  
        END TYPE PRIOR
                
        TYPE(PLANET), DIMENSION(:), ALLOCATABLE :: PLA
        TYPE(STARDATA) :: STAR 
        REAL*8, DIMENSION(:), ALLOCATABLE :: PSTART
        REAL*8, DIMENSION(:,:), ALLOCATABLE :: PSAV
        TYPE(PRIOR), DIMENSION(:), ALLOCATABLE :: MPRIOR
        TYPE(PRIOR) :: VPRIOR(NLIM)
        INTEGER*4 :: NPLA       ! # of planets        
        INTEGER*4 :: NPAR      ! # of parameters to fit
        INTEGER*4 :: NFREE     ! # of degrees of freedom
        INTEGER*4 :: NPRIOR    ! # of Prior prescriptions for masses
        LOGICAL :: MULTIPLA    ! True if more than 1 planet 
        INTEGER*4 :: DATEINPUT ! 1 = JJMMYYYY, 2 = JD-offset
        INTEGER*4 :: XYFORMAT  ! 1 = (DEC,RA), 2 = (SEP,PA)
        INTEGER*4 :: CORRNUM   ! 1 = Correlation XY, 0 = no
        LOGICAL :: CORR        ! True if correlation
        INTEGER*4 :: METHOD     ! 1 = classical / 2 = universal variables
!