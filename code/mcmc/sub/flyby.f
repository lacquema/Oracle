c>>> [MOD M068] nouvelles routines (INIT_FLYBY, FLYBY_LNPRIOR,
c    FLYBY_MAPLM) : loi a priori des orbites non liees
C
C -----------------------------------------------------------------------------
C       Prior of the unbound orbits (universal variables). An unbound
C       orbit is a passing star : on top of the default prior (M063,
C       phase density 1/Pq per unit of tp for e >= 1), it is weighted by
C            eps * (e-1)^(3/2) * exp(-vinf^2/(2 sigma^2)),
C       vinf^2 = mu*(e-1)/q the velocity at infinity (mu = G times the
C       mass inside the orbit, q the periastron). eps : how rare an
C       ongoing encounter is ; sigma : the typical relative velocity of
C       the stars around (Maxwellian). The factor is 0 at e = 1, like the
C       phase density of the bound orbits (1-e)^(3/2)/Pq : the prior is
C       continuous at e = 1. Bound orbits are not changed.
c<<< [MOD M068]
c>>> [MOD M077] eps = 1 par defaut
c    AVANT : C       Read in ORACLE_FLYBY_EPS (default 1e-4) and ORACLE_FLYBY_SIGMA
C       Read in ORACLE_FLYBY_EPS (default 1) and ORACLE_FLYBY_SIGMA
c<<< [MOD M077]
c>>> [MOD M068] suite
C       (km/s, default 2) ; ORACLE_FLYBY_SIGMA = 0 gives back the prior
C       of M063 (no factor).
C -----------------------------------------------------------------------------
C
        SUBROUTINE INIT_FLYBY()

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    ST              ! Status
        REAL*8 ::       XEPS,           ! eps
     &                  XSIG            ! sigma (km/s)
        CHARACTER*32 :: VAL             ! Value of the variable
        REAL*8, PARAMETER :: KMS = 86400.d0/1.495978707d8 ! km/s->au/d

c<<< [MOD M068]
c>>> [MOD M077] eps = 1 par defaut : les orbites non liees restent
c    visibles dans la loi a posteriori (le vrai taux, 1e-4 a 1e-5, les
c    efface ; il se donne dans ORACLE_FLYBY_EPS)
c    AVANT :        XEPS = 1.d-4
        XEPS = 1.d0
c<<< [MOD M077]
c>>> [MOD M068] suite
        XSIG = 2.d0
        CALL GET_ENVIRONMENT_VARIABLE('ORACLE_FLYBY_EPS',VAL,STATUS=ST)
        IF (ST.EQ.0) THEN
           READ(VAL,*,IOSTAT=ST)XEPS
           IF ((ST.NE.0).OR.(XEPS.LE.0.d0)) THEN
c<<< [MOD M068]
c>>> [MOD M077] eps = 1 par defaut
c    AVANT :              WRITE(SD,*)'Warning : ORACLE_FLYBY_EPS is not a number',
c    AVANT :     &             ' above 0, 1e-4 taken'
c    AVANT :              XEPS = 1.d-4
              WRITE(SD,*)'Warning : ORACLE_FLYBY_EPS is not a number',
     &             ' above 0, 1 taken'
              XEPS = 1.d0
c<<< [MOD M077]
c>>> [MOD M068] suite
           END IF
        END IF
        CALL GET_ENVIRONMENT_VARIABLE('ORACLE_FLYBY_SIGMA',VAL,
     &       STATUS=ST)
        IF (ST.EQ.0) THEN
           READ(VAL,*,IOSTAT=ST)XSIG
           IF ((ST.NE.0).OR.(XSIG.LT.0.d0)) THEN
              WRITE(SD,*)'Warning : ORACLE_FLYBY_SIGMA is not a number',
     &             ' >= 0, 2 km/s taken'
              XSIG = 2.d0
           END IF
        END IF
        FLYON = (XSIG.GT.0.d0)
        FLYLNE = LOG(XEPS)
        FLYSIG = XSIG*KMS
        IF (FLYON) THEN
           WRITE(SD,*)'Unbound orbits (ORACLE_FLYBY) : eps = ',XEPS,
     &          ', sigma (km/s) = ',XSIG
c<<< [MOD M068]
c>>> [MOD M073] Copie dans logfile.dat retiree (deja sur SD)
c    AVANT :           WRITE(SDL,*)'Unbound orbits (ORACLE_FLYBY) : eps = ',XEPS,
c    AVANT :     &          ', sigma (km/s) = ',XSIG
c<<< [MOD M073]
c>>> [MOD M068] (suite)
        ELSE
           WRITE(SD,*)'Unbound orbits (ORACLE_FLYBY) : prior of M063'
c<<< [MOD M068]
c>>> [MOD M073] Copie dans logfile.dat retiree (deja sur SD)
c    AVANT :           WRITE(SDL,*)'Unbound orbits (ORACLE_FLYBY) : prior of M063'
c<<< [MOD M073]
c>>> [MOD M068] (suite)
        END IF

        END
C
C -----------------------------------------------------------------------------
C       ln of the factor of an orbit (eccentricity E, periastron Q,
C       mu = MU = G times the mass inside the orbit) : 0 if E < 1
C -----------------------------------------------------------------------------
C
        REAL*8 FUNCTION FLYBY_LNPRIOR(E,Q,MU)

        USE DATA

        IMPLICIT NONE

        REAL*8 ::       E,              ! Eccentricity
     &                  Q,              ! Periastron (au)
     &                  MU              ! G x mass (au^3/day^2)

        FLYBY_LNPRIOR = 0.d0
        IF ((.NOT.FLYON).OR.(E.LT.1.d0)) RETURN
        FLYBY_LNPRIOR = FLYLNE+1.5d0*LOG(E-1.d0)
     &       -0.5d0*MU*(E-1.d0)/(Q*FLYSIG*FLYSIG)

        END
C
C -----------------------------------------------------------------------------
C       The same in the merit function of L-M (MRQMAPASTROM, universal
C       variables), FMAP = -2 ln(prior), for the orbit starting at P(IM+1) :
C       P(IM+1) = ln q, P(IM+2:IM+3) = e(cos,sin), P(IM+6) = ln Pq, and
C       mu/q = 4 pi^2 exp(2 (ln q - ln Pq)). With L = ln q - ln Pq,
C       K = 4 pi^2/sigma^2 and X = K exp(2L) :
C          f = -2 ln(eps) - 3 ln(e-1) + (e-1) X
C          f_e = -3/(e-1) + X, f_ee = 3/(e-1)^2, f_L = 2 (e-1) X,
C          f_LL = 4 (e-1) X, f_eL = 2 X
C -----------------------------------------------------------------------------
C
        SUBROUTINE FLYBY_MAPLM(N,IM,P,FMAP,DFMAP,D2FMAP)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    N,              ! Dimension of parameter space
     &                  IM              ! Start of the orbit in P
        REAL*8, DIMENSION(N) :: P       ! Parameters
        REAL*8 ::       FMAP            ! Merit function
        REAL*8, DIMENSION(N) :: DFMAP   ! First derivatives
        REAL*8, DIMENSION(N,N) :: D2FMAP ! Second derivatives
        REAL*8 ::       KX,HX,EX,       ! e*(cos,sin)(w), e
     &                  X,              ! (mu/q)/sigma^2
     &                  FE,FEE,FL,FLL,FEL, ! Derivatives of f
     &                  UX,UH           ! de/dk, de/dh
        INTEGER*4 ::    IQ,IK,IH,IP     ! Indexes

        IF (.NOT.FLYON) RETURN
        IQ = IM+1
        IK = IM+2
        IH = IM+3
        IP = IM+6
        KX = P(IK)
        HX = P(IH)
        EX = SQRT(KX*KX+HX*HX)
        IF (EX.LE.1.d0) RETURN
        X = 4.d0*PI*PI/(FLYSIG*FLYSIG)*EXP(2.d0*(P(IQ)-P(IP)))
        FMAP = FMAP-2.d0*FLYLNE-3.d0*LOG(EX-1.d0)+(EX-1.d0)*X
        FE = -3.d0/(EX-1.d0)+X
        FEE = 3.d0/(EX-1.d0)**2
        FL = 2.d0*(EX-1.d0)*X
        FLL = 4.d0*(EX-1.d0)*X
        FEL = 2.d0*X
        UX = KX/EX
        UH = HX/EX
c...  First derivatives (L = ln q - ln Pq)
        DFMAP(IK) = DFMAP(IK)+FE*UX
        DFMAP(IH) = DFMAP(IH)+FE*UH
        DFMAP(IQ) = DFMAP(IQ)+FL
        DFMAP(IP) = DFMAP(IP)-FL
c...  Second derivatives : d2e/dk2 = h^2/e^3, d2e/dkdh = -k h/e^3
        D2FMAP(IK,IK) = D2FMAP(IK,IK)+FEE*UX*UX+FE*HX*HX/EX**3
        D2FMAP(IH,IH) = D2FMAP(IH,IH)+FEE*UH*UH+FE*KX*KX/EX**3
        D2FMAP(IK,IH) = D2FMAP(IK,IH)+FEE*UX*UH-FE*KX*HX/EX**3
        D2FMAP(IH,IK) = D2FMAP(IK,IH)
        D2FMAP(IQ,IQ) = D2FMAP(IQ,IQ)+FLL
        D2FMAP(IP,IP) = D2FMAP(IP,IP)+FLL
        D2FMAP(IQ,IP) = D2FMAP(IQ,IP)-FLL
        D2FMAP(IP,IQ) = D2FMAP(IQ,IP)
        D2FMAP(IK,IQ) = D2FMAP(IK,IQ)+FEL*UX
        D2FMAP(IQ,IK) = D2FMAP(IK,IQ)
        D2FMAP(IH,IQ) = D2FMAP(IH,IQ)+FEL*UH
        D2FMAP(IQ,IH) = D2FMAP(IH,IQ)
        D2FMAP(IK,IP) = D2FMAP(IK,IP)-FEL*UX
        D2FMAP(IP,IK) = D2FMAP(IK,IP)
        D2FMAP(IH,IP) = D2FMAP(IH,IP)-FEL*UH
        D2FMAP(IP,IH) = D2FMAP(IH,IP)

        END
c<<< [MOD M068]
c>>> [MOD M079] nouvelle routine (LM_EFACTOR) : facteur en e de la loi
c    a priori dans le L-M sans termes de forme
C
C -----------------------------------------------------------------------------
C       Factor in e of the prior in the merit function of L-M when the
C       shape terms are left out (LMSHAPE false, M078), FMAP = -2 ln :
C          bound,   f = -3 ln(1-e)
C          unbound, f = -2 ln(eps) - 3 ln(e-1) + (e-1) X  (FLYON only)
C       with |e-1| held at DMIN at least, so that L-M still crosses
C       e = 1 (as the quick fit of Prepare). Same parameters as
C       FLYBY_MAPLM.
C -----------------------------------------------------------------------------
C
        SUBROUTINE LM_EFACTOR(N,IM,P,FMAP,DFMAP,D2FMAP)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    N,              ! Dimension of parameter space
     &                  IM              ! Start of the orbit in P
        REAL*8, DIMENSION(N) :: P       ! Parameters
        REAL*8 ::       FMAP            ! Merit function
        REAL*8, DIMENSION(N) :: DFMAP   ! First derivatives
        REAL*8, DIMENSION(N,N) :: D2FMAP ! Second derivatives
        REAL*8 ::       KX,HX,EX,       ! e*(cos,sin)(w), e
     &                  D,              ! |e-1|, held at DMIN at least
     &                  X,              ! (mu/q)/sigma^2
     &                  FE,FEE,FL,FLL,FEL, ! Derivatives of f
     &                  UX,UH           ! de/dk, de/dh
        INTEGER*4 ::    IQ,IK,IH,IP     ! Indexes
        REAL*8, PARAMETER :: DMIN = 1.d-2

        IQ = IM+1
        IK = IM+2
        IH = IM+3
        IP = IM+6
        KX = P(IK)
        HX = P(IH)
        EX = SQRT(KX*KX+HX*HX)
        FE = 0.d0
        FEE = 0.d0
        FL = 0.d0
        FLL = 0.d0
        FEL = 0.d0
        IF (EX.LT.1.d0) THEN
           D = MAX(1.d0-EX,DMIN)
           FMAP = FMAP-3.d0*LOG(D)
           IF (1.d0-EX.GT.DMIN) THEN
              FE = 3.d0/D
              FEE = 3.d0/(D*D)
           END IF
        ELSE IF (FLYON) THEN
           D = MAX(EX-1.d0,DMIN)
           X = 4.d0*PI*PI/(FLYSIG*FLYSIG)*EXP(2.d0*(P(IQ)-P(IP)))
           FMAP = FMAP-2.d0*FLYLNE-3.d0*LOG(D)+(EX-1.d0)*X
           FE = X
           IF (EX-1.d0.GT.DMIN) THEN
              FE = FE-3.d0/D
              FEE = 3.d0/(D*D)
           END IF
           FL = 2.d0*(EX-1.d0)*X
           FLL = 4.d0*(EX-1.d0)*X
           FEL = 2.d0*X
        ELSE
           RETURN
        END IF
        IF (EX.LE.0.d0) RETURN
        UX = KX/EX
        UH = HX/EX
c...  First derivatives (L = ln q - ln Pq)
        DFMAP(IK) = DFMAP(IK)+FE*UX
        DFMAP(IH) = DFMAP(IH)+FE*UH
        DFMAP(IQ) = DFMAP(IQ)+FL
        DFMAP(IP) = DFMAP(IP)-FL
c...  Second derivatives : d2e/dk2 = h^2/e^3, d2e/dkdh = -k h/e^3
        D2FMAP(IK,IK) = D2FMAP(IK,IK)+FEE*UX*UX+FE*HX*HX/EX**3
        D2FMAP(IH,IH) = D2FMAP(IH,IH)+FEE*UH*UH+FE*KX*KX/EX**3
        D2FMAP(IK,IH) = D2FMAP(IK,IH)+FEE*UX*UH-FE*KX*HX/EX**3
        D2FMAP(IH,IK) = D2FMAP(IK,IH)
        D2FMAP(IQ,IQ) = D2FMAP(IQ,IQ)+FLL
        D2FMAP(IP,IP) = D2FMAP(IP,IP)+FLL
        D2FMAP(IQ,IP) = D2FMAP(IQ,IP)-FLL
        D2FMAP(IP,IQ) = D2FMAP(IQ,IP)
        D2FMAP(IK,IQ) = D2FMAP(IK,IQ)+FEL*UX
        D2FMAP(IQ,IK) = D2FMAP(IK,IQ)
        D2FMAP(IH,IQ) = D2FMAP(IH,IQ)+FEL*UH
        D2FMAP(IQ,IH) = D2FMAP(IH,IQ)
        D2FMAP(IK,IP) = D2FMAP(IK,IP)-FEL*UX
        D2FMAP(IP,IK) = D2FMAP(IK,IP)
        D2FMAP(IH,IP) = D2FMAP(IH,IP)-FEL*UH
        D2FMAP(IP,IH) = D2FMAP(IH,IP)

        END
c<<< [MOD M079]
