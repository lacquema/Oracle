c>>> [MOD G002] Gaia : modele de la position le long du balayage
C
C -----------------------------------------------------------------------------
C       Gaia along-scan data (type 4) : routines common to both versions
C
C       Model (mas) for measurement K, T = (t-T0) in Julian years :
C         w = (DRA+MURA*T)*sin(psi) + (DDEC+MUDEC*T)*cos(psi)
C             + PLX*(fplx + SY*sin(psi) + SX*cos(psi)) - c*DNU
C       (SX,SY) = position of the star relative to the barycentre of the
C       system (AU, X towards North, Y towards East, like PLA%X, PLA%Y).
C       PG = P(NPAR-NGAIA:NPAR-1) = (DRA,DDEC,MURA,MUDEC,PLX[,DNU][,LNJ]) :
C       offsets at T0 from the reference point of the data (mas), proper
C       motion (mas/yr), parallax (mas), colour term DNU = nu_eff - nu_eff
C       used by Gaia (if COLNUM = 1), ln(jitter in mas) (if JITWNUM = 1).
C       Holl et al. 2023, eq. 1, 9, 10 ; colour term as in Binarys.
C -----------------------------------------------------------------------------
C
        SUBROUTINE GAIA_STAR(POSX,POSY,MFRAC,SX,SY)

        USE DATA

        IMPLICIT NONE

        REAL*8, DIMENSION(NPLA) ::
     &                  POSX,POSY,      ! Heliocentric positions (POSFITS)
     &                  MFRAC           ! Fractional masses
        REAL*8 ::       SX,SY,          ! Star / barycentre (output)
     &                  GX,GY           ! Partial centre of mass
        INTEGER*4 ::    I

c...  Jacobi vector of orbit I = POS(I)-G(I-1), and partial centre of mass
c...  G(I) = G(I-1)+MFRAC(I)*JAC(I), as in POSFITS. Star = -G(NPLA).
c...  Photocentre (G012) : star + sum of GBETA(I)*POS(I), GBETA(I) being
c...  the flux fraction of companion I (Binarys : -(B-beta)*r, one orbit)
        GX = 0.d0
        GY = 0.d0
        DO I = 1,NPLA
           GX = GX+MFRAC(I)*(POSX(I)-GX)
           GY = GY+MFRAC(I)*(POSY(I)-GY)
        END DO
        SX = -GX+SUM(GBETA(1:NPLA)*POSX(1:NPLA))
        SY = -GY+SUM(GBETA(1:NPLA)*POSY(1:NPLA))

        END
C
C -----------------------------------------------------------------------------
C       Model of measurement K
C -----------------------------------------------------------------------------
C
        REAL*8 FUNCTION GAIA_WMOD(K,PG,SX,SY)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    K               ! Index of measurement
        REAL*8 ::       PG(NGAIA),      ! Gaia parameters
     &                  SX,SY,          ! Star / barycentre (AU)
     &                  T               ! Time from T0 (years)

        T = (STAR%TAS(K)-STAR%T0)/YJUL
        GAIA_WMOD = (PG(1)+PG(3)*T)*STAR%SPSI(K)
     &            + (PG(2)+PG(4)*T)*STAR%CPSI(K)
     &            + PG(5)*(STAR%FPLX(K)+SY*STAR%SPSI(K)+SX*STAR%CPSI(K))
        IF (COLNUM.EQ.1) GAIA_WMOD = GAIA_WMOD-STAR%COLW(K)*PG(6)

        END
C
C -----------------------------------------------------------------------------
C       Weighted least squares on the linear Gaia parameters (5, or 6 with
C       the colour term), orbits and jitter fixed (starting point)
C -----------------------------------------------------------------------------
C
        SUBROUTINE GAIA_LINFIT(SX,SY,PG)

        USE DATA

        IMPLICIT NONE

        REAL*8 ::       SX(*),SY(*),    ! Star / barycentre at each date
     &                  PG(NGAIA),      ! Gaia parameters (output)
     &                  D(5+COLNUM),    ! Derivatives of the model
     &                  AA(5+COLNUM,5+COLNUM), ! Normal matrix
     &                  AM(5+COLNUM,5+COLNUM), ! Its inverse
     &                  BB(5+COLNUM),   ! Right-hand side
     &                  X(5+COLNUM),    ! Solution
     &                  WT,             ! Weight 1/(sigma^2+jitter^2)
     &                  T               ! Time from T0 (years)
        INTEGER*4 ::    I,K,NL
        LOGICAL ::      TEST            ! False if singular

        NL = 5+COLNUM
        AA = 0.d0
        BB = 0.d0
        DO K = 1,STAR%NDATAS
           T = (STAR%TAS(K)-STAR%T0)/YJUL
           D(1) = STAR%SPSI(K)
           D(2) = STAR%CPSI(K)
           D(3) = T*STAR%SPSI(K)
           D(4) = T*STAR%CPSI(K)
           D(5) = STAR%FPLX(K)+SY(K)*STAR%SPSI(K)+SX(K)*STAR%CPSI(K)
           IF (COLNUM.EQ.1) D(6) = -STAR%COLW(K)
           WT = 1.d0/(STAR%SIGW(K)**2+GAIA_JIT2(PG))
           DO I = 1,NL
              AA(I,:) = AA(I,:)+WT*D(I)*D(:)
              BB(I) = BB(I)+WT*D(I)*STAR%W(K)
           END DO
        END DO
        CALL GAUSS(NL,AA,BB,AM,X,TEST)
        IF (.NOT.TEST) WRITE(SD,*)'Gaia : singular linear fit'
        PG(1:NL) = X

        CONTAINS

        REAL*8 FUNCTION GAIA_JIT2(Q)
          REAL*8 :: Q(NGAIA)
          GAIA_JIT2 = 0.d0
          IF (JITWNUM.EQ.1) GAIA_JIT2 = EXP(2.d0*Q(NGAIA))
        END FUNCTION GAIA_JIT2

        END
C
C -----------------------------------------------------------------------------
C       Starting values for Levenberg-Marquardt : same fit, without orbit
C -----------------------------------------------------------------------------
C
        SUBROUTINE GAIA_SINGLE(PG)

        USE DATA

        IMPLICIT NONE

        REAL*8 ::       PG(NGAIA),      ! Gaia parameters (output)
     &                  SX(STAR%NDATAS),! Star / barycentre : zero
     &                  SY(STAR%NDATAS)

        SX = 0.d0
        SY = 0.d0
        CALL GAIA_LINFIT(SX,SY,PG)

        END
c<<< [MOD G002]
c>>> [MOD G003] Gaia : contribution au Levenberg-Marquardt
C
C -----------------------------------------------------------------------------
C       Gaia contribution to the Levenberg-Marquardt coefficients
C       (to be called before MRQASTROM, which symmetrizes ALPHA)
C       Derivatives : exact for the Gaia parameters P(N-NGAIA:N-1) ;
C       for the orbits and the stellar mass P(N), central finite
C       differences on the position of the star (MRQPOSFIT + GAIA_STAR).
C       Jitter : same formulas as MRQRADVEL ; its prior and normalisation
C       are in GAIA_MAPLM (called by MRQMAP).
C -----------------------------------------------------------------------------
C
        SUBROUTINE MRQGAIA(N,P,ALPHA,BETA,CHI2)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    N               ! Dimension of parameter space
        REAL*8 ::       ALPHA(N,N),     ! Matrix coefficients
     &                  BETA(N),        ! Vector
     &                  P(N),           ! The parameters
     &                  CHI2            ! Chi2
        REAL*8, DIMENSION(NPLA) ::
     &                  XF,YF,          ! Heliocentric positions
     &                  MF              ! Fractional masses
        REAL*8 ::       DXF(N,NPLA),DYF(N,NPLA), ! Not used here
     &                  PB(N),          ! Displaced parameters
     &                  D(N),           ! Derivatives of the model
     &                  SX,SY,          ! Star / barycentre (AU)
     &                  SXP,SYP,SXM,SYM,! Same at P(J)+H, P(J)-H
     &                  H,              ! Finite difference step
     &                  DW,             ! Along-scan difference (mas)
     &                  T,              ! Time from T0 (years)
     &                  SIGJ,           ! Gaia jitter (mas)
     &                  S2P,            ! sigma^2 + jitter^2
     &                  FS,             ! jitter/(sigma^2+jitter^2)
     &                  GAIA_WMOD       ! Gaia model (function)
        INTEGER*4 ::    J,K,IG,SG
c<<< [MOD G003]
c>>> [MOD G024] Fraction du flux libre : indice, et GBETA pris dans P
        INTEGER*4 ::    KB              ! Index of a free flux fraction
c<<< [MOD G024]
c>>> [MOD G003] (suite)

        IG = N-NGAIA
        SG = N-1                        ! Index of ln(jitter)
c<<< [MOD G003]
c>>> [MOD G024] (suite)
        CALL GAIA_SETBETA(P(IG:N-1))
c<<< [MOD G024]
c>>> [MOD G003] (suite)
        SIGJ = 0.d0
        IF (JITWNUM.EQ.1) SIGJ = EXP(P(SG))
        DO K = 1,STAR%NDATAS
           CALL MRQPOSFIT(N,STAR%TAS(K),P,XF,YF,DXF,DYF,MF)
           CALL GAIA_STAR(XF,YF,MF,SX,SY)
           DW = STAR%W(K)-GAIA_WMOD(K,P(IG:N-1),SX,SY)
           T = (STAR%TAS(K)-STAR%T0)/YJUL
           D = 0.d0
           D(IG) = STAR%SPSI(K)
           D(IG+1) = STAR%CPSI(K)
           D(IG+2) = T*STAR%SPSI(K)
           D(IG+3) = T*STAR%CPSI(K)
           D(IG+4) = STAR%FPLX(K)+SY*STAR%SPSI(K)+SX*STAR%CPSI(K)
           IF (COLNUM.EQ.1) D(IG+5) = -STAR%COLW(K)
c<<< [MOD G003]
c>>> [MOD G024] Derivee exacte par la fraction du flux libre : la
c    position relative du compagnon (XF, YF) fois la parallaxe
           DO KB = 1,NBFREE
              D(IG+4+COLNUM+KB) = P(IG+4)*(YF(IBFREE(KB))*STAR%SPSI(K)
     &                                   +XF(IBFREE(KB))*STAR%CPSI(K))
           END DO
c<<< [MOD G024]
c>>> [MOD G003] (suite)
           DO J = 1,N
              IF ((J.LE.NEL*NPLA).OR.(J.EQ.N)) THEN
c...  Step 1d-7 (G010) : near e = 1, truncation error of 1d-6 ~ 3d-4
                 H = 1.d-7*MAX(ABS(P(J)),1.d-2)
                 PB = P
                 PB(J) = P(J)+H
                 CALL MRQPOSFIT(N,STAR%TAS(K),PB,XF,YF,DXF,DYF,MF)
                 CALL GAIA_STAR(XF,YF,MF,SXP,SYP)
                 PB(J) = P(J)-H
                 CALL MRQPOSFIT(N,STAR%TAS(K),PB,XF,YF,DXF,DYF,MF)
                 CALL GAIA_STAR(XF,YF,MF,SXM,SYM)
                 D(J) = P(IG+4)*((SYP-SYM)*STAR%SPSI(K)
     &                          +(SXP-SXM)*STAR%CPSI(K))/(2.d0*H)
              END IF
           END DO
           S2P = STAR%SIGW(K)**2+SIGJ*SIGJ
           FS = SIGJ/S2P
           CHI2 = CHI2+DW*DW/S2P
           BETA(1:N) = BETA(1:N)+DW*D(1:N)/S2P
           DO J = 1,N
              ALPHA(J:N,J) = ALPHA(J:N,J)+D(J)*D(J:N)/S2P
           END DO
c...  Jitter : Fisher information (expected second derivative, DW*DW
c...  -> S2P ; cross terms jitter x others vanish), as in MRQRADVEL (M025)
           IF ((JITWNUM.EQ.1).AND.FREEJW) THEN
              BETA(SG) = BETA(SG)+FS*FS*DW*DW
              ALPHA(SG,SG) = ALPHA(SG,SG)
     &                      +FS*FS*S2P*(4.d0*FS*SIGJ-2.d0)
           END IF
        END DO
c...  Jitter frozen (first L-M pass) : no step on ln(jitter)
        IF ((JITWNUM.EQ.1).AND.(.NOT.FREEJW)) ALPHA(SG,SG) = 1.d0

        END
c<<< [MOD G003]
c>>> [MOD G005] Gaia : jitter (loi a priori, normalisation) en option
C
C -----------------------------------------------------------------------------
C       Gaia jitter : ln of prior x normalisation of the likelihood, for the
C       MCMC (COMPUTE_MAP), in the same form as the velocity jitter :
C         prior 1/(j+j0), likelihood Product(1/sqrt(sigma_k^2+j^2))
C         => -ln(j+j0) - 1/2 Sum(ln(1+j^2/sigma_k^2))
C -----------------------------------------------------------------------------
C
        REAL*8 FUNCTION GAIA_LNPRIOR(PG)

        USE DATA

        IMPLICIT NONE

        REAL*8 ::       PG(NGAIA),      ! Gaia parameters
     &                  SIGJ            ! Gaia jitter (mas)
        INTEGER*4 ::    NDAT            ! # of Gaia data

        GAIA_LNPRIOR = 0.d0
        NDAT = STAR%NDATAS
        IF (JITWNUM.EQ.1) THEN
           SIGJ = EXP(PG(NGAIA))
           GAIA_LNPRIOR = -LOG(SIGJ+SIGJW0)
     &        -0.5d0*SUM(LOG(1.d0+SIGJ*SIGJ/STAR%SIGW(1:NDAT)**2))
        END IF

        END
C
C -----------------------------------------------------------------------------
C       Gaia jitter : ratio of the MCMC (RATIO_PRIORS), PG -> PGT, with the
C       Jacobian of ln(j) ; same as for the velocity jitter
C -----------------------------------------------------------------------------
C
        REAL*8 FUNCTION GAIA_RAPQ(PG,PGT)

        USE DATA

        IMPLICIT NONE

        REAL*8 ::       PG(NGAIA),PGT(NGAIA), ! Gaia parameters
     &                  SIGJ,SIGJT      ! Gaia jitters (mas)
        INTEGER*4 ::    NDAT            ! # of Gaia data

        GAIA_RAPQ = 1.d0
        NDAT = STAR%NDATAS
        IF (JITWNUM.EQ.1) THEN
           SIGJ = EXP(PG(NGAIA))
           SIGJT = EXP(PGT(NGAIA))
           GAIA_RAPQ = (SIGJT/SIGJ)*(SIGJ+SIGJW0)/(SIGJT+SIGJW0)
     &        *EXP(0.5d0*SUM(LOG((STAR%SIGW(1:NDAT)**2+SIGJ*SIGJ)
     &              /(STAR%SIGW(1:NDAT)**2+SIGJT*SIGJT))))
        END IF

        END
C
C -----------------------------------------------------------------------------
C       Gaia jitter : same terms for Levenberg-Marquardt (MRQMAP),
C       FMAP = -2 ln(prior x normalisation), with derivatives / ln(j)
C -----------------------------------------------------------------------------
C
        SUBROUTINE GAIA_MAPLM(N,P,FMAP,DFMAP,D2FMAP)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    N               ! Dimension of parameter space
        REAL*8 ::       P(N),           ! Parameters
     &                  FMAP,           ! Merit function
     &                  DFMAP(N),       ! First derivatives
     &                  D2FMAP(N,N),    ! Second derivatives
     &                  SIGJ,SIGJ2,     ! Gaia jitter, jitter^2
     &                  S2P             ! sigma^2 + jitter^2
        INTEGER*4 ::    K,SG
c<<< [MOD G005]
c>>> [MOD G024] Fraction du flux libre : indice dans P, compagnon
        INTEGER*4 ::    IB,I
c<<< [MOD G024]
c>>> [MOD G005] (suite)

        IF (JITWNUM.EQ.1) THEN
           SG = N-1
           SIGJ = EXP(P(SG))
           SIGJ2 = SIGJ*SIGJ
           FMAP = FMAP+2.d0*LOG(SIGJ+SIGJW0)
           DO K = 1,STAR%NDATAS
              FMAP = FMAP+LOG(1.d0+SIGJ2/STAR%SIGW(K)**2)
           END DO
           IF (FREEJW) THEN
              DFMAP(SG) = DFMAP(SG)+2.d0*SIGJ/(SIGJ+SIGJW0)
              D2FMAP(SG,SG) = D2FMAP(SG,SG)
     &                     +2.d0*SIGJ*SIGJW0/(SIGJ+SIGJW0)**2
              DO K = 1,STAR%NDATAS
                 S2P = STAR%SIGW(K)**2+SIGJ2
                 DFMAP(SG) = DFMAP(SG)+2.d0*SIGJ2/S2P
                 D2FMAP(SG,SG) = D2FMAP(SG,SG)
     &                     +4.d0*STAR%SIGW(K)**2*SIGJ2/(S2P*S2P)
              END DO
           END IF
        END IF
c<<< [MOD G005]
c>>> [MOD G024] Loi a priori gaussienne des fractions du flux libres
        DO K = 1,NBFREE
           IB = N-NGAIA+4+COLNUM+K
           I = IBFREE(K)
           FMAP = FMAP+((P(IB)-GBETA0(I))/GBSIG(I))**2
           DFMAP(IB) = DFMAP(IB)+2.d0*(P(IB)-GBETA0(I))/GBSIG(I)**2
           D2FMAP(IB,IB) = D2FMAP(IB,IB)+2.d0/GBSIG(I)**2
        END DO
c<<< [MOD G024]
c>>> [MOD G005] (suite)

        END
c<<< [MOD G005]
c>>> [MOD G013] Gaia : affichage des parametres Gaia (L-M seul)
C
C -----------------------------------------------------------------------------
C       Displays the Gaia parameters and their errors (L-M solution)
C -----------------------------------------------------------------------------
C
        SUBROUTINE GAIA_DISPLAY(P,COV)

        USE DATA

        IMPLICIT NONE

        REAL*8 ::       P(NPAR),        ! Parameters
     &                  COV(NPAR,NPAR), ! Covariance matrix
     &                  SIGJ            ! Gaia jitter (mas)
        INTEGER*4 ::    IG              ! Index before the Gaia parameters
c<<< [MOD G013]
c>>> [MOD G024] Fractions du flux libres : compteur, indice
        INTEGER*4 ::    K,J
c<<< [MOD G024]
c>>> [MOD G013] (suite)

 1      FORMAT(a25,' = ',f15.6,'   +/- ',f12.6,(a))

        IG = NPAR-NGAIA-1               ! Gaia block : P(NPAR-NGAIA:NPAR-1)
        WRITE(SD,1)'Delta RA* at T0 ',P(IG+1),
     &       SQRT(ABS(COV(IG+1,IG+1))),' mas'
        WRITE(SD,1)'Delta Dec at T0 ',P(IG+2),
     &       SQRT(ABS(COV(IG+2,IG+2))),' mas'
        WRITE(SD,1)'Proper motion RA* ',P(IG+3),
     &       SQRT(ABS(COV(IG+3,IG+3))),' mas/yr'
        WRITE(SD,1)'Proper motion Dec ',P(IG+4),
     &       SQRT(ABS(COV(IG+4,IG+4))),' mas/yr'
        WRITE(SD,1)'Parallax ',P(IG+5),
     &       SQRT(ABS(COV(IG+5,IG+5))),' mas'
        IF (COLNUM.EQ.1) WRITE(SD,1)'Colour term (Delta nu) ',
     &       P(IG+6),SQRT(ABS(COV(IG+6,IG+6))),' 1/micron'
c<<< [MOD G013]
c>>> [MOD G024] Fractions du flux libres, et leur loi a priori
        DO K = 1,NBFREE
           J = IG+5+COLNUM+K
           WRITE(SD,'(a,i2,a,f15.6,a,f12.6)')' Flux fraction beta',
     &          IBFREE(K),' = ',P(J),'   +/- ',SQRT(ABS(COV(J,J)))
           WRITE(SD,'(a,f10.6,a,f10.6)')'   prior : mean ',
     &          GBETA0(IBFREE(K)),', sigma ',GBSIG(IBFREE(K))
        END DO
c<<< [MOD G024]
c>>> [MOD G013] (suite)
        IF (JITWNUM.EQ.1) THEN
           SIGJ = EXP(P(NPAR-1))
           WRITE(SD,1)'Gaia jitter ',SIGJ,
     &          SIGJ*SQRT(ABS(COV(NPAR-1,NPAR-1))),' mas'
        END IF

        END
c<<< [MOD G013]
c>>> [MOD G024] Gaia : fraction du flux libre, loi a priori gaussienne
C
C -----------------------------------------------------------------------------
C       Free flux fractions. Companion I has a free beta when GBSIG(I) > 0,
C       with a gaussian prior of mean GBETA0(I) and standard deviation
C       GBSIG(I), restricted to beta >= 0 and a sum of the fractions < 1
C       (some light left to the central body). The K-th free one,
C       companion IBFREE(K), is PG(5+COLNUM+K) : in the Gaia block, after
C       the colour term and before the jitter. GBETA, used by GAIA_STAR,
C       is set from PG by GAIA_SETBETA before each model.
C -----------------------------------------------------------------------------
C
        SUBROUTINE GAIA_FREEBETA

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    I

        IF (.NOT.ALLOCATED(IBFREE)) ALLOCATE(IBFREE(NPLA))
        NBFREE = 0
        DO I = 1,NPLA
           IF (GBSIG(I).GT.0.d0) THEN
              NBFREE = NBFREE+1
              IBFREE(NBFREE) = I
           END IF
        END DO
        NGAIA = 5+COLNUM+NBFREE+JITWNUM

        END
C
C -----------------------------------------------------------------------------
C       GBETA from the Gaia parameters PG (fixed fractions : GBETA0)
C -----------------------------------------------------------------------------
C
        SUBROUTINE GAIA_SETBETA(PG)

        USE DATA

        IMPLICIT NONE

        REAL*8 ::       PG(NGAIA)       ! Gaia parameters
        INTEGER*4 ::    K

        DO K = 1,NBFREE
           GBETA(IBFREE(K)) = PG(5+COLNUM+K)
        END DO

        END
C
C -----------------------------------------------------------------------------
C       Starting values of the free fractions in PG : the prior means
C -----------------------------------------------------------------------------
C
        SUBROUTINE GAIA_INITBETA(PG)

        USE DATA

        IMPLICIT NONE

        REAL*8 ::       PG(NGAIA)       ! Gaia parameters
        INTEGER*4 ::    K

        DO K = 1,NBFREE
           PG(5+COLNUM+K) = GBETA0(IBFREE(K))
        END DO

        END
C
C -----------------------------------------------------------------------------
C       In the MCMC the chains carry DELTA = MFRAC(I)-beta in place of beta :
C       what Gaia measures, the mass fraction less beta, nearly fixed by the
C       data, while beta and the masses move together along it (a narrow
C       ridge, slow to mix in beta). beta = MFRAC(I)-DELTA, MFRAC of the
C       point (as in CHI2SEUL). At fixed masses beta -> DELTA is a shift :
C       Jacobian 1, the prior of beta is evaluated at the beta of the
C       point (GAIA_BETAP, in kepellip.f and kepu.f). The L-M keeps beta.
C       GAIA_FLIPBETA : beta <-> DELTA in PG (the same map both ways)
C -----------------------------------------------------------------------------
C
        SUBROUTINE GAIA_FLIPBETA(PG,MFRAC)

        USE DATA

        IMPLICIT NONE

        REAL*8 ::       PG(NGAIA),      ! Gaia parameters
     &                  MFRAC(NPLA)     ! Fractional masses
        INTEGER*4 ::    K

        DO K = 1,NBFREE
           PG(5+COLNUM+K) = MFRAC(IBFREE(K))-PG(5+COLNUM+K)
        END DO

        END
C
C -----------------------------------------------------------------------------
C       GBETA from a point of the MCMC (DELTA in PG)
C -----------------------------------------------------------------------------
C
        SUBROUTINE GAIA_SETBETAMC(PG,MFRAC)

        USE DATA

        IMPLICIT NONE

        REAL*8 ::       PG(NGAIA),      ! Gaia parameters
     &                  MFRAC(NPLA)     ! Fractional masses
        INTEGER*4 ::    K

        DO K = 1,NBFREE
           GBETA(IBFREE(K)) = MFRAC(IBFREE(K))-PG(5+COLNUM+K)
        END DO

        END
C
C -----------------------------------------------------------------------------
C       The fractions B of a point of the MCMC (DELTA in PG), in a local
C       array : the chains run in parallel (OpenMP) and GBETA is shared by
C       the threads, so the chi2 of the MCMC never goes through GBETA
C -----------------------------------------------------------------------------
C
        SUBROUTINE GAIA_BETAMC(PG,MFRAC,B)

        USE DATA

        IMPLICIT NONE

        REAL*8 ::       PG(NGAIA),      ! Gaia parameters
     &                  MFRAC(NPLA),    ! Fractional masses
     &                  B(NPLA)         ! Flux fractions (output)
        INTEGER*4 ::    K

        B = GBETA0
        DO K = 1,NBFREE
           B(IBFREE(K)) = MFRAC(IBFREE(K))-PG(5+COLNUM+K)
        END DO

        END
C
C -----------------------------------------------------------------------------
C       Star / barycentre as GAIA_STAR, the fractions B given
C -----------------------------------------------------------------------------
C
        SUBROUTINE GAIA_STARB(POSX,POSY,MFRAC,B,SX,SY)

        USE DATA

        IMPLICIT NONE

        REAL*8, DIMENSION(NPLA) ::
     &                  POSX,POSY,      ! Heliocentric positions (POSFITS)
     &                  MFRAC,          ! Fractional masses
     &                  B               ! Flux fractions
        REAL*8 ::       SX,SY,          ! Star / barycentre (output)
     &                  GX,GY           ! Partial centre of mass
        INTEGER*4 ::    I

        GX = 0.d0
        GY = 0.d0
        DO I = 1,NPLA
           GX = GX+MFRAC(I)*(POSX(I)-GX)
           GY = GY+MFRAC(I)*(POSY(I)-GY)
        END DO
        SX = -GX+SUM(B(1:NPLA)*POSX(1:NPLA))
        SY = -GY+SUM(B(1:NPLA)*POSY(1:NPLA))

        END
C
C -----------------------------------------------------------------------------
C       True if the fractions B (all of them) are out of their bounds :
C       a free one < 0, or a sum >= 1
C -----------------------------------------------------------------------------
C
        LOGICAL FUNCTION GAIA_BBAD(B)

        USE DATA

        IMPLICIT NONE

        REAL*8 ::       B(NPLA)         ! All the fractions
        INTEGER*4 ::    K

        GAIA_BBAD = .NOT.(SUM(B).LT.1.d0)
        DO K = 1,NBFREE
           IF (.NOT.(B(IBFREE(K)).GE.0.d0)) GAIA_BBAD = .TRUE.
        END DO

        END
C
C -----------------------------------------------------------------------------
C       Same bounds for the L-M, where PG holds beta
C -----------------------------------------------------------------------------
C
        LOGICAL FUNCTION GAIA_BADBETA(PG)

        USE DATA

        IMPLICIT NONE

        REAL*8 ::       PG(NGAIA),      ! Gaia parameters
     &                  B(NPLA)         ! All the fractions
        LOGICAL ::      GAIA_BBAD       ! Function
        INTEGER*4 ::    K

        GAIA_BADBETA = .FALSE.
        IF (NBFREE.EQ.0) RETURN
        B = GBETA0
        DO K = 1,NBFREE
           B(IBFREE(K)) = PG(5+COLNUM+K)
        END DO
        GAIA_BADBETA = GAIA_BBAD(B)

        END
C
C -----------------------------------------------------------------------------
C       -2 ln(prior) of the free fractions B (all of them), up to a constant
C -----------------------------------------------------------------------------
C
        REAL*8 FUNCTION GAIA_BCHI2(B)

        USE DATA

        IMPLICIT NONE

        REAL*8 ::       B(NPLA)         ! All the fractions
        INTEGER*4 ::    K,I

        GAIA_BCHI2 = 0.d0
        DO K = 1,NBFREE
           I = IBFREE(K)
           GAIA_BCHI2 = GAIA_BCHI2+((B(I)-GBETA0(I))/GBSIG(I))**2
        END DO

        END
c<<< [MOD G024]
