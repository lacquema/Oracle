c>>> [MOD G018] nouvelles routines (IPLX, PLX_CHI2, PLX_RAPQ, PLX_MAPLM,
c    PLX_DISPLAY), communes aux deux versions
C
C -----------------------------------------------------------------------------
C       Free parallax. With Gaia, the parallax is the 5th Gaia parameter
C       (G002, G008). Without Gaia, if the user gives its uncertainty
C       (distance line : value, unit, uncertainty), it is fitted with a
C       gaussian prior of mean STAR%PARX and standard deviation SIGPLX
C       (PLXLIB). The relative positions stay stored in AU at STAR%PARX
C       and the model is scaled by PLX/PARX, as with Gaia (G008).
C -----------------------------------------------------------------------------
c<<< [MOD G018]
c>>> [MOD G020] Type de la distance (INIT_SIMU) : 0 libre sans loi a
c    priori (SIGPLX < 0), 1 gaussienne (SIGPLX > 0), 2 fixee (SIGPLX = 0,
c    ou 1e-6 relatif avec Gaia). La ligne "valeur, unite, incertitude"
c    ci-dessus (G018) est remplacee par ce type
c<<< [MOD G020]
c>>> [MOD G018] (suite)
C
C -----------------------------------------------------------------------------
C       Index of the fitted parallax in P(1:N) (N = NPAR, or NPAR-1 at
C       the first pass of L-M without jitter) ; 0 if fixed
C -----------------------------------------------------------------------------
C
        INTEGER*4 FUNCTION IPLX(N)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    N               ! Dimension of P

        IPLX = 0
        IF (ISDATA(4)) THEN
           IPLX = N-NGAIA+4
        ELSE IF (PLXLIB) THEN
           IPLX = N
           IF (MULTIPLA) IPLX = N-1
        END IF

        END
C
C -----------------------------------------------------------------------------
C       -2 ln(prior) of the free parallax, up to a constant :
C       ((plx-plx0)/sigma)^2 ; 0 if the parallax is fixed or seen by Gaia
C -----------------------------------------------------------------------------
C
        REAL*8 FUNCTION PLX_CHI2(N,P)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    N               ! Dimension of P
        REAL*8 ::       P(N)            ! Parameters
        INTEGER*4 ::    IPLX            ! Function

        PLX_CHI2 = 0.d0
c<<< [MOD G018]
c>>> [MOD G020] Loi a priori gaussienne, avec ou sans Gaia ; aucune
c    pour une parallaxe libre sans loi a priori (SIGPLX < 0)
c    AVANT :         IF (PLXLIB) PLX_CHI2 = ((P(IPLX(N))-STAR%PARX)/SIGPLX)**2
        IF (SIGPLX.GT.0.d0)
     &       PLX_CHI2 = ((P(IPLX(N))-STAR%PARX)/SIGPLX)**2
c<<< [MOD G020]
c>>> [MOD G018] (suite)

        END
C
C -----------------------------------------------------------------------------
C       Prior ratio of the MCMC for the free parallax, P -> PTRY. 1 if it
C       is integrated (CHI2MARG then contains its prior)
C -----------------------------------------------------------------------------
C
        REAL*8 FUNCTION PLX_RAPQ(P,PTRY)

        USE DATA

        IMPLICIT NONE

        REAL*8 ::       P(NPAR),PTRY(NPAR) ! Parameters
        REAL*8 ::       PLX_CHI2        ! Function
        INTEGER*4 ::    IPLX            ! Function

        PLX_RAPQ = 1.d0
c<<< [MOD G018]
c>>> [MOD G020] Seulement s'il y a une loi a priori (avec ou sans Gaia)
c    AVANT :         IF (.NOT.PLXLIB) RETURN
        IF (SIGPLX.LE.0.d0) RETURN
c<<< [MOD G020]
c>>> [MOD G018] (suite)
        IF (LININT) THEN
           IF (PLIN(IPLX(NPAR))) RETURN
        END IF
        PLX_RAPQ = EXP(-0.5d0*(PLX_CHI2(NPAR,PTRY)-PLX_CHI2(NPAR,P)))

        END
C
C -----------------------------------------------------------------------------
C       Same prior for Levenberg-Marquardt (MRQMAP), FMAP = -2 ln(prior),
C       with its derivatives
C -----------------------------------------------------------------------------
C
        SUBROUTINE PLX_MAPLM(N,P,FMAP,DFMAP,D2FMAP)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    N,I             ! Dimension, index
        REAL*8 ::       P(N),           ! Parameters
     &                  FMAP,           ! Merit function
     &                  DFMAP(N),       ! First derivatives
     &                  D2FMAP(N,N)     ! Second derivatives
        INTEGER*4 ::    IPLX            ! Function

        I = IPLX(N)
        FMAP = FMAP+((P(I)-STAR%PARX)/SIGPLX)**2
        DFMAP(I) = DFMAP(I)+2.d0*(P(I)-STAR%PARX)/SIGPLX**2
        D2FMAP(I,I) = D2FMAP(I,I)+2.d0/SIGPLX**2

        END
C
C -----------------------------------------------------------------------------
C       Displays the free parallax and its error (L-M solution)
C -----------------------------------------------------------------------------
C
        SUBROUTINE PLX_DISPLAY(P,COV)

        USE DATA

        IMPLICIT NONE

        REAL*8 ::       P(NPAR),        ! Parameters
     &                  COV(NPAR,NPAR)  ! Covariance matrix
        INTEGER*4 ::    I,IPLX          ! Index, function

 1      FORMAT(a25,' = ',f15.6,'   +/- ',f12.6,(a))

        I = IPLX(NPAR)
        WRITE(SD,1)'Parallax ',P(I),SQRT(ABS(COV(I,I))),' mas'
c<<< [MOD G018]
c>>> [MOD G020] Pas de loi a priori a afficher si SIGPLX < 0
c    AVANT :         WRITE(SD,1)'Prior on the parallax ',STAR%PARX,SIGPLX,' mas'
        IF (SIGPLX.GT.0.d0)
     &       WRITE(SD,1)'Prior on the parallax ',STAR%PARX,SIGPLX,' mas'
c<<< [MOD G020]
c>>> [MOD G018] (suite)

        END
c<<< [MOD G018]
