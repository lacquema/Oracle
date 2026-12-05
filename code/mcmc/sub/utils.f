C
C        Common utilitary routines
C
C-----------------------------------------------------------------------
C      Upcase conversion
C-----------------------------------------------------------------------
C
        SUBROUTINE UPCASE(CH)

        IMPLICIT NONE

        CHARACTER*(*), INTENT(INOUT) :: CH       ! Chain
        INTEGER       ::        I                ! Index

        DO I=1,LEN(CH)
          IF ((IACHAR(CH(I:I)).GE.IACHAR('a')).AND.
     &        (IACHAR(CH(I:I)).LE.IACHAR('z'))) THEN
            CH(I:I)=ACHAR(IACHAR(CH(I:I))-IACHAR('a')+IACHAR('A'))
          END IF
        END DO
        END SUBROUTINE UPCASE

C     
C-----------------------------------------------------------------
C         Generateur aleatoire Gaussien normalise
C------------------------------------------------------------------
C
        SUBROUTINE GASDEV(S)

        IMPLICIT NONE

        REAL*8          S,R,V(2),S1,S2   ! Parametres internes
        INTEGER*4       J                ! aleatoire 1 ou 2


        CALL RANDOM_NUMBER(S1)
        J=1+FLOOR(2.d0*S1)
        R=2.d0
        DO WHILE(R.GE.1.d0)
          CALL RANDOM_NUMBER(S1)
          CALL RANDOM_NUMBER(S2)
          V(1)=2.d0*S1-1.d0
          V(2)=2.d0*S2-1.d0
          R=V(1)*V(1)+V(2)*V(2)
        END DO
        S = V(J)*SQRT(-2.d0*LOG(R)/R)
        END
C
C -----------------------------------------------------------------------------
C       Drawing a random permutation
C -----------------------------------------------------------------------------
C

        SUBROUTINE PERMUTATION(N,L)

        IMPLICIT NONE

        INTEGER*4 ::    N,           ! Dimension of parameter space  
     &                  K,           ! Index of permutation
     &                  L(N),        ! Permutation
     &                  J,C,KL       ! Indexes
        REAL*8 :: R

        DO J = 1,N
          L(J) = J
        END DO        
        DO J = N,2,-1
          CALL RANDOM_NUMBER(R)          
          KL = FLOOR(J*R)+1
          C = L(J)
          L(J) = L(KL)
          L(KL) = C
        END DO
        END

c        INTEGER*4 ::    N,           ! Dimension of parameter space  
c     &                  K,           ! Index of permutation
c     &                  L(N),        ! Permutation
c     &                  J,KJ,KL,C    ! Indexes
c        KJ = K
c          DO J = 1,N
c          L(J) = J
c        END DO        
c        DO J = 2,N
c          KJ = KJ*(J-1)
c          KL = MOD(KJ,J)+1
c          C = L(J)
c          L(J) = L(KL)
c          L(KL) = C
c        END DO
c        END
c
C      
C -----------------------------------------------------------------------------
C       Gaussian elimination
C -----------------------------------------------------------------------------
C

        SUBROUTINE GAUSS(N,A,B,AM,X,TEST)

        IMPLICIT NONE

        INTEGER*4, PARAMETER :: SD = 6
        INTEGER*4 ::    N       ! Dimension of parameter space

        REAL*8 ::       A(N,N),         ! Matrix
     &                  AM(N,N),        ! Inverse matrix
     &                  B(N),           ! Right hand vector
     &                  X(N),           ! Solution vector
     &                  M               ! Running value
        INTEGER*4 ::    I,J,K           ! Indexes
        LOGICAL ::      TEST

        TEST=.TRUE.
        AM = 0.d0
        DO I=1,N
          AM(I,I)=1.d0
        END DO

        DO I=1,N-1
          M=ABS(A(I,I))
          J=I
          DO K=I+1,N
            IF (ABS(A(K,I)).GT.M) THEN
              M=ABS(A(K,I))
              J=K
            END IF
          END DO
          if (m.eq.0.) THEN
            WRITE(SD,*)'Singular matrix !!'
            TEST=.FALSE.
          END IF
          IF (J.NE.I) THEN
            DO K=I,N
              M=A(I,K)
              A(I,K)=A(J,K)
              A(J,K)=M
            END DO
            DO K=1,N
              M=AM(I,K)
              AM(I,K)=AM(J,K)
              AM(J,K)=M
            END DO
            M=B(I)
            B(I)=B(J)
            B(J)=M
          END IF
          DO J=I+1,N
            M=-A(J,I)/A(I,I)
            A(J,I)=0.d0
c            A(J,I+1:N) = A(J,I+1:N)+M*A(I,J+1:N)
c            AM(J,1:N) = AM(J,1:N)+M*AM(I,1:N)
           DO K=I+1,N
              A(J,K)=A(J,K)+M*A(I,K)
            END DO
            DO K=1,N
              AM(J,K)=AM(J,K)+M*AM(I,K)
            END DO
            B(J)=B(J)+M*B(I)
          END DO
        END DO        

        DO I=N,1,-1
          X(I)=B(I)
          DO J=I+1,N
            X(I)=X(I)-A(I,J)*X(J)
c            AM(I,1:N) = AM(I,1:N)-A(I,J)*AM(J,1:N)
            DO K=1,N
              AM(I,K)=AM(I,K)-A(I,J)*AM(J,K)
            END DO
          END DO
          M=1.d0/A(I,I)
          X(I)=X(I)*M
c          AM(I,1:N) = AM(I,1:N)*M
          DO K=1,N
            AM(I,K)=AM(I,K)*M
          END DO            
        END DO

        END
                     

c------------------------------------------------------------
c  To find eigenvalues of a symmetric NxN matrix
c------------------------------------------------------------

      SUBROUTINE JACOBI(A,N,NP,D,V,NROT)

      IMPLICIT NONE

      INTEGER :: N,NP,NROT
      INTEGER, PARAMETER :: NMAX = 500
      REAL*8 :: A(NP,NP),D(NP),V(NP,NP)
      INTEGER I,IP,IQ,J
      REAL*8 :: C,G,H,S,SM,T,TAU,THETA,TRESH,B(NMAX),Z(NMAX)
      V = 0.0d0
      DO IP = 1,N
        V(IP,IP) = 1.d0
      END DO
      DO IP = 1,N
        B(IP) = A(IP,IP)
        D(IP) = B(IP)
        Z(IP) = 0.D0
      END DO
      NROT = 0
      DO I = 1,50
        SM = 0.D0
        DO IP = 1,N-1
          DO IQ = IP+1,N
            SM = SM+ABS(A(IP,IQ))
          END DO
        END DO
        IF(SM.EQ.0.D0)RETURN
        IF(I.LT.4)THEN
          TRESH = 0.2D0*SM/N**2
        ELSE
          TRESH = 0.D0
        ENDIF
        DO IP = 1,N-1
          DO IQ = IP+1,N
            G = 100.d0*ABS(A(IP,IQ))
            IF ((I.GT.4).AND.
     &         (ABS(D(IP))+G.EQ.ABS(D(IP))).AND.
     &         (ABS(D(IQ))+G.EQ.ABS(D(IQ))))THEN
              A(IP,IQ) = 0.D0
            ELSE IF (ABS(A(IP,IQ)).GT.TRESH)THEN
              H = D(IQ)-D(IP)
              IF (ABS(H)+G.EQ.ABS(H))THEN
                T = A(IP,IQ)/H
              ELSE
                THETA = 0.5d0*H/A(IP,IQ)
                T = 1.d0/(ABS(THETA)+SQRT(1.d0+THETA**2))
                IF(THETA.LT.0.d0) T = -T
              ENDIF
              C = 1.d0/SQRT(1.d0+T**2)
              S = T*C
              TAU = S/(1.D0+C)
              H = T*A(IP,IQ)
              Z(IP) = Z(IP)-H
              Z(IQ) = Z(IQ)+H
              D(IP) = D(IP)-H
              D(IQ) = D(IQ)+H
              A(IP,IQ) = 0.D0
              DO J = 1,IP-1
                G = A(J,IP)
                H = A(J,IQ)
                A(J,IP) = G-S*(H+G*TAU)
                A(J,IQ) = H+S*(G-H*TAU)
              END DO
              DO J = IP+1,IQ-1
                G = A(IP,J)
                H = A(J,IQ)
                A(IP,J) = G-S*(H+G*TAU)
                A(J,IQ) = H+S*(G-H*TAU)
              END DO
              DO J = IQ+1,N
                G = A(IP,J)
                H = A(IQ,J)
                A(IP,J) = G-S*(H+G*TAU)
                A(IQ,J) = H+S*(G-H*TAU)
              END DO
              DO J = 1,N
                G = V(J,IP)
                H = V(J,IQ)
                V(J,IP) = G-S*(H+G*TAU)
                V(J,IQ) = H+S*(G-H*TAU)
              END DO
              NROT = NROT+1
            ENDIF
          END DO
        END DO
        DO IP = 1,N
          B(IP) = B(IP)+Z(IP)
          D(IP) = B(IP)
          Z(IP) = 0.D0
        END DO
      END DO
c>>> [MOD M056] C2 : arret en erreur (code 1) ; STOP 'texte' rend 0
c    AVANT :       STOP 'too many iterations in Jacobi'
      WRITE(6,*)'Error : too many iterations in Jacobi (covariance ',
     &          'of the chains with NaN ?)'
      STOP 1
c<<< [MOD M056]
      RETURN
      END
 
C
C -----------------------------------------------------------------------------
C    Returns the error of a combined variable
C -----------------------------------------------------------------------------
C

        FUNCTION ERR_COMB(N,DFDV,COV)

        IMPLICIT NONE     

        INTEGER*4       N
	REAL*8		DFDV(N),COV(N,N),VF,
     &                  ERR_COMB
        INTEGER*4       J,I
        
        VF = 0.d0
        DO J = 1,N
          DO I = 1,N
            VF = VF+COV(I,J)*DFDV(I)*DFDV(J)
          END DO
        END DO
        ERR_COMB = SQRT(ABS(VF))

        END


C
C-----------------------------------------------------------------------------
C    Converts a date to Julian Day
C     Algorithm from 'Practical Astronomy with your Calculator or Spreadsheet', 
C        4th ed., Duffet-Smith and Zwart, 2011.
C-----------------------------------------------------------------------------
C

        REAL*8 FUNCTION DATE_TO_JD(JJ,MM,YY)

        IMPLICIT NONE

        INTEGER*4 ::   MM,YY    ! Month, Year
        INTEGER*4 ::   MMP,YYP
        REAL*8 ::      JJ       ! Day
        INTEGER*4 :: A,B,C,D
c        REAL*8 ::    DATE_TO_JD

        IF ((MM.EQ.1).OR.(MM.EQ.2)) THEN
           YYP = YY-1
           MMP = MM+12
        ELSE
           YYP = YY
           MMP = MM
        END IF        

c... This checks where we are in relation to October 15, 1582, the beginning
c... of the Gregorian calendar.
        IF ((YY.LT.1582).OR.
     &       ((YY.EQ.1582).AND.(MM.LT.10)).OR.
     &       ((YY.EQ.1582).AND.(MM.EQ.10).AND.(JJ.LT.15))) THEN
           B = 0
c...         before start of Gregorian calendar
        ELSE
c...        after start of Gregorian calendar
           A = FLOOR(0.01d0*DBLE(YYP))
           B = 2 - A + FLOOR(0.25d0*DBLE(A))
        END IF        

        IF (YYP.LT.0) THEN
          C = FLOOR(365.25d0*DBLE(YYP)-0.75d0)
        ELSE
          C = FLOOR(365.25d0*DBLE(YYP))
        END IF        
        D = FLOOR(30.6001d0*DBLE(MMP+1))
        DATE_TO_JD = DBLE(B+C+D+JJ)+1720994.5d0

        END
C
C-----------------------------------------------------------------------------
C    Converts a Julian Day to a date
C     Algorithm from 'Practical Astronomy with your Calculator or Spreadsheet', 
C        4th ed., Duffet-Smith and Zwart, 2011.
C-----------------------------------------------------------------------------
C

        SUBROUTINE JD_TO_DATE(JD,JJ,MM,YY)

        IMPLICIT NONE

        INTEGER*4 ::   MM,YY    ! Month, Year
        REAL*8 ::      JJ,JD    ! Day, date
c>>> [MOD M048] JD_TO_DATE : jour entier (I) et fraction (FR) comptes
c    depuis midi, comme dans l'algorithme (JD + 0,5) ; fraction reelle.
c    Avant, F entier perdait la fraction et le demi-jour manquait :
c    jusqu'a 1,4 jour d'ecart sur l'aller-retour avec DATE_TO_JD.
c    AVANT :        INTEGER*4 :: A,B,C,D,I,E,F,G
c    AVANT :        I = INT(JD)
c    AVANT :        F = JD-I
        INTEGER*4 :: A,B,C,D,I,E,G
        REAL*8 ::    F
        I = INT(JD+0.5d0)
        F = JD+0.5d0-I
c<<< [MOD M048]
        A = FLOOR((DBLE(I)-1867216.25d0)/36524.25d0)

        IF (I.GT.2299160) THEN
           B = I+1+A-FLOOR(0.25d0*DBLE(A))
        ELSE
           B = I
        END IF
        C = B+1524
        D = FLOOR((DBLE(C)-122.1d0)/365.25d0)
        E = FLOOR(365.25d0*D)
        G = FLOOR(DBLE(C-E)/30.6001d0)
        JJ = C-E+F-FLOOR(30.6001d0*DBLE(G))

        IF (G.LT.13.5d0) THEN
           MM = G-1
        ELSE
           MM = G-13
        END IF
        IF (MM.GT.2.5d0) THEN
           YY = D-4716
        ELSE
           YY = D-4715
        END IF

        END
     
C
C-----------------------------------------------------------------------------
C    Exiting simulation
C-----------------------------------------------------------------------------
C

        SUBROUTINE UTIL_EXIT()

        USE DATA
        
        IMPLICIT NONE

        WRITE(SD,*)'--------------------'
        WRITE(SD,*)'Computation finished'
        WRITE(SD,*)'--------------------'
c>>> [MOD M073] logfile.dat ouvert seulement si SD = SDL
c    AVANT :        CLOSE(SDL)
        IF (SD.EQ.SDL) CLOSE(SDL)
c<<< [MOD M073]

        END

C
C-----------------------------------------------------------------------------
C    Converts logical to integer
C-----------------------------------------------------------------------------
C

        INTEGER FUNCTION LOG_TO_INT(L)

        IMPLICIT NONE

        LOGICAL ::  L 

        IF (L) THEN
           LOG_TO_INT = 1
        ELSE
           LOG_TO_INT = 0
        END IF

        END
c>>> [MOD M029] B14 : graine du generateur aleatoire tiree au hasard (ou
c    donnee par la variable d'environnement ORACLE_SEED), puis ecrite a
c    l'ecran et dans le journal, pour pouvoir refaire un run a l'identique
C
C -----------------------------------------------------------------------------
C       Random seed : ORACLE_SEED (environment variable) if given, else
C       drawn at random ; written on screen and in the log file
C -----------------------------------------------------------------------------
C
        SUBROUTINE INIT_SEED()

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    NS,             ! Size of the seed array
     &                  I,              ! Index
     &                  ST,             ! Status
     &                  SEED            ! Seed (given or drawn)
        INTEGER*4, DIMENSION(:), ALLOCATABLE :: PUT ! Seed array
        REAL*8 ::       R               ! Random number
        CHARACTER*32 :: VAL             ! Value of ORACLE_SEED

        CALL GET_ENVIRONMENT_VARIABLE('ORACLE_SEED',VAL,STATUS=ST)
        IF (ST.EQ.0) READ(VAL,*,IOSTAT=ST)SEED
        IF (ST.NE.0) THEN
c...  No seed given : drawn from the default (random) generator state
           CALL RANDOM_SEED()
           CALL RANDOM_NUMBER(R)
           SEED = 1+INT(R*2.d9)
        END IF
        CALL RANDOM_SEED(SIZE=NS)
        ALLOCATE(PUT(NS))
        DO I = 1,NS
           PUT(I) = SEED+37*(I-1)
        END DO
        CALL RANDOM_SEED(PUT=PUT)
        DEALLOCATE(PUT)
        WRITE(SD,*)'Random seed (ORACLE_SEED) = ',SEED
c<<< [MOD M029]
c>>> [MOD M073] Copie dans logfile.dat retiree (deja sur SD)
c    AVANT :        WRITE(SDL,*)'Random seed (ORACLE_SEED) = ',SEED
c<<< [MOD M073]
c>>> [MOD M029] (suite)

        END
c<<< [MOD M029]
c>>> [MOD M064] Nombre de modeles gardes : ORACLE_NMODELS
C
C -----------------------------------------------------------------------------
C       Number of models kept after convergence : ORACLE_NMODELS
C       (environment variable) if given, else 50 000 ; rounded up to a
C       multiple of the number of chains, at least 100 per chain
C -----------------------------------------------------------------------------
C
        SUBROUTINE INIT_NMODELS()

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    ST,             ! Status
     &                  N               ! Number asked
        CHARACTER*32 :: VAL             ! Value of ORACLE_NMODELS

        N = 50000
        CALL GET_ENVIRONMENT_VARIABLE('ORACLE_NMODELS',VAL,STATUS=ST)
        IF (ST.EQ.0) THEN
           READ(VAL,*,IOSTAT=ST)N
           IF (ST.NE.0) THEN
              WRITE(SD,*)'Warning : ORACLE_NMODELS is not a number,',
     &             ' 50000 models kept'
              N = 50000
           END IF
        END IF
        NINFER = MAX((N+NCH-1)/NCH,100)
        NMAX = NINFER*NCH
        WRITE(SD,*)'Models kept (ORACLE_NMODELS) = ',NMAX
c<<< [MOD M064]
c>>> [MOD M073] Copie dans logfile.dat retiree (deja sur SD)
c    AVANT :        WRITE(SDL,*)'Models kept (ORACLE_NMODELS) = ',NMAX
c<<< [MOD M073]
c>>> [MOD M064] (suite)

        END
c<<< [MOD M064]
