c*************************************************************************
c                        KEP_UNIV.F
c*************************************************************************
c subroutine for solving kepler's equation using universal variables.
c
c             Input:
c                 dt            ==>  time step (real scalor)
c                 q            ==>  Periastron
c                 mu            ==>  Reduced mass of system (real scalor)
c                 alpha         ==>  energy (real scalor)
c             Output:
c                 s             ==> Universal variable
c                 c0,sc1,s2c2,s3c3      ==>  s^i*c_i's from p171-172
c                                       (real scalors)
c                 iflg          ==>  =0 if converged; !=0 if not
c

      SUBROUTINE KEP_UNIV(DT,Q,MU,ALPHA,S,C0,SC1,S2C2,S3C3)
     
      USE DATA

      IMPLICIT NONE 

c...  Inputs: 
      real*8 dt,q,mu,alpha

c...  Outputs:
      real*8 s,c0,sc1,s2c2,s3c3
      integer iflg,itnew

c...  Internals:
      real*8 st,fo,fn

c----
c...  Executable code 

c>>> [MOD M061] Orbite liee (alpha > 0) : equation de Kepler classique
c    en E (kepu_ellip), plus rapide pour toute excentricite et plus
c    precise ; repli sur la resolution universelle ci-dessous si elle
c    ne converge pas
        if (alpha.gt.0.d0) then
           call kepu_ellip(dt,q,mu,alpha,s,c0,sc1,s2c2,s3c3,iflg)
           if (iflg.eq.0) return
        endif

c<<< [MOD M061]
        call kepu_guess(dt,q,alpha,mu,s)
         
        st = s
c..     store initial guess for possible use later in
c..     laguerre's method, in case newton's method fails.

        itnew = 6
        call kepu_new(itnew,s,dt,q,mu,alpha,c0,sc1,s2c2,s3c3,iflg)
        if(iflg.ne.0) then
           call kepu_fchk(dt,q,mu,alpha,st,fo)
           call kepu_fchk(dt,q,mu,alpha,s,fn)
           if(abs(fo).lt.abs(fn)) then
               s = st 
           endif
           call kepu_lag(s,dt,q,mu,alpha,c0,sc1,s2c2,s3c3,iflg)
           if (iflg.ne.0) then
             call kepu_guess(dt,q,alpha,mu,s)
             itnew = 500
             call kepu_new(itnew,s,dt,q,mu,alpha,c0,sc1,s2c2,s3c3,iflg)
             if (iflg.ne.0) then
                WRITE(SD,*)'epic fail !',
     &                sngl(dt),sngl(q),sngl(mu),sngl(alpha)
c>>> [MOD M046] Arret en erreur (code 1), avec un message lisible :
c    avant, STOP sans code, comme un run reussi.
c    AVANT :               stop
                WRITE(SD,*)'Error : universal Kepler equation not ',
     &                     'solved (dt, q, mu, alpha above : NaN or ',
     &                     'extreme values). Check the starting orbit.'
                STOP 1
c<<< [MOD M046]
             end if
           end if
        endif

        return
        end    ! kep_univ
c----------------------------------------------------------------------
c>>> [MOD M061] nouvelles routines kepu_ellip et kepu_emsin
c*************************************************************************
c                        KEPU_ELLIP.F
c*************************************************************************
c Bound orbit (alpha > 0) : classical Kepler equation in the eccentric
c anomaly E, faster than the universal solver, then the same outputs
c as kep_univ :
c     n dt = E - e sin E,  n = alpha^(3/2)/mu,  e = 1 - q alpha/mu
c     s = E/sqrt(alpha), c0 = cos E, sc1 = sin E/sqrt(alpha),
c     s2c2 = (1-cos E)/alpha, s3c3 = (E-sin E)/alpha^(3/2)
c 1-cos E and E-sin E are computed without cancellation near the
c periastron (sin^2/(1+cos) and a series), and the equation is written
c f = (1-e) E + e (E-sin E) - n dt, accurate up to e -> 1.
c
c             Input:
c                 dt            ==>  time step (real scalor)
c                 q             ==>  Periastron
c                 mu            ==>  Reduced mass of system (real scalor)
c                 alpha         ==>  energy (real scalor), > 0
c             Output:
c                 s             ==>  Universal variable
c                 c0,sc1,s2c2,s3c3  ==>  s^i*c_i's, as kep_univ
c                 iflg          ==>  =0 if converged; =1 if not (the
c                                    caller then uses the universal
c                                    solver)

      subroutine kepu_ellip(dt,q,mu,alpha,s,c0,sc1,s2c2,s3c3,iflg)

      IMPLICIT NONE

c...  Inputs:
      real*8 dt,q,mu,alpha

c...  Outputs:
      real*8 s,c0,sc1,s2c2,s3c3
      integer iflg

c...  Internals:
      real*8, PARAMETER :: ECUT = 1.0d0, EPSD = 1.0d-5
      real*8, PARAMETER :: TWOPI = 6.2831853071795864769d0
      integer it
      real*8 e,sqa,am,turns,ea,sn,cs,ems,omc,f,fp,de

c----
c...  Executable code

      iflg = 1
      e = 1.d0 - q*alpha/mu
      if (e.ge.ECUT) return
      if (e.lt.0.d0) e = 0.d0
      sqa = sqrt(alpha)
c...  mean anomaly, brought back to [-pi,pi] (whole turns kept apart)
      am = alpha*sqa/mu*dt
      turns = anint(am/TWOPI)
      am = am - turns*TWOPI
c...  starting value (Danby)
      ea = am + sign(0.85d0*e,sin(am))
      do it = 1,30
         sn = sin(ea)
         cs = cos(ea)
         call kepu_emsin(ea,sn,ems)
         if (cs.gt.0.d0) then
            omc = sn*sn/(1.d0+cs)
         else
            omc = 1.d0-cs
         endif
         f = (1.d0-e)*ea + e*ems - am
         fp = (1.d0-e) + e*omc
         de = - f/fp
         de = - f/(fp + de*e*sn/2.0d0)
         de = - f/(fp + de*e*sn/2.0d0 + de*de*e*cs/6.0d0)
         ea = ea + de
c...     order 4 : |de| < 1e-5 |E| leaves an error ~ 1e-20 |E|
         if (abs(de).le.EPSD*abs(ea)) then
c...        final values at the converged E
            sn = sin(ea)
            cs = cos(ea)
            call kepu_emsin(ea,sn,ems)
            if (cs.gt.0.d0) then
               omc = sn*sn/(1.d0+cs)
            else
               omc = 1.d0-cs
            endif
            s = (ea + turns*TWOPI)/sqa
            c0 = cs
            sc1 = sn/sqa
            s2c2 = omc/alpha
            s3c3 = (ems + turns*TWOPI)/(alpha*sqa)
            iflg = 0
            return
         endif
      enddo

      return
      end    !    kepu_ellip

c------------------------------------------------------------------
c E - sin E without cancellation for small E (series for |E| < 1)

      subroutine kepu_emsin(ea,sn,ems)

      IMPLICIT NONE

      real*8 ea,sn,ems,x

      if (abs(ea).lt.1.d0) then
         x = ea*ea
         ems = ea*x*(1.d0-x*(1.d0-x*(1.d0-x*(1.d0-x*(1.d0-x*(1.d0-x*
     &         (1.d0-x*(1.d0-x/342.d0)/272.d0)/210.d0)/156.d0)
     &         /110.d0)/72.d0)/42.d0)/20.d0)/6.d0
      else
         ems = ea - sn
      endif

      return
      end    !    kepu_emsin
c----------------------------------------------------------------------
c<<< [MOD M061]
c*************************************************************************
c                        KEPU_NEW.F
c*************************************************************************
c subroutine for solving kepler's equation in universal variables.
c using NEWTON'S METHOD
c
c             Input:
c                 itnew         ==> Max it's
c                 s             ==>  inital value of universal variable
c                 dt            ==>  time step (real scalor)
c                 q             ==>  Periastron (real scalor)
c                 mu            ==>  Reduced mass of system (real scalor)
c                 alpha         ==>  energy (real scalor)
c             Output:
c                 s             ==>  final value of universal variable
c                 fp            ==>  f' from p170  
c                                       (real scalors)
c                 c0,c1,c2,c3      ==>  c's from p171-172
c                                       (real scalors)
c                 iflgn          ==>  =0 if converged; !=0 if not
c
c  H Beust 03 dec 2014 : add itnew parameter

      subroutine kepu_new(itnew,s,dt,q,mu,alpha,c0,sc1,s2c2,s3c3,iflgn)

      IMPLICIT NONE 

c...  Inputs: 
      real*8 s,dt,q,mu,alpha
      integer itnew

c...  Outputs:
      real*8 fp,c0,sc1,s2c2,s3c3
      integer iflgn

c...  Internals:
      real*8, PARAMETER :: DANBYB = 1.0d-13
      integer nc
      real*8 x,ds,c1,c2,c3
      real*8 f,fpp,fppp,fdt

c----
c...  Executable code 

      do nc=0,itnew
         x = s*s*alpha
         call kepu_stumpff(x,c0,c1,c2,c3)
         sc1 = c1*s 
         s2c2 = c2*s*s 
         s3c3 = c3*s*s*s
         f = q*sc1 + mu*s3c3 - dt
         fp = q*c0 + mu*s2c2
         fpp = (-q*alpha + mu)*sc1
         fppp = (- q*alpha + mu)*c0
         ds = - f/fp
         ds = - f/(fp + ds*fpp/2.0d0)
         ds = -f/(fp + ds*fpp/2.0d0 + ds*ds*fppp/6.0d0)
         s = s + ds
         fdt = f/dt

c..      quartic convergence
         if ((fdt*fdt.lt.DANBYB*DANBYB).or.(abs(ds).lt.DANBYB)) then 
             iflgn = 0
             return
         endif
c...     newton's method succeeded

        enddo

c..     newton's method failed
        iflgn = 1
        return

        end  ! kepu_new


c----------------------------------------------------------------------
c subroutine for the calculation of stumpff functions
c
c             Input:
c                 x             ==>  argument
c             Output:
c                 c0,c1,c2,c3   ==>  c's from p171-172
c                                       (real scalors)

      subroutine kepu_stumpff(x,c0,c1,c2,c3)

      IMPLICIT NONE 

c...  Inputs: 
      real*8 x

c...  Outputs:
      real*8 c0,c1,c2,c3

c...  Internals:
      integer n,i
      real*8 xm

c----
c...  Executable code 

      n = 0
      xm = 0.1d0
      do while(abs(x).ge.xm)
         n = n + 1
         x = x/4.0d0
      enddo

      c2 = (1.d0-x*(1.d0-x*(1.d0-x*(1.d0-x*(1.d0-x*(1.d0-x/182.d0)
     &       /132.d0)/90.d0)/56.d0)/30.d0)/12.d0)/2.d0
      c3 = (1.d0-x*(1.d0-x*(1.d0-x*(1.d0-x*(1.d0-x*(1.d0-x/210.d0)
     &       /156.d0)/110.d0)/72.d0)/42.d0)/20.d0)/6.d0
      c1 = 1.d0 - x*c3
      c0 = 1.d0 - x*c2

      if(n.ne.0) then
         do i=n,1,-1
            c3 = (c2 + c0*c3)/4.d0
            c2 = c1*c1/2.d0
            c1 = c0*c1
            c0 = 2.d0*c0*c0 - 1.d0
            x = x * 4.d0
          enddo
       endif

       return
       end     !   kepu_stumpff

c------------------------------------------------------------------
c*************************************************************************
c Initial guess for solving kepler's equation using universal variables.
c
c             Input:
c                 dt            ==>  time step (real scalor)
c                 q            ==>  periastron
c                 mu            ==>  Reduced mass of system (real scalor)
c                 alpha         ==>  energy (real scalor)

c             Output:
c                 s             ==>  initial guess for the value of 
c                                    universal variable
c

      subroutine kepu_guess(dt,q,alpha,mu,s)

      IMPLICIT NONE 

c...  Inputs: 
      real*8 dt,q,mu,alpha

c...  Inputs and Outputs:
      real*8 s

c...  Internals:
      integer iflg
      real*8 y,sy,cy,sigma,es
      real*8 x,a
      real*8 en,ec,e

c----
c...  Executable code 

        if (alpha.gt.0.0) then 
c...       find initial guess for elliptic motion

            if( dt/q .le. 0.4d0)  then
              s = dt/q
	      return
            else
              a = mu/alpha
              en = sqrt(mu/(a*a*a))
              e = 1.0d0 - q/a
              y = en*dt
              sigma = dsign(1.d0,e*sin(y))
              x = y + sigma*0.85d0*e
              s = x/sqrt(alpha)
	    endif

        else
c...       find initial guess for hyperbolic motion.
	   call kepu_p3solve(dt,q,mu,alpha,s,iflg)
	   if(iflg.ne.0) then
	      s = dt/q
	   endif
        endif

        return
        end     !   kepu_guess

c-------------------------------------------------------------------
c Returns the real root of cubic often found in solving kepler
c problem in universal variables.
c
c             Input:
c                 dt            ==>  time step (real scalar)
c                 q            ==>  Periastron
c                 mu            ==>  Reduced mass of system (real scalar)
c                 alpha         ==>  -Twice the binding energy (real scalar)
c             Output:
c                 s             ==>  solution of cubic eqn for the  
c                                    universal variable
c                 iflg          ==>  success flag ( = 0 if O.K.) (integer)
c

      subroutine kepu_p3solve(dt,q,mu,alpha,s,iflg)

      IMPLICIT NONE 

c...  Inputs: 
      real*8 dt,q,mu,alpha

c...  Outputs:
      integer iflg
      real*8 s

c...  Internals:
      real*8 denom,a0,a1,qs,r,sq2,sq,p1,p2

c----
c...  Executable code 

c>>> [MOD M058] C10 : f(s) ~ q*s+(mu-alpha*q)*s**3/6 au periastre :
c    le terme mu manquait (Swift, drift_kepu_p3solve, avec r0 = q)
c    AVANT : 	denom = - alpha*q/6.d0
	denom = (mu-alpha*q)/6.d0
c<<< [MOD M058]
	a1 = q/denom
	a0 =-dt/denom

	qs = a1/3.d0
	r = -a0/2.d0
	sq2 = qs**3 + r**2

	if( sq2 .ge. 0.d0) then
	   sq = sqrt(sq2)

	   if ((r+sq) .le. 0.d0) then
	      p1 =  -(-(r + sq))**(1.d0/3.d0)
	   else
	      p1 = (r + sq)**(1.d0/3.d0)
	   endif
	   if ((r-sq) .le. 0.d0) then
	      p2 =  -(-(r - sq))**(1.d0/3.d0)
	   else
	      p2 = (r - sq)**(1.d0/3.d0)
	   endif

	   iflg = 0
	   s = p1 + p2

	else
	   iflg = 1
	   s = 0.d0
	endif

        return
        end     !   kepu_p3solve
c-------------------------------------------------------------------
c*************************************************************************
c                        KEPU_FCHK.F
c*************************************************************************
c Returns the value of the function f of which we are trying to find the root
c in universal variables.
c
c             Input:
c                 dt            ==>  time step (real scalar)
c                 q            ==>  Periastron
c                 mu            ==>  Reduced mass of system (real scalar)
c                 alpha         ==>  Twice the binding energy (real scalar)
c                 s             ==>  Approx. root of f 
c             Output:
c                 f             ==>  function value ( = 0 if O.K.) (integer)
c

      subroutine kepu_fchk(dt,q,mu,alpha,s,f)

      IMPLICIT NONE 

c...  Inputs: 
      real*8 dt,q,mu,alpha,s

c...  Outputs:
      real*8 f

c...  Internals:
      real*8  x,c0,c1,c2,c3

c----
c...  Executable code 

        x=s*s*alpha
        call kepu_stumpff(x,c0,c1,c2,c3)
        f = q*s*c1 + mu*s*s*s*c3 - dt

        return
        end     !   kepu_fchk
c-------------------------------------------------------------------
c subroutine for solving kepler's equation in universal variables.
c using LAGUERRE'S METHOD
c
c             Input:
c                 s             ==>  inital value of universal variable
c                 dt            ==>  time step (real scalor)
c                 q            ==>  Periastron
c                 mu            ==>  Reduced mass of system (real scalor)
c                 alpha         ==>  energy (real scalor)
c             Output:
c                 s             ==>  final value of universal variable
c                 c1,c2,c3      ==>  c's from p171-172
c                                       (real scalors)
c                 iflgn          ==>  =0 if converged; !=0 if not
c
c  H. Beust 03 dec 2014 : fixed bug : -40.0 -> -q in fpp


      subroutine kepu_lag(s,dt,q,mu,alpha,c0,sc1,s2c2,s3c3,iflg)

      implicit none

c...  Inputs: 
      real*8 s,dt,q,mu,alpha

c...  Outputs:
      real*8 c0,sc1,s2c2,s3c3
      integer iflg

c...  Internals:
      integer, PARAMETER :: NLAG2 = 400
      real*8, PARAMETER :: DANBYB = 1.0d-13
      integer nc,ncmax
      real*8 ln
      real*8 x,fp,fpp,ds,f,c1,c2,c3
      real*8 fdt

      integer NTMP
      parameter(NTMP=NLAG2+1)

c----
c...  Executable code 

c...    To get close approch needed to take lots of iterations if alpha<0
        if(alpha.lt.0.0) then
           ncmax = NLAG2
        else
           ncmax = NLAG2
        endif

        ln = 5.0d0
c...    start laguere's method
        do nc =0,ncmax
           x = s*s*alpha
           call kepu_stumpff(x,c0,c1,c2,c3)
           sc1 = c1*s 
           s2c2 = c2*s*s 
           s3c3 = c3*s*s*s
           f = q*sc1 + mu*s3c3 - dt
           fp = q*c0 + mu*s2c2
           fpp = (-q*alpha + mu)*sc1
           ds = - ln*f/(fp + dsign(1.d0,fp)*sqrt(abs((ln - 1.0)*
     &       (ln - 1.0)*fp*fp - (ln - 1.0)*ln*f*fpp)))
           s = s + ds

           fdt = f/dt

c..        quartic convergence
           if ((fdt*fdt.lt.DANBYB*DANBYB).or.(abs(ds).lt.DANBYB)) then 
             iflg = 0
             return
           endif
c...      Laguerre's method succeeded
        enddo

        iflg = 2

        return

        end    !    kepu_lag


      
C      
C -----------------------------------------------------------------------------
C     Eccentricity function used for Parameter #7 : f(e)*s
C-----------------------------------------------------------------------------
C
        SUBROUTINE ECC_FUNC(E,F,DF)

        USE DATA

        IMPLICIT NONE

        REAL*8 ::
     &       E,                 ! Eccentricity
     &       F,                 ! Multiplicative function
     &       DF,                ! Derivative
     &       EXM,EX,EXF,DENO    ! Internals   

        INTEGER*4, PARAMETER :: XE = 2 ! Exponent
        REAL*8, PARAMETER :: FAC = 10.d0 ! Multiplicative factor
        
        EXM = E**(XE-1)
        EX = EXM*E
        EXF = FAC*EX
        DENO = 1.d0/(1.d0+EXF)
        F = EXF*DENO        
        DF = FAC*XE*EXM*DENO*DENO
        END        
C      
C -----------------------------------------------------------------------------
C     Compute MAP = p(data|orb)*prior(orb)
C                = prior(orb)*exp(-Chi2/2)*Product(1/sqrt(j^2+j0^2))
C     To avoid over/underflow problem, this function computes FMAP = ln(MAP)  
C-----------------------------------------------------------------------------
C
        REAL*8 FUNCTION COMPUTE_MAP(P,CHI2)

        USE DATA

        IMPLICIT NONE
c>>> [MOD G024] Loi a priori des fractions du flux libres (beta du point)
        REAL*8 ::       GAIA_BCHI2      ! -2 ln(prior) of the fractions
        REAL*8, DIMENSION(NPLA) :: BP   ! Fractions of the point
c<<< [MOD G024]

        REAL*8, DIMENSION(NPLA) :: MTOT         ! Dynamical masses 
        REAL*8, DIMENSION(NPAR) :: P            ! Parameters
        REAL*8 ::       FMAP,           ! MAP probability
     &                  P1,P2,P3,P4,P5,P6,P7, ! Parameters
     &                  Q,              ! Periastron
     &                  UP2,            ! 1/Period^2
     &                  SI2,            ! sin(i/2)^2, then sin(i)^2
     &                  MUF,LMUF,       ! Prior condition & ln
     &                  SIGJV,SIGJV2,SIGV2P, ! Velocity Jitter
     &                  MSTAR,          ! Stellar mass
     &                  CHI2            ! CHI2
        INTEGER*4 ::    I,J,IV,DKAL
c>>> [MOD G005] Gaia : fonction du jitter Gaia
        REAL*8 ::       GAIA_LNPRIOR    ! Gaia jitter prior
c<<< [MOD G005]
c>>> [MOD G018] Parallaxe libre : loi a priori (fonction)
        REAL*8 ::       PLX_CHI2        ! -2 ln(prior) of the parallax
c<<< [MOD G018]
c>>> [MOD M063] Excentricite (densite de la phase)
        REAL*8 ::       EXCM            ! Eccentricity
c<<< [MOD M063]
c>>> [MOD M068] Orbites non liees (flyby.f)
        REAL*8 ::       FLYBY_LNPRIOR   ! ln of their factor
c<<< [MOD M068]
c>>> [MOD P003] Parametrisations polaires
        REAL*8 ::       SIGP,           ! Mass inside the orbit
     &                  XNQ,XE,XCI,XSI, ! Elements of the orbit
     &                  XCOM,XSOM,XCO,XSO,XDT,XJ ! (some unused)
        LOGICAL ::      OKP,            ! Valid parameters (unused)
     &                  PTYP_POLAIRE    ! Polar type (function)
c<<< [MOD P003]
        
c...     MAP = exp(-Chi2/2)

        FMAP = -0.5d0*CHI2
        IF (MULTIPLA) MSTAR = EXP(P(NPAR))
c>>> [MOD M014] Prior logarithmique par defaut sur m0 (1/m0), comme
c    pour les autres grandeurs d'echelle (a ou q, P ou Pq)
        IF (MULTIPLA) FMAP = FMAP-P(NPAR) ! *1/m0 -> -ln(m0)
c<<< [MOD M014]
        DO I = 1,NPLA
          DKAL = NEL*(I-1)
c>>> [MOD P003] Parametrisations polaires : meme loi a priori par defaut,
c    sin(i)/(q Pq) x 1/P (M063), calculee depuis les elements (PARAM_ORB)
          IF (PTYP(I).NE.0) THEN
             IF (.NOT.PTYP_POLAIRE(PTYP(I))) CALL PARAM_ABSENTE(I)
             SIGP = STAR%MASS
             IF (MULTIPLA) SIGP = MSTAR
             IF (I.GT.1) SIGP = MTOT(I-1)
             CALL PARAM_ORB(PTYP(I),P(DKAL+1:DKAL+NEL),SIGP,Q,XNQ,
     &            XE,XCI,XSI,XCOM,XSOM,XCO,XSO,XDT,MTOT(I),XJ,OKP)
c<<< [MOD P003]
c>>> [MOD P004] Cartesien : e >= 1 possible, densite de la phase 1/Pq
c    AVANT :              FMAP = FMAP+LOG(XSI)-LOG(Q)-2.d0*LOG(DPI/XNQ)
c    AVANT :      &            +1.5d0*LOG(1.d0-XE)
             FMAP = FMAP+LOG(XSI)-LOG(Q)-2.d0*LOG(DPI/XNQ)
             IF (XE.LT.1.d0) FMAP = FMAP+1.5d0*LOG(1.d0-XE)
c<<< [MOD P004]
c>>> [MOD M068] Orbites non liees : facteur de flyby.f
             FMAP = FMAP+FLYBY_LNPRIOR(XE,Q,MTOT(I))
c<<< [MOD M068]
c>>> [MOD P003] (suite)
             CYCLE
          END IF
c<<< [MOD P003]
          P1 = P(DKAL+1)
          P2 = P(DKAL+2)
          P3 = P(DKAL+3)
          P4 = P(DKAL+4)
          P5 = P(DKAL+5)
          P6 = P(DKAL+6)
          P7 = P(DKAL+7)
c>>> [MOD M011] Lambda : P6,P7 = (cos,sin)(lambda)/Pq
c    AVANT :           UP2 = EXP(-2.d0*P6)  !  1/Period^2
          UP2 = P6*P6+P7*P7  !  1/Period^2
c<<< [MOD M011]
          Q = EXP(P1)          ! Period
          SI2 = (P4*P4+P5*P5) ! sin(i/2)^2
          SI2 = 4.d0*SI2*(1.d0-SI2)  ! sin(i)^2
          MTOT(I) = (Q**3)*DPI*DPI*UP2 ! n^2*q^3
          
          FMAP = FMAP+0.5d0*LOG(SI2*UP2)-P1 ! *sin(i)/P -> ln
c                                       -P1 => -ln(q) (*1/q, log prior)
c>>> [MOD M063] Phase : anomalie moyenne uniforme pour une orbite liee,
c    densite 1/P par unite de tp (et non 1, qui revenait a une loi
c    uniforme en Pq au lieu de logarithmique) ; 1/Pq si e >= 1
          EXCM = SQRT(P2*P2+P3*P3)
          FMAP = FMAP+0.5d0*LOG(UP2)                  ! *1/Pq
          IF (EXCM.LT.1.d0) FMAP = FMAP+1.5d0*LOG(1.d0-EXCM) ! 1/P
c<<< [MOD M063]
c>>> [MOD M068] Orbites non liees : facteur de flyby.f
          FMAP = FMAP+FLYBY_LNPRIOR(EXCM,Q,MTOT(I))
c<<< [MOD M068]
        END DO

c...  Taking into account priors on masses in FMAP (+ln(prior(m)))    
        DO J = 0,NPRIOR            
           MUF = SUM(MPRIOR(J)%BCOF(1:NPLA)*MTOT(1:NPLA))
           IF (MULTIPLA) MUF = MUF+MPRIOR(J)%BCOF(0)*MSTAR
           CALL USER_PRIOR_MAP(J,FMAP,MUF)
        END DO

        IF (RADVEL.AND.(JITNUM.EQ.1)) THEN
           SIGJV = EXP(P(NEL*NPLA+2))
           SIGJV2 = SIGJV*SIGJV
c...  Taking into account prior on Stellar Jitter in FMAP (*1/(j+j0)) -> ln
           FMAP = FMAP-LOG(SIGJV+SIGV0)
c...  Taking into account effect of Stallar Jitter in p(data|model)
c...      = Product(1/sqrt(j^2+sig_i^2)) => -sum(1/2*ln(j^2+sig_i^2)
c...               => -sum(1/2*ln(1+j^2/sig_i^2)) (normalization)  
           FMAP = FMAP
     &        -0.5d0*SUM(LOG(1.d0+SIGJV2/STAR%SIGV2(1:STAR%NDATVR)))

        END IF
        
c>>> [MOD G005] Gaia : prior et normalisation du jitter Gaia
        IF (ISDATA(4)) FMAP = FMAP+GAIA_LNPRIOR(P(NPAR-NGAIA:NPAR-1))
c<<< [MOD G005]
c>>> [MOD G018] Parallaxe libre : loi a priori gaussienne
        FMAP = FMAP-0.5d0*PLX_CHI2(NPAR,P)
c<<< [MOD G018]
c>>> [MOD G024] Loi a priori des fractions du flux libres
        IF (ISDATA(4).AND.(NBFREE.GT.0)) THEN
           CALL GAIA_BETAP(P,BP)
           FMAP = FMAP-0.5d0*GAIA_BCHI2(BP)
        END IF
c<<< [MOD G024]
        COMPUTE_MAP = FMAP

        END

C
C -----------------------------------------------------------------------------
C       Just compute Chi^2, universal veriables version
C -----------------------------------------------------------------------------
C
        SUBROUTINE CHI2SEUL(P,CHI2)

        USE DATA

        IMPLICIT NONE

        REAL*8, DIMENSION(NPLA) ::
     &                  QQ,             ! Periastron
     &                  TP,             ! Tps de passage au periastre
     &                  NN,             ! Maen motion wrt q
     &                  GM,             ! Dynamical masses
     &                  EXC,EXQ,        ! eccentricities (EXQ useless here)
     &                  CW,SW,CP,SP,    ! cos,sin (omega+Omega,omega-Omega)
     &                  CI2,SI2,        ! cos^2(i/2), sin^2(i/2)
     &                  COM,SOM,CO,SO,  ! cos,sin (omega,Omega)
     &                  CI,SI,          ! cos(i), sin(i)
     &                  MUF,            ! Planet masses
     &                  MFRAC,          ! Fractional masses
     &                  AMX,AMY,        ! Partial radial velocity amplitudes 
     &                  AMPX,AMPY,      ! Same x MFRAC
     &                  POSX,POSY       ! Fitted positions
        REAL*8, DIMENSION(2,NPLA) ::
     &                  E1,E2           ! Vecteurs de la base propre
        REAL*8 ::       P(NPAR),        ! Parameters
     &                  V0,             ! Offset velocity
     &                  SIGJV,          ! Velocity Jitter
     &                  VRAD,           ! Radial velocity
     &                  SIGMA,          ! Cumulative mass
     &                  DX,DY,          ! Astrometric differences
     &                  DV,             ! Radial velocity difference   
     &                  CHI2            ! CHI2
        INTEGER*4       K,I
c>>> [MOD G002] Gaia : variables de la contribution au chi2
        REAL*8 ::       SX,SY,          ! Star / barycentre (AU)
     &                  DW,             ! Along-scan difference (mas)
     &                  GAIA_WMOD,      ! Gaia model (function)
     &                  SJW2            ! Gaia jitter^2 (G005)
c<<< [MOD G002]
c>>> [MOD G008] Gaia + astrometrie relative : parallaxe ajustee
        REAL*8 ::       SPLX            ! Fitted / input parallax
c<<< [MOD G008]
c>>> [MOD G018] Parallaxe libre : indice (fonction)
        INTEGER*4 ::    IPLX
c<<< [MOD G018]
c>>> [MOD G024] Fractions du flux de ce point (locales : les chaines
c    tournent en parallele, GBETA est commun aux threads)
        REAL*8 ::       BL(NPLA)        ! Flux fractions of this point
c<<< [MOD G024]
        
        CHI2 = 0.d0
        SIGJV = 0.d0
        CALL ELEMENTS(P(1:NPAR),NN,QQ,EXC,EXQ,CW,SW,CI2,SI2,CP,SP,
     &                                CI,SI,COM,SOM,CO,SO,TP,MUF)
        MFRAC = 0.d0
        IF (MULTIPLA) THEN
           SIGMA = EXP(P(NPAR))
c...  Compute fractional masses
           DO I=1,NPLA
              SIGMA = SIGMA+MUF(I)
              GM(I) = SIGMA
              MFRAC(I) = MUF(I)/SIGMA
           END DO
c>>> [MOD M005] B5 : sans MULTIPLA (une orbite), GM n'etait pas rempli
c    AVANT : pas de branche ELSE
        ELSE
           GM = MUF
c<<< [MOD M005]
        END IF
c...  Define vectors & amplitudes (formulas differ depending on whether
c...                             there are radial velocities or not)        
        IF (RADVEL) THEN
           IF (ISDATA(2)) THEN              
              V0 = P(NEL*NPLA+1)
              IF (JITNUM.EQ.1) SIGJV = EXP(P(NEL*NPLA+2))
           END IF
           E1(1,:) = COM*CO-SOM*CI*SO
           E1(2,:) = COM*SO+SOM*CI*CO
           E2(1,:) = -SOM*CO-COM*CI*SO
           E2(2,:) = -SOM*SO+COM*CO*CI
c           AMS = -NN*A*SI*SOM
c           AMC = +NN*A*SI*EXQ*COM
c           AMPS = AMS*MFRAC
c           AMPC = AMC*MFRAC
c>>> [MOD M005] B6 : sin(i) manquait, et AMX prenait SIGMA au lieu de GM
c    AVANT :      AMX = -SIGMA*SOM
c    AVANT :      AMY = SQRT(QQ*GM*(1.d0+EXC))*COM
           AMX = -GM*SI*SOM
           AMY = SQRT(QQ*GM*(1.d0+EXC))*SI*COM
c<<< [MOD M005]
           AMPX = AMX*MFRAC
           AMPY = AMY*MFRAC
        ELSE
           E1(1,:) = CI2*CW+SI2*CP
           E1(2,:) = CI2*SW-SI2*SP
           E2(1,:) = -CI2*SW-SI2*SP
           E2(2,:) = CI2*CW-SI2*CP           
        END IF

c...  Contribution of HCI (type 1 data) to Chi2        
c>>> [MOD G008] Gaia : positions relatives (en au a la parallaxe
c    d'entree STAR%PARX) comparees au modele x parallaxe ajustee/PARX
        SPLX = 1.d0
c<<< [MOD G008]
c>>> [MOD G018] Parallaxe libre sans Gaia : meme facteur
c    AVANT :         IF (ISDATA(4)) SPLX = P(NPAR-NGAIA+4)/STAR%PARX
        IF (IPLX(NPAR).GT.0) SPLX = P(IPLX(NPAR))/STAR%PARX
c<<< [MOD G018]
        DO I = 1,NPLA
          DO K = 1,PLA(I)%NDATAS
             CALL POSFITS(PLA(I)%TAS(K),GM,
     &                    NN,QQ,EXC,E1,E2,TP,MFRAC,POSX,POSY)
c>>> [MOD G008] Gaia : modele x parallaxe ajustee/PARX
c    AVANT :              DX = (PLA(I)%X(K)-POSX(I))*PLA(I)%SIGXM1(K)
c    AVANT :              DY = (PLA(I)%Y(K)-POSY(I))*PLA(I)%SIGYM1(K)       
             DX = (PLA(I)%X(K)-SPLX*POSX(I))*PLA(I)%SIGXM1(K)
             DY = (PLA(I)%Y(K)-SPLX*POSY(I))*PLA(I)%SIGYM1(K)
c<<< [MOD G008]
             CHI2 = CHI2 +
     &      (DX*DX+DY*DY-2.d0*PLA(I)%RHOXY(K)*DX*DY)*PLA(I)%UFAC(K)
          END DO
        END DO

c...  Contribution of RV's (type 2 & 3 data) to Chi2.
c...        Note use of jitter (=0 if no jitter)
        IF (RADVEL) THEN
           IF (ISDATA(2)) THEN
              DO K = 1,STAR%NDATVR
                 CALL VFITS(STAR%TVR(K),GM,QQ,NN,V0,
     &                                      AMPX,AMPY,EXC,TP,VRAD)
                 DV = STAR%V(K)-VRAD
                 CHI2 = CHI2 + DV*DV/(STAR%SIGV2(K)+SIGJV*SIGJV)           
              END DO
           END IF
           IF (ISDATA(3)) THEN              
              DO I = 1,NPLA
                 DO K = 1,PLA(I)%NDATVR
                    CALL VFITSP(I,PLA(I)%TVR(K),GM,QQ,NN,AMPX,AMPY,
     &                              AMX(I),AMY(I),EXC,TP,VRAD)
                    DV = PLA(I)%V(K)-VRAD
                    CHI2 = CHI2 + DV*DV*PLA(I)%SIGVM2(K)
                 END DO
              END DO           
           END IF
        END IF
        
c>>> [MOD G002] Contribution of Gaia along-scan data (type 4) to Chi2
        IF (ISDATA(4)) THEN
c<<< [MOD G002]
c>>> [MOD G024] Fractions du flux libres : MFRAC-DELTA (P du MCMC)
           CALL GAIA_BETAMC(P(NPAR-NGAIA:NPAR-1),MFRAC,BL)
c<<< [MOD G024]
c>>> [MOD G002] (suite)
           SJW2 = 0.d0
           IF (JITWNUM.EQ.1) SJW2 = EXP(2.d0*P(NPAR-1))
           DO K = 1,STAR%NDATAS
              CALL POSFITS(STAR%TAS(K),GM,
     &                 NN,QQ,EXC,E1,E2,TP,MFRAC,POSX,POSY)
c<<< [MOD G002]
c>>> [MOD G024] fractions locales
c    AVANT : CALL GAIA_STAR(POSX,POSY,MFRAC,SX,SY)
              CALL GAIA_STARB(POSX,POSY,MFRAC,BL,SX,SY)
c<<< [MOD G024]
c>>> [MOD G002] (suite)
              DW = STAR%W(K)-GAIA_WMOD(K,P(NPAR-NGAIA:NPAR-1),SX,SY)
              CHI2 = CHI2+DW*DW/(STAR%SIGW(K)**2+SJW2)
           END DO
        END IF
c<<< [MOD G002]
        END
      
c>>> [MOD P002] nouvelles routines (CHI2MARG, LIN_INIT, CHOL_LIN)
C
C -----------------------------------------------------------------------------
C       Chi^2 for the MCMC, linear parameters integrated out, universal
C       variables version. At fixed orbits and jitters, the model is
C       linear in : V0 (stellar RV) ; DRA,DDEC,MURA,MUDEC,PLX[,DNU] (Gaia),
C       the parallax also scaling the relative astrometry (G008). With a
C       flat prior, the integral of the likelihood over them is gaussian :
C         -2 ln L_int = Chi2_min + ln det(A)  (+ constant)
C       A = normal matrix, Chi2_min = Chi2 at the least squares solution
C       XH. CHI2 returns -2 ln L_int (MCMC acceptance). The linear
C       parameters of P are then drawn in their conditional law,
C       X = XH + L^-T Z (A = L L^T, Z normal) : P is a draw of the joint
C       law (its own Chi2, CHI2SEUL, is Chi2_min + Z.Z). The parallax is
C       drawn again if negative (at most 100 times).
C       Without integrated parameters (LININT false) : CHI2SEUL.
C -----------------------------------------------------------------------------
C
        SUBROUTINE CHI2MARG(P,CHI2)

        USE DATA

        IMPLICIT NONE

        REAL*8, DIMENSION(NPLA) ::
     &                  QQ,             ! Periastron
     &                  TP,             ! Tps de passage au periastre
     &                  NN,             ! Mean motion wrt q
     &                  GM,             ! Dynamical masses
     &                  EXC,EXQ,        ! eccentricities (EXQ useless here)
     &                  CW,SW,CP,SP,    ! cos,sin (omega+Omega,omega-Omega)
     &                  CI2,SI2,        ! cos^2(i/2), sin^2(i/2)
     &                  COM,SOM,CO,SO,  ! cos,sin (omega,Omega)
     &                  CI,SI,          ! cos(i), sin(i)
     &                  MUF,            ! Planet masses
     &                  MFRAC,          ! Fractional masses
     &                  AMX,AMY,        ! Partial radial velocity amplitudes
     &                  AMPX,AMPY,      ! Same x MFRAC
     &                  POSX,POSY       ! Fitted positions
        REAL*8, DIMENSION(2,NPLA) ::
     &                  E1,E2           ! Vecteurs de la base propre
        REAL*8 ::       P(NPAR),        ! Parameters
     &                  SIGJV,          ! Velocity Jitter
     &                  VRAD,           ! Radial velocity
     &                  SIGMA,          ! Cumulative mass
     &                  DX,DY,          ! Astrometric differences
     &                  DV,             ! Radial velocity difference
     &                  CHI2,           ! -2 ln L_int (output)
     &                  LNDET,          ! ln det of the normal matrices
     &                  SX,SY,          ! Star / barycentre (AU)
     &                  SJW2,           ! Gaia jitter^2
     &                  T,              ! Time from T0 (years)
     &                  AV,BV,V0H,      ! V0 : normal eq., solution
     &                  AG(6,6),        ! Gaia : normal matrix
     &                  LG(6,6),        ! Its Cholesky factor
     &                  BG(6),          ! Right-hand side
     &                  XG(6),          ! Least squares solution
     &                  DG(6),          ! Derivatives of the model
     &                  Z(6),           ! Normal numbers, then draw
     &                  R               ! Normal number
        REAL*8, DIMENSION(:), ALLOCATABLE ::
     &                  RV,WV,          ! V0 : residuals (V0=0), weights
     &                  WG              ! Gaia : weights
        REAL*8, DIMENSION(:,:), ALLOCATABLE ::
     &                  DGK,            ! Gaia : derivatives per datum
     &                  REL             ! Relative astrometry, scaled
        INTEGER*4 ::    K,I,J,NR,NL,IG,NTRY
        LOGICAL ::      OK              ! False if A not positive
c<<< [MOD P002]
c>>> [MOD G018] Parallaxe libre sans Gaia : equation normale, tirage
        REAL*8 ::       AP,BP,          ! Normal equation (parallax)
     &                  XP,ZP           ! Its solution, its draw
        INTEGER*4 ::    IPX,IPLX        ! Its index, function
c<<< [MOD G018]
c>>> [MOD M076] ln Phi (fonction)
        REAL*8 ::       LNPHI           ! ln of the normal CDF
c<<< [MOD M076]
c>>> [MOD G024] Fractions du flux de ce point (locales : les chaines
c    tournent en parallele, GBETA est commun aux threads)
        REAL*8 ::       BL(NPLA)        ! Flux fractions of this point
c<<< [MOD G024]
c>>> [MOD P002] (suite)

        IF (.NOT.LININT) THEN
           CALL CHI2SEUL(P,CHI2)
           RETURN
        END IF

c...  Orbits, masses, vectors and amplitudes : as in CHI2SEUL
        CHI2 = 0.d0
        LNDET = 0.d0
        SIGJV = 0.d0
        CALL ELEMENTS(P(1:NPAR),NN,QQ,EXC,EXQ,CW,SW,CI2,SI2,CP,SP,
     &                                CI,SI,COM,SOM,CO,SO,TP,MUF)
        MFRAC = 0.d0
        IF (MULTIPLA) THEN
           SIGMA = EXP(P(NPAR))
           DO I=1,NPLA
              SIGMA = SIGMA+MUF(I)
              GM(I) = SIGMA
              MFRAC(I) = MUF(I)/SIGMA
           END DO
        ELSE
           GM = MUF
        END IF
        IF (RADVEL) THEN
           IF (ISDATA(2).AND.(JITNUM.EQ.1)) SIGJV = EXP(P(NEL*NPLA+2))
           E1(1,:) = COM*CO-SOM*CI*SO
           E1(2,:) = COM*SO+SOM*CI*CO
           E2(1,:) = -SOM*CO-COM*CI*SO
           E2(2,:) = -SOM*SO+COM*CO*CI
           AMX = -GM*SI*SOM
           AMY = SQRT(QQ*GM*(1.d0+EXC))*SI*COM
           AMPX = AMX*MFRAC
           AMPY = AMY*MFRAC
        ELSE
           E1(1,:) = CI2*CW+SI2*CP
           E1(2,:) = CI2*SW-SI2*SP
           E2(1,:) = -CI2*SW-SI2*SP
           E2(2,:) = CI2*CW-SI2*CP
        END IF

c...  Relative astrometry. With Gaia, the model is PLX/PARX x position
c...  (G008) : scaled data (1,2) and model at PLX = 1 (3,4) kept, with
c...  the correlation (5) and its factor (6)
        NR = 0
c<<< [MOD P002]
c>>> [MOD G018] Parallaxe libre sans Gaia : positions gardees aussi
c    AVANT :         IF (ISDATA(4)) ALLOCATE(REL(6,SUM(PLA(1:NPLA)%NDATAS)))
        IPX = IPLX(NPAR)
        IF (IPX.GT.0) ALLOCATE(REL(6,SUM(PLA(1:NPLA)%NDATAS)))
c<<< [MOD G018]
c>>> [MOD P002] (suite)
        DO I = 1,NPLA
          DO K = 1,PLA(I)%NDATAS
             CALL POSFITS(PLA(I)%TAS(K),GM,
     &                    NN,QQ,EXC,E1,E2,TP,MFRAC,POSX,POSY)
c<<< [MOD P002]
c>>> [MOD G018] Parallaxe libre sans Gaia : positions gardees aussi
c    AVANT :              IF (ISDATA(4)) THEN
             IF (IPX.GT.0) THEN
c<<< [MOD G018]
c>>> [MOD P002] (suite)
                NR = NR+1
                REL(1,NR) = PLA(I)%X(K)*PLA(I)%SIGXM1(K)
                REL(2,NR) = PLA(I)%Y(K)*PLA(I)%SIGYM1(K)
                REL(3,NR) = POSX(I)*PLA(I)%SIGXM1(K)/STAR%PARX
                REL(4,NR) = POSY(I)*PLA(I)%SIGYM1(K)/STAR%PARX
                REL(5,NR) = PLA(I)%RHOXY(K)
                REL(6,NR) = PLA(I)%UFAC(K)
             ELSE
                DX = (PLA(I)%X(K)-POSX(I))*PLA(I)%SIGXM1(K)
                DY = (PLA(I)%Y(K)-POSY(I))*PLA(I)%SIGYM1(K)
                CHI2 = CHI2 +
     &      (DX*DX+DY*DY-2.d0*PLA(I)%RHOXY(K)*DX*DY)*PLA(I)%UFAC(K)
             END IF
          END DO
        END DO

c...  Relative radial velocities (type 3) : as in CHI2SEUL
        IF (RADVEL.AND.ISDATA(3)) THEN
           DO I = 1,NPLA
              DO K = 1,PLA(I)%NDATVR
                 CALL VFITSP(I,PLA(I)%TVR(K),GM,QQ,NN,AMPX,AMPY,
     &                              AMX(I),AMY(I),EXC,TP,VRAD)
                 DV = PLA(I)%V(K)-VRAD
                 CHI2 = CHI2 + DV*DV*PLA(I)%SIGVM2(K)
              END DO
           END DO
        END IF

c...  Stellar radial velocities (type 2) : V0 integrated
        IF (RADVEL.AND.ISDATA(2)) THEN
           ALLOCATE(RV(STAR%NDATVR))
           ALLOCATE(WV(STAR%NDATVR))
           AV = 0.d0
           BV = 0.d0
           DO K = 1,STAR%NDATVR
              CALL VFITS(STAR%TVR(K),GM,QQ,NN,0.d0,
     &                                   AMPX,AMPY,EXC,TP,VRAD)
              RV(K) = STAR%V(K)-VRAD
              WV(K) = 1.d0/(STAR%SIGV2(K)+SIGJV*SIGJV)
              AV = AV+WV(K)
              BV = BV+WV(K)*RV(K)
           END DO
           V0H = BV/AV
           DO K = 1,STAR%NDATVR
              CHI2 = CHI2+WV(K)*(RV(K)-V0H)**2
           END DO
           LNDET = LNDET+LOG(AV)
           CALL GASDEV(R)
           P(NEL*NPLA+1) = V0H+R/SQRT(AV)
           DEALLOCATE(RV,WV)
        END IF

c<<< [MOD P002]
c>>> [MOD G018] Parallaxe libre sans Gaia : integree comme avec Gaia,
c    sa loi a priori gaussienne comptee comme une mesure de plus
c    (moyenne STAR%PARX, ecart-type SIGPLX) ; tiree positive
        IF (PLXLIB) THEN
c<<< [MOD G018]
c>>> [MOD G020] Sans loi a priori (SIGPLX < 0) : les donnees seules
c    AVANT :            AP = 1.d0/SIGPLX**2
c    AVANT :            BP = STAR%PARX/SIGPLX**2
           AP = 0.d0
           BP = 0.d0
           IF (SIGPLX.GT.0.d0) THEN
              AP = 1.d0/SIGPLX**2
              BP = STAR%PARX/SIGPLX**2
           END IF
c<<< [MOD G020]
c>>> [MOD G018] (suite)
           DO J = 1,NR
              AP = AP+REL(6,J)*(REL(3,J)**2+REL(4,J)**2
     &             -2.d0*REL(5,J)*REL(3,J)*REL(4,J))
              BP = BP+REL(6,J)*(REL(1,J)*REL(3,J)
     &             +REL(2,J)*REL(4,J)-REL(5,J)
     &             *(REL(1,J)*REL(4,J)+REL(2,J)*REL(3,J)))
           END DO
           XP = BP/AP
c<<< [MOD G018]
c>>> [MOD G020] Terme de la loi a priori seulement s'il y en a une
c    AVANT :            CHI2 = CHI2+((XP-STAR%PARX)/SIGPLX)**2
           IF (SIGPLX.GT.0.d0) CHI2 = CHI2+((XP-STAR%PARX)/SIGPLX)**2
c<<< [MOD G020]
c>>> [MOD G018] (suite)
           DO J = 1,NR
              DX = REL(1,J)-XP*REL(3,J)
              DY = REL(2,J)-XP*REL(4,J)
              CHI2 = CHI2+(DX*DX+DY*DY-2.d0*REL(5,J)*DX*DY)*REL(6,J)
           END DO
           LNDET = LNDET+LOG(AP)
c<<< [MOD G018]
c>>> [MOD M076] Integrale sur PLX > 0 seulement : -2 ln Phi(XP sqrt(AP))
c    en plus ; tirage exact dans la loi tronquee (B42). Sans ce terme,
c    l'orbite tournee de 180 deg autour de la visee avec PLX < 0 a la
c    meme vraisemblance ; une chaine y passait, les 100 essais du tirage
c    echouaient et gardaient PLX < 0, d'ou aucun pas accepte ensuite.
c    AVANT :           NTRY = 0
c    AVANT :           ZP = -1.d0
c    AVANT :           DO WHILE ((ZP.LE.0.d0).AND.(NTRY.LT.100))
c    AVANT :              NTRY = NTRY+1
c    AVANT :              CALL GASDEV(R)
c    AVANT :              ZP = XP+R/SQRT(AP)
c    AVANT :           END DO
           CHI2 = CHI2-2.d0*LNPHI(XP*SQRT(AP))
           CALL TRUNC_GAUSS(-XP*SQRT(AP),R)
           ZP = XP+R/SQRT(AP)
           IF (.NOT.(ZP.GT.0.d0)) ZP = TINY(1.d0)
c<<< [MOD M076]
c>>> [MOD G018] (suite)
           P(IPX) = ZP
           DEALLOCATE(REL)
        END IF
c<<< [MOD G018]
c>>> [MOD P002] (suite)
c...  Gaia (type 4) : DRA,DDEC,MURA,MUDEC,PLX[,DNU] integrated, the
c...  parallax with the relative astrometry
        IF (ISDATA(4)) THEN
           NL = 5+COLNUM
           IG = NPAR-NGAIA
c<<< [MOD P002]
c>>> [MOD G024] Fractions du flux libres : MFRAC-DELTA (P du MCMC)
           CALL GAIA_BETAMC(P(NPAR-NGAIA:NPAR-1),MFRAC,BL)
c<<< [MOD G024]
c>>> [MOD P002] (suite)
           SJW2 = 0.d0
           IF (JITWNUM.EQ.1) SJW2 = EXP(2.d0*P(NPAR-1))
           ALLOCATE(DGK(NL,STAR%NDATAS))
           ALLOCATE(WG(STAR%NDATAS))
           AG = 0.d0
           BG = 0.d0
           DO K = 1,STAR%NDATAS
              CALL POSFITS(STAR%TAS(K),GM,
     &                 NN,QQ,EXC,E1,E2,TP,MFRAC,POSX,POSY)
c<<< [MOD P002]
c>>> [MOD G024] fractions locales
c    AVANT : CALL GAIA_STAR(POSX,POSY,MFRAC,SX,SY)
              CALL GAIA_STARB(POSX,POSY,MFRAC,BL,SX,SY)
c<<< [MOD G024]
c>>> [MOD P002] (suite)
              T = (STAR%TAS(K)-STAR%T0)/YJUL
              DG(1) = STAR%SPSI(K)
              DG(2) = STAR%CPSI(K)
              DG(3) = T*STAR%SPSI(K)
              DG(4) = T*STAR%CPSI(K)
              DG(5) = STAR%FPLX(K)+SY*STAR%SPSI(K)+SX*STAR%CPSI(K)
              IF (COLNUM.EQ.1) DG(6) = -STAR%COLW(K)
              DGK(1:NL,K) = DG(1:NL)
              WG(K) = 1.d0/(STAR%SIGW(K)**2+SJW2)
              DO I = 1,NL
                 AG(I,1:NL) = AG(I,1:NL)+WG(K)*DG(I)*DG(1:NL)
                 BG(I) = BG(I)+WG(K)*DG(I)*STAR%W(K)
              END DO
           END DO
           DO J = 1,NR
              AG(5,5) = AG(5,5)+REL(6,J)*(REL(3,J)**2+REL(4,J)**2
     &                  -2.d0*REL(5,J)*REL(3,J)*REL(4,J))
              BG(5) = BG(5)+REL(6,J)*(REL(1,J)*REL(3,J)
     &                  +REL(2,J)*REL(4,J)-REL(5,J)
     &                  *(REL(1,J)*REL(4,J)+REL(2,J)*REL(3,J)))
           END DO
c<<< [MOD P002]
c>>> [MOD G020] Loi a priori gaussienne sur la parallaxe de Gaia,
c    comptee comme une mesure de plus (exacte dans l'integrale)
           IF (SIGPLX.GT.0.d0) THEN
              AG(5,5) = AG(5,5)+1.d0/SIGPLX**2
              BG(5) = BG(5)+STAR%PARX/SIGPLX**2
           END IF
c<<< [MOD G020]
c>>> [MOD P002] (suite)
           CALL CHOL_LIN(NL,AG(1:NL,1:NL),LG(1:NL,1:NL),OK)
           IF (.NOT.OK) THEN
              CHI2 = HUGE(1.d0)
              DEALLOCATE(DGK,WG)
              IF (ALLOCATED(REL)) DEALLOCATE(REL)
              RETURN
           END IF
c...  XH : L Y = B, then L^T XH = Y
           DO I = 1,NL
              XG(I) = (BG(I)-SUM(LG(I,1:I-1)*XG(1:I-1)))/LG(I,I)
           END DO
           DO I = NL,1,-1
              XG(I) = (XG(I)-SUM(LG(I+1:NL,I)*XG(I+1:NL)))/LG(I,I)
           END DO
           DO I = 1,NL
              LNDET = LNDET+2.d0*LOG(LG(I,I))
           END DO
c...  Chi2 at XH, from the residuals
           DO K = 1,STAR%NDATAS
              CHI2 = CHI2+WG(K)
     &              *(STAR%W(K)-SUM(DGK(1:NL,K)*XG(1:NL)))**2
           END DO
           DO J = 1,NR
              DX = REL(1,J)-XG(5)*REL(3,J)
              DY = REL(2,J)-XG(5)*REL(4,J)
              CHI2 = CHI2+(DX*DX+DY*DY-2.d0*REL(5,J)*DX*DY)*REL(6,J)
           END DO
c<<< [MOD P002]
c>>> [MOD G020] (suite) Terme de la loi a priori au point XH
           IF (SIGPLX.GT.0.d0)
     &          CHI2 = CHI2+((XG(5)-STAR%PARX)/SIGPLX)**2
c<<< [MOD G020]
c>>> [MOD P002] (suite)
c...  Draw : L^T (X-XH) = Z, parallax > 0
           NTRY = 0
           Z(5) = -1.d0
           DO WHILE ((Z(5).LE.0.d0).AND.(NTRY.LT.100))
              NTRY = NTRY+1
              DO I = 1,NL
                 CALL GASDEV(Z(I))
              END DO
              DO I = NL,1,-1
                 Z(I) = (Z(I)-SUM(LG(I+1:NL,I)*Z(I+1:NL)))/LG(I,I)
              END DO
              Z(1:NL) = XG(1:NL)+Z(1:NL)
           END DO
           P(IG:IG+NL-1) = Z(1:NL)
           DEALLOCATE(DGK,WG)
           IF (ALLOCATED(REL)) DEALLOCATE(REL)
        END IF

        CHI2 = CHI2+LNDET

        END
C
C -----------------------------------------------------------------------------
C       Integrated linear parameters (CHI2MARG) : flags PLIN and LININT.
C       V0 if stellar RV, the 5 (or 6) linear Gaia parameters if Gaia.
C       ORACLE_LININT=0 (environment) : none integrated (comparisons)
C -----------------------------------------------------------------------------
C
        SUBROUTINE LIN_INIT()

        USE DATA

        IMPLICIT NONE

        CHARACTER*8 ::  ENV             ! Value of ORACLE_LININT
        INTEGER*4 ::    LENV,STAT
c<<< [MOD P002]
c>>> [MOD G018] Parallaxe libre : indice (fonction)
        INTEGER*4 ::    IPLX
c<<< [MOD G018]
c>>> [MOD P002] (suite)

        IF (.NOT.ALLOCATED(PLIN)) ALLOCATE(PLIN(NPAR))
        PLIN = .FALSE.
        IF (RADVEL.AND.ISDATA(2)) PLIN(NEL*NPLA+1) = .TRUE.
        IF (ISDATA(4)) PLIN(NPAR-NGAIA:NPAR-NGAIA+4+COLNUM) = .TRUE.
c<<< [MOD P002]
c>>> [MOD G018] Parallaxe libre sans Gaia : integree aussi
        IF (PLXLIB) PLIN(IPLX(NPAR)) = .TRUE.
c<<< [MOD G018]
c>>> [MOD P002] (suite)
        ENV = ' '
        CALL GET_ENVIRONMENT_VARIABLE('ORACLE_LININT',ENV,LENV,STAT)
        IF ((STAT.EQ.0).AND.(ENV(1:1).EQ.'0')) PLIN = .FALSE.
        LININT = ANY(PLIN)
        IF (LININT) WRITE(SD,*)'Linear parameters integrated :',
     &                          COUNT(PLIN)

        END
C
C -----------------------------------------------------------------------------
C       Cholesky factor of a small positive matrix : A = L L^T
C -----------------------------------------------------------------------------
C
        SUBROUTINE CHOL_LIN(N,A,L,OK)

        IMPLICIT NONE

        INTEGER*4 ::    N,I,J           ! Dimension, indexes
        REAL*8 ::       A(N,N),         ! Matrix
     &                  L(N,N),         ! Lower factor
     &                  S               ! Pivot
        LOGICAL ::      OK              ! False if A not positive

        L = 0.d0
        OK = .TRUE.
        DO J = 1,N
           S = A(J,J)-SUM(L(J,1:J-1)**2)
           IF (.NOT.(S.GT.0.d0)) THEN
              OK = .FALSE.
              RETURN
           END IF
           L(J,J) = SQRT(S)
           DO I = J+1,N
              L(I,J) = (A(I,J)-SUM(L(I,1:J-1)*L(J,1:J-1)))/L(J,J)
           END DO
        END DO

        END
c<<< [MOD P002]
c>>> [MOD M076] nouvelles routines (LNPHI, TRUNC_GAUSS)
C
C -----------------------------------------------------------------------------
C       ln Phi(X), Phi = normal CDF, without underflow for X << 0 :
C       Phi(X) = erfc(-X/sqrt 2)/2 = erfc_scaled(-X/sqrt 2)/2 exp(-X^2/2)
C -----------------------------------------------------------------------------
C
        REAL*8 FUNCTION LNPHI(X)

        IMPLICIT NONE

        REAL*8 ::       X               ! Argument

        IF (X.GE.0.d0) THEN
           LNPHI = LOG(1.d0-0.5d0*ERFC(X/SQRT(2.d0)))
        ELSE
           LNPHI = LOG(0.5d0*ERFC_SCALED(-X/SQRT(2.d0)))-0.5d0*X*X
        END IF

        END
C
C -----------------------------------------------------------------------------
C       Standard normal draw Z >= A. A < 1 : plain rejection (accepted
C       with probability > 0.15) ; A >= 1 : exponential proposal of
C       Robert (1995), accepted with probability > 0.76
C -----------------------------------------------------------------------------
C
        SUBROUTINE TRUNC_GAUSS(A,Z)

        IMPLICIT NONE

        REAL*8 ::       A,              ! Lower bound
     &                  Z,              ! Draw
     &                  AL,             ! Rate of the exponential
     &                  U1,U2           ! Uniform numbers

        IF (A.LT.1.d0) THEN
           Z = A-1.d0
           DO WHILE (Z.LT.A)
              CALL GASDEV(Z)
           END DO
        ELSE
           AL = 0.5d0*(A+SQRT(A*A+4.d0))
           U2 = 2.d0
           Z = A
           DO WHILE (U2.GT.EXP(-0.5d0*(Z-AL)**2))
              CALL RANDOM_NUMBER(U1)
              CALL RANDOM_NUMBER(U2)
              Z = A-LOG(1.d0-U1)/AL
           END DO
        END IF

        END
c<<< [MOD M076]
C
C -----------------------------------------------------------------------------
C       Calculating orbital elements from a single MCMC orbital model
C -----------------------------------------------------------------------------
C

        SUBROUTINE ELEMENTS(P,NQ,Q,EXC,EXQ,CW,SW,CI2,SI2,CP,SP,
     &                                CI,SI,COM,SOM,CO,SO,TP,MUF)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    DKAL,I
        REAL*8 ::       P(NPAR)         ! Parameters
        REAL*8, DIMENSION(NPLA) ::
     &       Q,                     ! Periastrons
     &       NQ,                    ! Mean motions wrt q
     &       EXC,EXQ,               ! Eccentricities (EXQ=dummy here)
     &       CI,SI,                 ! cos,sin(inclinations)
     &       CW,SW,                 ! cos,sin(w=Omega+omega)
     &       CP,SP,                 ! cos,sin(phi=Oomega-Omega)
     &       COM,SOM,               ! cos,sin(omega's)
     &       SI2,CI2,               ! sin(i/2)^2, cos(i/2)^2
     &       CO,SO,                 ! cos,sin(Omega's)             
     &       TP,                    ! Times for periastron passages
     &       MUF                    ! Planetary masses
        REAL*8 ::
     &       PER,UP,                ! Period wrt q 
     &       MTOT,                  ! Total mass
     &       SII,                   ! sin(i/2)
     &       P1,P2,P3,P4,P5,P6,P7,  ! Intermédiaires
     &       S,                     ! Universal variable at T0
     &       ALPHA,XX,              ! -Energy
     &       SC1,S3C3,              ! Stumpff functions
     &       C0,C1,C2,C3,           !  "     "       "
     &       FE,DFE,                ! Eccentricity function & derivative
c>>> [MOD M011] Lambda : anomalie vraie a T0
c    AVANT :      &       TT                     ! Time
     &       TT,                    ! Time
     &       CNU,SNU                ! cos,sin(true anomaly at T0)
        LOGICAL :: OKNU            ! Unused (see NU_TO_S)
c<<< [MOD M011]
c>>> [MOD P003] Parametrisations polaires
        REAL*8 ::
     &       SIGP,                  ! Mass inside the orbit
     &       DT0,                   ! T0-tp
     &       LNJP                   ! ln(J/prior), unused here
        LOGICAL :: OKP,            ! Unused (valid parameters)
     &       PTYP_POLAIRE           ! Polar type (function)
c<<< [MOD P003]
        
        IF (MULTIPLA) THEN
           MTOT = EXP(P(NPAR))
        ELSE
           MTOT = STAR%MASS
        END IF
        EXQ = 0.d0 ! EXQ useless here (just for compatibility)
        DO I = 1,NPLA
           DKAL = NEL*(I-1)
c>>> [MOD P003] Parametrisations polaires (PARAM_ORB) ; SIGP = masse
c    a l'interieur de l'orbite (etoile et compagnons interieurs, EA)
c    AVANT :            IF (PTYP(I).NE.0) CALL PARAM_ABSENTE(I)
           IF (PTYP(I).NE.0) THEN
              IF (.NOT.PTYP_POLAIRE(PTYP(I))) CALL PARAM_ABSENTE(I)
              SIGP = MTOT
              IF (I.GT.1) SIGP = MUF(I-1)
              CALL PARAM_ORB(PTYP(I),P(DKAL+1:DKAL+NEL),SIGP,Q(I),
     &             NQ(I),EXC(I),CI(I),SI(I),COM(I),SOM(I),CO(I),SO(I),
     &             DT0,MUF(I),LNJP,OKP)
              CW(I) = COM(I)*CO(I)-SOM(I)*SO(I)  ! w = Omega+omega
              SW(I) = SOM(I)*CO(I)+COM(I)*SO(I)
              CP(I) = COM(I)*CO(I)+SOM(I)*SO(I)  ! phi = omega-Omega
              SP(I) = SOM(I)*CO(I)-COM(I)*SO(I)
              SI2(I) = 0.5d0*(1.d0-CI(I))        ! sin(i/2)^2
              CI2(I) = 0.5d0*(1.d0+CI(I))        ! cos(i/2)^2
              TP(I) = STAR%T0-DT0
              CYCLE
           END IF
c<<< [MOD P003]
           P1 = P(DKAL+1)
           P2 = P(DKAL+2)
           P3 = P(DKAL+3)
           P4 = P(DKAL+4)
           P5 = P(DKAL+5)
           P6 = P(DKAL+6)
           P7 = P(DKAL+7)
           Q(I) = EXP(P1)
c>>> [MOD M011] Lambda : 1/Pq = norme de (P6,P7)
c    AVANT :            UP = EXP(-P6)
           UP = SQRT(P6*P6+P7*P7)
c<<< [MOD M011]
           NQ(I) = DPI*UP
           PER = 1.d0/UP
           MUF(I) = NQ(I)*NQ(I)*Q(I)**3 ! Dynamical mass of orbit #i
           EXC(I) = SQRT(P2*P2+P3*P3) ! e
           CW(I) = P2/EXC(I)                 ! w = Omega+omega 
           SW(I) = P3/EXC(I)
           SI2(I) = P4*P4+P5*P5               ! sin(i/2)^2 
           CI2(I) = 1.d0-SI2(I)               ! cos(i/2)^2
           SII = SQRT(SI2(I))      ! sin(i/2)
           IF (RADVEL) THEN
              CI(I) = 1.d0-2.d0*SI2(I)              ! cos(i)
              SI(I) = 2.d0*SII*SQRT(CI2(I))       ! sin(i)
              CO(I) = P4/SII  ! cos(Omega)
              SO(I) = P5/SII  ! sin(Omega)
              COM(I) = CW(I)*CO(I)+SW(I)*SO(I) ! omega = w-Omega
              SOM(I) = SW(I)*CO(I)-CW(I)*SO(I)         
              CP(I) = 0.d0
              SP(I) = 0.d0
           ELSE
              CP(I) = P4/SII   ! cos(phi)  phi=omega-Omega
              SP(I) = P5/SII   ! sin(phi)
              CI(I) = 0.d0
              SI(I) = 0.d0
              CO(I) = 0.d0
              SO(I) = 0.d0
              COM(I) = 0.d0
              SOM(I) = 0.d0
           END IF
c>>> [MOD M011] Lambda : s a T0 deduit de nu = lambda-w (sans inversion)
c    AVANT :            CALL ECC_FUNC(EXC(I),FE,DFE)
c    AVANT :            S = P7/FE  ! S=Universal variable at T=T0 / P7 = S*f(e)
           CNU = (P6*CW(I)+P7*SW(I))/UP ! nu = lambda-w
           SNU = (P7*CW(I)-P6*SW(I))/UP
           CALL NU_TO_S(CNU,SNU,EXC(I),Q(I),MUF(I),S,OKNU)
c<<< [MOD M011]
           ALPHA = MUF(I)/Q(I)*(1.d0-EXC(I))
           XX = S*S*ALPHA
           CALL KEPU_STUMPFF(XX,C0,C1,C2,C3)
           SC1 = C1*S 
           S3C3 = C3*S*S*S
           TT = MUF(I)*S3C3+Q(I)*SC1
           TP(I) = STAR%T0-TT
        END DO
        DO I = NPLA,2,-1
          MUF(I) = MUF(I)-MUF(I-1)           
        END DO
        IF (MULTIPLA) MUF(1) = MUF(1)-MTOT
        
        END    

C
C -----------------------------------------------------------------------------
C       Computation of priors ratio
C -----------------------------------------------------------------------------
C

        SUBROUTINE RATIO_PRIORS(P,PTRY,RAPQ,BAD)

        USE DATA

        IMPLICIT NONE
c>>> [MOD G024] Fractions du flux libres : bornes et loi a priori, sur
c    les beta des deux points (les chaines portent MFRAC-beta)
        LOGICAL ::      GAIA_BBAD       ! Free flux fractions out
        REAL*8 ::       GAIA_BCHI2      ! -2 ln(prior) of the fractions
        REAL*8, DIMENSION(NPLA) :: BP,BT ! Fractions at P and PTRY
c<<< [MOD G024]
        
        LOGICAL ::      BAD          ! True if unreal solution
c>>> [MOD G005] Gaia : fonction du jitter Gaia
        REAL*8 ::       GAIA_RAPQ       ! Gaia jitter ratio
c<<< [MOD G005]
c>>> [MOD G018] Parallaxe libre : rapport des priors, indice
        REAL*8 ::       PLX_RAPQ        ! Parallax prior ratio
        INTEGER*4 ::    IPLX            ! Index of the parallax
c<<< [MOD G018]
        INTEGER*4 ::    I,J,DKAL,K
        REAL*8, DIMENSION(NPAR) :: P, ! Parameters
     &                  PTRY         ! Trial model        
        REAL*8, DIMENSION(NPLA) :: MTOT,MTOTT ! Masses
        REAl*8 ::
     &       RAPQ,              ! q(x|x')/q(x'|q) (eq.42 Ford 06)
     &       P1,P2,P3,P4,P5,P6,P7, ! Intermédiaires
     &       PT1,PT2,PT3,PT4,PT5,PT6,PT7, !
     &       S,ST,              ! Variables universelles
     &       XX,ALPHA,FAC,      ! Intermédiaire
     &       DSDT,DSDTT,        ! ds/dt, ds'/dt
     &       C0,C1,C2,C3,S2C2,  ! Fonctions de Stumpff
     &       EXC,EXCT,          ! excentricite
     &       CW,SW,CWT,SWT,     ! w = Omega+omega
     &       SI2,               ! sin(i/2)^2
     &       Q,QT,              ! Periastrons   
     &       MUF,MUFT,          ! Fractional masses
     &       MSTAR, MSTART,     ! Stellar mass 
     &       SIGJV,SIGJVT,      ! Velocity Jitters
     &       FE,DFE,FET,DFET,   ! Eccentricity function
c>>> [MOD M011] Lambda : facteurs du jacobien
c    AVANT :      &       UPQ,UPQT           ! Inverses de périodes
     &       UPQ,UPQT,          ! Inverses de périodes
     &       CNU,CNUT,FNU,FNUT  ! cos(nu) at T0 & Jacobian factors
c<<< [MOD M011]
c>>> [MOD M063] Densite de la phase
        REAL*8 ::       FP,FPT       ! P (e < 1) or Pq (e >= 1)
c<<< [MOD M063]
c>>> [MOD M068] Orbites non liees (flyby.f)
        REAL*8 ::       FLYBY_LNPRIOR   ! ln of their factor
c<<< [MOD M068]
c>>> [MOD P003] Parametrisations polaires
        REAL*8 ::
     &       SIGP,SIGPT,        ! Masses inside the orbit
     &       LNJP,LNJPT,        ! ln(J/prior)
     &       XCI,XSI,XCOM,XSOM, ! Elements, unused here
     &       XCO,XSO,XDT        !
        LOGICAL ::
     &       OKP,OKPT,          ! Valid parameters
     &       PTYP_POLAIRE       ! Polar type (function)
c<<< [MOD P003]

c     For each planet,
c           J/J'=(q/q')^2*(dsdt/dsdt')
c     Jabobian J (orbite->params) = 1/2*f(e)*e*sin(i)*dsdt
c  Prior/planet (default) = sin(i)*1/q*1/P   (prior log in q & in P)
c     => Jacobian / Prior = 1/2*q*P*f(e)*e*dsdt= (J/P)_0
c           N.B. : sin(i) vanishes in Jacobian / Prior
c     If prior u(mu) (e.g. Gaussian) then
c               mu = sum(b_i*M_i) = sum(b_i*n_i^2*q_i^3)
c     d(mu)/d(ln(q_i))=3*M_i*b_i   d(mu)/d(ln(P_i))=-2*M_i*b_i
c     Jacobian (mu<-q) = 3*(M_i*b_i)/q_i si autres variables inchangées
c     [Jacobian (mu<-P) =-2*(M_i*b_i)/P_i si autres variables inchangées]
c      With mu<->q :
c     Jacobian / Prior = (J/P)_0*prior(q)/J(q->mu)*1/prior(mu)
c                      = (J/P)_0*1/q*(q/(3*M_i*b_i))*1/u(mu)     
c     RAPQ = (J/p)/(J'/p')=(q/q')*(P/P')*f(e)/f(e')*(e/e')*(dsdt/dsdt')
c                                *(M'_i/M_i)*(u(mu')/u(mu))
c     Then RAPQ = RAPQ * J(jitter)/J'(jitter)*prior(jitter')/prior(jitter)
c                = RAPQ * (jitter'/jitter)*(jitter+j0)/(jitter'+j0)
c       Then, eq.(15) from Ford (2006). p(d|orb)) propto 1/(j^2+s_i^2)^(1/2)
c     => p(d|orb')|p(d|orb) = Product((j^2+s_i^2)/(j'^2+s_i^2))^(1/2)
c                              *exp(-(Chi2'-Chi2)/2)        
c
c        
        BAD = .FALSE.
        RAPQ = 1.d0
c>>> [MOD G002] Gaia : parallaxe strictement positive (d = 1/plx)
        IF (ISDATA(4)) BAD = (PTRY(NPAR-NGAIA+4).LE.0.d0)
c<<< [MOD G002]
c>>> [MOD G024] Fractions du flux libres : >= 0, somme < 1
        IF (ISDATA(4).AND.(NBFREE.GT.0)) THEN
           CALL GAIA_BETAP(P,BP)
           CALL GAIA_BETAP(PTRY,BT)
           BAD = BAD.OR.GAIA_BBAD(BT)
        END IF
c<<< [MOD G024]
c>>> [MOD G018] Parallaxe libre strictement positive
        IF (PLXLIB) BAD = BAD.OR.(PTRY(IPLX(NPAR)).LE.0.d0)
c<<< [MOD G018]
        IF (MULTIPLA) THEN
           MSTAR = EXP(P(NPAR))
           MSTART = EXP(PTRY(NPAR))
        END IF
        DO I = 1,NPLA
          DKAL = NEL*(I-1)
c>>> [MOD P003] Parametrisations polaires : bornes et rapport des
c    jacobiens sur la loi a priori par defaut (PARAM_ORB), masses des
c    orbites pour les priors de masse
c    AVANT :           IF (PTYP(I).NE.0) CALL PARAM_ABSENTE(I)
          IF (PTYP(I).NE.0) THEN
             IF (.NOT.PTYP_POLAIRE(PTYP(I))) CALL PARAM_ABSENTE(I)
             IF (I.EQ.1) THEN
                SIGP = STAR%MASS
                SIGPT = STAR%MASS
                IF (MULTIPLA) THEN
                   SIGP = MSTAR
                   SIGPT = MSTART
                END IF
             ELSE
                SIGP = MTOT(I-1)
                SIGPT = MTOTT(I-1)
             END IF
             CALL PARAM_ORB(PTYP(I),P(DKAL+1:DKAL+NEL),SIGP,Q,UPQ,
     &            EXC,XCI,XSI,XCOM,XSOM,XCO,XSO,XDT,MTOT(I),LNJP,OKP)
             CALL PARAM_ORB(PTYP(I),PTRY(DKAL+1:DKAL+NEL),SIGPT,QT,
     &            UPQT,EXCT,XCI,XSI,XCOM,XSOM,XCO,XSO,XDT,MTOTT(I),
     &            LNJPT,OKPT)
             BAD = BAD.OR.(.NOT.OKPT)
             IF (.NOT.BAD) THEN
                BAD = BAD.OR.(QT.LT.VPRIOR(2)%BOUND(1))
     &                   .OR.(QT.GT.VPRIOR(2)%BOUND(2))
                BAD = BAD.OR.(EXCT.GT.VPRIOR(3)%BOUND(2)).OR.
     &                   (EXCT.LT.VPRIOR(3)%BOUND(1))
                IF (.NOT.BAD) RAPQ = RAPQ*EXP(LNJP-LNJPT)
c<<< [MOD P003]
c>>> [MOD M068] Orbites non liees : rapport des facteurs de flyby.f
                IF (.NOT.BAD) RAPQ = RAPQ*EXP(FLYBY_LNPRIOR(EXCT,QT,
     &               MTOTT(I))-FLYBY_LNPRIOR(EXC,Q,MTOT(I)))
c<<< [MOD M068]
c>>> [MOD P003] (suite)
             END IF
             CYCLE
          END IF
c<<< [MOD P003]
          P1 = P(DKAL+1)
          P2 = P(DKAL+2)
          P3 = P(DKAL+3)
          P4 = P(DKAL+4)
          P5 = P(DKAL+5)
          P6 = P(DKAL+6)
          P7 = P(DKAL+7)
          PT1 = PTRY(DKAL+1)
          PT2 = PTRY(DKAL+2)
          PT3 = PTRY(DKAL+3)
          PT4 = PTRY(DKAL+4)
          PT5 = PTRY(DKAL+5)
          PT6 = PTRY(DKAL+6)
          PT7 = PTRY(DKAL+7)
          Q = EXP(P1)
          QT = EXP(PT1)
c>>> [MOD M011] Lambda : 1/Pq = norme de (P6,P7)
c    AVANT :           UPQ = EXP(-P6)
c    AVANT :           UPQT = EXP(-PT6)
          UPQ = SQRT(P6*P6+P7*P7)
          UPQT = SQRT(PT6*PT6+PT7*PT7)
c<<< [MOD M011]
          MTOT(I) = Q**3*(DPI*UPQ)**2
          MTOTT(I) = QT**3*(DPI*UPQT)**2          
          EXC = SQRT(P2*P2+P3*P3)
          EXCT = SQRT(PT2*PT2+PT3*PT3)
c>>> [MOD M011] Lambda : s n'est plus un parametre
c    AVANT :           CALL ECC_FUNC(EXC,FE,DFE)
c    AVANT :           CALL ECC_FUNC(EXCT,FET,DFET)
c    AVANT :           S = P7/FE     ! P7 = S*f(E)
c    AVANT :           ST = PT7/FET
c<<< [MOD M011]
          CW = P2/EXC
          SW = P3/EXC
          CWT = PT2/EXCT
          SWT = PT3/EXCT
c     BAD = BAD.OR.(VPRIOR(1)%BOUND(1)*UPT.GT.1.d0)
c     &             .OR.(VPRIOR(1)%BOUND(2)*UPT.LT.1.d0)
          BAD = BAD.OR.(QT.LT.VPRIOR(2)%BOUND(1))
     &             .OR.(QT.GT.VPRIOR(2)%BOUND(2))
          BAD = BAD.OR.(EXCT.GT.VPRIOR(3)%BOUND(2)).OR.
     &             (EXCT.LT.VPRIOR(3)%BOUND(1))
          SI2 = (PT4*PT4+PT5*PT5) ! sin(i/2)^2
          BAD = BAD.OR.(SI2.GT.1.d0)

c>>> [MOD M011] Lambda (et B10) : jacobien des nouveaux parametres 6 et 7.
c    Pour une orbite, J(orbite->parametres)/prior par defaut (log en q et
c    en Pq, sin(i)) = e*(1+e*cos(nu))^2/((1+e)^(3/2)*Pq^3), nu a T0.
c    Le facteur (q/q')*(Pq/Pq') de l'ancien rapport (B10) disparait.
c    AVANT :           ALPHA = MTOT(I)/Q*(1.d0-EXC)
c    AVANT :           XX = S*S*ALPHA
c    AVANT :           CALL KEPU_STUMPFF(XX,C0,C1,C2,C3)
c    AVANT :           S2C2 = C2*S*S 
c    AVANT :           DSDT = 1.d0/(MTOT(I)*S2C2+Q*C0)
c    AVANT : 
c    AVANT :           ALPHA = MTOTT(I)/QT*(1.d0-EXCT)
c    AVANT :           XX = ST*ST*ALPHA
c    AVANT :           CALL KEPU_STUMPFF(XX,C0,C1,C2,C3)
c    AVANT :           S2C2 = C2*ST*ST 
c    AVANT :           DSDTT = 1.d0/(MTOTT(I)*S2C2+QT*C0)
c    AVANT : 
c    AVANT :           RAPQ = RAPQ*(Q/QT)*(UPQT/UPQ)*
c    AVANT :      &                           (EXC/EXCT)*(FE/FET)*(DSDT/DSDTT)
          CNU = (P6*CW+P7*SW)/UPQ
          CNUT = (PT6*CWT+PT7*SWT)/UPQT
          BAD = BAD.OR.(1.d0+EXCT*CNUT.LE.0.d0)
          FNU = (1.d0+EXC*CNU)**2/(1.d0+EXC)**1.5d0
          FNUT = (1.d0+EXCT*CNUT)**2/(1.d0+EXCT)**1.5d0
          RAPQ = RAPQ*(EXC/EXCT)*(FNU/FNUT)*(UPQ/UPQT)**3
c<<< [MOD M011]
c>>> [MOD M063] Phase : densite 1/P (orbite liee) ou 1/Pq (e >= 1) par
c    unite de tp, P = Pq/(1-e)^(3/2) ; J/prior est multiplie par P ou Pq
          FP = 1.d0/UPQ
          IF (EXC.LT.1.d0) FP = FP/(1.d0-EXC)**1.5d0
          FPT = 1.d0/UPQT
          IF (EXCT.LT.1.d0) FPT = FPT/(1.d0-EXCT)**1.5d0
          RAPQ = RAPQ*FP/FPT
c<<< [MOD M063]
c>>> [MOD M068] Orbites non liees : rapport des facteurs de flyby.f
          IF (.NOT.BAD) RAPQ = RAPQ*EXP(FLYBY_LNPRIOR(EXCT,QT,MTOTT(I))
     &         -FLYBY_LNPRIOR(EXC,Q,MTOT(I)))
c<<< [MOD M068]
       END DO
c...  At this point RAPQ =
c...    Product((e/e')*(f(e)/f(e'))*(q/q')*(P/P')*(dsdt/dsdt'),planets)
c     Now consider contribution of mass priors.
c     For each prior u(mu)=u(sum(b_j*M_j))
c              RAPQ = RAPQ*u(mu')/u(mu)*product(M'_i/M_i), planets)
c                                      *m'_0/m_0 (if concerned)
       DO J = 0,NPRIOR            
           MUF = SUM(MPRIOR(J)%BCOF(1:NPLA)*MTOT(1:NPLA))
           MUFT = SUM(MPRIOR(J)%BCOF(1:NPLA)*MTOTT(1:NPLA))
           IF (MULTIPLA) THEN
              MUF = MUF+MPRIOR(J)%BCOF(0)*MSTAR
              MUFT = MUFT+MPRIOR(J)%BCOF(0)*MSTART
           END IF
c           print*,'jj',j,sngl(muf),sngl(muft)
           CALL USER_PRIOR_RATIO(J,FAC,MUF,MUFT)
           RAPQ = RAPQ*FAC
c>>> [MOD M013] B11 : le prior de masse multiplie les priors par defaut,
c    comme dans COMPUTE_MAP : plus de facteurs M'/M ni m0'/m0 par prior
c    (ils etaient aussi appliques aux priors de masse positive, type 6,
c    et comptes plusieurs fois pour une meme masse)
c    AVANT :      DO I = 1,NPLA
c    AVANT :         IF (MPRIOR(J)%BCOF(I).NE.0.d0)
c    AVANT :     &              RAPQ = RAPQ*(MTOTT(I)/MTOT(I))
c    AVANT :      END DO
c    AVANT :      IF (MULTIPLA.AND.MPRIOR(J)%BCOF(0).NE.0.d0)
c    AVANT :     &              RAPQ = RAPQ*(MSTART/MSTAR)      
c<<< [MOD M013]
        END DO
c>>> [MOD M014] Prior logarithmique sur m0 : plat en ln(m0), le parametre
c    du MCMC, donc aucun facteur (avec M013, prior plat en m0 : m0'/m0)
c    AVANT :      IF (MULTIPLA) RAPQ = RAPQ*(MSTART/MSTAR)
c<<< [MOD M014]
       
        IF (ISDATA(2).AND.(JITNUM.EQ.1)) THEN
c...  Contribution of velocity Jitter
           SIGJV = EXP(P(NEL*NPLA+2))
           SIGJVT = EXP(PTRY(NEL*NPLA+2))
           RAPQ = RAPQ*(SIGJVT/SIGJV)*(SIGJV+SIGV0)/(SIGJVT+SIGV0)
c...           Modified Jeffrey's prior for sigv propto 1/(sigv+sigv0)        
c...                  J/J'=Jeffrey'/Jeffrey=(sigv+sigv0)/(sigv'+sigv0)        
c...           Then variable is ln(sigv') => J/J'*sigv'/sigv
           S = 1.d0
           DO K = 1,STAR%NDATVR
              S = S*(STAR%SIGV2(K)+SIGJV*SIGJV)
     &             /(STAR%SIGV2(K)+SIGJVT*SIGJVT)
           END DO   
c...  Eq.(15) From Ford (2006). For each radv data, multiply ratio by
c...              sqrt(sigvk^2+sigv^2)/sqrt(sigvk^2+sigv'^2)        
c...          (resulting from Eqs. (5) and (12))
           RAPQ = RAPQ*SQRT(S)      
        END IF

c>>> [MOD G005] Gaia : jitter (rapport des priors et normalisation)
        IF (ISDATA(4)) RAPQ = RAPQ*GAIA_RAPQ(P(NPAR-NGAIA:NPAR-1),
     &                                 PTRY(NPAR-NGAIA:NPAR-1))
c<<< [MOD G005]
c>>> [MOD G018] Parallaxe libre : loi a priori gaussienne (sauf si
c    elle est integree, CHI2MARG)
        RAPQ = RAPQ*PLX_RAPQ(P,PTRY)
c<<< [MOD G018]
c>>> [MOD G024] Loi a priori des fractions du flux libres
        IF (ISDATA(4).AND.(NBFREE.GT.0)) RAPQ = RAPQ
     &       *EXP(-0.5d0*(GAIA_BCHI2(BT)-GAIA_BCHI2(BP)))
c<<< [MOD G024]
        END         


c>>> [MOD P001] nouvelle routine
C
C -----------------------------------------------------------------------------
C       Parametrisation of orbit I not written yet (types other than 0
C       come with P003 and P004) : explained stop
C -----------------------------------------------------------------------------
C
        SUBROUTINE PARAM_ABSENTE(I)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    I            ! Orbit

        WRITE(SD,*)'Error : parametrisation type',PTYP(I),
     &             ' of orbit',I,' is not available in this version.'
        STOP 1
        END
c<<< [MOD P001]
C     
C -----------------------------------------------------------------------------
C       Computing DT=T-TP modulo PER => between -PER/2 and PER/2   
C-----------------------------------------------------------------------------
C
        SUBROUTINE DT_MODULO_PER(DT,NQ,UEXC)

        USE DATA

        IMPLICIT NONE

        REAL*8 ::       DT,             ! t-tp
     &                  NQ,             ! Mean motion wrt periastron
     &                  UEXC,           ! 1-e
     &                  PER             ! Orbital period
        
        PER = (DPI/NQ)/(UEXC*SQRT(UEXC))
        DT = DT-FLOOR(DT/PER+0.5d0)*PER

        END
      
C
C -----------------------------------------------------------------------------
C       Fit of the velocity without derivatives
C -----------------------------------------------------------------------------
C     

        SUBROUTINE VFITS(TT,GM,Q,NQ,V0,AMPX,AMPY,EXC,TP,VRAD)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 :: I
        REAL*8, DIMENSION(NPLA) ::
     &                  TP,             ! Time for periastron passage
     &                  Q,              ! Periastron
     &                  NQ,             ! Mean motion wrt q
     &                  GM,             ! Dynamical masses
     &                  EXC,            ! Eccentricity
     &                  AMPX,AMPY       ! Partial amplitudes
        REAL*8 ::       TT,DT,          ! Time
     &                  VRAD,           ! Vitesse radiale
     &                  UEXC,           ! 1-e
     &                  ALPHA,          ! -2*Energy
     &                  V0,             ! Offset velocity
     &                  PER,            ! Period
     &                  S,DSDT,         ! Universal variable & derivative
     &                  C0,SC1,S2C2,S3C3 ! Stumpff functions
c
c     For each planet, AMPX = -GM*mfrac*sin(omega)
c                      AMPY = +sqrt(q*GM*(1+e))*mfrac*cos(omega)         
c     vrad = V0+sum((ampx(i)*s(i)*c1(i)+ampy(i)*c0(i))*(ds/dt(i)))
c             ds/dt(i) = 1/r(i) = 1/(GM(i)*s(i)^2*c2(i)+q(i)*c0(i))
        
        VRAD = V0
        DO I = 1,NPLA
          DT = TT-TP(I)
          UEXC = 1.d0-EXC(I)
          ALPHA = GM(I)/Q(I)*UEXC
          IF (EXC(I).LT.1.d0) CALL DT_MODULO_PER(DT,NQ(I),UEXC)
          CALL KEP_UNIV(DT,Q(I),GM(I),ALPHA,S,C0,SC1,S2C2,S3C3)
          DSDT = 1.d0/(GM(I)*S2C2+Q(I)*C0) ! ds/dt = 1/r     
          VRAD = VRAD+(AMPX(I)*SC1+AMPY(I)*C0)*DSDT
        END DO

        END
C
C
C -----------------------------------------------------------------------------
C       Fit of relative velocity of a planet / star without derivatives
C -----------------------------------------------------------------------------
C     

        SUBROUTINE VFITSP(IPLA,TT,GM,Q,N,AMPX,AMPY,AMX,AMY,EXC,TP,VRAD)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    IPLA,            ! PLanet to be considered
     &                  I
        REAL*8, DIMENSION(NPLA) ::
     &                  TP,             ! Time for periastron passage
     &                  Q,              ! Periastron
     &                  N,              ! Mean motion wrt q
     &                  GM,             ! Dynamical masses
     &                  EXC,            ! Eccentricity
     &                  AMPX,AMPY       ! Partial amplitudes
        REAL*8 ::       TT,DT,          ! Time
     &                  VRAD,           ! Vitesse radiale
     &                  AMX,AMY,        ! Amplitudes without mass
     &                  UEXC,           ! 1-e
     &                  ALPHA,          ! -2*Energy
     &                  V0,             ! Offset velocity
     &                  PER,            ! Period
     &                  S,DSDT,         ! Universal variable & derivative
     &                  C0,SC1,S2C2,S3C3 ! Stumpff functions
c
c     For each planet, AMPX = -GM*mfrac*sin(omega)
c                      AMPY = +sqrt(q*GM*(1+e))*mfrac*cos(omega)         
c     vrad = -sum((ampx(i)*s(i)*c1(i)+ampy(i)*c0(i))*(ds/dt(i)),i=1..ipla-1)
c             -(amx(ipla)*s(ipla)*c1(ipla)+amy(ipla)*c0(pla))*(ds/dt(ipla))
c     ds/dt(i) = 1/r(i) = 1/(GM(i)*s(i)^2*c2(i)+q(i)*c0(i))
c                AMX, AMY = Same as AMPX,AMPY without mfrac
        VRAD = 0.d0
        DO I = 1,IPLA-1
          DT = TT-TP(I)
          UEXC = 1.d0-EXC(I)
          ALPHA = GM(I)/Q(I)*UEXC
          IF (EXC(I).LT.1.d0) CALL DT_MODULO_PER(DT,N(I),UEXC)
          CALL KEP_UNIV(DT,Q(I),GM(I),ALPHA,S,C0,SC1,S2C2,S3C3)
          DSDT = 1.d0/(GM(I)*S2C2+Q(I)*C0) ! ds/dt = 1/r     
          VRAD = VRAD-(AMPX(I)*SC1+AMPY(I)*C0)*DSDT
        END DO
        DT = TT-TP(IPLA)
        UEXC = 1.d0-EXC(IPLA)
        ALPHA = GM(IPLA)/Q(IPLA)*UEXC
        IF (EXC(IPLA).LT.1.d0) CALL DT_MODULO_PER(DT,N(IPLA),UEXC)
        CALL KEP_UNIV(DT,Q(IPLA),GM(IPLA),ALPHA,S,C0,SC1,S2C2,S3C3)
        DSDT = 1.d0/(GM(IPLA)*S2C2+Q(IPLA)*C0) ! ds/dt = 1/r     
        VRAD = VRAD-(AMX*SC1+AMY*C0)*DSDT
        END

C
C -----------------------------------------------------------------------------
C       Fit of the position without derivatives
C -----------------------------------------------------------------------------
C

        SUBROUTINE POSFITS(TT,GM,N,QQ,EXC,E1,E2,TP,MFRAC,POSX,POSY)

        USE DATA

        IMPLICIT NONE

        REAl*8, DIMENSION(NPLA) ::
     &       JACX,JACY,         ! Jacobi positions
     &       QQ,                ! Periastron
     &       TP,                ! Time for periastron passage
     &       GM,                ! Dynamical masses
     &       MFRAC,             ! Fractional planetary masses
     &       N,                 ! Mean motion wrt q
     &       POSX,POSY,         ! Heliocentric positions
     &       EXC                ! Eccentricities
        REAL*8, DIMENSION(2,NPLA) :: E1,E2 ! Base vectors for orbits 
        REAL*8 ::
     &       TT,DT,             ! Time
     &       PER,               ! Orbital period
     &       UEXC,              ! 1-e
     &       ALPHA,             ! -2*Energie (s=u/sqrt(|alpha|))
     &       C0,SC1,S2C2,S3C3,  ! s^i*c_i(alpha*s^2), i=1,2,3
     &       S,                 ! Variable universelle
     &       GX,GY,             ! Partial center of mass position
     &       RX,RY              ! Coordonnes dans la base propre
        INTEGER*4 ::    I
        
        GX = 0.d0
        GY = 0.d0
        DO I = 1,NPLA
           DT = TT-TP(I)
           UEXC = 1.d0-EXC(I)
           ALPHA = GM(I)/QQ(I)*UEXC
           IF (EXC(I).LT.1.d0) CALL DT_MODULO_PER(DT,N(I),UEXC)
           CALL KEP_UNIV(DT,QQ(I),GM(I),ALPHA,S,C0,SC1,S2C2,S3C3)
           RX = QQ(I)-GM(I)*S2C2
           RY = SQRT(QQ(I)*GM(I)*(1.d0+EXC(I)))*SC1
           JACX(I) = RX*E1(1,I)+RY*E2(1,I)
           JACY(I) = RX*E1(2,I)+RY*E2(2,I)
           POSX(I) = JACX(I)+GX
           POSY(I) = JACY(I)+GY
           IF (MULTIPLA) THEN
             GX = GX+MFRAC(I)*JACX(I)
             GY = GY+MFRAC(I)*JACY(I)
           END IF
        END DO

        END
C
C
C -----------------------------------------------------------------------------
C     Routine to enter initial data
C -----------------------------------------------------------------------------
C

        SUBROUTINE INIT_DATA(N,P,COV,FILES,NEW)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 :: N,I,DKAL
c>>> [MOD G018] Parallaxe libre : indice (fonction)
        INTEGER*4 :: IPLX
c<<< [MOD G018]
        REAL*8, DIMENSION(N) :: P ! Initial Parameters
        REAL*8, DIMENSION(N,N) :: COV ! Initial covariances
        REAL*8 ::
     &       M0,                ! Anomalie moyenne de reference
     &       MASS,              ! Dynamical mass
     &       S,                 ! Universal variable   
     &       FE,DFE,            ! Eccentricity function
     &       HH2,               ! -2xEnergie = alpha de kepu
     &       C0,SC1,S2C2,S3C3   ! Fonctions de Stumpff

        LOGICAL ::      OK,NEW
        CHARACTER*(*), DIMENSION(NFIL) :: FILES ! #1 = output, #2 = dump,
c                                                #3 = data

        CALL READ_DATAFILE(FILES(3))
        NFREE = 2*SUM(PLA%NDATAS)+STAR%NDATVR
c>>> [MOD G001] Gaia : une seule coordonnee par mesure de type 4
c    AVANT :      &          +SUM(PLA%NDATVR)+2*STAR%NDATAS-NPAR  ! # of degrees od freedom
     &          +SUM(PLA%NDATVR)+STAR%NDATAS-NPAR  ! # of degrees od freedom
c<<< [MOD G001]

        IF (NEW) THEN
           STAR%T0 = 0.d0
           STAR%SIGJV = 0.d0           
           WRITE(SD,*)'Give reference time for data (JD) : '
           READ(5,*)STAR%T0
           IF (ISDATA(2)) THEN
c...  Initialize offset velocity & jitter
              WRITE(SD,*)
     &              'Give initial offset velocity and jitter in km/s '
              READ(5,*)STAR%V0,STAR%SIGJV
              STAR%SIGJV = STAR%SIGJV*MPS
              STAR%V0 = STAR%V0*MPS
c>>> [MOD M052] C8 : jitter initial nul ou negatif -> SIGV0 (0,1 km/s),
c    sinon LOG(0) au depart du L-M ou du MCMC
              IF ((JITNUM.EQ.1).AND.(STAR%SIGJV.LE.0.d0)) THEN
                 WRITE(SD,*)'Initial jitter <= 0 replaced by 0.1 km/s'
                 STAR%SIGJV = SIGV0
              END IF
c<<< [MOD M052]
           END IF             
        END IF

c>>> [MOD G005] Gaia : valeur initiale du jitter Gaia
        IF (NEW.AND.ISDATA(4).AND.(JITWNUM.EQ.1)) THEN
           WRITE(SD,*)'Give initial Gaia jitter in mas'
           READ(5,*)SIGJW
           SIGJW = MAX(SIGJW,SIGJW0)
        END IF
c<<< [MOD G005]
c...  Enter orbits and configure parameters for Levenberg-Marquardt        
        IF (NEW) THEN
           CALL ENTER_ORBITS(NPLA)
           DO I = 1,NPLA
              DKAL = NEL*(I-1)
              P(DKAL+1) = LOG(PLA(I)%Q) 
              P(DKAL+2) = PLA(I)%EXC*PLA(I)%CW
              P(DKAL+3) = PLA(I)%EXC*PLA(I)%SW
              P(DKAL+4) = PLA(I)%TI*PLA(I)%CP
              P(DKAL+5) = PLA(I)%TI*PLA(I)%SP
              IF (RADVEL) THEN
                 P(DKAL+4) = PLA(I)%TI*PLA(I)%CO
                 P(DKAL+5) = PLA(I)%TI*PLA(I)%SO
              END IF
              P(DKAL+6) = LOG(PLA(I)%PER)
              MASS = (DPI/PLA(I)%PER)**2*PLA(I)%Q**3
              HH2 = -(PLA(I)%EXC-1.d0)*MASS/PLA(I)%Q
c...                                hh2 = -2xEnergie = alpha pour kepu          
              M0 =  STAR%T0-PLA(I)%TP
              CALL KEP_UNIV(M0,PLA(I)%Q,MASS,HH2,S,C0,SC1,S2C2,S3C3)
              CALL ECC_FUNC(PLA(I)%EXC,FE,DFE)
              P(DKAL+7) = S*FE ! P7 = S*f(E)
           END DO  
           IF (MULTIPLA) P(NPAR) = LOG(STAR%MASS)
c>>> [MOD G018] Parallaxe libre : depart a la moyenne de sa loi
           IF (PLXLIB) P(IPLX(NPAR)) = STAR%PARX
c<<< [MOD G018]
c>>> [MOD G002] Gaia : parametres Gaia entre V0 (et jitter) et la masse ;
c    V0 a sa place fixe, et sans jitter au premier tour, les parametres
c    suivants reculent d'une place (meme resultat qu'avant sans Gaia)
c    AVANT :           IF (ISDATA(2)) P(NPAR-1) = STAR%V0
c    AVANT :           IF (ISDATA(2).AND.(JITNUM.EQ.1)) THEN
c    AVANT :              P(NPAR-1) = LOG(STAR%MASS)
c    AVANT : c...                     NPAR-1 because no Jitter at first round             
c    AVANT :              P(NPAR-2) = STAR%V0
c    AVANT :           END IF
           IF (ISDATA(4)) THEN
              IF (JITWNUM.EQ.1) P(NPAR-1) = LOG(SIGJW)
              CALL GAIA_SINGLE(P(NPAR-NGAIA:NPAR-1))
c<<< [MOD G002]
c>>> [MOD G024] Fractions du flux libres : depart a leurs moyennes
              CALL GAIA_INITBETA(P(NPAR-NGAIA:NPAR-1))
c<<< [MOD G024]
c>>> [MOD G002] (suite)
           END IF
           IF (ISDATA(2)) P(NEL*NPLA+1) = STAR%V0
           IF (ISDATA(2).AND.(JITNUM.EQ.1)) THEN
c...  No jitter at first round : next parameters moved back by one
              P(NEL*NPLA+2:NPAR-1) = P(NEL*NPLA+3:NPAR)
           END IF
c<<< [MOD G002]
c           WRITE(SD,*)'Range of periods : (days)'
c           READ(5,*)VPRIOR(1)%BOUND(1:2)
           WRITE(SD,*)'Range of periastra : (au)'
           READ(5,*)VPRIOR(2)%BOUND(1:2)
           WRITE(SD,*)'Range of eccentricities : '
           READ(5,*)VPRIOR(3)%BOUND(1:2)   
           VPRIOR(1:NLIM)%MEAN = 0.d0
           VPRIOR(1:NLIM)%SDEV = 0.d0
           VPRIOR(1:2)%TYP = 0
           VPRIOR(3)%TYP = 3
        END IF

        END

C      
C -----------------------------------------------------------------------------
C       Derivatives (for Levenberg-Marquardt)
C -----------------------------------------------------------------------------
C
c
c        SUBROUTINE MRQDERIV(N1,TT,P,POSX,POSY,DPOSX,DPOSY)
c
c        USE DATA
c
c        IMPLICIT NONE
c
c        INTEGER*4 ::    N1               ! Dimension of parameter space 
c        REAL*8, DIMENSION(N1) :: P       ! Parameters 
c        REAL*8, DIMENSION(NPLA) :: POSX,POSY ! Heliocentric positions
c        REAL*8, DIMENSION(N1,NPLA) :: DPOSX,DPOSY ! Derivatives / parameters
c        REAL*8, DIMENSION(NPLA) :: JACX,JACY ! Jacobi pos
c        REAL*8, DIMENSION(7,NPLA) :: DJACX,DJACY ! Jac. deriv.
c        REAL*8, DIMENSION(NPLA) :: MDYN,PER ! Dynamical masses & Periods / q
c        REAL*8, DIMENSION(NPLA) :: MFRAC ! Fractional masses
c        INTEGER*4 ::    I,J,L,DKAL ! Indexes
c        REAL*8 ::
c     &       TT,DT,             ! Temps
c     &       MTOT,MSTAR,        ! Total mass up to planet #i
c     &       Z,Q,               ! Periastron & ln()
c     &       TP,                ! Tps de passage au periastre
c     &       N,                 ! Mean motion / q
c     &       K,H,               ! e*[cos(w),sin(w)]
c     &       QQ,PP,             ! tan(i/2)*cos(phi),tan(i/2)*sin(phi)
c     &       DJACXDZ,DJACXDLP,DJACXDP7,DJACXDK,DJACXDH,
c     &       DJACXDPP,DJACXDQQ,DJACXDQ,DJACXDPER,
c     &       DJACYDZ,DJACYDLP,DJACYDP7,DJACYDK,DJACYDH,
c     &       DJACYDPP,DJACYDQQ,DJACYDQ,DJACYDPER,   ! All derivatives
c     &       S,S0,              ! Universal variable (at T and T0)
c     &       TI,T2,              ! tan(i/2) + square
c     &       EXC,               ! eccentricity
c     &       CW,SW,CP,SP,CO,SO, ! cos,sin (w,phi,O)
c     &       CI,SI,COM,SOM,     ! cos,sin (i,Om)
c     &       ALPHA,XX,UFA,      ! Energy
c     &       CI2,SI2,           ! cos(i/2)^2, sin(i/2)^2
c     &       E1(2),E2(2),       ! Vecteurs de la base propre (X,Y)
c     &       U,CU,SU,           ! Anomalie excentrique
c     &       FACT,              ! 1/(1-e*cos(u))
c     &       RX,RY,             ! Coordonnes dans la base propre
c     &       C0,C1,C2,C3,SC1,S2C2,S3C3,    ! Stumpff functions
c     &       DTPDS0,DTPDALPHA,DTPDM,DTPDQ,DTPDE,DTPDP7, ! Derivatives of TP
c     &       DSDTP,DSDQ,DSDALPHA,DSDE,DSDPER,DSDM, ! Derivatives of S
c     &       DOMDK,DOMDH,DODP,DODQ,DIDP,DIDQ,DOMDP,DOMDQ, ! Intern derivs. 
c     &       DWDK,DWDH,DPHIDP,DPHIDQ, ! Derivees interm.
c     &       DCI2DP,DCI2DQ,DSI2DP,DSI2DQ, !  
c     &       DMFDM,DMFDMM,DUDH,DUDK, !
c     &       DE1DK(2),DE1DH(2),DE1DP(2),DE1DQ(2), ! Derivees de E1
c     &       DE2DK(2),DE2DH(2),DE2DP(2),DE2DQ(2), ! Derivees de E2
c     &       DEDK,DEDH,         ! Derivees de Exc
c     &       DRXDQ,DRXDS,DRXDE,DRXDP7,DRXDTP, ! Derivees de RX (internal)
c     &       DRXDPER,DRXDALPHA,DRXDK,DRXDH,DRXDPP,DRXDQQ,
c     &       DRYDQ,DRYDS,DRYDE,DRYDP7,DRYDTP, ! Derivees de RY (internal)
c     &       DRYDPER,DRYDALPHA,DRYDK,DRYDH,DRYDPP,DRYDQQ
        

cxxxxxxxxxxxxxxxxxxxxxxxxxxxxx
C
c        Z = P(1)
c        K = P(2)
c        H = P(3)
c        QQ = P(4)
c        PP = P(5)
c        PER = EXP(P(6))
c        N = DPI/PER         ! Mean motion / q
c        Q = EXP(Z)            ! Semi-major axis
c        MDYN(I) = N*N*(Q**3)    ! Dynamical mass
c          IF (MULTIPLA) THEN
c             MFRAC(I) = (MDYN(I)-MTOT)/MDYN(I) ! Mfrac(i) = (M(i)-M(i-1))/M(i)
c             MTOT = MDYN(I)
c          END IF
c          EXC = SQRT(K*K+H*H) ! e 
c          S0 = P(DKAL+7)/EXC**XE      ! P7 = S*(E^XE)
c          CW = K/EXC            ! cos(w)
c          SW = H/EXC                   ! sin(w)
c          ALPHA = MDYN(I)/Q*(1.d0-EXC) ! -2*Energy
c          XX = S0*S0*ALPHA
c          CALL KEPU_STUMPFF(XX,C0,C1,C2,C3)
c          SC1 = C1*S0 
c          S2C2 = C2*S0*S0
c          S3C3 = C3*S0*S0*S0
c          DT = MDYN(I)*S3C3+Q*SC1  ! Kepler's equation
c          TP = STAR%T0-DT
c          DTPDS0 = -MDYN(I)*S2C2-Q*C0
c          DTPDALPHA = -(0.5d0/ALPHA)*(MDYN(I)*(S0*S2C2-3.d0*S3C3)
c     &          +Q*(S0*C0-SC1))
c          DTPDM = -S3C3
c          DTPDQ = -SC1
c          DTPDE = -DTPDS0*XE*S0/EXC
c          DTPDP7 = DTPDS0*S0/P(DKAL+7)
c          
c          DT = TT-TP
c          CALL KEP_UNIV(DT,Q,MDYN(I),ALPHA,S,C0,SC1,S2C2,S3C3)
c          RX = Q-MDYN(I)*S2C2
c          UFA = SQRT(Q*MDYN(I)*(1.d0+EXC))
c          RY = UFA*SC1
c          FACT = 1.d0/(MDYN(I)*S2C2+Q*C0)
c          DSDTP = -FACT
c          DSDQ = -SC1*FACT
c          DSDM = -S3C3*FACT
c          DSDALPHA = -0.5d0*FACT/ALPHA*
c     &                  (MDYN(I)*(S*S2C2-3.d0*S3C3)+Q*(S*C0-SC1))
c          DSDE = -DSDALPHA*MDYN(I)/Q
c          DSDQ = 2.d0*DSDALPHA*ALPHA/Q+DSDQ
c          DSDPER = -2.d0*DSDALPHA*ALPHA/PER(I)
c          DSDQ = DSDQ+DSDM*3.d0*MDYN(I)/Q
c          DSDPER = DSDPER-DSDM*2.d0*MDYN(I)/PER(I)
c          cc



C      
C -----------------------------------------------------------------------------
C       Fit of the position and derivatives (for Levenberg-Marquardt)
C -----------------------------------------------------------------------------
C

c>>> [MOD G003] Gaia : fractions de masse rendues a l'appelant
c    AVANT :         SUBROUTINE MRQPOSFIT(N1,TT,P,POSX,POSY,DPOSX,DPOSY)
        SUBROUTINE MRQPOSFIT(N1,TT,P,POSX,POSY,DPOSX,DPOSY,MFRAC)
c<<< [MOD G003]

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    N1               ! Dimension of parameter space 
        REAL*8, DIMENSION(N1) :: P       ! Parameters 
        REAL*8, DIMENSION(NPLA) :: POSX,POSY ! Heliocentric positions
        REAL*8, DIMENSION(N1,NPLA) :: DPOSX,DPOSY ! Derivatives / parameters
        REAL*8, DIMENSION(NPLA) :: JACX,JACY ! Jacobi pos
        REAL*8, DIMENSION(7,NPLA) :: DJACX,DJACY ! Jac. deriv.
        REAL*8, DIMENSION(NPLA) :: MDYN,PER ! Dynamical masses & Periods / q
        REAL*8, DIMENSION(NPLA) :: MFRAC ! Fractional masses
        INTEGER*4 ::    I,J,L,DKAL ! Indexes
        REAL*8 ::
     &       TT,DT,             ! Temps
     &       MTOT,MSTAR,        ! Total mass up to planet #i
     &       Z,Q,               ! Periastron & ln()
     &       TP,                ! Tps de passage au periastre
     &       N,                 ! Mean motion / q
     &       K,H,               ! e*[cos(w),sin(w)]
     &       QQ,PP,             ! tan(i/2)*cos(phi),tan(i/2)*sin(phi)
     &       DJACXDZ,DJACXDLP,DJACXDP7,DJACXDK,DJACXDH,
     &       DJACXDPP,DJACXDQQ,DJACXDQ,DJACXDPER,
     &       DJACYDZ,DJACYDLP,DJACYDP7,DJACYDK,DJACYDH,
     &       DJACYDPP,DJACYDQQ,DJACYDQ,DJACYDPER,   ! All derivatives
     &       S,S0,              ! Universal variable (at T and T0)
     &       FE,DFE,            ! Eccentricity function
     &       TI,T2,             ! tan(i/2) + square
     &       EXC,               ! eccentricity
     &       CW,SW,CP,SP,CO,SO, ! cos,sin (w,phi,O)
     &       CI,SI,COM,SOM,     ! cos,sin (i,Om)
     &       ALPHA,XX,UFA,      ! Energy
     &       CI2,SI2,           ! cos(i/2)^2, sin(i/2)^2
     &       E1(2),E2(2),       ! Vecteurs de la base propre (X,Y)
     &       U,CU,SU,           ! Anomalie excentrique
     &       FACT,              ! 1/(1-e*cos(u))
     &       RX,RY,             ! Coordonnes dans la base propre
     &       C0,C1,C2,C3,SC1,S2C2,S3C3,    ! Stumpff functions
     &       DTPDS0,DTPDALPHA,DTPDM,DTPDQ,DTPDE,DTPDP7, ! Derivatives of TP
     &       DSDTP,DSDQ,DSDALPHA,DSDE,DSDPER,DSDM, ! Derivatives of S
     &       DOMDK,DOMDH,DODP,DODQ,DIDP,DIDQ,DOMDP,DOMDQ, ! Intern derivs. 
     &       DWDK,DWDH,DPHIDP,DPHIDQ, ! Derivees interm.
     &       DCI2DP,DCI2DQ,DSI2DP,DSI2DQ, !  
     &       DMFDM,DMFDMM,DUDH,DUDK, !
     &       DE1DK(2),DE1DH(2),DE1DP(2),DE1DQ(2), ! Derivees de E1
     &       DE2DK(2),DE2DH(2),DE2DP(2),DE2DQ(2), ! Derivees de E2
     &       DEDK,DEDH,         ! Derivees de Exc
     &       DRXDQ,DRXDS,DRXDE,DRXDP7,DRXDTP, ! Derivees de RX (internal)
     &       DRXDPER,DRXDALPHA,DRXDK,DRXDH,DRXDPP,DRXDQQ,
     &       DRYDQ,DRYDS,DRYDE,DRYDP7,DRYDTP, ! Derivees de RY (internal)
     &       DRYDPER,DRYDALPHA,DRYDK,DRYDH,DRYDPP,DRYDQQ
        
        POSX = 0.d0
        POSY = 0.d0
        DPOSX = 0.d0
        DPOSY = 0.d0
        IF (MULTIPLA) MSTAR = EXP(P(N1))
        MTOT = MSTAR
        DO I = 1,NPLA
          DKAL = NEL*(I-1)
          Z = P(DKAL+1)
          K = P(DKAL+2)
          H = P(DKAL+3)
          QQ = P(DKAL+4)
          PP = P(DKAL+5)
          PER(I) = EXP(P(DKAL+6))
          N = DPI/PER(I)         ! Mean motion / q
          Q = EXP(Z)            ! Semi-major axis
          MDYN(I) = N*N*(Q**3)    ! Dynamical mass
          IF (MULTIPLA) THEN
             MFRAC(I) = (MDYN(I)-MTOT)/MDYN(I) ! Mfrac(i) = (M(i)-M(i-1))/M(i)
             MTOT = MDYN(I)
          END IF
          EXC = SQRT(K*K+H*H) ! e 
          CALL ECC_FUNC(EXC,FE,DFE)
          S0 = P(DKAL+7)/FE ! P7 = S*f(E)
          CW = K/EXC            ! cos(w)
          SW = H/EXC                   ! sin(w)
          ALPHA = MDYN(I)/Q*(1.d0-EXC) ! -2*Energy
          XX = S0*S0*ALPHA
          CALL KEPU_STUMPFF(XX,C0,C1,C2,C3)
          SC1 = C1*S0 
          S2C2 = C2*S0*S0
          S3C3 = C3*S0*S0*S0
          DT = MDYN(I)*S3C3+Q*SC1  ! Kepler's equation
          TP = STAR%T0-DT
          DTPDS0 = -MDYN(I)*S2C2-Q*C0
          DTPDALPHA = -(0.5d0/ALPHA)*(MDYN(I)*(S0*S2C2-3.d0*S3C3)
     &          +Q*(S0*C0-SC1))
          DTPDM = -S3C3
          DTPDQ = -SC1
          DTPDE = -DTPDS0*S0*DFE/FE
          DTPDP7 = DTPDS0/FE
          
          DT = TT-TP
          CALL KEP_UNIV(DT,Q,MDYN(I),ALPHA,S,C0,SC1,S2C2,S3C3)
          RX = Q-MDYN(I)*S2C2
          UFA = SQRT(Q*MDYN(I)*(1.d0+EXC))
          RY = UFA*SC1
          FACT = 1.d0/(MDYN(I)*S2C2+Q*C0)
          DSDTP = -FACT
          DSDQ = -SC1*FACT
          DSDM = -S3C3*FACT
          DSDALPHA = -0.5d0*FACT/ALPHA*
     &                  (MDYN(I)*(S*S2C2-3.d0*S3C3)+Q*(S*C0-SC1))
          DSDE = -DSDALPHA*MDYN(I)/Q
          DSDQ = 2.d0*DSDALPHA*ALPHA/Q+DSDQ
          DSDPER = -2.d0*DSDALPHA*ALPHA/PER(I)
          DSDQ = DSDQ+DSDM*3.d0*MDYN(I)/Q
          DSDPER = DSDPER-DSDM*2.d0*MDYN(I)/PER(I)
          
          DRXDQ = 1.d0-3.d0*MDYN(I)*S2C2/Q
          DRXDS = -MDYN(I)*SC1
          DRXDALPHA = -0.5d0*MDYN(I)/ALPHA*(S*SC1-2.d0*S2C2)
          DRXDPER = +2.d0*MDYN(I)*S2C2/PER(I)
          
          DRYDQ = 2.d0*RY/Q   
          DRYDPER = -RY/PER(I)
          DRYDE = 0.5d0*RY/(1.d0+EXC)
          DRYDS = UFA*C0
          DRYDALPHA = 0.5d0*UFA/ALPHA*(S*C0-SC1)
        
          DRXDTP = DRXDS*DSDTP
          DRXDQ = DRXDQ+DRXDS*DSDQ+2.d0*DRXDALPHA*ALPHA/Q
          DRXDPER = DRXDPER+DRXDS*DSDPER-2.d0*DRXDALPHA*ALPHA/PER(I) 
          DRXDE = -DRXDALPHA*MDYN(I)/Q+DRXDS*DSDE

          DRYDTP = DRYDS*DSDTP
          DRYDQ = DRYDQ+DRYDS*DSDQ+2.d0*DRYDALPHA*ALPHA/Q
          DRYDPER = DRYDPER+DRYDS*DSDPER-2.d0*DRYDALPHA*ALPHA/PER(I)
          DRYDE = DRYDE+DRYDS*DSDE-DRYDALPHA*MDYN(I)/Q
          
          DRXDQ = DRXDQ+DRXDTP*(DTPDQ+3.d0*DTPDM*MDYN(I)/Q)
          DRXDPER = DRXDPER-2.d0*DRXDTP*DTPDM*MDYN(I)/PER(I)
          DRXDQ = DRXDQ+2.d0*DRXDTP*DTPDALPHA*ALPHA/Q
          DRXDPER = DRXDPER-2.d0*DRXDTP*DTPDALPHA*ALPHA/PER(I)
          DRXDE = DRXDE-DRXDTP*DTPDALPHA*MDYN(I)/Q
          DRXDE = DRXDE+DRXDTP*DTPDE
          DRXDP7 = DRXDTP*DTPDP7
          
          DRYDQ = DRYDQ+DRYDTP*(DTPDQ+3.d0*DTPDM*MDYN(I)/Q)
          DRYDPER = DRYDPER-2.d0*DRYDTP*DTPDM*MDYN(I)/PER(I)         
          DRYDQ = DRYDQ+2.d0*DRYDTP*DTPDALPHA*ALPHA/Q
          DRYDPER = DRYDPER-2.d0*DRYDTP*DTPDALPHA*ALPHA/PER(I)
          DRYDE = DRYDE-DRYDTP*DTPDALPHA*MDYN(I)/Q
          DRYDE = DRYDE+DRYDTP*DTPDE
          DRYDP7 = DRYDTP*DTPDP7

          DEDK = CW
          DEDH = SW
          DWDK = -SW/EXC
          DWDH = CW/EXC

          T2 = QQ*QQ+PP*PP        
          TI = SQRT(T2)        ! Tan(i/2)
          IF (RADVEL) THEN
             SI = 2.d0*TI/(1.d0+T2)      ! sin(i) 
             CI = (1.d0-T2)/(1.d0+T2)  ! cos(i)
             CO = QQ/TI         ! cos(Omega)
             SO = PP/TI         ! sin(Omega)
             COM = CW*CO+SW*SO  ! omega = w-Omega
             SOM = SW*CO-CW*SO  !
          
             DOMDK = -SW/EXC ! dw/dk
             DOMDH = CW/EXC  ! dw/dh
             DODQ = -PP/T2
             DODP = QQ/T2
             DIDP = 2.d0*SO/(1.d0+T2)
             DIDQ = 2.d0*CO/(1.d0+T2)
             DOMDQ = PP/T2 ! -dO/dq
             DOMDP = -QQ/T2 ! -dO/dp
             E1 = (/ COM*CO-SOM*CI*SO , COM*SO+SOM*CI*CO /)
             E2 = (/ -SOM*CO-COM*CI*SO, -SOM*SO+COM*CO*CI /)

             DE1DK = (/ E2(1)*DOMDK, E2(2)*DOMDK /)
             DE1DH = (/ E2(1)*DOMDH, E2(2)*DOMDH /)
             DE2DK = (/ -E1(1)*DOMDK, -E1(2)*DOMDK /)
             DE2DH = (/ -E1(1)*DOMDH, -E1(2)*DOMDH /)     

             DE1DP = (/ E2(1)*DOMDP-E1(2)*DODP+SOM*SI*SO*DIDP, 
     &                E2(2)*DOMDP+E1(1)*DODP-SOM*CO*SI*DIDP /)
             DE1DQ = (/ E2(1)*DOMDQ-E1(2)*DODQ+SOM*SI*SO*DIDQ, 
     &                E2(2)*DOMDQ+E1(1)*DODQ-SOM*CO*SI*DIDQ /)
             DE2DP = (/ -E1(1)*DOMDP-E2(2)*DODP+COM*SI*SO*DIDP, 
     &               -E1(2)*DOMDP+E2(1)*DODP-COM*CO*SI*DIDP /)
             DE2DQ = (/ -E1(1)*DOMDQ-E2(2)*DODQ+COM*SI*SO*DIDQ, 
     &               -E1(2)*DOMDQ+E2(1)*DODQ-COM*CO*SI*DIDQ /)       
          ELSE
             CI2 = 1.d0/(1.d0+T2)   ! cos(i/2)^2
             SI2 = T2*CI2       ! sin(i/2)^2
             CP = QQ/TI         ! cos(phi)
             SP = PP/TI         ! sin(phi)
             DPHIDQ = -PP/T2
             DPHIDP = QQ/T2
             DCI2DP = -2.d0*CI2*CI2*PP
             DCI2DQ = -2.d0*CI2*CI2*QQ
             DSI2DP = -DCI2DP
             DSI2DQ = -DCI2DQ
                
             E1 = (/ CI2*CW+SI2*CP, CI2*SW-SI2*SP /)
             E2 = (/ -CI2*SW-SI2*SP, CI2*CW-SI2*CP /)

             DE1DK = (/ -CI2*SW*DWDK, CI2*CW*DWDK /)
             DE1DH = (/ -CI2*SW*DWDH, CI2*CW*DWDH /)
             DE2DK = (/ -CI2*CW*DWDK, -CI2*SW*DWDK /)
             DE2DH = (/ -CI2*CW*DWDH, -CI2*SW*DWDH /)
       
             DE1DP = (/ DCI2DP*CW+DSI2DP*CP-SI2*SP*DPHIDP,
     &             DCI2DP*SW-DSI2DP*SP-SI2*CP*DPHIDP /)
             DE1DQ = (/ DCI2DQ*CW+DSI2DQ*CP-SI2*SP*DPHIDQ,
     &             DCI2DQ*SW-DSI2DQ*SP-SI2*CP*DPHIDQ /)
             DE2DP = (/ -DCI2DP*SW-DSI2DP*SP-SI2*CP*DPHIDP , 
     &             DCI2DP*CW-DSI2DP*CP+SI2*SP*DPHIDP /)
             DE2DQ = (/ -DCI2DQ*SW-DSI2DQ*SP-SI2*CP*DPHIDQ , 
     &             DCI2DQ*CW-DSI2DQ*CP+SI2*SP*DPHIDQ /)
          END IF

          JACX(I) = RX*E1(1)+RY*E2(1)
          JACY(I) = RX*E1(2)+RY*E2(2)
          
          DRXDK = DRXDE*DEDK
          DRXDH = DRXDE*DEDH
          DRYDK = DRYDE*DEDK
          DRYDH = DRYDE*DEDH
          DRXDPP = 0.d0
          DRXDQQ = 0.d0
          DRYDPP = 0.d0
          DRYDQQ = 0.d0           

          DJACXDQ = DRXDQ*E1(1)+DRYDQ*E2(1)
          DJACXDK = DRXDK*E1(1)+DRYDK*E2(1)+RX*DE1DK(1)+RY*DE2DK(1)
          DJACXDH = DRXDH*E1(1)+DRYDH*E2(1)+RX*DE1DH(1)+RY*DE2DH(1)
          DJACXDQQ = DRXDQQ*E1(1)+DRYDQQ*E2(1)+RX*DE1DQ(1)+RY*DE2DQ(1)
          DJACXDPP = DRXDPP*E1(1)+DRYDPP*E2(1)+RX*DE1DP(1)+RY*DE2DP(1)
          DJACXDPER = DRXDPER*E1(1)+DRYDPER*E2(1)
          DJACXDP7 = DRXDP7*E1(1)+DRYDP7*E2(1)
          
          DJACYDQ = DRXDQ*E1(2)+DRYDQ*E2(2)
          DJACYDK = DRXDK*E1(2)+DRYDK*E2(2)+RX*DE1DK(2)+RY*DE2DK(2)
          DJACYDH = DRXDH*E1(2)+DRYDH*E2(2)+RX*DE1DH(2)+RY*DE2DH(2)
          DJACYDQQ = DRXDQQ*E1(2)+DRYDQQ*E2(2)+RX*DE1DQ(2)+RY*DE2DQ(2)
          DJACYDPP = DRXDPP*E1(2)+DRYDPP*E2(2)+RX*DE1DP(2)+RY*DE2DP(2)
          DJACYDPER = DRXDPER*E1(2)+DRYDPER*E2(2)
          DJACYDP7 = DRXDP7*E1(2)+DRYDP7*E2(2)

          DJACXDZ = Q*DJACXDQ                                  
          DJACYDZ = Q*DJACYDQ 
          DJACXDLP = PER(I)*DJACXDPER
          DJACYDLP = PER(I)*DJACYDPER

          DJACX(:,I) =
     & (/ DJACXDZ,DJACXDK,DJACXDH,DJACXDQQ,DJACXDPP,DJACXDLP,DJACXDP7 /)
          DJACY(:,I) =
     & (/ DJACYDZ,DJACYDK,DJACYDH,DJACYDQQ,DJACYDPP,DJACYDLP,DJACYDP7 /)
        END DO
       
c        print*,'mdyn',sngl(mdyn),'mfrac',sngl(mfrac)
        DO I = 1,NPLA
c... Basic formula Jacobi coords => helio positions
           POSX(I) = JACX(I)+SUM(MFRAC(1:I-1)*JACX(1:I-1))
           POSY(I) = JACY(I)+SUM(MFRAC(1:I-1)*JACY(1:I-1))
c...  Derivatives
           DKAL = NEL*(I-1)
           DPOSX(DKAL+1:DKAL+7,I) = DJACX(:,I)
           DPOSY(DKAL+1:DKAL+7,I) = DJACY(:,I)
           DO J = 1,I-1
              DKAL = NEL*(J-1)   ! Derivatives relative to JACX/Y(J)
              DPOSX(DKAL+1:DKAL+7,I) = DPOSX(DKAL+1:DKAL+7,I)
     &                +MFRAC(J)*DJACX(:,J)
              DPOSY(DKAL+1:DKAL+7,I) = DPOSY(DKAL+1:DKAL+7,I)
     &                +MFRAC(J)*DJACY(:,J)
              IF (J.GT.1) THEN   ! Derivatives relative to MFRAC(J)
                 MTOT = MDYN(J-1)  ! MFRAC(J) = (MDYN(J)-MTOT)/MDYN(J)
              ELSE
                 MTOT = MSTAR
              END IF
              DMFDM = MTOT/MDYN(J) ! d(MFRAC(J))/d(ln(MDYN(J))
              DPOSX(DKAL+1,I) = DPOSX(DKAL+1,I)+3.d0*DMFDM*JACX(J)
c                                 d(ln(MDYN(J))/d(ln(q(J))=3.
              DPOSY(DKAL+1,I) = DPOSY(DKAL+1,I)+3.d0*DMFDM*JACY(J)
c                                 => d(POSX,POSY)/d(ln(q(J))
              DPOSX(DKAL+6,I) = DPOSX(DKAL+6,I)-2.d0*DMFDM*JACX(J)
c                                 d(ln(MDYN(J))/d(ln(per(J))=-2.
              DPOSY(DKAL+6,I) = DPOSY(DKAL+6,I)-2.d0*DMFDM*JACY(J)
c                                 => d(POSX,POSY)/d(ln(per(J))
              IF (J.GT.1) THEN
                 DPOSX(DKAL-6,I) = DPOSX(DKAL-6,I)-3.d0*DMFDM*JACX(J)
c                               d(ln(MDYN(J-1))/d(ln(q(J-1))=3.
                 DPOSY(DKAL-6,I) = DPOSY(DKAL-6,I)-3.d0*DMFDM*JACY(J)
c                               => d(POSX,POSY)/d(ln(q(J-1))
                 DPOSX(DKAL-1,I) = DPOSX(DKAL-1,I)+2.d0*DMFDM*JACX(J)
c                               d(ln(MDYN(J-1))/d(ln(per(J-1))=-2.
                 DPOSY(DKAL-1,I) = DPOSY(DKAL-1,I)+2.d0*DMFDM*JACY(J)
c                               => d(POSX,POSY)/d(ln(per(J-1))
              ELSE
                 DPOSX(N1,I) = DPOSX(N1,I)-DMFDM*JACX(J)
c                                     d(ln(MDYN(J-1))/d(ln(MSTAR)) = 1
                 DPOSY(N1,I) = DPOSY(N1,I)-DMFDM*JACY(J)
c                                     => d(POSX,POSY)/d(ln(MSTAR))
              END IF
           END DO
        END DO

        END    

C      
C -----------------------------------------------------------------------------
C     Planet/star radial velocity fit and derivatives (for Levenberg-Marquardt)
C -----------------------------------------------------------------------------
C

        SUBROUTINE MRQVFITP(N1,TT,P,VRADP,DVRADP)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    N1              ! Dimension of parameter space 
        REAL*8, DIMENSION(N1) :: P       ! Parameters 
        REAL*8, DIMENSION(NPLA) :: VRADP ! Radial velocities
        REAL*8, DIMENSION(N1,NPLA) :: DVRADP ! Derivatives / parameters
        REAL*8, DIMENSION(NPLA) :: MDYN,PER ! Dynamical masses & Periods 
        REAL*8, DIMENSION(NPLA) :: MFRAC ! Fractional masses
        REAL*8, DIMENSION(NPLA) :: VJAC ! Jacobi velocities
        REAL*8, DIMENSION(7,NPLA) :: DVJAC ! Jac. deriv.
        INTEGER*4 ::    I,J,DKAL
        REAL*8 ::
     &       TT,DT,             ! Temps
     &       MTOT,MSTAR,        ! Total mass up to planet #i
     &       Z,Q,               ! Periastron & ln()
     &       TP,                ! Tps de passage au periastre
     &       N,                 ! Mean motion / q
     &       K,H,               ! e*[cos(w),sin(w)]
     &       QQ,PP,             ! tan(i/2)*cos(phi),tan(i/2)*sin(phi)
     &       S,S0,              ! Universal variable (at T and T0)
     &       FE,DFE,            ! Eccentricity function
     &       TI,T2,             ! tan(i/2) + square
     &       EXC,               ! eccentricity
     &       CW,SW,CP,SP,CO,SO, ! cos,sin (w,phi,O)
     &       CI,SI,COM,SOM,     ! cos,sin (i,Om)
     &       ALPHA,XX,UFA,      ! Energy
     &       VX,VY,             ! Velocity aling eigen axes
     &       U,CU,SU,           ! Anomalie excentrique
     &       FACT,              ! 1/(1-e*cos(u))
     &       RX,RY,             ! Coordonnes dans la base propre
     &       C0,C1,C2,C3,SC1,S2C2,S3C3,    ! Stumpff functions
     &       DTPDE,DTPDS0,DTPDP7,DTPDALPHA,DTPDM,DTPDQ, ! Derivatives of TP
     &       DSDTP,DSDQ,DSDALPHA,DSDE,DSDM, ! Derivatives of S
     &       DOMDK,DOMDH,DODP,DODQ,DIDP,DIDQ,DOMDP,DOMDQ, ! Intern derivs. 
     &       DWDK,DWDH,DPHIDP,DPHIDQ, ! Derivees interm.
     &       DALPHADE,DALPHADM,DALPHADQ, !  
     &       DMFDM,DUDH,DUDK, !
     &       DEDK,DEDH,         ! Derivees de Exc
     &       DVXDQ,DVXDS,DVXDE,DVXDP7,DVXDTP,DVXDM, ! Derivees de VX (internal)
     &       DVXDPER,DVXDALPHA,DVXDK,DVXDH,DVXDPP,DVXDQQ,
     &       DVYDQ,DVYDS,DVYDE,DVYDP7,DVYDTP,DVYDM, ! Derivees de VY (internal)
     &       DVYDPER,DVYDALPHA,DVYDK,DVYDH,DVYDPP,DVYDQQ,
     &       DVJACDQ,DVJACDZ,DVJACDK,DVJACDH,DVJACDQQ,DVJACDPER,
     &       DVJACDPP,DVJACDLP,DVJACDP7   ! Derivatives of VJAC   

        MSTAR = EXP(P(N1))
        MTOT = MSTAR       
        DO I = 1,NPLA
          DKAL = NEL*(I-1)
          Z = P(DKAL+1)
          K = P(DKAL+2)
          H = P(DKAL+3)
          QQ = P(DKAL+4)
          PP = P(DKAL+5)
          PER(I) = EXP(P(DKAL+6))
          N = DPI/PER(I)         ! Mean motion / q
          Q = EXP(Z)            ! Semi-major axis
          MDYN(I) = N*N*(Q**3)    ! Dynamical mass
          IF (MULTIPLA) THEN
             MFRAC(I) = (MDYN(I)-MTOT)/MDYN(I) ! Mfrac(i) = (M(i)-M(i-1))/M(i)
             MTOT = MDYN(I)
          END IF
          EXC = SQRT(K*K+H*H) ! e
          CALL ECC_FUNC(EXC,FE,DFE)
          S0 = P(DKAL+7)/FE ! P7 = S*f(E)
          CW = K/EXC            ! cos(w)
          SW = H/EXC                   ! sin(w)
          ALPHA = MDYN(I)/Q*(1.d0-EXC) ! -2*Energy
          XX = S0*S0*ALPHA
          CALL KEPU_STUMPFF(XX,C0,C1,C2,C3)
          SC1 = C1*S0 
          S2C2 = C2*S0*S0
          S3C3 = C3*S0*S0*S0
          DT = MDYN(I)*S3C3+Q*SC1  ! Kepler's equation
          TP = STAR%T0-DT
          DTPDS0 = -MDYN(I)*S2C2-Q*C0
          DTPDALPHA = -(0.5d0/ALPHA)*(MDYN(I)*(S0*S2C2-3.d0*S3C3)
     &          +Q*(S0*C0-SC1))
          DTPDM = -S3C3
          DTPDQ = -SC1
          DTPDE = -DTPDS0*S0*DFE/FE
          DTPDP7 = DTPDS0/FE
          
          DT = TT-TP
          CALL KEP_UNIV(DT,Q,MDYN(I),ALPHA,S,C0,SC1,S2C2,S3C3)
          UFA = SQRT(Q*MDYN(I)*(1.d0+EXC))
          FACT = 1.d0/(MDYN(I)*S2C2+Q*C0) ! FACT = ds/dt = 1/r
          VX = -MDYN(I)*SC1*FACT
          VY = UFA*C0*FACT
          
          DSDTP = -FACT
          DSDQ = -SC1*FACT
          DSDM = -S3C3*FACT
          DSDALPHA = -0.5d0*FACT/ALPHA*
     &                  (MDYN(I)*(S*S2C2-3.d0*S3C3)+Q*(S*C0-SC1))
          DALPHADM = ALPHA/MDYN(I)
          DALPHADE = -MDYN(I)/Q
          DALPHADQ = -ALPHA/Q
          DSDE = DSDALPHA*DALPHADE
          DSDQ = DSDALPHA*DALPHADQ+DSDQ
          DSDM = DSDALPHA*DALPHADM+DSDM

          DVXDALPHA = 0.5d0*VX*((-SC1+S*C0)/SC1
     &          -MDYN(I)*(EXC*S*SC1-2.d0*S2C2)*FACT)/ALPHA
          DVXDS = VX*(C0/SC1-EXC*MDYN(I)*SC1*FACT)          
          DVXDQ = -C0*VX*FACT ! d/dFACT(=>q)
          DVXDM =  Q*C0*VX*FACT/MDYN(I)

          DVXDM = DVXDM+DVXDS*DSDM+DVXDALPHA*DALPHADM
          DVXDQ = DVXDQ+DVXDS*DSDQ+DVXDALPHA*DALPHADQ

          DVXDTP = DVXDS*DSDTP
          DVXDE = DVXDS*DSDE+DVXDALPHA*DALPHADE
          DVXDQ = DVXDQ+3.d0*DVXDM*MDYN(I)/Q
          DVXDPER = -2.d0*DVXDM*MDYN(I)/PER(I)

          DVXDQ = DVXDQ+DVXDTP*(DTPDQ+3.d0*DTPDM*MDYN(I)/Q)
          DVXDPER = DVXDPER-2.d0*DVXDTP*DTPDM*MDYN(I)/PER(I)
          DVXDQ = DVXDQ+2.d0*DVXDTP*DTPDALPHA*ALPHA/Q
          DVXDPER = DVXDPER-2.d0*DVXDTP*DTPDALPHA*ALPHA/PER(I)
          DVXDE = DVXDE-DVXDTP*DTPDALPHA*MDYN(I)/Q
          DVXDE = DVXDE+DVXDTP*DTPDE
          DVXDP7 = DVXDTP*DTPDP7
          
          DVYDALPHA = -0.5d0*VY*(S*SC1/C0
     &          +MDYN(I)*(EXC*S*SC1-2.d0*S2C2)*FACT/ALPHA)          
          DVYDS = -VY*(ALPHA*SC1/C0+EXC*MDYN(I)*SC1*FACT)
          DVYDQ = 0.5d0*VY*(MDYN(I)*S2C2-Q*C0)*FACT/Q
c>>> [MOD M009] B7 : derivee par rapport a la masse dynamique de l'orbite I
c    (MTOT ne vaut MDYN(I) que si MULTIPLA ; sinon c'est la masse de l'etoile)
c    AVANT :      DVYDM = 0.5d0*VY*(-MDYN(I)*S2C2+Q*C0)*FACT/MTOT
          DVYDM = 0.5d0*VY*(-MDYN(I)*S2C2+Q*C0)*FACT/MDYN(I)
c<<< [MOD M009]

          DVYDM = DVYDM+DVYDS*DSDM+DVYDALPHA*DALPHADM
          DVYDQ = DVYDQ+DVYDS*DSDQ+DVYDALPHA*DALPHADQ

          DVYDTP = DVYDS*DSDTP
          DVYDE = 0.5d0*VY/(1.d0+EXC)+DVYDS*DSDE+DVYDALPHA*DALPHADE
          DVYDQ = DVYDQ+3.d0*DVYDM*MDYN(I)/Q
          DVYDPER = -2.d0*DVYDM*MDYN(I)/PER(I)

          DVYDQ = DVYDQ+DVYDTP*(DTPDQ+3.d0*DTPDM*MDYN(I)/Q)
          DVYDPER = DVYDPER-2.d0*DVYDTP*DTPDM*MDYN(I)/PER(I)
          DVYDQ = DVYDQ+2.d0*DVYDTP*DTPDALPHA*ALPHA/Q
          DVYDPER = DVYDPER-2.d0*DVYDTP*DTPDALPHA*ALPHA/PER(I)
          DVYDE = DVYDE-DVYDTP*DTPDALPHA*MDYN(I)/Q
          DVYDE = DVYDE+DVYDTP*DTPDE
          DVYDP7 = DVYDTP*DTPDP7
          
          T2 = QQ*QQ+PP*PP        
          TI = SQRT(T2)        ! Tan(i/2)
          SI = 2.d0*TI/(1.d0+T2)      ! sin(i) 
          CI = (1.d0-T2)/(1.d0+T2)  ! cos(i)
          CO = QQ/TI         ! cos(Omega)
          SO = PP/TI         ! sin(Omega)
          COM = CW*CO+SW*SO  ! omega = w-Omega
          SOM = SW*CO-CW*SO  !
          VJAC(I) = (VX*SOM+VY*COM)*SI
          
          DEDK = CW
          DEDH = SW
          DOMDK = -SW/EXC       ! = dw/dk (OM = W-O)
          DOMDH = CW/EXC  ! = dw/dh
          DODQ = -PP/T2
          DODP = QQ/T2
          DOMDQ = PP/T2         ! -dO/dq
          DOMDP = -QQ/T2        ! -dO/dp
          DIDP = 2.d0*SO/(1.d0+T2)
          DIDQ = 2.d0*CO/(1.d0+T2)
          
          DVXDK = DVXDE*DEDK
          DVXDH = DVXDE*DEDH
          DVYDK = DVYDE*DEDK
          DVYDH = DVYDE*DEDH

          DVJACDQ = (DVXDQ*SOM+DVYDQ*COM)*SI
          DVJACDK = (DVXDK*SOM+DVYDK*COM+(VX*COM-VY*SOM)*DOMDK)*SI
          DVJACDH = (DVXDH*SOM+DVYDH*COM+(VX*COM-VY*SOM)*DOMDH)*SI          
          DVJACDPP = (VX*COM-VY*SOM)*DOMDP*SI+(VX*SOM+VY*COM)*CI*DIDP
          DVJACDQQ = (VX*COM-VY*SOM)*DOMDQ*SI+(VX*SOM+VY*COM)*CI*DIDQ
          DVJACDPER = (DVXDPER*SOM+DVYDPER*COM)*SI
          DVJACDP7 = (DVXDP7*SOM+DVYDP7*COM)*SI

          DVJACDZ = DVJACDQ*Q
          DVJACDLP = DVJACDPER*PER(I)

          DVJAC(:,I) =
     & (/ DVJACDZ,DVJACDK,DVJACDH,DVJACDQQ,DVJACDPP,DVJACDLP,DVJACDP7 /) 
          
        END DO
        
        DVRADP = 0.d0
c...  Radial velocities of planets relative to star
        DO I = 1,NPLA
c... Basic formula Jacobi coords => helio vels. (*(-1) for radial vels.)
           VRADP(I) = -VJAC(I)-SUM(MFRAC(1:I-1)*VJAC(1:I-1))
c...  Derivatives
           DKAL = NEL*(I-1)
           DVRADP(DKAL+1:DKAL+7,I) = -DVJAC(:,I)
           DO J = 1,I-1
              DKAL = NEL*(J-1)   ! Derivatives relative to VJAC(J)
              DVRADP(DKAL+1:DKAL+7,I) = DVRADP(DKAL+1:DKAL+7,I)
     &                -MFRAC(J)*DVJAC(:,J)
              IF (J.GT.1) THEN   ! Derivatives relative to MFRAC(J)
                 MTOT = MDYN(J-1)  ! MFRAC(J) = (MDYN(J)-MTOT)/MDYN(J)
              ELSE
                 MTOT = MSTAR
              END IF
              DMFDM = MTOT/MDYN(J) ! d(MFRAC(J))/d(ln(MDYN(J))
              DVRADP(DKAL+1,I) = DVRADP(DKAL+1,I)-3.d0*DMFDM*VJAC(J)
c                     d(ln(MDYN(J))/d(ln(q(J))=3.=> d(VRADP)/d(ln(q(J))
              DVRADP(DKAL+6,I) = DVRADP(DKAL+6,I)+2.d0*DMFDM*VJAC(J)
c                     d(ln(MDYN(J))/d(ln(per(J))=-2.=> d(VRADP)/d(ln(per(J))
              IF (J.GT.1) THEN
                 DVRADP(DKAL-6,I) = DVRADP(DKAL-6,I)+3.d0*DMFDM*VJAC(J)
c            d(ln(MDYN(J-1)))/d(ln(q(J-1))=3.=> d(VRADP)/d(ln(q(J-1))
                 DVRADP(DKAL-1,I) = DVRADP(DKAL-1,I)-2.d0*DMFDM*VJAC(J)
c            d(ln(MDYN(J-1)))/d(ln(per(J-1)))=-2.=> d(VRADP)/d(ln(per(J-1)))
              ELSE
                 DVRADP(N1,I) = DVRADP(N1,I)+DMFDM*VJAC(J)
c            d(ln(MDYN(J-1)))/d(ln(MSTAR)) = 1 => d(VRADP)/d(ln(MSTAR))
              END IF
           END DO
        END DO

        END    
C
C -----------------------------------------------------------------------------
C       Radial velocity fit and derivatives (For Leveneberg-Marquardt)
C -----------------------------------------------------------------------------
C

        SUBROUTINE MRQVFIT(N1,TT,P,VRAD,DVRAD)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    N1              ! Dimension of parameter space 
        REAL*8, DIMENSION(NPLA) :: MDYN,PER ! Dynamical masses & Periods 
        REAL*8, DIMENSION(NPLA) :: MFRAC ! Fractional masses
        REAL*8, DIMENSION(NPLA) :: VJAC ! Jacobi velocities
        REAL*8, DIMENSION(7,NPLA) :: DVJAC ! Jac. deriv.
        REAL*8, DIMENSION(N1) :: P,DVRAD ! Parameters & derivatives
        INTEGER*4 ::    I,J,DKAL
        REAL*8 ::
     &       TT,DT,             ! Temps
     &       VRAD,              ! Radial velocity
     &       MTOT,MSTAR,        ! Total mass up to planet #i
     &       Z,Q,               ! Periastron & ln()
     &       TP,                ! Tps de passage au periastre
     &       N,                 ! Mean motion / q
     &       K,H,               ! e*[cos(w),sin(w)]
     &       QQ,PP,             ! tan(i/2)*cos(phi),tan(i/2)*sin(phi)
     &       S,S0,              ! Universal variable (at T and T0)
     &       FE,DFE,            ! Eccentricity function
     &       TI,T2,             ! tan(i/2) + square
     &       EXC,               ! eccentricity
     &       CW,SW,CP,SP,CO,SO, ! cos,sin (w,phi,O)
     &       CI,SI,COM,SOM,     ! cos,sin (i,Om)
     &       ALPHA,XX,UFA,      ! Energy
     &       VX,VY,             ! Velocity aling eigen axes
     &       U,CU,SU,           ! Anomalie excentrique
     &       FACT,              ! 1/(1-e*cos(u))
     &       RX,RY,             ! Coordonnes dans la base propre
     &       C0,C1,C2,C3,SC1,S2C2,S3C3,    ! Stumpff functions
     &       DTPDE,DTPDS0,DTPDP7,DTPDALPHA,DTPDM,DTPDQ, ! Derivatives of TP
     &       DSDTP,DSDQ,DSDALPHA,DSDE,DSDM, ! Derivatives of S
     &       DOMDK,DOMDH,DODP,DODQ,DIDP,DIDQ,DOMDP,DOMDQ, ! Intern derivs. 
     &       DWDK,DWDH,DPHIDP,DPHIDQ, ! Derivees interm.
     &       DALPHADE,DALPHADM,DALPHADQ, !  
     &       DMFDM,DMFDMM,DUDH,DUDK, !
     &       DEDK,DEDH,         ! Derivees de Exc
     &       DVXDQ,DVXDS,DVXDE,DVXDP7,DVXDTP,DVXDM, ! Derivees de VX (internal)
     &       DVXDPER,DVXDALPHA,DVXDK,DVXDH,DVXDPP,DVXDQQ,
     &       DVYDQ,DVYDS,DVYDE,DVYDP7,DVYDTP,DVYDM, ! Derivees de VY (internal)
     &       DVYDPER,DVYDALPHA,DVYDK,DVYDH,DVYDPP,DVYDQQ,
     &       DVJACDQ,DVJACDZ,DVJACDK,DVJACDH,DVJACDQQ,DVJACDPER,
     &       DVJACDPP,DVJACDLP,DVJACDP7   ! Derivatives of VJAC   

        VRAD = P(NEL*NPLA+1)    ! Offset velocity
        DVRAD = 0.d0
        MSTAR = EXP(P(N1))
        MTOT = MSTAR       
        DO I = 1,NPLA
          DKAL = NEL*(I-1)
          Z = P(DKAL+1)
          K = P(DKAL+2)
          H = P(DKAL+3)
          QQ = P(DKAL+4)
          PP = P(DKAL+5)
          PER(I) = EXP(P(DKAL+6))
          N = DPI/PER(I)         ! Mean motion / q
          Q = EXP(Z)            ! Semi-major axis
          MDYN(I) = N*N*(Q**3)    ! Dynamical mass
          IF (MULTIPLA) THEN
             MFRAC(I) = (MDYN(I)-MTOT)/MDYN(I) ! Mfrac(i) = (M(i)-M(i-1))/M(i)
             MTOT = MDYN(I)
          END IF
          EXC = SQRT(K*K+H*H) ! e
          CALL ECC_FUNC(EXC,FE,DFE)
          S0 = P(DKAL+7)/FE ! P7 = S*f(E)
          CW = K/EXC            ! cos(w)
          SW = H/EXC                   ! sin(w)
          ALPHA = MDYN(I)/Q*(1.d0-EXC) ! -2*Energy
          XX = S0*S0*ALPHA
          CALL KEPU_STUMPFF(XX,C0,C1,C2,C3)
          SC1 = C1*S0 
          S2C2 = C2*S0*S0
          S3C3 = C3*S0*S0*S0
          DT = MDYN(I)*S3C3+Q*SC1  ! Kepler's equation
          TP = STAR%T0-DT
          DTPDS0 = -MDYN(I)*S2C2-Q*C0
          DTPDALPHA = -(0.5d0/ALPHA)*(MDYN(I)*(S0*S2C2-3.d0*S3C3)
     &          +Q*(S0*C0-SC1))
          DTPDM = -S3C3
          DTPDQ = -SC1
          DTPDE = -DTPDS0*S0*DFE/FE
          DTPDP7 = DTPDS0/FE
          
          DT = TT-TP
          CALL KEP_UNIV(DT,Q,MDYN(I),ALPHA,S,C0,SC1,S2C2,S3C3)
          UFA = SQRT(Q*MDYN(I)*(1.d0+EXC))
          FACT = 1.d0/(MDYN(I)*S2C2+Q*C0) ! FACT = ds/dt = 1/r
          VX = -MDYN(I)*SC1*FACT
          VY = UFA*C0*FACT
          
          DSDTP = -FACT
          DSDQ = -SC1*FACT
          DSDM = -S3C3*FACT
          DSDALPHA = -0.5d0*FACT/ALPHA*
     &                  (MDYN(I)*(S*S2C2-3.d0*S3C3)+Q*(S*C0-SC1))
          DALPHADM = ALPHA/MDYN(I)
          DALPHADE = -MDYN(I)/Q
          DALPHADQ = -ALPHA/Q
          DSDE = DSDALPHA*DALPHADE
          DSDQ = DSDALPHA*DALPHADQ+DSDQ
          DSDM = DSDALPHA*DALPHADM+DSDM

          DVXDALPHA = 0.5d0*VX*((-SC1+S*C0)/SC1
     &          -MDYN(I)*(EXC*S*SC1-2.d0*S2C2)*FACT)/ALPHA
          DVXDS = VX*(C0/SC1-EXC*MDYN(I)*SC1*FACT)          
          DVXDQ = -C0*VX*FACT ! d/dFACT(=>q)
          DVXDM =  Q*C0*VX*FACT/MDYN(I)

          DVXDM = DVXDM+DVXDS*DSDM+DVXDALPHA*DALPHADM
          DVXDQ = DVXDQ+DVXDS*DSDQ+DVXDALPHA*DALPHADQ

          DVXDTP = DVXDS*DSDTP
          DVXDE = DVXDS*DSDE+DVXDALPHA*DALPHADE
          DVXDQ = DVXDQ+3.d0*DVXDM*MDYN(I)/Q
          DVXDPER = -2.d0*DVXDM*MDYN(I)/PER(I)

          DVXDQ = DVXDQ+DVXDTP*(DTPDQ+3.d0*DTPDM*MDYN(I)/Q)
          DVXDPER = DVXDPER-2.d0*DVXDTP*DTPDM*MDYN(I)/PER(I)
          DVXDQ = DVXDQ+2.d0*DVXDTP*DTPDALPHA*ALPHA/Q
          DVXDPER = DVXDPER-2.d0*DVXDTP*DTPDALPHA*ALPHA/PER(I)
          DVXDE = DVXDE-DVXDTP*DTPDALPHA*MDYN(I)/Q
          DVXDE = DVXDE+DVXDTP*DTPDE
          DVXDP7 = DVXDTP*DTPDP7
          
          DVYDALPHA = -0.5d0*VY*(S*SC1/C0
     &          +MDYN(I)*(EXC*S*SC1-2.d0*S2C2)*FACT/ALPHA)          
          DVYDS = -VY*(ALPHA*SC1/C0+EXC*MDYN(I)*SC1*FACT)
          DVYDQ = 0.5d0*VY*(MDYN(I)*S2C2-Q*C0)*FACT/Q
          DVYDM = 0.5d0*VY*(-MDYN(I)*S2C2+Q*C0)*FACT/MTOT

          DVYDM = DVYDM+DVYDS*DSDM+DVYDALPHA*DALPHADM
          DVYDQ = DVYDQ+DVYDS*DSDQ+DVYDALPHA*DALPHADQ

          DVYDTP = DVYDS*DSDTP
          DVYDE = 0.5d0*VY/(1.d0+EXC)+DVYDS*DSDE+DVYDALPHA*DALPHADE
          DVYDQ = DVYDQ+3.d0*DVYDM*MDYN(I)/Q
          DVYDPER = -2.d0*DVYDM*MDYN(I)/PER(I)

          DVYDQ = DVYDQ+DVYDTP*(DTPDQ+3.d0*DTPDM*MDYN(I)/Q)
          DVYDPER = DVYDPER-2.d0*DVYDTP*DTPDM*MDYN(I)/PER(I)
          DVYDQ = DVYDQ+2.d0*DVYDTP*DTPDALPHA*ALPHA/Q
          DVYDPER = DVYDPER-2.d0*DVYDTP*DTPDALPHA*ALPHA/PER(I)
          DVYDE = DVYDE-DVYDTP*DTPDALPHA*MDYN(I)/Q
          DVYDE = DVYDE+DVYDTP*DTPDE
          DVYDP7 = DVYDTP*DTPDP7

          T2 = QQ*QQ+PP*PP        
          TI = SQRT(T2)        ! Tan(i/2)
          SI = 2.d0*TI/(1.d0+T2)      ! sin(i) 
          CI = (1.d0-T2)/(1.d0+T2)  ! cos(i)
          CO = QQ/TI         ! cos(Omega)
          SO = PP/TI         ! sin(Omega)
          COM = CW*CO+SW*SO  ! omega = w-Omega
          SOM = SW*CO-CW*SO  !
          VJAC(I) = (VX*SOM+VY*COM)*SI
          
          DEDK = CW
          DEDH = SW
          DOMDK = -SW/EXC       ! = dw/dk (OM = W-O)
          DOMDH = CW/EXC  ! = dw/dh
          DODQ = -PP/T2
          DODP = QQ/T2
          DOMDQ = PP/T2         ! -dO/dq
          DOMDP = -QQ/T2        ! -dO/dp
          DIDP = 2.d0*SO/(1.d0+T2)
          DIDQ = 2.d0*CO/(1.d0+T2)
          
          DVXDK = DVXDE*DEDK
          DVXDH = DVXDE*DEDH
          DVYDK = DVYDE*DEDK
          DVYDH = DVYDE*DEDH

          DVJACDQ = (DVXDQ*SOM+DVYDQ*COM)*SI
          DVJACDK = (DVXDK*SOM+DVYDK*COM+(VX*COM-VY*SOM)*DOMDK)*SI
          DVJACDH = (DVXDH*SOM+DVYDH*COM+(VX*COM-VY*SOM)*DOMDH)*SI          
          DVJACDPP = (VX*COM-VY*SOM)*DOMDP*SI+(VX*SOM+VY*COM)*CI*DIDP
          DVJACDQQ = (VX*COM-VY*SOM)*DOMDQ*SI+(VX*SOM+VY*COM)*CI*DIDQ
          DVJACDPER = (DVXDPER*SOM+DVYDPER*COM)*SI
          DVJACDP7 = (DVXDP7*SOM+DVYDP7*COM)*SI

          DVJACDZ = DVJACDQ*Q
          DVJACDLP = DVJACDPER*PER(I)

          DVJAC(:,I) =
     & (/ DVJACDZ,DVJACDK,DVJACDH,DVJACDQQ,DVJACDPP,DVJACDLP,DVJACDP7 /) 
          
        END DO

c... Basic formula Jacobi coords => radial velocity
        VRAD = VRAD+SUM(MFRAC(1:NPLA)*VJAC(1:NPLA))
        DVRAD = 0.d0
        DVRAD(NEL*NPLA+1) = 1.d0
        DO J = 1,NPLA
           DKAL = NEL*(J-1)
           DVRAD(DKAL+1:DKAL+7) = MFRAC(J)*DVJAC(:,J)
           IF (J.GT.1) THEN   ! Derivatives relative to MFRAC(J)
              MTOT = MDYN(J-1)  ! MFRAC(J) = (MDYN(J)-MTOT)/MDYN(J)
           ELSE
              MTOT = MSTAR
           END IF
           DMFDM = MTOT/MDYN(J) ! d(MFRAC(J))/d(ln(MDYN(J))
           DVRAD(DKAL+1) = DVRAD(DKAL+1)+3.d0*DMFDM*VJAC(J)
c                d(ln(MDYN(J))/d(ln(q(J))=3. => d(VRAD)/d(ln(q(J))
           DVRAD(DKAL+6) = DVRAD(DKAL+6)-2.d0*DMFDM*VJAC(J)
c                d(ln(MDYN(J))/d(ln(per(J)))=-2. => d(VRAD)/d(ln(per(J)))
           IF (J.GT.1) THEN
              DVRAD(DKAL-6) = DVRAD(DKAL-6)-3.d0*DMFDM*VJAC(J)
c           d(ln(MDYN(J-1))/d(ln(a(J-1))=3. => d(POSX,POSY)/d(ln(a(J-1))
              DVRAD(DKAL-1) = DVRAD(DKAL-1)+2.d0*DMFDM*VJAC(J)
c           d(ln(MDYN(J-1))/d(ln(per(J-1)))=-2. => d(VRAD)/d(ln(per(J-1)))
           ELSE
              DVRAD(N1) = DVRAD(N1)-DMFDM*VJAC(J)
c           d(ln(MDYN(J-1)))/d(ln(MSTAR)) = 1 => d(VRAD)/d(ln(MSTAR))
           END IF
        END DO        
        END    

      
C
C -----------------------------------------------------------------------------
C       Computation of orbital elements and uncertainties from LM solution
C -----------------------------------------------------------------------------
C

        SUBROUTINE MRQELEMENTS(P,COV)

        USE DATA

        IMPLICIT NONE

        REAL*8, DIMENSION(NPAR) ::
     &                  DEDP,DWDP,DIDP,DMUDP,DPERDP,DTPDP
        INTEGER*4 ::    I,J,DKAL
        REAL*8 ::
     &       P(NPAR),                   ! Parameters
     &       COV(NPAR,NPAR),            ! Covariances
     &       NN,DNN,                    ! Moyen mouvement
     &       K,H,                       ! e*(cos(w),sin(w))        
     &       S,                         ! Universal variable at T0
     &       FE,DFE,                    ! Eccentricity function
     &       ALPHA,XX,T2,               ! Auxiliary variables
     &       C0,C1,C2,C3,SC1,S2C2,S3C3, ! Stumpff functions
     &       TT,                        ! T-T0 (Kepler's equation)   
     &       DTTDS,DTTDA,DTTDM,DTTDQ,   ! Partial derivatives of TT
     &       QQ,PP,                     ! tan(i/2)*(cos(phi),sin(phi))
     &       ERR_COMB                   ! Fonction erreur combinée
        
        STAR%SIGJV = 0.d0
        IF (MULTIPLA) THEN
           STAR%MASS = EXP(P(NPAR))
c>>> [MOD M006] B2 : erreur sur la masse de l'etoile, P(NPAR) = ln(m0)
c    AVANT :      STAR%DMASS =  SQRT(ABS(COV(NPLA,NPLA)))*STAR%MASS
           STAR%DMASS =  SQRT(ABS(COV(NPAR,NPAR)))*STAR%MASS
c<<< [MOD M006]
        END IF
c>>> [MOD M006] B4 : V0 et jitter n'existent qu'avec ISDATA(2)
c    AVANT :  IF (RADVEL) THEN
        IF (ISDATA(2)) THEN
c<<< [MOD M006]
           STAR%V0 = P(NEL*NPLA+1)
           STAR%DV0 = SQRT(ABS(COV(NEL*NPLA+1,NEL*NPLA+1)))
           IF (JITNUM.EQ.1) THEN
              STAR%SIGJV = EXP(P(NEL*NPLA+2))
              STAR%DSIGJV = SQRT(ABS(COV(NEL*NPLA+2,NEL*NPLA+2)))
     &                                                *STAR%SIGJV
           END IF
        END IF
        DO I = 1,NPLA
           DKAL = NEL*(I-1)
           PLA(I)%Q = EXP(P(DKAL+1))
           PLA(I)%DQ = SQRT(ABS(COV(DKAL+1,DKAL+1)))*PLA(I)%Q
           PLA(I)%PER = EXP(P(DKAL+6))
           PLA(I)%DPER = SQRT(ABS(COV(DKAL+6,DKAL+6)))*PLA(I)%PER
           NN = DPI/PLA(I)%PER
           K = P(DKAL+2)
           H = P(DKAL+3)
           QQ = P(DKAL+4)
           PP = P(DKAL+5)
           PLA(I)%EXC = SQRT(K*K+H*H)
           CALL ECC_FUNC(PLA(I)%EXC,FE,DFE)
           S = P(DKAL+7)/FE ! P7 = S*f(E)
           PLA(I)%A = PLA(I)%Q/(1.d0-PLA(I)%EXC)
           PLA(I)%CW = K/PLA(I)%EXC ! cos(w=omega+Omega)
           PLA(I)%SW = H/PLA(I)%EXC          ! sin(w)
           PLA(I)%W = ATAN2(PLA(I)%SW,PLA(I)%CW)*DR
           DEDP(1:NPAR) = 0.d0
           DWDP(1:NPAR) = 0.d0
           DWDP(DKAL+2) = -PLA(I)%SW/PLA(I)%EXC
           DWDP(DKAL+3) = PLA(I)%CW/PLA(I)%EXC
           DEDP(DKAL+2) = PLA(I)%CW
           DEDP(DKAL+3) = PLA(I)%SW
           PLA(I)%DEXC = ERR_COMB(NPAR,DEDP(1:NPAR),COV(1:NPAR,1:NPAR))         
           PLA(I)%DW = ERR_COMB(NPAR,DWDP(1:NPAR),COV(1:NPAR,1:NPAR))*DR
           PLA(I)%MDYN = NN*NN*PLA(I)%Q**3
           DMUDP = 0.d0
           DMUDP(DKAL+1) = 3.d0*PLA(I)%MDYN   ! dm/m = 3*dq/q-2*dP/P
           DMUDP(DKAL+6) = -2.d0*PLA(I)%MDYN
           PLA(I)%DMDYN =
     &              ERR_COMB(NPAR,DMUDP(1:NPAR),COV(1:NPAR,1:NPAR))           
           IF (I.EQ.1) THEN
c>>> [MOD M006] B1 : m0 est ajustee des que MULTIPLA (aussi avec 1 orbite)
c    AVANT :     IF (NPLA.GT.1) THEN
             IF (MULTIPLA) THEN
c<<< [MOD M006]
                PLA(I)%MU = PLA(I)%MDYN-STAR%MASS
                DMUDP(NPAR) = -STAR%MASS   ! dmu = dmass = -d(lnmass)*mass 
                PLA(I)%DMU =
     &                ERR_COMB(NPAR,DMUDP(1:NPAR),COV(1:NPAR,1:NPAR))
             ELSE
                STAR%MASS = PLA(I)%MDYN    ! Only one orbit
                STAR%DMASS =
     &                ERR_COMB(NPAR,DMUDP(1:NPAR),COV(1:NPAR,1:NPAR))
             END IF
           ELSE
             PLA(I)%MU = PLA(I)%MDYN-PLA(I-1)%MDYN
             DMUDP(DKAL+1-NEL) = -3.d0*PLA(I-1)%MDYN 
             DMUDP(DKAL+6-NEL) = +2.d0*PLA(I-1)%MDYN
             PLA(I)%DMU =
     &                ERR_COMB(NPAR,DMUDP(1:NPAR),COV(1:NPAR,1:NPAR))
           END IF
           DMUDP(NPAR) = 0.d0
c>>> [MOD M008] B3 : pas d'orbite precedente pour I = 1 (indices -6 et -1)
c    AVANT :      DMUDP(DKAL+1-NEL) = 0.d0
c    AVANT :      DMUDP(DKAL+6-NEL) = 0.d0           
           IF (I.GT.1) THEN
              DMUDP(DKAL+1-NEL) = 0.d0
              DMUDP(DKAL+6-NEL) = 0.d0
           END IF
c<<< [MOD M008]

           ALPHA = PLA(I)%MDYN/PLA(I)%Q*(1.d0-PLA(I)%EXC)
           XX = S*S*ALPHA
           CALL KEPU_STUMPFF(XX,C0,C1,C2,C3)
           SC1 = C1*S
           S2C2 = C2*S*S
           S3C3 = C3*S*S*S
           TT = PLA(I)%MDYN*S3C3+PLA(I)%Q*SC1 ! Kepler's equation
           DTTDS = PLA(I)%MDYN*S2C2+PLA(I)%Q*C0
           DTTDA = (0.5d0/ALPHA)*(PLA(I)%MDYN*(S*S2C2-3.d0*S3C3)
     &          +PLA(I)%Q*(S*C0-SC1))
           DTTDM = S3C3
           DTTDQ = SC1
           PLA(I)%TP = STAR%T0-TT         
           DTPDP(1:NPAR) = 0.d0
           DTPDP(DKAL+1) = -DTTDQ*PLA(I)%Q
           DTPDP(1:NPAR) = DTPDP(1:NPAR)-DTTDM*DMUDP(1:NPAR) 
           DTPDP(DKAL+7) = DTPDP(DKAL+7)-DTTDS/FE
           DTPDP(DKAL+2) = DTPDP(DKAL+2)+DTTDS*DEDP(DKAL+2)*S/PLA(I)%EXC
           DTPDP(DKAL+3) = DTPDP(DKAL+3)+DTTDS*DEDP(DKAL+3)*S/PLA(I)%EXC
           DTPDP(DKAL+1) = DTPDP(DKAL+1)+DTTDA*ALPHA
           DTPDP(1:NPAR) = DTPDP(1:NPAR)
     &          -DTTDA*ALPHA/PLA(I)%MDYN*DMUDP(1:NPAR)
     &          +DTTDA*PLA(I)%MDYN/PLA(I)%Q*DEDP(1:NPAR)
           PLA(I)%DTP =
     &             ERR_COMB(NPAR,DTPDP(1:NPAR),COV(1:NPAR,1:NPAR))

           T2 = QQ*QQ+PP*PP        
           PLA(I)%TI = SQRT(T2)        ! Tan(i/2)
           PLA(I)%INC = 2.d0*ATAN(PLA(I)%TI)*DR
           DWDP(1:NPAR) = 0.d0
           DIDP(1:NPAR) = 0.d0
           DWDP(DKAL+4) = -PP/T2
           DWDP(DKAL+5) = QQ/T2

           IF (RADVEL) THEN
              PLA(I)%CO = QQ/PLA(I)%TI ! cos(Omega)
              PLA(I)%SO = PP/PLA(I)%TI         ! sin(Omega)
              PLA(I)%O = ATAN2(PLA(I)%SO,PLA(I)%CO)*DR
c>>> [MOD M050] B17 : derivees de i rangees aux parametres de l'orbite
c    I (DKAL+4, DKAL+5), et non a ceux de la premiere
c    AVANT :              DIDP(4) =  2.d0*PLA(I)%CO/(1.d0+T2)
c    AVANT :              DIDP(5) =  2.d0*PLA(I)%SO/(1.d0+T2)
              DIDP(DKAL+4) =  2.d0*PLA(I)%CO/(1.d0+T2)
              DIDP(DKAL+5) =  2.d0*PLA(I)%SO/(1.d0+T2)
c<<< [MOD M050]
              PLA(I)%DOO = ERR_COMB(NPAR,DWDP(1:NPAR),
     &                               COV(1:NPAR,1:NPAR))*DR
              PLA(I)%OM = PLA(I)%W-PLA(I)%O
              PLA(I)%PHI = PLA(I)%OM-PLA(I)%O
              PLA(I)%CP = COS(PLA(I)%PHI/DR)
              PLA(I)%SP = SIN(PLA(I)%PHI/DR)
              PLA(I)%DINC = ERR_COMB(NPAR,DIDP(1:NPAR),
     &                               COV(1:NPAR,1:NPAR))*DR
              PLA(I)%COM = COS(PLA(I)%OM/DR)
              PLA(I)%SOM = SIN(PLA(I)%OM/DR)

              DWDP(1:NPAR) = 0.d0
              DWDP(DKAL+2) = -PLA(I)%SW/PLA(I)%EXC
              DWDP(DKAL+3) = PLA(I)%CW/PLA(I)%EXC
              DWDP(DKAL+4) = PP/T2
              DWDP(DKAL+5) = -QQ/T2
              PLA(I)%DOM = ERR_COMB(NPAR,
     &                        DWDP(1:NPAR),COV(1:NPAR,1:NPAR))*DR
              DWDP(1:NPAR) = 0.d0
              DWDP(DKAL+2) = -PLA(I)%SW/PLA(I)%EXC
              DWDP(DKAL+3) = PLA(I)%CW/PLA(I)%EXC           
              DWDP(DKAL+4) = 2.d0*PP/T2
              DWDP(DKAL+5) = -2.d0*QQ/T2
              PLA(I)%DPHI = ERR_COMB(NPAR,
     &                        DWDP(1:NPAR),COV(1:NPAR,1:NPAR))*DR
           ELSE
              PLA(I)%CP = QQ/PLA(I)%TI         ! cos(omega-Omega)
              PLA(I)%SP = PP/PLA(I)%TI ! sin(omega-Omega)
              PLA(I)%PHI = ATAN2(PLA(I)%SP,PLA(I)%CP)*DR  
c>>> [MOD M050] B17 (meme correction) et B16 : sans VR, l'erreur sur i
c    n'etait jamais calculee (0 ou valeur indefinie a l'affichage)
c    AVANT :              DIDP(4) =  2.d0*PLA(I)%CP/(1.d0+T2)
c    AVANT :              DIDP(5) =  2.d0*PLA(I)%SP/(1.d0+T2)
              DIDP(DKAL+4) =  2.d0*PLA(I)%CP/(1.d0+T2)
              DIDP(DKAL+5) =  2.d0*PLA(I)%SP/(1.d0+T2)
              PLA(I)%DINC = ERR_COMB(NPAR,DIDP(1:NPAR),
     &                               COV(1:NPAR,1:NPAR))*DR
c<<< [MOD M050]
              PLA(I)%DPHI = ERR_COMB(NPAR,DWDP(1:NPAR),
     &                               COV(1:NPAR,1:NPAR))*DR
              PLA(I)%OM = 0.5d0*(PLA(I)%W+PLA(I)%PHI)
              PLA(I)%O = 0.5d0*(PLA(I)%W-PLA(I)%PHI)
              PLA(I)%CO = COS(PLA(I)%O/DR)
              PLA(I)%SO = SIN(PLA(I)%O/DR)
              PLA(I)%COM = COS(PLA(I)%OM/DR)
              PLA(I)%SOM = SIN(PLA(I)%OM/DR)
              PLA(I)%CO = COS(PLA(I)%O/DR)
              PLA(I)%SO = SIN(PLA(I)%O/DR)

              DWDP(1:NPAR) = 0.d0
              DWDP(DKAL+2) = -0.5d0*PLA(I)%SW/PLA(I)%EXC
              DWDP(DKAL+3) = 0.5d0*PLA(I)%CW/PLA(I)%EXC           
              DWDP(DKAL+4) = -0.5d0*PP/T2
              DWDP(DKAL+5) = 0.5d0*QQ/T2
              PLA(I)%DOM = ERR_COMB(NPAR,
     &                        DWDP(1:NPAR),COV(1:NPAR,1:NPAR))*DR
              DWDP(1:NPAR) = 0.d0
              DWDP(DKAL+2) = -0.5d0*PLA(I)%SW/PLA(I)%EXC
              DWDP(DKAL+3) = 0.5d0*PLA(I)%CW/PLA(I)%EXC     
              DWDP(DKAL+4) = 0.5d0*PP/T2
              DWDP(DKAL+5) = -0.5d0*QQ/T2
              PLA(I)%DOO = ERR_COMB(NPAR,
     &                        DWDP(1:NPAR),COV(1:NPAR,1:NPAR))*DR
           END IF
        END DO

        END      
      
C
C -----------------------------------------------------------------------------
C       Checking validity of current model in Levenberg-Marquardt
C -----------------------------------------------------------------------------
C

        SUBROUTINE MRQCHECK(N,P,TEST)

        USE DATA

        IMPLICIT NONE
c>>> [MOD G024] Bornes des fractions du flux libres (fonction)
        LOGICAL ::      GAIA_BADBETA    ! Free flux fractions out
c<<< [MOD G024]

        INTEGER*4       N               ! Dimension of parameter space

        REAL*8, DIMENSION(NPLA) :: MDYN ! Planet masses 
        REAL*8, DIMENSION(N) :: P    ! Parameters
        INTEGER*4 ::    I,J,DKAL
c>>> [MOD G018] Parallaxe libre : indice (fonction)
        INTEGER*4 ::    IPLX
c<<< [MOD G018]
        REAL*8 ::       MTOT,MSTAR,MFRAC,! Total mass (partial)
     &                  Z,Q,            ! Periaston & ln()
     &                  TP,             ! Tps de passage au periastre
     &                  NN,              ! Moyen mouvement / q
     &                  K,H,            ! e*[cos(w),sin(w)]/sqrt(1-e^2)
     &                  QQ,PP,          ! tan(i/2)*[cos(O),sin(O)]
     &                  PER,            ! Period / q
     &                  S0,             ! universal variable at T0
     &       FE,DFE,            ! Eccentricity function
     &       EXC                ! excentricite

c>>> [MOD M035] B23 : combinaison de masses d'un prior
        REAL*8 ::       MUF             ! Prior mass combination
c<<< [MOD M035]
        LOGICAL ::      TEST
        
        TEST = .FALSE.
c       print*,'avant',sngl(p)
        IF (MULTIPLA) THEN
           MSTAR = EXP(P(N))
        ELSE
           MSTAR = STAR%MASS
        END IF
        MTOT = MSTAR
        DO I = 1,NPLA
          DKAL = NEL*(I-1)
          Z = P(DKAL+1)
          K = P(DKAL+2)
          H = P(DKAL+3)
          QQ = P(DKAL+4)
          PP = P(DKAL+5)
          Q = EXP(Z)            ! Periastron       
          PER = EXP(P(DKAL+6))
          EXC = SQRT(K*K+H*H)
          CALL ECC_FUNC(EXC,FE,DFE)
          S0 = P(DKAL+7)/FE
          NN = DPI/PER          ! Mean motion
          MDYN(I) = NN*NN*(Q**3)    ! Dynamical mass
          IF (MULTIPLA) THEN
             MFRAC = (MDYN(I)-MTOT)/MDYN(I) ! Mfrac = (M(i)-M(i-1))/M(i)
             MTOT = MDYN(I)
c             TEST = TEST.OR.(MFRAC.LE.0.d0)
c             IF (TEST) print*,'Bahhh !'
          END IF
          TEST = TEST.OR.(EXC.GT.VPRIOR(3)%BOUND(2))
c>>> [MOD M053] C11 : borne inferieure de e aussi, comme RATIO_PRIORS
c    (sinon le L-M finit sous la borne et le MCMC refuse de partir)
          TEST = TEST.OR.(EXC.LT.VPRIOR(3)%BOUND(1))
c<<< [MOD M053]
c          if (test) print*,'test exc',test,exc,k,h
c          TEST = TEST.OR.(PER.GT.VPRIOR(1)%BOUND(2))
c     &               .OR.(PER.LT.VPRIOR(1)%BOUND(1))
c          if (test) print*,'test per',test,per
          TEST = TEST.OR.(Q.GT.VPRIOR(2)%BOUND(2))
     &               .OR.(Q.LT.VPRIOR(2)%BOUND(1))
c          if (test) print*,'test a',test,a
        END DO
        IF (MULTIPLA)
     &          TEST = TEST.OR.(MSTAR.LT.MTINY).OR.(MSTAR.GT.MHUGE)
c        if (test) print*,'masses',mtiny,mstar,mhuge,a,per,exc
c>>> [MOD M035] B23 : un pas qui sort des bornes d'un prior plat
c    (type 3) sur les masses est refuse, comme dans le MCMC (rapport
c    nul). Masses calculees comme dans COMPUTE_MAP.
        DO J = 0,NPRIOR
           IF (MPRIOR(J)%TYP.EQ.3) THEN
              MUF = SUM(MPRIOR(J)%BCOF(1:NPLA)*MDYN(1:NPLA))
              IF (MULTIPLA) MUF = MUF+MPRIOR(J)%BCOF(0)*MSTAR
              TEST = TEST.OR.(MUF.LT.MPRIOR(J)%BOUND(1))
     &                   .OR.(MUF.GT.MPRIOR(J)%BOUND(2))
           END IF
        END DO
c<<< [MOD M035]
        DO I = 1,N
          IF (P(I).NE.P(I)) TEST = .TRUE.
        END DO
c        if (test) stop
c>>> [MOD G013] Gaia : parallaxe strictement positive, comme dans
c    RATIO_PRIORS (indice suivant N : juste aux deux passages du L-M)
        IF (ISDATA(4)) TEST = TEST.OR.(P(N-NGAIA+4).LE.0.d0)
c<<< [MOD G013]
c>>> [MOD G024] Fractions du flux libres : >= 0, somme < 1
        IF (ISDATA(4)) TEST = TEST.OR.GAIA_BADBETA(P(N-NGAIA:N-1))
c<<< [MOD G024]
c>>> [MOD G018] Parallaxe libre strictement positive
        IF (PLXLIB) TEST = TEST.OR.(P(IPLX(N)).LE.0.d0)
c<<< [MOD G018]
        END    
C
      
C -----------------------------------------------------------------------------
C       Restart from new solution in L-M
C -----------------------------------------------------------------------------
C

        SUBROUTINE MRQRENEW(N,P)

        USE DATA

        IMPLICIT NONE

        INTEGER*4       N               ! Dimension of parameter space

c>>> [MOD M022] B19 : P a la dimension N du L-M en cours (N = NPAR-1 au
c    premier passage sans jitter)
c    AVANT :         REAL*8, DIMENSION(NPAR) :: P    ! Parameters
        REAL*8, DIMENSION(N) :: P       ! Parameters
c<<< [MOD M022]
        INTEGER*4 ::    I,DKAL
        REAL*8 ::       R,      ! Random number
     &                  MASS,   ! Dynamical mass   
     &                  M0,     ! Mean anomaly at T0
     &                  HH2,    ! Energy
     &                  C0,SC1,S2C2,S3C3, ! Stumpff functions        
     &                  S,      ! Universal variable
     &                  FE,DFE  ! Eccentricity function

        
        DO I = 1,NPLA
           CALL RANDOM_NUMBER(R)
           PLA(I)%O = 360.d0*R
           CALL RANDOM_NUMBER(R)
           PLA(I)%OM = 360.d0*R
           PLA(I)%W = PLA(I)%OM+PLA(I)%O
           PLA(I)%PHI = PLA(I)%OM-PLA(I)%O
           PLA(I)%CW = COS(PLA(I)%W/DR)
           PLA(I)%SW = SIN(PLA(I)%W/DR)
           PLA(I)%CP = COS(PLA(I)%PHI/DR)
           PLA(I)%SP = SIN(PLA(I)%PHI/DR)
           PLA(I)%COM = COS(PLA(I)%OM/DR)
           PLA(I)%SOM = SIN(PLA(I)%OM/DR)              
           PLA(I)%CO = COS(PLA(I)%O/DR)
           PLA(I)%SO = SIN(PLA(I)%O/DR)   
           DKAL = NEL*(I-1)
           P(DKAL+1) = LOG(PLA(I)%Q) 
           P(DKAL+2) = PLA(I)%EXC*PLA(I)%CW
           P(DKAL+3) = PLA(I)%EXC*PLA(I)%SW
           P(DKAL+4) = PLA(I)%TI*PLA(I)%CP
           P(DKAL+5) = PLA(I)%TI*PLA(I)%SP
           IF (RADVEL) THEN
              P(DKAL+4) = PLA(I)%TI*PLA(I)%CO
              P(DKAL+5) = PLA(I)%TI*PLA(I)%SO
           END IF
           P(DKAL+4) = PLA(I)%TI*PLA(I)%CO
           P(DKAL+5) = PLA(I)%TI*PLA(I)%SO
           P(DKAL+6) = LOG(PLA(I)%PER)
           CALL RANDOM_NUMBER(R)
           MASS = (DPI/PLA(I)%PER)**2*PLA(I)%Q**3
           HH2 = -(PLA(I)%EXC-1.d0)*MASS/PLA(I)%Q
c...                                hh2 = -2xEnergie = alpha pour kepu          
           M0 =  (STAR%T0-PLA(I)%TP)*(2.d0*R-1.d0)
           CALL KEP_UNIV(M0,PLA(I)%Q,MASS,HH2,S,C0,SC1,S2C2,S3C3)
           CALL ECC_FUNC(PLA(I)%EXC,FE,DFE)
           P(DKAL+7) = S*FE ! P7 = S*f(E)
        END DO
c>>> [MOD M006] B4 : V0 et jitter n'existent qu'avec ISDATA(2)
c    AVANT :  IF (RADVEL) THEN
        IF (ISDATA(2)) THEN
c<<< [MOD M006]
           P(NEL*NPLA+1) = STAR%V0
c>>> [MOD M022] B19 : pas de jitter au premier passage, masse en P(N)
c    AVANT :            IF (JITNUM.EQ.1) P(NEL*NPLA+2) = LOG(STAR%SIGJV)
           IF ((JITNUM.EQ.1).AND.(N.EQ.NPAR))
     &          P(NEL*NPLA+2) = LOG(STAR%SIGJV)
c<<< [MOD M022]
        END IF
c>>> [MOD M022] B19 : pas de jitter au premier passage, masse en P(N)
c    AVANT :         IF (MULTIPLA) P(NPAR) = LOG(STAR%MASS)        
        IF (MULTIPLA) P(N) = LOG(STAR%MASS)
c<<< [MOD M022]

        END    
        
C    
C -----------------------------------------------------------------------------
C    Calculation of FMAP & derivatives (HCI part only)
C        MAP = exp(-Chi2/2)*f(parameters) (f = priors)
C     => Replace Chi2 with Chi2-2*ln(f(parameters)) = -2*ln(MAP) = Chi2+FMAP    
C-----------------------------------------------------------------------------
C

        SUBROUTINE MRQMAPASTROM(N,P,FMAP,DFMAP,D2FMAP)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::   N               ! Dimension of parameter space
        REAL*8, DIMENSION(N,N) :: D2FMAP ! Second derivatives
        REAL*8, DIMENSION(N) :: DFMAP        ! First derivatives
        REAL*8, DIMENSION(NPLA) :: MDYN         ! Dynamical masses 
        REAL*8, DIMENSION(N) :: P            ! Parameters
c        REAL*8, DIMENSION(N) :: DLMUF        ! dln(mass)/dpars
c        REAL*8, DIMENSION(N,N) :: D2LMUF  ! d2ln(mass)/dpars^2
        REAL*8 ::       FMAP,           ! Merit function
     &                  MSTAR,          ! Stellar mass
     &                  QQ,PP,          ! tan(i/2)*[cos(O),sin(O)]
     &                  FM,DFM,D2FM,    ! Mass function & derivatives
     &                  MUF,LMUF,       ! Mass prior & lna
     &                  T2,T,           ! tan(i/2)
     &                  SI,CI,          ! sin(i),cos(i)
     &                  FF1,FF2,        ! Auxiliary (second der.)
     &                  Q,PER,NN,       ! Periastron, Period/q, mean-motion/q
     &                  LNQ,LNP,        ! ln(periastron, period / q)
     &                  CO,SO           ! cos,sin (Omega-omega)
c>>> [MOD M063] Densite de la phase
        REAL*8 ::       KX,HX,EX,       ! e*(cos,sin)(w), e
     &                  G1,G2           ! Derivatives of -3*ln(1-e)
c<<< [MOD M063]
        REAL*8, DIMENSION(:), ALLOCATABLE :: DLMUF    ! dln(mass)/dpars
        REAL*8, DIMENSION(:,:), ALLOCATABLE :: D2LMUF  ! d2ln(mass)/dpars^2
        INTEGER*4 ::    I,J,K,KM,IM          
c
        ALLOCATE(DLMUF(N))
        ALLOCATE(D2LMUF(N,N))
        IF (MULTIPLA) MSTAR = EXP(P(N))
c>>> [MOD M014] Prior logarithmique par defaut sur m0 : -2*ln(1/m0)
c    = +2*ln(m0) = +2*P(N), derivee 2 par rapport a P(N)
c<<< [MOD M014]
c>>> [MOD M078] terme de forme : seulement avec LMSHAPE
c    AVANT :        IF (MULTIPLA) THEN
        IF (MULTIPLA.AND.LMSHAPE) THEN
c<<< [MOD M078]
c>>> [MOD M014] suite
           FMAP = FMAP+2.d0*P(N)
           DFMAP(N) = DFMAP(N)+2.d0
        END IF
c<<< [MOD M014]

        DO I = 1,NPLA
          IM = NEL*(I-1)
          LNQ = P(IM+1)
          PER = EXP(P(IM+6))
          Q = EXP(LNQ)
          NN = DPI/PER
          MDYN(I) = NN*NN*(Q**3)           
        END DO

c...  Taking into account priors on masses in FMAP (-2*ln(prior(m)))    
        DLMUF = 0.d0
        D2LMUF = 0.d0
        DO J = 0,NPRIOR            
           MUF = SUM(MPRIOR(J)%BCOF(1:NPLA)*MDYN(1:NPLA))
           IF (MULTIPLA) MUF = MUF+MPRIOR(J)%BCOF(0)*MSTAR
           CALL FMAP_PRIOR(J,MUF,FM,DFM,D2FM)
           IF (MULTIPLA) THEN
              FF1 = MPRIOR(J)%BCOF(0)*MSTAR/MUF
              DLMUF(N) =  FF1
              D2LMUF(N,N) = FF1*(1.d0-FF1)
           END IF
           DO I = 1,NPLA
              IM = NEL*(I-1)
              FF1 = MPRIOR(J)%BCOF(I)*MDYN(I)/MUF
              DLMUF(IM+1) = 3.d0*FF1
              DLMUF(IM+6) = -2.d0*FF1
              FF2 = FF1*(1.d0-FF1)
              D2LMUF(IM+1,IM+1) = 9.d0*FF2
              D2LMUF(IM+1,IM+6) = -6.d0*FF2
              D2LMUF(IM+6,IM+6) = 4.d0*FF2
              D2LMUF(IM+6,IM+1) = D2LMUF(IM+1,IM+6)
              DO K = 1,NPLA
                 IF (K.NE.I) THEN
                    FF2 = FF1*MPRIOR(J)%BCOF(K)*MDYN(K)/MUF
                    KM = NEL*(K-1)
                    D2LMUF(IM+1,KM+1) = -9.d0*FF2
                    D2LMUF(IM+1,KM+6) = 6.d0*FF2
                    D2LMUF(IM+6,KM+1) = 6.d0*FF2
                    D2LMUF(IM+6,KM+6) = -4.d0*FF2
                 END IF
              END DO
              IF (MULTIPLA) THEN
                 FF2 = FF1*MPRIOR(J)%BCOF(0)*MSTAR/MUF
                 D2LMUF(IM+1,N) = -3.d0*FF2
                 D2LMUF(IM+6,N) = 2.d0*FF2
                 D2LMUF(N,IM+1) = -3.d0*FF2
                 D2LMUF(N,IM+6) = 2.d0*FF2
              END IF
           END DO
           FMAP = FMAP+FM
           DFMAP = DFMAP+DFM*DLMUF
           DO I = 1,N
              D2FMAP(:,I) = D2FMAP(:,I)+DFM*D2LMUF(:,I)
     &                                 +D2FM*DLMUF(I)*DLMUF(:)
           END DO
        END DO

        DO I = 1,NPLA
          IM = NEL*(I-1)
          LNQ = P(IM+1)
          LNP = P(IM+6)
          Q = EXP(LNQ)
          NN = DPI/EXP(LNP)
          QQ = P(IM+4)
          PP = P(IM+5)
          T2 = QQ*QQ+PP*PP    
          T = SQRT(T2)        ! Tan(i/2)
          CI = (1.d0-T2)/(1.d0+T2)  ! cos(i)
          SI = 2.d0*T/(1.d0+T2)      ! sin(i)           
          CO = QQ/T
          SO = PP/T

c>>> [MOD M078] Termes de forme (lois de q, P, phase, e, i, orbites non
c    liees) : seulement avec LMSHAPE. Sans eux, le L-M cherche le minimum
c    du chi2 et des lois a priori propres, pas le pic de densite (B43)
          IF (LMSHAPE) THEN
c<<< [MOD M078]
c...  Taking into account Period and periastron prior in FMAP
c...  prior(P) = 1/P (logarithmic prior) => -2*ln(prior(P))=+2*ln(P)          
c...  Idem for periastron
          FMAP = FMAP+2.d0*(LNP+LNQ)
          DFMAP(IM+1) = DFMAP(IM+1)+2.d0
          DFMAP(IM+6) = DFMAP(IM+6)+2.d0
c>>> [MOD M063] Phase : densite 1/P par unite de tp pour une orbite liee
c    (1/Pq si e >= 1) => +2*ln(P) = +2*ln(Pq)-3*ln(1-e) (e < 1)
          FMAP = FMAP+2.d0*LNP
          DFMAP(IM+6) = DFMAP(IM+6)+2.d0
          KX = P(IM+2)
          HX = P(IM+3)
          EX = SQRT(KX*KX+HX*HX)
          IF ((EX.LT.1.d0).AND.(EX.GT.0.d0)) THEN
             G1 = 3.d0/(1.d0-EX)
             G2 = 3.d0/(1.d0-EX)**2
             FMAP = FMAP-3.d0*LOG(1.d0-EX)
             DFMAP(IM+2) = DFMAP(IM+2)+G1*KX/EX
             DFMAP(IM+3) = DFMAP(IM+3)+G1*HX/EX
             D2FMAP(IM+2,IM+2) = D2FMAP(IM+2,IM+2)
     &                  +G2*KX*KX/(EX*EX)+G1*HX*HX/EX**3
             D2FMAP(IM+3,IM+3) = D2FMAP(IM+3,IM+3)
     &                  +G2*HX*HX/(EX*EX)+G1*KX*KX/EX**3
             D2FMAP(IM+2,IM+3) = D2FMAP(IM+2,IM+3)
     &                  +(G2/(EX*EX)-G1/EX**3)*KX*HX
             D2FMAP(IM+3,IM+2) = D2FMAP(IM+2,IM+3)
          END IF
c<<< [MOD M063]
c>>> [MOD M068] Orbites non liees : facteur de flyby.f et derivees
          CALL FLYBY_MAPLM(N,IM,P,FMAP,DFMAP,D2FMAP)
c<<< [MOD M068]
c...  Taking into account inc prior in FMAP (-2*ln(prior(i))=-2*ln(sin(i)))
c...        and related derivatives
          FMAP = FMAP-2.d0*LOG(SI)
          DFMAP(IM+4) = DFMAP(IM+4)-2.d0*CO*CI/T
          DFMAP(IM+5) = DFMAP(IM+5)-2.d0*SO*CI/T
          FF1 = CI/T2
c          FF2 = 2.d0*CI*CI/T2-4.d0/(T2*(1.d0+T2)*(1.d0+T2))
          FF2 = (2.d0*T2*T2-4.d0*T2-2.d0)/(T2*(1.d0+T2)**2)
          D2FMAP(IM+4,IM+4) = -2.d0*(FF2*CO*CO+FF1)
          D2FMAP(IM+4,IM+5) = D2FMAP(IM+4,IM+5)-2.d0*FF2*CO*SO
          D2FMAP(IM+5,IM+4) = -2.d0*FF2*CO*SO
          D2FMAP(IM+5,IM+5) = -2.d0*(FF2*SO*SO+FF1)
c>>> [MOD M078] fin des termes de forme
          END IF
c<<< [MOD M078]
c>>> [MOD M079] Sans les termes de forme, le facteur en e de la loi a
c    priori reste : (1-e)^1.5 d'une orbite liee, celui de flyby.f d'une
c    non liee (eps compris), |e-1| tenu a 0,01 au moins, comme le fit
c    rapide de Prepare
          IF (.NOT.LMSHAPE) CALL LM_EFACTOR(N,IM,P,FMAP,DFMAP,D2FMAP)
c<<< [MOD M079]
        END DO
        DEALLOCATE(DLMUF)
        DEALLOCATE(D2LMUF)
        
        END
      
c>>> [MOD M011] Lambda : nouvelle routine
C
C -----------------------------------------------------------------------------
C       Universal variable s at T0 from the true anomaly nu at T0
C -----------------------------------------------------------------------------
C
        SUBROUTINE NU_TO_S(CNU,SNU,EXC,Q,MU,S,OK)

        IMPLICIT NONE

        REAL*8 ::       CNU,SNU,        ! cos,sin(true anomaly)
     &                  EXC,Q,MU,       ! Eccentricity, periastron, mass
     &                  S,              ! Universal variable (output)
     &                  NU,ALPHA,X      ! Internals
        LOGICAL ::      OK              ! False if nu beyond asymptote

        OK = .TRUE.
        NU = ATAN2(SNU,CNU)
        ALPHA = MU/Q*(1.d0-EXC)
        IF (EXC.LT.1.d0-1.d-10) THEN
c...  Ellipse : s = E/sqrt(alpha), E eccentric anomaly
           X = 2.d0*ATAN2(SQRT(1.d0-EXC)*SIN(0.5d0*NU),
     &                    SQRT(1.d0+EXC)*COS(0.5d0*NU))
           S = X/SQRT(ALPHA)
        ELSE IF (EXC.GT.1.d0+1.d-10) THEN
c...  Hyperbola : s = F/sqrt(-alpha), F hyperbolic anomaly
           OK = (1.d0+EXC*CNU.GT.0.d0)
           X = SQRT((EXC-1.d0)/(EXC+1.d0))*TAN(0.5d0*NU)
           X = MIN(MAX(X,-1.d0+1.d-15),1.d0-1.d-15)
           S = 2.d0*ATANH(X)/SQRT(-ALPHA)
        ELSE
c...  Parabola
           S = TAN(0.5d0*NU)*SQRT(2.d0*Q/MU)
        END IF
        END
c<<< [MOD M011]
c>>> [MOD G002] Gaia : point de depart des parametres Gaia
C
C -----------------------------------------------------------------------------
C       Gaia : starting values of the Gaia parameters, orbits fixed
C       (linear least squares, see GAIA_LINFIT in gaia.f)
C -----------------------------------------------------------------------------
C
        SUBROUTINE GAIA_START(P)

        USE DATA

        IMPLICIT NONE

        REAL*8, DIMENSION(NPLA) ::
     &                  QQ,TP,NN,EXC,EXQ,CW,SW,CP,SP, ! Elements, as in
     &                  CI2,SI2,COM,SOM,CO,SO,CI,SI,  ! CHI2SEUL
     &                  GM,             ! Dynamical masses
     &                  MUF,            ! Planet masses
     &                  MFRAC,          ! Fractional masses
     &                  POSX,POSY       ! Fitted positions
        REAL*8, DIMENSION(2,NPLA) ::
     &                  E1,E2           ! Vecteurs de la base propre
        REAL*8 ::       P(NPAR),        ! Parameters (MCMC)
     &                  SIGMA,          ! Cumulative mass
     &                  SX(STAR%NDATAS),! Star / barycentre (AU)
     &                  SY(STAR%NDATAS)
        INTEGER*4 ::    K,I

        CALL ELEMENTS(P(1:NPAR),NN,QQ,EXC,EXQ,CW,SW,CI2,SI2,CP,SP,
     &                                CI,SI,COM,SOM,CO,SO,TP,MUF)
        SIGMA = EXP(P(NPAR))
        DO I = 1,NPLA
           SIGMA = SIGMA+MUF(I)
           GM(I) = SIGMA
           MFRAC(I) = MUF(I)/SIGMA
        END DO
        IF (RADVEL) THEN
           E1(1,:) = COM*CO-SOM*CI*SO
           E1(2,:) = COM*SO+SOM*CI*CO
           E2(1,:) = -SOM*CO-COM*CI*SO
           E2(2,:) = -SOM*SO+COM*CO*CI
        ELSE
           E1(1,:) = CI2*CW+SI2*CP
           E1(2,:) = CI2*SW-SI2*SP
           E2(1,:) = -CI2*SW-SI2*SP
           E2(2,:) = CI2*CW-SI2*CP
        END IF
c<<< [MOD G002]
c>>> [MOD G024] Fractions du flux libres : P arrive avec les beta du
c    L-M, passes en DELTA = MFRAC-beta pour le MCMC
        CALL GAIA_FLIPBETA(P(NPAR-NGAIA:NPAR-1),MFRAC)
        CALL GAIA_SETBETAMC(P(NPAR-NGAIA:NPAR-1),MFRAC)
c<<< [MOD G024]
c>>> [MOD G002] (suite)
        DO K = 1,STAR%NDATAS
           CALL POSFITS(STAR%TAS(K),GM,
     &                 NN,QQ,EXC,E1,E2,TP,MFRAC,POSX,POSY)
           CALL GAIA_STAR(POSX,POSY,MFRAC,SX(K),SY(K))
        END DO
        CALL GAIA_LINFIT(SX,SY,P(NPAR-NGAIA:NPAR-1))

        END
c<<< [MOD G002]
c>>> [MOD P003] nouvelles routines (PTYP_POLAIRE, PARAM_ORB, ORB_PARAM)
C
C -----------------------------------------------------------------------------
C       Polar parametrisations of an orbit (type PTYP = 100*M+10*A+E) :
C         A = 1 : SD  (p2,p3 : w+O,  p4,p5 : w-O, p6,p7 : lambda)
C         A = 2 : SN  (p2,p3 : w+O,  p4,p5 : O,   p6,p7 : lambda)
C         A = 3 : SEP (p2,p3 : w,    p4,p5 : O,   p6,p7 : lambda-O)
C         E = 0 : p1 = ln(a) ; E = 1 (EA) : p1 = ln(a* sin i), a* = a m/sig
C                 E = 2 (ER) : p1 = ln(a sin i)
C         M = 1 : mirror, same formulas for the orbit
C                 (pi-i, -O, w, lambda-2O) ; Jacobian 1
C       p2,p3 = s (cos,sin), s = e/sqrt(1-e^2) ; p4,p5 = t (cos,sin),
C       t = (1-e^2)^(1/4) sin(i/2) ; p6,p7 = (cos,sin)/P. lambda = mean
C       longitude at T0. Bound orbits only (e < 1).
C -----------------------------------------------------------------------------
C
        LOGICAL FUNCTION PTYP_POLAIRE(IT)

        IMPLICIT NONE

        INTEGER*4 ::    IT              ! Type of parametrisation

        PTYP_POLAIRE = ((IT/100).LE.1).AND.(MOD(IT,100)/10.GE.1)
     &       .AND.(MOD(IT,100)/10.LE.3).AND.(MOD(IT,10).LE.2)
     &       .AND.(IT.GT.0)
c<<< [MOD P003]
c>>> [MOD P004] Types cartesiens (40 : Cart-sigma, 50 : Cart-g), ecrits
c    aussi (CART_ORB, ORB_CART)
        PTYP_POLAIRE = PTYP_POLAIRE.OR.(IT.EQ.40).OR.(IT.EQ.50)
c<<< [MOD P004]
c>>> [MOD P003] (suite)

        END
C
C -----------------------------------------------------------------------------
C       Parameters PO of an orbit of type IT -> elements. SIGP = mass
C       inside the orbit (star + inner companions), used by EA. Outputs :
C       periastron, mean motion wrt q, e, angles, T0-tp, dynamical mass
C       SIG of the orbit, ln of (Jacobian orbit->parameters)/(default
C       prior), the default prior being sin(i)/(q Pq P) in
C       (q,Pq,e,i,w,O,tp) as for the parameters of type 0 (COMPUTE_MAP,
C       M063) : J/prior = e (1-e^2)^(-3/2) P^(-2) |d p1/d ln a|
C       (d p1/d ln a = 1, except EA : 3 sig/m - 2, at P, i, SIGP fixed).
C       OK false if the parameters give no orbit.
C -----------------------------------------------------------------------------
C
        SUBROUTINE PARAM_ORB(IT,PO,SIGP,Q,NQ,EXC,CI,SI,COM,SOM,CO,SO,
     &                       DT0,SIG,LNJP,OK)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    IT,             ! Type of parametrisation
     &                  IM,IA,IE,       ! Mirror, angles, scale
     &                  K               ! Newton iterations
        REAL*8 ::       PO(NEL),        ! Parameters of the orbit
     &                  SIGP,           ! Mass inside the orbit
     &                  Q,NQ,EXC,       ! Periastron, mean motion / q, e
     &                  CI,SI,          ! cos,sin(i)
     &                  COM,SOM,CO,SO,  ! cos,sin(omega,Omega)
     &                  DT0,            ! T0-tp
     &                  SIG,            ! Dynamical mass of the orbit
     &                  LNJP,           ! ln(J/prior)
     &                  S,T,X,UN,       ! Radii (s, t, 1/P), sin(i/2)
     &                  A2,A4,A6,       ! Angles of the pairs
     &                  OM,OO,LAM,INC,  ! omega, Omega, lambda, i
     &                  A,AS,PER,N,     ! a, a*, P, mean motion
     &                  M,XM,DX,KK,     ! Companion mass, Newton
     &                  DP1,            ! ln|d p1/d ln a|
     &                  M0              ! Mean anomaly at T0
        LOGICAL ::      OK              ! False if no orbit

c<<< [MOD P003]
c>>> [MOD P004] Types cartesiens : CART_ORB
        IF ((IT.EQ.40).OR.(IT.EQ.50)) THEN
           CALL CART_ORB(IT,PO,Q,NQ,EXC,CI,SI,COM,SOM,CO,SO,
     &                   DT0,SIG,LNJP,OK)
           RETURN
        END IF
c<<< [MOD P004]
c>>> [MOD P003] (suite)
        IM = IT/100
        IA = MOD(IT,100)/10
        IE = MOD(IT,10)
        OK = .TRUE.
        S = SQRT(PO(2)*PO(2)+PO(3)*PO(3))
        EXC = S/SQRT(1.d0+S*S)
        A2 = ATAN2(PO(3),PO(2))
        T = SQRT(PO(4)*PO(4)+PO(5)*PO(5))
        A4 = ATAN2(PO(5),PO(4))
        UN = SQRT(PO(6)*PO(6)+PO(7)*PO(7))
        A6 = ATAN2(PO(7),PO(6))
        X = T/(1.d0-EXC*EXC)**0.25d0
        IF ((X.GE.1.d0).OR.(UN.LE.0.d0)) THEN
           OK = .FALSE.
           RETURN
        END IF
c...  Angles (of the mirror orbit if IM = 1)
        SELECT CASE (IA)
           CASE (1)
              OM = 0.5d0*(A2+A4)
              OO = 0.5d0*(A2-A4)
              LAM = A6
           CASE (2)
              OO = A4
              OM = A2-A4
              LAM = A6
           CASE DEFAULT
              OM = A2
              OO = A4
              LAM = A6+A4
        END SELECT
        INC = 2.d0*ASIN(X)
        IF (IM.EQ.1) THEN
           INC = PI-INC
           LAM = LAM-2.d0*OO
           OO = -OO
        END IF
        CI = COS(INC)
        SI = SIN(INC)
        COM = COS(OM)
        SOM = SIN(OM)
        CO = COS(OO)
        SO = SIN(OO)
c...  Scale
        PER = 1.d0/UN
        N = DPI*UN
        DP1 = 0.d0
        IF ((IE.GE.1).AND.(SI.LE.0.d0)) THEN
           OK = .FALSE.
           RETURN
        END IF
        SELECT CASE (IE)
           CASE (0)
              A = EXP(PO(1))
              SIG = N*N*A**3
           CASE (2)
              A = EXP(PO(1))/SI
              SIG = N*N*A**3
           CASE DEFAULT
c...  a* = a m/sig and sig = n^2 a^3 : m sig^(-2/3) = a* n^(2/3), with
c...  sig = SIGP+m. Newton in ln(m) (derivative > 1/3, single root)
              IF (SIGP.LE.0.d0) THEN
                 OK = .FALSE.
                 RETURN
              END IF
              AS = EXP(PO(1))/SI
              KK = LOG(AS)+2.d0/3.d0*LOG(N)
              XM = KK+2.d0/3.d0*LOG(SIGP)
              DO K = 1,60
                 M = EXP(MIN(XM,700.d0))
                 DX = (XM-2.d0/3.d0*LOG(SIGP+M)-KK)
     &                /(1.d0-2.d0/3.d0*M/(SIGP+M))
                 XM = XM-DX
                 IF (ABS(DX).LT.1.d-14) EXIT
              END DO
              M = EXP(MIN(XM,700.d0))
              SIG = SIGP+M
              A = (SIG/(N*N))**(1.d0/3.d0)
              DP1 = LOG(ABS(3.d0*SIG/M-2.d0))
        END SELECT
        Q = A*(1.d0-EXC)
        NQ = SQRT(SIG/Q**3)
        M0 = LAM-OM-OO
        M0 = ATAN2(SIN(M0),COS(M0))
        DT0 = M0/N
        LNJP = LOG(MAX(EXC,1.d-300))-1.5d0*LOG(1.d0-EXC*EXC)
     &         -2.d0*LOG(PER)+DP1

        END
C
C -----------------------------------------------------------------------------
C       Elements -> parameters PO of an orbit of type IT (inverse of
C       PARAM_ORB). INC, OM, OO : i, omega, Omega ; DT0 = T0-tp ; SIG :
C       dynamical mass of the orbit, SIGP : mass inside it (EA).
C       OK false if e >= 1 (no polar parametrisation) or, for EA, if the
C       companion mass SIG-SIGP is not positive.
C -----------------------------------------------------------------------------
C
        SUBROUTINE ORB_PARAM(IT,Q,EXC,INC,OM,OO,DT0,SIG,SIGP,PO,OK)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    IT,             ! Type of parametrisation
     &                  IM,IA,IE        ! Mirror, angles, scale
        REAL*8 ::       Q,EXC,          ! Periastron, eccentricity
     &                  INC,OM,OO,      ! i, omega, Omega
     &                  DT0,            ! T0-tp
     &                  SIG,SIGP,       ! Masses of and inside the orbit
     &                  PO(NEL),        ! Parameters (output)
     &                  A,N,PER,        ! a, mean motion, period
     &                  LAM,OOM,IIM,    ! lambda, Omega, i (mirror)
     &                  A2,A4,A6,       ! Angles of the pairs
     &                  S,T             ! Radii
        LOGICAL ::      OK              ! False if impossible

c<<< [MOD P003]
c>>> [MOD P004] Types cartesiens : ORB_CART
        IF ((IT.EQ.40).OR.(IT.EQ.50)) THEN
           CALL ORB_CART(IT,Q,EXC,INC,OM,OO,DT0,SIG,PO,OK)
           RETURN
        END IF
c<<< [MOD P004]
c>>> [MOD P003] (suite)
        IM = IT/100
        IA = MOD(IT,100)/10
        IE = MOD(IT,10)
        OK = (EXC.GE.0.d0).AND.(EXC.LT.1.d0)
        IF (IE.EQ.1) OK = OK.AND.(SIG.GT.SIGP)
        IF (.NOT.OK) RETURN
        A = Q/(1.d0-EXC)
        N = SQRT(SIG/A**3)
        PER = DPI/N
        LAM = N*DT0+OM+OO
        IIM = INC
        OOM = OO
        IF (IM.EQ.1) THEN
           IIM = PI-INC
           LAM = LAM-2.d0*OO
           OOM = -OO
        END IF
        SELECT CASE (IA)
           CASE (1)
              A2 = OM+OOM
              A4 = OM-OOM
              A6 = LAM
           CASE (2)
              A2 = OM+OOM
              A4 = OOM
              A6 = LAM
           CASE DEFAULT
              A2 = OM
              A4 = OOM
              A6 = LAM-OOM
        END SELECT
        S = EXC/SQRT(1.d0-EXC*EXC)
        T = (1.d0-EXC*EXC)**0.25d0*SIN(0.5d0*IIM)
        SELECT CASE (IE)
           CASE (0)
              PO(1) = LOG(A)
           CASE (2)
              PO(1) = LOG(A*SIN(INC))
           CASE DEFAULT
              PO(1) = LOG(A*(SIG-SIGP)/SIG*SIN(INC))
        END SELECT
        PO(2) = S*COS(A2)
        PO(3) = S*SIN(A2)
        PO(4) = T*COS(A4)
        PO(5) = T*SIN(A4)
        PO(6) = COS(A6)/PER
        PO(7) = SIN(A6)/PER

        END
c<<< [MOD P003]
c>>> [MOD P004] nouvelles routines (CART_ORB, ORB_CART)
C
C -----------------------------------------------------------------------------
C       Cartesian parametrisations of an orbit (type 40 : Cart-sigma,
C       50 : Cart-g)
C       p1..p3 = (x,y,z), p4..p6 = (vx,vy,vz) : relative position and
C       velocity at T0 (AU, AU/day), x towards North, y towards East, z
C       such that position = r (E1 cos(nu) + E2 sin(nu)) + z part, as in
C       POSFITS : rotation R_z(Omega) R_x(i) R_z(omega) of the orbital
C       frame. p7 = ln(sig) (40) or ln(sig/r^3) (50), sig = dynamical mass
C       of the orbit. Any conic (bound or not).
C       Phase space : d3r d3v = dE dtp dh dw dH dO (H = h cos i), so
C       |d(params)/d(q,Pq,e,i,w,O,tp)| = sig^2 e sin(i)/(q Pq) (const.
C       factors dropped), the same for 40 and 50 (d ln g = d ln sig at
C       fixed position). Default prior (M063) : sin(i)/(q Pq) x 1/P
C       (e < 1) or 1/Pq (e >= 1), hence J/prior = sig^2 e P (or Pq).
C -----------------------------------------------------------------------------
C
        SUBROUTINE CART_ORB(IT,PO,Q,NQ,EXC,CI,SI,COM,SOM,CO,SO,
     &                      DT0,SIG,LNJP,OK)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    IT              ! Type (40 or 50)
        REAL*8 ::       PO(NEL),        ! Parameters of the orbit
     &                  Q,NQ,EXC,       ! Periastron, mean motion / q, e
     &                  CI,SI,          ! cos,sin(i)
     &                  COM,SOM,CO,SO,  ! cos,sin(omega,Omega)
     &                  DT0,            ! T0-tp
     &                  SIG,            ! Dynamical mass of the orbit
     &                  LNJP,           ! ln(J/prior)
     &                  X(3),V(3),      ! Position, velocity
     &                  H(3),HN,        ! Angular momentum, norm
     &                  EV(3),          ! Eccentricity vector
     &                  N(3),QV(3),     ! Node, 3rd axis in the plane
     &                  R,HXY,          ! r, norm of (h_x,h_y)
     &                  CU,SU,CNU,SNU,  ! cos,sin(omega+nu), cos,sin(nu)
     &                  S,ALPHA,XX,     ! Universal variable, alpha
     &                  C0,C1,C2,C3,    ! Stumpff functions
     &                  XP              ! P (e < 1) or Pq
        LOGICAL ::      OK,             ! False if no orbit
     &                  OKNU            ! Valid true anomaly

        OK = .TRUE.
        X = PO(1:3)
        V = PO(4:6)
        R = SQRT(SUM(X*X))
        IF (IT.EQ.50) THEN
           SIG = EXP(PO(7))*R**3
        ELSE
           SIG = EXP(PO(7))
        END IF
        H(1) = X(2)*V(3)-X(3)*V(2)
        H(2) = X(3)*V(1)-X(1)*V(3)
        H(3) = X(1)*V(2)-X(2)*V(1)
        HN = SQRT(SUM(H*H))
        IF ((R.LE.0.d0).OR.(HN.LE.0.d0).OR.(SIG.LE.0.d0)) THEN
           OK = .FALSE.
           RETURN
        END IF
        EV(1) = (V(2)*H(3)-V(3)*H(2))/SIG-X(1)/R
        EV(2) = (V(3)*H(1)-V(1)*H(3))/SIG-X(2)/R
        EV(3) = (V(1)*H(2)-V(2)*H(1))/SIG-X(3)/R
        EXC = SQRT(SUM(EV*EV))
        Q = HN*HN/(SIG*(1.d0+EXC))
        CI = H(3)/HN
        HXY = SQRT(H(1)*H(1)+H(2)*H(2))
        SI = HXY/HN
c...  Node N = (cos O, sin O, 0) = (-h_y, h_x, 0)/|..| ; QV = h/|h| x N
        IF (HXY.GT.0.d0) THEN
           N(1) = -H(2)/HXY
           N(2) = H(1)/HXY
        ELSE
           N(1) = 1.d0
           N(2) = 0.d0
        END IF
        N(3) = 0.d0
        QV(1) = (H(2)*N(3)-H(3)*N(2))/HN
        QV(2) = (H(3)*N(1)-H(1)*N(3))/HN
        QV(3) = (H(1)*N(2)-H(2)*N(1))/HN
        CO = N(1)
        SO = N(2)
        IF (EXC.GT.0.d0) THEN
           COM = SUM(EV*N)/EXC
           SOM = SUM(EV*QV)/EXC
        ELSE
           COM = 1.d0
           SOM = 0.d0
        END IF
        CU = SUM(X*N)/R
        SU = SUM(X*QV)/R
        CNU = CU*COM+SU*SOM
        SNU = SU*COM-CU*SOM
        CALL NU_TO_S(CNU,SNU,EXC,Q,SIG,S,OKNU)
        IF (.NOT.OKNU) THEN
           OK = .FALSE.
           RETURN
        END IF
        ALPHA = SIG/Q*(1.d0-EXC)
        XX = S*S*ALPHA
        CALL KEPU_STUMPFF(XX,C0,C1,C2,C3)
        DT0 = SIG*C3*S**3+Q*C1*S
        NQ = SQRT(SIG/Q**3)
        XP = DPI/NQ
        IF (EXC.LT.1.d0) XP = XP/(1.d0-EXC)**1.5d0
        LNJP = 2.d0*LOG(SIG)+LOG(MAX(EXC,1.d-300))+LOG(XP)

        END
C
C -----------------------------------------------------------------------------
C       Elements -> parameters PO of a cartesian type IT (inverse of
C       CART_ORB). DT0 = T0-tp, SIG : dynamical mass of the orbit
C -----------------------------------------------------------------------------
C
        SUBROUTINE ORB_CART(IT,Q,EXC,INC,OM,OO,DT0,SIG,PO,OK)

        USE DATA

        IMPLICIT NONE

        INTEGER*4 ::    IT              ! Type (40 or 50)
        REAL*8 ::       Q,EXC,          ! Periastron, eccentricity
     &                  INC,OM,OO,      ! i, omega, Omega
     &                  DT0,            ! T0-tp
     &                  SIG,            ! Dynamical mass of the orbit
     &                  PO(NEL),        ! Parameters (output)
     &                  DT,ALPHA,       ! T0-tp (copy), alpha
     &                  S,C0,SC1,S2C2,S3C3, ! Universal variable at T0
     &                  XO,YO,R,VXO,VYO,! Orbital frame position, speed
     &                  PH(3),QH(3),    ! Periastron, 90 deg further
     &                  CI,SI,COM,SOM,CO,SO ! cos,sin of the angles
        LOGICAL ::      OK              ! False if impossible

        OK = (SIG.GT.0.d0).AND.(Q.GT.0.d0).AND.(EXC.GE.0.d0)
        IF (.NOT.OK) RETURN
        DT = DT0
        ALPHA = SIG*(1.d0-EXC)/Q
        CALL KEP_UNIV(DT,Q,SIG,ALPHA,S,C0,SC1,S2C2,S3C3)
        XO = Q-SIG*S2C2
        YO = SQRT(Q*SIG*(1.d0+EXC))*SC1
        R = SQRT(XO*XO+YO*YO)
        VXO = -SIG*SC1/R
        VYO = SQRT(Q*SIG*(1.d0+EXC))*C0/R
        CI = COS(INC)
        SI = SIN(INC)
        COM = COS(OM)
        SOM = SIN(OM)
        CO = COS(OO)
        SO = SIN(OO)
        PH(1) = COM*CO-SOM*CI*SO
        PH(2) = COM*SO+SOM*CI*CO
        PH(3) = SOM*SI
        QH(1) = -SOM*CO-COM*CI*SO
        QH(2) = -SOM*SO+COM*CI*CO
        QH(3) = COM*SI
        PO(1:3) = XO*PH+YO*QH
        PO(4:6) = VXO*PH+VYO*QH
        IF (IT.EQ.50) THEN
           PO(7) = LOG(SIG/R**3)
        ELSE
           PO(7) = LOG(SIG)
        END IF

        END
c<<< [MOD P004]
c>>> [MOD P005] nouvelles routines (CHOIX_PTYP, PTYP_NOM)
C
C -----------------------------------------------------------------------------
C       Automatic choice of the parametrisation of each orbit, from the
C       starting orbits (L-M) and the data.
C       Resolved orbit (own relative astrometry) :
C         covered (span of its data >= 0.99 P) : SD, SN with RV ; mirror
C           if i > 90 deg
C         partial arc, bound or not : cartesian (CART1 if it is the only
C           one, Cart-sigma otherwise)
C       Unresolved orbit :
C         seen by Gaia : SD, SN with RV ; mirror if i > 90 deg
C         otherwise : SEP with RV ; SD without (only its reflex in the
C           imaging of another companion), mirror if i > 90 deg
C       Scale : EA (ln(a* sin i)) without own data (relative astrometry or
C       own relative RV) if the stellar mass is fitted ; ER (ln(a sin i))
C       with its own relative RV only, unseen by any astrometry ; ln(a)
C       otherwise. Seen by RV : stellar RV, or relative RV of this
C       companion or of an outer one.
C       Warnings (no refusal) : face-on orbit on a partial arc ; Gaia only
C       with beta > 0.8 B ; several resolved orbits on partial arcs.
C       An orbit unbound at the start (e >= 1) cannot take a polar type :
C       former parametrisation (type 0), with a warning.
C -----------------------------------------------------------------------------
C
        SUBROUTINE CHOIX_PTYP()

        USE DATA

        IMPLICIT NONE

c<<< [MOD P005]
c>>> [MOD P006] Arc partiel seul : Cart-g (50), confirme par le banc
c    (nuit du 23 au 24 novembre 2026) ; Cart-sigma garde pour plusieurs
c    AVANT : c...  Cart-sigma (40), validated ; Cart-g (50) proposed,
c    AVANT : c...  to be confirmed
c    AVANT :         INTEGER*4, PARAMETER :: CART1 = 40
c...  Cartesian type of a single resolved orbit on a partial arc :
c...  Cart-g (50), confirmed by the bench ; Cart-sigma (40) for several
        INTEGER*4, PARAMETER :: CART1 = 50
c<<< [MOD P006]
c>>> [MOD P005] (suite)
        INTEGER*4 ::    I,J,NPART,      ! Indexes, # of partial arcs
     &                  IA,IE,IM        ! Angles, scale, mirror
        LOGICAL, DIMENSION(NPLA) ::
     &                  RESOL,          ! Own relative astrometry
     &                  COUV,           ! Covered over a period
     &                  VRP,            ! Own relative RV
     &                  VUEVR,          ! Seen by RV
     &                  VUEAST          ! Seen by astrometry
        LOGICAL ::      RETRO           ! i > 90 deg
        REAL*8 ::       PER,            ! Period
     &                  INC,            ! Inclination (deg)
     &                  SIG,SIGP,       ! Masses of and inside the orbit
     &                  BB              ! Mass fraction of the companion
        CHARACTER*16 :: PTYP_NOM        ! Name of a type (function)

        NPART = 0
        DO I = 1,NPLA
           RESOL(I) = (PLA(I)%NDATAS.GT.0)
           VRP(I) = ISDATA(3).AND.(PLA(I)%NDATVR.GT.0)
           COUV(I) = .FALSE.
           IF (RESOL(I).AND.(PLA(I)%EXC.LT.1.d0)) THEN
              PER = PLA(I)%PER/(1.d0-PLA(I)%EXC)**1.5d0
              COUV(I) = (MAXVAL(PLA(I)%TAS(1:PLA(I)%NDATAS))
     &             -MINVAL(PLA(I)%TAS(1:PLA(I)%NDATAS)).GE.0.99d0*PER)
           END IF
           IF (RESOL(I).AND.(.NOT.COUV(I))) NPART = NPART+1
        END DO
        DO I = 1,NPLA
           VUEVR(I) = ISDATA(2).AND.(STAR%NDATVR.GT.0)
           VUEAST(I) = ISDATA(4)
           DO J = I,NPLA
              VUEVR(I) = VUEVR(I).OR.VRP(J)
              VUEAST(I) = VUEAST(I).OR.RESOL(J)
           END DO
        END DO

        SIGP = STAR%MASS
        DO I = 1,NPLA
           SIG = (DPI/PLA(I)%PER)**2*PLA(I)%Q**3
           INC = 2.d0*ATAN(PLA(I)%TI)/PI*180.d0
           RETRO = (INC.GT.90.d0)
c...  Scale
           IE = 0
           IF ((.NOT.(RESOL(I).OR.VRP(I))).AND.MULTIPLA) THEN
              IE = 1
           ELSE IF ((.NOT.VUEAST(I)).AND.VRP(I)) THEN
              IE = 2
           END IF
c...  Angles and mirror
           IM = 0
           IF (RESOL(I).AND.(.NOT.COUV(I))) THEN
              IA = 0
              PTYP(I) = 40
              IF (NPART.EQ.1) PTYP(I) = CART1
              IF (MIN(INC,180.d0-INC).LT.5.d0) WRITE(SD,*)
     &             'Warning : orbit',I,' seen face-on on a partial',
     &             ' arc : slow or no convergence expected'
           ELSE IF (RESOL(I).OR.ISDATA(4)) THEN
              IA = 1
              IF (VUEVR(I)) IA = 2
              IF (RETRO) IM = 1
           ELSE
              IA = 1
              IF (VUEVR(I)) IA = 3
              IF (RETRO.AND.(.NOT.VUEVR(I))) IM = 1
           END IF
           IF (IA.GT.0) THEN
              PTYP(I) = 100*IM+10*IA+IE
              IF (PLA(I)%EXC.GE.1.d0) THEN
                 WRITE(SD,*)'Warning : orbit',I,' unbound at the',
     &                ' start, former parametrisation kept'
                 PTYP(I) = 0
              END IF
           END IF
c...  Gaia only, beta close to B : second solution of same chi2
           IF (ISDATA(4).AND.(.NOT.ANY(RESOL)).AND.(.NOT.ISDATA(2))
     &          .AND.(SIG.GT.SIGP)) THEN
              BB = (SIG-SIGP)/SIG
              IF (GBETA(I).GT.0.8d0*BB) WRITE(SD,*)
     &             'Warning : orbit',I,' seen by Gaia only, with a',
     &             ' flux fraction close to its mass fraction :',
     &             ' a second solution of same chi2 may exist'
           END IF
           SIGP = SIG
           WRITE(SD,*)'Orbit',I,' : parametrisation ',
     &          TRIM(PTYP_NOM(PTYP(I))),' (type',PTYP(I),')'
        END DO
        IF (NPART.GE.2) WRITE(SD,*)'Warning :',NPART,' resolved',
     &       ' orbits on partial arcs : long run expected'

        END
C
C -----------------------------------------------------------------------------
C       Name of a parametrisation type (note, section 2) ; ' for the
C       mirror
C -----------------------------------------------------------------------------
C
        CHARACTER*16 FUNCTION PTYP_NOM(IT)

        IMPLICIT NONE

        INTEGER*4 ::    IT              ! Type
        CHARACTER*3 ::  ANG             ! Angles

        SELECT CASE (IT)
           CASE (0)
              PTYP_NOM = 'former (type 0)'
              RETURN
           CASE (40)
              PTYP_NOM = 'Cart-sigma'
              RETURN
           CASE (50)
              PTYP_NOM = 'Cart-g'
              RETURN
        END SELECT
        SELECT CASE (MOD(IT,100)/10)
           CASE (1)
              ANG = 'SD'
           CASE (2)
              ANG = 'SN'
           CASE DEFAULT
              ANG = 'SEP'
        END SELECT
        PTYP_NOM = TRIM(ANG)
        IF (IT/100.EQ.1) PTYP_NOM = TRIM(PTYP_NOM)//''''
        IF (MOD(IT,10).EQ.1) PTYP_NOM = TRIM(PTYP_NOM)//'-EA'
        IF (MOD(IT,10).EQ.2) PTYP_NOM = TRIM(PTYP_NOM)//'-ER'

        END
c<<< [MOD P005]
c>>> [MOD G024] nouvelle routine (GAIA_BETAP)
C
C -----------------------------------------------------------------------------
C       Flux fractions of a point P of the MCMC : B = GBETA0, and for a free
C       one MFRAC(I)-DELTA (gaia.f, GAIA_FLIPBETA), MFRAC as in CHI2SEUL
C -----------------------------------------------------------------------------
C
        SUBROUTINE GAIA_BETAP(P,B)

        USE DATA

        IMPLICIT NONE

        REAL*8, DIMENSION(NPLA) ::
     &                  QQ,TP,NN,EXC,EXQ,CW,SW,CP,SP, ! Elements, as in
     &                  CI2,SI2,COM,SOM,CO,SO,CI,SI, ! CHI2SEUL
     &                  MUF,            ! Planet masses
     &                  MFRAC,          ! Fractional masses
     &                  B               ! Flux fractions (output)
        REAL*8 ::       P(NPAR),        ! Parameters (MCMC)
     &                  SIGMA           ! Cumulative mass
        INTEGER*4 ::    I,K

        B = GBETA0
        IF (NBFREE.EQ.0) RETURN
        CALL ELEMENTS(P(1:NPAR),NN,QQ,EXC,EXQ,CW,SW,CI2,SI2,CP,SP,
     &                                  CI,SI,COM,SOM,CO,SO,TP,MUF)
        MFRAC = 0.d0
        IF (MULTIPLA) THEN
           SIGMA = EXP(P(NPAR))
           DO I = 1,NPLA
              SIGMA = SIGMA+MUF(I)
              MFRAC(I) = MUF(I)/SIGMA
           END DO
        END IF
        DO K = 1,NBFREE
           I = IBFREE(K)
           B(I) = MFRAC(I)-P(NPAR-NGAIA+4+COLNUM+K)
        END DO

        END
c<<< [MOD G024]
