c@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
c Implemented by A. C. Kellerman, including improved calls to
c bessj from Jay Albert (formerly in TS07j_2015.f).
c The model itself (EXTERN_TS07D and the routines it calls) is shared
c with the July 2017 version, in ts07d_shared.f; this version only
c differs in the Bessel functions of the tail sheets (bessj0, bessj1,
c bessj below).

      SUBROUTINE TS07D_2015 (XGSM,YGSM,ZGSM,BX,BY,BZ)
   
      IMPLICIT NONE

      REAL*8 XGSM,YGSM,ZGSM,BX,BY,BZ,PSS
      REAL*8 PDYN,TILT,AAA,SPS,CPS,BBB,PSI,CCC,A07
      INTEGER*4 M_INX,N_INX,NTOT
    
      PARAMETER(NTOT=101)

      REAL*8 BXCF,BYCF,BZCF
      REAL*8 BXR11,BYR11,BZR11
      REAL*8 BXR12,BYR12,BZR12
      REAL*8 BXR21a,BYR21a,BZR21a
      REAL*8 BXR21s,BYR21s,BZR21s

!      REAL*8, DIMENSION(5) :: BXTS,BYTS,BZTS
!      REAL*8, DIMENSION(5,4) :: BXTO,BYTO,BZTO,BXTE,BYTE,BZTE

      REAL*8 BXTS,BYTS,BZTS
      DIMENSION BXTS(5),BYTS(5),BZTS(5)
      REAL*8 BXTO,BYTO,BZTO,BXTE,BYTE,BZTE
      DIMENSION BXTO(5,4),BYTO(5,4),BZTO(5,4),BXTE(5,4),
     &BYTE(5,4),BZTE(5,4)


! for compatibility with older compilers:
!      REAL*8 BXTS(5),BYTS(5),BZTS(5)
!      REAL*8 BXTO(5,4),BYTO(5,4),BZTO(5,4),BXTE(5,4),BYTE(5,4),BZTE(5,4)

      COMMON /GEOPACK1/ AAA(10),SPS,CPS,BBB(3),PSI,CCC(18)
      COMMON /TS07D_DATA/ M_INX,N_INX,PDYN,TILT,A07(NTOT)

      PSS = PSI * 1.D0 

c      print *, '========================'
c      print *, 'M_INX = ',M_INX
c      print *, 'N_INX = ',N_INX
c      print *, 'PDYN = ',PDYN
c      print *, 'TILT = ', TILT
c      print *, 'PSI = ', PSI 
c      print *, '========================'
          
      CALL EXTERN_TS07D (2015,0,A07,NTOT,M_INX,N_INX,PSS,PDYN,XGSM,YGSM,ZGSM,
     *BXCF,BYCF,BZCF,
     *BXTS,BYTS,BZTS,BXTO,BYTO,BZTO,BXTE,BYTE,BZTE,
     *BXR11,BYR11,BZR11,BXR12,BYR12,BZR12,BXR21a,BYR21a,BZR21a,BXR21s,
     *BYR21s,BZR21s,BX,BY,BZ)

      RETURN

      END

c
c%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

C
      DOUBLE PRECISION FUNCTION bessj0(x)
      IMPLICIT REAL*8 (A-H,O-Z)
      SAVE p1,p2,p3,p4,p5,q1,q2,q3,q4,q5,r1,r2,r3,r4,r5,r6,s1,s2,s3,s4,
     *s5,s6
      DATA p1,p2,p3,p4,p5/1.d0,-.1098628627d-2,.2734510407d-4,
     *-.2073370639d-5,.2093887211d-6/, q1,q2,q3,q4,q5/-.1562499995d-1,
     *.1430488765d-3,-.6911147651d-5,.7621095161d-6,-.934945152d-7/
      DATA r1,r2,r3,r4,r5,r6/57568490574.d0,-13362590354.d0,
     *651619640.7d0,-11214424.18d0,77392.33017d0,-184.9052456d0/,s1,s2,
     *s3,s4,s5,s6/57568490411.d0,1029532985.d0,9494680.718d0,
     *59272.64853d0,267.8532712d0,1.d0/
      if(Dabs(x).lt.8.D0)then
        y=x**2
        bessj0=(r1+y*(r2+y*(r3+y*(r4+y*(r5+y*r6)))))/(s1+y*(s2+y*(s3+y*
     *(s4+y*(s5+y*s6)))))
      else
        ax=Dabs(x)
        z=8.D0/ax
        y=z**2
        xx=ax-.785398164D0
        bessj0=Dsqrt(.636619772/ax)*(Dcos(xx)*(p1+y*(p2+y*(p3+y*(p4+y*
     *p5))))-z*Dsin(xx)*(q1+y*(q2+y*(q3+y*(q4+y*q5)))))
      endif
      return
      END
C  (C) Copr. 1986-92 Numerical Recipes Software .)+1YX39'=K+1.

C+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++

      DOUBLE PRECISION FUNCTION bessj1(x)
      IMPLICIT REAL*8 (A-H,O-Z)
      SAVE p1,p2,p3,p4,p5,q1,q2,q3,q4,q5,r1,r2,r3,r4,r5,r6,s1,s2,s3,s4,
     *s5,s6
      DATA r1,r2,r3,r4,r5,r6/72362614232.d0,-7895059235.d0,
     *242396853.1d0,-2972611.439d0,15704.48260d0,-30.16036606d0/,s1,s2,
     *s3,s4,s5,s6/144725228442.d0,2300535178.d0,18583304.74d0,
     *99447.43394d0,376.9991397d0,1.d0/
      DATA p1,p2,p3,p4,p5/1.d0,.183105d-2,-.3516396496d-4,
     *.2457520174d-5,-.240337019d-6/, q1,q2,q3,q4,q5/.04687499995d0,
     *-.2002690873d-3,.8449199096d-5,-.88228987d-6,.105787412d-6/
      if(Dabs(x).lt.8.D0)then
        y=x**2
        bessj1=x*(r1+y*(r2+y*(r3+y*(r4+y*(r5+y*r6)))))/(s1+y*(s2+y*(s3+
     *y*(s4+y*(s5+y*s6)))))
      else
        ax=Dabs(x)
        z=8.D0/ax
        y=z**2
        xx=ax-2.356194491D0
        bessj1=Dsqrt(.636619772/ax)*(Dcos(xx)*(p1+y*(p2+y*(p3+y*(p4+y*
     *p5))))-z*Dsin(xx)*(q1+y*(q2+y*(q3+y*(q4+y*q5)))))*Dsign(1.D0,x)
      endif
      return
      END
C  (C) Copr. 1986-92 Numerical Recipes Software .)+1YX39'=K+1.
c ===================================================================
      DOUBLE PRECISION FUNCTION bessj(n,x)
      IMPLICIT REAL*8 (A-H,O-Z)
      PARAMETER (IACC=40,BIGNO=1.D10,BIGNI=1.D-10)
CU    USES bessj0,bessj1
      if(n.lt.2)pause 'bad argument n in bessj'
      ax=Dabs(x)
      if(ax.eq.0.D0)then
        bessj=0.
      else if(ax.gt.Dfloat(n))then
        tox=2.D0/ax
        bjm=bessj0(ax)
        bj=bessj1(ax)
        do 11 j=1,n-1
          bjp=j*tox*bj-bjm
          bjm=bj
          bj=bjp
11      continue
        bessj=bj
      else
        tox=2.D0/ax
        m=2*((n+int(Dsqrt(Dfloat(IACC*n))))/2)
        bessj=0.D0
        jsum=0
        sum=0.D0
        bjp=0.D0
        bj=1.D0
        do 12 j=m,1,-1
          bjm=j*tox*bj-bjp
          bjp=bj
          bj=bjm
          if(Dabs(bj).gt.BIGNO)then
            bj=bj*BIGNI
            bjp=bjp*BIGNI
            bessj=bessj*BIGNI
            sum=sum*BIGNI
          endif
          if(jsum.ne.0)sum=sum+bj
          jsum=1-jsum
          if(j.eq.n)bessj=bjp
12      continue
        sum=2.D0*sum-bj
        bessj=bessj/sum
      endif
      if(x.lt.0.D0.and.mod(n,2).eq.1)bessj=-bessj
      return
      END
