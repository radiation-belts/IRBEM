!***************************************************************************************************
! Copyright 2003 N. Tsyganenko
!
! This file is part of IRBEM-LIB.
!
!    IRBEM-LIB is free software: you can redistribute it and/or modify
!    it under the terms of the GNU Lesser General Public License as published by
!    the Free Software Foundation, either version 3 of the License, or
!    (at your option) any later version.
!
!    IRBEM-LIB is distributed in the hope that it will be useful,
!    but WITHOUT ANY WARRANTY; without even the implied warranty of
!    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
!    GNU Lesser General Public License for more details.
!
!    You should have received a copy of the GNU Lesser General Public License
!    along with IRBEM-LIB.  If not, see <http://www.gnu.org/licenses/>.
!
C=================================================================================

C
c
      SUBROUTINE T01_S (PARMOD,X,Y,Z,BX,BY,BZ)   !   S - for "storms"
c
C    this is a storm-time version of the T01, with some modifications (including the 3rd index, G3)

c-------------------------------------------------------------------- older comments:
c
C   A DATA-BASED MODEL OF THE EXTERNAL (I.E., WITHOUT EARTH'S CONTRIBUTION) PART OF THE
C   MAGNETOSPHERIC MAGNETIC FIELD, CALIBRATED BY
C    (1) SOLAR WIND PRESSURE PDYN (NANOPASCALS),
C    (2) DST (NANOTESLA),
C    (3) BYIMF,
C    (4) BZIMF (NANOTESLA)
C    (5) G2-INDEX
C    (6) G3-INDEX  (SEE TSYGANENKO, SINGER, AND KASPER [2003] FOR EXACT DEFINITIONS OF G2 AND G3)

c   THESE INPUT PARAMETERS SHOULD BE PLACED IN THE FIRST 6 ELEMENTS
c   OF THE ARRAY PARMOD(10).
C
C   THE REST OF THE INPUT VARIABLES ARE: THE GEODIPOLE TILT ANGLE PS (RADIANS),
C     AND   X,Y,Z -  GSM POSITION (RE)
C
c   IOPT  IS JUST A DUMMY INPUT PARAMETER, NECESSARY TO MAKE THIS SUBROUTINE
C   COMPATIBLE WITH THE TRACING SOFTWARE PACKAGE (GEOPACK). IN THIS MODEL
C   IT DOES NOT AFFECT THE OUTPUT FIELD.
c
C*******************************************************************************************
c** ATTENTION:  THE MODEL IS BASED ON DATA TAKEN SUNWARD FROM X=-15Re, AND HENCE BECOMES   *
C**              INVALID AT LARGER TAILWARD DISTANCES !!!                                  *
C*******************************************************************************************
C
c   OUTPUT:  GSM COMPONENTS OF THE EXTERNAL MAGNETIC FIELD (BX,BY,BZ, nanotesla)
C            COMPUTED AS A SUM OF CONTRIBUTIONS FROM PRINCIPAL FIELD SOURCES
C
c  (C) Copr. 2003, Nikolai A. Tsyganenko, USRA, Code 695, NASA GSFC
c      Greenbelt, MD 20771, USA
c
C                            REFERENCES:
C
c   Tsyganenko, N. A., A model of the near magnetosphere with a dawn-dusk asymmetry,
c     1, Mathematical structure, J. Geophys. Res., 107(A8), 1179, doi:10.1029/2001JA000219,
C     2002.
c
c   Tsyganenko, N. A., A model of the near magnetosphere with a dawn-dusk asymmetry
C      2. Parameterization and fitting to observations, J. Geophys. Res., 107(A8), 1176,
C      doi:10.1029/2001JA000220, 2002.
c
C   Tsyganenko, N. A., H. J. Singer, and J. C. Kasper, Storm-time distortion of the
c      inner magnetosphere: How severe can it get ? J. Geophys. Res., 108(A5), 1209,
C      doi:10.1029/2002JA009808, 2003.
C
c----------------------------------------------------------------------
c
      REAL*8 PARMOD(10),PS,X,Y,Z,BX,BY,BZ,tilt
      REAL*8 A(51),PDYN,DST_AST,BYIMF,BZIMF,G1,G2,G3,PSS,XX,YY,ZZ,    !    added G3
     *  BXCF,BYCF,BZCF,BXT1,BYT1,BZT1,BXT2,BYT2,BZT2,
     *  BXSRC,BYSRC,BZSRC,BXPRC,BYPRC,BZPRC, BXR11,BYR11,BZR11,
     *  BXR12,BYR12,BZR12,BXR21,BYR21,BZR21,BXR22,BYR22,BZR22,HXIMF,
     *  HYIMF,HZIMF,BBX,BBY,BBZ
C
      COMMON /dip_ang/tilt
      DATA A/1.00000D0,-1.19284D0,1.32478D0,0.41388D0,-0.07590D0,
     *-1.97502D0,5.68628D0,0.00000D0,0.00000D0,0.79889D0,-0.02588D0,
     *-0.43873D0,0.85784D0,0.06948D0,0.00000D0,0.45972D0,0.17565D0,
     *0.07657D0,0.01401D0,-0.13690D0,-0.11077D0,.10648D0,-0.02855D0,
     *0.42485D0,0.08011D0,0.92924D0,0.04264D0,1.56467D0,3.00000D0,
     *1.27061D0,0.11224D0,0.93388D0,-0.00612D0,1.22288D0,0.95616D0,
     *0.31496D0,1.37517D0,0.12376D0,0.15954D0,7.70000D0,40.00000D0,
     *0.70733D0,0.30588D0,12.18290D0,40.00D0,82.76604D0,27.22990D0,
     *98.37391D0,14.39243D0,4.80011D0,7.99216D0/

       ps=tilt*4.D0*ATAN(1.D0)/180.d0
c       
      PDYN=PARMOD(1)
      DST_AST=PARMOD(2)*0.8D0-13.D0*SQRT(PDYN)
      BYIMF=PARMOD(3)
      BZIMF=PARMOD(4)
      G1=0.D0         !  HERE G1 IS JUST A DUMMY PARAMETER
      G2=PARMOD(5)
      G3=PARMOD(6)
      PSS=PS
      XX=X
      YY=Y
      ZZ=Z
C
      CALL EXTALL_S (0,0,0,0,A,51,PDYN,DST_AST,BYIMF,BZIMF,G1,G2,G3,
     *  PSS,XX,YY,ZZ,BXCF,BYCF,BZCF,BXT1,BYT1,BZT1,BXT2,BYT2,BZT2,
     *  BXSRC,BYSRC,BZSRC,BXPRC,BYPRC,BZPRC, BXR11,BYR11,BZR11,
     *  BXR12,BYR12,BZR12,BXR21,BYR21,BZR21,BXR22,BYR22,BZR22,HXIMF,
     *  HYIMF,HZIMF,BBX,BBY,BBZ)
C
      BX=BBX
      BY=BBY
      BZ=BBZ
C
      RETURN
      END
C
C================================================================
      SUBROUTINE EXTALL_S (IOPGEN,IOPT,IOPB,IOPR,A,NTOT,
     *  PDYN,DST,BYIMF,BZIMF,G1,G2,G3,PS,X,Y,Z,
     *  BXCF,BYCF,BZCF,BXT1,BYT1,BZT1,BXT2,BYT2,BZT2,
     *  BXSRC,BYSRC,BZSRC,BXPRC,BYPRC,BZPRC, BXR11,BYR11,BZR11,
     *  BXR12,BYR12,BZR12,BXR21,BYR21,BZR21,BXR22,BYR22,BZR22,HXIMF,
     *  HYIMF,HZIMF,BX,BY,BZ)
C
C   IOPGEN - GENERAL OPTION FLAG:  IOPGEN=0 - CALCULATE TOTAL FIELD
C                                  IOPGEN=1 - DIPOLE SHIELDING ONLY
C                                  IOPGEN=2 - TAIL FIELD ONLY
C                                  IOPGEN=3 - BIRKELAND FIELD ONLY
C                                  IOPGEN=4 - RING CURRENT FIELD ONLY
C                                  IOPGEN=5 - INTERCONNECTION FIELD ONLY
C
C   IOPT -  TAIL FIELD FLAG:       IOPT=0  -  BOTH MODES
C                                  IOPT=1  -  MODE 1 ONLY
C                                  IOPT=2  -  MODE 2 ONLY
C
C   IOPB -  BIRKELAND FIELD FLAG:  IOPB=0  -  ALL 4 TERMS
C                                  IOPB=1  -  REGION 1, MODES 1 AND 2
C                                  IOPB=2  -  REGION 2, MODES 1 AND 2
C
C   IOPR -  RING CURRENT FLAG:     IOPR=0  -  BOTH SRC AND PRC
C                                  IOPR=1  -  SRC ONLY
C                                  IOPR=2  -  PRC ONLY
C
      IMPLICIT  REAL * 8  (A - H, O - Z)
C
      DIMENSION A(NTOT)
C
      COMMON /TAIL/ DXSHIFT1,DXSHIFT2,D,DELTADY  ! THE COMMON BLOCKS FORWARD NONLINEAR PARAMETERS
      COMMON /BIRKPAR/ XKAPPA1,XKAPPA2
      COMMON /RCPAR/ SC_SY,SC_AS,PHI
      COMMON /G/ G
      COMMON /TSY_RH0/ RH0
C
      DATA A0_A,A0_S0,A0_X0 /34.586D0,1.1960D0,3.4397D0/   !   SHUE ET AL. PARAMETERS
      DATA DSIG /0.005D0/, RH2 /-5.2D0/
C
C   TERMS THAT DEPEND ON THE INPUT PARAMETERS ONLY: KEPT FROM THE LAST CALL
C   WITH THE SAME PDYN, DST, BYIMF, BZIMF, G2 AND G3 (G1 IS NOT USED, A IS
C   ALWAYS THAT OF T01_S)
      DIMENSION PRMC(6)
      SAVE PRMC,KPRMC,XAPPAC,XAPPA3C,X0C,AMC,STHETAHC,OIMFYC,OIMFZC,
     *  DXS1C,XK1C,XK2C,SCSYC,SCASC,TAMP1C,TAMP2C,ASRCC,APRCC,
     *  AR11C,AR12C,AR21C,AR22C
      DATA KPRMC /0/
c
      IF (KPRMC.EQ.0 .OR. .NOT.(PDYN.EQ.PRMC(1) .AND. DST.EQ.PRMC(2)
     *    .AND. BYIMF.EQ.PRMC(3) .AND. BZIMF.EQ.PRMC(4)
     *    .AND. G2.EQ.PRMC(5) .AND. G3.EQ.PRMC(6))) THEN
        KPRMC=1
        PRMC(1)=PDYN
        PRMC(2)=DST
        PRMC(3)=BYIMF
        PRMC(4)=BZIMF
        PRMC(5)=G2
        PRMC(6)=G3
        XAPPAC=(PDYN/2.)**A(39)   !  NOW IT IS A VARIABLE PARAMETER
        XAPPA3C=XAPPAC**3
        X0C=A0_X0/XAPPAC
        AMC=A0_A/XAPPAC
C
C   CALCULATE THE IMF CLOCK ANGLE:
C
        IF (BYIMF.EQ.0.D0.AND.BZIMF.EQ.0.D0) THEN
            THETA=0.D0
         ELSE
            THETA=DATAN2(BYIMF,BZIMF)
            IF (THETA.LE.0.D0) THETA=THETA+6.283185307D0
        ENDIF
        STHETAHC=SIN(THETA/2.)**2
C
C  CALCULATE "IMF" COMPONENTS OUTSIDE THE MAGNETOPAUSE LAYER (HENCE BEGIN WITH "O")
C  THEY ARE NEEDED ONLY IF THE POINT (X,Y,Z) IS WITHIN THE TRANSITION MAGNETOPAUSE LAYER
C  OR OUTSIDE THE MAGNETOSPHERE:
C
        FACTIMF=A(24)+A(25)*STHETAHC
        OIMFYC=BYIMF*FACTIMF
        OIMFZC=BZIMF*FACTIMF
C
C  NONLINEAR PARAMETERS OF THE TAIL, BIRKELAND AND RING CURRENTS:
C
        DXS1C=A(26)+A(27)*G2*40.D0/SQRT(1600.D0+G2**2)
        ZNAM=DABS(DST)
        IF (ZNAM.LT.20.D0) ZNAM=20.D0
        XK1C=A(35)*(ZNAM/20.D0)**A(36)
        XK2C=A(37)*(ZNAM/20.D0)**A(38)
        SCSYC=A(30)*(20.D0/ZNAM)**A(31) *XAPPAC
        SCASC=A(32)*(20.D0/ZNAM)**A(33) *XAPPAC
C
C  AMPLITUDES OF THE FIELD SOURCES:
C
        DLP1=(PDYN/2.D0)**A(42)
        DLP2=(PDYN/2.D0)**A(43)
        G2T1=A(44)
        G2T2=A(45)
        G3PRC=A(46)
        G2R11=A(47)
        G2R12=A(48)
        G2R21=A(49)
        G2R22=A(50)
        TAMP1C=A(2)+A(3)*DLP1+A(4)*G2*G2T1/SQRT(G2T1**2+G2**2)+A(5)*DST            !   modified in this "j"-version
        TAMP2C=A(6)+A(7)*DLP2+A(8)*G2*G2T2/SQRT(G2T2**2+G2**2)+A(9)*DST
        ASRCC=A(10)+A(11)*DST+A(12)*DSQRT(PDYN)
        APRCC=A(13)+A(14)*G3*G3PRC/SQRT(G3PRC**2+G3**2)+A(15)*DSQRT(PDYN)
        AR11C=A(16)+A(17)*G2*G2R11/SQRT(G2R11**2+G2**2)
        AR12C=A(18)+A(19)*G2*G2R12/SQRT(G2R12**2+G2**2)
        AR21C=A(20)+A(21)*G2*G2R21/SQRT(G2R21**2+G2**2)
        AR22C=A(22)+A(23)*G2*G2R22/SQRT(G2R22**2+G2**2)
      ENDIF
c
      XAPPA=XAPPAC
      RH0=A(40)
      G=A(41)

      XAPPA3=XAPPA3C

      XX=X*XAPPA
      YY=Y*XAPPA
      ZZ=Z*XAPPA
C
      CALL TILT_SINCOS(PS,SPS,CPS)
c
      X0=X0C
      AM=AMC
      S0=A0_S0
      STHETAH=STHETAHC
c
      OIMFX=0.D0
      OIMFY=OIMFYC
      OIMFZ=OIMFZC
c
      R=SQRT(X**2+Y**2+Z**2)
      XSS=X
      ZSS=Z

  1   XSOLD=XSS      !   BEGIN ITERATIVE SEARCH OF UNWARPED COORDS (TO FIND SIGMA)
      ZSOLD=ZSS

      RH=RH0+RH2*(ZSS/R)**2
      SINPSAS=SPS/(1.D0+(R/RH)**3)**0.33333333D0
      COSPSAS=DSQRT(1.D0-SINPSAS**2)
      ZSS=X*SINPSAS+Z*COSPSAS
      XSS=X*COSPSAS-Z*SINPSAS
      DD=DABS(XSS-XSOLD)+DABS(ZSS-ZSOLD)
      IF (DD.GT.1.D-6) GOTO 1
C                                END OF ITERATIVE SEARCH
      RHO2=Y**2+ZSS**2
      ASQ=AM**2
      XMXM=AM+XSS-X0
      IF (XMXM.LT.0.D0) XMXM=0.D0 ! THE BOUNDARY IS A CYLINDER TAILWARD OF X=X0-AM
      AXX0=XMXM**2
      ARO=ASQ+RHO2
      SIGMA=DSQRT((ARO+AXX0+SQRT((ARO+AXX0)**2-4.D0*ASQ*AXX0))/
     *(2.D0*ASQ))

C
C   NOW, THERE ARE THREE POSSIBLE CASES:
C    (1) INSIDE THE MAGNETOSPHERE   (SIGMA
C    (2) IN THE BOUNDARY LAYER
C    (3) OUTSIDE THE MAGNETOSPHERE AND B.LAYER
C       FIRST OF ALL, CONSIDER THE CASES (1) AND (2):
C
C+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
      IF (SIGMA.LT.S0+DSIG) THEN  !  CASES (1) OR (2); CALCULATE THE MODEL FIELD
C                                   (WITH THE POTENTIAL "PENETRATED" INTERCONNECTION FIELD):
C+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
C
      IF (IOPGEN.LE.1) THEN
         CALL SHLCAR3X3_TSY(XX,YY,ZZ,PS,CFX,CFY,CFZ)         !  DIPOLE SHIELDING FIELD
         BXCF=CFX*XAPPA3
         BYCF=CFY*XAPPA3
         BZCF=CFZ*XAPPA3
      ELSE
         BXCF=0.D0
         BYCF=0.D0
         BZCF=0.D0
      ENDIF                                              !  DONE

      IF (IOPGEN.EQ.0.OR.IOPGEN.EQ.2) THEN
         DXSHIFT1=DXS1C
         DXSHIFT2=0.D0
         D=A(28)
         DELTADY=A(29)
         CALL DEFORMED_TSY (IOPT,PS,XX,YY,ZZ,                !  TAIL FIELD (THREE MODES)
     *    BXT1,BYT1,BZT1,BXT2,BYT2,BZT2)
      ELSE
         BXT1=0.D0
         BYT1=0.D0
         BZT1=0.D0
         BXT2=0.D0
         BYT2=0.D0
         BZT2=0.D0
      ENDIF

      IF (IOPGEN.EQ.0.OR.IOPGEN.EQ.3) THEN
         XKAPPA1=XK1C
         XKAPPA2=XK2C
         CALL BIRK_TOT_TSY (3,IOPB,PS,XX,YY,ZZ,BXR11,BYR11,BZR11,BXR12,
     *   BYR12,BZR12,BXR21,BYR21,BZR21,BXR22,BYR22,BZR22)    !   BIRKELAND FIELD (TWO MODES FOR R1 AND TWO MODES FOR R2)
      ELSE
         BXR11=0.D0
         BYR11=0.D0
         BZR11=0.D0
         BXR12=0.D0
         BYR12=0.D0
         BZR12=0.D0
         BXR21=0.D0
         BYR21=0.D0
         BZR21=0.D0
         BXR22=0.D0
         BYR22=0.D0
         BZR22=0.D0
      ENDIF

      IF (IOPGEN.EQ.0.OR.IOPGEN.EQ.4) THEN
         PHI=A(34)
         SC_SY=SCSYC
         SC_AS=SCASC
         CALL FULL_RC_TSY(3,IOPR,PS,XX,YY,ZZ,BXSRC,BYSRC,BZSRC,BXPRC,
     *                    BYPRC,BZPRC)  !  SHIELDED RING CURRENT (SRC AND PRC)
      ELSE
         BXSRC=0.D0
         BYSRC=0.D0
         BZSRC=0.D0
         BXPRC=0.D0
         BYPRC=0.D0
         BZPRC=0.D0
      ENDIF
C
      IF (IOPGEN.EQ.0.OR.IOPGEN.EQ.5) THEN
         HXIMF=0.D0
         HYIMF=BYIMF
         HZIMF=BZIMF   ! THESE ARE COMPONENTS OF THE PENETRATED FIELD PER UNIT OF THE PENETRATION COEFFICIENT.
C                             IN OTHER WORDS, THESE ARE DERIVATIVES OF THE PENETRATION FIELD COMPONENTS WITH RESPECT
C                             TO THE PENETRATION COEFFICIENT.   WE ASSUME THAT ONLY THE TRANSVERSE COMPONENT OF THE
C                             FIELD PENETRATES INSIDE.
       ELSE
         HXIMF=0.D0
         HYIMF=0.D0
         HZIMF=0.D0
       ENDIF
C
C-----------------------------------------------------------
C
C    NOW, ADD UP ALL THE COMPONENTS:

      TAMP1=TAMP1C
      TAMP2=TAMP2C
      A_SRC=ASRCC
      A_PRC=APRCC
      A_R11=AR11C
      A_R12=AR12C
      A_R21=AR21C
      A_R22=AR22C

      BBX=A(1)*BXCF+TAMP1*BXT1+TAMP2*BXT2+A_SRC*BXSRC+A_PRC*BXPRC
     * +A_R11*BXR11+A_R12*BXR12+A_R21*BXR21+A_R22*BXR22
     *   +A(24)*HXIMF+A(25)*HXIMF*STHETAH

      BBY=A(1)*BYCF+TAMP1*BYT1+TAMP2*BYT2+A_SRC*BYSRC+A_PRC*BYPRC
     * +A_R11*BYR11+A_R12*BYR12+A_R21*BYR21+A_R22*BYR22
     *   +A(24)*HYIMF+A(25)*HYIMF*STHETAH

      BBZ=A(1)*BZCF+TAMP1*BZT1+TAMP2*BZT2+A_SRC*BZSRC+A_PRC*BZPRC
     * +A_R11*BZR11+A_R12*BZR12+A_R21*BZR21+A_R22*BZR22
     *   +A(24)*HZIMF+A(25)*HZIMF*STHETAH

C
C   AND WE HAVE THE TOTAL EXTERNAL FIELD.
C
C  NOW, LET US CHECK WHETHER WE HAVE THE CASE (1). IF YES - WE ARE DONE:
C
      IF (SIGMA.LT.S0-DSIG) THEN    !  (X,Y,Z) IS INSIDE THE MAGNETOSPHERE

       BX=BBX
       BY=BBY
       BZ=BBZ
                     ELSE           !  THIS IS THE MOST COMPLEX CASE: WE ARE INSIDE
C                                             THE INTERPOLATION REGION
       FINT=0.5D0*(1.-(SIGMA-S0)/DSIG)
       FEXT=0.5D0*(1.+(SIGMA-S0)/DSIG)
C
       CALL DIPOLE_TSY (PS,X,Y,Z,QX,QY,QZ)
       BX=(BBX+QX)*FINT+OIMFX*FEXT -QX
       BY=(BBY+QY)*FINT+OIMFY*FEXT -QY
       BZ=(BBZ+QZ)*FINT+OIMFZ*FEXT -QZ
c
        ENDIF  !   THE CASES (1) AND (2) ARE EXHAUSTED; THE ONLY REMAINING
C                      POSSIBILITY IS NOW THE CASE (3):
C++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
        ELSE
                CALL DIPOLE_TSY (PS,X,Y,Z,QX,QY,QZ)
                BX=OIMFX-QX
                BY=OIMFY-QY
                BZ=OIMFZ-QZ
        ENDIF
C
      END
C
C   The field modules called by EXTALL_S are in tsy_shared.f.
