!***************************************************************************************************
! Copyright 1987, D. Bilitza, 2007 S. Bourdarie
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
C
C+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
C
      SUBROUTINE IGRF(XXX,YYY,ZZZ,BXXX,BYYY,BZZZ)           
C-------------------------------------------------------------------
C CALCULATES EARTH MAGNETIC FIELD FROM SPHERICAL HARMONICS MODEL
C REF: G. KLUGE, EUROPEAN SPACE OPERATIONS CENTRE, INTERNAL NOTE 61, 
C      1970.
C--------------------------------------------------------------------
C CHANGES (D. BILITZA, NOV 87):
C   - FIELD COEFFICIENTS IN BINARY DATA FILES INSTEAD OF BLOCK DATA
C   - CALCULATES DIPOL MOMENT
C--------------------------------------------------------------------
C  INPUT:  ENTRY POINT FELDG
C	 	GLAT  GEODETIC LATITUDE IN DEGREES (NORTH)
C         	GLON  GEODETIC LONGITUDE IN DEGREES (EAST)
C         	ALT   ALTITUDE IN KM ABOVE SEA LEVEL
C
C	   ENTRY POINT FELDC
C		V(3)  CARTESIAN COORDINATES IN EARTH RADII (6371.2 KM)
C			X-AXIS POINTING TO EQUATOR AT 0 LONGITUDE
C			Y-AXIS POINTING TO EQUATOR AT 90 LONG.
C			Z-AXIS POINTING TO NORTH POLE
C
C	   COMMON BLANK AND ENTRY POINT FELDI ARE NEEDED WHEN USED
C	     IN CONNECTION WITH L-CALCULATION PROGRAM SHELLG.
C	
C	   COMMON /MODEL/ AND /GENER/
C		UMR     = ATAN(1.0)*4./180.   <DEGREE>*UMR=<RADIANT>
C		ERA	EARTH RADIUS FOR NORMALIZATION OF CARTESIAN 
C			COORDINATES (6371.2 KM)
C		AQUAD, BQUAD   SQUARE OF MAJOR AND MINOR HALF AXIS FOR 
C			EARTH ELLIPSOID AS RECOMMENDED BY INTERNATIONAL 
C			ASTRONOMICAL UNION (6378.160, 6356.775 KM).
C		NMAX    MAXIMUM ORDER OF SPHERICAL HARMONICS
C		TIME	YEAR (DECIMAL: 1973.5) FOR WHICH MAGNETIC 
C			FIELD IS TO BE CALCULATED
C		G(M)	NORMALIZED FIELD COEFFICIENTS (SEE FELDCOF)
C			M=NMAX*(NMAX+2)
C------------------------------------------------------------------------
C  OUTPUT: BABS   MAGNETIC FIELD STRENGTH IN GAUSS
C	   BNORTH, BEAST, BDOWN   COMPONENTS OF THE FIELD WITH RESPECT
C		  TO THE LOCAL GEODETIC COORDINATE SYSTEM, WITH AXIS
C		  POINTING IN THE TANGENTIAL PLANE TO THE NORTH, EAST
C		  AND DOWNWARD.   
C-----------------------------------------------------------------------
      IMPLICIT NONE
      INTEGER*4         NMAX,IHMAX,LAST,I,N,IH,IL,M
      REAL*8            XXX,YYY,ZZZ
      REAL*8            BXXX,BYYY,BZZZ
      REAL*8            F,RQ,X1,Y1,Z1,X3,Y3,Z3,S,T
      REAL*8            XI(3),H1(144),H3(144),FT(20)
      REAL*8            G(144)
      LOGICAL           FIRST
      COMMON/MODEL/     G
      SAVE FT,FIRST
      DATA FIRST /.TRUE./
C
C  CHANGES (GFZ, 2026), SAME TERMS AND RESULTS:
C   - THE FACTORS 2/N ARE TAKEN FROM A TABLE (FT) INSTEAD OF DIVIDING
C     ONCE PER DEGREE
C   - THE TWO PASSES OF THE RECURSION (H1 FOR K=1, WHICH GIVES H(1), AND
C     H3 FOR K=3, WHICH GIVES H(2) TO H(4)) DO NOT DEPEND ON EACH OTHER
C     AND RUN TOGETHER, DEGREE BY DEGREE
C
      IF (FIRST) THEN
        DO I=1,20
          FT(I)=2.D0/(I*1.D0)
        ENDDO
        FIRST=.FALSE.
      ENDIF
      RQ=1.D0/(XXX*XXX+YYY*YYY+ZZZ*ZZZ)
      XI(1)=XXX*RQ
      XI(2)=YYY*RQ
      XI(3)=ZZZ*RQ
C
      NMAX = 10
      IHMAX=NMAX*NMAX+1
      LAST=IHMAX+NMAX+NMAX
      DO 8 I=IHMAX,LAST
        H1(I)=G(I)
8     H3(I)=G(I)
      IH=IHMAX
      DO 6 I=NMAX+NMAX-1,1,-2
        IL=IH-I
        N=I-2
        F=FT(I+1)
        X1=XI(1)*F
        Y1=XI(2)*F
        Z1=XI(3)*(F+F)
        IF (I.EQ.1) THEN
          H1(IL)=G(IL)+Z1*H1(IH)+2.D0*(X1*H1(IH+1)+Y1*H1(IH+2))
          GOTO 6
        ENDIF
        F=FT(I-1)
        X3=XI(1)*F
        Y3=XI(2)*F
        Z3=XI(3)*(F+F)
        DO 3 M=3,N,2
          H1(IL+M+1)=G(IL+M+1)+Z1*H1(IH+M+1)+X1*(H1(IH+M+3)-H1(IH+M-1))
     A                               -Y1*(H1(IH+M+2)+H1(IH+M-2))
          H1(IL+M)=G(IL+M)+Z1*H1(IH+M)+X1*(H1(IH+M+2)-H1(IH+M-2))
     A                         +Y1*(H1(IH+M+3)+H1(IH+M-1))
          H3(IL+M+1)=G(IL+M+1)+Z3*H3(IH+M+1)+X3*(H3(IH+M+3)-H3(IH+M-1))
     A                               -Y3*(H3(IH+M+2)+H3(IH+M-2))
          H3(IL+M)=G(IL+M)+Z3*H3(IH+M)+X3*(H3(IH+M+2)-H3(IH+M-2))
     A                         +Y3*(H3(IH+M+3)+H3(IH+M-1))
3       CONTINUE
        H1(IL+2)=G(IL+2)+Z1*H1(IH+2)+X1*H1(IH+4)-Y1*(H1(IH+3)+H1(IH))
        H1(IL+1)=G(IL+1)+Z1*H1(IH+1)+Y1*H1(IH+4)+X1*(H1(IH+3)-H1(IH))
        H1(IL)=G(IL)+Z1*H1(IH)+2.D0*(X1*H1(IH+1)+Y1*H1(IH+2))
        H3(IL+2)=G(IL+2)+Z3*H3(IH+2)+X3*H3(IH+4)-Y3*(H3(IH+3)+H3(IH))
        H3(IL+1)=G(IL+1)+Z3*H3(IH+1)+Y3*H3(IH+4)+X3*(H3(IH+3)-H3(IH))
        H3(IL)=G(IL)+Z3*H3(IH)+2.D0*(X3*H3(IH+1)+Y3*H3(IH+2))
        IH=IL
6     CONTINUE
      S=.5D0*H1(1)+2.D0*(H3(2)*XI(3)+H3(3)*XI(1)+H3(4)*XI(2))
      T=(RQ+RQ)*SQRT(RQ)
      BXXX=T*(H3(3)-S*XXX)
      BYYY=T*(H3(4)-S*YYY)
      BZZZ=T*(H3(2)-S*ZZZ)
      RETURN
      END                                                               
C
