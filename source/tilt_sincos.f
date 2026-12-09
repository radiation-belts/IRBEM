! SPDX-FileCopyrightText: 2026 GFZ Helmholtz Centre for Geosciences
!
! SPDX-License-Identifier: LGPL-3.0-only
!
C-----------------------------------------------------------------------
C Sine and cosine of the dipole tilt angle PS (radians) for the external
C field models. Every routine of a model takes them for the same PS, and
C PS only changes with the time, so the values of the last PS are kept.
C-----------------------------------------------------------------------
      SUBROUTINE TILT_SINCOS(PS,SPS,CPS)
      IMPLICIT NONE
      REAL*8 PS,SPS,CPS,PSO,SPSO,CPSO
      SAVE PSO,SPSO,CPSO
      DATA PSO /1.D30/
      IF (PS.NE.PSO) THEN
        PSO = PS
        SPSO = DSIN(PS)
        CPSO = DCOS(PS)
      ENDIF
      SPS = SPSO
      CPS = CPSO
      END
C
C-----------------------------------------------------------------------
C GSM components BX,BY,BZ (nT) at X,Y,Z (GSM, RE) of a dipole of moment
C B0 (nT RE**3) with tilt angle PS (radians). The external field models
C use it to subtract the dipole outside the magnetopause: T96 with the
C moment of 1980 (30574 nT), T01, T01S and TS04 with that of 2000
C (30115 nT).
C-----------------------------------------------------------------------
      SUBROUTINE DIPOLE_TILT(PS,X,Y,Z,B0,BX,BY,BZ)
      IMPLICIT NONE
      REAL*8 PS,X,Y,Z,B0,BX,BY,BZ,SPS,CPS,P,U,V,T,Q
      CALL TILT_SINCOS(PS,SPS,CPS)
      P=X**2
      U=Z**2
      V=3.D0*Z*X
      T=Y**2
      Q=B0/DSQRT(P+T+U)**5
      BX=Q*((T+U-2.D0*P)*SPS-V*CPS)
      BY=-3.D0*Y*Q*(X*SPS+Z*CPS)
      BZ=Q*((P+T-2.D0*U)*CPS-V*SPS)
      END
