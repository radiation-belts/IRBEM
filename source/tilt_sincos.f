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
