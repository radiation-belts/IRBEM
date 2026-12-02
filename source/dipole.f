!***************************************************************************************************
! Copyright , 2004 D. Boscher, S. Bourdarie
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
C+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
C Eccentric Tilted Dipole
C+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
C
       SUBROUTINE DTD(xGEO,yGEO,zGEO,BxGEO,ByGEO,BzGEO)
C
       IMPLICIT NONE
C
       REAL*8 xGEO,yGEO,zGEO
       REAL*8 xMAG,yMAG,zMAG
       REAL*8 rr,tt,pp
       REAL*8 Bo
       REAL*8 BxGEO,ByGEO,BzGEO
       REAL*8 BxMAG,ByMAG,BzMAG
       REAL*8 Br,Bt,Bp
       REAL*8 xc,yc,zc
       REAL*8 ct,st,cp,sp
        REAL*8     pi,rad
        common /rconst/rad,pi
C
       COMMON /dipigrf/Bo,xc,yc,zc,ct,st,cp,sp
C
       xMAG = ct*cp*(xGEO-xc) + ct*sp*(yGEO-yc) - st*(zGEO-zc)
       yMAG = -  sp*(xGEO-xc) +    cp*(yGEO-yc)
       zMAG = st*cp*(xGEO-xc) + st*sp*(yGEO-yc) + ct*(zGEO-zc)
C
       rr = SQRT(xMAG*xMAG + yMAG*yMAG + zMAG*zMAG)
       tt = ACOS(zMAG/rr)
       pp = ATAN2(yMAG,xMAG)
C
       Br = -2.D0*Bo*COS(tt)/(rr*rr*rr)
       Bt = -   Bo*SIN(tt)/(rr*rr*rr)
       Bp = 0.D0
C
       BxMAG = Br*SIN(tt)*COS(pp)
     &       + Bt*COS(tt)*COS(pp)
     &       - Bp*SIN(pp)
       ByMAG = Br*SIN(tt)*SIN(pp)
     &       + Bt*COS(tt)*SIN(pp)
     &       + Bp*COS(pp)
       BzMAG = Br*COS(tt) - Bt*SIN(tt)
C
       BxGEO = ct*cp*BxMAG - sp*ByMAG + st*cp*BzMAG
       ByGEO = ct*sp*BxMAG + cp*ByMAG + st*sp*BzMAG
       BzGEO = -st  *BxMAG            + ct   *BzMAG
C
       RETURN
       END
C
C+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
C Centered dipole
C+++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
C
       SUBROUTINE centered_dipole(xGEO,yGEO,zGEO,BxGEO,ByGEO,BzGEO)
C
       IMPLICIT NONE
C
       REAL*8 xGEO,yGEO,zGEO
       REAL*8 Bo
       REAL*8 BxGEO,ByGEO,BzGEO
       REAL*8 rr,tt,pp
       REAL*8 Br,Bt,Bp
       REAL*8 xc,yc,zc
       REAL*8 ct,st,cp,sp
       REAL*8     pi,rad
       common /rconst/rad,pi
C
       COMMON /dipigrf/Bo,xc,yc,zc,ct,st,cp,sp
C
       rr = SQRT(xGEO*xGEO+yGEO*yGEO+zGEO*zGEO)
       tt = ACOS(zGEO/rr)
       pp = ATAN2(yGEO,xGEO)
C
       Br = -2.D0*Bo*COS(tt)/(rr*rr*rr)
       Bt = -   Bo*SIN(tt)/(rr*rr*rr)
       Bp = 0.D0
C
       BxGEO = Br*SIN(tt)*COS(pp)
     &          + Bt*COS(tt)*COS(pp)
     &          - Bp*SIN(pp)
       ByGEO = Br*SIN(tt)*SIN(pp)
     &          + Bt*COS(tt)*SIN(pp)
     &          + Bp*COS(pp)
       BzGEO = Br*COS(tt) - Bt*SIN(tt)
C
       RETURN
       END
C
C++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
C GSM/SM frames and tilt angle psi of the centered dipole, which is along
C the GEO z axis. Stored in /sundip_cd/ for CHAMP. /dipigrf/ and /sundip/
C keep the IGRF dipole, which defines the coordinate systems.
C++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++++
C
       SUBROUTINE INIT_GSM_CD(iyr,iday,secs,psi)
C
       IMPLICIT NONE
C
       INTEGER*4 iyr,iday,I
       REAL*8    secs,psi
       REAL*8    Bo,xc,yc,zc,ct,st,cp,sp
       REAL*8    ct0,st0,cp0,sp0
       REAL*8    frame(12),frame_cd(12),frame_igrf(12)
C
       COMMON /dipigrf/Bo,xc,yc,zc,ct,st,cp,sp
       COMMON /sundip/frame
       COMMON /sundip_cd/frame_cd
C
       ct0 = ct
       st0 = st
       cp0 = cp
       sp0 = sp
       DO I = 1,12
         frame_igrf(I) = frame(I)
       ENDDO
C
       ct = 1.D0
       st = 0.D0
       cp = 1.D0
       sp = 0.D0
       CALL INIT_GSM(iyr,iday,secs,psi)
C
       ct = ct0
       st = st0
       cp = cp0
       sp = sp0
       DO I = 1,12
         frame_cd(I) = frame(I)
         frame(I) = frame_igrf(I)
       ENDDO
C
       RETURN
       END
C
