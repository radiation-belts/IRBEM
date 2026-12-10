! SPDX-FileCopyrightText: 2026 GFZ Helmholtz Centre for Geosciences
!
! SPDX-License-Identifier: LGPL-3.0-only
!
! L* with cached field lines.
!
! Same physics as calcul_Lstar_opt (Roederer): at every longitude, find
! the field line on which a particle with the mirror field Bm0 has the
! second invariant K0, then integrate the magnetic flux through the
! polar cap. Here the lines start on a fixed footpoint grid and B(s) is
! kept, so all pitch angles and positions in one magnetic field
! configuration share them.
!
! K = integral of sqrt(Bm-B) ds. Where B exceeds Bm between two minima,
! only the real part counts: K is the sum over the wells. Such shells
! are bifurcated and get no L*, unless kbif=1 keeps them (lc_position).
!
C-----------------------------------------------------------------------
C Arguments as make_lstar_shell_splitting1, but the outputs are
C dimensioned (ntime,Nipa) instead of (ntime_max,25) and Nipa is not
C limited, tol is the relative accuracy of L* and kbif=1 keeps
C bifurcated shells (see lc_position). Used by the Python wrapper.
C-----------------------------------------------------------------------
      SUBROUTINE make_lstar_shell_splitting_compact1(ntime,Nipa,kext,
     & options,sysaxes,iyearsat,idoy,UT,xIN1,xIN2,xIN3,
     & alpha,maginput,tol,kbif,Lm,Lstar,BLOCAL,BMIN,XJ,MLT)
C
      IMPLICIT NONE
      INTEGER*4 ntime,Nipa,kext,options(5),sysaxes,kbif
      INTEGER*4 iyearsat(ntime),idoy(ntime)
      REAL*8 UT(ntime),xIN1(ntime),xIN2(ntime),xIN3(ntime)
      REAL*8 alpha(Nipa),maginput(25,ntime)
      REAL*8 Lm(ntime,Nipa),Lstar(ntime,Nipa),BLOCAL(ntime,Nipa)
      REAL*8 BMIN(ntime),XJ(ntime,Nipa),MLT(ntime),tol
      CALL lc_make_lstar(ntime,ntime,Nipa,kext,options,sysaxes,
     & iyearsat,idoy,UT,xIN1,xIN2,xIN3,alpha,maginput,tol,kbif,
     & Lm,Lstar,BLOCAL,BMIN,XJ,MLT)
      END
C
C-----------------------------------------------------------------------
C Common part of the make_lstar routines. ndim is the first dimension of
C the two-dimensional outputs.
C tol is the relative accuracy of L*: the drift shell is refined until
C the estimated error is below it (see lc_shell). options(3) and
C options(4) are not used.
C alpha=90 gives the particle mirroring at the position (make_lstar).
C kbif: see lc_position
C-----------------------------------------------------------------------
      SUBROUTINE lc_make_lstar(ntime,ndim,Nipa,kext,options,sysaxes,
     & iyearsat,idoy,UT,xIN1,xIN2,xIN3,alpha,maginput,tol,kbif,
     & Lm,Lstar,BLOCAL,BMIN,XJ,MLT)
C
      IMPLICIT NONE
      INCLUDE 'variables.inc'
      INCLUDE 'lstar_cache.inc'
C
      INTEGER*4 ntime,ndim,Nipa,kext,options(5),sysaxes,kbif
      INTEGER*4 iyearsat(ntime),idoy(ntime)
      REAL*8 UT(ntime),xIN1(ntime),xIN2(ntime),xIN3(ntime)
      REAL*8 alpha(Nipa),maginput(25,ntime)
      REAL*8 Lm(ndim,Nipa),Lstar(ndim,Nipa),BLOCAL(ndim,Nipa)
      REAL*8 BMIN(ntime),XJ(ndim,Nipa),MLT(ntime),tol
C
      INTEGER*4 isat,ipa,ifail
      INTEGER*4 k_ext,k_l,kint
      REAL*8 alti,lati,longi,xGEO(3),xMAG(3),xSUN(3),xtmp(3)
      REAL*8 rM,MLAT,Mlon,Mlon1
      COMMON /magmod/k_ext,k_l,kint
      INTEGER*4 int_field_select,ext_field_select
      DATA xSUN /1.D0,0.D0,0.D0/
C
      k_l = options(1)
      kint = int_field_select(options(5))
      k_ext = ext_field_select(kext)
C
      CALL INITIZE
      IF (k_ext.EQ.13 .OR. k_ext.EQ.14) CALL INIT_TS07D_TLPR
C These fields depend on more than the key (coefficient files, user
C code), so never trust lines from an earlier call.
      IF (k_ext.EQ.13 .OR. k_ext.EQ.14 .OR. kint.EQ.4) CALL lc_reset
C
      DO isat = 1,ntime
        BMIN(isat) = baddata
        MLT(isat) = baddata
        DO ipa = 1,Nipa
          Lm(isat,ipa) = baddata
          Lstar(isat,ipa) = baddata
          BLOCAL(isat,ipa) = baddata
          XJ(isat,ipa) = baddata
        ENDDO
        IF (xIN1(isat).EQ.baddata .AND. xIN2(isat).EQ.baddata
     &      .AND. xIN3(isat).EQ.baddata) GOTO 99
C
        CALL init_fields(kint,iyearsat(isat),idoy(isat),UT(isat),
     &       options(2))
        CALL get_coordinates(sysaxes,xIN1(isat),xIN2(isat),xIN3(isat),
     &       alti,lati,longi,xGEO)
C
        CALL geo_mag(xGEO,xMAG)
        CALL car_sph(xMAG,rM,MLAT,Mlon1)
        CALL GSM_GEO(xSUN,xtmp)
        CALL geo_mag(xtmp,xMAG)
        CALL car_sph(xMAG,rM,MLAT,Mlon)
        MLT(isat) = (Mlon1-Mlon)/15.D0 + 12.D0
        IF (MLT(isat).GE.24.D0) MLT(isat) = MLT(isat)-24.D0
        IF (MLT(isat).LT.0.D0) MLT(isat) = MLT(isat)+24.D0
C
        CALL set_magfield_inputs(k_ext,maginput(1,isat),ifail)
        IF (k_ext.EQ.13 .OR. k_ext.EQ.14) THEN
          CALL INIT_TS07D_COEFFS(iyearsat(isat),idoy(isat),UT(isat),
     &         ifail)
        ENDIF
        IF (ifail.LT.0) GOTO 99
C
        CALL lc_select(iyearsat(isat),idoy(isat),UT(isat),options,
     &       maginput(1,isat),tol,0)
        CALL lc_position(xGEO,ndim,isat,Nipa,alpha,kbif,Lm,Lstar,
     &       BLOCAL,BMIN(isat),XJ)
99      CONTINUE
      ENDDO
      END
C
C-----------------------------------------------------------------------
C Drop all cached lines and fluxes
C-----------------------------------------------------------------------
      SUBROUTINE lc_reset
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 i
      CALL lc_drop_lines
      DO i = 1,LC_MAXPHI
        lc_nflx(i) = -1
      ENDDO
      lc_valid = 0
      END
C
      SUBROUTINE lc_drop_lines
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 l
      DO l = 1,lc_nline
        lc_idx(lc_lj(l),lc_li(l)) = 0
      ENDDO
      lc_nline = 0
      lc_npool = 0
      END
C
C-----------------------------------------------------------------------
C Accuracy of L* for the routines that only have options(3), 0 to 9
C-----------------------------------------------------------------------
      REAL*8 FUNCTION lc_opttol(options)
      IMPLICIT NONE
      INTEGER*4 options(5),i
      i = options(3)
      IF (i.LT.0 .OR. i.GT.9) i = 0
      lc_opttol = 10.D0**(-2.5D0-0.25D0*i)
      END
C
C-----------------------------------------------------------------------
C Set the accuracy. Keep the cache if the field and the step along the
C lines, which follows from the accuracy, are unchanged, else start anew.
C mode 0: L* only, on coarser grid lines (LC_GLSTAR). 1: drift loss cone
C-----------------------------------------------------------------------
      SUBROUTINE lc_select(iyear,idoy,UT,options,maginput,tol,mode)
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 iyear,idoy,options(5),mode
      REAL*8 UT,maginput(25),tol
      INTEGER*4 i,same
      INTEGER*4 k_ext,k_l,kint
      REAL*8 key(LC_NKEY)
      COMMON /magmod/k_ext,k_l,kint
      REAL*8 pi,rad
      COMMON /rconst/rad,pi
C
      lc_tol = 1.D-3
      IF (tol.GT.0.D0) lc_tol = MIN(MAX(tol,1.D-6),1.D-1)
      key(1) = k_ext
      key(2) = kint
      key(3) = iyear
      key(4) = idoy
      key(5) = UT
      key(6) = options(2)
C the error of the tracing goes with the 4th power of the step
      key(7) = MIN(1.5D0,(lc_tol/1.D-3)**0.25D0)
C (no field model reads more than maginput(1:18))
      DO i = 1,18
        key(7+i) = maginput(i)
      ENDDO
      key(26) = 1.D0
      IF (mode.EQ.0) key(26) = LC_GLSTAR
      same = lc_valid
C (a NaN input never compares equal and therefore resets the cache)
      DO i = 1,LC_NKEY
        IF (.NOT.(key(i).EQ.lc_key(i))) same = 0
      ENDDO
C UT<0 leaves the dipole tilt of the previous call in place
      IF (UT.LT.0.D0) same = 0
      IF (same.EQ.1) RETURN
C
      CALL lc_reset
      DO i = 1,LC_NKEY
        lc_key(i) = key(i)
      ENDDO
      lc_dsfac = key(7)
      lc_gfac = key(26)
      lc_nphi = LC_MAXPHI
      lc_dth = rad/LC_NSUB
      lc_jmax = 100*LC_NSUB
      lc_valid = 1
      END
C
C-----------------------------------------------------------------------
C Step along a line of dipole L value u
C-----------------------------------------------------------------------
      REAL*8 FUNCTION lc_step(u)
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      REAL*8 u
      lc_step = MIN(0.1D0,MAX(0.01D0,u/50.D0))*lc_dsfac
      END
C
C-----------------------------------------------------------------------
C Trace from x0 with signed step h until r<rlow. b(0:n), r(0:n),
C xp(3,0:n).
C ok=0 if the line leaves r<rmax, the model domain or the step limit;
C all are valid up to n in any case.
C-----------------------------------------------------------------------
      SUBROUTINE lc_trace(x0,h,rlow,rmax,n,b,r,xp,ok)
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 n,ok,Ifail,k
      REAL*8 x0(3),h,rlow,rmax,b(0:LC_NS),r(0:LC_NS)
      REAL*8 xp(3,0:LC_NS),x2(3),Bv(3),Bl
C
      ok = 0
      n = -1
      CALL CHAMP(x0,Bv,Bl,Ifail)
      IF (Ifail.LT.0) RETURN
      n = 0
      b(0) = Bl
      DO k = 1,3
        xp(k,0) = x0(k)
      ENDDO
      r(0) = SQRT(x0(1)**2+x0(2)**2+x0(3)**2)
10    CONTINUE
      IF (r(n).LT.rlow) THEN
        ok = 1
        RETURN
      ENDIF
      IF (n.GE.LC_NS .OR. r(n).GT.rmax) RETURN
      CALL sksyst(h,xp(1,n),x2,Bl,Ifail)
      IF (Ifail.LT.0) RETURN
C also catches a NaN field
      IF (.NOT.(Bl.GT.0.D0)) RETURN
      n = n+1
      b(n) = Bl
      DO k = 1,3
        xp(k,n) = x2(k)
      ENDDO
      r(n) = SQRT(x2(1)**2+x2(2)**2+x2(3)**2)
      GOTO 10
      END
C
C-----------------------------------------------------------------------
C As lc_trace, with one CHAMP call per step: Adams-Bashforth-Moulton of
C 4th order, started with RK4. The difference between the predicted and
C the corrected point (gap, relative to r) estimates the error. Steps
C with a gap above the accuracy of the lines are redone with RK4.
C B0, B0l: the field at x0. Computed here, and returned, if B0l is not
C positive on input.
C-----------------------------------------------------------------------
      SUBROUTINE lc_trace_abm(x0,h,rlow,rmax,B0,B0l,n,b,r,xp,ok)
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 n,ok,Ifail,k
      REAL*8 x0(3),h,rlow,rmax,b(0:LC_NS),r(0:LC_NS),xp(3,0:LC_NS)
      REAL*8 B0(3),B0l
C unit vectors along B: u at the last four points, un at the new point
      REAL*8 u(3,0:3),un(3),x1(3),x2(3),Bv(3),Bl,gap,g,tol
      REAL*8 lc_dist
C field at the end of the last sksyst step
      REAL*8 ckx(3),ckB(3),ckBl
      INTEGER*4 ckvalid
      COMMON /sksyst_fsal/ckx,ckB,ckBl,ckvalid
C
      ok = 0
      n = -1
      tol = 1.D-3*(lc_gfac*lc_dsfac)**4
      IF (.NOT.(B0l.GT.0.D0)) THEN
        CALL CHAMP(x0,B0,B0l,Ifail)
        IF (Ifail.LT.0) RETURN
      ENDIF
      Bl = B0l
      n = 0
      b(0) = Bl
C the first RK4 stage is at x0 as well
      DO k = 1,3
        xp(k,0) = x0(k)
        u(k,0) = B0(k)/Bl
        ckx(k) = x0(k)
        ckB(k) = B0(k)
      ENDDO
      ckBl = Bl
      ckvalid = 1
      r(0) = SQRT(x0(1)**2+x0(2)**2+x0(3)**2)
10    CONTINUE
      IF (r(n).LT.rlow) THEN
        ok = 1
        RETURN
      ENDIF
      IF (n.GE.LC_NS .OR. r(n).GT.rmax) RETURN
      IF (n.LT.3) THEN
        CALL sksyst(h,xp(1,n),x2,Bl,Ifail)
        IF (Ifail.LT.0) RETURN
C also catches a NaN field
        IF (.NOT.(Bl.GT.0.D0)) RETURN
        DO k = 1,3
          un(k) = ckB(k)/ckBl
        ENDDO
      ELSE
        DO k = 1,3
          x1(k) = xp(k,n)+h/24.D0*(55.D0*u(k,0)-59.D0*u(k,1)
     &           +37.D0*u(k,2)-9.D0*u(k,3))
        ENDDO
        CALL CHAMP(x1,Bv,Bl,Ifail)
        IF (Ifail.LT.0) RETURN
        IF (.NOT.(Bl.GT.0.D0)) RETURN
        DO k = 1,3
          un(k) = Bv(k)/Bl
          x2(k) = xp(k,n)+h/24.D0*(9.D0*un(k)+19.D0*u(k,0)
     &           -5.D0*u(k,1)+u(k,2))
        ENDDO
        gap = lc_dist(x1,x2)/r(n)
        IF (gap.GT.tol) THEN
          CALL lc_redo(xp(1,n),h,tol*r(n),x2,Bl,Ifail)
          IF (Ifail.LT.0) RETURN
          IF (.NOT.(Bl.GT.0.D0)) RETURN
          DO k = 1,3
            un(k) = ckB(k)/ckBl
          ENDDO
        ELSE
C B belongs to the predicted point. Take it at the corrected one if the
C gap times the gradient of ln B, from the last step, is not small
          g = (lc_dist(un,u(1,0))+ABS(LOG(Bl/b(n))))/ABS(h)
          IF (gap*MAX(3.D0,r(n)*g).GT.0.3D0*tol) THEN
            CALL CHAMP(x2,Bv,Bl,Ifail)
            IF (Ifail.LT.0) RETURN
            IF (.NOT.(Bl.GT.0.D0)) RETURN
            DO k = 1,3
              un(k) = Bv(k)/Bl
            ENDDO
          ENDIF
        ENDIF
      ENDIF
      n = n+1
      b(n) = Bl
      DO k = 1,3
        xp(k,n) = x2(k)
        u(k,3) = u(k,2)
        u(k,2) = u(k,1)
        u(k,1) = u(k,0)
        u(k,0) = un(k)
      ENDDO
      r(n) = SQRT(x2(1)**2+x2(2)**2+x2(3)**2)
      GOTO 10
      END
C
C-----------------------------------------------------------------------
C One step h from x1 to x2 with RK4 in 1, 2, 4, 8 substeps, until two
C results agree within eps. Bl is the field at x2.
C-----------------------------------------------------------------------
      SUBROUTINE lc_redo(x1,h,eps,x2,Bl,Ifail)
      IMPLICIT NONE
      INTEGER*4 Ifail,ns,is,k
      REAL*8 x1(3),h,eps,x2(3),Bl,xa(3),xb(3),d,lc_dist
      ns = 1
10    DO k = 1,3
        xa(k) = x1(k)
      ENDDO
      DO is = 1,ns
        CALL sksyst(h/ns,xa,xb,Bl,Ifail)
        IF (Ifail.LT.0) RETURN
        IF (.NOT.(Bl.GT.0.D0)) RETURN
        DO k = 1,3
          xa(k) = xb(k)
        ENDDO
      ENDDO
      d = lc_dist(xa,x2)
      DO k = 1,3
        x2(k) = xa(k)
      ENDDO
      IF (ns.EQ.1 .OR. (d.GT.eps .AND. ns.LT.8)) THEN
        ns = 2*ns
        GOTO 10
      ENDIF
      END
C
      REAL*8 FUNCTION lc_dist(a,b)
      IMPLICIT NONE
      REAL*8 a(3),b(3)
      lc_dist = SQRT((a(1)-b(1))**2+(a(2)-b(2))**2+(a(3)-b(3))**2)
      END
C
C-----------------------------------------------------------------------
C Refine B(s) LC_NREF times with 4-point Lagrange interpolation of ln B
C b(0:n) -> f(0:n*LC_NREF); n>=3. Coarse samples are kept exactly.
C-----------------------------------------------------------------------
      SUBROUTINE lc_refine(n,b,f)
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 n,i,k,m
      REAL*8 b(0:n),f(0:*),q(0:3),t
      DO i = 0,n-1
        m = MIN(MAX(i-1,0),n-3)
        DO k = 0,3
          q(k) = LOG(b(m+k))
        ENDDO
        f(i*LC_NREF) = b(i)
        DO k = 1,LC_NREF-1
          t = (i-m)+DBLE(k)/LC_NREF
          f(i*LC_NREF+k) = EXP(
     &      -q(0)*(t-1.D0)*(t-2.D0)*(t-3.D0)/6.D0
     &      +q(1)*t*(t-2.D0)*(t-3.D0)/2.D0
     &      -q(2)*t*(t-1.D0)*(t-3.D0)/2.D0
     &      +q(3)*t*(t-1.D0)*(t-2.D0)/6.D0)
        ENDDO
      ENDDO
      f(n*LC_NREF) = b(n)
      END
C
C-----------------------------------------------------------------------
C Correct f(0:n*LC_NREF) from lc_refine where the samples b(0:n) at
C positions x, spacing h, are too coarse. Such intervals get the true
C field at both ends, 1/2, 1/4 and 3/4, and if needed at the odd eighths,
C until it is predicted by the coarser level.
C-----------------------------------------------------------------------
      SUBROUTINE lc_fix(n,b,f,x,h)
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 n,i,j,k,st,kn,Ifail,bad(0:2*LC_NS)
      SAVE bad
      REAL*8 b(0:n),f(0:*),x(3,0:n),h
      REAL*8 u0(3),u1(3),b0,b1,xm(3),Bv(3),Bl,t,hs,d,tol
C e: ln of true over interpolated field
      REAL*8 e(0:8),lc_lagr
C
      tol = 1.D-3*(lc_gfac*lc_dsfac)**4
      DO i = 0,n
        bad(i) = 0
      ENDDO
C ln B at k from its neighbours at 1 and 3 steps: 16 times the error of
C the interpolation between the samples
      DO k = 3,n-3
        d = LOG(b(k))-(9.D0*LOG(b(k-1)*b(k+1))
     &     -LOG(b(k-3)*b(k+3)))/16.D0
        IF (ABS(d).GT.16.D0*tol) THEN
          bad(k-1) = 1
          bad(k) = 1
        ENDIF
      ENDDO
C
      kn = -1
      DO i = 0,n-1
        IF (bad(i).EQ.0) GOTO 90
C field and direction at both ends
        IF (kn.EQ.i) THEN
          b0 = b1
          DO k = 1,3
            u0(k) = u1(k)
          ENDDO
        ELSE
          CALL CHAMP(x(1,i),Bv,b0,Ifail)
          IF (Ifail.LT.0 .OR. .NOT.(b0.GT.0.D0)) GOTO 90
          DO k = 1,3
            u0(k) = Bv(k)/b0
          ENDDO
        ENDIF
        CALL CHAMP(x(1,i+1),Bv,b1,Ifail)
        IF (Ifail.LT.0 .OR. .NOT.(b1.GT.0.D0)) GOTO 90
        kn = i+1
        d = 0.D0
        DO k = 1,3
          u1(k) = Bv(k)/b1
          d = d+u0(k)*(x(k,i+1)-x(k,i))
        ENDDO
        hs = SIGN(h,d)
        e(0) = LOG(b0/b(i))
        e(8) = LOG(b1/b(i+1))
C
        st = 8
20      d = 0.D0
        DO j = st/2,8-st/2,st
C cubic Hermite interpolation of the position
          t = j/8.D0
          DO k = 1,3
            xm(k) = (1.D0+2.D0*t)*(1.D0-t)**2*x(k,i)
     &             +t*(1.D0-t)**2*hs*u0(k)
     &             +t*t*(3.D0-2.D0*t)*x(k,i+1)
     &             +t*t*(t-1.D0)*hs*u1(k)
          ENDDO
          CALL CHAMP(xm,Bv,Bl,Ifail)
          IF (Ifail.LT.0 .OR. .NOT.(Bl.GT.0.D0)) GOTO 90
          e(j) = LOG(Bl/f(8*i+j))
          d = MAX(d,ABS(e(j)-lc_lagr(e,st,j)))
        ENDDO
        st = st/2
        IF (st.EQ.4 .OR. (st.EQ.2 .AND. d.GT.tol)) GOTO 20
        IF (st.EQ.2) THEN
          DO j = 1,7,2
            e(j) = lc_lagr(e,st,j)
          ENDDO
        ENDIF
C the next interval still needs its first sample as it is
        DO j = 0,7
          f(8*i+j) = f(8*i+j)*EXP(e(j))
        ENDDO
        IF (bad(i+1).EQ.0) f(8*i+8) = f(8*i+8)*EXP(e(8))
90      CONTINUE
      ENDDO
      END
C
C Lagrange interpolation at j of e(0:8), known at every st-th point
      REAL*8 FUNCTION lc_lagr(e,st,j)
      IMPLICIT NONE
      INTEGER*4 st,j,k,q
      REAL*8 e(0:8),w
      lc_lagr = 0.D0
      DO q = 0,8,st
        w = e(q)
        DO k = 0,8,st
          IF (k.NE.q) w = w*DBLE(j-k)/DBLE(q-k)
        ENDDO
        lc_lagr = lc_lagr+w
      ENDDO
      END
C
C-----------------------------------------------------------------------
C Field minimum at sample k, refined with a parabola
C-----------------------------------------------------------------------
      REAL*8 FUNCTION lc_parmin(f,k,n)
      IMPLICIT NONE
      INTEGER*4 k,n
      REAL*8 f(0:n),aa,bb
      lc_parmin = f(k)
      IF (k.LE.0 .OR. k.GE.n) RETURN
      aa = 0.5D0*(f(k+1)+f(k-1)-2.D0*f(k))
      bb = 0.5D0*(f(k+1)-f(k-1))
      IF (aa.GT.0.D0 .AND. ABS(bb).LE.2.D0*aa) THEN
        lc_parmin = f(k)-0.25D0*bb*bb/aa
      ENDIF
      END
C
C-----------------------------------------------------------------------
C K(Bm) and dK/dBm for refined samples f(i1:i2) at spacing h, with the
C coarse samples at multiples of LC_NREF.
C Where sqrt(Bm-B) is smooth over a coarse step, that is where Bm-B is
C positive at its ends and middle and varies by at most KQ times its
C smallest value there, the step is integrated with Simpson's rule on
C these three samples. Elsewhere, near the mirror points, where the
C square root has its singular derivative, B is taken as linear between
C the refined samples and the square root integrated exactly (lc_ksum).
C-----------------------------------------------------------------------
      SUBROUTINE lc_kint(f,i1,i2,h,Bm,K,dK)
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      REAL*8 KQ
      PARAMETER (KQ=2.D0)
      INTEGER*4 i1,i2,c,c1,c2,rs
      REAL*8 f(0:*),h,Bm,K,dK,d0,d1,d2,dmin,g0,g1,g2
      K = 0.D0
      dK = 0.D0
      c1 = ((i1+LC_NREF-1)/LC_NREF)*LC_NREF
      c2 = (i2/LC_NREF)*LC_NREF
      rs = i1
      DO c = c1,c2-LC_NREF,LC_NREF
        d0 = Bm-f(c)
        d1 = Bm-f(c+LC_NREF/2)
        d2 = Bm-f(c+LC_NREF)
        dmin = MIN(d0,d1,d2)
        IF (dmin.GT.0.D0 .AND. MAX(d0,d1,d2)-dmin.LE.KQ*dmin) THEN
          IF (c.GT.rs) CALL lc_ksum(f,rs,c,Bm,K,dK)
          g0 = SQRT(d0)
          g1 = SQRT(d1)
          g2 = SQRT(d2)
C in the units of lc_ksum: K/(h*2/3) and dK/h
          K = K+(g0+4.D0*g1+g2)*(LC_NREF/4)
          dK = dK+(1.D0/g0+4.D0/g1+1.D0/g2)*(LC_NREF/12.D0)
          rs = c+LC_NREF
        ENDIF
      ENDDO
      IF (i2.GT.rs) CALL lc_ksum(f,rs,i2,Bm,K,dK)
      K = K*h*2.D0/3.D0
      dK = dK*h
      END
C
C-----------------------------------------------------------------------
C Adds to K and dK the sums of lc_kint over f(i1:i2), with B linear in
C each interval (exact integral of the square root). The square roots
C and the terms of the intervals inside the well are computed in blocks,
C in loops without branches that the compiler can vectorise; the terms
C are then added in order, and the ends of the well done one by one.
C-----------------------------------------------------------------------
      SUBROUTINE lc_ksum(f,i1,i2,Bm,K,dK)
      IMPLICIT NONE
      INTEGER*4 NB
      PARAMETER (NB=256)
      INTEGER*4 i1,i2,i,j,m
      REAL*8 f(0:*),Bm,K,dK,w,sk,sd
      REAL*8 d(0:NB),u(0:NB),tk(NB),td(NB)
C (sums in local variables: the compiler keeps them in registers)
      sk = 0.D0
      sd = 0.D0
      DO j = i1,i2-1,NB
        m = MIN(NB,i2-j)
!GCC$ vector
        DO i = 0,m
          d(i) = Bm-f(j+i)
          u(i) = SQRT(MAX(d(i),0.D0))
        ENDDO
C both ends inside (B<Bm); used only where that holds
!GCC$ vector
        DO i = 1,m
          td(i) = 1.D0/(u(i-1)+u(i))
          tk(i) = (d(i-1)+u(i-1)*u(i)+d(i))*td(i)
        ENDDO
        DO i = 1,m
          IF (d(i).GT.0.D0 .AND. d(i-1).GT.0.D0) THEN
            sk = sk+tk(i)
            sd = sd+td(i)
          ELSE IF (d(i).GT.0.D0) THEN
            w = d(i)/(d(i)-d(i-1))
            sk = sk+w*u(i)
            sd = sd+w/u(i)
          ELSE IF (d(i-1).GT.0.D0) THEN
            w = d(i-1)/(d(i-1)-d(i))
            sk = sk+w*u(i-1)
            sd = sd+w/u(i-1)
          ENDIF
        ENDDO
      ENDDO
      K = K+sk
      dK = dK+sd
      END
C
C-----------------------------------------------------------------------
C lc_kint on the whole of cached line l. The samples at either end with
C B>=Bm add nothing to K and dK. B is monotonic there (lc_ka, lc_kb), so
C their extent is found by bisection and lc_kint only runs in between,
C with the same result. K at the foot field, which every lc_solve and
C most lc_side need, is kept with the line.
C-----------------------------------------------------------------------
      SUBROUTINE lc_kline(l,Bm,K,dK)
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 l,io,i1,i2,lo,hi,m
      REAL*8 Bm,K,dK
      IF (Bm.EQ.lc_bfoot(l) .AND. lc_kfoot(l).GE.0.D0) THEN
        K = lc_kfoot(l)
        dK = lc_dkfoot(l)
        RETURN
      ENDIF
      io = lc_off(l)
C i1: last sample of 0..lc_ka with B>=Bm on all of 0..i1 (0 if none)
      i1 = lc_ka(l)
      IF (lc_pool(io+i1).LT.Bm) THEN
        lo = 0
        hi = i1
        IF (lc_pool(io).LT.Bm) hi = 0
10      IF (hi-lo.GT.1) THEN
          m = (lo+hi)/2
          IF (lc_pool(io+m).LT.Bm) THEN
            hi = m
          ELSE
            lo = m
          ENDIF
          GOTO 10
        ENDIF
        i1 = lo
      ENDIF
C i2: first sample of lc_kb..lc_n with B>=Bm on all of i2..lc_n
      i2 = lc_kb(l)
      IF (lc_pool(io+i2).LT.Bm) THEN
        lo = i2
        hi = lc_n(l)
        IF (lc_pool(io+hi).LT.Bm) lo = hi
20      IF (hi-lo.GT.1) THEN
          m = (lo+hi)/2
          IF (lc_pool(io+m).LT.Bm) THEN
            lo = m
          ELSE
            hi = m
          ENDIF
          GOTO 20
        ENDIF
        i2 = hi
      ENDIF
      CALL lc_kint(lc_pool(io),i1,MAX(i1,i2),lc_h(l),Bm,K,dK)
      IF (Bm.EQ.lc_bfoot(l)) THEN
        lc_kfoot(l) = K
        lc_dkfoot(l) = dK
      ENDIF
      END
C
C-----------------------------------------------------------------------
C 1 if B<Bm somewhere on f(0:n) outside the well that holds f(i1:i2),
C with a barrier above Bm in between, else 0. The tolerance keeps
C numerical ripples in flat minima from counting.
C-----------------------------------------------------------------------
      INTEGER*4 FUNCTION lc_wells(f,n,i1,i2,Bm)
      IMPLICIT NONE
      INTEGER*4 n,i1,i2,k,ib
      REAL*8 f(0:n),Bm,hi,lo
      hi = Bm*(1.D0+1.D-4)
      lo = Bm*(1.D0-1.D-4)
      lc_wells = 1
      ib = 0
      DO k = i2,n
        IF (f(k).GT.hi) ib = 1
        IF (ib.EQ.1 .AND. f(k).LT.lo) RETURN
      ENDDO
      ib = 0
      DO k = i1,0,-1
        IF (f(k).GT.hi) ib = 1
        IF (ib.EQ.1 .AND. f(k).LT.lo) RETURN
      ENDDO
      lc_wells = 0
      END
C
C-----------------------------------------------------------------------
C Cut the low end of a traced half line (last sample lowest) at the
C largest field found below LC_RTRIM
C-----------------------------------------------------------------------
      SUBROUTINE lc_trim(n,b,r)
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 n,k,km
      REAL*8 b(0:n),r(0:n)
      km = n
      DO k = n-1,0,-1
        IF (r(k).GT.LC_RTRIM) GOTO 10
        IF (b(k).GT.b(km)) km = k
      ENDDO
10    n = km
      END
C
C-----------------------------------------------------------------------
C Last sample t of a half line down to LC_RLOW, after lc_trim
C-----------------------------------------------------------------------
      SUBROUTINE lc_upper(n,b,r,t)
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 n,t
      REAL*8 b(0:n),r(0:n)
      t = 0
10    IF (t.LT.n .AND. r(t).GE.LC_RLOW) THEN
        t = t+1
        GOTO 10
      ENDIF
      IF (r(t).LT.LC_RLOW) CALL lc_trim(t,b,r)
      END
C
C-----------------------------------------------------------------------
C Field where a line crosses radius rc, coming up from its low end.
C Samples run from the low end (i1) in direction id. 0 if never above.
C-----------------------------------------------------------------------
      REAL*8 FUNCTION lc_bcross(b,r,i1,i2,id,rc)
      IMPLICIT NONE
      INTEGER*4 i1,i2,id,i
      REAL*8 b(0:*),r(0:*),rc,w
      lc_bcross = 0.D0
      DO i = i1+id,i2,id
        IF (r(i).GE.rc) THEN
          w = LOG(rc/r(i-id))/LOG(r(i)/r(i-id))
          lc_bcross = b(i-id)*(b(i)/b(i-id))**w
          RETURN
        ENDIF
      ENDDO
      END
C
C-----------------------------------------------------------------------
C Index l of the cached line at node (i,j); traced on first use.
C lc_n(l)=0 marks an open line. l stays valid until the next call.
C-----------------------------------------------------------------------
      SUBROUTINE lc_line(i,j,l)
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 i,j,l,n1,n2,n,nf,ok,k,m,kmin,io,ix
      REAL*8 th,ph,h,x0(3),xm(3),B0(3),B0l
      REAL*8 b1(0:LC_NS),r1(0:LC_NS),b2(0:LC_NS),r2(0:LC_NS)
      REAL*8 p1(3,0:LC_NS),p2(3,0:LC_NS),b(0:2*LC_NS)
      SAVE b1,r1,b2,r2,p1,p2,b
      REAL*8 lc_step,lc_parmin
      REAL*8 pi,rad
      COMMON /rconst/rad,pi
C
      l = lc_idx(j,i)
      IF (l.GT.0) RETURN
C
      IF (lc_nline.GE.LC_MAXLIN .OR.
     &    lc_npool+2*LC_NS*(LC_NREF+3)+4.GT.LC_MAXPOOL) THEN
        CALL lc_drop_lines
      ENDIF
      lc_nline = lc_nline+1
      l = lc_nline
      lc_idx(j,i) = l
      lc_li(l) = i
      lc_lj(l) = j
      lc_off(l) = lc_npool+1
      lc_n(l) = 0
      lc_kfoot(l) = -1.D0
C
      th = j*lc_dth
      ph = 2.D0*pi*(i-1)/lc_nphi
      xm(1) = SIN(th)*COS(ph)
      xm(2) = SIN(th)*SIN(ph)
      xm(3) = COS(th)
      CALL MAG_GEO(xm,x0)
      h = LC_HGRID*lc_gfac*lc_step(1.D0/SIN(th)**2)
C B points into the Earth in the north: -h leaves it
      B0l = 0.D0
      CALL lc_trace_abm(x0,-h,LC_RLOW,LC_RHIGH,B0,B0l,n2,b2,r2,p2,ok)
      IF (ok.EQ.0) RETURN
      CALL lc_trace_abm(x0,h,LC_RLOW,LC_RHIGH,B0,B0l,n1,b1,r1,p1,ok)
      IF (ok.EQ.0) RETURN
C |B| may decrease again below the surface: cut each end at its maximum
      CALL lc_trim(n1,b1,r1)
      CALL lc_trim(n2,b2,r2)
      n = n1+n2
      IF (n.LT.3) RETURN
      DO k = 0,n1
        b(k) = b1(n1-k)
      ENDDO
      DO k = 1,n2
        b(n1+k) = b2(k)
      ENDDO
C
      io = lc_off(l)
      nf = n*LC_NREF
      CALL lc_refine(n,b,lc_pool(io))
      ix = io+nf+1
      DO k = 0,n
        DO m = 1,3
          IF (k.LE.n1) THEN
            lc_pool(ix+3*k+m-1) = p1(m,n1-k)
          ELSE
            lc_pool(ix+3*k+m-1) = p2(m,k-n1)
          ENDIF
        ENDDO
      ENDDO
      CALL lc_fix(n,b,lc_pool(io),lc_pool(ix),h)
      lc_npool = lc_npool+nf+1+3*(n+1)
      lc_n(l) = nf
      lc_h(l) = h/LC_NREF
      lc_bfoot(l) = MIN(b(0),b(n))
C
      kmin = 0
      DO k = 1,nf
        IF (lc_pool(io+k).LT.lc_pool(io+kmin)) kmin = k
      ENDDO
      lc_bmin(l) = lc_parmin(lc_pool(io),kmin,nf)
      lc_kmin(l) = kmin
      lc_ka(l) = nf
      DO k = 1,nf
        IF (lc_pool(io+k).GT.lc_pool(io+k-1)) THEN
          lc_ka(l) = k-1
          GOTO 20
        ENDIF
      ENDDO
20    lc_kb(l) = 0
      DO k = nf-1,0,-1
        IF (lc_pool(io+k).GT.lc_pool(io+k+1)) THEN
          lc_kb(l) = k+1
          GOTO 30
        ENDIF
      ENDDO
30    CONTINUE
      END
C
C-----------------------------------------------------------------------
C is=+1 if line (i,j) lies outside the shell (Bm0,K0) or is open, else -1
C-----------------------------------------------------------------------
      SUBROUTINE lc_side(i,j,Bm0,K0,is)
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 i,j,is,l
      REAL*8 Bm0,K0,K,dK
      CALL lc_line(i,j,l)
      is = 1
      IF (lc_n(l).EQ.0) RETURN
      is = -1
      IF (lc_bmin(l).GE.Bm0) RETURN
      CALL lc_kline(l,MIN(Bm0,lc_bfoot(l)),K,dK)
      IF (K.GE.K0) is = 1
      END
C
C-----------------------------------------------------------------------
C Mirror field x on line (i,j) for invariant K0; Bm0 is the first guess.
C ibif=1: bifurcated. ok=0: open line, or mirror point below the traced
C part (then is=-1 in lc_side).
C Newton's method, safeguarded by bisection. It converges quadratically,
C so it stops once a step is below eps (relative): the error of x is
C then of order eps**2, far below what L* and the mirror points need.
C-----------------------------------------------------------------------
      SUBROUTINE lc_solve(i,j,Bm0,K0,x,ibif,ok)
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 i,j,ok,l,it,io,ibif,lc_wells
      REAL*8 Bm0,K0,a,b,x,xn,K,dK,eps
      ok = 0
      CALL lc_line(i,j,l)
      IF (lc_n(l).EQ.0) RETURN
      a = lc_bmin(l)
      x = a
      IF (K0.GT.0.D0) THEN
        io = lc_off(l)
        b = lc_bfoot(l)
        CALL lc_kline(l,b,K,dK)
        IF (K.LT.K0) RETURN
        eps = MIN(1.D-2*lc_tol,1.D-5)
        x = Bm0
        IF (x.LE.a .OR. x.GE.b) x = 0.5D0*(a+MIN(b,2.D0*a))
        DO it = 1,60
          CALL lc_kline(l,x,K,dK)
          IF (K.GT.K0) THEN
            b = x
          ELSE
            a = x
          ENDIF
          xn = 0.5D0*(a+b)
          IF (dK.GT.0.D0) THEN
            xn = x-(K-K0)/dK
C converged, even if x is (to rounding) the root and xn so at the end
C of the bracket, which bisection would move away from again
            IF (ABS(xn-x).LT.eps*x) GOTO 20
            IF (xn.LE.a .OR. xn.GE.b) xn = 0.5D0*(a+b)
          ENDIF
          IF (ABS(xn-x).LT.eps*x) GOTO 20
          x = xn
        ENDDO
20      CONTINUE
        x = xn
      ENDIF
      ok = 1
      io = lc_off(l)
      ibif = lc_wells(lc_pool(io),lc_n(l),lc_kmin(l),lc_kmin(l),x)
      END
C
C-----------------------------------------------------------------------
C Br*sin(theta) at longitude i and colatitude k degrees, r=1, is kept in
C lc_flx. F is its integral from 0 to th, per unit longitude.
C-----------------------------------------------------------------------
      SUBROUTINE lc_flux(i,th,F,ok)
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 i,ok,k,m,kk,iq,Ifail,n
      REAL*8 th,F,ph,t,t0,w,q(0:3),xm(3),x(3),Bv(3),Bl
      REAL*8 pi,rad
      COMMON /rconst/rad,pi
C
      ok = 0
      F = 0.D0
      n = INT(th/rad)
      IF (n+2.GT.LC_MAXFLX) RETURN
      ph = 2.D0*pi*(i-1)/lc_nphi
      DO k = lc_nflx(i)+1,MAX(n+2,3)
        xm(1) = SIN(k*rad)*COS(ph)
        xm(2) = SIN(k*rad)*SIN(ph)
        xm(3) = COS(k*rad)
        CALL MAG_GEO(xm,x)
        CALL CHAMP(x,Bv,Bl,Ifail)
        IF (Ifail.LT.0) RETURN
        lc_flx(k,i) = (x(1)*Bv(1)+x(2)*Bv(2)+x(3)*Bv(3))*SIN(k*rad)
        lc_nflx(i) = k
      ENDDO
C 2-point Gauss on the local cubic, exact for it
      DO k = 0,n
        w = 1.D0
        IF (k.EQ.n) w = th/rad-n
        m = MAX(k-1,0)
        DO kk = 0,3
          q(kk) = lc_flx(m+kk,i)
        ENDDO
        DO iq = -1,1,2
          t0 = 0.5D0*w*(1.D0+iq/SQRT(3.D0))
          t = (k-m)+t0
          F = F+0.5D0*w*rad*(
     &      -q(0)*(t-1.D0)*(t-2.D0)*(t-3.D0)/6.D0
     &      +q(1)*t*(t-2.D0)*(t-3.D0)/2.D0
     &      -q(2)*t*(t-1.D0)*(t-3.D0)/2.D0
     &      +q(3)*t*(t-1.D0)*(t-2.D0)/6.D0)
        ENDDO
      ENDDO
      ok = 1
      END
C
C-----------------------------------------------------------------------
C Mirror points with field Bm at the northern (xm(*,1)) and southern
C (xm(*,2)) end of line l. The caller ensures bmin < Bm <= bfoot or
C passes a Bm at the minimum.
C-----------------------------------------------------------------------
      SUBROUTINE lc_mirror(l,Bm,xm)
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 l,io,ix,nf,n,k,k1,k2,id,ie,m,q
      REAL*8 Bm,xm(3,2),s,t,f1,f2,w(0:3)
      io = lc_off(l)
      nf = lc_n(l)
      n = nf/LC_NREF
      ix = io+nf+1
      DO ie = 1,2
        id = 3-2*ie
        k1 = 0
        IF (ie.EQ.2) k1 = nf
        k2 = lc_kmin(l)
C first sample below Bm, coming up from the low end
        k = k1
10      IF (k.NE.k2 .AND. lc_pool(io+k).GT.Bm) THEN
          k = k+id
          GOTO 10
        ENDIF
        s = k
        IF (k.NE.k1) THEN
          f1 = lc_pool(io+k-id)
          f2 = lc_pool(io+k)
          IF (f2.LT.Bm) s = k-id*LOG(Bm/f2)/LOG(f1/f2)
        ENDIF
C 4-point interpolation of the coarse positions
        s = s/LC_NREF
        m = MIN(MAX(INT(s)-1,0),n-3)
        t = s-m
        w(0) = -(t-1.D0)*(t-2.D0)*(t-3.D0)/6.D0
        w(1) = t*(t-2.D0)*(t-3.D0)/2.D0
        w(2) = -t*(t-1.D0)*(t-3.D0)/2.D0
        w(3) = t*(t-1.D0)*(t-2.D0)/6.D0
        DO q = 1,3
          xm(q,ie) = 0.D0
          DO k = 0,3
            xm(q,ie) = xm(q,ie)+w(k)*lc_pool(ix+3*(m+k)+q-1)
          ENDDO
        ENDDO
      ENDDO
      END
C
C-----------------------------------------------------------------------
C Height of x: geodetic altitude in km (mode 1), or r-1 in RE (mode 0)
C-----------------------------------------------------------------------
      REAL*8 FUNCTION lc_height(x,mode)
      IMPLICIT NONE
      INTEGER*4 mode
      REAL*8 x(3),lati,longi,alti
      IF (mode.EQ.0) THEN
        lc_height = SQRT(x(1)**2+x(2)**2+x(3)**2)-1.D0
      ELSE
        CALL GEO_GDZ(x(1),x(2),x(3),lati,longi,alti)
        lc_height = alti
      ENDIF
      END
C
C-----------------------------------------------------------------------
C Minimum qm of q, sampled at n equally spaced longitudes, with
C trigonometric interpolation in between. xm: its position, 0 <= xm < n,
C in units of the spacing, counted from sample 1.
C-----------------------------------------------------------------------
      SUBROUTINE lc_lowest(q,n,qm,xm)
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 n,i,k,m,km,ns,NSUB
      PARAMETER (NSUB=8)
      REAL*8 q(n),qm,xm,v(0:NSUB*LC_MAXPHI-1),x,d,a,b,c
      INTEGER*4 nd(4),iw
      REAL*8 w(0:LC_MAXPHI-1,NSUB-1,4)
      SAVE nd,w
      DATA nd /4*0/
      REAL*8 pi,rad
      COMMON /rconst/rad,pi
      ns = n*NSUB
      DO i = 1,n
        v((i-1)*NSUB) = q(i)
      ENDDO
C interpolation weights by distance in samples
      iw = 1
      IF (n.GT.LC_NPHI0) iw = 2
      IF (n.GT.2*LC_NPHI0) iw = 3
      IF (n.GT.4*LC_NPHI0) iw = 4
      IF (nd(iw).NE.n) THEN
        DO m = 1,NSUB-1
          DO k = 0,n-1
            x = 2.D0*pi*(k+DBLE(m)/NSUB)/n
            d = SIN(0.5D0*n*x)/(n*SIN(0.5D0*x))
            IF (MOD(n,2).EQ.0) d = d*COS(0.5D0*x)
            w(k,m,iw) = d
          ENDDO
        ENDDO
        nd(iw) = n
      ENDIF
      DO m = 1,NSUB-1
        DO i = 1,n
          d = 0.D0
          DO k = 1,i
            d = d+q(k)*w(i-k,m,iw)
          ENDDO
          DO k = i+1,n
            d = d+q(k)*w(i-k+n,m,iw)
          ENDDO
          v((i-1)*NSUB+m) = d
        ENDDO
      ENDDO
      km = 0
      DO k = 1,ns-1
        IF (v(k).LT.v(km)) km = k
      ENDDO
C parabola through the lowest point and its neighbours
      a = v(MOD(km+ns-1,ns))
      b = v(km)
      c = v(MOD(km+1,ns))
      d = a+c-2.D0*b
      x = 0.D0
      qm = b
      IF (d.GT.0.D0) THEN
        x = 0.5D0*(a-c)/d
        qm = b-0.125D0*(a-c)**2/d
      ENDIF
      xm = (km+x)/NSUB
      IF (xm.LT.0.D0) xm = xm+n
      IF (xm.GE.n) xm = xm-n
      END
C
C-----------------------------------------------------------------------
C The shell (Bm0,K0) at longitude i.
C th: MAG colatitude of the foot point; first guess on input
C F: flux, see lc_flux. h(2), px(3,2): height (lc_height) and position
C of the mirror points. mode, kbif, ist: see lc_shell
C The bracketing lines start LC_NSUB nodes apart. The line half way gives
C a quadratic interpolation and, compared with the linear one in the
C remaining half, its error; the bracket is halved until that is small.
C-----------------------------------------------------------------------
      SUBROUTINE lc_longitude(i,Bm0,K0,mode,kbif,th,F,h,px,ist)
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 i,mode,kbif,ist
      INTEGER*4 j,ji,jo,jm,is,oki,oko,okm,ibi,ibo,ibm,li,lo,ie,q
      REAL*8 Bm0,K0,th,F,h(2),px(3,2)
      REAL*8 bi,bo,bm,gi,go,gm,gt,ui,uo,um,ul,uq,w,err
      REAL*8 xi(3,2),xo(3,2),lc_height,lc_u
      REAL*8 pi,rad
      COMMON /rconst/rad,pi
C
      ist = 1
      gt = Bm0**(-1.D0/3.D0)
C bracket the shell
      j = NINT(th/lc_dth/LC_NSUB)*LC_NSUB
      j = MIN(MAX(j,LC_NSUB),lc_jmax)
      CALL lc_side(i,j,Bm0,K0,is)
      IF (is.GT.0) THEN
        jo = j
30      ji = jo+LC_NSUB
        IF (ji.GT.lc_jmax) THEN
          ist = 2
          RETURN
        ENDIF
        CALL lc_side(i,ji,Bm0,K0,is)
        IF (is.GT.0) THEN
          jo = ji
          GOTO 30
        ENDIF
      ELSE
        ji = j
40      jo = ji-LC_NSUB
        IF (jo.LT.1) RETURN
        CALL lc_side(i,jo,Bm0,K0,is)
        IF (is.LT.0) THEN
          ji = jo
          GOTO 40
        ENDIF
      ENDIF
C both ends must be usable; close in on the shell until they are
50    CALL lc_solve(i,ji,Bm0,K0,bi,ibi,oki)
      CALL lc_solve(i,jo,Bm0,K0,bo,ibo,oko)
      IF (oki.EQ.0 .OR. oko.EQ.0) THEN
        IF (ji-jo.LE.1) THEN
C the inner line is closed, so only its mirror point can be too low
          IF (oko.EQ.1) ist = 2
          RETURN
        ENDIF
        jm = (ji+jo)/2
        CALL lc_side(i,jm,Bm0,K0,is)
        IF (is.GT.0) THEN
          jo = jm
        ELSE
          ji = jm
        ENDIF
        GOTO 50
      ENDIF
C
C Bm**(-1/3) is close to linear in L
      gi = bi**(-1.D0/3.D0)
      go = bo**(-1.D0/3.D0)
      ui = lc_u(ji*lc_dth)
      uo = lc_u(jo*lc_dth)
      w = 0.5D0
      IF (go.NE.gi) w = MIN(MAX((gt-gi)/(go-gi),0.D0),1.D0)
      uq = ui+w*(uo-ui)
60    IF (ji-jo.GT.1) THEN
        jm = (ji+jo)/2
        CALL lc_solve(i,jm,Bm0,K0,bm,ibm,okm)
        IF (okm.EQ.1) THEN
          gm = bm**(-1.D0/3.D0)
          um = lc_u(jm*lc_dth)
          uq = -1.D0
          IF (gi.NE.gm .AND. gm.NE.go .AND. gi.NE.go) THEN
            uq = ui*(gt-gm)*(gt-go)/((gi-gm)*(gi-go))
     &          +um*(gt-gi)*(gt-go)/((gm-gi)*(gm-go))
     &          +uo*(gt-gi)*(gt-gm)/((go-gi)*(go-gm))
          ENDIF
          IF (gm.GE.gt) THEN
            jo = jm
            bo = bm
            go = gm
            uo = um
            ibo = ibm
          ELSE
            ji = jm
            bi = bm
            gi = gm
            ui = um
            ibi = ibm
          ENDIF
          w = 0.5D0
          IF (go.NE.gi) w = MIN(MAX((gt-gi)/(go-gi),0.D0),1.D0)
          ul = ui+w*(uo-ui)
C not between the two lines: the field is not smooth on this scale
          IF ((uq-ui)*(uq-uo).GT.0.D0) THEN
            uq = ul
            err = ABS(uo-ui)
          ELSE
            err = ABS(uq-ul)
          ENDIF
          IF (err.GT.0.5D0*lc_tol*MAX(ul,1.D0)) GOTO 60
        ENDIF
      ENDIF
C
      IF (w.LT.0.5D0) ibo = ibi
      IF (mode.EQ.0 .AND. kbif.EQ.0 .AND. ibo.EQ.1) THEN
        ist = 3
        RETURN
      ENDIF
C
C Mirror points on both lines. Far from the equator the height of the
C surface B=Bm0 varies much less between the lines than that at fixed K.
C lc_line again: the cache may have been emptied in between.
      CALL lc_line(i,ji,li)
      CALL lc_line(i,jo,lo)
      CALL lc_line(i,ji,li)
      IF (Bm0.GT.2.D0*lc_bmin(li) .AND. Bm0.LE.lc_bfoot(li) .AND.
     &    Bm0.LE.lc_bfoot(lo)) THEN
        bi = Bm0
        bo = Bm0
      ENDIF
      CALL lc_mirror(li,bi,xi)
      CALL lc_mirror(lo,bo,xo)
      DO ie = 1,2
        um = lc_height(xi(1,ie),mode)
        h(ie) = um+w*(lc_height(xo(1,ie),mode)-um)
        DO q = 1,3
          px(q,ie) = xi(q,ie)+w*(xo(q,ie)-xi(q,ie))
        ENDDO
      ENDDO
C
C back to colatitude, see lc_u
      IF (uq.GT.1.D0/SIN(75.D0*rad)**2) THEN
        th = ASIN(1.D0/SQRT(uq))
      ELSE
        th = 75.D0*rad+(1.D0/SIN(75.D0*rad)**2-uq)
     &       *SIN(75.D0*rad)**3/(2.D0*COS(75.D0*rad))
      ENDIF
      CALL lc_flux(i,th,F,is)
      IF (is.EQ.0) RETURN
      ist = 0
      END
C
C-----------------------------------------------------------------------
C Dipole L value of colatitude th, continued linearly beyond 75 degrees,
C where it no longer resolves the colatitude
C-----------------------------------------------------------------------
      REAL*8 FUNCTION lc_u(th)
      IMPLICIT NONE
      REAL*8 th,t
      REAL*8 pi,rad
      COMMON /rconst/rad,pi
      t = 75.D0*rad
      IF (th.LT.t) THEN
        lc_u = 1.D0/SIN(th)**2
      ELSE
        lc_u = 1.D0/SIN(t)**2-(th-t)*2.D0*COS(t)/SIN(t)**3
      ENDIF
      END
C
C-----------------------------------------------------------------------
C Lowest mirror point of the shell on the n longitudes 1, 1+m, ...
C-----------------------------------------------------------------------
      SUBROUTINE lc_hmin(h,px,n,m,hmin,hlon)
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 n,m,ie,k,k1,k2,q
      REAL*8 h(2,LC_MAXPHI),px(3,2,LC_MAXPHI),hmin,hlon
      REAL*8 v(LC_MAXPHI),hm,xpos,w,y(3)
      REAL*8 pi,rad
      COMMON /rconst/rad,pi
      hmin = 1.D99
      DO ie = 1,2
        DO k = 1,n
          v(k) = h(ie,1+(k-1)*m)
        ENDDO
        CALL lc_lowest(v,n,hm,xpos)
        IF (hm.LT.hmin) THEN
          hmin = hm
          k1 = MOD(INT(xpos),n)+1
          k2 = MOD(k1,n)+1
          w = xpos-INT(xpos)
          k1 = 1+(k1-1)*m
          k2 = 1+(k2-1)*m
          DO q = 1,3
            y(q) = px(q,ie,k1)+w*(px(q,ie,k2)-px(q,ie,k1))
          ENDDO
          hlon = ATAN2(y(2),y(1))/rad
        ENDIF
      ENDDO
      END
C
C-----------------------------------------------------------------------
C Drift shell with mirror field Bm0 and invariant K0 of the particle on
C the line set by lc_own. Phi: magnetic flux inside.
C mode 0 (L*): a mirror point below r=1 is lost, bifurcated shells fail
C   unless kbif=1
C mode 1 (drift loss cone): neither is tested; hmin, hlon are the lowest
C   geodetic altitude (km) of the mirror points and its longitude (deg)
C K0 is matched against K summed over all wells of each line, and the
C mirror points are the outermost ones.
C hlim: limit hmin is to be compared with, in the unit of hmin
C ist = 0 ok, 1 no closed shell, 2 lost to the atmosphere, 3 bifurcated
C
C The number of longitudes is doubled until flux and hmin change by less
C than the accuracy and the foot points follow the previous round.
C Without convergence, the last value is returned.
C Every round goes along the whole drift path, each longitude starting
C from its neighbour: coarse steps may end on another branch where
C several field lines match, and the flux alone does not show that.
C All decisions depend on the particle only, not on what is cached.
C-----------------------------------------------------------------------
      SUBROUTINE lc_shell(Bm0,K0,mode,kbif,hlim,Phi,hmin,hlon,ist)
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 mode,kbif,ist,i,ii,i0,m,n,ip,ic
      REAL*8 Bm0,K0,hlim,Phi,hmin,hlon
      REAL*8 th(LC_MAXPHI),F(LC_MAXPHI),h(2,LC_MAXPHI)
      REAL*8 px(3,2,LC_MAXPHI),Pold,hold,dh,htol
      REAL*8 u(LC_MAXPHI),up,lc_u,x
      INTEGER*4 k
      REAL*8 pi,rad
      COMMON /rconst/rad,pi
C
      Phi = 0.D0
      hmin = 0.D0
      hlon = 0.D0
      Pold = 0.D0
      hold = 0.D0
C hmin decides on the drift loss cone, which is sensitive to it
      htol = 0.1D0*lc_tol
      IF (mode.EQ.1) htol = htol*6371.2D0
C
      n = LC_NPHI0
10    m = lc_nphi/n
C start next to the particle
      i0 = NINT(own_ph*n/(2.D0*pi))
      i0 = MOD(MOD(i0,n)+n,n)
      ip = 0
      DO ii = 0,n-1
        i = 1+MOD(i0+ii,n)*m
        th(i) = own_th
        IF (ip.GT.0) th(i) = th(ip)
        CALL lc_longitude(i,Bm0,K0,mode,kbif,th(i),F(i),h(1,i),
     &       px(1,1,i),ist)
        IF (ist.NE.0) RETURN
        IF (mode.EQ.0 .AND. MIN(h(1,i),h(2,i)).LT.hlim) THEN
          ist = 2
          RETURN
        ENDIF
        ip = i
      ENDDO
      Phi = 0.D0
      DO ii = 0,n-1
        Phi = Phi+F(1+ii*m)
      ENDDO
      Phi = ABS(Phi)*2.D0*pi/n
      CALL lc_hmin(h,px,n,m,hmin,hlon)
C
C converged? (ic)
      ic = 0
      IF (n.GT.LC_NPHI0) THEN
        dh = ABS(hmin-hold)
        IF (ABS(Phi-Pold).LE.lc_tol*Phi) ic = 1
C hmin must be accurate, or clearly on one side of the limit
        IF (dh.GT.htol .AND. ABS(hmin-hlim).LT.3.D0*dh) ic = 0
C old longitudes unchanged, new ones where the old ones predict them
C (by trigonometric interpolation through all old longitudes)
        DO ii = 0,n-1
          IF (MOD(ii,2).EQ.0) THEN
            up = u(1+ii*m)
          ELSE
            up = 0.D0
            DO k = 0,n-1,2
              x = pi*(ii-k)/n
              up = up+u(1+k*m)*SIN(0.5D0*n*x)/(0.5D0*n*TAN(x))
            ENDDO
          ENDIF
          IF (ABS(lc_u(th(1+ii*m))-up).GT.10.D0*lc_tol*up) ic = 0
        ENDDO
      ENDIF
      IF (ic.EQ.0 .AND. 2*n.LE.lc_nphi) THEN
        Pold = Phi
        hold = hmin
        DO ii = 0,n-1
          u(1+ii*m) = lc_u(th(1+ii*m))
        ENDDO
        n = 2*n
        GOTO 10
      ENDIF
C
      ist = 0
      IF (mode.EQ.0 .AND. hmin.LT.hlim) ist = 2
      END
C
C-----------------------------------------------------------------------
C Trace the line through xGEO and keep it in /lstar_own/:
C own_f(0:own_nf) refined field from north to south at spacing own_h,
C own_j1..own_j2 the part that corresponds to the grid lines (the rest
C lies deep inside the Earth and only serves to find mirror points),
C own_ks the position, own_ok1/2 whether the northern/southern end is
C grounded, own_bn/bs the field at r=1 there (1D99 if not grounded),
C own_th/ph MAG colatitude and longitude of the northern foot point.
C own_ok=0: no usable line.
C-----------------------------------------------------------------------
      SUBROUTINE lc_own(xGEO)
      IMPLICIT NONE
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 n1,n2,n,k,m1,t1,t2
      REAL*8 xGEO(3),xm(3),rr,h
      REAL*8 b1(0:LC_NS),r1(0:LC_NS),b2(0:LC_NS),r2(0:LC_NS)
      REAL*8 p1(3,0:LC_NS),p2(3,0:LC_NS),b(0:2*LC_NS)
      SAVE b1,r1,b2,r2,p1,p2,b
      REAL*8 lc_step,lc_bcross
C
      own_ok = 0
      own_ok1 = 0
      own_ok2 = 0
      CALL GEO_SM(xGEO,xm)
      rr = SQRT(xm(1)**2+xm(2)**2+xm(3)**2)
      IF (.NOT.(rr.GE.LC_ROWN)) RETURN
      h = lc_step(rr**3/MAX(xm(1)**2+xm(2)**2,1.D-6))
C 1: along B, towards the north. 2: towards the south
      CALL lc_trace(xGEO,h,LC_ROWN,1.D3,n1,b1,r1,p1,own_ok1)
      IF (n1.LT.0) RETURN
      CALL lc_trace(xGEO,-h,LC_ROWN,1.D3,n2,b2,r2,p2,own_ok2)
C foot point: first point below the surface
      m1 = 0
      IF (own_ok1.EQ.1) THEN
15      IF (m1.LT.n1 .AND. r1(m1).GE.1.D0) THEN
          m1 = m1+1
          GOTO 15
        ENDIF
      ENDIF
      own_bn = 1.D99
      own_bs = 1.D99
      IF (own_ok1.EQ.1) THEN
        own_bn = lc_bcross(b1,r1,n1,0,-1,1.D0)
      ENDIF
      IF (own_ok2.EQ.1) THEN
        own_bs = lc_bcross(b2,r2,n2,0,-1,1.D0)
      ENDIF
      CALL lc_upper(n1,b1,r1,t1)
      CALL lc_upper(n2,b2,r2,t2)
      n = n1+n2
      IF (n.LT.3) RETURN
      DO k = 0,n1
        b(k) = b1(n1-k)
      ENDDO
      DO k = 1,n2
        b(n1+k) = b2(k)
      ENDDO
      CALL lc_refine(n,b,own_f)
      own_nf = n*LC_NREF
      own_ks = n1*LC_NREF
      own_j1 = (n1-t1)*LC_NREF
      own_j2 = (n1+t2)*LC_NREF
      own_h = h/LC_NREF
      own_th = 0.D0
      own_ph = 0.D0
      IF (own_ok1.EQ.1) THEN
        CALL GEO_MAG(p1(1,m1),xm)
        rr = SQRT(xm(1)**2+xm(2)**2+xm(3)**2)
        own_th = ACOS(xm(3)/rr)
        own_ph = ATAN2(xm(2),xm(1))
      ENDIF
      own_ok = 1
      END
C
C-----------------------------------------------------------------------
C McIlwain L (Hilton) for I=K/sqrt(Bm) in RE
C-----------------------------------------------------------------------
      REAL*8 FUNCTION lc_mcilwain(xI,Bm)
      IMPLICIT NONE
      REAL*8 xI,Bm,XY,YY
      REAL*8 Bo,xc,yc,zc,ct,st,cp,sp
      COMMON /dipigrf/Bo,xc,yc,zc,ct,st,cp,sp
      XY = xI**3*Bm/Bo
      YY = 1.D0+1.35047D0*XY**(1.D0/3.D0)
     &       +0.465376D0*XY**(2.D0/3.D0)+0.0475455D0*XY
      lc_mcilwain = (Bo*YY/Bm)**(1.D0/3.D0)
      END
C
C-----------------------------------------------------------------------
C Is the particle with mirror field Bm on the line set by lc_own lost
C below the geodetic altitude stop_alt (km) anywhere on its drift orbit?
C ilost = 1 lost, 0 trapped, -1 the drift shell does not close.
C The other outputs are baddata where they cannot be computed.
C-----------------------------------------------------------------------
      SUBROUTINE lc_dlc_test(Bm,stop_alt,ilost,Lm,Lstar,hmin,hlon)
      IMPLICIT NONE
      INCLUDE 'variables.inc'
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 ilost,ist
      REAL*8 Bm,stop_alt,Lm,Lstar,hmin,hlon
      REAL*8 K0,dK,Phi,h,hl,xL,lc_mcilwain
      INTEGER*4 k_ext,k_l,kint
      COMMON /magmod/k_ext,k_l,kint
      REAL*8 Bo,xc,yc,zc,ct,st,cp,sp
      COMMON /dipigrf/Bo,xc,yc,zc,ct,st,cp,sp
      REAL*8 pi,rad
      COMMON /rconst/rad,pi
C
      ilost = -1
      Lm = baddata
      Lstar = baddata
      hmin = baddata
      hlon = baddata
      IF (own_ok.EQ.0 .OR. own_ok1.EQ.0 .OR. own_ok2.EQ.0) RETURN
C mirrors below the traced part, hundreds of km under the surface
      IF (Bm.GE.MIN(own_f(own_j1),own_f(own_j2))) THEN
        ilost = 1
        RETURN
      ENDIF
      CALL lc_kint(own_f,own_j1,own_j2,own_h,Bm,K0,dK)
      xL = lc_mcilwain(K0/SQRT(Bm),Bm)
      IF (xL.GT.10.D0) RETURN
      CALL lc_shell(Bm,K0,1,1,stop_alt,Phi,h,hl,ist)
      IF (ist.EQ.1) RETURN
      ilost = 1
      IF (ist.EQ.2) RETURN
      IF (h.GE.stop_alt) ilost = 0
      Lm = xL
      Lstar = Phi
      IF (k_l.EQ.1) Lstar = 2.D0*pi*Bo/Phi
      hmin = h
      hlon = hl
      END
C
C-----------------------------------------------------------------------
C All pitch angles at one position. Outputs are preset to baddata.
C kbif=0: bifurcated shells, with a second well below Bm on the own line
C or on the drift shell, get no L*. kbif=1 keeps them: K0 is then summed
C over all wells of the own line, as on the drift shell lines
C (lc_solve), so the shell is the one of a particle that samples every
C branch. XJ and Lm stay those of the particle's own well.
C-----------------------------------------------------------------------
      SUBROUTINE lc_position(xGEO,nt,it,Nipa,alpha,kbif,Lm,Lstar,BLOCAL,
     & BMIN,XJ)
      IMPLICIT NONE
      INCLUDE 'variables.inc'
      INCLUDE 'lstar_cache.inc'
      INTEGER*4 nt,it,Nipa,kbif
      REAL*8 xGEO(3),alpha(Nipa),Lm(nt,Nipa),Lstar(nt,Nipa)
      REAL*8 BLOCAL(nt,Nipa),BMIN,XJ(nt,Nipa)
C
      INTEGER*4 nf,k,ks,id,ka,kb,kmin,ipa,ist,lc_wells
      REAL*8 B0,Bm,K0,dK,Phi,hm,hl,bnear,bfar,sa
      REAL*8 lc_parmin,lc_mcilwain
      INTEGER*4 k_ext,k_l,kint
      COMMON /magmod/k_ext,k_l,kint
      REAL*8 Bo,xc,yc,zc,ct,st,cp,sp
      COMMON /dipigrf/Bo,xc,yc,zc,ct,st,cp,sp
      REAL*8 pi,rad
      COMMON /rconst/rad,pi
C
C the particle's own line, traced once for all pitch angles
      CALL lc_own(xGEO)
      IF (own_ok.EQ.0) RETURN
      nf = own_nf
      ks = own_ks
      B0 = own_f(ks)
C id: direction of increasing B, where the near mirror point is
      id = 1
      IF (ks.EQ.nf) THEN
        id = -1
      ELSE IF (ks.GT.0) THEN
        IF (own_f(ks-1).GT.own_f(ks+1)) id = -1
      ENDIF
      bnear = own_bs
      bfar = own_bn
      IF (id.LT.0) THEN
        bnear = own_bn
        bfar = own_bs
      ENDIF
C
C minimum of the well the position belongs to
      kmin = ks
      k = ks-id
60    IF (k.GE.0 .AND. k.LE.nf) THEN
        IF (own_f(k).LE.B0) THEN
          IF (own_f(k).LT.own_f(kmin)) kmin = k
          k = k-id
          GOTO 60
        ENDIF
        BMIN = lc_parmin(own_f,kmin,nf)
      ENDIF
C
      DO ipa = 1,Nipa
        sa = SIN(alpha(ipa)*rad)
        IF (.NOT.(ABS(sa).GT.1.D-6)) GOTO 90
        Bm = B0
        IF (alpha(ipa).NE.90.D0) Bm = B0/(sa*sa)
        IF (Bm.GT.bnear .AND. alpha(ipa).NE.90.D0) GOTO 90
        IF (alpha(ipa).EQ.90.D0) BLOCAL(it,ipa) = Bm
C ka, kb: first samples above Bm on the near and on the far side
        ka = ks
70      ka = ka+id
        IF (ka.LT.0 .OR. ka.GT.nf) GOTO 90
        IF (own_f(ka).LE.Bm) GOTO 70
        BLOCAL(it,ipa) = Bm
        kb = ks
80      kb = kb-id
        IF (kb.LT.0 .OR. kb.GT.nf) GOTO 90
        IF (own_f(kb).LE.Bm) GOTO 80
C
        CALL lc_kint(own_f,MIN(ka,kb),MAX(ka,kb),own_h,Bm,K0,dK)
        XJ(it,ipa) = K0/SQRT(Bm)
        Lm(it,ipa) = lc_mcilwain(XJ(it,ipa),Bm)
        IF (Bm.GT.bfar) Lm(it,ipa) = -Lm(it,ipa)
C
        IF (k_l.NE.1 .AND. k_l.NE.2) GOTO 90
        IF (ABS(Lm(it,ipa)).GT.10.D0) GOTO 90
        IF (own_ok1.EQ.0 .OR. own_ok2.EQ.0) GOTO 90
C the far mirror point is below r=1: lost (Lm is negative)
        IF (Bm.GT.bfar) GOTO 90
C every well counts, as on the drift shell lines (lc_solve); the same
C as the own well if there is only one
        IF (kbif.EQ.1) THEN
          CALL lc_kint(own_f,own_j1,own_j2,own_h,Bm,K0,dK)
C a second well below Bm on the own line: bifurcated
        ELSE IF (lc_wells(own_f(own_j1),own_j2-own_j1,
     &      MAX(MIN(ka,kb)-own_j1,0),
     &      MIN(MAX(ka,kb),own_j2)-own_j1,Bm).EQ.1) THEN
          GOTO 90
        ENDIF
        CALL lc_shell(Bm,K0,0,kbif,0.D0,Phi,hm,hl,ist)
        IF (ist.NE.0) GOTO 90
        Lstar(it,ipa) = Phi
        IF (k_l.EQ.1) Lstar(it,ipa) = 2.D0*pi*Bo/Phi
90      CONTINUE
      ENDDO
      END
