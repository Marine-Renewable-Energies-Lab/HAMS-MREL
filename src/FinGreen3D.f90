      MODULE FinGreen3D_Open

      USE FinGrnExtSubs
      USE FastK01, ONLY: FAST_K01                                              ! K0, K1 of the evanescent terms, in place of IK01A
      USE INFG3D_Open, ONLY: INFGREEN3D

      IMPLICIT NONE

      ! ..... Public Subroutines ...................................................................................................

      PUBLIC :: FINGREEN3D

      ! Deep-water switch (Deep_water_switch in ControlFile.in; 0 = off). At a finite, non-zero frequency with
      ! nu*h >= DEEP_NUH, FINGREEN3D returns the deep-water Green function (INFGREEN3D) instead of the finite-depth
      ! series. The wave number of the incident wave and the rest of the solution stay those of finite depth.
      ! Measured on the OC3 spar (draft 120 m, h = 320 m): the effect of the bottom on a row of the influence matrix
      ! stays at 0.1-0.4% from nu*h = 5 up, so the switch trades that change for the cost of the series.
      REAL*8,PUBLIC,SAVE:: DEEP_NUH=0.D0

      ! Limit of nu*h for LINTON, shared by the ladders of FINGREEN3D_R and FIELD_SERIES, see FINGREEN3D_R
      REAL*8,PARAMETER,PRIVATE:: VHLIN=50.D0

      ! Per-thread caches of EIGENE_DIRECT (December 2026): PM(I) of each root, which depends only on the roots and h
      ! (one frequency), and COS, SIN(KM*(ZP+H)) of the point ZP, which the hull loops (CALGREEN) hold fixed over the
      ! inner loop. Filled as the series reaches further roots; the values are those computed in place before.
      ! Keyed on NK, H and three roots, and for the cosines on ZP too.
      REAL*8,ALLOCATABLE,PRIVATE,SAVE:: ED_PM(:),ED_CP(:),ED_SP(:)
      REAL*8,PRIVATE,SAVE:: ED_KEY(4)=0.D0,ED_ZP=0.D0
      INTEGER,PRIVATE,SAVE:: ED_NK=-1,ED_NPM=0,ED_NCP=0,ED_NSP=0
!$OMP THREADPRIVATE(ED_PM,ED_CP,ED_SP,ED_KEY,ED_ZP,ED_NK,ED_NPM,ED_NCP,ED_NSP)
   
      CONTAINS
! ==================================================================================
! 
!     Purpose: This program computes the three-dimensional free-surface
!             Green function for finite depth and the derivatives of it
! 
!             Code Original Author: Yingyi Liu       created on  2013.09.07    
! 
!  License:
! 
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
!
!  Modified on:
! 
!    July 21, 2016
! 
!  Reference:
! 
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
! 
!         Remark:    The Green function can be decomposed into following form,        
!                    where the rankine part can be evaluated separately
!                    based on the method of Hess and Smith (1964) or Newman (1986)             
!                    in constant panel method due to its high singularity
!                   
!                             G= 1/r+1/r'+Gw,
!                    where                                             
!                            r:  dsqrt((x-x')^2+(y-y')^2+(z-z')^2);                  
!                            r': dsqrt((x-x')^2+(y-y')^2+(z+z')^2).
!  Parameters:
!       Input:      RR  --- horizontal distance between the field and the source point
!                   XP  --- x', first coordinate of the source point
!                   YF  --- y,  second coordinate of the field point
!                   YP  --- y', second coordinate of the source point
!                   ZF  --- z,  vertical coordinate of the field point
!                   ZP  --- z', vertical coordinate of the source point
!                    V  --- wave number in deep water,i.e., w^2/g 
!                  WVN  --- the first elememnt is the positive root of the dispersion                        
!                        equation V = k*tanh(k*h), the rest elements are the real
!                        roots of the equation um*tahn(um*h)= -V
!                        (w:circular frequency,g:gravity acceleration) 
!                   NK  --- number of elements in the array WVN
!                   H   --- water depth (h>0)
!                   TAG --- a flag to exclude the Rankine terms or not
!                           TAG=1, 1/r+1/r1 is excluded; 
!                           TAG=2, 1/r is excluded; 
!                           TAG=3, nothing excluded.
! 
!       Output:    GRN(1)  --- value of Green's function
!                  GRN(2)  --- derivative of Green's function with respect to R
!                  GRN(3)  --- derivative of Green's function with respect to z
!
!  Contributors list:
!         Yingyi Liu
!
! ==================================================================================
!!-------------------------------------------------------------------------------!!
!                      Level-1 (Top-level) driver subroutine                      !
!!-------------------------------------------------------------------------------!!

      SUBROUTINE FINGREEN3D(XF,XP,YF,YP,ZF,ZP,V,WVN,NK,H,GRN,FLAG,RR_DECIDE,FIELD,FIELD_DIPOLE,GRNP,FLAGP)

! The finite-depth Green function (FINGREEN3D_SERIES), or, with the deep-water switch on (DEEP_NUH > 0) at a finite,
! non-zero frequency with nu*h >= DEEP_NUH, the deep-water one (INFGREEN3D), which returns GRN in the same form. The
! switch sits in this wrapper, and the series routine is kept out of line (NOINLINE), so that the series routine is
! compiled exactly as before: with the switch off, the results stay bit-identical (inlined, its round-off moved by
! about 1e-12 relative).
      INTEGER,INTENT(IN):: NK,FLAG
      REAL*8,INTENT(IN):: XF,XP,YF,YP,ZF,ZP,V,WVN(1:NK),H
      COMPLEX*16,INTENT(OUT):: GRN(4)
      REAL*8,INTENT(IN),OPTIONAL:: RR_DECIDE
      LOGICAL,INTENT(IN),OPTIONAL:: FIELD,FIELD_DIPOLE
      COMPLEX*16,INTENT(OUT),OPTIONAL:: GRNP(4)
      INTEGER,INTENT(IN),OPTIONAL:: FLAGP
      INTEGER FLAGB

        IF (DEEP_NUH.GT.0.D0.AND.ABS(V).GE.1.E-8.AND.ABS(V+1.D0).GE.1.E-8.AND.V*H.GE.DEEP_NUH) THEN
          CALL INFGREEN3D(XF,XP,YF,YP,ZF,ZP,V,GRN,FLAG)
          IF (PRESENT(GRNP)) THEN
            FLAGB=FLAG
            IF (PRESENT(FLAGP)) FLAGB=FLAGP
            CALL INFGREEN3D(XP,XF,YP,YF,ZP,ZF,V,GRNP,FLAGB)
          ENDIF
        ELSE
          CALL FINGREEN3D_SERIES(XF,XP,YF,YP,ZF,ZP,V,WVN,NK,H,GRN,FLAG,RR_DECIDE,FIELD,FIELD_DIPOLE,GRNP,FLAGP)
        ENDIF

      END SUBROUTINE FINGREEN3D

      SUBROUTINE FINGREEN3D_SERIES(XF,XP,YF,YP,ZF,ZP,V,WVN,NK,H,GRN,FLAG,RR_DECIDE,FIELD,FIELD_DIPOLE,GRNP,FLAGP)
!DIR$ ATTRIBUTES NOINLINE :: FINGREEN3D_SERIES

      INTEGER,INTENT(IN):: NK,FLAG
      REAL*8,INTENT(IN),OPTIONAL:: RR_DECIDE                       ! Horizontal distance at which the series is chosen, see FINGREEN3D_R
      LOGICAL,INTENT(IN),OPTIONAL:: FIELD                          ! Field points of a difference stencil, see FINGREEN3D_R
      LOGICAL,INTENT(IN),OPTIONAL:: FIELD_DIPOLE                   ! With FIELD: the field ladder of the dipole kernel (first order), see FINGREEN3D_R
      REAL*8 R,R1,RR,XPQ,YPQ,ZPQ
      REAL*8,INTENT(IN):: XF,XP,YF,YP,ZF,ZP,V,WVN(1:NK),H
      COMPLEX*16,INTENT(OUT):: GRN(4)
      ! GRNP: the result of the reciprocal call, FINGREEN3D(XP,XF,YP,YF,ZP,ZF,...) with the same FLAG, from the same
      ! series evaluation (see LINTON and EIGENE_DIRECT). Only for 0 < V (finite frequency); the pair costs about one call.
      COMPLEX*16,INTENT(OUT),OPTIONAL:: GRNP(4)
      INTEGER,INTENT(IN),OPTIONAL:: FLAGP                          ! FLAG of the reciprocal call, FLAG if absent
      INTEGER FLAGB
      COMPLEX*16 FG(3),FGP(3)
         
! Initialize parameters based on the inputs
!     
        XPQ=XF-XP
        YPQ=YF-YP
        ZPQ=ZF+ZP

        RR  =SQRT(XPQ**2+YPQ**2)        
        R =SQRT(RR**2+(ZP-ZF)**2)
        R1 =SQRT(RR**2+ZPQ*ZPQ)
        GRN(:)=CMPLX(0.D0,0.D0)

        IF (ABS(V).LT.1.E-8) THEN                                  ! This is for 0 incident wave frequency

          GOTO 100

        ELSEIF (ABS(V+1.D0).LT.1.E-8) THEN                         ! This is for infinite incident wave frequency
            
          GOTO 200

        ELSE


          IF (PRESENT(GRNP)) THEN
            FLAGB=FLAG
            IF (PRESENT(FLAGP)) FLAGB=FLAGP
            CALL FINGREEN3D_R(RR,ZF,ZP,V,WVN,NK,H,FG,FLAG,RR_DECIDE,FIELD,FIELD_DIPOLE,FGP)
            ! FINGREEN3D_R adds no Rankine terms for FLAG 0 and 1 (its TAG 1 and 0 add nothing), so FGP holds for FLAGB too
            ! The reciprocal call has XF-XP, YF-YP of the other sign, ZF+ZP and the distances unchanged.
            GRNP(:)=CMPLX(0.D0,0.D0)
            IF(RR.GT.1.E-6) THEN
            GRNP(2)=FGP(2)*(-XPQ)/RR
            GRNP(3)=FGP(2)*(-YPQ)/RR
            ENDIF
            GRNP(1)=FGP(1)
            GRNP(4)=FGP(3)
            IF (FLAGB.EQ.1) THEN
            GRNP(1)=GRNP(1)+1.D0/R1
            GRNP(2)=GRNP(2)-(-XPQ)/R1**3
            GRNP(3)=GRNP(3)-(-YPQ)/R1**3
            GRNP(4)=GRNP(4)-ZPQ/R1**3
            ELSE
            GRNP(1)=GRNP(1)+(1.D0/R1+1.D0/R)
            GRNP(2)=GRNP(2)-((-XPQ)/R1**3+(-XPQ)/R**3)
            GRNP(3)=GRNP(3)-((-YPQ)/R1**3+(-YPQ)/R**3)
            GRNP(4)=GRNP(4)-(ZPQ/R1**3+(ZP-ZF)/R**3)
            ENDIF
          ELSE
            CALL FINGREEN3D_R(RR,ZF,ZP,V,WVN,NK,H,FG,FLAG,RR_DECIDE,FIELD,FIELD_DIPOLE)
          ENDIF
          
          IF(RR.GT.1.E-6) THEN
          GRN(2)=FG(2)*XPQ/RR
          GRN(3)=FG(2)*YPQ/RR
          ELSE
          GRN(2)=CMPLX(0.D0,0.D0)
          GRN(3)=CMPLX(0.D0,0.D0)
          ENDIF
        
          GRN(1)=FG(1)
          GRN(4)=FG(3)
          GOTO 100

        ENDIF
        
100     IF (FLAG.EQ.1) THEN
        GRN(1)=GRN(1)+1.D0/R1
        GRN(2)=GRN(2)-XPQ/R1**3
        GRN(3)=GRN(3)-YPQ/R1**3
        GRN(4)=GRN(4)-ZPQ/R1**3
        ELSE
        GRN(1)=GRN(1)+(1.D0/R1+1.D0/R)
        GRN(2)=GRN(2)-(XPQ/R1**3+XPQ/R**3)
        GRN(3)=GRN(3)-(YPQ/R1**3+YPQ/R**3)
        GRN(4)=GRN(4)-(ZPQ/R1**3+(ZF-ZP)/R**3)
        ENDIF
     
        GOTO 300
     
200     IF (FLAG.EQ.1) THEN
        GRN(1)=GRN(1)-1.D0/R1
        GRN(2)=GRN(2)+XPQ/R1**3
        GRN(3)=GRN(3)+YPQ/R1**3
        GRN(4)=GRN(4)+ZPQ/R1**3
        ELSE
        GRN(1)=GRN(1)+(-1.D0/R1+1.D0/R)
        GRN(2)=GRN(2)+(XPQ/R1**3-XPQ/R**3)
        GRN(3)=GRN(3)+(YPQ/R1**3-YPQ/R**3)
        GRN(4)=GRN(4)+(ZPQ/R1**3-(ZF-ZP)/R**3)
        ENDIF 


300     CONTINUE
        RETURN
        END SUBROUTINE FINGREEN3D_SERIES
!!-------------------------------------------------------------------------------!!
!                      Level-1 (Top-level) driver subroutine                      !
!!-------------------------------------------------------------------------------!!

      SUBROUTINE FINGREEN3D_R(RR,ZF,ZP,V,WVN,NK,H,GRN,TAG,RR_DECIDE,FIELD,FIELD_DIPOLE,GRNP)

        IMPLICIT NONE
        INTEGER TAG,NK
        REAL*8,INTENT(IN),OPTIONAL:: RR_DECIDE
        LOGICAL,INTENT(IN),OPTIONAL:: FIELD,FIELD_DIPOLE
        REAL*8 R,R1,RR,ZPQ,PI4,RHP,WK
        REAL*8,INTENT(IN)::ZF,ZP,V,WVN(1:NK),H
        COMPLEX*16,INTENT(OUT):: GRN(3)
        COMPLEX*16,INTENT(OUT),OPTIONAL:: GRNP(3)              ! the result of FINGREEN3D_R(RR,ZP,ZF,...), same TAG
        COMPLEX*16 FG(3),FGP(3)

        DATA  PI4 /12.56637061435917D0/
         
! Initialize parameters based on the inputs
!     
        ZPQ=ZF+ZP

        R =DSQRT(RR**2+(ZP-ZF)**2)                                               ! Distance between the source point and field point
        R1 =DSQRT(RR**2+ZPQ*ZPQ)                                                 ! Distance between the field point and the image of the source point w.r.t the free surface
        WK=WVN(1)                                                                ! Definition given at the beginning
        
! Choose an appropriate method to calculate the Green function
! based on the value of RHP (R/h)                                                                   ! This is the domain decomposition
!  
        RHP=DABS(RR/H)                                                           ! RR - Horizontal distance between the source point and the field point, H - Depth
! The series do not agree exactly at the switches below. RR_DECIDE, if present, sets the choice, so that the points of a
! difference stencil all take the series of its centre: the series is still evaluated at RR.
        IF (PRESENT(RR_DECIDE)) RHP=DABS(RR_DECIDE/H)
! One series choice for every caller (FIELD_SERIES: LINTON below R/h = 0.03, EIGENE_DIRECT above). The hull matrix
! (FIELD absent) and the dipole kernel used a ladder with PIDCOCK, EIGENE and EIGEN until December 2026, which a
! comparison with the eigenfunction series summed to convergence showed to be wrong in three ranges, for G, dG/dR and
! dG/dz alike (h = 200 m, six source-field depth pairs down to z = -0.98 h): PIDCOCK above nu*h = 50 below R/h of about
! 0.01 (errors of 1e-3 up to 100 times the largest value of the component), EIGENE just above R/h = 0.05 with both
! points near the bottom (up to 1e-2) and EIGEN from R/h = 0.5 with its absolute stop of 1e-6 (up to 0.16 at nu*h =
! 1.5). FIELD_SERIES is within 1.1e-7 of that sum over the same grid, nu*h = 0.02 to 100 (validation-runs/green-speed,
! gdump.f90 and gref.py). FIELD and FIELD_DIPOLE are kept in the interface and no longer change the choice.
        IF (PRESENT(GRNP)) THEN
          CALL FIELD_SERIES(RR,RHP,ZF,ZP,V,WK,WVN,NK,H,FG,FGP)
          GRNP(:)=DCMPLX(0.D0,0.D0)
          IF(RR.NE.0.0D0) GRNP(2)=FGP(2)
          GRNP(1)=FGP(1)
          GRNP(3)=FGP(3)
          IF (TAG.EQ.2) THEN
          GRNP(1)=GRNP(1)+1.D0/R1
          GRNP(2)=GRNP(2)-RR/R1**3
          GRNP(3)=GRNP(3)-ZPQ/R1**3
          ELSEIF (TAG.EQ.3) THEN
          GRNP(1)=GRNP(1)+(1.D0/R1+1.D0/R)
          GRNP(2)=GRNP(2)-(RR/R1**3+RR/R**3)
          GRNP(3)=GRNP(3)-(ZPQ/R1**3+(ZP-ZF)/R**3)
          ENDIF
        ELSE
          CALL FIELD_SERIES(RR,RHP,ZF,ZP,V,WK,WVN,NK,H,FG)
        ENDIF
        
! Post-process the Green function's value
! if R=0, the value of its derivative with respect to R should be zero
!  
        GRN(:)=DCMPLX(0.D0,0.D0)
        
        IF(RR.NE.0.0D0) THEN
        GRN(2)=FG(2)
        ELSE
        GRN(2)=DCMPLX(0.D0,0.D0)
        ENDIF
        
        GRN(1)=FG(1)
        GRN(3)=FG(3)
        
! Determine whether to exclude the singular terms or not
! this depends on the descritization scheme used in the numerical method
! choose TAG=2 or 3 if you use constant panel method 
! choose TAG=1 if you use higher-order boundary element method                                      ! Implementation of higher order boundary element method is also possible here
!  
        IF (TAG.EQ.1) THEN        
        CONTINUE
        ELSEIF (TAG.EQ.2) THEN
        GRN(1)=GRN(1)+1.D0/R1
        GRN(2)=GRN(2)-RR/R1**3
        GRN(3)=GRN(3)-ZPQ/R1**3
        ELSEIF (TAG.EQ.3) THEN
        GRN(1)=GRN(1)+(1.D0/R1+1.D0/R)
        GRN(2)=GRN(2)-(RR/R1**3+RR/R**3)
        GRN(3)=GRN(3)-(ZPQ/R1**3+(ZF-ZP)/R**3)
        ENDIF


        RETURN
        END SUBROUTINE FINGREEN3D_R

!!-------------------------------------------------------------------------------!!
!       The series choice of FINGREEN3D_R with FIELD                              !
!!-------------------------------------------------------------------------------!!
! As the ladder of FINGREEN3D_R, but with no Limes: Limes returns isolated outliers, which a difference stencil takes
! over 2*delta. EIGENE_DIRECT replaces EIGENE. LINTON also takes R/h from 0.02 to 0.03 when nu*h <= VHLIN, in place of
! PIDCOCK: a direct PIDCOCK sum of 199 roots is 6.4e-4 off a direct sum of the series in dG/dR at R/h = 0.02 and
! nu*h = 25, against at most 6.5e-7 for LINTON on [0.02, 0.05] up to nu*h = 25 (measured, probe against
! direct_sum_green of the tests). For nu*h from 25 to 50 LINTON is less accurate there: 1.8e-3 in dG/dR at
! nu*h = 49.9, against 1.4e-3 for the direct PIDCOCK sum, and the same as LINTON below R/h = 0.02 (measured the
! same way). Above nu*h = 50 a direct PIDCOCK sum is no option either: at nu*h = 62 it is off by up to
! 1e5 in dG/dR at R/h = 0.0006, and LINTON with 20 terms by 0.1 (measured the same way).
! From R/h = 0.03 to 0.05 (nu*h <= VHLIN) EIGENE_DIRECT takes over from LINTON: over its 200 roots it is within 5.5e-5
! (dG/dR*h^2) and 2.6e-5 (dG/dz*h^2) of the direct sum there, against 5.5e-4 and 1.1e-3 for LINTON, and on one thread it
! costs 42-65 us a call against 77-124 us (measured, probe and timing of validation-runs/fs-speedups/linton_band). Below
! R/h = 0.03 the 200 roots are too few (5e-2 in dG/dR at 0.02), so LINTON stays.
! Above nu*h = 50 PIDCOCK with Limes did not converge (its ~100 terms fall only once m*pi >> sqrt(nu*h)): 1e4 to 1e6 off
! in dG/dz*h^2 at R/h <= 0.005. LINTON with 40 evanescent terms in place of 20 (its Ewald parameter clamped, see LINTON)
! is within 1e-3 to 5e-3 of the direct sum up to nu*h = 100, as LINTON below nu*h = 50; with 20 terms it fails from
! nu*h of about 62. Above nu*h of about 100 no tested series converges (LINTON with clamps 5 to 8 and up to 160 terms;
! EIGENE_DIRECT below R/h = 0.01), so the callers warn there. From R/h = 0.03 EIGENE_DIRECT is used at every nu*h,
! and from R/h = 0.5 too in place of EIGEN, whose stop is absolute (1e-6 in metres): EIGEN was 2e-3, 3e-2 and 2e-1 off
! in dG/dz*h^2 at h = 10, 100, 1000 m, EIGENE_DIRECT 2e-9 (measured, probes of validation-runs/fs-speedups/linton_band).
! PIDCOCK, EIGENE and EIGEN are no longer called by FINGREEN3D_R (December 2026); they stay for the tests.
! RHP is the R/h of the choice (RR_DECIDE or RR), RR the distance at which the series is evaluated.

      SUBROUTINE FIELD_SERIES(RR,RHP,ZF,ZP,V,WK,WVN,NK,H,FG,FGP)
!DIR$ ATTRIBUTES NOINLINE :: FIELD_SERIES

        IMPLICIT NONE
        INTEGER,INTENT(IN):: NK
        REAL*8,INTENT(IN):: RR,RHP,ZF,ZP,V,WK,WVN(1:NK),H
        COMPLEX*16,INTENT(OUT):: FG(3)
        COMPLEX*16,INTENT(OUT),OPTIONAL:: FGP(3)                ! the series with ZF and ZP swapped
        REAL*8,PARAMETER:: RLIN_FIELD=0.03D0
        INTEGER,PARAMETER:: NT_HIGH_NUH=40

        IF (RHP.LT.RLIN_FIELD.AND.V*H.LE.VHLIN) THEN
          CALL LINTON_SCALED(RR,ZF,ZP,V,WVN,NK,H,FG,GRNP=FGP)
        ELSEIF (RHP.LT.RLIN_FIELD) THEN
          CALL LINTON_SCALED(RR,ZF,ZP,V,WVN,NK,H,FG,NTERM=NT_HIGH_NUH,GRNP=FGP)
        ELSE
          CALL EIGENE_DIRECT(RR,ZF,ZP,WK,WVN,NK,H,FG,GRNP=FGP)
        ENDIF

      END SUBROUTINE FIELD_SERIES


!!-------------------------------------------------------------------------------!!
!       LINTON run in units of the depth                                          !
!!-------------------------------------------------------------------------------!!
! The tolerances in LINTON (EPS = 1E-6 in its series, AQUADF and AQUAD) are absolute,
! so in metres its errors in G*h grow with h: up to 1 at h = 1000, against 3e-5 at h = 10.
! Run in units of h (h = 1, lengths over h, nu*h, k*h) and scaled back, G*h, dG/dR*h^2 and
! dG/dz*h^2 are the same at every depth, within 3e-5, 4e-4 and 1.1e-3 of a direct sum of
! the eigenfunction series up to nu*h = 50.

      SUBROUTINE LINTON_SCALED(RR,ZF,ZP,V,WVN,NK,H,GRN,NTERM,GRNP)

        IMPLICIT NONE
        INTEGER,INTENT(IN):: NK
        REAL*8,INTENT(IN):: RR,ZF,ZP,V,WVN(NK),H
        COMPLEX*16,INTENT(OUT):: GRN(3)
        INTEGER,INTENT(IN),OPTIONAL:: NTERM
        COMPLEX*16,INTENT(OUT),OPTIONAL:: GRNP(3)               ! ZF and ZP swapped, see LINTON
        REAL*8 WVNH(NK)

        WVNH=WVN*H
        CALL LINTON(RR/H,ZF/H,ZP/H,V*H,WVNH(1),WVNH,NK,1.D0,GRN,NTERM,GRNP)
        GRN(1)=GRN(1)/H
        GRN(2)=GRN(2)/H**2
        GRN(3)=GRN(3)/H**2
        IF (PRESENT(GRNP)) THEN
          GRNP(1)=GRNP(1)/H
          GRNP(2)=GRNP(2)/H**2
          GRNP(3)=GRNP(3)/H**2
        ENDIF

      END SUBROUTINE LINTON_SCALED

!!-------------------------------------------------------------------------------!!
!                Belows are Level-2 (intermediate-level) subroutines              !
!!-------------------------------------------------------------------------------!!

! ==================================================================================
!       Purpose: This program computes Green function and its derivatives 
!                using series expansion, without epsilon algorithm, in the region 
!                R/H.GT.0.5. The terms needed is 2~10 to 10^-6 accuracy, 
!                with a maximum number of term 10.
! 
!  License:
! 
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
!
!  Code Original Author:
! 
!    Yingyi Liu on Sept 7, 2013
! 
!  Modified on:
! 
!    July 21, 2016
! 
!  Reference:
! 
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
! 
!  Parameters:
!       Input:   R --- horizontal distance of the source point and the field point
!                ZF,ZP --- Z coordinates of the source point and the field point
!                V --- wave number in deep water , i.e., V= w^2/g
!                WK --- positive root of the dispersion equation k*tahn(k*h)= V
!                WVN --- The first elememnt is WK, the rest elements are
!                        the real roots of the equation um*tahn(um*h)= -V
!                NK --- number of elements in the array WVN
!                H --- water depth (h>0)
!       Output:  GRN --- Green function value and its derivatives
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!.
! ==================================================================================
       
        SUBROUTINE EIGEN(R,ZF,ZP,WK,WVN,NK,H,GRN)

         IMPLICIT  NONE

         INTEGER I,NK,NT
         REAL*8 J0,J1,Y0,Y1,K0,K1
         REAL*8 PI,KM,PM,RM(3)
         REAL*8 SR,SR1,DSRR,DSRZ,DSR1R,DSR1Z
         REAL*8 ZFH,ZPH,TWOKMH,KZF,KZP,CKZF,CKZP,SKZF        ! Phase 3.7: pre-computed CSEs.
         REAL*8,INTENT(IN)::R,ZF,ZP,H,WK,WVN(1:NK)

         COMPLEX*16,INTENT(OUT):: GRN(3)
         COMPLEX*16 CI,P0,DP0
         REAL*8 P0R,DP0R

         DATA  PI,CI/3.141592653589793d0,(0.D0,1.0D0)/

! initialize some important parameters
!
         NT=10
         ZFH = ZF + H                                       ! Loop-invariant — used inside the I loop.
         ZPH = ZP + H

         CALL WAVE_DEPTH_FACTORS(WK,H,ZF,ZP,P0R,DP0R)
         P0=P0R
         DP0=DP0R

! calculate the imaginary part of the Green function
!
         CALL JY01B(WK*R,J0,J1,Y0,Y1)

         GRN(1)=P0*(CI*J0-Y0)
         GRN(2)=-WK*P0*(CI*J1-Y1)
         GRN(3)=WK*DP0*(CI*J0-Y0)

! calculate the real part of the Green function
! the trunction terms number depends on the value of RHP
!
         DO I=2,NT

         KM=WVN(I)
         TWOKMH = 2.D0*KM*H

         PM = 4.D0/(1.D0+DSIN(TWOKMH)/TWOKMH)/H

         CALL FAST_K01(KM*R,K0,K1)

         KZF = KM*ZFH
         KZP = KM*ZPH
         CKZF = DCOS(KZF)
         CKZP = DCOS(KZP)
         SKZF = DSIN(KZF)

         RM(1) = PM*K0*CKZF*CKZP
         RM(2) = -PM*KM*K1*CKZF*CKZP
         RM(3) = -PM*KM*K0*SKZF*CKZP

         GRN(1)= GRN(1)+RM(1)
         GRN(2)= GRN(2)+RM(2)
         GRN(3)= GRN(3)+RM(3)

         IF (DABS(RM(1)).LT.1.E-6.AND.DABS(RM(2)).LT.1.E-6.AND.DABS(RM(3)).LT.1.E-6) THEN
          EXIT
         ENDIF

         ENDDO
            
! exclude the singular terms for the purpose of analytical integration over panels
! 
         SR=DSQRT(R**2+(ZF-ZP)**2)
         SR1=DSQRT(R**2+(ZF+ZP)**2)
         
         DSRR=R/SR
         DSRZ=(ZF-ZP)/SR
         DSR1R=R/SR1
         DSR1Z=(ZF+ZP)/SR1
                   
         GRN(1)=GRN(1)-(1.D0/SR+1.D0/SR1)
         GRN(2)=GRN(2)+(DSRR/SR**2+DSR1R/SR1**2)
         GRN(3)=GRN(3)+(DSRZ/SR**2+DSR1Z/SR1**2)

        RETURN
        END SUBROUTINE EIGEN

! ==================================================================================
!       Purpose: This program computes Green function and its derivatives 
!                using series expansion, with epsilon algorithm, in the region 
!                R/H.GE.0.05 and R/H.LT.0.5. The terms needed is 10~80 to  
!                10^-5 accuracy, with a maximum number of term 80.
!
!  License:
!
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
! 
!  Code Original Author:
! 
!    Yingyi Liu on Sept 7, 2013
! 
!  Modified on:
! 
!    July 21, 2016
! 
!  Reference:
! 
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!  Parameters:
!       Input:   R --- Horizontal distance of the source point and the field point
!                ZF,ZP --- Z coordinates of the source point and the field point
!                V --- wave number in deep water , i.e., V= w^2/g
!                WK --- positive root of the dispersion equation k*tahn(k*h)= V
!                WVN --- The first elememnt is WK, the rest elements are
!                        the real roots of the equation um*tahn(um*h)= -V
!                NK --- number of elements in the array WVN
!                H --- water depth (h>0)
!       Output:  GRN --- Green function value and its derivatives
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ==================================================================================

        SUBROUTINE EIGENE(R,ZF,ZP,WK,WVN,NK,H,GRN)

         IMPLICIT  NONE

         INTEGER I,NK,NT,I_PADE,K_PADE
         REAL*8 J0,J1,Y0,Y1,K0,K1
         REAL*8 PI,KM,PM,RM(3),RL(3),ERR,RHP
         REAL*8 SR,SR1,DSRR,DSRZ,DSR1R,DSR1Z
         REAL*8 G(0:NK-1),GR(0:NK-1),GZ(0:NK-1)
         REAL*8 ZFH,ZPH,TWOKMH,KZF,KZP,CKZF,CKZP,SKZF        ! Phase 3.7: pre-computed CSEs.
         REAL*8,INTENT(IN)::R,ZF,ZP,H,WK,WVN(1:NK)

         COMPLEX*16,INTENT(OUT):: GRN(3)
         COMPLEX*16 CI,P0,DP0
         REAL*8 P0R,DP0R

         DATA  PI,CI/3.141592653589793d0,(0.D0,1.0D0)/

! initialize some important parameters
!
         RHP=DABS(R/H)
         NT=INT(-88.89*RHP+54.45)
         ZFH = ZF + H                                       ! Loop-invariant — used inside the I loop.
         ZPH = ZP + H

         CALL WAVE_DEPTH_FACTORS(WK,H,ZF,ZP,P0R,DP0R)
         P0=P0R
         DP0=DP0R

! calculate the imaginary part of the Green function
!
         CALL JY01B(WK*R,J0,J1,Y0,Y1)

         GRN(1)=P0*(CI*J0-Y0)
         GRN(2)=-WK*P0*(CI*J1-Y1)
         GRN(3)=WK*DP0*(CI*J0-Y0)

! calculate the real part of the Green function
! the trunction terms number depends on the value of RHP
!
         G(0)= 0.D0
         GR(0)= 0.D0
         GZ(0)= 0.D0

         DO I=2,NT

         KM=WVN(I)
         TWOKMH = 2.D0*KM*H

         PM = 4.D0/(1.D0+DSIN(TWOKMH)/TWOKMH)/H

         CALL FAST_K01(KM*R,K0,K1)

         KZF = KM*ZFH
         KZP = KM*ZPH
         CKZF = DCOS(KZF)
         CKZP = DCOS(KZP)
         SKZF = DSIN(KZF)

         RM(1) = PM*K0*CKZF*CKZP
         RM(2) = -PM*KM*K1*CKZF*CKZP
         RM(3) = -PM*KM*K0*SKZF*CKZP

         G(I-1)= G(I-2)+RM(1)
         GR(I-1)= GR(I-2)+RM(2)
         GZ(I-1)= GZ(I-2)+RM(3)

         ENDDO
         
! call the epsilon algorithm to approximate the limit of the infinite series
! 
         CALL Limes (NT-1,G(0:NT-1),RL(1),I_PADE,K_PADE,ERR)
         CALL Limes (NT-1,GR(0:NT-1),RL(2),I_PADE,K_PADE,ERR)
         CALL Limes (NT-1,GZ(0:NT-1),RL(3),I_PADE,K_PADE,ERR)
         
         GRN(1)= GRN(1)+RL(1)
         GRN(2)= GRN(2)+RL(2)
         GRN(3)= GRN(3)+RL(3)
            
! exclude the singular terms for the purpose of analytical integration over panels
!  
         SR=DSQRT(R**2+(ZF-ZP)**2)
         SR1=DSQRT(R**2+(ZF+ZP)**2)
         
         DSRR=R/SR
         DSRZ=(ZF-ZP)/SR
         DSR1R=R/SR1
         DSR1Z=(ZF+ZP)/SR1
                   
         GRN(1)=GRN(1)-(1.D0/SR+1.D0/SR1)
         GRN(2)=GRN(2)+(DSRR/SR**2+DSR1R/SR1**2)
         GRN(3)=GRN(3)+(DSRZ/SR**2+DSR1Z/SR1**2)

        RETURN
        END SUBROUTINE EIGENE

! ==================================================================================
!       EIGENE without the epsilon algorithm, for FIELD (FINGREEN3D_R). Limes returns
!       isolated outliers, which a difference stencil takes over 2*delta, so the
!       evanescent series is summed directly, over at most NK roots. It stops once the
!       bound of every term (PM*K0 or PM*KM*K1, the cosines left out) is below TOL of
!       its partial sum. Otherwise the same as EIGENE.
!       TOL = 1e-8 (1e-12 before): against a direct sum of the series, at most 2e-8, 5.6e-5
!       and 2.3e-5 of the row maximum in G, dG/dR and dG/dz (largest at R/h = 0.05, where the
!       terms fall slowly), below the 5.5e-4 of LINTON just under R/h = 0.05; 16 % fewer
!       terms than 1e-12 (test_fingreen3d, field_eigene_matches_direct_sum).
! ==================================================================================

        SUBROUTINE EIGENE_DIRECT(R,ZF,ZP,WK,WVN,NK,H,GRN,STOP_TOL,GRNP)

         IMPLICIT  NONE

         INTEGER I,NK
         REAL*8 J0,J1,Y0,Y1,K0,K1
         REAL*8 PI,KM,PM,SG,SGR,SGZ,SGB,SGRB,SGZB
         REAL*8 SR,SR1,DSRR,DSRZ,DSR1R,DSR1Z
         REAL*8 ZFH,ZPH,TWOKMH,CKZF,CKZP,SKZF,SKZP
         REAL*8,INTENT(IN)::R,ZF,ZP,H,WK,WVN(1:NK)
         REAL*8,INTENT(IN),OPTIONAL:: STOP_TOL     ! TOL in place of 1e-8
         REAL*8 TOL
         LOGICAL RECIP,DONEA,DONEB

         COMPLEX*16,INTENT(OUT):: GRN(3)
         ! GRNP: the result of EIGENE_DIRECT(R,ZP,ZF,...), for the reciprocal panel pair, with its own sums (products
         ! in the order of that call) and its own stop test
         COMPLEX*16,INTENT(OUT),OPTIONAL:: GRNP(3)
         COMPLEX*16 CI,P0,DP0,NM0,P0P,DP0P

         DATA  PI,CI/3.141592653589793d0,(0.D0,1.0D0)/

         TOL=1.D-8
         IF (PRESENT(STOP_TOL)) TOL=STOP_TOL
         RECIP=PRESENT(GRNP)
         ZFH = ZF + H
         ZPH = ZP + H

! the caches of PM and of the cosines at ZP (see the module header)
         IF (NK.NE.ED_NK.OR.H.NE.ED_KEY(1).OR.WVN(1).NE.ED_KEY(2).OR.WVN(MIN(2,NK)).NE.ED_KEY(3)   &
             .OR.WVN(NK).NE.ED_KEY(4)) THEN
           IF (ALLOCATED(ED_PM)) THEN
             IF (SIZE(ED_PM).LT.NK) DEALLOCATE(ED_PM,ED_CP,ED_SP)
           ENDIF
           IF (.NOT.ALLOCATED(ED_PM)) ALLOCATE(ED_PM(NK),ED_CP(NK),ED_SP(NK))
           ED_NK=NK
           ED_KEY=(/H,WVN(1),WVN(MIN(2,NK)),WVN(NK)/)
           ED_NPM=1
           ED_NCP=1
           ED_NSP=1
           ED_ZP=ZP
         ELSEIF (ZP.NE.ED_ZP) THEN
           ED_NCP=1
           ED_NSP=1
           ED_ZP=ZP
         ENDIF

! the propagating mode, as in EIGENE
         NM0=H/2.D0*(1.D0+DSINH(2.D0*WK*H)/(2.D0*WK*H))
         P0=PI/NM0*DCOSH(WK*ZFH)*DCOSH(WK*ZPH)
         DP0=PI/NM0*DSINH(WK*ZFH)*DCOSH(WK*ZPH)

         CALL JY01B(WK*R,J0,J1,Y0,Y1)

         GRN(1)=P0*(CI*J0-Y0)
         GRN(2)=-WK*P0*(CI*J1-Y1)
         GRN(3)=WK*DP0*(CI*J0-Y0)
         IF (RECIP) THEN
           P0P=PI/NM0*DCOSH(WK*ZPH)*DCOSH(WK*ZFH)
           DP0P=PI/NM0*DSINH(WK*ZPH)*DCOSH(WK*ZFH)
           GRNP(1)=P0P*(CI*J0-Y0)
           GRNP(2)=-WK*P0P*(CI*J1-Y1)
           GRNP(3)=WK*DP0P*(CI*J0-Y0)
         ENDIF

! the evanescent modes, summed directly
         SG=0.D0
         SGR=0.D0
         SGZ=0.D0
         SGB=0.D0
         SGRB=0.D0
         SGZB=0.D0
         DONEA=.FALSE.
         DONEB=.NOT.RECIP

         DO I=2,NK

         KM=WVN(I)
         IF (I.GT.ED_NPM) THEN
           TWOKMH = 2.D0*KM*H
           ED_PM(I) = 4.D0/(1.D0+DSIN(TWOKMH)/TWOKMH)/H
           ED_NPM=I
         ENDIF
         PM=ED_PM(I)
         IF (I.GT.ED_NCP) THEN
           ED_CP(I) = DCOS(KM*ZPH)
           ED_NCP=I
         ENDIF

         CALL FAST_K01(KM*R,K0,K1)

         CKZF = DCOS(KM*ZFH)
         CKZP = ED_CP(I)
         SKZF = DSIN(KM*ZFH)

         IF (.NOT.DONEA) THEN
           SG = SG + PM*K0*CKZF*CKZP
           SGR = SGR - PM*KM*K1*CKZF*CKZP
           SGZ = SGZ - PM*KM*K0*SKZF*CKZP
           IF (PM*K0.LT.TOL*DABS(SG).AND.PM*KM*K1.LT.TOL*DABS(SGR).AND.PM*KM*K0.LT.TOL*DABS(SGZ)) DONEA=.TRUE.
         ENDIF
         IF (.NOT.DONEB) THEN
           IF (I.GT.ED_NSP) THEN
             ED_SP(I) = DSIN(KM*ZPH)
             ED_NSP=I
           ENDIF
           SKZP = ED_SP(I)
           SGB = SGB + PM*K0*CKZP*CKZF
           SGRB = SGRB - PM*KM*K1*CKZP*CKZF
           SGZB = SGZB - PM*KM*K0*SKZP*CKZF
           IF (PM*K0.LT.TOL*DABS(SGB).AND.PM*KM*K1.LT.TOL*DABS(SGRB).AND.PM*KM*K0.LT.TOL*DABS(SGZB)) DONEB=.TRUE.
         ENDIF

         IF (DONEA.AND.DONEB) EXIT

         ENDDO

         GRN(1)= GRN(1)+SG
         GRN(2)= GRN(2)+SGR
         GRN(3)= GRN(3)+SGZ

! exclude the singular terms, as in EIGENE
         SR=DSQRT(R**2+(ZF-ZP)**2)
         SR1=DSQRT(R**2+(ZF+ZP)**2)

         DSRR=R/SR
         DSRZ=(ZF-ZP)/SR
         DSR1R=R/SR1
         DSR1Z=(ZF+ZP)/SR1

         GRN(1)=GRN(1)-(1.D0/SR+1.D0/SR1)
         GRN(2)=GRN(2)+(DSRR/SR**2+DSR1R/SR1**2)
         GRN(3)=GRN(3)+(DSRZ/SR**2+DSR1Z/SR1**2)

         IF (RECIP) THEN
           ! SR and SR1 of the swapped call are the same; its DSRZ is -DSRZ
           GRNP(1)= GRNP(1)+SGB
           GRNP(2)= GRNP(2)+SGRB
           GRNP(3)= GRNP(3)+SGZB
           GRNP(1)=GRNP(1)-(1.D0/SR+1.D0/SR1)
           GRNP(2)=GRNP(2)+(DSRR/SR**2+DSR1R/SR1**2)
           GRNP(3)=GRNP(3)+((-DSRZ)/SR**2+DSR1Z/SR1**2)
         ENDIF

        RETURN
        END SUBROUTINE EIGENE_DIRECT
        

! ==================================================================================
!       Purpose: This program computes Green function and its derivatives 
!                using Pidcock's method, with epsilon algorithm, in the region 
!                R/H.GE.0.0005 and R/H.LT.0.05 (from R/H = 0.02 when nu*h <= 50,
!                where LINTON is used below; with FIELD, FIELD_SERIES uses it only
!                for nu*h > 50). The terms needed is 50~100 to 
!                10^-4 accuracy, with a maximum number of term 100.
! 
!  License:
! 
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
! 
!  Code Original Author:
! 
!    Yingyi Liu on Sept 7, 2013
! 
!  Modified on:
! 
!    July 21, 2016
! 
!  Reference:
! 
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
! 
!  Parameters:
!       Input:   R --- horizontal distance of the source point and the field point
!                ZF,ZP --- Z coordinates of the source point and the field point
!                V --- wave number in deep water , i.e., V= w^2/g
!                WK --- positive root of the dispersion equation k*tahn(k*h)= V
!                WVN --- The first elememnt is WK, the rest elements are
!                        the real roots of the equation um*tahn(um*h)= -V
!                NK --- number of elements in the array WVN
!                H --- water depth (h>0)
!       Output:  GRN --- Green function value and its derivatives
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ==================================================================================  
       
        SUBROUTINE PIDCOCK(R,ZF,ZP,V,WK,WVN,NK,H,GRN)

         IMPLICIT  NONE

         INTEGER NK,NT,I,I_PADE,K_PADE

         REAL*8 J0,J1,Y0,Y1,K0,K0T,K1,K1T
         REAL*8 P0,DP0,X,PI,GA
         REAL*8 RM(3),SM(3),RL(3),ERR,RHP
         REAL*8 UM,UMT,MP,AC,AM,AMT,DAM,DAMT
         REAL*8 SR,SR1,DSRR,DSRZ,DSR1R,DSR1Z
         REAL*8 G(0:NK-1),GR(0:NK-1),GZ(0:NK-1)
         REAL*8,INTENT(IN)::R,ZF,ZP,H,V,WK,WVN(1:NK)
!         REAL*8,EXTERNAL:: IMGS,DGSR,DGSZ

         COMPLEX*16,INTENT(OUT):: GRN(3)
         COMPLEX*16 CI   
       
         DATA PI,GA /3.141592653589793D0,0.5772156649015328D0/
         DATA CI/(0.0D0, 1.0D0)/
         
! initialize some important parameters
! 
         CALL WAVE_DEPTH_FACTORS(WK,H,ZF,ZP,P0,DP0)
         DP0=WK*DP0
         
! calculate the imaginary part of the Green function
!  
         CALL JY01B(WK*R,J0,J1,Y0,Y1)

         GRN(1)=P0*(CI*J0-Y0)+2.D0/H*(GA+DLOG(R/4.D0/H))
         GRN(2)=-WK*P0*(CI*J1-Y1)+2.D0/(R*H)
         GRN(3)=DP0*(CI*J0-Y0)
         
! calculate the real part, for the infinite series of Eq.(13)
! the series applies an acceleration method by substracting an asymptotic series
! 
         RHP=DABS(R/H)
         NT=INT(-1010.10*RHP+100.50)
        
         G(0)= 0.D0
         GR(0)= 0.D0
         GZ(0)= 0.D0
         
         DO I=2,NT

          MP=(I-1)*PI
          UMT=MP/H
          UM=WVN(I)
          X=UM*R
          
          CALL FAST_K01(X,K0,K1)
          CALL FAST_K01(UMT*R,K0T,K1T)

          AC=(UM**2+V**2)/((UM**2+V**2)*H-V)
          AM=AC*DCOS(UM*(ZF+H))*DCOS(UM*(ZP+H))
          AMT=DCOS(UMT*(ZF+H))*DCOS(UMT*(ZP+H))/H
          DAM=-UM*AC*DSIN(UM*(ZF+H))*DCOS(UM*(ZP+H))
          DAMT=-UMT*DSIN(UMT*(ZF+H))*DCOS(UMT*(ZP+H))/H

          RM(1)= AM*K0-AMT*K0T
          RM(2)= -UM*AM*K1+UMT*AMT*K1T
          RM(3)= DAM*K0-DAMT*K0T
              
          G(I-1)= G(I-2)+RM(1)
          GR(I-1)= GR(I-2)+RM(2)
          GZ(I-1)= GZ(I-2)+RM(3)

         ENDDO       
         
! call the epsilon algorithm to approximate the limit of the infinite series
! 
         CALL Limes (NT-1,G(0:NT-1),RL(1),I_PADE,K_PADE,ERR)
         CALL Limes (NT-1,GR(0:NT-1),RL(2),I_PADE,K_PADE,ERR)
         CALL Limes (NT-1,GZ(0:NT-1),RL(3),I_PADE,K_PADE,ERR)

         SM(1)= 4.D0*RL(1)
         SM(2)= 4.D0*RL(2)
         SM(3)= 4.D0*RL(3)
         
! calculate the sum of Rankine terms by Chebyshev approximations
!        
         GRN(1)=GRN(1)+SM(1)+IMGS(R,ZF,ZP,H)
         GRN(2)=GRN(2)+SM(2)+DGSR(R,ZF,ZP,H)
         GRN(3)=GRN(3)+SM(3)+DGSZ(R,ZF,ZP,H)
         
! exclude the singular terms for the purpose of analytical integration over panels
!  
         SR=DSQRT(R**2+(ZF-ZP)**2)
         SR1=DSQRT(R**2+(ZF+ZP)**2)
         
         DSRR=R/SR
         DSRZ=(ZF-ZP)/SR
         DSR1R=R/SR1
         DSR1Z=(ZF+ZP)/SR1
                   
         GRN(1)=GRN(1)-(1.D0/SR+1.D0/SR1)
         GRN(2)=GRN(2)+(DSRR/SR**2+DSR1R/SR1**2)
         GRN(3)=GRN(3)+(DSRZ/SR**2+DSR1Z/SR1**2)
         
        RETURN
        END SUBROUTINE PIDCOCK

 
! ==================================================================================
!       Purpose: This program computes Green function and its derivatives 
!                using Linton's method, with epsilon algorithm, in the region 
!                R/H.LT.0.0005, and R/H.LT.0.02 when nu*h <= 50. The terms needed is about 3~10 to 
!                10^-6 accuracy, with a maximum number of term 10.
! 
!  License:
! 
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
! 
!  Code Original Author:
!
!    Yingyi Liu on Sept 7, 2013
! 
!  Modified on:
! 
!    July 21, 2016
! 
!  Reference:
! 
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!  Parameters:
!       Input:   R --- horizontal distance of the source point and the field point
!                ZF,ZP --- Z coordinates of the source point and the field point
!                V --- wave number in deep water , i.e., V= w^2/g
!                WK --- positive root of the dispersion equation k*tahn(k*h)= V
!                WVNO --- The first elememnt is WK, the rest elements are
!                        the real roots of the equation um*tahn(um*h)= -V
!                NK --- number of elements in the array WVNO
!                H --- water depth (h>0)
!       Output:  GRN --- Green function value and its derivatives
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ==================================================================================     
       
        SUBROUTINE LINTON(R,ZF,ZP,V,WK,WVNO,NK,H,GRN,NTERM,GRNP)

         IMPLICIT  NONE

         INTEGER NK,NT,I,FLAG
         REAL*8 PA,A,PI,EPS,SQPI
         REAL*8 SR,SR1,SR2,DSRR,DSRZ,DSR1R,DSR1Z,DSR2R,DSR2Z
         REAL*8 RO(4),DROR(4),DROZ(4),DROZP(4),ERRSUM(4),BJ0,BJ1,VAL(4)
         REAL*8 COF(NK),DCOF(NK),P0,DP0,P0P,DP0P
         REAL*8 EFRO,DEFRO,EFS,DEFS,EFS1,DEFS1
         REAL*8,INTENT(IN)::R,ZF,ZP,H,V,WK,WVNO(NK)
         COMPLEX*16,INTENT(OUT):: GRN(3)
         INTEGER,INTENT(IN),OPTIONAL:: NTERM            ! terms of the evanescent sum, 20 if absent (40 in FIELD_SERIES above nu*h = 50)
         ! GRNP: the result of the call with ZF and ZP swapped, LINTON(R,ZP,ZF,...), for the reciprocal panel pair:
         ! G and dG/dR are those of GRN (G is symmetric in ZF, ZP), GRNP(3) = dG/dZP. Each direction keeps its own sums
         ! and stop tests, as its own call would.
         COMPLEX*16,INTENT(OUT),OPTIONAL:: GRNP(3)
         COMPLEX*16 KM,RM(4),CI,CF,CP,SF,SP,FAC
         REAL*8 AQ3(4)
         LOGICAL RECIP,DONEA,DONEB
!         REAL*8,EXTERNAL:: ERFCC,DERFCC,AQUADF,G3,G1,G2,FAC,F2
!         COMPLEX*16,EXTERNAL::NM
       
        DATA PI,EPS/3.141592653589793D0,1.E-6/
        DATA CI/(0.0D0, 1.0D0)/
        
        SQPI=DSQRT(PI)
        RECIP=PRESENT(GRNP)
   
!----------------------------------------------------------------------------- 
!  I. Optimal selection of the parameter A
!----------------------------------------------------------------------------- 

        FLAG=2
        
        IF (FLAG.EQ.1) THEN
          A=0.25D0
        ELSEIF(FLAG.EQ.2) THEN
          IF (V.LT.0.02D0) THEN
            A=3324.2D0*V**3-258.89D0*V**2+8.3958D0*V+1.3208D0
          ELSEIF (V.LT.0.1D0) THEN
            A=-30.303D0*V**3-2.8138D0*V**2+2.7740D0*V+0.05052D0
          ELSEIF (V.LT.1.0D0) THEN            
            A=1.5699D0*V**3-2.5075D0*V**2+1.8316D0*V+0.1077D0
          ELSE
            A=-0.000069641D0*V**3-0.0017082D0*V**2+0.45566D0*V+0.80551D0
          ENDIF
           A=DABS(A)/(WK*H)
           ! Ewald parameter from non-dimensional nu*h so that the 20-term evanescent sum
           ! converges (A*k*h = 0.7*sqrt(nu*h), clamped to [0.05,5]). The cubic fit above is in
           ! dimensional nu and is superseded by this rule. Above 5 the exp((A*k*h)**2/4) factor
           ! amplifies the AQUADF quadrature error (EPS=1E-6).
           A=MIN(MAX(0.7D0*DSQRT(V*H),0.05D0),5.D0)/(WK*H)
        ENDIF
!         
!       PRINT*,A
!
!----------------------------------------------------------------------------- 
!  II. Initialisation of various parameters
!----------------------------------------------------------------------------- 
           
         PA=A*H
         SR=DSQRT(R**2+(ZF-ZP)**2)
         SR1=DSQRT(R**2+(2.D0*H+ZF+ZP)**2)
         SR2=DSQRT(R**2+(ZF+ZP)**2)
         
         CALL RCHI(R,ZF,ZP,H,RO,DROR,DROZ)
         IF (RECIP) THEN
           ! d RO(I)/d ZP, with d VAL(I)/d ZP = (-1, -1, 1, 1)
           CALL CHI(ZF,ZP,H,VAL)
           DROZP(1)=-VAL(1)/RO(1)
           DROZP(2)=-VAL(2)/RO(2)
           DROZP(3)= VAL(3)/RO(3)
           DROZP(4)= VAL(4)/RO(4)
         ENDIF
         
         DSRR=R/SR
         DSRZ=(ZF-ZP)/SR
         DSR1R=R/SR1
         DSR1Z=(2.D0*H+ZF+ZP)/SR1
         DSR2R=R/SR2
         DSR2Z=(ZF+ZP)/SR2
!
!----------------------------------------------------------------------------- 
!  III. Calculating the part of evanescent modes 
!----------------------------------------------------------------------------- 

         GRN(:) = (0.0D0, 0.0D0)
         NT=20
         IF (PRESENT(NTERM)) NT=MIN(NTERM,NK)

         CALL COEF(R,PA,A,NT,WVNO,WK,COF)
         CALL DCOEF(R,PA,A,NT,WVNO,WK,DCOF)
         CALL WAVE_DEPTH_FACTORS(WK,H,ZF,ZP,P0,DP0)
         IF (RECIP) THEN
           GRNP(:) = (0.0D0, 0.0D0)
           CALL WAVE_DEPTH_FACTORS(WK,H,ZP,ZF,P0P,DP0P)
         ENDIF
         DONEA=.FALSE.
         DONEB=.NOT.RECIP
         
         DO I=1,NT
   
         IF (I.EQ.1) THEN
          ! The propagating mode, KM = -i*WK, with the cosh and sinh factors in scaled form.
          RM(1)= -COF(1)*P0/PI
          RM(2)= -DCOF(1)*P0/PI
          RM(3)= -COF(1)*WK*DP0/PI
          IF (RECIP) RM(4)= -COF(1)*WK*DP0P/PI
         ELSE
          KM=WVNO(I)
          CF=CDCOS(KM*(ZF+H))
          CP=CDCOS(KM*(ZP+H))
          FAC=NM(H,KM)
          RM(1)= -COF(I)/FAC*CF*CP
          RM(2)= -DCOF(I)/FAC*CF*CP
          SF=CDSIN(KM*(ZF+H))
          RM(3)= COF(I)*KM/FAC*SF*CP
          IF (RECIP) THEN
            SP=CDSIN(KM*(ZP+H))
            RM(4)= COF(I)*KM/FAC*SP*CF
          ENDIF
         ENDIF
         
         IF (.NOT.DONEA) THEN
           GRN(1)= GRN(1)+RM(1)
           GRN(2)= GRN(2)+RM(2)
           GRN(3)= GRN(3)+RM(3)
           IF (I.GT.2.AND.CDABS(RM(1)).LT.EPS.AND.CDABS(RM(2)).LT.EPS.AND.CDABS(RM(3)).LT.EPS) DONEA=.TRUE.
         ENDIF
         IF (.NOT.DONEB) THEN
           GRNP(1)= GRNP(1)+RM(1)
           GRNP(2)= GRNP(2)+RM(2)
           GRNP(3)= GRNP(3)+RM(4)
           IF (I.GT.2.AND.CDABS(RM(1)).LT.EPS.AND.CDABS(RM(2)).LT.EPS.AND.CDABS(RM(4)).LT.EPS) DONEB=.TRUE.
         ENDIF

         IF (DONEA.AND.DONEB) EXIT

         ENDDO
!
!----------------------------------------------------------------------------- 
!  IV. Calculating the part of Error functions 
!----------------------------------------------------------------------------- 
! Each erfc and its derivative once per distance (they were evaluated up to four times).

         ERRSUM(:)=0.D0

         DO I=1,4

         EFRO=ERFCC(RO(I)/PA)
         DEFRO=DERFCC(RO(I)/PA)
         ERRSUM(1)=ERRSUM(1)+EFRO/(4.D0*PI*RO(I))         
         ERRSUM(2)=ERRSUM(2)+(DEFRO/PA*DROR(I)*RO(I)-DROR(I)*EFRO)/(4.D0*PI*RO(I)**2)
         ERRSUM(3)=ERRSUM(3)+(DEFRO/PA*DROZ(I)*RO(I)-DROZ(I)*EFRO)/(4.D0*PI*RO(I)**2)
         IF (RECIP) ERRSUM(4)=ERRSUM(4)+(DEFRO/PA*DROZP(I)*RO(I)-DROZP(I)*EFRO)/(4.D0*PI*RO(I)**2)
         
         ENDDO
        
         EFS1=ERFCC(SR1/PA)
         DEFS1=DERFCC(SR1/PA)
      
       IF (DABS(SR).GT.1.E-6) THEN
           
         EFS=ERFCC(SR/PA)
         DEFS=DERFCC(SR/PA)
         ERRSUM(1)=ERRSUM(1)+(EFS-1.D0)/(4.D0*PI*SR)+EFS1/(4.D0*PI*SR1)-1.D0/(4.D0*PI*SR2)
         ERRSUM(2)=ERRSUM(2)-(EFS-1.D0)/(4.D0*PI*SR**2)*DSRR+DEFS/(4.D0*PI*SR*PA)*DSRR-EFS1    &
                   /(4.D0*PI*SR1**2)*DSR1R+DEFS1/(4.D0*PI*SR1*PA)*DSR1R+DSR2R/(4.D0*PI*SR2**2) 
         ERRSUM(3)=ERRSUM(3)-(EFS-1.D0)/(4.D0*PI*SR**2)*DSRZ+DEFS/(4.D0*PI*SR*PA)*DSRZ-EFS1    &
                   /(4.D0*PI*SR1**2)*DSR1Z+DEFS1/(4.D0*PI*SR1*PA)*DSR1Z+DSR2Z/(4.D0*PI*SR2**2)
         ! d SR/d ZP = -DSRZ; SR1 and SR2 have the same ZP-derivative as ZF-derivative
         IF (RECIP) ERRSUM(4)=ERRSUM(4)+(EFS-1.D0)/(4.D0*PI*SR**2)*DSRZ-DEFS/(4.D0*PI*SR*PA)*DSRZ-EFS1    &
                   /(4.D0*PI*SR1**2)*DSR1Z+DEFS1/(4.D0*PI*SR1*PA)*DSR1Z+DSR2Z/(4.D0*PI*SR2**2)
         
       ELSE
           
         ERRSUM(1)=ERRSUM(1)+EFS1/(4.D0*PI*SR1)-1.D0/(4.D0*PI*SR2)
         ! Limit of (ERFCC(SR/PA)-1)/(4*PI*SR) for SR->0 is -1/(2*PI**1.5*PA)
         ERRSUM(1)=ERRSUM(1)-1.D0/(2.D0*PI*SQPI*PA)
         ERRSUM(2)=ERRSUM(2)-EFS1/(4.D0*PI*SR1**2)*DSR1R+DEFS1/(4.D0*PI*SR1*PA)*DSR1R+DSR2R/(4.D0*PI*SR2**2)
         ERRSUM(3)=ERRSUM(3)-EFS1/(4.D0*PI*SR1**2)*DSR1Z+DEFS1/(4.D0*PI*SR1*PA)*DSR1Z+DSR2Z/(4.D0*PI*SR2**2)
         IF (RECIP) ERRSUM(4)=ERRSUM(4)-EFS1/(4.D0*PI*SR1**2)*DSR1Z+DEFS1/(4.D0*PI*SR1*PA)*DSR1Z+DSR2Z/(4.D0*PI*SR2**2)
         
       ENDIF
!
!----------------------------------------------------------------------------- 
!  V. Calculating the part of integration
!----------------------------------------------------------------------------- 
         
! The integrals of AQUADF (FUNTAG 1, 2, 3, and 4 for GRNP) in one pass with shared nodes: the same results to
! round-off, about half the cost of a LINTON call (AQUADF3). Each tag keeps its own subdivision.
         CALL AQUADF3(V,R,ZF,ZP,H,0.D0,PA/2.D0,EPS,[.TRUE.,.TRUE.,.TRUE.,RECIP],AQ3)
         GRN(1)= GRN(1)-ERRSUM(1)-V/2.D0/PI*AQ3(1)
         GRN(2)= GRN(2)-ERRSUM(2)+V/2.D0/PI*AQ3(2)
         GRN(3)= GRN(3)-ERRSUM(3)-V/2.D0/PI*AQ3(3)
  

         CALL JY01BJ(WK*R,BJ0,BJ1)

         
         GRN(1)= GRN(1)-CI/4.D0*BJ0*P0/PI
         GRN(2)= GRN(2)+CI*WK/4.D0*BJ1*P0/PI
         GRN(3)= GRN(3)-CI*WK/4.D0*BJ0*DP0/PI

         
         GRN(1)= -4.D0*PI*GRN(1)
         GRN(2)= -4.D0*PI*GRN(2)
         GRN(3)= -4.D0*PI*GRN(3)

         IF (RECIP) THEN
           GRNP(1)= GRNP(1)-ERRSUM(1)-V/2.D0/PI*AQ3(1)
           GRNP(2)= GRNP(2)-ERRSUM(2)+V/2.D0/PI*AQ3(2)
           GRNP(3)= GRNP(3)-ERRSUM(4)-V/2.D0/PI*AQ3(4)
           GRNP(1)= GRNP(1)-CI/4.D0*BJ0*P0P/PI
           GRNP(2)= GRNP(2)+CI*WK/4.D0*BJ1*P0P/PI
           GRNP(3)= GRNP(3)-CI*WK/4.D0*BJ0*DP0P/PI
           GRNP(:)= -4.D0*PI*GRNP(:)
         ENDIF
         

        RETURN
        END SUBROUTINE LINTON
        
!!-------------------------------------------------------------------------------!!
!             Belows are Level-3 (low level) self-contained subroutines           !
!!-------------------------------------------------------------------------------!!

! ==================================================================================
!       Purpose: The depth factors of the propagating mode,
!                  P0  = PI/N0*COSH(K*(ZF+H))*COSH(K*(ZP+H))
!                  DP0 = PI/N0*SINH(K*(ZF+H))*COSH(K*(ZP+H))
!                with N0 = H/2*(1+SINH(2*K*H)/(2*K*H)).
!                SINH(2*K*H) overflows at K*H = 355.24, though P0 and DP0 stay finite.
!                With E = EXP(-2*K*H) negligible, N0 = EXP(2*K*H)/(8*K), so
!                  P0  = 2*PI*K*EXP(K*(ZF+ZP))*(1+EXP(-2*K*(ZF+H)))*(1+EXP(-2*K*(ZP+H)))
!                  DP0 = 2*PI*K*EXP(K*(ZF+ZP))*(1-EXP(-2*K*(ZF+H)))*(1+EXP(-2*K*(ZP+H)))
!                The scaled form is used above K*H = 300, where E is below 1E-260.
! ==================================================================================

        SUBROUTINE WAVE_DEPTH_FACTORS(WK,H,ZF,ZP,P0,DP0)

         IMPLICIT NONE
         REAL*8,INTENT(IN)::WK,H,ZF,ZP
         REAL*8,INTENT(OUT)::P0,DP0
         REAL*8 NM0,PI,SCALE,EF,EP
         REAL*8,PARAMETER::KH_SCALED=300.D0
         DATA PI/3.141592653589793D0/

         IF (WK*H.LE.KH_SCALED) THEN
          NM0=H/2.D0*(1.D0+DSINH(2.D0*WK*H)/(2.D0*WK*H))
          P0=PI/NM0*DCOSH(WK*(ZF+H))*DCOSH(WK*(ZP+H))
          DP0=PI/NM0*DSINH(WK*(ZF+H))*DCOSH(WK*(ZP+H))
         ELSE
          SCALE=2.D0*PI*WK*DEXP(WK*(ZF+ZP))
          EF=DEXP(-2.D0*WK*(ZF+H))
          EP=DEXP(-2.D0*WK*(ZP+H))
          P0=SCALE*(1.D0+EF)*(1.D0+EP)
          DP0=SCALE*(1.D0-EF)*(1.D0+EP)
         ENDIF

        RETURN
        END SUBROUTINE WAVE_DEPTH_FACTORS

! ==================================================================================
!       Purpose: This program computes Rankine image source
!
!  License:
!
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
!
!  Code Original Author:
!
!    Yingyi Liu on Sept 7, 2013
!
!  Modified on:
!
!    July 21, 2016
!
!  Reference:
!
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!  Parameters:
!       Input:   R --- horizontal distance of the source point and the field point
!                ZF,ZP --- Z coordinates of the source point and the field point
!                H --- water depth (h>0)
!       Output:  IMGS --- value of the Rankine image source in Pidcock's method
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ================================================================================== 

       REAL*8 FUNCTION IMGS(R,ZF,ZP,H)
       
       IMPLICIT NONE

       INTEGER L,M,N
       REAL*8 R,ZF,ZP,H,AMN(0:4,0:4)
       REAL*8 T1,T2,T3,SUM1,SUM2
!       REAL*8,EXTERNAL::RS
       
       DATA AMN /0.D0,-0.02525711D0,0.00086546D0,-0.00004063D0,        &
            0.00000193D0,0.05051418D0,-0.00692380D0,0.00073292D0,     &
            -0.00006636D0,0.00000398D0,0.00230838D0,-0.00097875D0,     &
            0.00020597D0,-0.00003333D0,0.00000524D0,0.00012934D0,      &
            -0.00010879D0,0.00003965D0,-0.00000891D0,0.0D0,          &
            0.00000913D0,-0.00001270D0,0.00000466D0,0.0D0,0.D0/   
 
       T1=R/H
       T2=(ZF-ZP)/H
       T3=(ZF+ZP+2.D0*H)/H

       SUM1=0.D0
       DO L=-1,1
        SUM1=SUM1+1.D0/RS(T1,T2+2.D0*L)+1.D0/RS(T1,T3+2.D0*L)
       ENDDO
       
       SUM2=0.D0       
       DO M=0,4
        DO N=0,4
        SUM2=SUM2+AMN(M,N)*T1**(2.D0*M)*(T2**(2.D0*N)+T3**(2.D0*N))
       ENDDO
       ENDDO
       
       IMGS=(SUM1-2.D0+SUM2)/H
       
       RETURN
       END FUNCTION IMGS
       

! ==================================================================================
!       Purpose: This program computes the derivative of Rankine image source 
!                with respect to R
!
!  License:
!
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
!
!  Code Original Author:
!
!    Yingyi Liu on Sept 7, 2013
!
!  Modified on:
!
!    July 21, 2016
!
!  Reference:
!
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!  Parameters:
!       Input:   R --- horizontal distance of the source point and the field point
!                ZF,ZP --- Z coordinates of the source point and the field point
!                H --- water depth (h>0)
!       Output:  DGSR --- derivative of the Rankine image source with respect to R
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ================================================================================== 
 
       REAL*8 FUNCTION DGSR(R,ZF,ZP,H)
       
       IMPLICIT NONE

       INTEGER L,M,N
       REAL*8 R,ZF,ZP,H,AMN(0:4,0:4)
       REAL*8 T1,T2,T3,SUM1,SUM2
!       REAL*8,EXTERNAL::RS
       
       DATA AMN /0.D0,-0.02525711D0,0.00086546D0,-0.00004063D0,        &
            0.00000193D0,0.05051418D0,-0.00692380D0,0.00073292D0,     &
            -0.00006636D0,0.00000398D0,0.00230838D0,-0.00097875D0,     &
            0.00020597D0,-0.00003333D0,0.00000524D0,0.00012934D0,      &
            -0.00010879D0,0.00003965D0,-0.00000891D0,0.0D0,          &
            0.00000913D0,-0.00001270D0,0.00000466D0,0.0D0,0.D0/   
 
       T1=R/H
       T2=(ZF-ZP)/H
       T3=(ZF+ZP+2.D0*H)/H

       SUM1=0.D0
       DO L=-1,1
        SUM1=SUM1+T1/(RS(T1,T2+2.D0*L))**3+T1/(RS(T1,T3+2.D0*L))**3
       ENDDO
       
       SUM2=0.D0       
       DO M=1,4
        DO N=0,4
        SUM2=SUM2+2.D0*M*AMN(M,N)*T1**(2.D0*M-1.D0)*(T2**(2.D0*N)+T3**(2.D0*N))
       ENDDO
       ENDDO
       
       DGSR=(-SUM1+SUM2)/H**2
       
       RETURN
       END FUNCTION DGSR
       
! ==================================================================================
!       Purpose: This program computes the derivative of Rankine image source 
!                with respect to z
!
!  License:
!
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
!
!  Code Original Author:
!
!    Yingyi Liu on Sept 7, 2013
!
!  Modified on:
!
!    July 21, 2016
!
!  Reference:
!
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!  Parameters:
!       Input:   R --- horizontal distance of the source point and the field point
!                ZF,ZP --- Z coordinates of the source point and the field point
!                H --- water depth (h>0)
!       Output:  DGSZ --- derivative of the Rankine image source with respect to z
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ==================================================================================
 
       REAL*8 FUNCTION DGSZ(R,ZF,ZP,H)
       
       IMPLICIT NONE

       INTEGER L,M,N
       REAL*8 R,ZF,ZP,H,AMN(0:4,0:4)
       REAL*8 T1,T2,T3,SUM1,SUM2
!       REAL*8,EXTERNAL::RS
       
       DATA AMN /0.D0,-0.02525711D0,0.00086546D0,-0.00004063D0,        &
            0.00000193D0,0.05051418D0,-0.00692380D0,0.00073292D0,     &
            -0.00006636D0,0.00000398D0,0.00230838D0,-0.00097875D0,     &
            0.00020597D0,-0.00003333D0,0.00000524D0,0.00012934D0,      &
            -0.00010879D0,0.00003965D0,-0.00000891D0,0.0D0,          &
            0.00000913D0,-0.00001270D0,0.00000466D0,0.0D0,0.D0/   

       T1=R/H
       T2=(ZF-ZP)/H
       T3=(ZF+ZP+2.D0*H)/H

       SUM1=0.D0
       DO L=-1,1
        SUM1=SUM1+(T2+2.D0*L)/(RS(T1,T2+2.D0*L))**3+(T3+2.D0*L)/(RS(T1,T3+2.D0*L))**3
       ENDDO
       
       SUM2=0.D0       
       DO M=0,4
        DO N=1,4
        SUM2=SUM2+2.D0*N*AMN(M,N)*T1**(2.D0*M)*(T2**(2.D0*N-1.D0)+T3**(2.D0*N-1.D0))
       ENDDO
       ENDDO
       
       DGSZ=(-SUM1+SUM2)/H**2

       RETURN
       END FUNCTION DGSZ

!
!    ======================================================
!          Function Dsqrt(R^2+Z^2)
!    ======================================================
  
       REAL*8 FUNCTION RS(R,Z)
       
       IMPLICIT NONE

       REAL*8 R,Z

       RS=DSQRT(R**2+Z**2)

       
       RETURN
       END FUNCTION RS
         
        
! ==================================================================================
!       Purpose: This program computes the expansion coefficients in 
!                Linton's method
!
!  License:
!
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
!
!  Code Original Author:
!
!    Yingyi Liu on Sept 7, 2013
!
!  Modified on:
!
!    July 21, 2016
!
!  Reference:
!
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!  Parameters:
!       Input:   R --- horizontal distance of the source point and the field point
!                PA --- a key parameter determing convergence, i.e., PA= a*h
!                A ---  a key parameter related with convergence
!                M --- number of elements in the array WVNO
!                WVNO --- The first elememnt is WK, the rest elements are
!                        the real roots of the equation um*tahn(um*h)= -V
!                WK --- positive root of the dispersion equation k*tahn(k*h)= V
!       Output:  COF --- expansion coefficients in Linton's expression
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ==================================================================================  
  
       SUBROUTINE COEF(R,PA,A,M,WVNO,WK,COF)

        IMPLICIT NONE
        INTEGER I
        INTEGER,INTENT(IN)::M
        REAL*8,INTENT(IN)::R,PA,A,WVNO(M),WK
        REAL*8,INTENT(OUT)::COF(M)
!        REAL*8,EXTERNAL:: SA0,AQUAD,SAM,F1
        REAL*8 BY0,DNT,EPS,STEP,P1,E1,EI
        REAL*8 PI
        
        DATA  PI/3.141592653589793D0/
       
        EPS=1.E-6
        STEP=100.D0
        DNT=PA**2/4.D0

! calculate the first expansion coefficient A0
!         
       IF (DABS(R).LT.1.E-6) THEN
            
         CALL EIX(WK**2*DNT,EI)
         COF(1)=-EI/4.D0/PI
        
       ELSEIF (R/A.LE.0.5D0) THEN

         COF(1)=SA0(R,PA,WK)

       ELSE          

         CALL JY01BY0(WK*R,BY0)
         COF(1)=-BY0/4.D0-AQUAD(R,WK,1,0.0D0,DNT,EPS,1)

       ENDIF

! calculate the rest expansion coefficients Ai (i=2,m)
! the truncation terms number depends on whether the series 
! converged to a specified accuracy or not

       DO I=2,M

        IF (DABS(R).LT.1.E-6) THEN
          
         CALL E1XA(WVNO(I)**2*DNT,E1)
         COF(I)=E1/4.D0/PI

        ELSEIF (R/A.LE.1.D0) THEN

         COF(I)=SAM(R,PA,WVNO(I))
    
        ELSE
       
         P1=DNT+STEP
         DO WHILE (DABS(F1(R,WVNO(I),I,P1)).GT.EPS)
         P1=P1+STEP
         ENDDO          
          
         COF(I)=AQUAD(R,WVNO(I),I,DNT,P1,EPS,1)
    
        ENDIF
        
       ENDDO


       RETURN
       END SUBROUTINE COEF
              
! ==================================================================================
!       Purpose: This program computes derivative of the expansion coefficients  
!                with repect to R in Linton's method
!
!  License:
!
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
!
!  Code Original Author:
!
!    Yingyi Liu on Sept 7, 2013
!
!  Modified on:
!
!    July 21, 2016
!
!  Reference:
!
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!  Parameters:
!       Input:   R --- horizontal distance of the source point and the field point
!                PA --- a key parameter determing convergence, i.e., PA= a*h
!                A ---  a key parameter related with convergence
!                M --- number of elements in the array WVNO
!                WVNO --- The first elememnt is WK, the rest elements are
!                        the real roots of the equation um*tahn(um*h)= -V
!                WK --- positive root of the dispersion equation k*tahn(k*h)= V
!       Output:  DCOEF --- derivative of expansion coefficients with repect to R
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ================================================================================== 
 
       SUBROUTINE DCOEF(R,PA,A,M,WVNO,WK,DCOF)

        IMPLICIT NONE
        INTEGER I
        INTEGER,INTENT(IN)::M
        REAL*8,INTENT(IN)::R,PA,A,WVNO(M),WK
        REAL*8,INTENT(OUT)::DCOF(M)
!        REAL*8,EXTERNAL:: DSA0,DSAM,AQUAD,F2
        REAL*8 BY1,DNT,EPS,STEP,P1
        
        EPS=1.E-6
        STEP=100.D0
        DNT=PA**2/4.D0
        
! calculate the derivative of the first expansion coefficient A0
! 
        IF (DABS(R).LT.1.E-6) THEN

          DCOF(1)=0.D0
     
        ELSEIF (R/A.LE.0.5D0) THEN

          DCOF(1)=DSA0(R,PA,WK)

        ELSE

          CALL JY01BY1(WK*R,BY1)
          DCOF(1)=WK*BY1/4.D0-AQUAD(R,WK,1,0.0D0,DNT,EPS,2)
       
        ENDIF
        
! calculate the derivative of the rest expansion coefficients Ai (i=2,m)
! the truncation terms number depends on whether the series 
! converged to a specified accuracy or not

       DO I=2,M

        IF (DABS(R).LT.1.E-6) THEN

         DCOF(I)=0.D0

        ELSEIF (R/A.LE.1.D0) THEN

         DCOF(I)=DSAM(R,PA,WVNO(I))

        ELSE

         P1=DNT+STEP
         DO WHILE (DABS(F2(R,WVNO(I),I,P1)).GT.EPS)
         P1=P1+STEP
         ENDDO

         DCOF(I)=AQUAD(R,WVNO(I),I,DNT,P1,EPS,2)
     
        ENDIF       
      
       ENDDO
       
       RETURN
       END SUBROUTINE DCOEF
       
! ==================================================================================
!       Purpose: This program computes the series representations of expansion 
!                coefficients (m=0)  
!
!  License:
!
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
!
!  Code Original Author:
!
!    Yingyi Liu on Sept 7, 2013
!
!  Modified on:
!
!    July 17, 2018
!
!  Reference:
!
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!  Parameters:
!       Input:   R --- horizontal distance of the source point and the field point
!                PA --- a key parameter determing convergence, i.e., PA= a*h
!                A ---  a key parameter related with convergence
!                M --- number of elements in the array WVNO
!                WVNO --- The first elememnt is WK, the rest elements are
!                        the real roots of the equation um*tahn(um*h)= -V
!                WK --- positive root of the dispersion equation k*tahn(k*h)= V
!       Output:  SA0 --- value of first expansion coefficient by series representation (m=0)
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ==================================================================================


       REAL*8 FUNCTION SA0(R,PA,WK)
       
       IMPLICIT NONE
       REAL*8,INTENT(IN)::R,PA,WK
       INTEGER N,P
       REAL*8 GA,PI,EPS,PSI,RM,EN,SGN,FACN
!       REAL*8,EXTERNAL::SYMB,FAC
       
       DATA GA,PI,EPS/0.5772156649015328D0 ,3.141592653589793D0,1.E-6/ 
       
       N=1
       RM=100.D0
       SA0=-GA-2.D0*DLOG(WK*PA/2.D0)
       SGN=-1.D0
       FACN=1.D0
       
! Loop: the summation stops at the condition when RM meets the tolerance
!
       DO WHILE (DABS(RM).GT.EPS)
       
        CALL ENXA(N+1,(R/PA)**2,EN)

        PSI=0.D0
        DO P=1,N
         PSI=PSI+1.D0/P
        ENDDO
        
! calculate the value of each term in the infinite series expansion
!
        RM=SGN*(R/PA)**(2.D0*N)/FACN/N-(WK*PA/2.D0)**(2.D0*N)/FACN*EN-2.D0*SGN     &
            /FACN**2*(WK*R/2.D0)**(2.D0*N)*(DLOG(WK*R/2.D0)+GA-PSI)
        
        !RM=-(WK*PA/2.D0)**(2.D0*N)/FACN*EN
        
        SA0=SA0+RM
        
        N=N+1
        SGN=-SGN   ! Sign function depends on the power n        
        FACN=FACN*N   ! factorial of the numbers from 1 to n

       ENDDO

        SA0=SA0/4.D0/PI

       RETURN
       END FUNCTION SA0
       
! ==================================================================================
!       Purpose: This program computes the series representations of expansion 
!                coefficients with repect to R in Linton's method (m=0)  
!
!  License:
!
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
!
!  Code Original Author:
!
!    Yingyi Liu on Sept 7, 2013
!
!  Modified on:
!
!    July 17, 2018
!
!  Reference:
!
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!  Parameters:
!       Input:   R --- horizontal distance of the source point and the field point
!                PA --- a key parameter determing convergence, i.e., PA= a*h
!                A ---  a key parameter related with convergence
!                M --- number of elements in the array WVNO
!                WVNO --- The first elememnt is WK, the rest elements are
!                        the real roots of the equation um*tahn(um*h)= -V
!                WK --- positive root of the dispersion equation k*tahn(k*h)= V
!       Output:  DSA0 --- derivative value of first expansion coefficient by series 
!                        representation (m=0)
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ==================================================================================
  
       REAL*8 FUNCTION DSA0(R,PA,WK) 
       
       IMPLICIT NONE
       REAL*8,INTENT(IN)::R,PA,WK
       INTEGER N,P
       REAL*8 GA,PI,EPS,PSI,RM,EN,SGN,FACN
!       REAL*8,EXTERNAL::SYMB,FAC
       
       DATA GA,PI,EPS/0.5772156649015328D0 ,3.141592653589793D0,1.E-6/ 
       
       N=1
       RM=100.D0
       DSA0=0.D0
       SGN=-1.D0
       FACN=1.D0
       
! Loop: the summation stops at the condition when RM meets the tolerance
!
       DO WHILE (DABS(RM).GT.EPS)
       
        CALL ENXA(N,(R/PA)**2,EN)
        
        PSI=0.D0
        DO P=1,N
         PSI=PSI+1.D0/P
        ENDDO         
        
! calculate the value of each term in the infinite series expansion
!
        RM=2.D0*SGN*(R/PA)**(2.D0*N-1.D0)/FACN/PA+(WK*PA/2.D0)**(2.D0*N)/FACN*EN*2.D0*R/PA**2-2.D0*SGN*N*WK     &
           /FACN**2*(WK*R/2.D0)**(2.D0*N-1.D0)*(DLOG(WK*R/2.D0)+GA-PSI)-2.D0*SGN/FACN**2*(WK*R/2.D0)**(2.D0*N)/R
        
        DSA0=DSA0+RM
        
        N=N+1
        SGN=-SGN   ! Sign function depends on the power n        
        FACN=FACN*N   ! factorial of the numbers from 1 to n       

       ENDDO

        DSA0=DSA0/4.D0/PI
      
       RETURN
       END FUNCTION DSA0

! ==================================================================================
!       Purpose: This program computes the series representations of expansion 
!                coefficients (m>=1,m=1,2,3,4...)
!
!  License:
!
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
!
!  Code Original Author:
!
!    Yingyi Liu on Sept 7, 2013
!
!  Modified on:
!
!    July 17, 2018
!
!  Reference:
!
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!  Parameters:
!       Input:   R --- horizontal distance of the source point and the field point
!                PA --- a key parameter determing convergence, i.e., PA= a*h
!                A ---  a key parameter related with convergence
!                M --- number of elements in the array WVNO
!                WVNO --- The first elememnt is WK, the rest elements are
!                        the real roots of the equation um*tahn(um*h)= -V
!                WK --- positive root of the dispersion equation k*tahn(k*h)= V
!       Output:  SAM --- value of first expansion coefficient by series representation 
!                       (m>=1,m=1,2,3,4...)
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ==================================================================================
  
       REAL*8 FUNCTION SAM(R,PA,WVN) 
       
       IMPLICIT NONE
       REAL*8,INTENT(IN)::R,PA,WVN
       INTEGER N
       REAL*8 GA,PI,EPS,RM,EN,SGN,FACN
!       REAL*8,EXTERNAL::SYMB,FAC
       
       DATA GA,PI,EPS/0.5772156649015328D0 ,3.141592653589793D0,1.E-6/ 
       
       N=0
       RM=100.D0
       SAM=0.D0
       SGN=1.D0
       FACN=1.D0
       
! Loop: the summation stops at the condition when RM meets the tolerance
!
       DO WHILE (DABS(RM).GT.EPS)
       
        CALL ENXA(N+1,(WVN*PA/2.D0)**2,EN)

        RM=SGN*(R/PA)**(2.D0*N)/FACN*EN
        
        SAM=SAM+RM

        N=N+1
        SGN=-SGN   ! Sign function depends on the power n        
        FACN=FACN*N   ! factorial of the numbers from 1 to n

       ENDDO

        SAM=SAM/4.D0/PI

       RETURN
       END FUNCTION SAM

! ==================================================================================
!       Purpose: This program computes the series representations of expansion 
!                coefficients with repect to R in Linton's method (m>=1,m=1,2,3,4...)
!
!  License:
!
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
!
!  Code Original Author:
!
!    Yingyi Liu on Sept 7, 2013
!
!  Modified on:
!
!    July 17, 2018
!
!  Reference:
!
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!  Parameters:
!       Input:   R --- horizontal distance of the source point and the field point
!                PA --- a key parameter determing convergence, i.e., PA= a*h
!                A ---  a key parameter related with convergence
!                M --- number of elements in the array WVNO
!                WVNO --- The first elememnt is WK, the rest elements are
!                        the real roots of the equation um*tahn(um*h)= -V
!                WK --- positive root of the dispersion equation k*tahn(k*h)= V
!       Output:  DSAM --- derivative value of first expansion coefficient by series 
!                        representation (m>=1,m=1,2,3,4...)
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ==================================================================================

       REAL*8 FUNCTION DSAM(R,PA,WVN) 
       
       IMPLICIT NONE
       REAL*8,INTENT(IN)::R,PA,WVN
       INTEGER N
       REAL*8 GA,PI,EPS,RM,EN,SGN,FACN
!       REAL*8,EXTERNAL::SYMB,FAC
       
       DATA GA,PI,EPS/0.5772156649015328D0 ,3.141592653589793D0,1.E-6/
       
       N=1
       RM=100.D0
       DSAM=0.D0
       SGN=-1.D0
       FACN=1.D0
       
! Loop: the summation stops at the condition when RM meets the tolerance
!
       DO WHILE (DABS(RM).GT.EPS)
       
        CALL ENXA(N+1,(WVN*PA/2.D0)**2,EN)
        
        RM=2.D0*N*SGN*(R/PA)**(2.D0*N-1.D0)/FACN/PA*EN
        
        DSAM=DSAM+RM

        N=N+1
        SGN=-SGN   ! Sign function depends on the power n        
        FACN=FACN*N   ! factorial of the numbers from 1 to n

       ENDDO

       DSAM=DSAM/4.D0/PI
      
       RETURN
       END FUNCTION DSAM
       
! ==================================================================================
!       Purpose: This program computes the expansion coefficients and its 
!                derivative in Linton's method by integral form.
!
!  License:
!
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
!
!  Code Original Author:
! 
!    Yingyi Liu on Sept 7, 2013
! 
!  Modified on:
! 
!    July 21, 2016
! 
!  Reference:
! 
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!  Parameters:
!       Input:   R --- horizontal distance of the source point and the field point
!                WVN --- The input wave number
!                NO --- the term number to be calculated in Linton's expansion
!                T ---  integration variable
!                FUNTAG --- 1: calculate function value; 2: calculate derivative value
!       Output:  FUN --- value of expansion coefficient or its derivative by integral 
!                        representation
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ==================================================================================

        REAL*8 FUNCTION FUN(R,WVN,NO,T,FUNTAG)
        
        IMPLICIT NONE

        INTEGER,INTENT(IN)::NO,FUNTAG
        REAL*8,INTENT(IN)::R,WVN,T
!        REAL*8,EXTERNAL::F1,F2 
        
        SELECT CASE(FUNTAG) 


        CASE(1)
          FUN=F1(R,WVN,NO,T)

        CASE(2)
          FUN=F2(R,WVN,NO,T)
          

        END SELECT

        RETURN
        END FUNCTION FUN
        
        
! ==================================================================================
!       Purpose: This program computes the expansion coefficients and its 
!                derivative in Linton's method by integral form.
! 
!  License:
! 
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
!
!  Code Original Author:
! 
!    Yingyi Liu on Sept 7, 2013
! 
!  Modified on:
! 
!    July 21, 2016
! 
!  Reference:
! 
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!  Parameters:
!       Input:   R --- horizontal distance of the source point and the field point
!                WVN --- The input wave number
!                NO --- the term number to be calculated in Linton's expansion
!                T ---  integration variable
!                FUNTAG --- 1: calculate function value; 2: calculate derivative value
!       Output:  FUN --- value of expansion coefficient or its derivative by integral 
!                        representation
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ==================================================================================
  
        REAL*8 FUNCTION FUNF(V,R,ZF,ZP,H,T,FUNTAG)
        
        IMPLICIT NONE

        INTEGER,INTENT(IN)::FUNTAG
        REAL*8,INTENT(IN)::V,R,ZF,ZP,H,T
!        REAL*8,EXTERNAL::G1,G2,G3
        
        SELECT CASE(FUNTAG)
            

!        INTEGRAND OF L1
        CASE(1)
          FUNF=G1(V,R,ZF,ZP,H,T)

!        INTEGRAND OF L1R
        CASE(2)
          FUNF=G2(V,R,ZF,ZP,H,T)

!        INTEGRAND OF L1Z
        CASE(3)
          FUNF=G3(V,R,ZF,ZP,H,T)


        END SELECT

        RETURN
        END FUNCTION FUNF
        
! ==================================================================================
!       Purpose: This program computes the value of expansion coefficients 
!                in Linton's method by integral form.
! 
!  License:
! 
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
! 
!  Code Original Author:
! 
!    Yingyi Liu on Sept 7, 2013
! 
!  Modified on:
! 
!    July 21, 2016
! 
!  Reference:
! 
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!  Parameters:
!       Input:   R --- horizontal distance of the source point and the field point
!                WVN --- The input wave number
!                NO --- the term number to be calculated in Linton's expansion
!                T ---  integration variable
!       Output:  F1 --- value of expansion coefficient by integral representation
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ==================================================================================
 
       REAL*8 FUNCTION F1(R,WVN,NO,T)
       
       IMPLICIT NONE
       INTEGER NO
       REAL*8,INTENT(IN)::R,WVN,T
       REAL*8 PI
       
       DATA  PI/3.141592653589793D0/
        
       IF (DABS(T).LT.1.D-8) THEN
             
        F1=0.D0
        
       ELSE
      
        IF (NO.EQ.1) THEN
            
        F1=DEXP(-R**2/4.D0/T+WVN**2*T)/4.D0/PI/T
    
        ELSE
            
        F1=DEXP(-R**2/4.D0/T-WVN**2*T)/4.D0/PI/T
        
        ENDIF
        
       ENDIF

      
       RETURN
       END FUNCTION F1
       
! ==================================================================================
!       Purpose: This program computes derivative of the expansion coefficients 
!                in Linton's method by integral form.
!
!  License:
! 
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
! 
!  Code Original Author:
! 
!    Yingyi Liu on Sept 7, 2013
! 
!  Modified on:
! 
!    July 21, 2016
! 
!  Reference:
! 
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!  Parameters:
!       Input:   R --- horizontal distance of the source point and the field point
!                WVN --- The input wave number
!                NO --- the term number to be calculated in Linton's expansion
!                T ---  integration variable
!       Output:  F2 --- derivative value of the expansion coefficient by integral 
!                        representation
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ==================================================================================

       REAL*8 FUNCTION F2(R,WVN,NO,T)
       

       IMPLICIT NONE
       INTEGER NO
       REAL*8,INTENT(IN)::R,WVN,T
       REAL*8 PI
       
       DATA  PI/3.141592653589793D0/
       
       IF (DABS(T).LT.1.D-8) THEN
             
        F2=0.D0
        
       ELSE
          
        IF (NO.EQ.1) THEN
             
         F2=-R*DEXP(-R**2/4.D0/T+WVN**2*T)/8.D0/PI/T**2
        
        ELSE
            
         F2=-R*DEXP(-R**2/4.D0/T-WVN**2*T)/8.D0/PI/T**2
        
        ENDIF
          
       ENDIF
      
       RETURN
       END FUNCTION F2
       
! ==================================================================================
!       Purpose: This program computes the value of the survival integral 
!                in L1 function in Linton's method.
! 
!  License:
! 
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
! 
!  Code Original Author:
!
!    Yingyi Liu on Sept 7, 2013
!
!  Modified on:
! 
!    July 21, 2016
! 
!  Reference:
! 
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!  Parameters:
!       Input:   V --- wave number in deep water , i.e., V= w^2/g
!                R --- horizontal distance of the source point and the field point
!                ZF,ZP --- Z coordinates of the source point and the field point
!                H --- water depth (h>0)
!                T ---  integration variable
!       Output:  G1 --- value of the survival integral in L1 in Linton's  
!                       representation
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ==================================================================================

       REAL*8 FUNCTION G1(V,R,ZF,ZP,H,T)
       
       IMPLICIT NONE
       REAL*8,INTENT(IN)::V,R,ZF,ZP,H,T
       INTEGER I
       REAL*8 SUM,VAL(4)
!       REAL*8,EXTERNAL::ERFCC
       
       IF (DABS(T).LT.1.D-8) THEN

        G1=0.D0
        
       ELSE
          
        CALL CHI(ZF,ZP,H,VAL)
         
        SUM=0.D0
        DO I=1,4
         SUM=SUM+DEXP(-V*VAL(I))*ERFCC(VAL(I)/2.D0/T-V*T)
        ENDDO
          
        G1=DEXP(V**2*T**2-R**2/4.D0/T**2)*SUM/T
          
       ENDIF
      
        RETURN
        END FUNCTION G1

! ==================================================================================
!       Purpose: This program computes derivative of the survival integral 
!                in L1 function with respect to R in Linton's method.
! 
!  License:
! 
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
! 
!  Code Original Author:
! 
!    Yingyi Liu on Sept 7, 2013
! 
!  Modified on:
! 
!    July 21, 2016
! 
!  Reference:
! 
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!  Parameters:
!       Input:   V --- wave number in deep water , i.e., V= w^2/g
!                R --- horizontal distance of the source point and the field point
!                ZF,ZP --- Z coordinates of the source point and the field point
!                H --- water depth (h>0)
!                T ---  integration variable
!       Output:  G2 --- derivative value of the survival integral in L1 with respect   
!                       to R in Linton's representation
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ==================================================================================
 
       REAL*8 FUNCTION G2(V,R,ZF,ZP,H,T)
       

       IMPLICIT NONE
       REAL*8,INTENT(IN)::V,R,ZF,ZP,H,T
       INTEGER I
       REAL*8 SUM,VAL(4)
!       REAL*8,EXTERNAL::ERFCC
       
       IF (DABS(T).LT.1.D-8) THEN
             
        G2=0.D0
        
       ELSE
          
        CALL CHI(ZF,ZP,H,VAL)
         
        SUM=0.D0
        DO I=1,4
         SUM=SUM+DEXP(-V*VAL(I))*ERFCC(VAL(I)/2.D0/T-V*T)
        ENDDO       
          
        G2=R/2.D0/T**3*DEXP(V**2*T**2-R**2/4.D0/T**2)*SUM
   
       ENDIF
      
       RETURN
       END FUNCTION G2
        
! ==================================================================================
!       Purpose: This program computes derivative of the survival integral 
!                in L1 function with respect to z in Linton's method.
! 
!  License:
! 
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
! 
!  Code Original Author:
! 
!    Yingyi Liu on Sept 7, 2013
! 
!  Modified on:
! 
!    July 21, 2016
! 
!  Reference:
! 
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!  Parameters:
!       Input:   V --- wave number in deep water , i.e., V= w^2/g
!                R --- horizontal distance of the source point and the field point
!                ZF,ZP --- Z coordinates of the source point and the field point
!                H --- water depth (h>0)
!                T ---  integration variable
!       Output:  G3 --- derivative value of the survival integral in L1 with respect   
!                       to z in Linton's representation
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ==================================================================================
 
       REAL*8 FUNCTION G3(V,R,ZF,ZP,H,T)
       
       IMPLICIT NONE
       REAL*8,INTENT(IN)::V,R,ZF,ZP,H,T
       INTEGER I
       REAL*8 SUM,VAL(4),DVAL(4)
!       REAL*8,EXTERNAL::ERFCC,DERFCC
       
       IF (DABS(T).LT.1.D-8) THEN
             
        G3=0.D0
        
       ELSE 
          
        CALL CHI(ZF,ZP,H,VAL)
        CALL DCHI(DVAL)
         
        SUM=0.D0
        DO I=1,4
         SUM=SUM-V*DVAL(I)*DEXP(-V*VAL(I))*ERFCC(VAL(I)/2.D0/T-V*T)    &
             +DEXP(-V*VAL(I))*DERFCC(VAL(I)/2.D0/T-V*T)*DVAL(I)/2.D0/T
        ENDDO 
          
        G3=DEXP(V**2*T**2-R**2/4.D0/T**2)*SUM/T
        
       ENDIF       
    
        
       RETURN
       END FUNCTION G3
!
!    ===========================================================
!      Functions 1/dsqrt(R^2+chi(1,i)^2) and their derivatives
!         Code Original Author: Yingyi Liu   2013.09.07    
!    ===========================================================

       SUBROUTINE RCHI(R,ZF,ZP,H,RO,DROR,DROZ)
       
       IMPLICIT NONE

       INTEGER I
       REAL*8 R,ZF,ZP,H
       REAL*8 RO(4),DROR(4),DROZ(4),VAL(4)
      
       
       CALL CHI(ZF,ZP,H,VAL)
        
       DO I=1,4
           
       RO(I)=DSQRT(R**2+VAL(I)**2)
       DROR(I)=R/DSQRT(R**2+VAL(I)**2)
       DROZ(I)=VAL(I)*(-1.D0)**I/DSQRT(R**2+VAL(I)**2)
       
       ENDDO
       
       RETURN
       END SUBROUTINE RCHI
!
!    ===========================================================
!                        Function Chi(1,i) 
!         Code Original Author: Yingyi Liu   2013.09.07    
!    ===========================================================
  
       SUBROUTINE CHI(ZF,ZP,H,VAL)
       
       IMPLICIT NONE
       REAL*8 ZF,ZP,H,VAL(4)
       
       VAL(1)=-ZP-ZF
       VAL(2)=2.D0*H-ZP+ZF
       VAL(3)=2.D0*H+ZP-ZF
       VAL(4)=4.D0*H+ZP+ZF
      
       RETURN
       END SUBROUTINE CHI
!
!    ===========================================================
!       The derivative of function Chi(1,i) wih respect to z
!         Code Original Author: Yingyi Liu   2013.09.07    
!    ===========================================================

       SUBROUTINE DCHI(DVAL)
       
       IMPLICIT NONE
       REAL*8 DVAL(4)
       
       DVAL(1)=-1.D0
       DVAL(2)=1.D0
       DVAL(3)=-1.D0
       DVAL(4)=1.D0
      
       RETURN
       END SUBROUTINE DCHI

!
!    ===========================================================
!                         Function Nm
!         Code Original Author: Yingyi Liu   2013.09.07    
!    ===========================================================
       
       FUNCTION NM(H,WVN)
       
       REAL*8 H
       COMPLEX*16 NM,WVN

       NM=H/2.D0*(1.D0+CDSIN(2.D0*WVN*H)/(2.D0*WVN*H))

       RETURN
       END FUNCTION NM
!
!    ===========================================================
!          Derivative of the complementary error function
!         Code Original Author: Yingyi Liu   2013.09.07    
!    ===========================================================
       
       FUNCTION DERFCC(X)
       
       REAL*8 DERFCC,X
       REAL*8 PI
       
       DATA  PI/3.141592653589793D0/
       
       ! X*X in place of X**2.D0, which called the general power routine
       DERFCC=-2.D0/DSQRT(PI)*DEXP(-X*X)

       RETURN
       END FUNCTION DERFCC

!
!    ===========================================================
!             The complementary error function erfc(x)
!         Code Original Author: Yingyi Liu   2013.09.07
!    ===========================================================
! The Fortran 2008 intrinsic ERFC in place of 1 - ERROR(X): ERROR sums a power series of up to 50 terms below
! |X| = 3.5 (a third of the run time of the finite-depth Green function on the OC3 spar, December 2026), and 1 - erf
! loses the relative accuracy of erfc for large X (ERROR's 12-term asymptotic series and the cancellation). ERROR is
! kept in FinGrnExtSubs.f90.

       FUNCTION ERFCC(X)
       REAL*8 ERFCC,X

       ERFCC=ERFC(X)

       RETURN
       END FUNCTION ERFCC
       


! ==================================================================================
!       Purpose: This program computes the 1D integral value of an external 
!                integrand function in a finite interval (A,B) using standard 
!                Kronrod extension of Gauss-Lengendre rule,  here using the 
!                commonly used standard pair (G7,K15).
!
!  License:
! 
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
! 
!  Code Original Author:
! 
!    Yingyi Liu on June 2, 2012
! 
!  Modified on:
! 
!    July 21, 2016
! 
!  Reference:
! 
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!    Yingyi Liu, Ying Gou, Bin Teng, Shigeo Yoshida
!    An Extremely Efficient Boundary Element Method for Wave Interaction with Long 
!    Cylindrical Structures Based on Free-Surface Green's Functions.
!    Computation, 4(2016), 36
!
!  Parameters:
!       Input:   V,R,ZF,ZP,H --- variables of the integrated function, should be 
!                        changed by the user when he/she uses this program separately 
!                        from this library for other purpose.
!                A,B --- the two end-points of the interval (A,B).
!                FUNTAG --- a flag for indicating which function components to be integrated.
!  Ext. Routine: FUN --- the external subroutine of the function integrand to be integrated,
!                        this should be specified by the user when he/she uses this program
!                        separately from this library for other purpose.
!       Output:  GK_INT --- the integral value calculated by Gauss-Kronrod rule,
!                           which is the final output and more accurate.
!                ERR --- the error estimate of this integration within interval (A,B).
!
!  Passed Variables:
!                XGQ(7),WGQ(7) --- the abscissas and weights for the Gauss rule.
!                XKQ(15),WKQ(15) --- the abscissas and weights for the Gauss-Kronrod rule.
!                G_INT --- the integral value calculated by Gauss rule.
!                STF(7) ---  the stored integrand function value calculated by Gauss rule,
!                            which can be reused by the Gauss-Kronrod rule.
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ==================================================================================
       
       SUBROUTINE GK_INTEGF(V,R,ZF,ZP,H,A,B,GK_INT,ERR,FUNTAG) 

       IMPLICIT NONE
       INTEGER,INTENT(IN)::FUNTAG
       REAL*8,INTENT(IN)::V,R,ZF,ZP,H,A,B
       REAL*8,INTENT(OUT)::GK_INT,ERR
!       REAL*8,EXTERNAL::FUNF
       INTEGER I
       REAL*8 XGQ(7),WGQ(7),XKQ(15),WKQ(15),STF(7),G_INT
       
              
! ** matrix XGQ store the Gauss-Legendre sampling points(7)
!   
        DATA XGQ/-0.949107912342759D0,-0.741531185599394D0,     &
                 -0.405845151377397D0, 0.000000000000000D0,     &
                  0.405845151377397D0, 0.741531185599394D0,     &
                  0.949107912342759D0/ 
!
! ** matrix WGQ store the Gauss-Legendre weighting factors
!
        DATA WGQ/ 0.129484966168870D0, 0.279705391489277D0,     &
                  0.381830050505119D0, 0.417959183673469D0,     &
                  0.381830050505119D0, 0.279705391489277D0,     &
                  0.129484966168870D0/
!
! ** matrix XKQ store the Kronrod sampling points(15) 
!   
        DATA XKQ/-0.991455371120813D0,-0.949107912342759D0,     &
                 -0.864864423359769D0,-0.741531185599394D0,     &
                 -0.586087235467691D0,-0.405845151377397D0,     &
                 -0.207784955007898D0, 0.000000000000000D0,     &
                  0.207784955007898D0, 0.405845151377397D0,     &   
                  0.586087235467691D0, 0.741531185599394D0,     &
                  0.864864423359769D0, 0.949107912342759D0,     &
                  0.991455371120813D0/ 
!
! ** matrix WKQ store the weighting factors for the Kronrod 
!    sampling points 
!
        DATA WKQ/ 0.022935322010529D0, 0.063092092629979D0,     &
                  0.104790010322250D0, 0.140653259715525D0,     &
                  0.169004726639267D0, 0.190350578064785D0,     &
                  0.204432940075298D0, 0.209482141084728D0,     &
                  0.204432940075298D0, 0.190350578064785D0,     &
                  0.169004726639267D0, 0.140653259715525D0,     &
                  0.104790010322250D0, 0.063092092629979D0,     &
                  0.022935322010529D0/ 

        G_INT=0.0D0
        DO I=1,7
         STF(I)=FUNF(V,R,ZF,ZP,H,1/2.0D0*(B+A+(B-A)*XGQ(I)),FUNTAG)
         G_INT=G_INT+WGQ(I)*(B-A)/2.0D0*STF(I)
        END DO

        GK_INT=0.0D0
        DO I=1,15
         IF (MOD(I,2)==0) THEN
           GK_INT=GK_INT+WKQ(I)*(B-A)/2.0D0*STF(I/2)
         ELSE
         GK_INT=GK_INT+WKQ(I)*(B-A)/2.0D0*FUNF(V,R,ZF,ZP,H,1/2.0D0*(B+A+(B-A)*XKQ(I)),FUNTAG)
         ENDIF
       END DO
          ERR=(200.0D0*DABS(GK_INT-G_INT))**(1.5D0)

       RETURN
      END SUBROUTINE GK_INTEGF


! ==================================================================================
!       Purpose: This program using an adaptive quadrature method to compute the 
!                integral value of an external integrand function in a finite  
!                interval (A,B) by automatically deviding the interval into halves  
!                and continuously calling the Gauss-Kronrod subroutine in order 
!                to finally meet the requested accuracy Eps. 
! 
!  License:
! 
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
! 
!  Code Original Author:
!
!    Yingyi Liu on June 2, 2012
! 
!  Modified on:
! 
!    July 21, 2016
! 
!  Reference:
! 
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!    Yingyi Liu, Ying Gou, Bin Teng, Shigeo Yoshida
!    An Extremely Efficient Boundary Element Method for Wave Interaction with Long 
!    Cylindrical Structures Based on Free-Surface Green's Functions.
!    Computation, 4(2016), 36
!
!  Parameters:
!       Input:   V,R,ZF,ZP,H --- variables of the integrated function, should be 
!                        changed by the user when he/she uses this program separately 
!                        from this library for other purpose.
!                A,B --- the two end-points of the interval (A,B). 
!                EPS --- the requested tolerance for the integration.
!                FUNTAG --- a flag for indicating which function components to be integrated.
!  Ext. Routine: GK_INTEG --- the external subroutine of Gauss-Kronrod rule, this should be 
!                        modified a little by the user when he/she uses this program
!                        separately from this library for other purpose.
!       Output:  ANS --- the result of integration.
!
!  Passed Variables:
!                GK_INT --- the integral value calculated by subroutine GK_INTEG.
!                ERR ---  the error estimate calculated by subroutine GK_INTEG.
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ==================================================================================

       RECURSIVE FUNCTION AQUADF(V,R,ZF,ZP,H,A,B,EPS,FUNTAG) RESULT(ANS)
        
       IMPLICIT NONE
       REAL*8,INTENT(IN)::V,R,ZF,ZP,H,A,B,EPS
       INTEGER,INTENT(IN)::FUNTAG
       REAL*8 GK_INT,ERR,ANS

       ANS=0.0D0
       CALL GK_INTEGF(V,R,ZF,ZP,H,A,B,GK_INT,ERR,FUNTAG)
           
       IF (ERR>EPS.AND.DABS(A-B)>EPS) THEN
         ANS=ANS+AQUADF(V,R,ZF,ZP,H,A,(A+B)/2.0D0,EPS,FUNTAG)+AQUADF(V,R,ZF,ZP,H,(A+B)/2.0D0,B,EPS,FUNTAG)
       ELSE
          ANS=ANS+GK_INT
       ENDIF
        
       RETURN
       END FUNCTION AQUADF
       
       
       
! ==================================================================================
!       Purpose: This program computes the 1D integral value of an external 
!                integrand function in a finite interval (A,B) using standard 
!                Kronrod extension of Gauss-Lengendre rule,  here using the 
!                commonly used standard pair (G7,K15).
! 
!  License:
! 
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
! 
!  Code Original Author:
! 
!    Yingyi Liu on June 2, 2012
! 
!  Modified on:
! 
!    July 21, 2016
! 
!  Reference:
! 
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!    Yingyi Liu, Ying Gou, Bin Teng, Shigeo Yoshida
!    An Extremely Efficient Boundary Element Method for Wave Interaction with Long 
!    Cylindrical Structures Based on Free-Surface Green's Functions.
!    Computation, 4(2016), 36
!
!  Parameters:
!       Input:   R,WVN,NO --- variables of the integrated function, should be 
!                        changed by the user when he/she uses this program separately 
!                        from this library for other purpose.
!                A,B --- the two end-points of the interval (A,B).
!                FUNTAG --- a flag for indicating which function components to be integrated.
!  Ext. Routine: FUN --- the external subroutine of the function integrand to be integrated,
!                        this should be specified by the user when he/she uses this program
!                        separately from this library for other purpose.
!       Output:  GK_INT --- the integral value calculated by Gauss-Kronrod rule,
!                           which is the final output and more accurate.
!                ERR --- the error estimate of this integration within interval (A,B).
!
!  Passed Variables:
!                XGQ(7),WGQ(7) --- the abscissas and weights for the Gauss rule.
!                XKQ(15),WKQ(15) --- the abscissas and weights for the Gauss-Kronrod rule.
!                G_INT --- the integral value calculated by Gauss rule.
!                STF(7) ---  the stored integrand function value calculated by Gauss rule,
!                            which can be reused by the Gauss-Kronrod rule.
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ==================================================================================
       
       SUBROUTINE GK_INTEG(R,WVN,NO,A,B,GK_INT,ERR,FUNTAG) 

        IMPLICIT NONE
        INTEGER,INTENT(IN)::NO,FUNTAG
        REAL*8,INTENT(IN)::R,WVN,A,B
        REAL*8,INTENT(OUT)::GK_INT,ERR
!        REAL*8,EXTERNAL::FUN
        INTEGER I
        REAL*8 XGQ(7),WGQ(7),XKQ(15),WKQ(15),STF(7),G_INT
      
              
! ** matrix XGQ store the Gauss-Legendre sampling points(7)
!   
        DATA XGQ/-0.949107912342759D0,-0.741531185599394D0,     &
                 -0.405845151377397D0, 0.000000000000000D0,     &
                  0.405845151377397D0, 0.741531185599394D0,     &
                  0.949107912342759D0/ 
!
! ** matrix WGQ store the Gauss-Legendre weighting factors
!
        DATA WGQ/ 0.129484966168870D0, 0.279705391489277D0,     &
                  0.381830050505119D0, 0.417959183673469D0,     &
                  0.381830050505119D0, 0.279705391489277D0,     &
                  0.129484966168870D0/
!
! ** matrix XKQ store the Kronrod sampling points(15) 
!   
        DATA XKQ/-0.991455371120813D0,-0.949107912342759D0,     &
                 -0.864864423359769D0,-0.741531185599394D0,     &
                 -0.586087235467691D0,-0.405845151377397D0,     &
                 -0.207784955007898D0, 0.000000000000000D0,     &
                  0.207784955007898D0, 0.405845151377397D0,     &
                  0.586087235467691D0, 0.741531185599394D0,     &
                  0.864864423359769D0, 0.949107912342759D0,     &
                  0.991455371120813D0/ 
!
! ** matrix WKQ store the weighting factors for the Kronrod 
!    sampling points 
!
        DATA WKQ/ 0.022935322010529D0, 0.063092092629979D0,     &
                  0.104790010322250D0, 0.140653259715525D0,     &
                  0.169004726639267D0, 0.190350578064785D0,     &
                  0.204432940075298D0, 0.209482141084728D0,     &
                  0.204432940075298D0, 0.190350578064785D0,     &
                  0.169004726639267D0, 0.140653259715525D0,     &
                  0.104790010322250D0, 0.063092092629979D0,     &
                  0.022935322010529D0/ 

        G_INT=0.0D0
        DO I=1,7
         STF(I)=FUN(R,WVN,NO,1/2.0D0*(B+A+(B-A)*XGQ(I)),FUNTAG)
         G_INT=G_INT+WGQ(I)*(B-A)/2.0D0*STF(I)
        END DO

        GK_INT=0.0D0
        DO I=1,15
         IF (MOD(I,2)==0) THEN
           GK_INT=GK_INT+WKQ(I)*(B-A)/2.0D0*STF(I/2)
         ELSE
         GK_INT=GK_INT+WKQ(I)*(B-A)/2.0D0*FUN(R,WVN,NO,1/2.0D0*(B+A+(B-A)*XKQ(I)),FUNTAG)
         ENDIF
       END DO

       ERR=(200.0D0*DABS(GK_INT-G_INT))**(1.5D0)
        
       RETURN
       END SUBROUTINE GK_INTEG


! ==================================================================================
!       Purpose: This program using an adaptive quadrature method to compute the 
!                integral value of an external integrand function in a finite  
!                interval (A,B) by automatically deviding the interval into halves  
!                and continuously calling the Gauss-Kronrod subroutine in order 
!                to finally meet the requested accuracy Eps. 
! 
!  License:
! 
!    This routine is part of FinGreen3D.
!
!    FinGreen3D is a free software package: you can redistribute it and/or modify it
!    under the terms of the GNU Lesser General Public License as published by the
!    Free Software Foundation, either version 3 of the License, or (at your option) 
!    any later version.
!
!    You should have received a copy of the GNU General Public License (either V3  
!    or later), along with FinGreen3D. If not, see <http://www.gnu.org/licenses/>.
! 
!  Code Original Author:
! 
!    Yingyi Liu on June 2, 2012
! 
!  Modified on:
! 
!    July 21, 2016
! 
!  Reference:
! 
!    Yingyi Liu et al. A reliable open-source package for performance evaluation of 
!    floating renewable energy systems in coastal and offshore regions. Energy Conversion
!    and management, 2018
!
!    Yingyi Liu, Ying Gou, Bin Teng, Shigeo Yoshida
!    An Extremely Efficient Boundary Element Method for Wave Interaction with Long 
!    Cylindrical Structures Based on Free-Surface Green's Functions.
!    Computation, 4(2016), 36
!
!  Parameters:
!       Input:   R,WVN,NO --- variables of the integrated function, should be 
!                        changed by the user when he/she uses this program separately 
!                        from this library for other purpose.
!                A,B --- the two end-points of the interval (A,B). 
!                EPS --- the requested tolerance for the integration.
!                FUNTAG --- a flag for indicating which function components to be integrated.
!  Ext. Routine: GK_INTEG --- the external subroutine of Gauss-Kronrod rule, this should be 
!                        modified a little by the user when he/she uses this program
!                        separately from this library for other purpose.
!       Output:  ANS --- the result of integration.
!
!  Passed Variables:
!                GK_INT --- the integral value calculated by subroutine GK_INTEG.
!                ERR ---  the error estimate calculated by subroutine GK_INTEG.
!
!  Contributors list:
!         Yingyi Liu
!         to be continued...
!
! ==================================================================================

       RECURSIVE FUNCTION AQUAD(R,WVN,NO,A,B,EPS,FUNTAG) RESULT(ANS)

        IMPLICIT NONE     
        REAL*8,INTENT(IN)::R,WVN,A,B,EPS
        INTEGER,INTENT(IN)::NO,FUNTAG
        REAL*8 GK_INT,ERR,ANS

       ANS=0.0D0
       CALL GK_INTEG(R,WVN,NO,A,B,GK_INT,ERR,FUNTAG)
        
       IF (ERR>EPS.AND.DABS(A-B)>EPS) THEN
         ANS=ANS+AQUAD(R,WVN,NO,A,(A+B)/2.0D0,EPS,FUNTAG)+AQUAD(R,WVN,NO,(A+B)/2.0D0,B,EPS,FUNTAG)
       ELSE
          ANS=ANS+GK_INT
       ENDIF
        
       RETURN
       END FUNCTION AQUAD
!-------------------------------------------------------------------------------
!> GK_INTEGF for the integrands of LINTON at once (FUNTAG 1, 2, 3, and 4 = the z-derivative of tag 3 taken at the
!> other point, ZP, used by the reciprocal pair): the nodes, CHI, the exponentials and ERFCC are shared, each integrand
!> is formed as in G1, G2, G3. Its own result and error for each tag. The four DEXP(-V*VAL(J)) do not depend on the
!> node and are formed once per interval (the same values as per node).
       SUBROUTINE GK_INTEGF3(V,R,ZF,ZP,H,A,B,GK_INT,ERR)
       IMPLICIT NONE
       REAL*8,INTENT(IN)::V,R,ZF,ZP,H,A,B
       REAL*8,INTENT(OUT)::GK_INT(4),ERR(4)
       INTEGER I
       REAL*8 XGQ(7),WGQ(7),XKQ(15),WKQ(15),STF(4,7),G_INT(4),F(4),VAL(4),DVAL(4),DVALP(4),EVJ(4)
        DATA XGQ/-0.949107912342759D0,-0.741531185599394D0,     &
                 -0.405845151377397D0, 0.000000000000000D0,     &
                  0.405845151377397D0, 0.741531185599394D0,     &
                  0.949107912342759D0/
        DATA WGQ/ 0.129484966168870D0, 0.279705391489277D0,     &
                  0.381830050505119D0, 0.417959183673469D0,     &
                  0.381830050505119D0, 0.279705391489277D0,     &
                  0.129484966168870D0/
        DATA XKQ/-0.991455371120813D0,-0.949107912342759D0,     &
                 -0.864864423359769D0,-0.741531185599394D0,     &
                 -0.586087235467691D0,-0.405845151377397D0,     &
                 -0.207784955007898D0, 0.000000000000000D0,     &
                  0.207784955007898D0, 0.405845151377397D0,     &
                  0.586087235467691D0, 0.741531185599394D0,     &
                  0.864864423359769D0, 0.949107912342759D0,     &
                  0.991455371120813D0/
        DATA WKQ/ 0.022935322010529D0, 0.063092092629979D0,     &
                  0.104790010322250D0, 0.140653259715525D0,     &
                  0.169004726639267D0, 0.190350578064785D0,     &
                  0.204432940075298D0, 0.209482141084728D0,     &
                  0.204432940075298D0, 0.190350578064785D0,     &
                  0.169004726639267D0, 0.140653259715525D0,     &
                  0.104790010322250D0, 0.063092092629979D0,     &
                  0.022935322010529D0/
        CALL CHI(ZF,ZP,H,VAL)
        CALL DCHI(DVAL)
        ! d VAL(J)/d ZP: VAL = (-ZP-ZF, 2H-ZP+ZF, 2H+ZP-ZF, 4H+ZP+ZF)
        DVALP = (/-1.D0, -1.D0, 1.D0, 1.D0/)
        DO I=1,4
          EVJ(I)=DEXP(-V*VAL(I))
        ENDDO
        G_INT=0.0D0
        DO I=1,7
         CALL G123(1/2.0D0*(B+A+(B-A)*XGQ(I)),STF(:,I))
         G_INT=G_INT+WGQ(I)*(B-A)/2.0D0*STF(:,I)
        END DO
        GK_INT=0.0D0
        DO I=1,15
         IF (MOD(I,2)==0) THEN
           GK_INT=GK_INT+WKQ(I)*(B-A)/2.0D0*STF(:,I/2)
         ELSE
           CALL G123(1/2.0D0*(B+A+(B-A)*XKQ(I)),F)
           GK_INT=GK_INT+WKQ(I)*(B-A)/2.0D0*F
         ENDIF
        END DO
        ERR=(200.0D0*DABS(GK_INT-G_INT))**(1.5D0)
       CONTAINS
        SUBROUTINE G123(T,G)
        REAL*8,INTENT(IN)::T
        REAL*8,INTENT(OUT)::G(4)
        INTEGER J
        REAL*8 S1,S3,S4,EV,X,EF,DEF,EX
        IF (DABS(T).LT.1.D-8) THEN
          G=0.D0
          RETURN
        ENDIF
        S1=0.D0
        S3=0.D0
        S4=0.D0
        DO J=1,4
          EV=EVJ(J)
          X=VAL(J)/2.D0/T-V*T
          EF=ERFCC(X)
          DEF=DERFCC(X)
          S1=S1+EV*EF
          S3=S3-V*DVAL(J)*EV*EF+EV*DEF*DVAL(J)/2.D0/T
          S4=S4-V*DVALP(J)*EV*EF+EV*DEF*DVALP(J)/2.D0/T
        ENDDO
        EX=DEXP(V**2*T**2-R**2/4.D0/T**2)
        G(1)=EX*S1/T
        G(2)=R/2.D0/T**3*EX*S1
        G(3)=EX*S3/T
        G(4)=EX*S4/T
        END SUBROUTINE G123
       END SUBROUTINE GK_INTEGF3

!> AQUADF for the three tags at once: each tag still active keeps the subdivision AQUADF would make for it alone
!> (split while its ERR > EPS and |A-B| > EPS), so each result is the AQUADF sum over the same intervals.
       RECURSIVE SUBROUTINE AQUADF3(V,R,ZF,ZP,H,A,B,EPS,ACT,ANS)
       IMPLICIT NONE
       REAL*8,INTENT(IN)::V,R,ZF,ZP,H,A,B,EPS
       LOGICAL,INTENT(IN)::ACT(4)
       REAL*8,INTENT(OUT)::ANS(4)
       REAL*8 GK_INT(4),ERR(4),AL(4),AR(4)
       LOGICAL SPLIT(4)
       INTEGER K
       ANS=0.0D0
       CALL GK_INTEGF3(V,R,ZF,ZP,H,A,B,GK_INT,ERR)
       DO K=1,4
         SPLIT(K)=ACT(K).AND.ERR(K)>EPS.AND.DABS(A-B)>EPS
         IF (ACT(K).AND..NOT.SPLIT(K)) ANS(K)=GK_INT(K)
       ENDDO
       IF (ANY(SPLIT)) THEN
         CALL AQUADF3(V,R,ZF,ZP,H,A,(A+B)/2.0D0,EPS,SPLIT,AL)
         CALL AQUADF3(V,R,ZF,ZP,H,(A+B)/2.0D0,B,EPS,SPLIT,AR)
         DO K=1,4
           IF (SPLIT(K)) ANS(K)=0.0D0+AL(K)+AR(K)
         ENDDO
       ENDIF
       END SUBROUTINE AQUADF3

      END MODULE FinGreen3D_Open
!*******************************************************************************
