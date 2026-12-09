!  ------------------------------------------------------------------------------------------------------
!                                                               
!    Program HAMS-MREL for the diffraction and radiation of waves 
!    by 3D structures.
! 
!  License:
! 
!    This routine is part of HAMS and HAMS-MREL.
!
!    HAMS-MREL is a free software framework: you can redistribute it and/or modify it 
!    under the terms of the Apache License, Version 2.0 (the "License"); you may 
!    not use these subroutines except in compliance with the License. The software
!    is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND.
!
!    You should have received a copy of the Apache License, Version 2.0, along with 
!    HAMS-MREL. If not, see <http://www.apache.org/licenses/LICENSE-2.0>.
!
!  Code Original Author:
!
!    Yingyi Liu
!
!  ------------------------------------------------------------------------------------------------------
MODULE CalGreenFunc

   USE HAMS_mod
   USE Body_mod
   USE Const_mod
   USE WaveDyn_mod
   USE PanelMesh_mod
   USE Inerfs_mod

   USE SingularIntgr
   USE INFG3D_Open
   USE FinGreen3D_Open
   USE Potentials_mod
   USE FreeSurfacePanels, ONLY: FS_IS,FS_SOURCE,FS_N,FS_WNEAR,FS_ZNEAR
   USE omp_lib
   IMPLICIT NONE

  ! ..... Public Subroutines ...................................................................................................

   PUBLIC :: CALGREEN

   
CONTAINS
!   ----------------------------------------------------------------------------
!      Calculate WAVE TERM's value of Green function for arbitrary two points                              ! This is without irregular frequencies
!   ----------------------------------------------------------------------------

      SUBROUTINE CALGREEN
      IMPLICIT NONE 
      
      INTEGER  IEL,JEL,IS,IP,IRR,FLAG
      REAL*8   XQ,YQ,ZQ,XP,YP,ZP,SIJ,DIJ(3),DIST,XFV(3),XQV(3)
      COMPLEX*16  GRN(4),DPOX,DPOY,DPOZ,GINT(4)

      IRR=1

      IF (USE_RECIPROCITY()) THEN
        CALL HULL_BLOCK_RECIP(IRR)
        RETURN
      ENDIF

!$OMP PARALLEL NUM_THREADS(NTHREAD)                                                                        ! This is the syntax for parallelization
!$OMP DO PRIVATE(IEL,JEL,IS,XQ,XP,YQ,YP,ZQ,ZP,SIJ,DIJ,GRN,GINT,FLAG,DIST,XFV,XQV) SCHEDULE(DYNAMIC,16)

      DO IEL=1, NELEM

        DO JEL=1, NELEM
            
         XQ=XYZ_P(JEL,1)     ! JEL: source point,  IEL: field point
         YQ=XYZ_P(JEL,2)
         ZQ=XYZ_P(JEL,3)

         DIST=SQRT((XYZ_P(IEL,1)-XYZ_P(JEL,1))**2+(XYZ_P(IEL,2)-XYZ_P(JEL,2))**2+(XYZ_P(IEL,3)-XYZ_P(JEL,3))**2)
         IF (DIST.LE.50.D0*PNSZ(JEL)) THEN
          FLAG=1             ! What are these flags for?
         ELSE
          FLAG=0
         ENDIF
         
        DO IS=1, NSYS

         IF (ISX.EQ.1.AND.ISY.EQ.0) THEN
          XP=SY(IS,1)*XYZ_P(IEL,1)
          YP=SX(IS,1)*XYZ_P(IEL,2)
          ZP=         XYZ_P(IEL,3)
         ELSE
          XP=SX(IS,1)*XYZ_P(IEL,1)
          YP=SY(IS,1)*XYZ_P(IEL,2)
          ZP=         XYZ_P(IEL,3)
         ENDIF

         IF (FS_IS(JEL)) THEN                                     ! free-surface source panel (FreeSurfacePanels)

          XFV(1)=XP
          XFV(2)=YP
          XFV(3)=ZP
          CALL FS_SOURCE(IS,IEL,JEL,XFV,V,FLAG,SIJ,DIJ,GRN)

         ELSE

         IF (NCN(JEL).EQ.3) THEN

          CALL SGLINTBD_TRI(IS,IEL,JEL,SIJ,DIJ,1)

         ELSEIF (NCN(JEL).EQ.4) THEN

          CALL SGLINTBD_QUAD(IS,IEL,JEL,SIJ,DIJ,1)

         ENDIF

         IF (H.LT.0.D0) THEN
           CALL INFGREEN3D(XQ,XP,YQ,YP,ZQ,ZP,V,GRN,FLAG)
         ELSE
          CALL FINGREEN3D(XQ,XP,YQ,YP,ZQ,ZP,V,WVN,NK,H,GRN,FLAG)
         ENDIF

         IF (FLAG.EQ.1) THEN
          XFV(1)=XP
          XFV(2)=YP
          XFV(3)=ZP
          XQV(1)=XQ
          XQV(2)=YQ
          XQV(3)=ZQ
          CALL IMAGE_TERM_EXACT(XFV,XQV,V,JEL,1,GRN,SIJ,DIJ)
          ! With free-surface panels: for a pair near the free surface (field point on a free-surface panel, or field
          ! point and source both within FS_ZNEAR source sizes of z = 0, closer than FS_WNEAR sizes) the real part of
          ! the wave term, with its logarithmic singularity, is integrated over the source panel (WAVE_PART_PANEL), as
          ! WAMIT does for pairs near the free surface. The imaginary part, smooth, stays at the source centroid in
          ! every row: integrating it for some rows only breaks the radiation damping (see the developer docs).
          IF (FS_N.GT.0) THEN
           IF ((FS_IS(IEL).OR.(XFV(3).GT.-FS_ZNEAR*PNSZ(JEL).AND.ZQ.GT.-FS_ZNEAR*PNSZ(JEL))).AND.                 &
               DIST.LE.FS_WNEAR*PNSZ(JEL).AND.ABS(V).GT.1.E-8.AND.ABS(V+1.D0).GT.1.E-8) THEN
            CALL WAVE_PART_PANEL(XFV,JEL,V,WVN,NK,H,GINT)
            GRN(:)=DCMPLX(DBLE(GINT(:))/DS(JEL),DIMAG(GRN(:)))      ! real part integrated, imaginary part one point
           ENDIF
          ENDIF
         ENDIF

         ENDIF

         RKBN(IEL,JEL,IS,1)=SIJ
         RKBN(IEL,JEL,IS,2)=DIJ(1)
         RKBN(IEL,JEL,IS,3)=DIJ(2)
         RKBN(IEL,JEL,IS,4)=DIJ(3)
         CGRN(IEL,JEL,IS,:)=GRN(:)
      
        ENDDO
        ENDDO
      ENDDO
        
!$OMP END DO NOWAIT
!$OMP END PARALLEL

      RETURN
      END SUBROUTINE CALGREEN 
      
!   ----------------------------------------------------------------------------
!      Calculate WAVE TERM's value of Green function for arbitray two points                                      ! This is with Irregular frequencies? IRR is 1 here as well?
!   ----------------------------------------------------------------------------

      SUBROUTINE CALGREEN_IRR
      IMPLICIT NONE
      
      INTEGER  IEL,JEL,IS,IP,IRR,FLAG
      REAL*8   XQ,YQ,ZQ,XP,YP,ZP,SIJ,DIJ(3),DIST,XFV(3),XQV(3)
      COMPLEX*16  GRN(4),DPOX,DPOY,DPOZ
      COMPLEX*16  GINT(4)
      REAL*8,PARAMETER:: WNEAR=2.D0          ! lid rows: wave part integrated over source panels closer than WNEAR panel sizes

      IRR=1

      IF (USE_RECIPROCITY()) THEN
        CALL HULL_BLOCK_RECIP(IRR)
        GOTO 10
      ENDIF
      
!$OMP PARALLEL NUM_THREADS(NTHREAD)
!$OMP DO PRIVATE(IEL,JEL,IS,XQ,XP,YQ,YP,ZQ,ZP,SIJ,DIJ,GRN,FLAG,DIST,XFV,XQV) SCHEDULE(DYNAMIC,16)
         
      DO IEL=1, NELEM

        DO JEL=1, NELEM
            
         XQ=XYZ_P(JEL,1)
         YQ=XYZ_P(JEL,2)
         ZQ=XYZ_P(JEL,3)

         DIST=SQRT((XYZ_P(IEL,1)-XYZ_P(JEL,1))**2+(XYZ_P(IEL,2)-XYZ_P(JEL,2))**2+(XYZ_P(IEL,3)-XYZ_P(JEL,3))**2)
         IF (DIST.LE.50.D0*PNSZ(JEL)) THEN
          FLAG=1
         ELSE
          FLAG=0
         ENDIF
         
        DO IS=1, NSYS

         IF (ISX.EQ.1.AND.ISY.EQ.0) THEN
          XP=SY(IS,1)*XYZ_P(IEL,1)
          YP=SX(IS,1)*XYZ_P(IEL,2)
          ZP=          XYZ_P(IEL,3)
         ELSE
          XP=SX(IS,1)*XYZ_P(IEL,1)
          YP=SY(IS,1)*XYZ_P(IEL,2)
          ZP=         XYZ_P(IEL,3)
         ENDIF

         IF (NCN(JEL).EQ.3) THEN

          CALL SGLINTBD_TRI(IS,IEL,JEL,SIJ,DIJ,IRR)

         ELSEIF (NCN(JEL).EQ.4) THEN

          CALL SGLINTBD_QUAD(IS,IEL,JEL,SIJ,DIJ,IRR)

         ENDIF 

         IF (H.LT.0.D0) THEN
           CALL INFGREEN3D(XQ,XP,YQ,YP,ZQ,ZP,V,GRN,FLAG)                                      ! Why are these called here?        
         ELSE
          CALL FINGREEN3D(XQ,XP,YQ,YP,ZQ,ZP,V,WVN,NK,H,GRN,FLAG)
         ENDIF

         IF (FLAG.EQ.1) THEN
          XFV(1)=XP
          XFV(2)=YP
          XFV(3)=ZP
          XQV(1)=XQ
          XQV(2)=YQ
          XQV(3)=ZQ
          CALL IMAGE_TERM_EXACT(XFV,XQV,V,JEL,IRR,GRN,SIJ,DIJ)
         ENDIF

         RKBN(IEL,JEL,IS,1)=SIJ
         RKBN(IEL,JEL,IS,2)=DIJ(1)
         RKBN(IEL,JEL,IS,3)=DIJ(2)
         RKBN(IEL,JEL,IS,4)=DIJ(3)
         CGRN(IEL,JEL,IS,:)=GRN(:)

        ENDDO
        ENDDO
      ENDDO
        
!$OMP END DO NOWAIT
!$OMP END PARALLEL 

10    IRR=3

!$OMP PARALLEL DO PRIVATE(IEL,JEL,IS,XQ,XP,YQ,YP,ZQ,ZP,SIJ,DIJ,GRN,GINT,FLAG,DIST,XFV,XQV) SCHEDULE(DYNAMIC,16)

      DO IEL=1, iNELEM
          
        DO IS=1, NSYS

        IF (ISX.EQ.1.AND.ISY.EQ.0) THEN
         XP=SY(IS,1)*iXYZ_P(IEL,1)
         YP=SX(IS,1)*iXYZ_P(IEL,2)
         ZP=          iXYZ_P(IEL,3)
        ELSE
         XP=SX(IS,1)*iXYZ_P(IEL,1)
         YP=SY(IS,1)*iXYZ_P(IEL,2)
         ZP=         iXYZ_P(IEL,3)
        ENDIF

        DO JEL=1, NELEM

         XQ=XYZ_P(JEL,1)
         YQ=XYZ_P(JEL,2)
         ZQ=XYZ_P(JEL,3)
         
         DIST=SQRT((XP-XQ)**2+(YP-YQ)**2+(ZP-ZQ)**2)
         IF (DIST.LE.50.D0*PNSZ(JEL)) THEN
          FLAG=1
         ELSE
          FLAG=0
         ENDIF
         
         IF (NCN(JEL).EQ.3) THEN
             
          CALL SGLINTBD_TRI(IS,IEL,JEL,SIJ,DIJ,IRR)
          
         ELSEIF (NCN(JEL).EQ.4) THEN
             
          CALL SGLINTBD_QUAD(IS,IEL,JEL,SIJ,DIJ,IRR)

         ENDIF 

         IF (H.LT.0.D0) THEN
           CALL INFGREEN3D(XQ,XP,YQ,YP,ZQ,ZP,V,GRN,FLAG)
         ELSE
          CALL FINGREEN3D(XQ,XP,YQ,YP,ZQ,ZP,V,WVN,NK,H,GRN,FLAG)
         ENDIF

         IF (FLAG.EQ.1) THEN
          XFV(1)=XP
          XFV(2)=YP
          XFV(3)=ZP
          XQV(1)=XQ
          XQV(2)=YQ
          XQV(3)=ZQ
          CALL IMAGE_TERM_EXACT(XFV,XQV,V,JEL,IRR,GRN,SIJ,DIJ)
          ! The lid point is outside the fluid, on z = 0; next to a waterline panel the wave part varies too much over
          ! the panel for its centroid value. Integrate it there (see WAVE_PART_PANEL). The limits have no wave part.
          IF (DIST.LE.WNEAR*PNSZ(JEL).AND.ABS(V).GT.1.E-8.AND.ABS(V+1.D0).GT.1.E-8) THEN
           CALL WAVE_PART_PANEL(XFV,JEL,V,WVN,NK,H,GINT)
           GRN(:)=GINT(:)/DS(JEL)
          ENDIF
         ENDIF

         PKBN(IEL,JEL,IS,1)=SIJ
         PKBN(IEL,JEL,IS,2)=DIJ(1)
         PKBN(IEL,JEL,IS,3)=DIJ(2)
         PKBN(IEL,JEL,IS,4)=DIJ(3)
         DGRN(IEL,JEL,IS,:)=GRN(:)
         
        ENDDO
        ENDDO
      ENDDO

!$OMP END PARALLEL DO

      RETURN
      END SUBROUTINE CALGREEN_IRR
!-------------------------------------------------------------------------------
!> True when the hull block may use reciprocity: finite depth at a finite, non-zero frequency (FINGREEN3D's wave part).
!> Deep water (INFGREEN3D) and the limits V = 0 and V = -1 keep the ordered loops.
      LOGICAL FUNCTION USE_RECIPROCITY()
      USE_RECIPROCITY = H.GE.0.D0.AND.ABS(V).GE.1.E-8.AND.ABS(V+1.D0).GE.1.E-8
      END FUNCTION USE_RECIPROCITY

!-------------------------------------------------------------------------------
!> The hull block of CALGREEN and CALGREEN_IRR (RKBN, CGRN) with reciprocity of the finite-depth wave part: the
!> series depends on the two points through R and the pair (ZF, ZP) only, so one evaluation gives the entry (IEL, JEL)
!> and, from the same series, the entry (JEL, IEL) (FINGREEN3D with GRNP; December 2026). Each entry keeps its own
!> FLAG (from PNSZ of its source panel), Rankine integrals (SGLINTBD) and IMAGE_TERM_EXACT, as in the ordered loop.
!> For the reflection IS, with S the sign matrix of the field point (S = S^-1, |S d| = |d|), the entry (JEL, IEL, IS)
!> is the reciprocal call of the entry (IEL, JEL, IS) with its horizontal derivatives multiplied by S.
!> Entry (IEL, JEL) is the value of the ordered loop; entry (JEL, IEL) matches it to round-off (separate sums and
!> stop tests in LINTON and EIGENE_DIRECT, in the order of the swapped call).
      SUBROUTINE HULL_BLOCK_RECIP(IRR)
      IMPLICIT NONE
      INTEGER,INTENT(IN):: IRR
      INTEGER  IEL,JEL,IS,FLAG,FLAGB
      REAL*8   XQ,YQ,ZQ,XP,YP,ZP,SIJ,DIJ(3),DIST,XFV(3),XQV(3),SA,SB
      COMPLEX*16  GRN(4),GRNB(4)

!$OMP PARALLEL NUM_THREADS(NTHREAD)
!$OMP DO PRIVATE(IEL,JEL,IS,XQ,XP,YQ,YP,ZQ,ZP,SIJ,DIJ,GRN,GRNB,FLAG,FLAGB,DIST,XFV,XQV,SA,SB) SCHEDULE(DYNAMIC,8)

      DO IEL=1, NELEM

        DO JEL=IEL, NELEM

         DIST=SQRT((XYZ_P(IEL,1)-XYZ_P(JEL,1))**2+(XYZ_P(IEL,2)-XYZ_P(JEL,2))**2+(XYZ_P(IEL,3)-XYZ_P(JEL,3))**2)
         FLAG=0
         IF (DIST.LE.50.D0*PNSZ(JEL)) FLAG=1
         FLAGB=0
         IF (DIST.LE.50.D0*PNSZ(IEL)) FLAGB=1

        DO IS=1, NSYS

         IF (ISX.EQ.1.AND.ISY.EQ.0) THEN
          SA=SY(IS,1)
          SB=SX(IS,1)
         ELSE
          SA=SX(IS,1)
          SB=SY(IS,1)
         ENDIF

! entry (IEL, JEL): JEL source, IEL field point, as in CALGREEN
         XQ=XYZ_P(JEL,1)
         YQ=XYZ_P(JEL,2)
         ZQ=XYZ_P(JEL,3)
         XP=SA*XYZ_P(IEL,1)
         YP=SB*XYZ_P(IEL,2)
         ZP=   XYZ_P(IEL,3)

         IF (NCN(JEL).EQ.3) THEN
          CALL SGLINTBD_TRI(IS,IEL,JEL,SIJ,DIJ,IRR)
         ELSEIF (NCN(JEL).EQ.4) THEN
          CALL SGLINTBD_QUAD(IS,IEL,JEL,SIJ,DIJ,IRR)
         ENDIF

         IF (JEL.EQ.IEL) THEN
          CALL FINGREEN3D(XQ,XP,YQ,YP,ZQ,ZP,V,WVN,NK,H,GRN,FLAG)
         ELSE
          CALL FINGREEN3D(XQ,XP,YQ,YP,ZQ,ZP,V,WVN,NK,H,GRN,FLAG,GRNP=GRNB,FLAGP=FLAGB)
         ENDIF

         IF (FLAG.EQ.1) THEN
          XFV=(/XP,YP,ZP/)
          XQV=(/XQ,YQ,ZQ/)
          CALL IMAGE_TERM_EXACT(XFV,XQV,V,JEL,IRR,GRN,SIJ,DIJ)
         ENDIF

         RKBN(IEL,JEL,IS,1)=SIJ
         RKBN(IEL,JEL,IS,2)=DIJ(1)
         RKBN(IEL,JEL,IS,3)=DIJ(2)
         RKBN(IEL,JEL,IS,4)=DIJ(3)
         CGRN(IEL,JEL,IS,:)=GRN(:)

         IF (JEL.EQ.IEL) CYCLE

! entry (JEL, IEL): IEL source, JEL field point. GRNB is the reciprocal call; S on its horizontal derivatives.
         GRNB(2)=SA*GRNB(2)
         GRNB(3)=SB*GRNB(3)
         XQ=XYZ_P(IEL,1)
         YQ=XYZ_P(IEL,2)
         ZQ=XYZ_P(IEL,3)
         XP=SA*XYZ_P(JEL,1)
         YP=SB*XYZ_P(JEL,2)
         ZP=   XYZ_P(JEL,3)

         IF (NCN(IEL).EQ.3) THEN
          CALL SGLINTBD_TRI(IS,JEL,IEL,SIJ,DIJ,IRR)
         ELSEIF (NCN(IEL).EQ.4) THEN
          CALL SGLINTBD_QUAD(IS,JEL,IEL,SIJ,DIJ,IRR)
         ENDIF

         IF (FLAGB.EQ.1) THEN
          XFV=(/XP,YP,ZP/)
          XQV=(/XQ,YQ,ZQ/)
          CALL IMAGE_TERM_EXACT(XFV,XQV,V,IEL,IRR,GRNB,SIJ,DIJ)
         ENDIF

         RKBN(JEL,IEL,IS,1)=SIJ
         RKBN(JEL,IEL,IS,2)=DIJ(1)
         RKBN(JEL,IEL,IS,3)=DIJ(2)
         RKBN(JEL,IEL,IS,4)=DIJ(3)
         CGRN(JEL,IEL,IS,:)=GRNB(:)

        ENDDO
        ENDDO
      ENDDO

!$OMP END DO NOWAIT
!$OMP END PARALLEL

      END SUBROUTINE HULL_BLOCK_RECIP
!-------------------------------------------------------------------------------
END MODULE CalGreenFunc
!*******************************************************************************