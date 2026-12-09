!  ------------------------------------------------------------------------------------------------------
!
!    Program HAMS-MREL for the diffraction and radiation of waves
!    by 3D structures.
!
!  License:
!
!    This routine is part of HAMS-MREL.
!
!    HAMS-MREL is a free software framework: you can redistribute it and/or modify it
!    under the terms of the Apache License, Version 2.0 (the "License"); you may
!    not use these subroutines except in compliance with the License. The software
!    is distributed on an "AS IS" BASIS, WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND.
!
!    You should have received a copy of the Apache License, Version 2.0, along with
!    HAMS-MREL. If not, see <http://www.apache.org/licenses/LICENSE-2.0>.
!
!  ------------------------------------------------------------------------------------------------------
!
!  Free-surface hull panels: hull panels lying in z = 0, such as a massless disk on the internal free surface of an
!  oscillating water column, moving in a generalized mode (the moonpool lid of the WAMIT User Manual v7.6,
!  test run TEST17a). Used only when the hull mesh has such panels (N_FS > 0); without them nothing here is called.
!
!  For a source panel in z = 0 the Green function meets the free-surface condition in the source point, dG/dzeta = K G,
!  and the normal derivative of 1/r + 1/r1 vanishes there for every field point, so D_ij = K S_ij. For a field point
!  in z = 0 too, 1/r1 = 1/r, the free term is 4 pi (the image takes away the jump of the double layer), and the wave
!  part G_w has a logarithmic singularity, -2 K log R, integrated here exactly over the panel.
!-------------------------------------------------------------------------------
MODULE FreeSurfacePanels

   USE PanelMesh_mod, ONLY: XYZ,XYZ_P,NCN,NCON,DS,PNSZ,GEONRM_P
   USE SingularIntgr, ONLY: SGLINTBD_TRI,SGLINTBD_QUAD,IMAGE_TERM_EXACT,WAVE_PART_PANEL
   USE INFG3D_Open, ONLY: INFGREEN3D

   IMPLICIT NONE
   PRIVATE

   PUBLIC :: FS_LOG_INTEGRAL
   PUBLIC :: FS_DETECT
   PUBLIC :: FS_SET
   PUBLIC :: FS_IS
   PUBLIC :: FS_CHECK_OPTIONS
   PUBLIC :: FS_SOURCE
   PUBLIC :: FS_WAVE_REMAINDER
   PUBLIC :: FS_RELEASE
   PUBLIC :: FS_N
   PUBLIC :: FS_WNEAR
   PUBLIC :: FS_ZNEAR

   INTEGER:: FS_N=0                        ! number of free-surface hull panels; 0: nothing here is used
   LOGICAL,ALLOCATABLE:: FS_ISFS(:)        ! FS_ISFS(j): hull panel j lies in z = 0
   REAL*8,PARAMETER:: PI2=6.283185307179586D0
   REAL*8,PARAMETER:: NEAR_SIZES=4.D0     ! log split of the wave part for in-plane pairs closer than this many sizes
   REAL*8,PARAMETER:: FS_WNEAR=4.D0       ! near-surface pairs: real part of the wave term integrated over the
                                          ! source panel (WAVE_PART_PANEL) closer than this many source panel sizes
   REAL*8,PARAMETER:: FS_ZNEAR=1.D0       ! hull-hull pairs: both points within this many source sizes of z = 0

CONTAINS

!-------------------------------------------------------------------------------
!     Free-surface panels of the single-body hull mesh (XYZ, NCN, NCON): sets FS_N and FS_ISFS.
!-------------------------------------------------------------------------------
      SUBROUTINE FS_SET(NTND,NELEM)
      INTEGER,INTENT(IN):: NTND,NELEM
      CALL FS_RELEASE
      CALL FS_DETECT(XYZ,NTND,NELEM,NCN,NCON,FS_ISFS,FS_N)
      END SUBROUTINE FS_SET

      SUBROUTINE FS_RELEASE
      IF (ALLOCATED(FS_ISFS)) DEALLOCATE(FS_ISFS)
      FS_N=0
      END SUBROUTINE FS_RELEASE

!-------------------------------------------------------------------------------
!     Hull panel J is a free-surface panel (false whenever there are none).
!-------------------------------------------------------------------------------
      LOGICAL FUNCTION FS_IS(J)
      INTEGER,INTENT(IN):: J
      FS_IS=.FALSE.
      IF (FS_N.LE.0) RETURN
      IF (.NOT.ALLOCATED(FS_ISFS)) RETURN
      IF (J.LT.1.OR.J.GT.SIZE(FS_ISFS)) RETURN
      FS_IS=FS_ISFS(J)
      END FUNCTION FS_IS

!-------------------------------------------------------------------------------
!     The v1 limits of free-surface panels: deep water, one body, no symmetry, direct LU, no lid, no dipole panels, no
!     zero- and infinite-frequency limits, no field points, first order only. OK false and a one-line MSG otherwise.
!-------------------------------------------------------------------------------
      SUBROUTINE FS_CHECK_OPTIONS(H,NBODY,NSYS,ISOLV,IRSP,NDIP,SYBO,NFP,SO_ACTIVE,OK,MSG)
      REAL*8,INTENT(IN):: H
      INTEGER,INTENT(IN):: NBODY,NSYS,ISOLV,IRSP,NDIP,SYBO,NFP
      LOGICAL,INTENT(IN):: SO_ACTIVE
      LOGICAL,INTENT(OUT):: OK
      CHARACTER(LEN=*),INTENT(OUT):: MSG
      CHARACTER(LEN=*),PARAMETER:: P=' Error: hull panels in z = 0 (free-surface panels) '

      OK=.FALSE.
      IF (H.GE.0.D0) THEN
       MSG=P//'need deep water (Waterdepth < 0).'
      ELSEIF (NBODY.NE.1) THEN
       MSG=P//'support one body only.'
      ELSEIF (NSYS.NE.1) THEN
       MSG=P//'do not support symmetry: set the hull symmetry flags to 0.'
      ELSEIF (ISOLV.NE.1) THEN
       MSG=P//'need the direct solver, ISOLV = 1.'
      ELSEIF (IRSP.NE.0) THEN
       MSG=P//'do not support the irregular-frequency lid: set If_remove_irr_freq to 0.'
      ELSEIF (NDIP.GT.0) THEN
       MSG=P//'cannot be combined with dipole panels.'
      ELSEIF (SYBO.NE.0) THEN
       MSG=P//'do not support the zero- and infinite-frequency limits: set 0_inf_frequency_limits to 0.'
      ELSEIF (NFP.GT.0) THEN
       MSG=P//'do not support field-point pressures and elevations: set Number_of_field_points to 0.'
      ELSEIF (SO_ACTIVE) THEN
       MSG=P//'are first order only: remove SecondOrder.in or switch it off.'
      ELSE
       OK=.TRUE.
       MSG=''
      ENDIF
      END SUBROUTINE FS_CHECK_OPTIONS

!-------------------------------------------------------------------------------
!     G_w(R) + 2 V log R of deep water for a field and source point both in z = 0, R the horizontal distance: smooth at
!     R = 0 (INFGREEN3D's wave part has the logarithm -2 V log R there). Evaluated at max(R, 1e-6 L), L a length scale.
!-------------------------------------------------------------------------------
      COMPLEX*16 FUNCTION FS_WAVE_REMAINDER(R,V,L)
      REAL*8,INTENT(IN):: R,V,L
      REAL*8:: RE
      COMPLEX*16:: GRN(4)
      RE=MAX(R,1.D-6*L)
      CALL INFGREEN3D(RE,0.D0,0.D0,0.D0,0.D0,0.D0,V,GRN,1)
      FS_WAVE_REMAINDER=GRN(1)-1.D0/RE+2.D0*V*LOG(RE)
      END FUNCTION FS_WAVE_REMAINDER

!-------------------------------------------------------------------------------
!     One entry of CALGREEN for a free-surface source panel JEL and field point IEL (XF, already the symmetry image;
!     NSYS = 1 here). Returns SIJ, DIJ, GRN in CALGREEN's form, so that the users (BODINT_LEFT, RBC_RIGHT, DBC_RIGHT)
!     get S = int_Sj G dS and D = int_Sj dG/dn dS = V S from them:
!       FLAG = 1: SIJ + GRN(1) DS = S, DIJ = 0, GRN(2:4) DS . n_j = V S (+ 2 pi for IEL = JEL in z = 0, which makes the
!                 free term 4 pi);
!       FLAG = 0: GRN(1) DS = S, GRN(2:4) DS . n_j = V S.
!     S: field point below z = 0: the usual integrals (SGLINTBD, IMAGE_TERM_EXACT for FLAG = 1, one-point wave part).
!     Field point in z = 0: int 1/r1 = int 1/r, and the wave part split as int (G_w + 2V log R) dS - 2V int log R dS
!     for pairs closer than NEAR_SIZES panel sizes (the first at the centroid, the second exact, FS_LOG_INTEGRAL).
!-------------------------------------------------------------------------------
      SUBROUTINE FS_SOURCE(IS,IEL,JEL,XF,V,FLAG,SIJ,DIJ,GRN)
      INTEGER,INTENT(IN):: IS,IEL,JEL,FLAG
      REAL*8,INTENT(IN):: XF(3),V
      REAL*8,INTENT(OUT):: SIJ,DIJ(3)
      COMPLEX*16,INTENT(OUT):: GRN(4)
      REAL*8:: XQ(3),DIST,R,A(4,3),NJ(3),RK,WD(1)
      COMPLEX*16:: S,W,GW(4)
      INTEGER:: K
      LOGICAL:: INPLANE

      XQ(:)=XYZ_P(JEL,:)
      DIST=SQRT((XF(1)-XQ(1))**2+(XF(2)-XQ(2))**2+(XF(3)-XQ(3))**2)
      INPLANE=FS_IS(IEL)
      SIJ=0.D0
      DIJ=0.D0
      GRN=CMPLX(0.D0,0.D0)

      IF (.NOT.INPLANE) THEN
       IF (FLAG.EQ.1) THEN
        IF (NCN(JEL).EQ.3) THEN
         CALL SGLINTBD_TRI(IS,IEL,JEL,SIJ,DIJ,1)
        ELSE
         CALL SGLINTBD_QUAD(IS,IEL,JEL,SIJ,DIJ,1)
        ENDIF
       ENDIF
       CALL INFGREEN3D(XQ(1),XF(1),XQ(2),XF(2),XQ(3),XF(3),V,GRN,FLAG)
       IF (FLAG.EQ.1) CALL IMAGE_TERM_EXACT(XF,XQ,V,JEL,1,GRN,SIJ,DIJ)
       IF (FLAG.EQ.1.AND.DIST.LE.FS_WNEAR*PNSZ(JEL).AND.ABS(V).GT.1.E-8.AND.ABS(V+1.D0).GT.1.E-8) THEN
        ! a hull field point next to the free-surface source panel: the real part of the wave term integrated over
        ! the panel, the imaginary part kept at the centroid (as in CALGREEN)
        WD(1)=0.D0
        CALL WAVE_PART_PANEL(XF,JEL,V,WD,1,-1.D0,GW)
        GRN(1)=DCMPLX(DBLE(GW(1))/DS(JEL),DIMAG(GRN(1)))       ! real part integrated, imaginary part one point
       ENDIF
       IF (FLAG.EQ.1) THEN
        S=SIJ+GRN(1)*DS(JEL)
       ELSE
        S=GRN(1)*DS(JEL)
       ENDIF
      ELSE
       R=SQRT((XF(1)-XQ(1))**2+(XF(2)-XQ(2))**2)
       IF (FLAG.EQ.1) THEN
        IF (NCN(JEL).EQ.3) THEN
         CALL SGLINTBD_TRI(IS,IEL,JEL,RK,DIJ,1)
        ELSE
         CALL SGLINTBD_QUAD(IS,IEL,JEL,RK,DIJ,1)
        ENDIF
        SIJ=2.D0*RK                                               ! 1/r and its image 1/r1 = 1/r
        IF (R.LE.NEAR_SIZES*PNSZ(JEL)) THEN
         A=0.D0
         DO K=1,NCN(JEL)
          A(K,:)=XYZ(NCON(JEL,K),:)
         ENDDO
         W=FS_WAVE_REMAINDER(R,V,PNSZ(JEL))*DS(JEL)-2.D0*V*FS_LOG_INTEGRAL(XF,A,NCN(JEL))
        ELSE
         W=(FS_WAVE_REMAINDER(R,V,PNSZ(JEL))-2.D0*V*LOG(R))*DS(JEL)
        ENDIF
        S=SIJ+W
       ELSE
        CALL INFGREEN3D(XQ(1),XF(1),XQ(2),XF(2),XQ(3),XF(3),V,GRN,0)
        S=GRN(1)*DS(JEL)
       ENDIF
      ENDIF

      NJ(:)=GEONRM_P(JEL,:)/SQRT(GEONRM_P(JEL,1)**2+GEONRM_P(JEL,2)**2+GEONRM_P(JEL,3)**2)
      DIJ=0.D0
      IF (FLAG.EQ.1) THEN
       GRN(1)=(S-SIJ)/DS(JEL)
      ELSE
       GRN(1)=S/DS(JEL)
      ENDIF
      W=V*S
      IF (INPLANE.AND.IEL.EQ.JEL) W=W+PI2
      GRN(2:4)=W/DS(JEL)*NJ(:)

      RETURN
      END SUBROUTINE FS_SOURCE

!-------------------------------------------------------------------------------
!     The integral of log r, r = |x - P| in the plane, over the plane panel of NN nodes A(1:NN, 1:2) (z ignored), for a
!     point P in its plane (inside, on an edge or vertex, or outside). Sum over the edges of the triangles (P, a, b):
!     (h/4) [s log(h^2 + s^2) - 3 s + 2 h atan(s/h)] from s1 to s2, h the signed distance of P to the edge line and s
!     the coordinate along the edge; the sign of h follows the node order, so either order gives the same result.
!-------------------------------------------------------------------------------
      REAL*8 FUNCTION FS_LOG_INTEGRAL(P,A,NN)
      REAL*8,INTENT(IN):: P(3),A(4,3)
      INTEGER,INTENT(IN):: NN
      INTEGER:: E,F
      REAL*8:: T(2),L,PA(2),PB(2),H,S1,S2,AREA2,TOT

      AREA2=0.D0
      DO E=1,NN
       F=MOD(E,NN)+1
       AREA2=AREA2+A(E,1)*A(F,2)-A(F,1)*A(E,2)
      ENDDO
      TOT=0.D0
      DO E=1,NN
       F=MOD(E,NN)+1
       T(:)=A(F,1:2)-A(E,1:2)
       L=SQRT(T(1)**2+T(2)**2)
       IF (L.LE.0.D0) CYCLE
       T=T/L
       PA(:)=A(E,1:2)-P(1:2)
       PB(:)=A(F,1:2)-P(1:2)
       H=PA(1)*T(2)-PA(2)*T(1)
       S1=PA(1)*T(1)+PA(2)*T(2)
       S2=PB(1)*T(1)+PB(2)*T(2)
       TOT=TOT+0.25D0*H*(EDGE_F(S2,H)-EDGE_F(S1,H))
      ENDDO
      IF (AREA2.LT.0.D0) TOT=-TOT
      FS_LOG_INTEGRAL=TOT

      RETURN
      END FUNCTION FS_LOG_INTEGRAL

      REAL*8 FUNCTION EDGE_F(S,H)
      REAL*8,INTENT(IN):: S,H
      REAL*8:: Q
      Q=H*H+S*S
      EDGE_F=-3.D0*S
      IF (Q.GT.0.D0) EDGE_F=EDGE_F+S*LOG(Q)
      IF (ABS(H).GT.0.D0) EDGE_F=EDGE_F+2.D0*H*ATAN(S/H)
      END FUNCTION EDGE_F

!-------------------------------------------------------------------------------
!     ISFS(i): every node of panel i has z = 0 (to 1e-12 m) and its normal (HAMS's: (x4 - x2) x (x3 - x1), or
!     (x1 - x2) x (x3 - x2) for a triangle; out of the fluid) points up, so the fluid is below it. A panel in z = 0 with
!     its normal down (the top of a closed body) is not one. NFS: their number.
!-------------------------------------------------------------------------------
      SUBROUTINE FS_DETECT(XYZ,NTND,NELEM,NCN,NCON,ISFS,NFS)
      INTEGER,INTENT(IN):: NTND,NELEM,NCN(:),NCON(:,:)
      REAL*8,INTENT(IN):: XYZ(:,:)
      LOGICAL,ALLOCATABLE,INTENT(OUT):: ISFS(:)
      INTEGER,INTENT(OUT):: NFS
      INTEGER:: I,K
      REAL*8:: U(2),W(2)

      ALLOCATE(ISFS(NELEM))
      NFS=0
      DO I=1,NELEM
       ISFS(I)=(NCN(I).EQ.3.OR.NCN(I).EQ.4)
       DO K=1,NCN(I)
        IF (NCON(I,K).LT.1.OR.NCON(I,K).GT.NTND) THEN
         ISFS(I)=.FALSE.
        ELSEIF (ABS(XYZ(NCON(I,K),3)).GT.1.D-12) THEN
         ISFS(I)=.FALSE.
        ENDIF
       ENDDO
       IF (.NOT.ISFS(I)) CYCLE
       IF (NCN(I).EQ.4) THEN
        U(:)=XYZ(NCON(I,4),1:2)-XYZ(NCON(I,2),1:2)
        W(:)=XYZ(NCON(I,3),1:2)-XYZ(NCON(I,1),1:2)
       ELSE
        U(:)=XYZ(NCON(I,1),1:2)-XYZ(NCON(I,2),1:2)
        W(:)=XYZ(NCON(I,3),1:2)-XYZ(NCON(I,2),1:2)
       ENDIF
       ISFS(I)=(U(1)*W(2)-U(2)*W(1).GT.0.D0)
       IF (ISFS(I)) NFS=NFS+1
      ENDDO

      RETURN
      END SUBROUTINE FS_DETECT

!-------------------------------------------------------------------------------
END MODULE FreeSurfacePanels
!*******************************************************************************
