      SUBROUTINE mitc3p_thickness(R,S,HN,H)
C     MITC3+ geometry interpolation, Jeon et al. (2015), Eq. (1):
C     the internal director is the mean of the three nodal thickness-
C     weighted directors. With the common flat-shell director, the bubble
C     terms cancel and thickness is the linear corner interpolation.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: R,S,HN(3)
      REAL*8, INTENT(OUT) :: H
      H=(1.D0-R-S)*HN(1)+R*HN(2)+S*HN(3)
      RETURN
      END

      SUBROUTINE mitc3p_shape(R,S,F,FR,FS)
C     Corner and cubic-bubble interpolation from Lee, Lee, and Bathe (2014).
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: R,S
      REAL*8, INTENT(OUT) :: F(4),FR(4),FS(4)
      REAL*8 :: H(3),HR(3),HS(3),FB,FRB,FSB
      H(1)=1.D0-R-S
      H(2)=R
      H(3)=S
      HR(1)=-1.D0
      HR(2)=1.D0
      HR(3)=0.D0
      HS(1)=-1.D0
      HS(2)=0.D0
      HS(3)=1.D0
      FB=27.D0*R*S*(1.D0-R-S)
      FRB=27.D0*S*(1.D0-2.D0*R-S)
      FSB=27.D0*R*(1.D0-R-2.D0*S)
      F(4)=FB
      FR(4)=FRB
      FS(4)=FSB
      F(1:3)=H-FB/3.D0
      FR(1:3)=HR-FRB/3.D0
      FS(1:3)=HS-FSB/3.D0
      RETURN
      END

      SUBROUTINE mitc3p_nodal_director(XG,ROT,VBUB)
C     Approximate the internal director by the mean current nodal director.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),ROT(3,3)
      REAL*8, INTENT(OUT) :: VBUB(3)
      REAL*8 :: V1(3),V2(3),VN0(3),VN(3),DV(3,3),VAVG(3)
      REAL*8 :: AREA,NORM
      INTEGER :: I
      V1=XG(2,:)-XG(1,:)
      V2=XG(3,:)-XG(1,:)
      VN0=(/V1(2)*V2(3)-V1(3)*V2(2),
     &      V1(3)*V2(1)-V1(1)*V2(3),
     &      V1(1)*V2(2)-V1(2)*V2(1)/)
      AREA=SQRT(DOT_PRODUCT(VN0,VN0))
      IF(AREA.LE.1.D-14) THEN
        WRITE(*,*) '*ERROR in mitc3p_nodal_director: degenerate S3'
        CALL EXIT(201)
      ENDIF
      VN0=VN0/AREA
      VAVG=0.D0
      DO I=1,3
        CALL mitc3p_director_state(VN0,ROT(:,I),VN,DV)
        VAVG=VAVG+VN
      ENDDO
      NORM=SQRT(DOT_PRODUCT(VAVG,VAVG))
      IF(NORM.LE.1.D-12) THEN
        WRITE(*,*) '*ERROR in mitc3p_nodal_director: director average'
        CALL EXIT(201)
      ENDIF
      VBUB=VAVG/NORM
      RETURN
      END

      SUBROUTINE mitc3p_check_j_nl(XG,DU,ROT,VBUB,H,IFAIL)
C     Lightweight kinematic guard for NLGEOM element assembly. A failed
C     trial is reported to the assembly driver before invalid measures are
C     used by the element tangent or force calculation.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),VBUB(3),H
      INTEGER, INTENT(OUT) :: IFAIL
      REAL*8 :: RP(3),SP(3),G0(3,3),G(3,3),G0I(3,3),FDEF(3,3)
      REAL*8 :: C12(3),C23(3),C31(3),J0,JCUR,ZETA
      INTEGER :: IP,ISIDE
      IFAIL=0
      RP=(/2.D0/3.D0,1.D0/6.D0,1.D0/6.D0/)
      SP=(/1.D0/6.D0,2.D0/3.D0,1.D0/6.D0/)
      DO IP=1,3
        DO ISIDE=1,3
          IF(ISIDE.EQ.1) ZETA=-1.D0
          IF(ISIDE.EQ.2) ZETA=1.D0
          IF(ISIDE.EQ.3) ZETA=0.D0
          CALL mitc3p_tl_current_basis(XG,DU,ROT,H,RP(IP),SP(IP),
     &         ZETA,VBUB,G0,G)
          C12(1)=G0(2,2)*G0(3,3)-G0(3,2)*G0(2,3)
          C12(2)=G0(3,2)*G0(1,3)-G0(1,2)*G0(3,3)
          C12(3)=G0(1,2)*G0(2,3)-G0(2,2)*G0(1,3)
          C23(1)=G0(2,3)*G0(3,1)-G0(3,3)*G0(2,1)
          C23(2)=G0(3,3)*G0(1,1)-G0(1,3)*G0(3,1)
          C23(3)=G0(1,3)*G0(2,1)-G0(2,3)*G0(1,1)
          C31(1)=G0(2,1)*G0(3,2)-G0(3,1)*G0(2,2)
          C31(2)=G0(3,1)*G0(1,2)-G0(1,1)*G0(3,2)
          C31(3)=G0(1,1)*G0(2,2)-G0(2,1)*G0(1,2)
          J0=DOT_PRODUCT(G0(:,1),C12)
          IF(ABS(J0).LE.1.D-14) THEN
            IFAIL=2
            RETURN
          ENDIF
          G0I(1,:)=C12/J0
          G0I(2,:)=C23/J0
          G0I(3,:)=C31/J0
          FDEF=MATMUL(G,G0I)
          C12(1)=FDEF(2,2)*FDEF(3,3)-FDEF(3,2)*FDEF(2,3)
          C12(2)=FDEF(3,2)*FDEF(1,3)-FDEF(1,2)*FDEF(3,3)
          C12(3)=FDEF(1,2)*FDEF(2,3)-FDEF(2,2)*FDEF(1,3)
          JCUR=DOT_PRODUCT(FDEF(:,1),C12)
          IF(JCUR.LE.1.D-12) THEN
            IFAIL=1
            RETURN
          ENDIF
        ENDDO
      ENDDO
      RETURN
      END

      SUBROUTINE mitc3p_recover_nl(XG,DU,ROT,VBUB,H,E,NU,ST,EP,
     &     STMID,IFAIL,IELEM)
C     Isotropic form of mitc3p_recover_nl_mat.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),VBUB(3)
      REAL*8, INTENT(IN) :: H,E,NU
      REAL*8, INTENT(OUT) :: ST(6,6),EP(6,6),STMID(6,3)
      INTEGER :: IFAIL,IELEM
      REAL*8 :: SEC(49),GD,DF(5,5,3),RZF(3,3),SLIN(6,6)
      REAL*8 :: E3(5,3,3),F3(3,3,3,3)
      CALL mitc_iso_section(E,NU,SEC,GD,DF,RZF)
      CALL mitc3p_recover_nl_mat(XG,DU,ROT,VBUB,H,SEC,DF,RZF,ST,
     &     EP,STMID,SLIN,E3,F3,IFAIL,IELEM)
      RETURN
      END
      SUBROUTINE mitc3p_recover_nl_mat(XG,DU,ROT,VBUB,H,SEC,DF,RZF,
     &     ST,EP,STMID,SLIN,E3,F3,IFAIL,IELEM)
C     Recover current nonlinear shell stress and strain at both faces
C     and at the midsurface. SLIN holds the linear stress distribution
C     with the same section force and moment (bottom, top per point); for
C     one layer it is the face stress up to terms of second order in H.
C     E3, F3: strain in element axes and deformation gradient at the
C     bottom, the top and the midsurface, for mitc_layer_stress.
C     The constitutive response is second-Piola StVK; S output is Cauchy.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),VBUB(3)
      REAL*8, INTENT(IN) :: H,SEC(49),DF(5,5,3),RZF(3,3)
      REAL*8, INTENT(OUT) :: ST(6,6),EP(6,6),STMID(6,3),SLIN(6,6)
      REAL*8, INTENT(OUT) :: E3(5,3,3),F3(3,3,3,3)
      REAL*8 :: RP(3),SP(3),TM(3,3),TMG(18,18),G(3,3)
      REAL*8 :: EST(6),BM(6,20)
      REAL*8 :: SPT(5),EPSV(5),EZ(5,3),QM(3,3,0:4),SN(3),SM(3)
      REAL*8 :: G0(3,3),G0I(3,3),FDEF(3,3),J0,JCUR
      REAL*8 :: C12(3),C23(3),C31(3),SL(3,3),SREF(3,3)
      REAL*8 :: SIGMA(3,3),EL(3,3),EG(3,3),DET
      REAL*8 :: ZETA
      INTEGER :: IP,ISIDE,IDX,IFAIL,IELEM
      IFAIL=0
      RP=(/2.D0/3.D0,1.D0/6.D0,1.D0/6.D0/)
      SP=(/1.D0/6.D0,2.D0/3.D0,1.D0/6.D0/)
      CALL mitc3p_csys(XG,TM,TMG)
      ST=0.D0
      EP=0.D0
      STMID=0.D0
      QM=RESHAPE(SEC(1:45),(/3,3,5/))
      DO IP=1,3
        DO ISIDE=1,3
          IF(ISIDE.EQ.1) ZETA=-1.D0
          IF(ISIDE.EQ.2) ZETA=1.D0
          IF(ISIDE.EQ.3) ZETA=0.D0
          CALL mitc3p_tl_assumed_current(XG,DU,ROT,H,RP(IP),SP(IP),
     &         ZETA,EST,BM,VBUB)
          CALL mitc3p_tl_local_strain(XG,H,EST,RZF(1,ISIDE),
     &         EPSV,EL)
          EZ(:,ISIDE)=EPSV
          E3(:,ISIDE,IP)=EPSV
          SPT=MATMUL(DF(:,:,ISIDE),EPSV)
          CALL mitc3p_tl_current_basis(XG,DU,ROT,H,RP(IP),SP(IP),
     &         ZETA,VBUB,G0,G)
          C12(1)=G0(2,2)*G0(3,3)-G0(3,2)*G0(2,3)
          C12(2)=G0(3,2)*G0(1,3)-G0(1,2)*G0(3,3)
          C12(3)=G0(1,2)*G0(2,3)-G0(2,2)*G0(1,3)
          C23(1)=G0(2,3)*G0(3,1)-G0(3,3)*G0(2,1)
          C23(2)=G0(3,3)*G0(1,1)-G0(1,3)*G0(3,1)
          C23(3)=G0(1,3)*G0(2,1)-G0(2,3)*G0(1,1)
          C31(1)=G0(2,1)*G0(3,2)-G0(3,1)*G0(2,2)
          C31(2)=G0(3,1)*G0(1,2)-G0(1,1)*G0(3,2)
          C31(3)=G0(1,1)*G0(2,2)-G0(2,1)*G0(1,2)
          J0=DOT_PRODUCT(G0(:,1),C12)
          IF(ABS(J0).LE.1.D-14) THEN
            WRITE(*,*) '*ERROR in mitc3p_recover_nl: singular reference'
            CALL EXIT(201)
          ENDIF
          G0I(1,:)=C12/J0
          G0I(2,:)=C23/J0
          G0I(3,:)=C31/J0
          FDEF=MATMUL(G, G0I)
          F3(:,:,ISIDE,IP)=FDEF
          C12(1)=FDEF(2,2)*FDEF(3,3)-FDEF(3,2)*FDEF(2,3)
          C12(2)=FDEF(3,2)*FDEF(1,3)-FDEF(1,2)*FDEF(3,3)
          C12(3)=FDEF(1,2)*FDEF(2,3)-FDEF(2,2)*FDEF(1,3)
          JCUR=DOT_PRODUCT(FDEF(:,1),C12)
          IF(JCUR.LE.1.D-12) THEN
            IFAIL=1
            RETURN
          ENDIF
          SL=0.D0
          SL(1,1)=SPT(1)
          SL(2,2)=SPT(2)
          SL(1,2)=SPT(3)
          SL(2,1)=SPT(3)
          SL(1,3)=SPT(4)
          SL(3,1)=SPT(4)
          SL(2,3)=SPT(5)
          SL(3,2)=SPT(5)
          SREF=MATMUL(TRANSPOSE(TM),MATMUL(SL,TM))
          SIGMA=MATMUL(FDEF,MATMUL(SREF,TRANSPOSE(FDEF)))/JCUR
          EG=MATMUL(TRANSPOSE(TM),MATMUL(EL,TM))
          IF(ISIDE.LE.2) THEN
            IDX=2*(IP-1)+ISIDE
            ST(:,IDX)=(/SIGMA(1,1),SIGMA(2,2),SIGMA(3,3),
     &           SIGMA(1,2),SIGMA(1,3),SIGMA(2,3)/)
            EP(:,IDX)=(/EG(1,1),EG(2,2),EG(3,3),EG(1,2),
     &           EG(1,3),EG(2,3)/)
          ELSE
            STMID(:,IP)=(/SIGMA(1,1),SIGMA(2,2),SIGMA(3,3),
     &           SIGMA(1,2),SIGMA(1,3),SIGMA(2,3)/)
C           Strain polynomial in ZETA; section force/H and moment/H**2.
            EPSV=0.5D0*(EZ(:,2)-EZ(:,1))
            EZ(:,2)=0.5D0*(EZ(:,1)+EZ(:,2))-EZ(:,3)
            SN=MATMUL(QM(:,:,0),EZ(1:3,3))+
     &           2.D0*MATMUL(QM(:,:,1),EPSV(1:3))+
     &           4.D0*MATMUL(QM(:,:,2),EZ(1:3,2))
            SM=MATMUL(QM(:,:,1),EZ(1:3,3))+
     &           2.D0*MATMUL(QM(:,:,2),EPSV(1:3))+
     &           4.D0*MATMUL(QM(:,:,3),EZ(1:3,2))
            DO IDX=1,2
              SPT(1:3)=SN+DBLE(12*IDX-18)*SM
              SL=0.D0
              SL(1,1)=SPT(1)
              SL(2,2)=SPT(2)
              SL(1,2)=SPT(3)
              SL(2,1)=SPT(3)
              SL(1,3)=SPT(4)
              SL(3,1)=SPT(4)
              SL(2,3)=SPT(5)
              SL(3,2)=SPT(5)
              SREF=MATMUL(TRANSPOSE(TM),MATMUL(SL,TM))
              SIGMA=MATMUL(FDEF,MATMUL(SREF,TRANSPOSE(FDEF)))/JCUR
              SLIN(:,2*(IP-1)+IDX)=(/SIGMA(1,1),SIGMA(2,2),
     &             SIGMA(3,3),SIGMA(1,2),SIGMA(1,3),SIGMA(2,3)/)
            ENDDO
          ENDIF
        ENDDO
      ENDDO
      RETURN
      END

      SUBROUTINE mitc3p_tl_local_strain(XG,H,EST,RZ,EPSV,EL)
C     Convert covariant Green-Lagrange strain to the local material frame.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),H,EST(6),RZ(3)
      REAL*8, INTENT(OUT) :: EPSV(5),EL(3,3)
      REAL*8 :: P(5,5),ECOV(5)
      ECOV=(/EST(1),EST(2),2.D0*EST(4),2.D0*EST(5),2.D0*EST(6)/)
      CALL mitc3p_tl_stress_transform(XG,H,P)
      EPSV=MATMUL(P,ECOV)
      EL=0.D0
      EL(1,1)=EPSV(1)
      EL(2,2)=EPSV(2)
      EL(1,2)=0.5D0*EPSV(3)
      EL(2,1)=EL(1,2)
      EL(1,3)=0.5D0*EPSV(4)
      EL(3,1)=EL(1,3)
      EL(2,3)=0.5D0*EPSV(5)
      EL(3,2)=EL(2,3)
      EL(3,3)=DOT_PRODUCT(RZ,EPSV(1:3))
      RETURN
      END

      SUBROUTINE mitc3p_tl_current_basis_cached(XG,DU,ROT,H,R,S,ZETA,
     &     VBUB,G0,G,VNDIR,XCCACHE)
C     Reference and current covariant bases used for F=G*inverse(G0).
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,R,S,ZETA
      REAL*8, INTENT(IN) :: VBUB(3)
      REAL*8, INTENT(OUT) :: G0(3,3),G(3,3)
       REAL*8, INTENT(IN) :: VNDIR(3,3),XCCACHE(3,3)
      REAL*8 :: F(4),FR(4),FS(4),HR(3),HS(3),VN0(3),VN(3,4)
      REAL*8 :: XCUR(3,3),NORM,BNORM
      INTEGER :: I
      VN0(1)=(XG(2,2)-XG(1,2))*(XG(3,3)-XG(1,3))-
     &       (XG(2,3)-XG(1,3))*(XG(3,2)-XG(1,2))
      VN0(2)=(XG(2,3)-XG(1,3))*(XG(3,1)-XG(1,1))-
     &       (XG(2,1)-XG(1,1))*(XG(3,3)-XG(1,3))
      VN0(3)=(XG(2,1)-XG(1,1))*(XG(3,2)-XG(1,2))-
     &       (XG(2,2)-XG(1,2))*(XG(3,1)-XG(1,1))
      NORM=SQRT(DOT_PRODUCT(VN0,VN0))
      IF(NORM.LE.1.D-14) THEN
        WRITE(*,*) '*ERROR in mitc3p_tl_current_basis: degenerate S3'
        CALL EXIT(201)
      ENDIF
       VN0=VN0/NORM
       VN(:,1:3)=VNDIR
       XCUR=XCCACHE
      BNORM=SQRT(DOT_PRODUCT(VBUB,VBUB))
      IF(BNORM.GT.1.D-14) THEN
        VN(:,4)=VBUB/BNORM
      ELSE
        VN(:,4)=(VN(:,1)+VN(:,2)+VN(:,3))/3.D0
      ENDIF
      CALL mitc3p_shape(R,S,F,FR,FS)
      HR=(/-1.D0,1.D0,0.D0/)
      HS=(/-1.D0,0.D0,1.D0/)
      G0=0.D0
      G=0.D0
      DO I=1,3
        G0(:,1)=G0(:,1)+HR(I)*XG(I,:)+0.5D0*ZETA*H*FR(I)*VN0
        G0(:,2)=G0(:,2)+HS(I)*XG(I,:)+0.5D0*ZETA*H*FS(I)*VN0
        G0(:,3)=G0(:,3)+0.5D0*H*F(I)*VN0
        G(:,1)=G(:,1)+HR(I)*XCUR(:,I)+0.5D0*ZETA*H*FR(I)*VN(:,I)
        G(:,2)=G(:,2)+HS(I)*XCUR(:,I)+0.5D0*ZETA*H*FS(I)*VN(:,I)
        G(:,3)=G(:,3)+0.5D0*H*F(I)*VN(:,I)
      ENDDO
      G0(:,1)=G0(:,1)+0.5D0*ZETA*H*FR(4)*VN0
      G0(:,2)=G0(:,2)+0.5D0*ZETA*H*FS(4)*VN0
      G0(:,3)=G0(:,3)+0.5D0*H*F(4)*VN0
      G(:,1)=G(:,1)+0.5D0*ZETA*H*FR(4)*VN(:,4)
      G(:,2)=G(:,2)+0.5D0*ZETA*H*FS(4)*VN(:,4)
      G(:,3)=G(:,3)+0.5D0*H*F(4)*VN(:,4)
      RETURN
      END

       SUBROUTINE mitc3p_tl_current_basis(XG,DU,ROT,H,R,S,ZETA,
     &     VBUB,G0,G)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,R,S,ZETA
       REAL*8, INTENT(IN) :: VBUB(3)
       REAL*8, INTENT(OUT) :: G0(3,3),G(3,3)
        REAL*8 :: VNDIR(3,3),DVNDIR(3,3,3)
        REAL*8 :: XCCACHE(3,3)
        CALL mitc3p_tl_director_state_cache(XG,DU,ROT,VNDIR,DVNDIR,
     &      XCCACHE)
       CALL mitc3p_tl_current_basis_cached(XG,DU,ROT,H,R,S,ZETA,
     &      VBUB,G0,G,VNDIR,XCCACHE)
       RETURN
       END

      SUBROUTINE mitc3p_rotate_director(VN,V1,V2,ALPHA,BETA,VNEW)
C     Apply one incremental finite rotation to a MITC3+ director.
C     ALPHA and BETA are rotations about the current V1 and V2 axes,
C     respectively, as in Jeon et al. (2015), Eqs. (10)-(14).
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: VN(3),V1(3),V2(3),ALPHA,BETA
      REAL*8, INTENT(OUT) :: VNEW(3)
      REAL*8 :: THETA,AXIS(3),C,S
      THETA=SQRT(ALPHA*ALPHA+BETA*BETA)
      IF(THETA.LE.1.D-14) THEN
        VNEW=VN
      ELSE
        AXIS=(ALPHA*V1+BETA*V2)/THETA
        C=COS(THETA)
        S=SIN(THETA)
        VNEW=C*VN+S*(/AXIS(2)*VN(3)-AXIS(3)*VN(2),
     &       AXIS(3)*VN(1)-AXIS(1)*VN(3),
     &       AXIS(1)*VN(2)-AXIS(2)*VN(1)/)+
     &       (1.D0-C)*DOT_PRODUCT(AXIS,VN)*AXIS
      ENDIF
      RETURN
      END

      SUBROUTINE mitc3p_bubble_frame(VN,V1,V2)
C     Convected tangent frame from Jeon et al. (2015), Eq. (11).
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: VN(3)
      REAL*8, INTENT(OUT) :: V1(3),V2(3)
      REAL*8 :: E2(3),NORM
      E2=(/0.D0,1.D0,0.D0/)
      V1(1)=E2(2)*VN(3)-E2(3)*VN(2)
      V1(2)=E2(3)*VN(1)-E2(1)*VN(3)
      V1(3)=E2(1)*VN(2)-E2(2)*VN(1)
      NORM=SQRT(DOT_PRODUCT(V1,V1))
      IF(NORM.LE.1.D-10) THEN
C       The reference convention is singular when VN is parallel to e2.
C       Use the least-aligned Cartesian axis as a deterministic fallback.
        IF(ABS(VN(1)).LE.ABS(VN(2)).AND.
     &       ABS(VN(1)).LE.ABS(VN(3))) THEN
          E2=(/1.D0,0.D0,0.D0/)
        ELSEIF(ABS(VN(2)).LE.ABS(VN(3))) THEN
          E2=(/0.D0,1.D0,0.D0/)
        ELSE
          E2=(/0.D0,0.D0,1.D0/)
        ENDIF
        V1(1)=E2(2)*VN(3)-E2(3)*VN(2)
        V1(2)=E2(3)*VN(1)-E2(1)*VN(3)
        V1(3)=E2(1)*VN(2)-E2(2)*VN(1)
        NORM=SQRT(DOT_PRODUCT(V1,V1))
      ENDIF
      V1=V1/NORM
      V2(1)=VN(2)*V1(3)-VN(3)*V1(2)
      V2(2)=VN(3)*V1(1)-VN(1)*V1(3)
      V2(3)=VN(1)*V1(2)-VN(2)*V1(1)
      RETURN
      END

      SUBROUTINE mitc3p_bubble_update(VN,ALPHA,BETA,VNEW)
C     Update the stored internal bubble director by its two local finite
C     rotation increments, using the current director's convected frame.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: VN(3),ALPHA,BETA
      REAL*8, INTENT(OUT) :: VNEW(3)
      REAL*8 :: V1(3),V2(3),NORM
      NORM=SQRT(DOT_PRODUCT(VN,VN))
      IF(NORM.LE.1.D-14) THEN
        WRITE(*,*) '*ERROR in mitc3p_bubble_update: zero director'
        CALL EXIT(201)
      ENDIF
      CALL mitc3p_bubble_frame(VN/NORM,V1,V2)
      CALL mitc3p_rotate_director(VN/NORM,V1,V2,ALPHA,BETA,VNEW)
      RETURN
      END

      SUBROUTINE mitc_state_begin(NCOMP,NELEM,COMMITTED,BASELINE,TRIAL)
C     Start an element-state trial from the last accepted state. Records are
C     formulation-owned; this routine only manages the transaction lifecycle.
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: NCOMP,NELEM
      REAL*8, INTENT(IN) :: COMMITTED(NCOMP,NELEM)
      REAL*8, INTENT(OUT) :: BASELINE(NCOMP,NELEM),TRIAL(NCOMP,NELEM)
      IF(NCOMP.LE.0.OR.NELEM.LE.0) RETURN
      BASELINE=COMMITTED
      TRIAL=COMMITTED
      RETURN
      END

      SUBROUTINE mitc_state_accept(NCOMP,NELEM,COMMITTED,
     &     BASELINE,TRIAL)
C     Commit the converged trial record and make it the new baseline.
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: NCOMP,NELEM
      REAL*8, INTENT(OUT) :: COMMITTED(NCOMP,NELEM)
      REAL*8, INTENT(OUT) :: BASELINE(NCOMP,NELEM)
      REAL*8, INTENT(IN) :: TRIAL(NCOMP,NELEM)
      IF(NCOMP.LE.0.OR.NELEM.LE.0) RETURN
      COMMITTED=TRIAL
      BASELINE=TRIAL
      RETURN
      END

      SUBROUTINE mitc_state_reject(NCOMP,NELEM,COMMITTED,
     &     BASELINE,TRIAL)
C     Discard trial changes and restore the increment-start baseline.
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: NCOMP,NELEM
      REAL*8, INTENT(OUT) :: COMMITTED(NCOMP,NELEM),TRIAL(NCOMP,NELEM)
      REAL*8, INTENT(IN) :: BASELINE(NCOMP,NELEM)
      IF(NCOMP.LE.0.OR.NELEM.LE.0) RETURN
      COMMITTED=BASELINE
      TRIAL=BASELINE
      RETURN
      END

      SUBROUTINE mitc3p_state_init(XG,VBUB,IFAIL)
C     MITC3+ state schema v1 stores the unit bubble director in components
C     1:3. Initialize it from the oriented reference triangle normal.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3)
      REAL*8, INTENT(OUT) :: VBUB(3)
      INTEGER, INTENT(OUT) :: IFAIL
      REAL*8 :: V1(3),V2(3),VN(3),AREA
      V1=XG(2,:)-XG(1,:)
      V2=XG(3,:)-XG(1,:)
      VN=(/V1(2)*V2(3)-V1(3)*V2(2),
     &     V1(3)*V2(1)-V1(1)*V2(3),
     &     V1(1)*V2(2)-V1(2)*V2(1)/)
      AREA=SQRT(DOT_PRODUCT(VN,VN))
      VBUB=0.D0
      IFAIL=1
      IF(AREA.LE.1.D-14) RETURN
      VBUB=VN/AREA
      IFAIL=0
      RETURN
      END

      SUBROUTINE mitc3p_director_state(V0,ROT,V,DV)
C     Reconstruct a current director from CalculiX's total nodal rotation
C     vector and return its exact first derivative with respect to ROT.
C     The rotation matrix convention is shared with rotationvectorinv.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: V0(3),ROT(3)
      REAL*8, INTENT(OUT) :: V(3),DV(3,3)
      REAL*8 :: C(3,3),K(3,3),DK(3,3),K2(3,3),DC(3,3)
      REAL*8 :: TH,TH2,A,B,DA,DB
      INTEGER :: L
      CALL rotationvectorinv(C,ROT)
      V=MATMUL(C,V0)
      TH2=DOT_PRODUCT(ROT,ROT)
      TH=SQRT(TH2)
      K(1,:)=(/0.D0,-ROT(3),ROT(2)/)
      K(2,:)=(/ROT(3),0.D0,-ROT(1)/)
      K(3,:)=(/-ROT(2),ROT(1),0.D0/)
      K2=MATMUL(K,K)
      IF(TH.LT.1.D-5) THEN
        A=1.D0-TH2/6.D0+TH2*TH2/120.D0
        B=0.5D0-TH2/24.D0+TH2*TH2/720.D0
        DO L=1,3
          DA=(-1.D0/3.D0+TH2/30.D0)*ROT(L)
          DB=(-1.D0/12.D0+TH2/180.D0)*ROT(L)
          DK=0.D0
          IF(L.EQ.1) THEN
            DK(2,3)=-1.D0
            DK(3,2)=1.D0
          ELSEIF(L.EQ.2) THEN
            DK(1,3)=1.D0
            DK(3,1)=-1.D0
          ELSE
            DK(1,2)=-1.D0
            DK(2,1)=1.D0
          ENDIF
          DC=A*DK+DA*K+B*(MATMUL(DK,K)+MATMUL(K,DK))+DB*K2
          DV(:,L)=MATMUL(DC,V0)
        ENDDO
      ELSE
        A=SIN(TH)/TH
        B=(1.D0-COS(TH))/TH2
        DO L=1,3
          DA=(TH*COS(TH)-SIN(TH))*ROT(L)/(TH**3)
          DB=(TH*SIN(TH)-2.D0*(1.D0-COS(TH)))*ROT(L)/(TH**4)
          DK=0.D0
          IF(L.EQ.1) THEN
            DK(2,3)=-1.D0
            DK(3,2)=1.D0
          ELSEIF(L.EQ.2) THEN
            DK(1,3)=1.D0
            DK(3,1)=-1.D0
          ELSE
            DK(1,2)=-1.D0
            DK(2,1)=1.D0
          ENDIF
          DC=A*DK+DA*K+B*(MATMUL(DK,K)+MATMUL(K,DK))+DB*K2
          DV(:,L)=MATMUL(DC,V0)
        ENDDO
      ENDIF
      RETURN
      END

      SUBROUTINE mitc3p_director_hessian(V0,ROT,HESS)
C     Exact second derivative of exp(skew(ROT))*V0 with respect to the
C     three components of CalculiX's total rotation vector.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: V0(3),ROT(3)
      REAL*8, INTENT(OUT) :: HESS(3,3,3)
      REAL*8 :: TH,TH2,B,A1,A2,B1,B2,K(3,3),DK(3,3,3)
      REAL*8 :: D2C(3,3),AK,AL,AKL,BK,BL,BKL,DELTA
      INTEGER :: K1,L
      TH2=DOT_PRODUCT(ROT,ROT)
      TH=SQRT(TH2)
      K(1,:)=(/0.D0,-ROT(3),ROT(2)/)
      K(2,:)=(/ROT(3),0.D0,-ROT(1)/)
      K(3,:)=(/-ROT(2),ROT(1),0.D0/)
      DK=0.D0
      DK(2,3,1)=-1.D0
      DK(3,2,1)=1.D0
      DK(1,3,2)=1.D0
      DK(3,1,2)=-1.D0
      DK(1,2,3)=-1.D0
      DK(2,1,3)=1.D0
      IF(TH.LT.1.D-4) THEN
        B=0.5D0-TH2/24.D0+TH2**2/720.D0-TH2**3/40320.D0
        A1=-1.D0/3.D0+TH2/30.D0-TH2**2/840.D0
        A2=1.D0/15.D0-TH2/210.D0
        B1=-1.D0/12.D0+TH2/180.D0-TH2**2/6720.D0
        B2=1.D0/90.D0-TH2/1680.D0
      ELSE
        B=(1.D0-COS(TH))/TH2
        A1=(TH*COS(TH)-SIN(TH))/TH**3
        B1=(TH*SIN(TH)-2.D0*(1.D0-COS(TH)))/TH**4
        A2=-SIN(TH)/TH**3-
     &       3.D0*(TH*COS(TH)-SIN(TH))/TH**5
        B2=(TH*COS(TH)-SIN(TH))/TH**5-
     &       4.D0*(TH*SIN(TH)-2.D0*(1.D0-COS(TH)))/TH**6
      ENDIF
      DO K1=1,3
        DO L=1,3
          DELTA=0.D0
          IF(K1.EQ.L) DELTA=1.D0
          AK=A1*ROT(K1)
          AL=A1*ROT(L)
          AKL=A1*DELTA+A2*ROT(K1)*ROT(L)
          BK=B1*ROT(K1)
          BL=B1*ROT(L)
          BKL=B1*DELTA+B2*ROT(K1)*ROT(L)
          D2C=AL*DK(:,:,K1)+AKL*K+AK*DK(:,:,L)+
     &         BL*(MATMUL(DK(:,:,K1),K)+
     &         MATMUL(K,DK(:,:,K1)))+
     &         B*(MATMUL(DK(:,:,K1),DK(:,:,L))+
     &         MATMUL(DK(:,:,L),DK(:,:,K1)))+
     &         BKL*MATMUL(K,K)+BK*(MATMUL(DK(:,:,L),K)+
     &         MATMUL(K,DK(:,:,L)))
          HESS(:,K1,L)=MATMUL(D2C,V0)
        ENDDO
      ENDDO
      RETURN
      END

      SUBROUTINE mitc3p_tl_current_strain_cached(XG,DU,ROT,H,R,S,ZETA,
     &     ESTRAIN,BMAT,VBUB,VNDIR,DVNDIR,XCCACHE)
C     Total Green-Lagrange strain from the current nodal translations and
C     total rotation vectors for a flat reference S3 shell. Raw covariant
C     components are returned; MITC assumed-shear tying is applied outside.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,R,S,ZETA
      REAL*8, INTENT(OUT) :: ESTRAIN(6),BMAT(6,20)
      REAL*8, INTENT(IN) :: VBUB(3)
       REAL*8, INTENT(IN) :: VNDIR(3,3),DVNDIR(3,3,3)
       REAL*8, INTENT(IN) :: XCCACHE(3,3)
      REAL*8 :: F(4),FR(4),FS(4),HR(3),HS(3),VN0(3),VN(3,4)
      REAL*8 :: G0(3,3),G(3,3),XCUR(3,3),E(3,3),NORM
      REAL*8 :: DG(3,3),UNIT(3)
      REAL*8 :: V1B(3),V2B(3),DVB(3,2),BNORM
      INTEGER :: I,J,K,IDOF,INODE,ICOMP
      VN0(1)= (XG(2,2)-XG(1,2))*(XG(3,3)-XG(1,3))-
     &        (XG(2,3)-XG(1,3))*(XG(3,2)-XG(1,2))
      VN0(2)= (XG(2,3)-XG(1,3))*(XG(3,1)-XG(1,1))-
     &        (XG(2,1)-XG(1,1))*(XG(3,3)-XG(1,3))
      VN0(3)= (XG(2,1)-XG(1,1))*(XG(3,2)-XG(1,2))-
     &        (XG(2,2)-XG(1,2))*(XG(3,1)-XG(1,1))
      NORM=SQRT(DOT_PRODUCT(VN0,VN0))
      IF(NORM.LE.1.D-14) THEN
        ESTRAIN=0.D0
        BMAT=0.D0
        RETURN
      ENDIF
       VN0=VN0/NORM
       VN(:,1:3)=VNDIR
       XCUR=XCCACHE
      BNORM=SQRT(DOT_PRODUCT(VBUB,VBUB))
      IF(BNORM.GT.1.D-14) THEN
        IF(BNORM.LE.1.D-14) THEN
          ESTRAIN=0.D0
          BMAT=0.D0
          RETURN
        ENDIF
        VN(:,4)=VBUB/BNORM
        CALL mitc3p_bubble_frame(VN(:,4),V1B,V2B)
        DVB(:,1)=-V2B
        DVB(:,2)= V1B
      ELSE
        VN(:,4)=(VN(:,1)+VN(:,2)+VN(:,3))/3.D0
      ENDIF
      CALL mitc3p_shape(R,S,F,FR,FS)
      HR=(/-1.D0,1.D0,0.D0/)
      HS=(/-1.D0,0.D0,1.D0/)
      G0=0.D0
      G=0.D0
      DO I=1,3
        G0(:,1)=G0(:,1)+HR(I)*XG(I,:)+
     &       0.5D0*ZETA*H*FR(I)*VN0
        G0(:,2)=G0(:,2)+HS(I)*XG(I,:)+
     &       0.5D0*ZETA*H*FS(I)*VN0
        G0(:,3)=G0(:,3)+0.5D0*H*F(I)*VN0
        G(:,1)=G(:,1)+HR(I)*XCUR(:,I)+
     &       0.5D0*ZETA*H*FR(I)*VN(:,I)
        G(:,2)=G(:,2)+HS(I)*XCUR(:,I)+
     &       0.5D0*ZETA*H*FS(I)*VN(:,I)
        G(:,3)=G(:,3)+0.5D0*H*F(I)*VN(:,I)
      ENDDO
      G0(:,1)=G0(:,1)+0.5D0*ZETA*H*FR(4)*VN0
      G0(:,2)=G0(:,2)+0.5D0*ZETA*H*FS(4)*VN0
      G0(:,3)=G0(:,3)+0.5D0*H*F(4)*VN0
      G(:,1)=G(:,1)+0.5D0*ZETA*H*FR(4)*VN(:,4)
      G(:,2)=G(:,2)+0.5D0*ZETA*H*FS(4)*VN(:,4)
      G(:,3)=G(:,3)+0.5D0*H*F(4)*VN(:,4)
      DO I=1,3
        DO J=1,3
          E(I,J)=0.5D0*(DOT_PRODUCT(G(:,I),G(:,J))-
     &         DOT_PRODUCT(G0(:,I),G0(:,J)))
        ENDDO
      ENDDO
      ESTRAIN(1)=E(1,1)
      ESTRAIN(2)=E(2,2)
      ESTRAIN(3)=E(3,3)
      ESTRAIN(4)=E(1,2)
      ESTRAIN(5)=E(1,3)
      ESTRAIN(6)=E(2,3)
C     Derivative for corner translations and total global rotation vectors.
C     The last two columns are the formulation's internal bubble rotations;
C     their total-state treatment is not represented by this geometry map.
      BMAT=0.D0
      DO IDOF=1,18
        INODE=(IDOF-1)/6+1
        ICOMP=MOD(IDOF-1,6)+1
        DG=0.D0
        IF(ICOMP.LE.3) THEN
          UNIT=0.D0
          UNIT(ICOMP)=1.D0
          DG(:,1)=HR(INODE)*UNIT
          DG(:,2)=HS(INODE)*UNIT
        ELSE
          K=ICOMP-3
          IF(BNORM.GT.1.D-14) THEN
            DG(:,1)=0.5D0*ZETA*H*FR(INODE)*DVNDIR(:,K,INODE)
            DG(:,2)=0.5D0*ZETA*H*FS(INODE)*DVNDIR(:,K,INODE)
            DG(:,3)=0.5D0*H*F(INODE)*DVNDIR(:,K,INODE)
          ELSE
            DG(:,1)=0.5D0*ZETA*H*(FR(INODE)+FR(4)/3.D0)*
     &           DVNDIR(:,K,INODE)
            DG(:,2)=0.5D0*ZETA*H*(FS(INODE)+FS(4)/3.D0)*
     &           DVNDIR(:,K,INODE)
            DG(:,3)=0.5D0*H*(F(INODE)+F(4)/3.D0)*DVNDIR(:,K,INODE)
          ENDIF
        ENDIF
        BMAT(1,IDOF)=DOT_PRODUCT(G(:,1),DG(:,1))
        BMAT(2,IDOF)=DOT_PRODUCT(G(:,2),DG(:,2))
        BMAT(3,IDOF)=DOT_PRODUCT(G(:,3),DG(:,3))
        BMAT(4,IDOF)=0.5D0*(DOT_PRODUCT(G(:,2),DG(:,1))+
     &       DOT_PRODUCT(G(:,1),DG(:,2)))
        BMAT(5,IDOF)=0.5D0*(DOT_PRODUCT(G(:,3),DG(:,1))+
     &       DOT_PRODUCT(G(:,1),DG(:,3)))
        BMAT(6,IDOF)=0.5D0*(DOT_PRODUCT(G(:,3),DG(:,2))+
     &       DOT_PRODUCT(G(:,2),DG(:,3)))
      ENDDO
      IF(BNORM.GT.1.D-14) THEN
        DO K=1,2
          IDOF=18+K
          DG(:,1)=0.5D0*ZETA*H*FR(4)*DVB(:,K)
          DG(:,2)=0.5D0*ZETA*H*FS(4)*DVB(:,K)
          DG(:,3)=0.5D0*H*F(4)*DVB(:,K)
          BMAT(1,IDOF)=DOT_PRODUCT(G(:,1),DG(:,1))
          BMAT(2,IDOF)=DOT_PRODUCT(G(:,2),DG(:,2))
          BMAT(3,IDOF)=DOT_PRODUCT(G(:,3),DG(:,3))
          BMAT(4,IDOF)=0.5D0*(DOT_PRODUCT(G(:,2),DG(:,1))+
     &         DOT_PRODUCT(G(:,1),DG(:,2)))
          BMAT(5,IDOF)=0.5D0*(DOT_PRODUCT(G(:,3),DG(:,1))+
     &         DOT_PRODUCT(G(:,1),DG(:,3)))
          BMAT(6,IDOF)=0.5D0*(DOT_PRODUCT(G(:,3),DG(:,2))+
     &         DOT_PRODUCT(G(:,2),DG(:,3)))
        ENDDO
      ENDIF
      RETURN
      END

       SUBROUTINE mitc3p_tl_current_strain(XG,DU,ROT,H,R,S,ZETA,
     &     ESTRAIN,BMAT,VBUB)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,R,S,ZETA
       REAL*8, INTENT(OUT) :: ESTRAIN(6),BMAT(6,20)
       REAL*8, INTENT(IN) :: VBUB(3)
       REAL*8 :: VNDIR(3,3),DVNDIR(3,3,3)
       REAL*8 :: XCCACHE(3,3)
        CALL mitc3p_tl_director_state_cache(XG,DU,ROT,VNDIR,DVNDIR,
     &      XCCACHE)
       CALL mitc3p_tl_current_strain_cached(XG,DU,ROT,H,R,S,ZETA,
     &      ESTRAIN,BMAT,VBUB,VNDIR,DVNDIR,XCCACHE)
       RETURN
       END

      SUBROUTINE mitc3p_tl_assumed_current(XG,DU,ROT,H,R,S,ZETA,
     &     ESTRAIN,BMAT,VBUB)
C     Total-current-state MITC3+ strain with the published nonlinear
C     assumed-shear tying field (Jeon et al., Eqs. (29)-(31)).
C     Bubble-rotation state is not represented by this prototype.
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,R,S,ZETA
       REAL*8, INTENT(OUT) :: ESTRAIN(6),BMAT(6,20)
       REAL*8, INTENT(IN) :: VBUB(3)
       REAL*8 :: BRT(6,20),BST(6,20),TR(6),TS(6)
       CALL mitc3p_tl_assumed_current_prepare(XG,DU,ROT,H,ZETA,
     &     VBUB,TR,TS,BRT,BST)
       CALL mitc3p_tl_assumed_current_eval(XG,DU,ROT,H,R,S,ZETA,
     &     VBUB,TR,TS,BRT,BST,ESTRAIN,BMAT)
       RETURN
       END

       SUBROUTINE mitc3p_tl_assumed_current_prepare_cached(XG,DU,ROT,H,
     &     ZETA,VBUB,TR,TS,BRT,BST,VNDIR,DVNDIR,XCCACHE)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,ZETA,VBUB(3)
       REAL*8, INTENT(OUT) :: TR(6),TS(6),BRT(6,20),BST(6,20)
        REAL*8, INTENT(IN) :: VNDIR(3,3),DVNDIR(3,3,3)
        REAL*8, INTENT(IN) :: XCCACHE(3,3)
       REAL*8 :: RTIE(6),STIE(6),ET(6),BT(6,20),D
       INTEGER :: I
       D=1.D-4
       RTIE=(/1.D0/6.D0,2.D0/3.D0,1.D0/6.D0,
     &       1.D0/3.D0+D,1.D0/3.D0-2.D0*D,1.D0/3.D0+D/)
       STIE=(/2.D0/3.D0,1.D0/6.D0,1.D0/6.D0,
     &       1.D0/3.D0-2.D0*D,1.D0/3.D0+D,1.D0/3.D0+D/)
       DO I=1,6
         CALL mitc3p_tl_current_strain_cached(XG,DU,ROT,H,RTIE(I),
     &       STIE(I),ZETA,ET,BT,VBUB,VNDIR,DVNDIR,XCCACHE)
         TR(I)=ET(5)
         TS(I)=ET(6)
         BRT(I,:)=BT(5,:)
         BST(I,:)=BT(6,:)
       ENDDO
       RETURN
       END

       SUBROUTINE mitc3p_tl_assumed_current_prepare(XG,DU,ROT,H,
     &     ZETA,VBUB,TR,TS,BRT,BST)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,ZETA,VBUB(3)
       REAL*8, INTENT(OUT) :: TR(6),TS(6),BRT(6,20),BST(6,20)
       REAL*8 :: VNDIR(3,3),DVNDIR(3,3,3)
       REAL*8 :: XCCACHE(3,3)
       CALL mitc3p_tl_director_state_cache(XG,DU,ROT,VNDIR,DVNDIR,
     &      XCCACHE)
       CALL mitc3p_tl_assumed_current_prepare_cached(XG,DU,ROT,H,
     &      ZETA,VBUB,TR,TS,BRT,BST,VNDIR,DVNDIR,XCCACHE)
       RETURN
       END

       SUBROUTINE mitc3p_tl_assumed_current_eval_cached(XG,DU,ROT,H,R,S,
     &     ZETA,VBUB,TR,TS,BRT,BST,ESTRAIN,BMAT,VNDIR,DVNDIR,
     &     XCCACHE)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,R,S,ZETA
       REAL*8, INTENT(IN) :: VBUB(3),TR(6),TS(6),BRT(6,20),BST(6,20)
       REAL*8, INTENT(OUT) :: ESTRAIN(6),BMAT(6,20)
        REAL*8, INTENT(IN) :: VNDIR(3,3),DVNDIR(3,3,3)
        REAL*8, INTENT(IN) :: XCCACHE(3,3)
       REAL*8 :: ER,ES,ERB,ESB
       INTEGER :: J
       CALL mitc3p_tl_current_strain_cached(XG,DU,ROT,H,R,S,ZETA,
     &     ESTRAIN,BMAT,VBUB,VNDIR,DVNDIR,XCCACHE)
       CALL mitc3p_shear_field(R,S,TR(1),TS(1),TR(2),TS(2),
     &     TR(3),TS(3),TR(4),TS(5),TR(6),TS(6),ER,ES)
      ESTRAIN(5)=ER
      ESTRAIN(6)=ES
      DO J=1,20
        CALL mitc3p_shear_field(R,S,BRT(1,J),BST(1,J),
     &       BRT(2,J),BST(2,J),BRT(3,J),BST(3,J),
     &       BRT(4,J),BST(5,J),BRT(6,J),BST(6,J),ERB,ESB)
        BMAT(5,J)=ERB
        BMAT(6,J)=ESB
      ENDDO
      RETURN
      END

       SUBROUTINE mitc3p_tl_assumed_current_eval(XG,DU,ROT,H,R,S,
     &     ZETA,VBUB,TR,TS,BRT,BST,ESTRAIN,BMAT)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,R,S,ZETA
       REAL*8, INTENT(IN) :: VBUB(3),TR(6),TS(6),BRT(6,20),BST(6,20)
       REAL*8, INTENT(OUT) :: ESTRAIN(6),BMAT(6,20)
       REAL*8 :: VNDIR(3,3),DVNDIR(3,3,3)
       REAL*8 :: XCCACHE(3,3)
       CALL mitc3p_tl_director_state_cache(XG,DU,ROT,VNDIR,DVNDIR,
     &      XCCACHE)
       CALL mitc3p_tl_assumed_current_eval_cached(XG,DU,ROT,H,R,S,
     &      ZETA,VBUB,TR,TS,BRT,BST,ESTRAIN,BMAT,VNDIR,DVNDIR,
     &      XCCACHE)
       RETURN
       END

      SUBROUTINE mitc3p_tl_current_hessian(XG,DU,ROT,H,R,S,ZETA,
     &     HSTRAIN,VBUB)
C     Analytical Hessian of raw covariant Green-Lagrange strain for the
C     18 corner translation/rotation DOFs. Bubble DOFs remain unsupported.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,R,S,ZETA
      REAL*8, INTENT(OUT) :: HSTRAIN(6,20,20)
      REAL*8, INTENT(IN) :: VBUB(3)
      REAL*8 :: F(4),FR(4),FS(4),HR(3),HS(3),VN0(3),VN(3,4)
      REAL*8 :: G(3,3),XC(3,3),DVN(3,3,3),HVN(3,3,3,3)
      REAL*8 :: DG(3,3,20),D2G(3,3,20,20),UNIT(3),T(3,3)
      REAL*8 :: NORM
      REAL*8 :: V1B(3),V2B(3),DVB(3,2),BNORM
      INTEGER :: I,J,K,L,M,A,B
      VN0(1)= (XG(2,2)-XG(1,2))*(XG(3,3)-XG(1,3))-
     &        (XG(2,3)-XG(1,3))*(XG(3,2)-XG(1,2))
      VN0(2)= (XG(2,3)-XG(1,3))*(XG(3,1)-XG(1,1))-
     &        (XG(2,1)-XG(1,1))*(XG(3,3)-XG(1,3))
      VN0(3)= (XG(2,1)-XG(1,1))*(XG(3,2)-XG(1,2))-
     &        (XG(2,2)-XG(1,2))*(XG(3,1)-XG(1,1))
      NORM=SQRT(DOT_PRODUCT(VN0,VN0))
      VN0=VN0/NORM
      DO I=1,3
        CALL mitc3p_director_state(VN0,ROT(:,I),VN(:,I),DVN(:,:,I))
        CALL mitc3p_director_hessian(VN0,ROT(:,I),HVN(:,:,:,I))
         XC(:,I)=XG(I,:)+DU(:,I)
      ENDDO
      BNORM=SQRT(DOT_PRODUCT(VBUB,VBUB))
      IF(BNORM.GT.1.D-14) THEN
        VN(:,4)=VBUB/BNORM
        CALL mitc3p_bubble_frame(VN(:,4),V1B,V2B)
        DVB(:,1)=-V2B
        DVB(:,2)= V1B
      ELSE
        VN(:,4)=SUM(VN(:,1:3),DIM=2)/3.D0
      ENDIF
      CALL mitc3p_shape(R,S,F,FR,FS)
      HR=(/-1.D0,1.D0,0.D0/)
      HS=(/-1.D0,0.D0,1.D0/)
      G=0.D0
      DO I=1,3
        G(:,1)=G(:,1)+HR(I)*XC(:,I)+0.5D0*ZETA*H*FR(I)*VN(:,I)
        G(:,2)=G(:,2)+HS(I)*XC(:,I)+0.5D0*ZETA*H*FS(I)*VN(:,I)
        G(:,3)=G(:,3)+0.5D0*H*F(I)*VN(:,I)
      ENDDO
      G(:,1)=G(:,1)+0.5D0*ZETA*H*FR(4)*VN(:,4)
      G(:,2)=G(:,2)+0.5D0*ZETA*H*FS(4)*VN(:,4)
      G(:,3)=G(:,3)+0.5D0*H*F(4)*VN(:,4)
      DG=0.D0
      D2G=0.D0
      DO K=1,18
        I=(K-1)/6+1
        J=MOD(K-1,6)+1
        IF(J.LE.3) THEN
          UNIT=0.D0
          UNIT(J)=1.D0
          DG(:,1,K)=HR(I)*UNIT
          DG(:,2,K)=HS(I)*UNIT
        ELSE
          L=J-3
          IF(BNORM.GT.1.D-14) THEN
            DG(:,1,K)=0.5D0*ZETA*H*FR(I)*DVN(:,L,I)
            DG(:,2,K)=0.5D0*ZETA*H*FS(I)*DVN(:,L,I)
            DG(:,3,K)=0.5D0*H*F(I)*DVN(:,L,I)
          ELSE
            DG(:,1,K)=0.5D0*ZETA*H*(FR(I)+FR(4)/3.D0)*DVN(:,L,I)
            DG(:,2,K)=0.5D0*ZETA*H*(FS(I)+FS(4)/3.D0)*DVN(:,L,I)
            DG(:,3,K)=0.5D0*H*(F(I)+F(4)/3.D0)*DVN(:,L,I)
          ENDIF
        ENDIF
      ENDDO
      DO K=1,18
        I=(K-1)/6+1
        J=MOD(K-1,6)+1
        IF(J.LE.3) CYCLE
        L=J-3
        DO M=1,18
          A=(M-1)/6+1
          B=MOD(M-1,6)+1
          IF(B.LE.3.OR.A.NE.I) CYCLE
          IF(BNORM.GT.1.D-14) THEN
            D2G(:,1,K,M)=0.5D0*ZETA*H*FR(I)*HVN(:,L,B-3,I)
            D2G(:,2,K,M)=0.5D0*ZETA*H*FS(I)*HVN(:,L,B-3,I)
            D2G(:,3,K,M)=0.5D0*H*F(I)*HVN(:,L,B-3,I)
          ELSE
            D2G(:,1,K,M)=0.5D0*ZETA*H*(FR(I)+FR(4)/3.D0)*
     &           HVN(:,L,B-3,I)
            D2G(:,2,K,M)=0.5D0*ZETA*H*(FS(I)+FS(4)/3.D0)*
     &           HVN(:,L,B-3,I)
            D2G(:,3,K,M)=0.5D0*H*(F(I)+F(4)/3.D0)*HVN(:,L,B-3,I)
          ENDIF
        ENDDO
      ENDDO
      IF(BNORM.GT.1.D-14) THEN
        DO K=1,2
          I=18+K
          DG(:,1,I)=0.5D0*ZETA*H*FR(4)*DVB(:,K)
          DG(:,2,I)=0.5D0*ZETA*H*FS(4)*DVB(:,K)
          DG(:,3,I)=0.5D0*H*F(4)*DVB(:,K)
          DO M=1,2
            J=18+M
            IF(K.EQ.M) THEN
              D2G(:,1,I,J)=-0.5D0*ZETA*H*FR(4)*VN(:,4)
              D2G(:,2,I,J)=-0.5D0*ZETA*H*FS(4)*VN(:,4)
              D2G(:,3,I,J)=-0.5D0*H*F(4)*VN(:,4)
            ENDIF
          ENDDO
        ENDDO
      ENDIF
      HSTRAIN=0.D0
      DO K=1,20
        DO M=1,20
          DO J=1,3
            DO L=1,3
              T(J,L)=0.5D0*(DOT_PRODUCT(DG(:,J,K),DG(:,L,M))+
     &             DOT_PRODUCT(DG(:,J,M),DG(:,L,K))+
     &             DOT_PRODUCT(G(:,J),D2G(:,L,K,M))+
     &             DOT_PRODUCT(G(:,L),D2G(:,J,K,M)))
            ENDDO
          ENDDO
          HSTRAIN(1,K,M)=T(1,1)
          HSTRAIN(2,K,M)=T(2,2)
          HSTRAIN(3,K,M)=T(3,3)
          HSTRAIN(4,K,M)=T(1,2)
          HSTRAIN(5,K,M)=T(1,3)
          HSTRAIN(6,K,M)=T(2,3)
        ENDDO
      ENDDO
      RETURN
      END

       SUBROUTINE mitc3p_tl_director_cache(XG,DU,ROT,VNDIR,DVNDIR,
     &     HVNDIR,XCCACHE)
C     State-dependent nodal director data shared by all element points.
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3)
       REAL*8, INTENT(OUT) :: VNDIR(3,3),DVNDIR(3,3,3)
       REAL*8, INTENT(OUT) :: HVNDIR(3,3,3,3),XCCACHE(3,3)
       REAL*8 :: VN0(3),NORM
       INTEGER :: I
       VN0(1)= (XG(2,2)-XG(1,2))*(XG(3,3)-XG(1,3))-
     &        (XG(2,3)-XG(1,3))*(XG(3,2)-XG(1,2))
       VN0(2)= (XG(2,3)-XG(1,3))*(XG(3,1)-XG(1,1))-
     &        (XG(2,1)-XG(1,1))*(XG(3,3)-XG(1,3))
       VN0(3)= (XG(2,1)-XG(1,1))*(XG(3,2)-XG(1,2))-
     &        (XG(2,2)-XG(1,2))*(XG(3,1)-XG(1,1))
       NORM=SQRT(DOT_PRODUCT(VN0,VN0))
       VN0=VN0/NORM
       DO I=1,3
         CALL mitc3p_director_state(VN0,ROT(:,I),VNDIR(:,I),
     &        DVNDIR(:,:,I))
         CALL mitc3p_director_hessian(VN0,ROT(:,I),HVNDIR(:,:,:,I))
         XCCACHE(:,I)=XG(I,:)+DU(:,I)
       ENDDO
       RETURN
       END

       SUBROUTINE mitc3p_tl_director_state_cache(XG,DU,ROT,VNDIR,
     &     DVNDIR,XCCACHE)
C     Lightweight nodal director data for local bubble Newton iterations.
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3)
       REAL*8, INTENT(OUT) :: VNDIR(3,3),DVNDIR(3,3,3),XCCACHE(3,3)
       REAL*8 :: VN0(3),NORM
       INTEGER :: I
       VN0(1)= (XG(2,2)-XG(1,2))*(XG(3,3)-XG(1,3))-
     &        (XG(2,3)-XG(1,3))*(XG(3,2)-XG(1,2))
       VN0(2)= (XG(2,3)-XG(1,3))*(XG(3,1)-XG(1,1))-
     &        (XG(2,1)-XG(1,1))*(XG(3,3)-XG(1,3))
       VN0(3)= (XG(2,1)-XG(1,1))*(XG(3,2)-XG(1,2))-
     &        (XG(2,2)-XG(1,2))*(XG(3,1)-XG(1,1))
       NORM=SQRT(DOT_PRODUCT(VN0,VN0))
       VN0=VN0/NORM
       DO I=1,3
         CALL mitc3p_director_state(VN0,ROT(:,I),VNDIR(:,I),
     &        DVNDIR(:,:,I))
         XCCACHE(:,I)=XG(I,:)+DU(:,I)
       ENDDO
       RETURN
       END

       SUBROUTINE mitc3p_tl_current_hessian_weighted(
     &     XG,DU,ROT,H,R,S,ZETA,W,KGEO,VBUB,VNDIR,DVNDIR,
     &     HVNDIR,XCCACHE)
C     Direct stress-weighted contraction of the exact raw strain Hessian.
C     W is a symmetric covariant metric weight. Pack the 27 same-node
C     rotational blocks and the two bubble diagonal blocks; slot zero is
C     the identically zero second derivative for all other DOF pairs.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,R,S,ZETA
      REAL*8, INTENT(IN) :: W(3,3)
       REAL*8, INTENT(OUT) :: KGEO(20,20)
       REAL*8, INTENT(IN) :: VBUB(3)
       REAL*8, INTENT(IN) :: VNDIR(3,3),DVNDIR(3,3,3)
       REAL*8, INTENT(IN) :: HVNDIR(3,3,3,3),XCCACHE(3,3)
       REAL*8 :: F(4),FR(4),FS(4),HR(3),HS(3),VN(3,4)
       REAL*8 :: G(3,3),XC(3,3)
        REAL*8 :: DG(3,3,20),D2G(3,3,0:29),UNIT(3),VAL
      REAL*8 :: V1B(3),V2B(3),DVB(3,2),BNORM
       INTEGER :: I,J,K,L,M,A,B,N,NW,NODEMAP(20),ROTMAP(20)
       NW=3
       IF(ALL(W(3,:).EQ.0.D0).AND.ALL(W(:,3).EQ.0.D0)) NW=2
       VN(:,1:3)=VNDIR
       XC=XCCACHE
      BNORM=SQRT(DOT_PRODUCT(VBUB,VBUB))
       IF(BNORM.GT.1.D-14) THEN
        VN(:,4)=VBUB/BNORM
        CALL mitc3p_bubble_frame(VN(:,4),V1B,V2B)
        DVB(:,1)=-V2B
        DVB(:,2)= V1B
      ELSE
        VN(:,4)=SUM(VN(:,1:3),DIM=2)/3.D0
      ENDIF
      CALL mitc3p_shape(R,S,F,FR,FS)
      HR=(/-1.D0,1.D0,0.D0/)
      HS=(/-1.D0,0.D0,1.D0/)
      G=0.D0
      DO I=1,3
        G(:,1)=G(:,1)+HR(I)*XC(:,I)+0.5D0*ZETA*H*FR(I)*VN(:,I)
        G(:,2)=G(:,2)+HS(I)*XC(:,I)+0.5D0*ZETA*H*FS(I)*VN(:,I)
        G(:,3)=G(:,3)+0.5D0*H*F(I)*VN(:,I)
      ENDDO
      G(:,1)=G(:,1)+0.5D0*ZETA*H*FR(4)*VN(:,4)
      G(:,2)=G(:,2)+0.5D0*ZETA*H*FS(4)*VN(:,4)
      G(:,3)=G(:,3)+0.5D0*H*F(4)*VN(:,4)
      DG=0.D0
      D2G=0.D0
      DO K=1,18
        I=(K-1)/6+1
        J=MOD(K-1,6)+1
        IF(J.LE.3) THEN
          UNIT=0.D0
          UNIT(J)=1.D0
          DG(:,1,K)=HR(I)*UNIT
          DG(:,2,K)=HS(I)*UNIT
        ELSE
          L=J-3
          IF(BNORM.GT.1.D-14) THEN
             DG(:,1,K)=0.5D0*ZETA*H*FR(I)*DVNDIR(:,L,I)
             DG(:,2,K)=0.5D0*ZETA*H*FS(I)*DVNDIR(:,L,I)
             DG(:,3,K)=0.5D0*H*F(I)*DVNDIR(:,L,I)
          ELSE
             DG(:,1,K)=0.5D0*ZETA*H*(FR(I)+FR(4)/3.D0)*
     &            DVNDIR(:,L,I)
             DG(:,2,K)=0.5D0*ZETA*H*(FS(I)+FS(4)/3.D0)*
     &            DVNDIR(:,L,I)
             DG(:,3,K)=0.5D0*H*(F(I)+F(4)/3.D0)*DVNDIR(:,L,I)
          ENDIF
        ENDIF
      ENDDO
C     Only the same-node rotational blocks have nonzero curvature.
C     Visit those 27 slots directly, in the original assignment order.
      DO I=1,3
        DO L=1,3
          DO B=1,3
            N=9*(I-1)+(L-1)*3+B
            IF(BNORM.GT.1.D-14) THEN
              D2G(:,1,N)=0.5D0*ZETA*H*FR(I)*HVNDIR(:,L,B,I)
              D2G(:,2,N)=0.5D0*ZETA*H*FS(I)*HVNDIR(:,L,B,I)
              D2G(:,3,N)=0.5D0*H*F(I)*HVNDIR(:,L,B,I)
            ELSE
              D2G(:,1,N)=0.5D0*ZETA*H*(FR(I)+FR(4)/3.D0)*
     &            HVNDIR(:,L,B,I)
              D2G(:,2,N)=0.5D0*ZETA*H*(FS(I)+FS(4)/3.D0)*
     &            HVNDIR(:,L,B,I)
              D2G(:,3,N)=0.5D0*H*(F(I)+F(4)/3.D0)*
     &            HVNDIR(:,L,B,I)
            ENDIF
          ENDDO
        ENDDO
      ENDDO
      IF(BNORM.GT.1.D-14) THEN
        DO K=1,2
          I=18+K
          DG(:,1,I)=0.5D0*ZETA*H*FR(4)*DVB(:,K)
          DG(:,2,I)=0.5D0*ZETA*H*FS(4)*DVB(:,K)
          DG(:,3,I)=0.5D0*H*F(4)*DVB(:,K)
          DO M=1,2
            J=18+M
            IF(K.EQ.M) THEN
              N=27+K
              D2G(:,1,N)=-0.5D0*ZETA*H*FR(4)*VN(:,4)
              D2G(:,2,N)=-0.5D0*ZETA*H*FS(4)*VN(:,4)
              D2G(:,3,N)=-0.5D0*H*F(4)*VN(:,4)
            ENDIF
          ENDDO
        ENDDO
       ENDIF
       KGEO=0.D0
C     The tied-shear contribution is added separately by the caller.
C     Its raw contraction has only four nonzero in-plane weights. Keep
C     their order, but omit zero Hessians and the five zero-weight terms.
C     First evaluate all pairs without a map or an inner-loop branch.
C     Recompute the 29 potentially nonzero Hessian pairs below, rather
C     than adding a correction, to preserve the original summation order.
       IF(NW.EQ.2) THEN
         DO M=1,20
           DO K=1,20
             VAL=0.D0
             VAL=VAL+W(1,1)*DOT_PRODUCT(DG(:,1,K),DG(:,1,M))
             VAL=VAL+W(1,2)*DOT_PRODUCT(DG(:,1,K),DG(:,2,M))
             VAL=VAL+W(2,1)*DOT_PRODUCT(DG(:,2,K),DG(:,1,M))
             VAL=VAL+W(2,2)*DOT_PRODUCT(DG(:,2,K),DG(:,2,M))
             KGEO(K,M)=VAL
           ENDDO
         ENDDO
         DO I=1,3
           DO B=1,3
             M=6*(I-1)+3+B
             DO A=1,3
               K=6*(I-1)+3+A
               N=9*(I-1)+(A-1)*3+B
               VAL=0.D0
               VAL=VAL+W(1,1)*(DOT_PRODUCT(DG(:,1,K),DG(:,1,M))+
     &             DOT_PRODUCT(G(:,1),D2G(:,1,N)))
               VAL=VAL+W(1,2)*(DOT_PRODUCT(DG(:,1,K),DG(:,2,M))+
     &             DOT_PRODUCT(G(:,1),D2G(:,2,N)))
               VAL=VAL+W(2,1)*(DOT_PRODUCT(DG(:,2,K),DG(:,1,M))+
     &             DOT_PRODUCT(G(:,2),D2G(:,1,N)))
               VAL=VAL+W(2,2)*(DOT_PRODUCT(DG(:,2,K),DG(:,2,M))+
     &             DOT_PRODUCT(G(:,2),D2G(:,2,N)))
               KGEO(K,M)=VAL
             ENDDO
           ENDDO
         ENDDO
         DO K=19,20
           N=K+9
           VAL=0.D0
           VAL=VAL+W(1,1)*(DOT_PRODUCT(DG(:,1,K),DG(:,1,K))+
     &          DOT_PRODUCT(G(:,1),D2G(:,1,N)))
           VAL=VAL+W(1,2)*(DOT_PRODUCT(DG(:,1,K),DG(:,2,K))+
     &          DOT_PRODUCT(G(:,1),D2G(:,2,N)))
           VAL=VAL+W(2,1)*(DOT_PRODUCT(DG(:,2,K),DG(:,1,K))+
     &          DOT_PRODUCT(G(:,2),D2G(:,1,N)))
           VAL=VAL+W(2,2)*(DOT_PRODUCT(DG(:,2,K),DG(:,2,K))+
     &          DOT_PRODUCT(G(:,2),D2G(:,2,N)))
           KGEO(K,K)=VAL
         ENDDO
         RETURN
       ENDIF
C     General weights retain the direct-map fallback.
       NODEMAP=0
       ROTMAP=0
       DO I=1,3
         DO A=1,3
           K=6*(I-1)+3+A
           NODEMAP(K)=I
           ROTMAP(K)=A
         ENDDO
       ENDDO
       NODEMAP(19:20)=4
       ROTMAP(19:20)=(/1,2/)
        DO M=1,20
          DO K=1,20
            N=0
            IF(NODEMAP(K).EQ.NODEMAP(M).AND.NODEMAP(K).NE.0) THEN
              IF(NODEMAP(K).LE.3) THEN
                N=9*(NODEMAP(K)-1)+(ROTMAP(K)-1)*3+ROTMAP(M)
              ELSEIF(K.EQ.M) THEN
                N=27+ROTMAP(K)
              ENDIF
            ENDIF
            VAL=0.D0
            DO J=1,NW
              DO L=1,NW
                IF(N.EQ.0) THEN
                  VAL=VAL+W(J,L)*
     &                DOT_PRODUCT(DG(:,J,K),DG(:,L,M))
                ELSE
                  VAL=VAL+W(J,L)*
     &                (DOT_PRODUCT(DG(:,J,K),DG(:,L,M))+
     &                DOT_PRODUCT(G(:,J),D2G(:,L,N)))
                ENDIF
             ENDDO
           ENDDO
           KGEO(K,M)=VAL
        ENDDO
      ENDDO
      RETURN
      END

       SUBROUTINE mitc3p_tl_current_shear_hessian(
     &     XG,DU,ROT,H,R,S,ZETA,HRTIE,HSTIE,VBUB,VNDIR,
     &     DVNDIR,HVNDIR,XCCACHE)
C     Only the two covariant transverse-shear Hessian channels are formed.
      IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,R,S,ZETA
       REAL*8, INTENT(OUT) :: HRTIE(20,20),HSTIE(20,20)
       REAL*8, INTENT(IN) :: VBUB(3)
       REAL*8, INTENT(IN) :: VNDIR(3,3),DVNDIR(3,3,3)
       REAL*8, INTENT(IN) :: HVNDIR(3,3,3,3),XCCACHE(3,3)
       REAL*8 :: F(4),FR(4),FS(4),HR(3),HS(3),VN(3,4)
       REAL*8 :: G(3,3),XC(3,3)
      REAL*8 :: DG(3,3,20),D2G(3,3,20,20),UNIT(3)
      REAL*8 :: V1B(3),V2B(3),DVB(3,2),BNORM
      INTEGER :: I,J,K,L,M,A,B
       VN(:,1:3)=VNDIR
       XC=XCCACHE
      BNORM=SQRT(DOT_PRODUCT(VBUB,VBUB))
      IF(BNORM.GT.1.D-14) THEN
        VN(:,4)=VBUB/BNORM
        CALL mitc3p_bubble_frame(VN(:,4),V1B,V2B)
        DVB(:,1)=-V2B
        DVB(:,2)= V1B
      ELSE
        VN(:,4)=SUM(VN(:,1:3),DIM=2)/3.D0
      ENDIF
      CALL mitc3p_shape(R,S,F,FR,FS)
      HR=(/-1.D0,1.D0,0.D0/)
      HS=(/-1.D0,0.D0,1.D0/)
      G=0.D0
      DO I=1,3
        G(:,1)=G(:,1)+HR(I)*XC(:,I)+0.5D0*ZETA*H*FR(I)*VN(:,I)
        G(:,2)=G(:,2)+HS(I)*XC(:,I)+0.5D0*ZETA*H*FS(I)*VN(:,I)
        G(:,3)=G(:,3)+0.5D0*H*F(I)*VN(:,I)
      ENDDO
      G(:,1)=G(:,1)+0.5D0*ZETA*H*FR(4)*VN(:,4)
      G(:,2)=G(:,2)+0.5D0*ZETA*H*FS(4)*VN(:,4)
      G(:,3)=G(:,3)+0.5D0*H*F(4)*VN(:,4)
      DG=0.D0
      D2G=0.D0
      DO K=1,18
        I=(K-1)/6+1
        J=MOD(K-1,6)+1
        IF(J.LE.3) THEN
          UNIT=0.D0
          UNIT(J)=1.D0
          DG(:,1,K)=HR(I)*UNIT
          DG(:,2,K)=HS(I)*UNIT
        ELSE
          L=J-3
          IF(BNORM.GT.1.D-14) THEN
             DG(:,1,K)=0.5D0*ZETA*H*FR(I)*DVNDIR(:,L,I)
             DG(:,2,K)=0.5D0*ZETA*H*FS(I)*DVNDIR(:,L,I)
             DG(:,3,K)=0.5D0*H*F(I)*DVNDIR(:,L,I)
          ELSE
             DG(:,1,K)=0.5D0*ZETA*H*(FR(I)+FR(4)/3.D0)*
     &            DVNDIR(:,L,I)
             DG(:,2,K)=0.5D0*ZETA*H*(FS(I)+FS(4)/3.D0)*
     &            DVNDIR(:,L,I)
             DG(:,3,K)=0.5D0*H*(F(I)+F(4)/3.D0)*DVNDIR(:,L,I)
          ENDIF
        ENDIF
      ENDDO
      DO K=1,18
        I=(K-1)/6+1
        J=MOD(K-1,6)+1
        IF(J.LE.3) CYCLE
        L=J-3
        DO M=1,18
          A=(M-1)/6+1
          B=MOD(M-1,6)+1
          IF(B.LE.3.OR.A.NE.I) CYCLE
          IF(BNORM.GT.1.D-14) THEN
               D2G(:,1,K,M)=0.5D0*ZETA*H*FR(I)*
     &              HVNDIR(:,L,B-3,I)
               D2G(:,2,K,M)=0.5D0*ZETA*H*FS(I)*
     &              HVNDIR(:,L,B-3,I)
               D2G(:,3,K,M)=0.5D0*H*F(I)*HVNDIR(:,L,B-3,I)
          ELSE
               D2G(:,1,K,M)=0.5D0*ZETA*H*(FR(I)+FR(4)/3.D0)*
     &           HVNDIR(:,L,B-3,I)
               D2G(:,2,K,M)=0.5D0*ZETA*H*(FS(I)+FS(4)/3.D0)*
     &           HVNDIR(:,L,B-3,I)
               D2G(:,3,K,M)=0.5D0*H*(F(I)+F(4)/3.D0)*
     &           HVNDIR(:,L,B-3,I)
          ENDIF
        ENDDO
      ENDDO
      IF(BNORM.GT.1.D-14) THEN
        DO K=1,2
          I=18+K
          DG(:,1,I)=0.5D0*ZETA*H*FR(4)*DVB(:,K)
          DG(:,2,I)=0.5D0*ZETA*H*FS(4)*DVB(:,K)
          DG(:,3,I)=0.5D0*H*F(4)*DVB(:,K)
          DO M=1,2
            J=18+M
            IF(K.EQ.M) THEN
              D2G(:,1,I,J)=-0.5D0*ZETA*H*FR(4)*VN(:,4)
              D2G(:,2,I,J)=-0.5D0*ZETA*H*FS(4)*VN(:,4)
              D2G(:,3,I,J)=-0.5D0*H*F(4)*VN(:,4)
            ENDIF
          ENDDO
        ENDDO
      ENDIF
      HRTIE=0.D0
      HSTIE=0.D0
      DO K=1,20
        DO M=1,20
          HRTIE(K,M)=0.5D0*(DOT_PRODUCT(DG(:,1,K),DG(:,3,M))+
     &        DOT_PRODUCT(DG(:,1,M),DG(:,3,K))+
     &        DOT_PRODUCT(G(:,1),D2G(:,3,K,M))+
     &        DOT_PRODUCT(G(:,3),D2G(:,1,K,M)))
          HSTIE(K,M)=0.5D0*(DOT_PRODUCT(DG(:,2,K),DG(:,3,M))+
     &        DOT_PRODUCT(DG(:,2,M),DG(:,3,K))+
     &        DOT_PRODUCT(G(:,2),D2G(:,3,K,M))+
     &        DOT_PRODUCT(G(:,3),D2G(:,2,K,M)))
        ENDDO
      ENDDO
      RETURN
      END

       SUBROUTINE mitc3p_tl_assumed_hessian(XG,DU,ROT,H,R,S,ZETA,
     &     HSTRAIN,VBUB)
C     Apply the MITC3+ tying interpolation to analytical strain Hessians.
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,R,S,ZETA
       REAL*8, INTENT(OUT) :: HSTRAIN(6,20,20)
       REAL*8, INTENT(IN) :: VBUB(3)
       REAL*8 :: HRTIE(6,20,20),HSTIE(6,20,20)
       CALL mitc3p_tl_assumed_hessian_prepare(XG,DU,ROT,H,ZETA,
     &     VBUB,HRTIE,HSTIE)
       CALL mitc3p_tl_assumed_hessian_eval(XG,DU,ROT,H,R,S,ZETA,
     &     VBUB,HRTIE,HSTIE,HSTRAIN)
       RETURN
       END

       SUBROUTINE mitc3p_tl_assumed_hessian_prepare_cached(XG,DU,
     &     ROT,H,ZETA,VBUB,HRTIE,HSTIE,VNDIR,DVNDIR,HVNDIR,
     &     XCCACHE)
       IMPLICIT NONE
        REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,ZETA,VBUB(3)
        REAL*8, INTENT(OUT) :: HRTIE(6,20,20),HSTIE(6,20,20)
        REAL*8, INTENT(IN) :: VNDIR(3,3),DVNDIR(3,3,3)
        REAL*8, INTENT(IN) :: HVNDIR(3,3,3,3),XCCACHE(3,3)
         REAL*8 :: RTIE(6),STIE(6)
       INTEGER :: I
       RTIE=(/1.D0/6.D0,2.D0/3.D0,1.D0/6.D0,
     &       1.D0/3.D0+1.D-4,1.D0/3.D0-2.D-4,1.D0/3.D0+1.D-4/)
       STIE=(/2.D0/3.D0,1.D0/6.D0,1.D0/6.D0,
     &       1.D0/3.D0-2.D-4,1.D0/3.D0+1.D-4,1.D0/3.D0+1.D-4/)
       DO I=1,6
           CALL mitc3p_tl_current_shear_hessian(XG,DU,ROT,H,RTIE(I),
     &       STIE(I),ZETA,HRTIE(I,:,:),HSTIE(I,:,:),VBUB,VNDIR,
     &       DVNDIR,HVNDIR,XCCACHE)
        ENDDO
        RETURN
        END

       SUBROUTINE mitc3p_tl_assumed_hessian_prepare(XG,DU,ROT,H,
     &     ZETA,VBUB,HRTIE,HSTIE)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,ZETA,VBUB(3)
       REAL*8, INTENT(OUT) :: HRTIE(6,20,20),HSTIE(6,20,20)
       REAL*8 :: VNDIR(3,3),DVNDIR(3,3,3),HVNDIR(3,3,3,3)
       REAL*8 :: XCCACHE(3,3)
       CALL mitc3p_tl_director_cache(XG,DU,ROT,VNDIR,DVNDIR,
     &      HVNDIR,XCCACHE)
       CALL mitc3p_tl_assumed_hessian_prepare_cached(XG,DU,ROT,H,
     &      ZETA,VBUB,HRTIE,HSTIE,VNDIR,DVNDIR,HVNDIR,XCCACHE)
       RETURN
       END

       SUBROUTINE mitc3p_tl_assumed_hessian_eval(XG,DU,ROT,H,R,S,
     &     ZETA,VBUB,HRTIE,HSTIE,HSTRAIN)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,R,S,ZETA
       REAL*8, INTENT(IN) :: VBUB(3),HRTIE(6,20,20),HSTIE(6,20,20)
       REAL*8, INTENT(OUT) :: HSTRAIN(6,20,20)
       REAL*8 :: ER,ES
       INTEGER :: J,K
       CALL mitc3p_tl_current_hessian(XG,DU,ROT,H,R,S,ZETA,
     &     HSTRAIN,VBUB)
       DO J=1,20
         DO K=1,20
           CALL mitc3p_shear_field(R,S,HRTIE(1,J,K),HSTIE(1,J,K),
     &         HRTIE(2,J,K),HSTIE(2,J,K),HRTIE(3,J,K),HSTIE(3,J,K),
     &         HRTIE(4,J,K),HSTIE(5,J,K),HRTIE(6,J,K),
     &         HSTIE(6,J,K),ER,ES)
          HSTRAIN(5,J,K)=ER
          HSTRAIN(6,J,K)=ES
        ENDDO
      ENDDO
      RETURN
      END

       SUBROUTINE mitc3p_tl_current_bubble_hessian_cached(XG,DU,ROT,
     &     H,R,S,ZETA,VBUB,HSTRAIN,VNDIR,XCCACHE)
C     Current-strain Hessian restricted to the two internal director DOFs.
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,R,S,ZETA
        REAL*8, INTENT(IN) :: VBUB(3)
        REAL*8, INTENT(OUT) :: HSTRAIN(6,2,2)
        REAL*8, INTENT(IN) :: VNDIR(3,3),XCCACHE(3,3)
       REAL*8 :: G0(3,3),G(3,3),VN(3),V1(3),V2(3),F(4),FR(4),FS(4)
       REAL*8 :: DG(3,3,2),D2G(3,3,2,2),T(3,3),BNORM,DIR(3)
       INTEGER :: A,B,J,L
        CALL mitc3p_tl_current_basis_cached(XG,DU,ROT,H,R,S,ZETA,
     &       VBUB,G0,G,VNDIR,XCCACHE)
       BNORM=SQRT(DOT_PRODUCT(VBUB,VBUB))
       VN=VBUB/BNORM
       CALL mitc3p_bubble_frame(VN,V1,V2)
       CALL mitc3p_shape(R,S,F,FR,FS)
       DG=0.D0
       D2G=0.D0
       DO A=1,2
         IF(A.EQ.1) DIR=-V2
         IF(A.EQ.2) DIR=V1
         DO J=1,3
           DG(:,J,A)=0.5D0*H*F(4)*DIR
           IF(J.EQ.1) DG(:,J,A)=0.5D0*ZETA*H*FR(4)*DIR
           IF(J.EQ.2) DG(:,J,A)=0.5D0*ZETA*H*FS(4)*DIR
         ENDDO
       ENDDO
       DO A=1,2
         DO B=1,2
           IF(A.EQ.B) THEN
             D2G(:,1,A,B)=-0.5D0*ZETA*H*FR(4)*VN
             D2G(:,2,A,B)=-0.5D0*ZETA*H*FS(4)*VN
             D2G(:,3,A,B)=-0.5D0*H*F(4)*VN
           ENDIF
           DO J=1,3
             DO L=1,3
               T(J,L)=0.5D0*(DOT_PRODUCT(DG(:,J,A),DG(:,L,B))+
     &             DOT_PRODUCT(DG(:,J,B),DG(:,L,A))+
     &             DOT_PRODUCT(G(:,J),D2G(:,L,A,B))+
     &             DOT_PRODUCT(G(:,L),D2G(:,J,A,B)))
             ENDDO
           ENDDO
           HSTRAIN(1,A,B)=T(1,1)
           HSTRAIN(2,A,B)=T(2,2)
           HSTRAIN(3,A,B)=T(3,3)
           HSTRAIN(4,A,B)=T(1,2)
           HSTRAIN(5,A,B)=T(1,3)
           HSTRAIN(6,A,B)=T(2,3)
         ENDDO
       ENDDO
       RETURN
       END

       SUBROUTINE mitc3p_tl_assumed_bubble_hessian(XG,DU,ROT,H,R,S,
     &     ZETA,VBUB,HSTRAIN,ITIMER,THESSTIME)
C     Apply the MITC3+ tying interpolation to the 2x2 bubble Hessian.
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,R,S,ZETA
       REAL*8, INTENT(IN) :: VBUB(3)
       REAL*8, INTENT(OUT) :: HSTRAIN(6,2,2)
       REAL*8 :: HTIE(6,6,2,2),TSTART
       INTEGER, INTENT(IN) :: ITIMER
       REAL*8, INTENT(OUT) :: THESSTIME
       REAL*8, EXTERNAL :: OMP_GET_WTIME
       CALL mitc3p_tl_assumed_bubble_hessian_prepare(XG,DU,ROT,H,
     &     ZETA,VBUB,ITIMER,HTIE,THESSTIME)
       CALL mitc3p_tl_assumed_bubble_hessian_eval(XG,DU,ROT,H,R,S,
     &     ZETA,VBUB,ITIMER,HTIE,HSTRAIN,TSTART)
       THESSTIME=THESSTIME+TSTART
       RETURN
       END

       SUBROUTINE mitc3p_tl_assumed_bubble_hessian_prepare_cached(
     &     XG,DU,ROT,H,ZETA,VBUB,ITIMER,HTIE,THESSTIME,VNDIR,
     &     XCCACHE)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,ZETA,VBUB(3)
        INTEGER, INTENT(IN) :: ITIMER
        REAL*8, INTENT(OUT) :: HTIE(6,6,2,2),THESSTIME
        REAL*8, INTENT(IN) :: VNDIR(3,3),XCCACHE(3,3)
       REAL*8 :: RTIE(6),STIE(6),TSTART
       REAL*8, EXTERNAL :: OMP_GET_WTIME
       INTEGER :: I
       THESSTIME=0.D0
       RTIE=(/1.D0/6.D0,2.D0/3.D0,1.D0/6.D0,
     &       1.D0/3.D0+1.D-4,1.D0/3.D0-2.D-4,1.D0/3.D0+1.D-4/)
       STIE=(/2.D0/3.D0,1.D0/6.D0,1.D0/6.D0,
     &       1.D0/3.D0-2.D-4,1.D0/3.D0+1.D-4,1.D0/3.D0+1.D-4/)
       DO I=1,6
         IF(ITIMER.NE.0) TSTART=OMP_GET_WTIME()
          CALL mitc3p_tl_current_bubble_hessian_cached(XG,DU,ROT,H,
     &       RTIE(I),STIE(I),ZETA,VBUB,HTIE(I,:,:,:),VNDIR,XCCACHE)
         IF(ITIMER.NE.0) THESSTIME=THESSTIME+
     &        OMP_GET_WTIME()-TSTART
       ENDDO
       RETURN
       END

       SUBROUTINE mitc3p_tl_assumed_bubble_hessian_eval_cached(XG,DU,
     &     ROT,H,R,S,ZETA,VBUB,ITIMER,HTIE,HSTRAIN,THESSTIME,VNDIR,
     &     XCCACHE)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,R,S,ZETA
       REAL*8, INTENT(IN) :: VBUB(3),HTIE(6,6,2,2)
       INTEGER, INTENT(IN) :: ITIMER
        REAL*8, INTENT(OUT) :: HSTRAIN(6,2,2),THESSTIME
        REAL*8, INTENT(IN) :: VNDIR(3,3),XCCACHE(3,3)
       REAL*8 :: HRAW(6,2,2),ER,ES,TSTART
       REAL*8, EXTERNAL :: OMP_GET_WTIME
       INTEGER :: A,B
       THESSTIME=0.D0
       IF(ITIMER.NE.0) TSTART=OMP_GET_WTIME()
        CALL mitc3p_tl_current_bubble_hessian_cached(XG,DU,ROT,H,R,S,
     &     ZETA,VBUB,HRAW,VNDIR,XCCACHE)
       IF(ITIMER.NE.0) THESSTIME=OMP_GET_WTIME()-TSTART
       HSTRAIN=HRAW
       DO A=1,2
         DO B=1,2
           CALL mitc3p_shear_field(R,S,HTIE(1,5,A,B),HTIE(1,6,A,B),
     &         HTIE(2,5,A,B),HTIE(2,6,A,B),HTIE(3,5,A,B),
     &         HTIE(3,6,A,B),HTIE(4,5,A,B),HTIE(5,6,A,B),
     &         HTIE(6,5,A,B),HTIE(6,6,A,B),ER,ES)
           HSTRAIN(5,A,B)=ER
           HSTRAIN(6,A,B)=ES
         ENDDO
       ENDDO
       RETURN
       END

       SUBROUTINE mitc3p_tl_point_geometric(XG,H,HSTRAIN,STRESS,KGEO)
C     Contract the analytical covariant strain Hessian with orthonormal
C     plane-stress resultants to form the point geometric tangent.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),H,HSTRAIN(6,20,20),STRESS(5)
      REAL*8, INTENT(OUT) :: KGEO(20,20)
      REAL*8 :: P(5,5),HV(5)
      INTEGER :: I,J
      CALL mitc3p_tl_stress_transform(XG,H,P)
      KGEO=0.D0
      DO I=1,20
        DO J=1,20
          HV=(/HSTRAIN(1,I,J),HSTRAIN(2,I,J),
     &         2.D0*HSTRAIN(4,I,J),2.D0*HSTRAIN(5,I,J),
     &         2.D0*HSTRAIN(6,I,J)/)
          KGEO(I,J)=DOT_PRODUCT(STRESS,MATMUL(P,HV))
        ENDDO
      ENDDO
      RETURN
       END

       SUBROUTINE mitc3p_tl_stress_transform(XG,H,P)
C     Geometry-only map from covariant to orthonormal strain components;
C     its transpose maps orthonormal stresses to covariant weights.
C     The third covariant tangent is dX/dzeta=(H/2)*normal, so its dual
C     contributes 2/H to the physical transverse shear strains.
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),H
       REAL*8, INTENT(OUT) :: P(5,5)
       REAL*8 :: TM(3,3),TMG(18,18),XL(3,3),A(2,2),AI(2,2)
       REAL*8 :: EC(2,2),EP(2,2),SV(2),SP(2),EV
       INTEGER :: I,K
       CALL mitc3p_csys(XG,TM,TMG)
       DO I=1,3
         XL(I,:)=MATMUL(TM,XG(I,:))
       ENDDO
       A(1,1)=XL(2,1)-XL(1,1)
       A(1,2)=XL(2,2)-XL(1,2)
       A(2,1)=XL(3,1)-XL(1,1)
       A(2,2)=XL(3,2)-XL(1,2)
       EV=A(1,1)*A(2,2)-A(1,2)*A(2,1)
       IF(ABS(EV).LE.1.D-14.OR.H.LE.0.D0) THEN
         WRITE(*,*) '*ERROR in mitc3p_tl_stress_transform:'
         WRITE(*,*) '       singular reference metric'
         CALL EXIT(201)
       ENDIF
       AI(1,1)= A(2,2)/EV
       AI(1,2)=-A(1,2)/EV
       AI(2,1)=-A(2,1)/EV
       AI(2,2)= A(1,1)/EV
       P=0.D0
       DO K=1,5
         EC=0.D0
         IF(K.EQ.1) EC(1,1)=1.D0
         IF(K.EQ.2) EC(2,2)=1.D0
         IF(K.EQ.3) THEN
           EC(1,2)=0.5D0
           EC(2,1)=0.5D0
         ENDIF
         IF(K.EQ.4) THEN
           SV=(/0.5D0,0.D0/)
         ELSEIF(K.EQ.5) THEN
           SV=(/0.D0,0.5D0/)
         ENDIF
         IF(K.LE.3) THEN
           EP=MATMUL(AI,MATMUL(EC,TRANSPOSE(AI)))
           P(1,K)=EP(1,1)
           P(2,K)=EP(2,2)
           P(3,K)=2.D0*EP(1,2)
         ELSE
           SP=MATMUL(AI,SV)
           P(4,K)=4.D0*SP(1)/H
           P(5,K)=4.D0*SP(2)/H
         ENDIF
       ENDDO
       RETURN
       END

       SUBROUTINE mitc3p_tl_stress_weights(XG,H,STRESS,CWEIGHT)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),H,STRESS(5)
       REAL*8, INTENT(OUT) :: CWEIGHT(5)
       REAL*8 :: P(5,5)
       CALL mitc3p_tl_stress_transform(XG,H,P)
       CWEIGHT=MATMUL(TRANSPOSE(P),STRESS)
       RETURN
       END

       SUBROUTINE mitc3p_tl_shear_tie_coefficients(R,S,COEF)
C     Transfer assumed-shear stress weights to the six raw shear ties.
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: R,S
       REAL*8, INTENT(OUT) :: COEF(2,2,6)
       REAL*8 :: ER,ES,A(6,2),B(6,2)
       INTEGER :: I
       COEF=0.D0
       DO I=1,6
         A=0.D0
         B=0.D0
         A(I,1)=1.D0
         B(I,2)=1.D0
         CALL mitc3p_shear_field(R,S,A(1,1),A(1,2),A(2,1),A(2,2),
     &        A(3,1),A(3,2),A(4,1),A(5,2),A(6,1),A(6,2),ER,ES)
         COEF(1,1,I)=ER
         COEF(2,1,I)=ES
         CALL mitc3p_shear_field(R,S,B(1,1),B(1,2),B(2,1),B(2,2),
     &        B(3,1),B(3,2),B(4,1),B(5,2),B(6,1),B(6,2),ER,ES)
         COEF(1,2,I)=ER
         COEF(2,2,I)=ES
       ENDDO
       RETURN
       END

       SUBROUTINE mitc3p_tl_assumed_point_geometric_direct_cached(
     &     XG,DU,ROT,H,R,S,ZETA,VBUB,STRESS,HRTIE,HSTIE,KGEO,
     &     VNDIR,DVNDIR,HVNDIR,XCCACHE,PREF,COEFP)
C     Stress-weighted raw Hessian plus stress weights transferred to ties.
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,R,S,ZETA
        REAL*8, INTENT(IN) :: VBUB(3),STRESS(5)
        REAL*8, INTENT(IN) :: HRTIE(6,20,20),HSTIE(6,20,20)
        REAL*8, INTENT(OUT) :: KGEO(20,20)
        REAL*8, INTENT(IN) :: VNDIR(3,3),DVNDIR(3,3,3)
        REAL*8, INTENT(IN) :: HVNDIR(3,3,3,3),XCCACHE(3,3)
        REAL*8, INTENT(IN) :: PREF(5,5),COEFP(2,2,6)
        REAL*8 :: CWEIGHT(5),WN(3,3),KRAW(20,20)
       REAL*8 :: WR,WS
       INTEGER :: I,J,K
        CWEIGHT=MATMUL(TRANSPOSE(PREF),STRESS)
       WN=0.D0
       WN(1,1)=CWEIGHT(1)
       WN(2,2)=CWEIGHT(2)
       WN(1,2)=CWEIGHT(3)
       WN(2,1)=CWEIGHT(3)
        CALL mitc3p_tl_current_hessian_weighted(XG,DU,ROT,H,R,S,
     &     ZETA,WN,KRAW,VBUB,VNDIR,DVNDIR,HVNDIR,XCCACHE)
       KGEO=KRAW
       DO K=1,6
          WR=CWEIGHT(4)*COEFP(1,1,K)+CWEIGHT(5)*COEFP(2,1,K)
          WS=CWEIGHT(4)*COEFP(1,2,K)+CWEIGHT(5)*COEFP(2,2,K)
         DO J=1,20
           DO I=1,20
             KGEO(I,J)=KGEO(I,J)+2.D0*(WR*HRTIE(K,I,J)+
     &           WS*HSTIE(K,I,J))
           ENDDO
         ENDDO
       ENDDO
        RETURN
        END

       SUBROUTINE mitc3p_tl_assumed_bubble_hessian_eval(XG,DU,ROT,H,
     &     R,S,ZETA,VBUB,ITIMER,HTIE,HSTRAIN,THESSTIME)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,R,S,ZETA
       REAL*8, INTENT(IN) :: VBUB(3),HTIE(6,6,2,2)
       INTEGER, INTENT(IN) :: ITIMER
       REAL*8, INTENT(OUT) :: HSTRAIN(6,2,2),THESSTIME
       REAL*8 :: VNDIR(3,3),DVNDIR(3,3,3)
       REAL*8 :: XCCACHE(3,3)
        CALL mitc3p_tl_director_state_cache(XG,DU,ROT,VNDIR,DVNDIR,
     &      XCCACHE)
       CALL mitc3p_tl_assumed_bubble_hessian_eval_cached(XG,DU,ROT,H,
     &      R,S,ZETA,VBUB,ITIMER,HTIE,HSTRAIN,THESSTIME,VNDIR,
     &      XCCACHE)
       RETURN
       END

       SUBROUTINE mitc3p_tl_assumed_bubble_hessian_prepare(XG,DU,
     &     ROT,H,ZETA,VBUB,ITIMER,HTIE,THESSTIME)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,ZETA,VBUB(3)
        INTEGER, INTENT(IN) :: ITIMER
         REAL*8, INTENT(OUT) :: HTIE(6,6,2,2),THESSTIME
         REAL*8 :: VNDIR(3,3),DVNDIR(3,3,3)
        REAL*8 :: XCCACHE(3,3)
        CALL mitc3p_tl_director_state_cache(XG,DU,ROT,VNDIR,DVNDIR,
     &      XCCACHE)
       CALL mitc3p_tl_assumed_bubble_hessian_prepare_cached(XG,DU,
     &      ROT,H,ZETA,VBUB,ITIMER,HTIE,THESSTIME,VNDIR,XCCACHE)
       RETURN
       END

       SUBROUTINE mitc3p_tl_current_bubble_hessian(XG,DU,ROT,H,R,S,
     &     ZETA,VBUB,HSTRAIN)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,R,S,ZETA
       REAL*8, INTENT(IN) :: VBUB(3)
       REAL*8, INTENT(OUT) :: HSTRAIN(6,2,2)
       REAL*8 :: VNDIR(3,3),DVNDIR(3,3,3)
       REAL*8 :: XCCACHE(3,3)
       CALL mitc3p_tl_director_state_cache(XG,DU,ROT,VNDIR,DVNDIR,
     &      XCCACHE)
       CALL mitc3p_tl_current_bubble_hessian_cached(XG,DU,ROT,H,R,S,
     &      ZETA,VBUB,HSTRAIN,VNDIR,XCCACHE)
       RETURN
       END

       SUBROUTINE mitc3p_tl_assumed_point_geometric_direct(XG,DU,ROT,
     &     H,R,S,ZETA,VBUB,STRESS,HRTIE,HSTIE,KGEO)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,R,S,ZETA
       REAL*8, INTENT(IN) :: VBUB(3),STRESS(5)
       REAL*8, INTENT(IN) :: HRTIE(6,20,20),HSTIE(6,20,20)
       REAL*8, INTENT(OUT) :: KGEO(20,20)
       REAL*8 :: VNDIR(3,3),DVNDIR(3,3,3),HVNDIR(3,3,3,3)
       REAL*8 :: XCCACHE(3,3),PREF(5,5),COEFP(2,2,6)
       CALL mitc3p_tl_director_cache(XG,DU,ROT,VNDIR,DVNDIR,
     &      HVNDIR,XCCACHE)
       CALL mitc3p_tl_stress_transform(XG,H,PREF)
       CALL mitc3p_tl_shear_tie_coefficients(R,S,COEFP)
       CALL mitc3p_tl_assumed_point_geometric_direct_cached(XG,DU,
     &      ROT,H,R,S,ZETA,VBUB,STRESS,HRTIE,HSTIE,KGEO,VNDIR,
     &      DVNDIR,HVNDIR,XCCACHE,PREF,COEFP)
       RETURN
       END

       SUBROUTINE mitc3p_tl_point_geometric_bubble(XG,H,HBB,STRESS,KBB)
C     Contract the strain Hessian only over the two bubble rotations.
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),H,HBB(6,2,2),STRESS(5)
       REAL*8, INTENT(OUT) :: KBB(2,2)
       REAL*8 :: P(5,5),HV(5)
       INTEGER :: I,J
       CALL mitc3p_tl_stress_transform(XG,H,P)
       DO I=1,2
         DO J=1,2
           HV=(/HBB(1,I,J),HBB(2,I,J),2.D0*HBB(4,I,J),
     &          2.D0*HBB(5,I,J),2.D0*HBB(6,I,J)/)
           KBB(I,J)=DOT_PRODUCT(STRESS,MATMUL(P,HV))
         ENDDO
       ENDDO
       RETURN
       END

      SUBROUTINE mitc3p_tl_point_material(XG,H,ESTRAIN,BMAT,E,NU,
     &     GSHEAR,ENERGY,STRESS,FINT,KMAT)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),H,ESTRAIN(6),BMAT(6,20)
       REAL*8, INTENT(IN) :: E,NU,GSHEAR
       REAL*8, INTENT(OUT) :: ENERGY,STRESS(5),FINT(20),KMAT(20,20)
       CALL mitc3p_tl_point_material_mode(XG,H,ESTRAIN,BMAT,E,
     &     NU,GSHEAR,ENERGY,STRESS,FINT,KMAT,1)
       RETURN
       END

       SUBROUTINE mitc3p_tl_point_force(XG,H,ESTRAIN,BMAT,E,NU,
     &     GSHEAR,ENERGY,STRESS,FINT)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),H,ESTRAIN(6),BMAT(6,20)
       REAL*8, INTENT(IN) :: E,NU,GSHEAR
       REAL*8, INTENT(OUT) :: ENERGY,STRESS(5),FINT(20)
       REAL*8 :: KMAT(20,20)
       CALL mitc3p_tl_point_material_mode(XG,H,ESTRAIN,BMAT,E,
     &     NU,GSHEAR,ENERGY,STRESS,FINT,KMAT,0)
       RETURN
       END

       SUBROUTINE mitc3p_tl_point_bubble_material(XG,H,ESTRAIN,BMAT,
     &     E,NU,GSHEAR,ENERGY,STRESS,FINT,KBB)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),H,ESTRAIN(6),BMAT(6,20)
       REAL*8, INTENT(IN) :: E,NU,GSHEAR
       REAL*8, INTENT(OUT) :: ENERGY,STRESS(5),FINT(20),KBB(2,2)
       REAL*8 :: KMAT(20,20)
       CALL mitc3p_tl_point_material_mode(XG,H,ESTRAIN,BMAT,E,
     &     NU,GSHEAR,ENERGY,STRESS,FINT,KMAT,2)
       KBB=KMAT(19:20,19:20)
       RETURN
       END

       SUBROUTINE mitc3p_tl_point_material_mode(XG,H,ESTRAIN,BMAT,E,
     &     NU,GSHEAR,ENERGY,STRESS,FINT,KMAT,ITANGENT)
C     Plane-stress St. Venant-Kirchhoff material-point response for the
C     current-state MITC3+ prototype. KMAT is the material tangent only;
C     the stress-dependent geometric tangent is assembled separately.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),H,ESTRAIN(6),BMAT(6,20)
      REAL*8, INTENT(IN) :: E,NU,GSHEAR
       REAL*8, INTENT(OUT) :: ENERGY,STRESS(5),FINT(20),KMAT(20,20)
       INTEGER, INTENT(IN) :: ITANGENT
      REAL*8 :: D(5,5),BENG(5,20),EPSV(5),BCOV(5,20)
      REAL*8 :: ECOV(5),P(5,5)
      D=0.D0
      D(1,1)=E/(1.D0-NU*NU)
      D(1,2)=NU*D(1,1)
      D(2,1)=D(1,2)
      D(2,2)=D(1,1)
      D(3,3)=E/(2.D0*(1.D0+NU))
      D(4,4)=GSHEAR
      D(5,5)=GSHEAR
      CALL mitc3p_tl_stress_transform(XG,H,P)
      ECOV=(/ESTRAIN(1),ESTRAIN(2),2.D0*ESTRAIN(4),
     &       2.D0*ESTRAIN(5),2.D0*ESTRAIN(6)/)
      BCOV(1,:)=BMAT(1,:)
      BCOV(2,:)=BMAT(2,:)
      BCOV(3,:)=2.D0*BMAT(4,:)
      BCOV(4,:)=2.D0*BMAT(5,:)
      BCOV(5,:)=2.D0*BMAT(6,:)
      EPSV=MATMUL(P,ECOV)
      BENG=MATMUL(P,BCOV)
      STRESS=MATMUL(D,EPSV)
      ENERGY=0.5D0*DOT_PRODUCT(EPSV,STRESS)
      FINT=MATMUL(TRANSPOSE(BENG),STRESS)
       KMAT=0.D0
       IF(ITANGENT.EQ.1) THEN
         KMAT=MATMUL(TRANSPOSE(BENG),MATMUL(D,BENG))
       ELSEIF(ITANGENT.EQ.2) THEN
         KMAT(19:20,19:20)=MATMUL(
     &       TRANSPOSE(BENG(:,19:20)),
     &       MATMUL(D,BENG(:,19:20)))
       ENDIF
      RETURN
      END

      SUBROUTINE mitc3p_tl_material_integral(XG,DU,ROT,H,E,NU,
     &     ENERGY,FINT,KMAT)
C     Integrate the current-state StVK material response over a flat S3.
C     Uses the paper's seven-point triangle rule and three thickness points.
C     This returns only the material tangent; no bubble condensation or
C     stress-dependent geometric tangent is included.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,E,NU
      REAL*8, INTENT(OUT) :: ENERGY,FINT(20),KMAT(20,20)
      REAL*8 :: RQ(7),SQ(7),WQ(7),ZQ(3),WZ(3),EST(6),BM(6,20)
      REAL*8 :: ENPT,SPT(5),FPT(20),KPT(20,20),JAREA,FAC,G
      REAL*8 :: V1(3),V2(3),VC(3)
      REAL*8 :: VBZERO(3)
      INTEGER :: I,J,K
      RQ(1)=1.D0/3.D0
      SQ(1)=1.D0/3.D0
      WQ(1)=0.1125D0
      RQ(2)=0.059715871789770D0
      SQ(2)=0.470142064105115D0
      RQ(3)=0.470142064105115D0
      SQ(3)=0.059715871789770D0
      RQ(4)=0.470142064105115D0
      SQ(4)=0.470142064105115D0
      WQ(2:4)=0.066197076394253D0
      RQ(5)=0.797426985353087D0
      SQ(5)=0.101286507323456D0
      RQ(6)=0.101286507323456D0
      SQ(6)=0.797426985353087D0
      RQ(7)=0.101286507323456D0
      SQ(7)=0.101286507323456D0
      WQ(5:7)=0.062969590272414D0
      ZQ(1)=-SQRT(3.D0/5.D0)
      ZQ(2)=0.D0
      ZQ(3)= SQRT(3.D0/5.D0)
      WZ=(/5.D0/9.D0,8.D0/9.D0,5.D0/9.D0/)
      V1=XG(2,:)-XG(1,:)
      V2=XG(3,:)-XG(1,:)
      VC(1)=V1(2)*V2(3)-V1(3)*V2(2)
      VC(2)=V1(3)*V2(1)-V1(1)*V2(3)
      VC(3)=V1(1)*V2(2)-V1(2)*V2(1)
      JAREA=SQRT(DOT_PRODUCT(VC,VC))
      IF(JAREA.LE.1.D-14.OR.H.LE.0.D0) THEN
        WRITE(*,*) '*ERROR in mitc3p_tl_material_integral:'
        WRITE(*,*) '       degenerate geometry or thickness'
        CALL EXIT(201)
      ENDIF
      IF(E.LE.0.D0.OR.NU.LE.-1.D0.OR.NU.GE.0.5D0) THEN
        WRITE(*,*) '*ERROR in mitc3p_tl_material_integral:'
        WRITE(*,*) '       invalid isotropic elastic constants'
        CALL EXIT(201)
      ENDIF
        G=E/(2.D0*(1.D0+NU))
      VBZERO=0.D0
      ENERGY=0.D0
      FINT=0.D0
      KMAT=0.D0
      DO I=1,7
        DO J=1,3
          CALL mitc3p_tl_assumed_current(XG,DU,ROT,H,RQ(I),SQ(I),
     &         ZQ(J),EST,BM,VBZERO)
              CALL mitc3p_tl_point_material(XG,H,EST,BM,
     &         E,NU,5.D0*G/6.D0,ENPT,SPT,FPT,KPT)
          FAC=JAREA*H*WQ(I)*WZ(J)/2.D0
          ENERGY=ENERGY+FAC*ENPT
          FINT=FINT+FAC*FPT
          KMAT=KMAT+FAC*KPT
        ENDDO
      ENDDO
      RETURN
      END

      SUBROUTINE mitc3p_tl_metric_raw_map(R,S,ZETA,H,AMAP)
C     Engineering strains as a linear map of the 21 Gram entries of
C     (current edge 12, edge 13, corner directors 1:3, bubble director).
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: R,S,ZETA,H
      REAL*8, INTENT(OUT) :: AMAP(5,21)
      REAL*8 :: F(4),FR(4),FS(4),C(6,3),VAL
      INTEGER :: I,J,K,L,II(5),JJ(5)
      CALL mitc3p_shape(R,S,F,FR,FS)
      C=0.D0
      C(1,1)=1.D0
      C(2,2)=1.D0
      C(3:6,1)=0.5D0*H*ZETA*FR
      C(3:6,2)=0.5D0*H*ZETA*FS
      C(3:6,3)=0.5D0*H*F
      II=(/1,2,1,1,2/)
      JJ=(/1,2,2,3,3/)
      K=0
      DO J=1,6
        DO I=1,J
          K=K+1
          DO L=1,5
            VAL=0.5D0*C(I,II(L))*C(J,JJ(L))
            IF(I.NE.J) VAL=VAL+0.5D0*C(J,II(L))*C(I,JJ(L))
            IF(L.GE.3) VAL=2.D0*VAL
            AMAP(L,K)=VAL
          ENDDO
        ENDDO
      ENDDO
      END

      SUBROUTINE mitc3p_tl_metric_prepare(XG,H,E,NU,CM,MREF)
C     Isotropic form of mitc3p_tl_metric_prepare_mat.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),H,E,NU
      REAL*8, INTENT(OUT) :: CM(21,21),MREF(21)
      REAL*8 :: SEC(49),GD,DF(5,5,3),RZF(3,3)
      CALL mitc_iso_section(E,NU,SEC,GD,DF,RZF)
      CALL mitc3p_tl_metric_prepare_mat(XG,H,SEC,CM,MREF)
      RETURN
      END
      SUBROUTINE mitc3p_tl_metric_raw_poly(R,S,H,A0,A1,A2)
C     mitc3p_tl_metric_raw_map as polynomial A0+A1*ZETA+A2*ZETA**2.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: R,S,H
      REAL*8, INTENT(OUT) :: A0(5,21),A1(5,21),A2(5,21)
      REAL*8 :: AP(5,21),AM(5,21)
      CALL mitc3p_tl_metric_raw_map(R,S,0.D0,H,A0)
      CALL mitc3p_tl_metric_raw_map(R,S,1.D0,H,AP)
      CALL mitc3p_tl_metric_raw_map(R,S,-1.D0,H,AM)
      A1=0.5D0*(AP-AM)
      A2=0.5D0*(AP+AM)-A0
      RETURN
      END
      SUBROUTINE mitc3p_tl_metric_prepare_mat(XG,H,SEC,CM,MREF)
C     Preintegrate the seven-point rule and six assumed-shear ties. The
C     strains are quadratic in ZETA, so five moments of the plane-stress
C     stiffness through the thickness are exact for any laminate; see
C     mitc_shell_section for SEC. Flat StVK formulation only.
C     CM depends only on reference geometry, thickness and material. Its
C     caller owns it; no current-state cache or persistent state is used.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),H,SEC(49)
      REAL*8, INTENT(OUT) :: CM(21,21),MREF(21)
      REAL*8 :: RQ(7),SQ(7),WQ(7),ZQ(3),WZ(3),JAREA,G
      REAL*8 :: P(5,5),AMAP(5,21),ATIE(5,21,6,0:2)
      REAL*8 :: AZ(5,21,0:2),QM(3,3,0:4),SH(2,2),ZMOM(0:4)
      REAL*8 :: B(5,21,0:2),COEF(2,2,6),FAC,RTIE(6),STIE(6),DEL
      REAL*8 :: YREF(3,6),VN0(3)
      INTEGER :: I,J,K,L,T,M
      CALL mitc3p_tl_bubble_quadrature(XG,H,SEC(1),0.D0,RQ,SQ,WQ,ZQ,
     &     WZ,JAREA,G)
      CALL mitc3p_tl_stress_transform(XG,H,P)
      DEL=1.D-4
      RTIE=(/1.D0/6.D0,2.D0/3.D0,1.D0/6.D0,
     &     1.D0/3.D0+DEL,1.D0/3.D0-2.D0*DEL,1.D0/3.D0+DEL/)
      STIE=(/2.D0/3.D0,1.D0/6.D0,1.D0/6.D0,
     &     1.D0/3.D0-2.D0*DEL,1.D0/3.D0+DEL,1.D0/3.D0+DEL/)
      CM=0.D0
      QM=RESHAPE(SEC(1:45),(/3,3,5/))
      SH=RESHAPE(SEC(46:49),(/2,2/))
C     Moments of ZETA=2*z/h: factor 2**k; uniform section for shear.
      ZMOM=(/1.D0,0.D0,1.D0/3.D0,0.D0,1.D0/5.D0/)
      DO K=0,4
        QM(:,:,K)=2.D0**K*QM(:,:,K)
      ENDDO
      DO T=1,6
        CALL mitc3p_tl_metric_raw_poly(RTIE(T),STIE(T),H,
     &       ATIE(1,1,T,0),ATIE(1,1,T,1),ATIE(1,1,T,2))
      ENDDO
      DO I=1,7
        CALL mitc3p_tl_metric_raw_poly(RQ(I),SQ(I),H,AZ(1,1,0),
     &       AZ(1,1,1),AZ(1,1,2))
        CALL mitc3p_tl_shear_tie_coefficients(RQ(I),SQ(I),COEF)
        DO M=0,2
          AMAP=AZ(:,:,M)
          AMAP(4:5,:)=0.D0
          DO T=1,6
C           ATIE already contains twice the raw covariant shear.
            AMAP(4,:)=AMAP(4,:)+COEF(1,1,T)*ATIE(4,:,T,M)+
     &           COEF(1,2,T)*ATIE(5,:,T,M)
            AMAP(5,:)=AMAP(5,:)+COEF(2,1,T)*ATIE(4,:,T,M)+
     &           COEF(2,2,T)*ATIE(5,:,T,M)
          ENDDO
          B(:,:,M)=MATMUL(P,AMAP)
        ENDDO
        FAC=JAREA*H*WQ(I)
        DO M=0,2
          DO L=0,2
            CM=CM+FAC*(MATMUL(TRANSPOSE(B(1:3,:,M)),
     &           MATMUL(QM(:,:,M+L),B(1:3,:,L)))+
     &           ZMOM(M+L)*MATMUL(TRANSPOSE(B(4:5,:,M)),
     &           MATMUL(SH,B(4:5,:,L))))
          ENDDO
        ENDDO
      ENDDO
      YREF(:,1)=XG(2,:)-XG(1,:)
      YREF(:,2)=XG(3,:)-XG(1,:)
      VN0(1)=YREF(2,1)*YREF(3,2)-YREF(3,1)*YREF(2,2)
      VN0(2)=YREF(3,1)*YREF(1,2)-YREF(1,1)*YREF(3,2)
      VN0(3)=YREF(1,1)*YREF(2,2)-YREF(2,1)*YREF(1,2)
      VN0=VN0/SQRT(DOT_PRODUCT(VN0,VN0))
      DO I=3,6
        YREF(:,I)=VN0
      ENDDO
      K=0
      DO J=1,6
        DO I=1,J
          K=K+1
          MREF(K)=DOT_PRODUCT(YREF(:,I),YREF(:,J))
        ENDDO
      ENDDO
      END

      SUBROUTINE mitc3p_tl_metric_eval_cached(CM,MREF,VBUB,
     &     VNDIR,DVNDIR,HVNDIR,XCCACHE,ITANGENT,ENERGY,FINT,
     &     KMAT,KFULL,ITIMER,TSTRAIN,TMATERIAL,TGEOMETRIC)
C     ENERGY=delta_metric^T*CM*delta_metric/2. Differentiate the Gram
C     entries, then compose with the existing director derivatives.
C     ITANGENT: 0 force only, 1 complete tangent, 2 bubble block only.
C     HVNDIR is read only for mode 1. Mode 2 retains all 20 forces for
C     the unchanged bubble Newton residual scaling.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: CM(21,21),MREF(21),VBUB(3)
      REAL*8, INTENT(IN) :: VNDIR(3,3),DVNDIR(3,3,3)
      REAL*8, INTENT(IN) :: HVNDIR(3,3,3,3),XCCACHE(3,3)
      INTEGER, INTENT(IN) :: ITANGENT,ITIMER
      REAL*8, INTENT(OUT) :: ENERGY,FINT(20),KMAT(20,20)
      REAL*8, INTENT(OUT) :: KFULL(20,20),TSTRAIN,TMATERIAL
      REAL*8, INTENT(OUT) :: TGEOMETRIC
      REAL*8 :: Y(3,6),DY(3,6,20),JY(18,20),DM(21),W(21)
      REAL*8 :: BM(21,20),SW(6,6),PY(3,6),SY(3,6,20)
      REAL*8 :: SJ(18,20),V1B(3),V2B(3),CB(21,20),KG(20,20)
      REAL*8 :: TPOINT
      REAL*8, EXTERNAL :: OMP_GET_WTIME
      INTEGER :: I,J,K,A,B,Q,BASE,FIRST
      TSTRAIN=0.D0
      TMATERIAL=0.D0
      TGEOMETRIC=0.D0
      IF(ITIMER.NE.0) TPOINT=OMP_GET_WTIME()
      Y(:,1)=XCCACHE(:,2)-XCCACHE(:,1)
      Y(:,2)=XCCACHE(:,3)-XCCACHE(:,1)
      Y(:,3:5)=VNDIR
      Y(:,6)=VBUB/SQRT(DOT_PRODUCT(VBUB,VBUB))
      CALL mitc3p_bubble_frame(Y(:,6),V1B,V2B)
      DY=0.D0
      DO A=1,3
        DY(A,1,A)=-1.D0
        DY(A,2,A)=-1.D0
        DY(A,1,6+A)=1.D0
        DY(A,2,12+A)=1.D0
      ENDDO
      DO I=1,3
        BASE=6*(I-1)+3
        DY(:,I+2,BASE+1:BASE+3)=DVNDIR(:,:,I)
      ENDDO
      DY(:,6,19)=-V2B
      DY(:,6,20)=V1B
      K=0
      DO J=1,6
        DO I=1,J
          K=K+1
          DM(K)=DOT_PRODUCT(Y(:,I),Y(:,J))-MREF(K)
          DO Q=1,20
            BM(K,Q)=DOT_PRODUCT(DY(:,I,Q),Y(:,J))+
     &           DOT_PRODUCT(Y(:,I),DY(:,J,Q))
          ENDDO
        ENDDO
      ENDDO
      IF(ITIMER.NE.0) THEN
        TSTRAIN=OMP_GET_WTIME()-TPOINT
        TPOINT=OMP_GET_WTIME()
      ENDIF
      W=MATMUL(CM,DM)
      ENERGY=0.5D0*DOT_PRODUCT(DM,W)
      FINT=MATMUL(TRANSPOSE(BM),W)
      KMAT=0.D0
      KFULL=0.D0
      FIRST=1
      IF(ITANGENT.EQ.2) FIRST=19
      IF(ITANGENT.NE.0) THEN
        CB(:,FIRST:20)=MATMUL(CM,BM(:,FIRST:20))
        KMAT(FIRST:20,FIRST:20)=MATMUL(
     &       TRANSPOSE(BM(:,FIRST:20)),CB(:,FIRST:20))
      ENDIF
      IF(ITIMER.NE.0) TMATERIAL=OMP_GET_WTIME()-TPOINT
      IF(ITANGENT.EQ.0) RETURN
      IF(ITIMER.NE.0) TPOINT=OMP_GET_WTIME()
      SW=0.D0
      K=0
      DO J=1,6
        DO I=1,J
          K=K+1
          SW(I,J)=W(K)
          SW(J,I)=W(K)
          IF(I.EQ.J) SW(I,I)=2.D0*W(K)
        ENDDO
      ENDDO
      PY=MATMUL(Y,SW)
      SY=0.D0
      DO Q=FIRST,20
        SY(:,:,Q)=MATMUL(DY(:,:,Q),SW)
      ENDDO
      JY=RESHAPE(DY,(/18,20/))
      SJ=RESHAPE(SY,(/18,20/))
      KG=0.D0
      KG(FIRST:20,FIRST:20)=MATMUL(
     &     TRANSPOSE(JY(:,FIRST:20)),SJ(:,FIRST:20))
      IF(ITANGENT.EQ.1) THEN
        DO I=1,3
          BASE=6*(I-1)+3
          DO B=1,3
            DO A=1,3
              KG(BASE+A,BASE+B)=KG(BASE+A,BASE+B)+
     &             DOT_PRODUCT(PY(:,I+2),HVNDIR(:,A,B,I))
            ENDDO
          ENDDO
        ENDDO
      ENDIF
      DO Q=19,20
        KG(Q,Q)=KG(Q,Q)-DOT_PRODUCT(PY(:,6),Y(:,6))
      ENDDO
      KFULL=KMAT+KG
      IF(ITIMER.NE.0) TGEOMETRIC=OMP_GET_WTIME()-TPOINT
      END

      SUBROUTINE mitc3p_tl_full_integral(XG,DU,ROT,H,E,NU,
     &     ENERGY,FINT,KMAT,KFULL)
C     Current-state S3 internal force and consistent 18-DOF tangent using
C     the seven-point triangle and three-point thickness rules. The two
C     internal bubble rotations are not included or statically condensed.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),H,E,NU
      REAL*8, INTENT(OUT) :: ENERGY,FINT(20),KMAT(20,20),KFULL(20,20)
      REAL*8 :: RQ(7),SQ(7),WQ(7),ZQ(3),WZ(3),EST(6),BM(6,20)
      REAL*8 :: HS(6,20,20),ENPT,SPT(5),FPT(20),KPT(20,20)
      REAL*8 :: KG(20,20),JAREA,FAC,G,V1(3),V2(3),VC(3)
      REAL*8 :: VBZERO(3)
       INTEGER :: I,J
       RQ(1)=1.D0/3.D0
      SQ(1)=1.D0/3.D0
      WQ(1)=0.1125D0
      RQ(2)=0.059715871789770D0
      SQ(2)=0.470142064105115D0
      RQ(3)=0.470142064105115D0
      SQ(3)=0.059715871789770D0
      RQ(4)=0.470142064105115D0
      SQ(4)=0.470142064105115D0
      WQ(2:4)=0.066197076394253D0
      RQ(5)=0.797426985353087D0
      SQ(5)=0.101286507323456D0
      RQ(6)=0.101286507323456D0
      SQ(6)=0.797426985353087D0
      RQ(7)=0.101286507323456D0
      SQ(7)=0.101286507323456D0
      WQ(5:7)=0.062969590272414D0
      ZQ(1)=-SQRT(3.D0/5.D0)
      ZQ(2)=0.D0
      ZQ(3)= SQRT(3.D0/5.D0)
      WZ=(/5.D0/9.D0,8.D0/9.D0,5.D0/9.D0/)
      V1=XG(2,:)-XG(1,:)
      V2=XG(3,:)-XG(1,:)
      VC(1)=V1(2)*V2(3)-V1(3)*V2(2)
      VC(2)=V1(3)*V2(1)-V1(1)*V2(3)
      VC(3)=V1(1)*V2(2)-V1(2)*V2(1)
      JAREA=SQRT(DOT_PRODUCT(VC,VC))
      IF(JAREA.LE.1.D-14.OR.H.LE.0.D0.OR.E.LE.0.D0.OR.
     &     NU.LE.-1.D0.OR.NU.GE.0.5D0) THEN
        WRITE(*,*) '*ERROR in mitc3p_tl_full_integral:'
        WRITE(*,*) '       invalid geometry or elastic properties'
        CALL EXIT(201)
      ENDIF
      G=E/(2.D0*(1.D0+NU))
      VBZERO=0.D0
      ENERGY=0.D0
      FINT=0.D0
      KMAT=0.D0
      KFULL=0.D0
      DO I=1,7
        DO J=1,3
          CALL mitc3p_tl_assumed_current(XG,DU,ROT,H,RQ(I),SQ(I),
     &         ZQ(J),EST,BM,VBZERO)
          CALL mitc3p_tl_point_material(XG,H,EST,BM,
     &         E,NU,5.D0*G/6.D0,ENPT,SPT,FPT,KPT)
          CALL mitc3p_tl_assumed_hessian(XG,DU,ROT,H,RQ(I),SQ(I),
     &         ZQ(J),HS,VBZERO)
          CALL mitc3p_tl_point_geometric(XG,H,HS,SPT,KG)
          FAC=JAREA*H*WQ(I)*WZ(J)/2.D0
          ENERGY=ENERGY+FAC*ENPT
          FINT=FINT+FAC*FPT
           KMAT=KMAT+FAC*KPT
           KFULL=KFULL+FAC*(KPT+KG)
         ENDDO
       ENDDO
        RETURN
      END

      SUBROUTINE mitc3p_tl_full_integral_bubble(XG,DU,ROT,VBUB,
     &     H,E,NU,ENERGY,FINT,KMAT,KFULL)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),VBUB(3),H,E,NU
       REAL*8, INTENT(OUT) :: ENERGY,FINT(20),KMAT(20,20),KFULL(20,20)
       REAL*8 :: TSTRAIN,TMATERIAL,THESS,TGEOMETRIC
       CALL mitc3p_tl_full_integral_bubble_timed(XG,DU,ROT,VBUB,H,E,
     &      NU,ENERGY,FINT,KMAT,KFULL,0,TSTRAIN,TMATERIAL,THESS,
     &      TGEOMETRIC)
       RETURN
       END

       SUBROUTINE mitc3p_tl_full_integral_bubble_timed(XG,DU,ROT,VBUB,
     &     H,E,NU,ENERGY,FINT,KMAT,KFULL,ITIMER,TSTRAIN,TMATERIAL,
     &     THESS,TGEOMETRIC)
C     Seven-point/three-thickness integration with an explicit current
C     bubble director and all 20 element DOFs retained before condensation.
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),VBUB(3),H,E,NU
       REAL*8, INTENT(OUT) :: ENERGY,FINT(20),KMAT(20,20),KFULL(20,20)
       INTEGER, INTENT(IN) :: ITIMER
       REAL*8, INTENT(OUT) :: TSTRAIN,TMATERIAL,THESS,TGEOMETRIC
       REAL*8 :: RQ(7),SQ(7),WQ(7),ZQ(3),WZ(3),EST(6),BM(6,20)
       REAL*8 :: ENPT,SPT(5),FPT(20),KPT(20,20)
       REAL*8 :: KG(20,20),JAREA,FAC,G,BNORM,TPOINT
        REAL*8 :: TIER(6,3),TIES(6,3),TIEBRT(6,20,3),TIEBST(6,20,3)
        REAL*8 :: HRTIE(6,20,20,3),HSTIE(6,20,20,3)
        REAL*8 :: VNDIR(3,3),DVNDIR(3,3,3),HVNDIR(3,3,3,3)
        REAL*8 :: XCCACHE(3,3),PREF(5,5),COEFP(2,2,6)
       REAL*8, EXTERNAL :: OMP_GET_WTIME
       INTEGER :: I,J
       TSTRAIN=0.D0
       TMATERIAL=0.D0
       THESS=0.D0
       TGEOMETRIC=0.D0
       CALL mitc3p_tl_bubble_quadrature(XG,H,E,NU,RQ,SQ,WQ,ZQ,WZ,
     &     JAREA,G)
       BNORM=SQRT(DOT_PRODUCT(VBUB,VBUB))
       IF(BNORM.LE.1.D-14) THEN
         WRITE(*,*) '*ERROR in mitc3p_tl_full_integral_bubble:'
         WRITE(*,*) '       invalid bubble director'
         CALL EXIT(201)
       ENDIF
        ENERGY=0.D0
        FINT=0.D0
        KMAT=0.D0
        KFULL=0.D0
        CALL mitc3p_tl_director_cache(XG,DU,ROT,VNDIR,DVNDIR,
     &       HVNDIR,XCCACHE)
        CALL mitc3p_tl_stress_transform(XG,H,PREF)
        DO J=1,3
         IF(ITIMER.NE.0) TPOINT=OMP_GET_WTIME()
          CALL mitc3p_tl_assumed_current_prepare_cached(XG,DU,ROT,
     &       H,ZQ(J),VBUB,TIER(:,J),TIES(:,J),TIEBRT(:,:,J),
     &       TIEBST(:,:,J),VNDIR,DVNDIR,XCCACHE)
         IF(ITIMER.NE.0) TSTRAIN=TSTRAIN+OMP_GET_WTIME()-TPOINT
         IF(ITIMER.NE.0) TPOINT=OMP_GET_WTIME()
          CALL mitc3p_tl_assumed_hessian_prepare_cached(XG,DU,ROT,H,
     &       ZQ(J),VBUB,HRTIE(:,:,:,J),HSTIE(:,:,:,J),VNDIR,
     &       DVNDIR,HVNDIR,XCCACHE)
         IF(ITIMER.NE.0) THESS=THESS+OMP_GET_WTIME()-TPOINT
       ENDDO
       DO I=1,7
         CALL mitc3p_tl_shear_tie_coefficients(RQ(I),SQ(I),COEFP)
         DO J=1,3
           IF(ITIMER.NE.0) TPOINT=OMP_GET_WTIME()
            CALL mitc3p_tl_assumed_current_eval_cached(XG,DU,ROT,H,
     &         RQ(I),SQ(I),ZQ(J),VBUB,TIER(:,J),TIES(:,J),
     &         TIEBRT(:,:,J),TIEBST(:,:,J),EST,BM,VNDIR,DVNDIR,
     &         XCCACHE)
           IF(ITIMER.NE.0) TSTRAIN=TSTRAIN+OMP_GET_WTIME()-TPOINT
           IF(ITIMER.NE.0) TPOINT=OMP_GET_WTIME()
           CALL mitc3p_tl_point_material(XG,H,EST,BM,
     &         E,NU,5.D0*G/6.D0,ENPT,SPT,FPT,KPT)
           IF(ITIMER.NE.0) TMATERIAL=TMATERIAL+OMP_GET_WTIME()-TPOINT
           IF(ITIMER.NE.0) TPOINT=OMP_GET_WTIME()
            CALL mitc3p_tl_assumed_point_geometric_direct_cached(
     &         XG,DU,ROT,
     &         H,RQ(I),SQ(I),ZQ(J),VBUB,SPT,HRTIE(:,:,:,J),
     &         HSTIE(:,:,:,J),KG,VNDIR,DVNDIR,HVNDIR,XCCACHE,
     &         PREF,COEFP)
           IF(ITIMER.NE.0) TGEOMETRIC=TGEOMETRIC+
     &         OMP_GET_WTIME()-TPOINT
           FAC=JAREA*H*WQ(I)*WZ(J)/2.D0
           ENERGY=ENERGY+FAC*ENPT
           FINT=FINT+FAC*FPT
           KMAT=KMAT+FAC*KPT
           KFULL=KFULL+FAC*(KPT+KG)
         ENDDO
       ENDDO
       RETURN
       END

C     Try the committed director and a nodal-director seed. Large finite
C     rotations can put Newton in a high-energy local bubble branch when
C     started only from the previous increment's director.
      SUBROUTINE mitc3p_tl_bubble_equilibrium(XG,DU,ROT,VBUB,H,E,NU,
     &     RTOL,MAXIT,ENERGY,F18,K18,VBOUT,NITER,IFAIL,IELEM)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),VBUB(3),H,E,NU
       REAL*8, INTENT(IN) :: RTOL
       INTEGER, INTENT(IN) :: MAXIT,IELEM
       REAL*8, INTENT(OUT) :: ENERGY,F18(18),K18(18,18),VBOUT(3)
       INTEGER, INTENT(OUT) :: NITER,IFAIL
          REAL*8 :: TTOTAL,TLOOP,TFINAL,THESS,TSTRAIN,TMATERIAL
          REAL*8 :: TGEOMETRIC
         REAL*8 :: TFULLSTRAIN,TFULLMATERIAL,TFULLHESS,TFULLGEOMETRIC
       CALL mitc3p_tl_bubble_equilibrium_mode(XG,DU,ROT,VBUB,H,E,NU,
     &     RTOL,MAXIT,ENERGY,F18,K18,VBOUT,NITER,IFAIL,IELEM,0,0,
     &     TTOTAL,TLOOP,TFINAL,THESS,TSTRAIN,TMATERIAL,TGEOMETRIC,
     &     TFULLSTRAIN,TFULLMATERIAL,TFULLHESS,TFULLGEOMETRIC)
       RETURN
       END
      SUBROUTINE mitc3p_tl_bubble_equilibrium_mat(XG,DU,ROT,VBUB,H,SEC,
     &     RTOL,MAXIT,ENERGY,F18,K18,VBOUT,NITER,IFAIL,IELEM)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),VBUB(3),H
       REAL*8, INTENT(IN) :: SEC(49)
       REAL*8, INTENT(IN) :: RTOL
       INTEGER, INTENT(IN) :: MAXIT,IELEM
       REAL*8, INTENT(OUT) :: ENERGY,F18(18),K18(18,18),VBOUT(3)
       INTEGER, INTENT(OUT) :: NITER,IFAIL
          REAL*8 :: TTOTAL,TLOOP,TFINAL,THESS,TSTRAIN,TMATERIAL
          REAL*8 :: TGEOMETRIC
         REAL*8 :: TFULLSTRAIN,TFULLMATERIAL,TFULLHESS,TFULLGEOMETRIC
       CALL mitc3p_tl_bubble_equilibrium_mode_mat(XG,DU,ROT,VBUB,H,SEC,
     &     RTOL,MAXIT,ENERGY,F18,K18,VBOUT,NITER,IFAIL,IELEM,0,0,
     &     TTOTAL,TLOOP,TFINAL,THESS,TSTRAIN,TMATERIAL,TGEOMETRIC,
     &     TFULLSTRAIN,TFULLMATERIAL,TFULLHESS,TFULLGEOMETRIC)
       RETURN
       END

       SUBROUTINE mitc3p_tl_bubble_equilibrium_integral_cached(XG,DU,
     &     ROT,VBUB,H,E,NU,ENERGY,FINT,KBB,ITIMER,THESSTIME,
     &     TSTRAIN,TMATERIAL,TGEOMETRIC,VNDIR,DVNDIR,XCCACHE)
C     Integrate the force and the 2-by-2 tangent needed by bubble Newton.
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),VBUB(3),H,E,NU
        REAL*8, INTENT(OUT) :: ENERGY,FINT(20),KBB(2,2),THESSTIME
        REAL*8, INTENT(OUT) :: TSTRAIN,TMATERIAL,TGEOMETRIC
        REAL*8, INTENT(IN) :: VNDIR(3,3),DVNDIR(3,3,3)
        REAL*8, INTENT(IN) :: XCCACHE(3,3)
        REAL*8 :: RQ(7),SQ(7),WQ(7),ZQ(3),WZ(3),EST(6),BM(6,20)
        REAL*8 :: HSBB(6,2,2),KBBMAT(2,2),KBGEO(2,2)
        REAL*8 :: TIER(6,3),TIES(6,3),TIEBRT(6,20,3),TIEBST(6,20,3)
        REAL*8 :: TIEH(6,6,2,2,3)
        REAL*8 :: ENPT,SPT(5),FPT(20),JAREA,FAC,G,THESSPOINT,TPOINT
       INTEGER, INTENT(IN) :: ITIMER
       REAL*8, EXTERNAL :: OMP_GET_WTIME
       INTEGER :: I,J
       CALL mitc3p_tl_bubble_quadrature(XG,H,E,NU,RQ,SQ,WQ,ZQ,WZ,
     &     JAREA,G)
       ENERGY=0.D0
       FINT=0.D0
       KBB=0.D0
        THESSTIME=0.D0
         TSTRAIN=0.D0
         TMATERIAL=0.D0
         TGEOMETRIC=0.D0
         DO J=1,3
           IF(ITIMER.NE.0) TPOINT=OMP_GET_WTIME()
            CALL mitc3p_tl_assumed_current_prepare_cached(XG,DU,ROT,
     &         H,ZQ(J),VBUB,TIER(:,J),TIES(:,J),TIEBRT(:,:,J),
     &         TIEBST(:,:,J),VNDIR,DVNDIR,XCCACHE)
           IF(ITIMER.NE.0) TSTRAIN=TSTRAIN+
     &         OMP_GET_WTIME()-TPOINT
            CALL mitc3p_tl_assumed_bubble_hessian_prepare_cached(XG,
     &         DU,ROT,H,ZQ(J),VBUB,ITIMER,TIEH(:,:,:,:,J),THESSPOINT,
     &         VNDIR,XCCACHE)
           THESSTIME=THESSTIME+THESSPOINT
          ENDDO
          DO I=1,7
            DO J=1,3
              IF(ITIMER.NE.0) TPOINT=OMP_GET_WTIME()
               CALL mitc3p_tl_assumed_current_eval_cached(XG,DU,ROT,
     &         H,RQ(I),SQ(I),ZQ(J),VBUB,TIER(:,J),TIES(:,J),
     &         TIEBRT(:,:,J),TIEBST(:,:,J),EST,BM,VNDIR,DVNDIR,
     &         XCCACHE)
              IF(ITIMER.NE.0) TSTRAIN=TSTRAIN+
     &         OMP_GET_WTIME()-TPOINT
             IF(ITIMER.NE.0) TPOINT=OMP_GET_WTIME()
            CALL mitc3p_tl_point_bubble_material(XG,H,EST,BM,
     &         E,NU,5.D0*G/6.D0,ENPT,SPT,FPT,KBBMAT)
            IF(ITIMER.NE.0) TMATERIAL=TMATERIAL+
     &         OMP_GET_WTIME()-TPOINT
             CALL mitc3p_tl_assumed_bubble_hessian_eval_cached(XG,DU,
     &         ROT,H,RQ(I),SQ(I),ZQ(J),VBUB,ITIMER,TIEH(:,:,:,:,J),
     &         HSBB,THESSPOINT,VNDIR,XCCACHE)
            THESSTIME=THESSTIME+THESSPOINT
            IF(ITIMER.NE.0) TPOINT=OMP_GET_WTIME()
            CALL mitc3p_tl_point_geometric_bubble(XG,H,HSBB,SPT,
     &         KBGEO)
            IF(ITIMER.NE.0) TGEOMETRIC=TGEOMETRIC+
     &         OMP_GET_WTIME()-TPOINT
           FAC=JAREA*H*WQ(I)*WZ(J)/2.D0
           ENERGY=ENERGY+FAC*ENPT
           FINT=FINT+FAC*FPT
           KBB=KBB+FAC*(KBBMAT+KBGEO)
         ENDDO
       ENDDO
        RETURN
        END

       SUBROUTINE mitc3p_tl_bubble_equilibrium_integral(XG,DU,ROT,
     &     VBUB,H,E,NU,ENERGY,FINT,KBB,ITIMER,THESSTIME,TSTRAIN,
     &     TMATERIAL,TGEOMETRIC)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),VBUB(3),H,E,NU
       REAL*8, INTENT(OUT) :: ENERGY,FINT(20),KBB(2,2),THESSTIME
       REAL*8, INTENT(OUT) :: TSTRAIN,TMATERIAL,TGEOMETRIC
       INTEGER, INTENT(IN) :: ITIMER
         REAL*8 :: VNDIR(3,3),DVNDIR(3,3,3)
       REAL*8 :: XCCACHE(3,3)
       CALL mitc3p_tl_director_state_cache(XG,DU,ROT,VNDIR,DVNDIR,
     &      XCCACHE)
       CALL mitc3p_tl_bubble_equilibrium_integral_cached(XG,DU,ROT,
     &      VBUB,H,E,NU,ENERGY,FINT,KBB,ITIMER,THESSTIME,TSTRAIN,
     &      TMATERIAL,TGEOMETRIC,VNDIR,DVNDIR,XCCACHE)
       RETURN
       END

       SUBROUTINE mitc3p_tl_bubble_force_integral_cached(XG,DU,ROT,
     &     VBUB,H,E,NU,ENERGY,FINT,VNDIR,DVNDIR,XCCACHE)
C     Integrate only energy and force for a converged bubble director.
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),VBUB(3),H,E,NU
         REAL*8, INTENT(OUT) :: ENERGY,FINT(20)
         REAL*8, INTENT(IN) :: VNDIR(3,3),DVNDIR(3,3,3),XCCACHE(3,3)
        REAL*8 :: RQ(7),SQ(7),WQ(7),ZQ(3),WZ(3),EST(6),BM(6,20)
        REAL*8 :: ENPT,SPT(5),FPT(20),KPT(20,20),JAREA,FAC,G
        REAL*8 :: TIER(6,3),TIES(6,3),TIEBRT(6,20,3),TIEBST(6,20,3)
        INTEGER :: I,J
       CALL mitc3p_tl_bubble_quadrature(XG,H,E,NU,RQ,SQ,WQ,ZQ,WZ,
     &     JAREA,G)
        ENERGY=0.D0
        FINT=0.D0
        DO J=1,3
           CALL mitc3p_tl_assumed_current_prepare_cached(XG,DU,ROT,H,
     &        ZQ(J),VBUB,TIER(:,J),TIES(:,J),TIEBRT(:,:,J),
     &        TIEBST(:,:,J),VNDIR,DVNDIR,XCCACHE)
        ENDDO
        DO I=1,7
          DO J=1,3
             CALL mitc3p_tl_assumed_current_eval_cached(XG,DU,ROT,H,
     &         RQ(I),SQ(I),ZQ(J),VBUB,TIER(:,J),TIES(:,J),
     &         TIEBRT(:,:,J),TIEBST(:,:,J),EST,BM,VNDIR,DVNDIR,
     &         XCCACHE)
           CALL mitc3p_tl_point_force(XG,H,EST,BM,
     &         E,NU,5.D0*G/6.D0,ENPT,SPT,FPT)
           FAC=JAREA*H*WQ(I)*WZ(J)/2.D0
           ENERGY=ENERGY+FAC*ENPT
           FINT=FINT+FAC*FPT
         ENDDO
       ENDDO
         RETURN
        END

       SUBROUTINE mitc3p_tl_bubble_force_integral(XG,DU,ROT,VBUB,
     &     H,E,NU,ENERGY,FINT)
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),VBUB(3),H,E,NU
       REAL*8, INTENT(OUT) :: ENERGY,FINT(20)
       REAL*8 :: VNDIR(3,3),DVNDIR(3,3,3)
       REAL*8 :: XCCACHE(3,3)
       CALL mitc3p_tl_director_state_cache(XG,DU,ROT,VNDIR,DVNDIR,
     &      XCCACHE)
       CALL mitc3p_tl_bubble_force_integral_cached(XG,DU,ROT,VBUB,H,
     &      E,NU,ENERGY,FINT,VNDIR,DVNDIR,XCCACHE)
       RETURN
       END

      SUBROUTINE mitc3p_tl_bubble_quadrature(XG,H,E,NU,RQ,SQ,WQ,
     &     ZQ,WZ,JAREA,G)
C     Shared integration rule and geometry/material validation.
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),H,E,NU
       REAL*8, INTENT(OUT) :: RQ(7),SQ(7),WQ(7),ZQ(3),WZ(3),JAREA,G
       REAL*8 :: V1(3),V2(3),VC(3)
       RQ(1)=1.D0/3.D0
       SQ(1)=1.D0/3.D0
       WQ(1)=0.1125D0
       RQ(2)=0.059715871789770D0
       SQ(2)=0.470142064105115D0
       RQ(3)=0.470142064105115D0
       SQ(3)=0.059715871789770D0
       RQ(4)=0.470142064105115D0
       SQ(4)=0.470142064105115D0
       WQ(2:4)=0.066197076394253D0
       RQ(5)=0.797426985353087D0
       SQ(5)=0.101286507323456D0
       RQ(6)=0.101286507323456D0
       SQ(6)=0.797426985353087D0
       RQ(7)=0.101286507323456D0
       SQ(7)=0.101286507323456D0
       WQ(5:7)=0.062969590272414D0
       ZQ(1)=-SQRT(3.D0/5.D0)
       ZQ(2)=0.D0
       ZQ(3)=SQRT(3.D0/5.D0)
       WZ=(/5.D0/9.D0,8.D0/9.D0,5.D0/9.D0/)
       V1=XG(2,:)-XG(1,:)
       V2=XG(3,:)-XG(1,:)
       VC(1)=V1(2)*V2(3)-V1(3)*V2(2)
       VC(2)=V1(3)*V2(1)-V1(1)*V2(3)
       VC(3)=V1(1)*V2(2)-V1(2)*V2(1)
       JAREA=SQRT(DOT_PRODUCT(VC,VC))
       IF(JAREA.LE.1.D-14.OR.H.LE.0.D0.OR.E.LE.0.D0.OR.
     &     NU.LE.-1.D0.OR.NU.GE.0.5D0) THEN
         WRITE(*,*) '*ERROR in mitc3p_tl_bubble_quadrature:'
         WRITE(*,*) '       invalid geometry or material'
         CALL EXIT(201)
       ENDIF
       G=E/(2.D0*(1.D0+NU))
       RETURN
       END

      SUBROUTINE mitc3p_tl_bubble_equilibrium_mode(
     &     XG,DU,ROT,VBUB,H,E,NU,
     &     RTOL,MAXIT,ENERGY,F18,K18,VBOUT,NITER,IFAIL,IELEM,
     &     ITIMER,IFORCEONLY,TTOTAL,TLOOP,TFINAL,THESS,
     &     TSTRAIN,TMATERIAL,TGEOMETRIC,TFULLSTRAIN,
     &     TFULLMATERIAL,TFULLHESS,TFULLGEOMETRIC)
C     Isotropic form of mitc3p_tl_bubble_equilibrium_mode_mat.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),VBUB(3),H,E,NU
      REAL*8, INTENT(IN) :: RTOL
      INTEGER, INTENT(IN) :: MAXIT
      REAL*8, INTENT(OUT) :: ENERGY,F18(18),K18(18,18),VBOUT(3)
      INTEGER, INTENT(OUT) :: NITER,IFAIL
      INTEGER, INTENT(IN) :: IELEM
      INTEGER, INTENT(IN) :: ITIMER
       INTEGER, INTENT(IN) :: IFORCEONLY
        REAL*8, INTENT(OUT) :: TTOTAL,TLOOP,TFINAL,THESS
         REAL*8, INTENT(OUT) :: TSTRAIN,TMATERIAL,TGEOMETRIC
         REAL*8, INTENT(OUT) :: TFULLSTRAIN,TFULLMATERIAL
         REAL*8, INTENT(OUT) :: TFULLHESS,TFULLGEOMETRIC
      REAL*8 :: SEC(49),GD,DF(5,5,3),RZF(3,3)
      CALL mitc_iso_section(E,NU,SEC,GD,DF,RZF)
      CALL mitc3p_tl_bubble_equilibrium_mode_mat(
     &     XG,DU,ROT,VBUB,H,SEC,
     &     RTOL,MAXIT,ENERGY,F18,K18,VBOUT,NITER,IFAIL,IELEM,
     &     ITIMER,IFORCEONLY,TTOTAL,TLOOP,TFINAL,THESS,
     &     TSTRAIN,TMATERIAL,TGEOMETRIC,TFULLSTRAIN,
     &     TFULLMATERIAL,TFULLHESS,TFULLGEOMETRIC)
      RETURN
      END

      SUBROUTINE mitc3p_tl_bubble_equilibrium_mode_mat(
     &     XG,DU,ROT,VBUB,H,SEC,
     &     RTOL,MAXIT,ENERGY,F18,K18,VBOUT,NITER,IFAIL,IELEM,
     &     ITIMER,IFORCEONLY,TTOTAL,TLOOP,TFINAL,THESS,
     &     TSTRAIN,TMATERIAL,TGEOMETRIC,TFULLSTRAIN,
     &     TFULLMATERIAL,TFULLHESS,TFULLGEOMETRIC)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),VBUB(3),H
      REAL*8, INTENT(IN) :: SEC(49)
      REAL*8, INTENT(IN) :: RTOL
      INTEGER, INTENT(IN) :: MAXIT
      REAL*8, INTENT(OUT) :: ENERGY,F18(18),K18(18,18),VBOUT(3)
      INTEGER, INTENT(OUT) :: NITER,IFAIL
      INTEGER, INTENT(IN) :: IELEM
      INTEGER, INTENT(IN) :: ITIMER
       INTEGER, INTENT(IN) :: IFORCEONLY
        REAL*8, INTENT(OUT) :: TTOTAL,TLOOP,TFINAL,THESS
         REAL*8, INTENT(OUT) :: TSTRAIN,TMATERIAL,TGEOMETRIC
         REAL*8, INTENT(OUT) :: TFULLSTRAIN,TFULLMATERIAL
         REAL*8, INTENT(OUT) :: TFULLHESS,TFULLGEOMETRIC
      REAL*8 :: VMEAN(3),EOLD,EMEAN,FOLD(18),FMEAN(18)
       REAL*8 :: KOLD(18,18),KMEAN(18,18),BOLD(3),BMEAN(3),DIST
       REAL*8 :: CM(21,21),MREF(21)
       INTEGER :: IFDEFERFULL
         REAL*8 :: TSTART,TSEEDLOOP,TSEEDFINAL,TSEEDHESS
         REAL*8 :: METRIC_KEY(59)
        REAL*8 :: TSEEDSTRAIN,TSEEDMATERIAL,TSEEDGEOMETRIC
       REAL*8 :: TSEEDFULLSTRAIN,TSEEDFULLMATERIAL
       REAL*8 :: TSEEDFULLHESS,TSEEDFULLGEOMETRIC
       INTEGER :: IOLD,IMEAN,IFOLD,IFMEAN
       INTEGER :: METRIC_CACHE_HIT
       REAL*8, EXTERNAL :: OMP_GET_WTIME
       EXTERNAL ccx_element_state_mitc3p_metric_get
      EXTERNAL ccx_element_state_mitc3p_metric_put
      TTOTAL=0.D0
       TLOOP=0.D0
       TFINAL=0.D0
        THESS=0.D0
        TSTRAIN=0.D0
        TMATERIAL=0.D0
       TGEOMETRIC=0.D0
       TFULLSTRAIN=0.D0
       TFULLMATERIAL=0.D0
       TFULLHESS=0.D0
       TFULLGEOMETRIC=0.D0
       IF(ITIMER.NE.0) TSTART=OMP_GET_WTIME()
C     Reference-only preparation is local to this element invocation.
C     Share it across both seeds, every Newton iterate and final response.
       METRIC_KEY(1:9)=RESHAPE(XG,(/9/))
       METRIC_KEY(10)=H
       METRIC_KEY(11:59)=SEC
       CALL ccx_element_state_mitc3p_metric_get(IELEM,METRIC_KEY,
     &     CM,MREF,METRIC_CACHE_HIT)
        IF(METRIC_CACHE_HIT.EQ.0) THEN
          CALL mitc3p_tl_metric_prepare_mat(XG,H,SEC,CM,MREF)
          CALL ccx_element_state_mitc3p_metric_put(IELEM,METRIC_KEY,CM,
     &       MREF)
        ENDIF
       IF(ITIMER.NE.0) TLOOP=OMP_GET_WTIME()-TSTART
       CALL mitc3p_nodal_director(XG,ROT,VMEAN)
       DIST=SQRT(DOT_PRODUCT(VBUB-VMEAN,VBUB-VMEAN))
C     Keep both seed solves, but defer the expensive full tangent and
C     condensation until the existing energy/status rule chooses a winner.
       IFDEFERFULL=0
       IF(IFORCEONLY.EQ.0) IFDEFERFULL=1
       CALL mitc3p_tl_bubble_seed_prepared(XG,DU,ROT,VBUB,
     &     RTOL,MAXIT,EOLD,FOLD,KOLD,BOLD,IOLD,IFOLD,IELEM,1,ITIMER,
     &     IFORCEONLY,IFDEFERFULL,TSEEDLOOP,TSEEDFINAL,TSEEDHESS,
     &     TSEEDSTRAIN,TSEEDMATERIAL,TSEEDGEOMETRIC,
     &     TSEEDFULLSTRAIN,TSEEDFULLMATERIAL,TSEEDFULLHESS,
     &     TSEEDFULLGEOMETRIC,CM,MREF)
      TLOOP=TLOOP+TSEEDLOOP
      TFINAL=TFINAL+TSEEDFINAL
        THESS=THESS+TSEEDHESS
        TSTRAIN=TSTRAIN+TSEEDSTRAIN
        TMATERIAL=TMATERIAL+TSEEDMATERIAL
        TGEOMETRIC=TGEOMETRIC+TSEEDGEOMETRIC
        TFULLSTRAIN=TFULLSTRAIN+TSEEDFULLSTRAIN
        TFULLMATERIAL=TFULLMATERIAL+TSEEDFULLMATERIAL
        TFULLHESS=TFULLHESS+TSEEDFULLHESS
        TFULLGEOMETRIC=TFULLGEOMETRIC+TSEEDFULLGEOMETRIC
      IF(DIST.LE.1.D-8) THEN
        ENERGY=EOLD
        F18=FOLD
        K18=KOLD
        VBOUT=BOLD
         NITER=IOLD
         IFAIL=IFOLD
         IF(IFORCEONLY.EQ.0.AND.IFAIL.EQ.0) THEN
           CALL mitc3p_tl_bubble_finalize_cached(XG,DU,ROT,VBOUT,CM,
     &         MREF,ITIMER,ENERGY,F18,K18,TSEEDFINAL,
     &         TFULLSTRAIN,TFULLMATERIAL,TFULLGEOMETRIC)
           TFINAL=TFINAL+TSEEDFINAL
         ENDIF
         IF(ITIMER.NE.0) TTOTAL=OMP_GET_WTIME()-TSTART
         RETURN
      ENDIF
      CALL mitc3p_tl_bubble_seed_prepared(XG,DU,ROT,VMEAN,
     &     RTOL,MAXIT,EMEAN,FMEAN,KMEAN,BMEAN,IMEAN,IFMEAN,IELEM,2,
     &     ITIMER,IFORCEONLY,IFDEFERFULL,TSEEDLOOP,TSEEDFINAL,
     &     TSEEDHESS,
     &     TSEEDSTRAIN,TSEEDMATERIAL,TSEEDGEOMETRIC,
     &     TSEEDFULLSTRAIN,TSEEDFULLMATERIAL,TSEEDFULLHESS,
     &     TSEEDFULLGEOMETRIC,CM,MREF)
      TLOOP=TLOOP+TSEEDLOOP
      TFINAL=TFINAL+TSEEDFINAL
        THESS=THESS+TSEEDHESS
        TSTRAIN=TSTRAIN+TSEEDSTRAIN
        TMATERIAL=TMATERIAL+TSEEDMATERIAL
        TGEOMETRIC=TGEOMETRIC+TSEEDGEOMETRIC
        TFULLSTRAIN=TFULLSTRAIN+TSEEDFULLSTRAIN
        TFULLMATERIAL=TFULLMATERIAL+TSEEDFULLMATERIAL
        TFULLHESS=TFULLHESS+TSEEDFULLHESS
        TFULLGEOMETRIC=TFULLGEOMETRIC+TSEEDFULLGEOMETRIC
      NITER=IOLD+IMEAN
      IF(IFOLD.EQ.0.AND.IFMEAN.EQ.0) THEN
        IF(EMEAN.LT.EOLD) THEN
          ENERGY=EMEAN
          F18=FMEAN
          K18=KMEAN
          VBOUT=BMEAN
        ELSE
          ENERGY=EOLD
          F18=FOLD
          K18=KOLD
          VBOUT=BOLD
        ENDIF
        IFAIL=0
      ELSEIF(IFMEAN.EQ.0) THEN
        ENERGY=EMEAN
        F18=FMEAN
        K18=KMEAN
        VBOUT=BMEAN
        IFAIL=0
       ELSE
         ENERGY=EOLD
         F18=FOLD
         K18=KOLD
         VBOUT=BOLD
         IFAIL=IFOLD
       ENDIF
       IF(IFORCEONLY.EQ.0.AND.IFAIL.EQ.0) THEN
         CALL mitc3p_tl_bubble_finalize_cached(XG,DU,ROT,VBOUT,CM,
     &       MREF,ITIMER,ENERGY,F18,K18,TSEEDFINAL,
     &       TFULLSTRAIN,TFULLMATERIAL,TFULLGEOMETRIC)
         TFINAL=TFINAL+TSEEDFINAL
       ENDIF
       IF(ITIMER.NE.0) TTOTAL=OMP_GET_WTIME()-TSTART
       RETURN
       END

       SUBROUTINE mitc3p_tl_bubble_finalize_cached(XG,DU,ROT,VBUB,
     &     CM,MREF,ITIMER,ENERGY,F18,K18,TFINAL,TSTRAIN,TMATERIAL,
     &     TGEOMETRIC)
C     Construct and condense the full response only for the selected seed.
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),VBUB(3)
       REAL*8, INTENT(IN) :: CM(21,21),MREF(21)
       INTEGER, INTENT(IN) :: ITIMER
       REAL*8, INTENT(OUT) :: ENERGY,F18(18),K18(18,18),TFINAL
       REAL*8, INTENT(OUT) :: TSTRAIN,TMATERIAL,TGEOMETRIC
       REAL*8 :: VNDIR(3,3),DVNDIR(3,3,3),HVNDIR(3,3,3,3)
       REAL*8 :: XCCACHE(3,3),F20(20),KMAT(20,20),KFULL(20,20)
       REAL*8 :: RCOND(18),DBUB(2),TSTART
       REAL*8, EXTERNAL :: OMP_GET_WTIME
       TFINAL=0.D0
       IF(ITIMER.NE.0) TSTART=OMP_GET_WTIME()
       CALL mitc3p_tl_director_cache(XG,DU,ROT,VNDIR,DVNDIR,
     &     HVNDIR,XCCACHE)
       CALL mitc3p_tl_metric_eval_cached(CM,MREF,VBUB,VNDIR,DVNDIR,
     &     HVNDIR,XCCACHE,1,ENERGY,F20,KMAT,KFULL,ITIMER,TSTRAIN,
     &     TMATERIAL,TGEOMETRIC)
       IF(ITIMER.NE.0) TFINAL=OMP_GET_WTIME()-TSTART
       CALL mitc3p_condense_residual(KFULL,F20,RCOND,K18,DBUB)
       F18=RCOND
       RETURN
       END

      SUBROUTINE mitc3p_tl_buckle_mat(XG,DU,ROT,VBUB,H,SEC,U1,KG18)
C     Change KG18 of the condensed tangent with the section resultants
C     that the small displacements U1 cause in the deformed element; the
C     geometry stays at DU, ROT and the equilibrated bubble director VBUB.
C     mitc3p_tl_metric_eval_cached forms the resultants CM*(G-MREF) from
C     the products G of the vectors Y: with MREF=G-dG(U1) they are those
C     of the increment dG.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),VBUB(3),H,SEC(49)
      REAL*8, INTENT(IN) :: U1(18)
      REAL*8, INTENT(OUT) :: KG18(18,18)
      REAL*8 :: CM(21,21),MREF(21),VNDIR(3,3),DVNDIR(3,3,3)
      REAL*8 :: HVNDIR(3,3,3,3),XCCACHE(3,3),ENERGY,F20(20),KMAT(20,20)
      REAL*8 :: KFULL(20,20),KG20(20,20),T1,T2,T3,TC(20,18),DET
      REAL*8 :: AI(2,2),U20(20),Y(3,6),D(3,6),V1B(3),V2B(3)
      INTEGER :: I,J,K
      CALL mitc3p_tl_metric_prepare_mat(XG,H,SEC,CM,MREF)
      CALL mitc3p_tl_director_cache(XG,DU,ROT,VNDIR,DVNDIR,
     &     HVNDIR,XCCACHE)
      CALL mitc3p_tl_metric_eval_cached(CM,MREF,VBUB,VNDIR,DVNDIR,
     &     HVNDIR,XCCACHE,1,ENERGY,F20,KMAT,KFULL,0,T1,T2,T3)
C     The bubble follows the nodes: TC=d(20 DOFs)/d(18 DOFs).
      DET=KFULL(19,19)*KFULL(20,20)-KFULL(19,20)*KFULL(20,19)
      IF(ABS(DET).LE.1.D-14*MAXVAL(ABS(KFULL(19:20,19:20)))**2) THEN
        WRITE(*,*) '*ERROR in mitc3p_tl_buckle_mat: singular bubble'
        CALL EXIT(201)
      ENDIF
      AI(1,:)=(/KFULL(20,20),-KFULL(19,20)/)/DET
      AI(2,:)=(/-KFULL(20,19),KFULL(19,19)/)/DET
      TC=0.D0
      DO I=1,18
        TC(I,I)=1.D0
      ENDDO
      TC(19:20,:)=-MATMUL(AI,KFULL(19:20,1:18))
      U20=MATMUL(TC,U1)
C     Vectors Y as in mitc3p_tl_metric_eval_cached and their increments.
      Y(:,1)=XCCACHE(:,2)-XCCACHE(:,1)
      Y(:,2)=XCCACHE(:,3)-XCCACHE(:,1)
      Y(:,3:5)=VNDIR
      Y(:,6)=VBUB/SQRT(DOT_PRODUCT(VBUB,VBUB))
      CALL mitc3p_bubble_frame(Y(:,6),V1B,V2B)
      D(:,1)=U20(7:9)-U20(1:3)
      D(:,2)=U20(13:15)-U20(1:3)
      DO I=1,3
        D(:,I+2)=MATMUL(DVNDIR(:,:,I),U20(6*I-2:6*I))
      ENDDO
      D(:,6)=-V2B*U20(19)+V1B*U20(20)
      K=0
      DO J=1,6
        DO I=1,J
          K=K+1
          MREF(K)=DOT_PRODUCT(Y(:,I),Y(:,J))-
     &         DOT_PRODUCT(D(:,I),Y(:,J))-DOT_PRODUCT(Y(:,I),D(:,J))
        ENDDO
      ENDDO
      CALL mitc3p_tl_metric_eval_cached(CM,MREF,VBUB,VNDIR,DVNDIR,
     &     HVNDIR,XCCACHE,1,ENERGY,F20,KMAT,KFULL,0,T1,T2,T3)
      KG20=KFULL-KMAT
      KG18=MATMUL(TRANSPOSE(TC),MATMUL(KG20,TC))
      RETURN
      END

      SUBROUTINE mitc3p_tl_internal_force_recovery(XG,DU,ROT,VBUB,
     &     AOFF,H,SEC,GD,IELEM,ITIMER,ENERGY,F18,VBOUT,NITER,IFAIL,
     &     TTOTAL,TLOOP,TFINAL,THESS,TSTRAIN,TMATERIAL,TGEOMETRIC)
C     Recover the complete nonlinear MITC3+ internal force at fixed nodal
C     state: equilibrate the bubble, add drilling stabilization, and map
C     the local resultants back through the element offset transform.
       IMPLICIT NONE
       REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),VBUB(3)
       REAL*8, INTENT(IN) :: AOFF(18,18),H,SEC(49),GD
       INTEGER, INTENT(IN) :: IELEM,ITIMER
       REAL*8, INTENT(OUT) :: ENERGY,F18(18),VBOUT(3)
       INTEGER, INTENT(OUT) :: NITER,IFAIL
       REAL*8, INTENT(OUT) :: TTOTAL,TLOOP,TFINAL,THESS
        REAL*8, INTENT(OUT) :: TSTRAIN,TMATERIAL,TGEOMETRIC
        REAL*8 :: TFULLSTRAIN,TFULLMATERIAL,TFULLHESS,TFULLGEOMETRIC
        REAL*8 :: FLOCAL(18),KLOCAL(18,18),FDRILL(18)
        REAL*8 :: HN(3),GDRILL
       CALL mitc3p_tl_bubble_equilibrium_mode_mat(XG,DU,ROT,VBUB,H,SEC,
     &     1.D-8,30,ENERGY,FLOCAL,KLOCAL,VBOUT,NITER,IFAIL,IELEM,
     &     ITIMER,1,TTOTAL,TLOOP,TFINAL,THESS,TSTRAIN,TMATERIAL,
     &     TGEOMETRIC,TFULLSTRAIN,TFULLMATERIAL,TFULLHESS,
     &     TFULLGEOMETRIC)
       IF(IFAIL.NE.0) RETURN
       F18=MATMUL(TRANSPOSE(AOFF),FLOCAL)
       HN=H
       CALL mitc3p_drill_gamma(XG,HN,GD,GDRILL)
       CALL mitc3p_tl_drilling_force(XG,DU,ROT,GDRILL,FDRILL)
       F18=F18+MATMUL(TRANSPOSE(AOFF),FDRILL)
       RETURN
       END

      SUBROUTINE mitc3p_tl_bubble_equilibrium_seed(XG,DU,ROT,VBUB,
     &     H,E,NU,RTOL,MAXIT,ENERGY,F18,K18,VBOUT,NITER,IFAIL,
     &     IELEM,ISEED,ITIMER,IFORCEONLY,TLOOP,TFINAL,THESS,
     &     TSTRAIN,TMATERIAL,TGEOMETRIC,TFULLSTRAIN,
     &     TFULLMATERIAL,TFULLHESS,TFULLGEOMETRIC)
C     Standalone seed entry point; the two-seed driver prepares only once.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),VBUB(3)
      REAL*8, INTENT(IN) :: H,E,NU,RTOL
      INTEGER, INTENT(IN) :: MAXIT,IELEM,ISEED,ITIMER,IFORCEONLY
      REAL*8, INTENT(OUT) :: ENERGY,F18(18),K18(18,18),VBOUT(3)
      INTEGER, INTENT(OUT) :: NITER,IFAIL
      REAL*8, INTENT(OUT) :: TLOOP,TFINAL,THESS,TSTRAIN,TMATERIAL
      REAL*8, INTENT(OUT) :: TGEOMETRIC,TFULLSTRAIN,TFULLMATERIAL
      REAL*8, INTENT(OUT) :: TFULLHESS,TFULLGEOMETRIC
      REAL*8 :: CM(21,21),MREF(21),TSTART,TPREP
      REAL*8, EXTERNAL :: OMP_GET_WTIME
      TPREP=0.D0
      IF(ITIMER.NE.0) TSTART=OMP_GET_WTIME()
      CALL mitc3p_tl_metric_prepare(XG,H,E,NU,CM,MREF)
      IF(ITIMER.NE.0) TPREP=OMP_GET_WTIME()-TSTART
      CALL mitc3p_tl_bubble_seed_prepared(XG,DU,ROT,VBUB,
     &     RTOL,MAXIT,ENERGY,F18,K18,VBOUT,NITER,IFAIL,IELEM,
     &     ISEED,ITIMER,IFORCEONLY,0,TLOOP,TFINAL,THESS,TSTRAIN,
     &     TMATERIAL,TGEOMETRIC,TFULLSTRAIN,TFULLMATERIAL,
     &     TFULLHESS,TFULLGEOMETRIC,CM,MREF)
      TLOOP=TLOOP+TPREP
      END

      SUBROUTINE mitc3p_tl_bubble_noise(CM,MREF,XCCACHE,FNOISE)
C     Rounding bound of the two bubble forces F=(dm/dq)^T*CM*(m-mref).
C     The Gram entries m=Yi.Yj carry an absolute error of about
C     eps*|Yi|*|Yj|, with edge vectors formed from absolute coordinates.
C     A smaller bubble residual is not attainable, however small the load.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: CM(21,21),MREF(21),XCCACHE(3,3)
      REAL*8, INTENT(OUT) :: FNOISE
      REAL*8 :: YN(6),YA(6),ERRM(21)
      INTEGER :: I,J,K
      YN=1.D0
      YN(1)=SQRT(MREF(1))
      YN(2)=SQRT(MREF(3))
      YA=YN
      YA(1:2)=YN(1:2)+MAXVAL(ABS(XCCACHE))
      K=0
      DO J=1,6
        DO I=1,J
          K=K+1
          ERRM(K)=EPSILON(1.D0)*(YA(I)*YN(J)+YA(J)*YN(I))
        ENDDO
      ENDDO
      FNOISE=0.D0
C     Entries 16..20 pair the bubble director with the other five vectors.
      DO I=1,5
        FNOISE=FNOISE+YN(I)*DOT_PRODUCT(ABS(CM(15+I,:)),ERRM)
      ENDDO
      RETURN
      END

       SUBROUTINE mitc3p_tl_bubble_seed_prepared(XG,DU,ROT,VBUB,
     &     RTOL,MAXIT,ENERGY,F18,K18,VBOUT,NITER,IFAIL,
     &     IELEM,ISEED,ITIMER,IFORCEONLY,IFDEFERFULL,TLOOP,TFINAL,
     &     THESS,
     &     TSTRAIN,TMATERIAL,TGEOMETRIC,TFULLSTRAIN,
     &     TFULLMATERIAL,TFULLHESS,TFULLGEOMETRIC,CM,MREF)
C     Solve the two nonlinear internal bubble equilibrium equations by
C     element-local Newton iterations, then return force-only or condensed
C     response. IFDEFERFULL leaves the full response to the two-seed driver.
C     VBOUT is the updated director and must be retained by the caller.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),VBUB(3),RTOL
      REAL*8, INTENT(IN) :: CM(21,21),MREF(21)
      INTEGER, INTENT(IN) :: MAXIT
      REAL*8, INTENT(OUT) :: ENERGY,F18(18),K18(18,18),VBOUT(3)
      INTEGER, INTENT(OUT) :: NITER,IFAIL
      INTEGER, INTENT(IN) :: IELEM,ISEED
      INTEGER, INTENT(IN) :: ITIMER
        INTEGER, INTENT(IN) :: IFORCEONLY,IFDEFERFULL
        REAL*8, INTENT(OUT) :: TLOOP,TFINAL,THESS
         REAL*8, INTENT(OUT) :: TSTRAIN,TMATERIAL,TGEOMETRIC
         REAL*8, INTENT(OUT) :: TFULLSTRAIN,TFULLMATERIAL
         REAL*8, INTENT(OUT) :: TFULLHESS,TFULLGEOMETRIC
       REAL*8 :: F20(20),KMAT(20,20),KBB(2,2),KFULL(20,20),RCOND(18)
      REAL*8 :: DBUB(2),A(2,2),RB(2),DET,DNORM,FSCALE
      REAL*8 :: VNEW(3),ENORM,RESLIMIT,DETMAX,FNOISE,DPREV
       REAL*8 :: TSTART,THESSTIME,TSTRAINPOINT,TMATERIALPOINT
        REAL*8 :: TGEOMETRICPOINT
         REAL*8 :: VNDIR(3,3),DVNDIR(3,3,3)
      REAL*8 :: HVNDIR(3,3,3,3)
       REAL*8 :: XCCACHE(3,3)
      INTEGER :: I
      REAL*8, EXTERNAL :: OMP_GET_WTIME
       TLOOP=0.D0
       TFINAL=0.D0
        THESS=0.D0
        TSTRAIN=0.D0
        TMATERIAL=0.D0
        TGEOMETRIC=0.D0
        TFULLSTRAIN=0.D0
        TFULLMATERIAL=0.D0
        TFULLHESS=0.D0
        TFULLGEOMETRIC=0.D0
      VBOUT=VBUB
      ENORM=SQRT(DOT_PRODUCT(VBOUT,VBOUT))
      IFAIL=1
      NITER=0
      F18=0.D0
      K18=0.D0
      IF(ENORM.LE.1.D-14.OR.RTOL.LE.0.D0.OR.MAXIT.LE.0) RETURN
       VBOUT=VBOUT/ENORM
       IF(ITIMER.NE.0) TSTART=OMP_GET_WTIME()
        CALL mitc3p_tl_director_state_cache(XG,DU,ROT,VNDIR,DVNDIR,
     &      XCCACHE)
      HVNDIR=0.D0
      THESSTIME=0.D0
      CALL mitc3p_tl_bubble_noise(CM,MREF,XCCACHE,FNOISE)
      DPREV=HUGE(1.D0)
        DO I=1,MAXIT
         NITER=I
         CALL mitc3p_tl_metric_eval_cached(CM,MREF,VBOUT,VNDIR,
     &       DVNDIR,HVNDIR,XCCACHE,2,ENERGY,F20,KMAT,KFULL,
     &       ITIMER,TSTRAINPOINT,TMATERIALPOINT,TGEOMETRICPOINT)
         KBB=KFULL(19:20,19:20)
        THESS=THESS+THESSTIME
        TSTRAIN=TSTRAIN+TSTRAINPOINT
        TMATERIAL=TMATERIAL+TMATERIALPOINT
        TGEOMETRIC=TGEOMETRIC+TGEOMETRICPOINT
        RB=F20(19:20)
        DNORM=SQRT(DOT_PRODUCT(RB,RB))
        FSCALE=MAX(1.D0,SQRT(DOT_PRODUCT(F20(1:18),F20(1:18))))
        IF(DNORM.LE.RTOL*FSCALE) THEN
          IFAIL=0
          EXIT
        ENDIF
C       Newton no longer improves and the residual is rounding noise.
        IF(DNORM.LE.FNOISE.AND.DNORM.GT.0.5D0*DPREV) THEN
          IFAIL=0
          EXIT
        ENDIF
        DPREV=DNORM
        A=KBB
        DET=A(1,1)*A(2,2)-A(1,2)*A(2,1)
        DETMAX=1.D-14*MAX(1.D0,MAXVAL(ABS(A))**2)
        IF(ABS(DET).LE.DETMAX) THEN
          IF(IELEM.GT.0) WRITE(*,*)
     &         '*INFO MITC3+ bubble failure: element=',IELEM,
     &         ' seed=',ISEED,' reason=singular bubble tangent',
     &         ' local_iteration=',I,' residual_norm=',DNORM,
     &         ' residual_limit=',RTOL*FSCALE,' det=',DET,
     &         ' det_limit=',DETMAX
          FLUSH(6)
          IF(ITIMER.NE.0) TLOOP=OMP_GET_WTIME()-TSTART
          RETURN
        ENDIF
        DBUB(1)=-(A(2,2)*RB(1)-A(1,2)*RB(2))/DET
        DBUB(2)=-(-A(2,1)*RB(1)+A(1,1)*RB(2))/DET
        CALL mitc3p_bubble_update(VBOUT,DBUB(1),DBUB(2),VNEW)
        VBOUT=VNEW
      ENDDO
      IF(ITIMER.NE.0) THEN
        TLOOP=OMP_GET_WTIME()-TSTART
        TSTART=OMP_GET_WTIME()
      ENDIF
        IF(IFORCEONLY.NE.0.OR.IFDEFERFULL.NE.0) THEN
         CALL mitc3p_tl_metric_eval_cached(CM,MREF,VBOUT,VNDIR,
     &       DVNDIR,HVNDIR,XCCACHE,0,ENERGY,F20,KMAT,KFULL,
     &       ITIMER,TSTRAINPOINT,TMATERIALPOINT,TGEOMETRICPOINT)
       ELSE
         CALL mitc3p_tl_director_cache(XG,DU,ROT,VNDIR,DVNDIR,
     &        HVNDIR,XCCACHE)
         CALL mitc3p_tl_metric_eval_cached(CM,MREF,VBOUT,VNDIR,
     &       DVNDIR,HVNDIR,XCCACHE,1,ENERGY,F20,KMAT,KFULL,
     &       ITIMER,TFULLSTRAIN,TFULLMATERIAL,TFULLGEOMETRIC)
       ENDIF
      IF(ITIMER.NE.0) TFINAL=OMP_GET_WTIME()-TSTART
      RB=F20(19:20)
      DNORM=SQRT(DOT_PRODUCT(RB,RB))
      FSCALE=MAX(1.D0,SQRT(DOT_PRODUCT(F20(1:18),F20(1:18))))
      RESLIMIT=MAX(RTOL*FSCALE,FNOISE)
      IF(DNORM.GT.RESLIMIT) THEN
        IFAIL=1
        IF(IELEM.GT.0) WRITE(*,*)
     &       '*INFO MITC3+ bubble failure: element=',IELEM,
     &       ' seed=',ISEED,' reason=iteration limit',
     &       ' local_iterations=',NITER,' residual_norm=',DNORM,
     &       ' residual_limit=',RESLIMIT
        FLUSH(6)
        RETURN
      ENDIF
       IF(IFORCEONLY.NE.0.OR.IFDEFERFULL.NE.0) THEN
        F18=F20(1:18)
        K18=0.D0
      ELSE
        CALL mitc3p_condense_residual(KFULL,F20,RCOND,K18,DBUB)
        F18=RCOND
      ENDIF
      IFAIL=0
      RETURN
      END

      SUBROUTINE mitc3p_tl_incremental_map(ROT,F18,K18)
C     Map derivatives in total rotation-vector coordinates to the spatial
C     rotational increments used by addshell: R_new=Exp(delta)*R_current.
C     For each node, T=dr/ddelta is the Jacobian of log(Exp(delta)*C).
C     Differentiating the mapped force along the same left update needs
C     dT/ddelta = H + T*(e_j x e_k)/2, where H is the symmetric second
C     derivative of r(delta), evaluated centrally per node.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: ROT(3,3)
      REAL*8, INTENT(INOUT) :: F18(18),K18(18,18)
      REAL*8 :: T(18,18),KN(18,18),FN(18),HROT(3,3,3,3)
      REAL*8 :: DEL(3),RP(3),RM(3),RPP(3),RPM(3),RMP(3),RMM(3)
      REAL*8 :: CROSS(3),EPS,C0(3,3),CD(3,3),CP(3,3),CM(3,3)
      INTEGER :: I,J,K,A,BASE
      EPS=1.D-4
      T=0.D0
      DO I=1,18
        T(I,I)=1.D0
      ENDDO
      DO I=1,3
        BASE=6*(I-1)+3
        CALL rotationvectorinv(C0,ROT(:,I))
        DO J=1,3
          DEL=0.D0
          DEL(J)=EPS
          CALL rotationvectorinv(CD,DEL)
          CP=MATMUL(CD,C0)
          CALL rotationvector(CP,RP)
          DEL(J)=-EPS
          CALL rotationvectorinv(CD,DEL)
          CM=MATMUL(CD,C0)
          CALL rotationvector(CM,RM)
          T(BASE+1:BASE+3,BASE+J)=
     &         (RP- RM)/(2.D0*EPS)
          HROT(:,J,J,I)=(RP-2.D0*ROT(:,I)+RM)/(EPS*EPS)
          DO K=J+1,3
            DEL=0.D0
            DEL(J)= EPS
            DEL(K)= EPS
            CALL rotationvectorinv(CD,DEL)
            CALL rotationvector(MATMUL(CD,C0),RPP)
            DEL(K)=-EPS
            CALL rotationvectorinv(CD,DEL)
            CALL rotationvector(MATMUL(CD,C0),RPM)
            DEL(J)=-EPS
            DEL(K)= EPS
            CALL rotationvectorinv(CD,DEL)
            CALL rotationvector(MATMUL(CD,C0),RMP)
            DEL(K)=-EPS
            CALL rotationvectorinv(CD,DEL)
            CALL rotationvector(MATMUL(CD,C0),RMM)
            HROT(:,J,K,I)=(RPP-RPM-RMP+RMM)/(4.D0*EPS*EPS)
            HROT(:,K,J,I)=HROT(:,J,K,I)
          ENDDO
        ENDDO
      ENDDO
      FN=MATMUL(TRANSPOSE(T),F18)
      KN=MATMUL(TRANSPOSE(T),MATMUL(K18,T))
      DO I=1,3
        BASE=6*(I-1)+3
        DO J=1,3
          DO K=1,3
            CROSS=0.D0
            IF(J.EQ.2.AND.K.EQ.3) CROSS(1)=1.D0
            IF(J.EQ.3.AND.K.EQ.2) CROSS(1)=-1.D0
            IF(J.EQ.3.AND.K.EQ.1) CROSS(2)=1.D0
            IF(J.EQ.1.AND.K.EQ.3) CROSS(2)=-1.D0
            IF(J.EQ.1.AND.K.EQ.2) CROSS(3)=1.D0
            IF(J.EQ.2.AND.K.EQ.1) CROSS(3)=-1.D0
            DO A=1,3
              KN(BASE+J,BASE+K)=KN(BASE+J,BASE+K)+
     &             F18(BASE+A)*(HROT(A,J,K,I)+0.5D0*
     &             (T(BASE+A,BASE+1)*CROSS(1)+
     &              T(BASE+A,BASE+2)*CROSS(2)+
     &              T(BASE+A,BASE+3)*CROSS(3)))
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      F18=FN
      K18=KN
      RETURN
      END

      SUBROUTINE mitc3p_rotation_retract(ROT,DELTA,ROTNEW)
C     Apply the same left-composed rotational increment as addshell.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: ROT(3),DELTA(3)
      REAL*8, INTENT(OUT) :: ROTNEW(3)
      REAL*8 :: C0(3,3),CD(3,3),CN(3,3)
      CALL rotationvectorinv(C0,ROT)
      CALL rotationvectorinv(CD,DELTA)
      CN=MATMUL(CD,C0)
      CALL rotationvector(CN,ROTNEW)
      RETURN
      END

      SUBROUTINE mitc3p_tl_increment(R,S,ZETA,H,G,DU,ALPHA,BETA,
     &     VN,V1,V2,ESTRAIN,BMAT)
C     Covariant incremental Green-Lagrange strain for the MITC3+ shell
C     displacement increment, Jeon et al. (2015), Eqs. (18)-(28).
C     G(:,1:3) are the current covariant base vectors; DU(:,1:3) are
C     incremental corner translations; rotations are in the current
C     director frame and include the condensed bubble rotation at node 4.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: R,S,ZETA,H,G(3,3),DU(3,3)
      REAL*8, INTENT(IN) :: ALPHA(4),BETA(4),VN(3,4),V1(3,4),V2(3,4)
      REAL*8, INTENT(OUT) :: ESTRAIN(6),BMAT(6,20)
      REAL*8 :: F(4),FR(4),FS(4),HR(3),HS(3)
      REAL*8 :: DD(3,4),UG(3,3),E(3,3),ROT2,DDD(3),DUG(3,3)
      INTEGER :: I,J,IDOF,INODE,ICOMP,IA
      CALL mitc3p_shape(R,S,F,FR,FS)
      HR=(/-1.D0,1.D0,0.D0/)
      HS=(/-1.D0,0.D0,1.D0/)
      DD=0.D0
      DO I=1,4
        ROT2=ALPHA(I)*ALPHA(I)+BETA(I)*BETA(I)
        DD(:,I)=-ALPHA(I)*V2(:,I)+BETA(I)*V1(:,I)-
     &       0.5D0*ROT2*VN(:,I)
      ENDDO
      UG=0.D0
      DO I=1,3
        UG(:,1)=UG(:,1)+HR(I)*DU(:,I)+
     &       0.5D0*ZETA*H*FR(I)*DD(:,I)
        UG(:,2)=UG(:,2)+HS(I)*DU(:,I)+
     &       0.5D0*ZETA*H*FS(I)*DD(:,I)
      ENDDO
      UG(:,1)=UG(:,1)+0.5D0*ZETA*H*FR(4)*DD(:,4)
      UG(:,2)=UG(:,2)+0.5D0*ZETA*H*FS(4)*DD(:,4)
      DO I=1,4
        UG(:,3)=UG(:,3)+0.5D0*H*F(I)*DD(:,I)
      ENDDO
      DO I=1,3
        DO J=1,3
          E(I,J)=0.5D0*(DOT_PRODUCT(UG(:,I),G(:,J))+
     &         DOT_PRODUCT(G(:,I),UG(:,J))+
     &         DOT_PRODUCT(UG(:,I),UG(:,J)))
        ENDDO
      ENDDO
      ESTRAIN(1)=E(1,1)
      ESTRAIN(2)=E(2,2)
      ESTRAIN(3)=E(3,3)
      ESTRAIN(4)=E(1,2)
      ESTRAIN(5)=E(1,3)
      ESTRAIN(6)=E(2,3)
C     Consistent derivative of the point strains with respect to the
C     three corner translations/rotations and two bubble rotations.
      BMAT=0.D0
      DO IDOF=1,20
        DUG=0.D0
        IF(IDOF.LE.18) THEN
          INODE=(IDOF-1)/6+1
          ICOMP=MOD(IDOF-1,6)+1
          IF(ICOMP.LE.3) THEN
            DUG(ICOMP,1)=HR(INODE)
            DUG(ICOMP,2)=HS(INODE)
          ELSEIF(ICOMP.EQ.4) THEN
            IA=INODE
            DDD=-V2(:,IA)-ALPHA(IA)*VN(:,IA)
            DUG(:,1)=0.5D0*ZETA*H*FR(IA)*DDD
            DUG(:,2)=0.5D0*ZETA*H*FS(IA)*DDD
            DUG(:,3)=0.5D0*H*F(IA)*DDD
          ELSEIF(ICOMP.EQ.5) THEN
            IA=INODE
            DDD=V1(:,IA)-BETA(IA)*VN(:,IA)
            DUG(:,1)=0.5D0*ZETA*H*FR(IA)*DDD
            DUG(:,2)=0.5D0*ZETA*H*FS(IA)*DDD
            DUG(:,3)=0.5D0*H*F(IA)*DDD
          ENDIF
        ELSE
          IA=IDOF-18
          IF(IA.EQ.1) THEN
            DDD=-V2(:,4)-ALPHA(4)*VN(:,4)
          ELSE
            DDD=V1(:,4)-BETA(4)*VN(:,4)
          ENDIF
          DUG(:,1)=0.5D0*ZETA*H*FR(4)*DDD
          DUG(:,2)=0.5D0*ZETA*H*FS(4)*DDD
          DUG(:,3)=0.5D0*H*F(4)*DDD
        ENDIF
        BMAT(1,IDOF)=DOT_PRODUCT(G(:,1)+UG(:,1),DUG(:,1))
        BMAT(2,IDOF)=DOT_PRODUCT(G(:,2)+UG(:,2),DUG(:,2))
        BMAT(3,IDOF)=DOT_PRODUCT(G(:,3)+UG(:,3),DUG(:,3))
        BMAT(4,IDOF)=0.5D0*(
     &       DOT_PRODUCT(G(:,2)+UG(:,2),DUG(:,1))+
     &       DOT_PRODUCT(G(:,1)+UG(:,1),DUG(:,2)))
        BMAT(5,IDOF)=0.5D0*(
     &       DOT_PRODUCT(G(:,3)+UG(:,3),DUG(:,1))+
     &       DOT_PRODUCT(G(:,1)+UG(:,1),DUG(:,3)))
        BMAT(6,IDOF)=0.5D0*(
     &       DOT_PRODUCT(G(:,3)+UG(:,3),DUG(:,2))+
     &       DOT_PRODUCT(G(:,2)+UG(:,2),DUG(:,3)))
      ENDDO
      RETURN
      END

      SUBROUTINE mitc3p_mglobal(XG,RHO,H,MG)
C     Consistent triangular shell mass: translation and in-plane rotary inertia.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),RHO,H
      REAL*8, INTENT(OUT) :: MG(18,18)
      REAL*8 :: TM(3,3),TMG(18,18),XL(3,3),XC(3),ML(18,18)
      REAL*8 :: AREA,DET,N(3),DX(3),DY(3),W,MTR,MROT
      INTEGER :: I,J,K,L,II,IP
      XC=(XG(1,:)+XG(2,:)+XG(3,:))/3.D0
      CALL mitc3p_csys(XG,TM,TMG)
      DO I=1,3
        XL(I,:)=MATMUL(TM,XG(I,:)-XC)
      ENDDO
      DET=(XL(2,1)-XL(1,1))*(XL(3,2)-XL(1,2))-
     &    (XL(3,1)-XL(1,1))*(XL(2,2)-XL(1,2))
      AREA=ABS(DET)/2.D0
      DX(1)=(XL(2,2)-XL(3,2))/DET
      DX(2)=(XL(3,2)-XL(1,2))/DET
      DX(3)=(XL(1,2)-XL(2,2))/DET
      DY(1)=(XL(3,1)-XL(2,1))/DET
      DY(2)=(XL(1,1)-XL(3,1))/DET
      DY(3)=(XL(2,1)-XL(1,1))/DET
      ML=0.D0
      MTR=RHO*H
      MROT=RHO*H**3/12.D0
      DO IP=1,3
        N=1.D0/6.D0
        N(IP)=2.D0/3.D0
        W=AREA/3.D0
        DO I=1,3
          DO J=1,3
            DO K=1,3
              ML(6*(I-1)+K,6*(J-1)+K)=
     &            ML(6*(I-1)+K,6*(J-1)+K)+
     &            MTR*N(I)*N(J)*W
            ENDDO
            DO K=4,5
              ML(6*(I-1)+K,6*(J-1)+K)=
     &            ML(6*(I-1)+K,6*(J-1)+K)+
     &            MROT*N(I)*N(J)*W
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      MG=MATMUL(TRANSPOSE(TMG),MATMUL(ML,TMG))
      RETURN
      END

      SUBROUTINE mitc3p_mglobal_nodal(XG,RHO,HN,MG)
C     One-layer form of mitc3p_mglobal_section.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),RHO,HN(3)
      REAL*8, INTENT(OUT) :: MG(18,18)
      CALL mitc3p_mglobal_section(XG,RHO,1.D0,HN,MG)
      RETURN
      END

      SUBROUTINE mitc3p_mglobal_section(XG,RHO,RROT,HN,MG)
C     MITC3+ consistent mass with linear corner thickness interpolation,
C     about the centre of mass of the section; see mitc_section_mass.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),RHO,RROT,HN(3)
      REAL*8, INTENT(OUT) :: MG(18,18)
      REAL*8 :: TM(3,3),TMG(18,18),XL(3,3),XC(3),ML(18,18)
      REAL*8 :: DET,DX(3),DY(3),N(3),W,MTR,MROT,H,R,S
      INTEGER :: I,J,K,L,II,IP
      XC=(XG(1,:)+XG(2,:)+XG(3,:))/3.D0
      CALL mitc3p_csys(XG,TM,TMG)
      DO I=1,3
        XL(I,:)=MATMUL(TM,XG(I,:)-XC)
      ENDDO
      DET=(XL(2,1)-XL(1,1))*(XL(3,2)-XL(1,2))-
     &    (XL(3,1)-XL(1,1))*(XL(2,2)-XL(1,2))
      DX(1)=(XL(2,2)-XL(3,2))/DET
      DX(2)=(XL(3,2)-XL(1,2))/DET
      DX(3)=(XL(1,2)-XL(2,2))/DET
      DY(1)=(XL(3,1)-XL(2,1))/DET
      DY(2)=(XL(1,1)-XL(3,1))/DET
      DY(3)=(XL(2,1)-XL(1,1))/DET
      ML=0.D0
      DO IP=1,3
        N=1.D0/6.D0
        N(IP)=2.D0/3.D0
        R=N(2)
        S=N(3)
        CALL mitc3p_thickness(R,S,HN,H)
        IF(H.LE.0.D0) THEN
          WRITE(*,*) '*ERROR in mitc3p_mglobal_nodal: nonpositive'
          WRITE(*,*) '       interpolated thickness'
          CALL EXIT(201)
        ENDIF
        W=ABS(DET)/6.D0
        MTR=RHO*H
        MROT=RROT*RHO*H**3/12.D0
        DO I=1,3
          DO J=1,3
            DO K=1,3
              ML(6*(I-1)+K,6*(J-1)+K)=
     &            ML(6*(I-1)+K,6*(J-1)+K)+MTR*N(I)*N(J)*W
            ENDDO
            DO K=4,5
              ML(6*(I-1)+K,6*(J-1)+K)=
     &            ML(6*(I-1)+K,6*(J-1)+K)+MROT*N(I)*N(J)*W
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      MG=MATMUL(TRANSPOSE(TMG),MATMUL(ML,TMG))
      RETURN
      END

      SUBROUTINE mitc3p_kg(XG,STRES,H,KG)
C     Initial-stress stiffness from three bottom/top triangle stress pairs.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),STRES(6,6),H
      REAL*8, INTENT(OUT) :: KG(18,18)
      REAL*8 :: TM(3,3),TMG(18,18),XL(3,3),XC(3),KL(18,18)
      REAL*8 :: DET,DX(3),DY(3),SIGG(3,3),SIGL(3,3),SIG(2,2)
      REAL*8 :: G(2,3,18),Z,FAC,VAL,AREA
      INTEGER :: I,J,K,IP,ISIDE,P,Q,NODE,BASE
      XC=(XG(1,:)+XG(2,:)+XG(3,:))/3.D0
      CALL mitc3p_csys(XG,TM,TMG)
      DO I=1,3
        XL(I,:)=MATMUL(TM,XG(I,:)-XC)
      ENDDO
      DET=(XL(2,1)-XL(1,1))*(XL(3,2)-XL(1,2))-
     &    (XL(3,1)-XL(1,1))*(XL(2,2)-XL(1,2))
      AREA=ABS(DET)/2.D0
      DX(1)=(XL(2,2)-XL(3,2))/DET
      DX(2)=(XL(3,2)-XL(1,2))/DET
      DX(3)=(XL(1,2)-XL(2,2))/DET
      DY(1)=(XL(3,1)-XL(2,1))/DET
      DY(2)=(XL(1,1)-XL(3,1))/DET
      DY(3)=(XL(2,1)-XL(1,1))/DET
      KL=0.D0
      DO IP=1,3
        DO ISIDE=1,2
          K=2*(IP-1)+ISIDE
          SIGG=0.D0
          SIGG(1,1)=STRES(1,K)
          SIGG(2,2)=STRES(2,K)
          SIGG(3,3)=STRES(3,K)
          SIGG(1,2)=STRES(4,K)
          SIGG(2,1)=STRES(4,K)
          SIGG(1,3)=STRES(5,K)
          SIGG(3,1)=STRES(5,K)
          SIGG(2,3)=STRES(6,K)
          SIGG(3,2)=STRES(6,K)
          SIGL=MATMUL(TM,MATMUL(SIGG,TRANSPOSE(TM)))
          SIG(1,1)=SIGL(1,1)
          SIG(2,2)=SIGL(2,2)
          SIG(1,2)=SIGL(1,2)
          SIG(2,1)=SIGL(2,1)
          Z=-H/2.D0
          IF(ISIDE.EQ.2) Z=H/2.D0
          G=0.D0
          DO NODE=1,3
            BASE=6*(NODE-1)
            G(1,1,BASE+1)=DX(NODE)
            G(2,1,BASE+1)=DY(NODE)
            G(1,2,BASE+2)=DX(NODE)
            G(2,2,BASE+2)=DY(NODE)
            G(1,3,BASE+3)=DX(NODE)
            G(2,3,BASE+3)=DY(NODE)
            G(1,2,BASE+4)=-Z*DX(NODE)
            G(2,2,BASE+4)=-Z*DY(NODE)
            G(1,1,BASE+5)= Z*DX(NODE)
            G(2,1,BASE+5)= Z*DY(NODE)
          ENDDO
          FAC=AREA*H/6.D0
          DO P=1,18
            DO Q=1,18
              VAL=0.D0
              DO NODE=1,3
                VAL=VAL+SIG(1,1)*G(1,NODE,P)*G(1,NODE,Q)+
     &              SIG(2,2)*G(2,NODE,P)*G(2,NODE,Q)+
     &              SIG(1,2)*(G(1,NODE,P)*G(2,NODE,Q)+
     &              G(2,NODE,P)*G(1,NODE,Q))
              ENDDO
              KL(P,Q)=KL(P,Q)-FAC*VAL
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      KG=MATMUL(TRANSPOSE(TMG),MATMUL(KL,TMG))
      RETURN
      END

      SUBROUTINE mitc3p_kg_nodal(XG,STRES,HN,KG)
C     Initial-stress stiffness from three bottom/top triangle stress pairs.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),STRES(6,6),HN(3)
      REAL*8, INTENT(OUT) :: KG(18,18)
      REAL*8 :: TM(3,3),TMG(18,18),XL(3,3),XC(3),KL(18,18)
      REAL*8 :: DET,DX(3),DY(3),SIGG(3,3),SIGL(3,3),SIG(2,2)
      REAL*8 :: G(2,3,18),Z,FAC,VAL,AREA,H,R,S,N(3)
      INTEGER :: I,J,K,IP,ISIDE,P,Q,NODE,BASE
      XC=(XG(1,:)+XG(2,:)+XG(3,:))/3.D0
      CALL mitc3p_csys(XG,TM,TMG)
      DO I=1,3
        XL(I,:)=MATMUL(TM,XG(I,:)-XC)
      ENDDO
      DET=(XL(2,1)-XL(1,1))*(XL(3,2)-XL(1,2))-
     &    (XL(3,1)-XL(1,1))*(XL(2,2)-XL(1,2))
      AREA=ABS(DET)/2.D0
      DX(1)=(XL(2,2)-XL(3,2))/DET
      DX(2)=(XL(3,2)-XL(1,2))/DET
      DX(3)=(XL(1,2)-XL(2,2))/DET
      DY(1)=(XL(3,1)-XL(2,1))/DET
      DY(2)=(XL(1,1)-XL(3,1))/DET
      DY(3)=(XL(2,1)-XL(1,1))/DET
      KL=0.D0
      DO IP=1,3
        N=1.D0/6.D0
        N(IP)=2.D0/3.D0
        R=N(2)
        S=N(3)
        CALL mitc3p_thickness(R,S,HN,H)
        IF(H.LE.0.D0) THEN
          WRITE(*,*) '*ERROR in mitc3p_kg_nodal: nonpositive thickness'
          CALL EXIT(201)
        ENDIF
        DO ISIDE=1,2
          K=2*(IP-1)+ISIDE
          SIGG=0.D0
          SIGG(1,1)=STRES(1,K)
          SIGG(2,2)=STRES(2,K)
          SIGG(3,3)=STRES(3,K)
          SIGG(1,2)=STRES(4,K)
          SIGG(2,1)=STRES(4,K)
          SIGG(1,3)=STRES(5,K)
          SIGG(3,1)=STRES(5,K)
          SIGG(2,3)=STRES(6,K)
          SIGG(3,2)=STRES(6,K)
          SIGL=MATMUL(TM,MATMUL(SIGG,TRANSPOSE(TM)))
          SIG(1,1)=SIGL(1,1)
          SIG(2,2)=SIGL(2,2)
          SIG(1,2)=SIGL(1,2)
          SIG(2,1)=SIGL(2,1)
          Z=-H/2.D0
          IF(ISIDE.EQ.2) Z=H/2.D0
          G=0.D0
          DO NODE=1,3
            BASE=6*(NODE-1)
            G(1,1,BASE+1)=DX(NODE)
            G(2,1,BASE+1)=DY(NODE)
            G(1,2,BASE+2)=DX(NODE)
            G(2,2,BASE+2)=DY(NODE)
            G(1,3,BASE+3)=DX(NODE)
            G(2,3,BASE+3)=DY(NODE)
            G(1,2,BASE+4)=-Z*DX(NODE)
            G(2,2,BASE+4)=-Z*DY(NODE)
            G(1,1,BASE+5)= Z*DX(NODE)
            G(2,1,BASE+5)= Z*DY(NODE)
          ENDDO
          FAC=AREA*H/6.D0
          DO P=1,18
            DO Q=1,18
              VAL=0.D0
              DO NODE=1,3
                VAL=VAL+SIG(1,1)*G(1,NODE,P)*G(1,NODE,Q)+
     &              SIG(2,2)*G(2,NODE,P)*G(2,NODE,Q)+
     &              SIG(1,2)*(G(1,NODE,P)*G(2,NODE,Q)+
     &              G(2,NODE,P)*G(1,NODE,Q))
              ENDDO
              KL(P,Q)=KL(P,Q)-FAC*VAL
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      KG=MATMUL(TRANSPOSE(TMG),MATMUL(KL,TMG))
      RETURN
      END

      SUBROUTINE mitc3p_coriolis(XG,RHO,H,OMX,AXIS,OFFSET,C)
C     Consistent translational Coriolis matrix for a rotating S3 shell.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),RHO,H,OMX,AXIS(3),OFFSET
      REAL*8, INTENT(INOUT) :: C(18,18)
      REAL*8 :: SPIN(3,3),DET,AREA,N(3),FACTOR,W
      INTEGER :: I,J,K,L,IP,II,JJ
      DET=(XG(2,1)-XG(1,1))*(XG(3,2)-XG(1,2))-
     &    (XG(3,1)-XG(1,1))*(XG(2,2)-XG(1,2))
C     Use the element frame area for arbitrarily oriented planar triangles.
      BLOCK
        REAL*8 TM(3,3),TMG(18,18),XL(3,3),XC(3)
        XC=(XG(1,:)+XG(2,:)+XG(3,:))/3.D0
        CALL mitc3p_csys(XG,TM,TMG)
        DO I=1,3
          XL(I,:)=MATMUL(TM,XG(I,:)-XC)
        ENDDO
        DET=(XL(2,1)-XL(1,1))*(XL(3,2)-XL(1,2))-
     &      (XL(3,1)-XL(1,1))*(XL(2,2)-XL(1,2))
      END BLOCK
      AREA=ABS(DET)/2.D0
      SPIN(1,1)=0.D0
      SPIN(1,2)=-AXIS(3)
      SPIN(1,3)= AXIS(2)
      SPIN(2,1)= AXIS(3)
      SPIN(2,2)=0.D0
      SPIN(2,3)=-AXIS(1)
      SPIN(3,1)=-AXIS(2)
      SPIN(3,2)= AXIS(1)
      SPIN(3,3)=0.D0
      DO IP=1,3
        N=1.D0/6.D0
        N(IP)=2.D0/3.D0
        W=AREA/3.D0
        FACTOR=2.D0*RHO*H*DSQRT(OMX)*W
        DO I=1,3
          DO J=1,3
            DO II=1,3
              DO JJ=1,3
                C(6*(I-1)+II,6*(J-1)+JJ)=
     &              C(6*(I-1)+II,6*(J-1)+JJ)+
     &              FACTOR*N(I)*N(J)*SPIN(II,JJ)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      CALL mitc3p_offset_transform(XG,H,OFFSET,C)
      RETURN
      END

      SUBROUTINE mitc3p_coriolis_nodal(XG,RHO,HN,OMX,AXIS,OFFSET,C)
C     Consistent translational Coriolis matrix for a rotating S3 shell.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),RHO,HN(3),OMX,AXIS(3),OFFSET
      REAL*8, INTENT(INOUT) :: C(18,18)
      REAL*8 :: SPIN(3,3),DET,AREA,N(3),FACTOR,W,H,AOFF(18,18)
      INTEGER :: I,J,K,L,IP,II,JJ
      DET=(XG(2,1)-XG(1,1))*(XG(3,2)-XG(1,2))-
     &    (XG(3,1)-XG(1,1))*(XG(2,2)-XG(1,2))
C     Use the element frame area for arbitrarily oriented planar triangles.
      BLOCK
        REAL*8 TM(3,3),TMG(18,18),XL(3,3),XC(3)
        XC=(XG(1,:)+XG(2,:)+XG(3,:))/3.D0
        CALL mitc3p_csys(XG,TM,TMG)
        DO I=1,3
          XL(I,:)=MATMUL(TM,XG(I,:)-XC)
        ENDDO
        DET=(XL(2,1)-XL(1,1))*(XL(3,2)-XL(1,2))-
     &      (XL(3,1)-XL(1,1))*(XL(2,2)-XL(1,2))
      END BLOCK
      AREA=ABS(DET)/2.D0
      SPIN(1,1)=0.D0
      SPIN(1,2)=-AXIS(3)
      SPIN(1,3)= AXIS(2)
      SPIN(2,1)= AXIS(3)
      SPIN(2,2)=0.D0
      SPIN(2,3)=-AXIS(1)
      SPIN(3,1)=-AXIS(2)
      SPIN(3,2)= AXIS(1)
      SPIN(3,3)=0.D0
      DO IP=1,3
        N=1.D0/6.D0
        N(IP)=2.D0/3.D0
        W=AREA/3.D0
        CALL mitc3p_thickness(N(2),N(3),HN,H)
        IF(H.LE.0.D0) CALL EXIT(201)
        FACTOR=2.D0*RHO*H*DSQRT(OMX)*W
        DO I=1,3
          DO J=1,3
            DO II=1,3
              DO JJ=1,3
                C(6*(I-1)+II,6*(J-1)+JJ)=
     &              C(6*(I-1)+II,6*(J-1)+JJ)+
     &              FACTOR*N(I)*N(J)*SPIN(II,JJ)
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      CALL mitc3p_offset_matrix_nodal(XG,HN,OFFSET,AOFF)
      C=MATMUL(TRANSPOSE(AOFF),MATMUL(C,AOFF))
      RETURN
      END

      SUBROUTINE mitc3p_shear_field(R,S,ERTA,ESTA,ERTB,ESTB,
     &     ERTC,ESTC,ERTD,ESTE,ERTF,ESTF,ERTR,ESTR)
C     Published MITC3+ covariant assumed-shear interpolation, Eq. (17).
C     Ties A/B/C define the constant part; D/E/F define the twisting part.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: R,S,ERTA,ESTA,ERTB,ESTB,ERTC,ESTC
      REAL*8, INTENT(IN) :: ERTD,ESTE,ERTF,ESTF
      REAL*8, INTENT(OUT) :: ERTR,ESTR
      REAL*8 :: E1TA,E2TB,E3TC,ERT0,EST0,CHAT
      E1TA=(2.D0*ESTA-ERTA)/DSQRT(5.D0)
      E2TB=(2.D0*ERTB-ESTB)/DSQRT(5.D0)
      E3TC=-(ERTC+ESTC)/DSQRT(2.D0)
      ERT0=DSQRT(5.D0)*E2TB/3.D0-
     &     DSQRT(2.D0)*E3TC/3.D0
      EST0=DSQRT(5.D0)*E1TA/3.D0-
     &     DSQRT(2.D0)*E3TC/3.D0
      CHAT=(ERTF-ERTD)-(ESTF-ESTE)
      ERTR=ERT0+CHAT*(3.D0*S-1.D0)/3.D0
      ESTR=EST0+CHAT*(1.D0-3.D0*R)/3.D0
      RETURN
      END

      SUBROUTINE mitc3p_k20(X,DM,DB,DS,GAMMA,K)
C     Linear flat-facet MITC3+ stiffness before bubble condensation.
C     Corner order is (1-r-s,r,s); nodal DOFs are (u,v,w,rx,ry,rz).
C     Bubble DOFs 19:20 are the two internal in-plane rotations.  GAMMA is
C     the project Hughes-Brezzi drilling coefficient, supplied separately
C     because the 2014 MITC3+ paper itself has no nodal drilling DOF.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(3,3),DM(3,3),DB(3,3),DS(2,2),GAMMA
      REAL*8, INTENT(OUT) :: K(20,20)
      REAL*8 :: J(2,2),JI(2,2),DET
      REAL*8 :: RQ(7),SQ(7),WQ(7),R,S,D
      REAL*8 :: H(3),HR(3),HS(3),F(4),FR(4),FS(4)
      REAL*8 :: DHX(3),DHY(3),DFX(4),DFY(4)
      REAL*8 :: BM(3,20),BB(3,20),BS(2,20),BDR(20)
      REAL*8 :: BRTA(20),BSTA(20),BRTB(20),BSTB(20)
      REAL*8 :: BRTC(20),BSTC(20),BRTD(20),BSTE(20)
      REAL*8 :: BRTF(20),BSTF(20),BWORK(20),BSCR(20)
      REAL*8 :: ERT,EST,CHAT,ERT0,EST0
      REAL*8 :: E1TA,E2TB,E3TC,WT
      INTEGER :: I,G,IU,IV,IW,IRX,IRY,IRZ
      IF(GAMMA.LT.0.D0) THEN
        WRITE(*,*) '*ERROR in mitc3p_k20: negative drilling coefficient'
        CALL EXIT(201)
      ENDIF
      J(1,1)=X(2,1)-X(1,1)
      J(1,2)=X(2,2)-X(1,2)
      J(2,1)=X(3,1)-X(1,1)
      J(2,2)=X(3,2)-X(1,2)
      DET=J(1,1)*J(2,2)-J(1,2)*J(2,1)
      IF(DET.LE.1.D-14) THEN
        WRITE(*,*) '*ERROR in mitc3p_k20: nonpositive triangle area'
        CALL EXIT(201)
      ENDIF
      JI(1,1)= J(2,2)/DET
      JI(1,2)=-J(1,2)/DET
      JI(2,1)=-J(2,1)/DET
      JI(2,2)= J(1,1)/DET
C     Seven-point Dunavant rule, weights normalized to reference area 1/2.
      RQ(1)=1.D0/3.D0
      SQ(1)=1.D0/3.D0
      WQ(1)=0.1125D0
      RQ(2)=0.059715871789770D0
      SQ(2)=0.470142064105115D0
      RQ(3)=0.470142064105115D0
      SQ(3)=0.059715871789770D0
      RQ(4)=0.470142064105115D0
      SQ(4)=0.470142064105115D0
      WQ(2:4)=0.066197076394253D0
      RQ(5)=0.797426985353087D0
      SQ(5)=0.101286507323456D0
      RQ(6)=0.101286507323456D0
      SQ(6)=0.797426985353087D0
      RQ(7)=0.101286507323456D0
      SQ(7)=0.101286507323456D0
      WQ(5:7)=0.062969590272414D0
      D=1.D-4
C     Build the six published shear-tie rows in covariant coordinates.
      CALL mitc3p_bshear(JI,J,1.D0/6.D0,2.D0/3.D0,
     &     BRTA,BSTA)
      CALL mitc3p_bshear(JI,J,2.D0/3.D0,1.D0/6.D0,
     &     BRTB,BSTB)
      CALL mitc3p_bshear(JI,J,1.D0/6.D0,1.D0/6.D0,
     &     BRTC,BSTC)
      CALL mitc3p_bshear(JI,J,1.D0/3.D0+D,1.D0/3.D0-2.D0*D,
     &     BRTD,BSCR)
      CALL mitc3p_bshear(JI,J,1.D0/3.D0-2.D0*D,1.D0/3.D0+D,
     &     BWORK,BSTE)
      CALL mitc3p_bshear(JI,J,1.D0/3.D0+D,1.D0/3.D0+D,
     &     BRTF,BSTF)
      K=0.D0
      DO G=1,7
        R=RQ(G)
        S=SQ(G)
        H(1)=1.D0-R-S
        H(2)=R
        H(3)=S
        HR=(/-1.D0,1.D0,0.D0/)
        HS=(/-1.D0,0.D0,1.D0/)
        DO I=1,3
          DHX(I)=JI(1,1)*HR(I)+JI(1,2)*HS(I)
          DHY(I)=JI(2,1)*HR(I)+JI(2,2)*HS(I)
        ENDDO
        CALL mitc3p_shape(R,S,F,FR,FS)
        DO I=1,4
          DFX(I)=JI(1,1)*FR(I)+JI(1,2)*FS(I)
          DFY(I)=JI(2,1)*FR(I)+JI(2,2)*FS(I)
        ENDDO
        BM=0.D0
        BB=0.D0
        BDR=0.D0
        DO I=1,3
          IU=6*(I-1)+1
          IV=IU+1
          IW=IU+2
          IRX=IU+3
          IRY=IU+4
          IRZ=IU+5
          BM(1,IU)=DHX(I)
          BM(2,IV)=DHY(I)
          BM(3,IU)=DHY(I)
          BM(3,IV)=DHX(I)
          BB(1,IRY)=DFX(I)
          BB(2,IRX)=-DFY(I)
          BB(3,IRX)=-DFX(I)
          BB(3,IRY)=DFY(I)
          BDR(IU)=0.5D0*DHY(I)
          BDR(IV)=-0.5D0*DHX(I)
          BDR(IRZ)=H(I)
        ENDDO
        BB(1,20)=DFX(4)
        BB(2,19)=-DFY(4)
        BB(3,19)=-DFX(4)
        BB(3,20)=DFY(4)
        DO I=1,20
          E1TA=(2.D0*BSTA(I)-BRTA(I))/DSQRT(5.D0)
          E2TB=(2.D0*BRTB(I)-BSTB(I))/DSQRT(5.D0)
          E3TC=-(BRTC(I)+BSTC(I))/DSQRT(2.D0)
          ERT0=DSQRT(5.D0)*E2TB/3.D0-
     &         DSQRT(2.D0)*E3TC/3.D0
          EST0=DSQRT(5.D0)*E1TA/3.D0-
     &         DSQRT(2.D0)*E3TC/3.D0
          CHAT=(BRTF(I)-BRTD(I))-(BSTF(I)-BSTE(I))
          ERT=ERT0+CHAT*(3.D0*S-1.D0)/3.D0
          EST=EST0+CHAT*(1.D0-3.D0*R)/3.D0
          BS(1,I)=JI(1,1)*ERT+JI(1,2)*EST
          BS(2,I)=JI(2,1)*ERT+JI(2,2)*EST
        ENDDO
        WT=DET*WQ(G)
        K=K+(MATMUL(TRANSPOSE(BM),MATMUL(DM,BM))+
     &       MATMUL(TRANSPOSE(BB),MATMUL(DB,BB))+
     &       MATMUL(TRANSPOSE(BS),MATMUL(DS,BS))+
     &       GAMMA*MATMUL(RESHAPE(BDR,(/20,1/)),
     &       RESHAPE(BDR,(/1,20/))))*WT
      ENDDO
      RETURN
      END

      SUBROUTINE mitc3p_drill_gamma(XG,HN,G,GAMMA)
C     Drilling coefficient G*h*min(1,h**2/A), as in mitc4p_drill_gamma.
C     The membrane value G*h over-constrains the nodal rotations of thin
C     shells whose elements are not coplanar, because bending rotations
C     then have components about the neighbouring normals.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),HN(3),G
      REAL*8, INTENT(OUT) :: GAMMA
      REAL*8 :: V1(3),V2(3),VN(3),H,AREA
      H=SUM(HN)/3.D0
      V1=XG(2,:)-XG(1,:)
      V2=XG(3,:)-XG(1,:)
      VN(1)=V1(2)*V2(3)-V1(3)*V2(2)
      VN(2)=V1(3)*V2(1)-V1(1)*V2(3)
      VN(3)=V1(1)*V2(2)-V1(2)*V2(1)
      AREA=0.5D0*SQRT(DOT_PRODUCT(VN,VN))
      GAMMA=G*H*MIN(1.D0,H*H/MAX(AREA,1.D-300))
      RETURN
      END
      SUBROUTINE mitc3p_k20_nodal(X,HN,E,NU,K)
C     Isotropic form of mitc3p_k20_nodal_mat.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(3,3),HN(3),E,NU
      REAL*8, INTENT(OUT) :: K(20,20)
      REAL*8 :: SEC(49),GD,DF(5,5,3),RZF(3,3)
      CALL mitc_iso_section(E,NU,SEC,GD,DF,RZF)
      CALL mitc3p_k20_nodal_mat(X,HN,SEC,GD,K)
      RETURN
      END
      SUBROUTINE mitc3p_k20_nodal_mat(X,HN,SEC,GD,K)
C     Linear flat-facet MITC3+ stiffness before bubble condensation.
C     Corner order is (1-r-s,r,s); nodal DOFs are (u,v,w,rx,ry,rz).
C     Bubble DOFs 19:20 are the two internal in-plane rotations.  The drilling
C     coefficient uses the in-plane shear modulus GD and is
C     a project addition,
C     because the 2014 MITC3+ paper itself has no nodal drilling DOF.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(3,3),HN(3),SEC(49),GD
      REAL*8, INTENT(OUT) :: K(20,20)
      REAL*8 :: J(2,2),JI(2,2),DET
      REAL*8 :: RQ(7),SQ(7),WQ(7),R,S,D
      REAL*8 :: H(3),HR(3),HS(3),F(4),FR(4),FS(4)
      REAL*8 :: DHX(3),DHY(3),DFX(4),DFY(4)
      REAL*8 :: BM(3,20),BB(3,20),BS(2,20),BDR(20)
      REAL*8 :: BRTA(20),BSTA(20),BRTB(20),BSTB(20)
      REAL*8 :: BRTC(20),BSTC(20),BRTD(20),BSTE(20)
      REAL*8 :: BRTF(20),BSTF(20),BWORK(20),BSCR(20)
      REAL*8 :: ERT,EST,CHAT,ERT0,EST0
      REAL*8 :: E1TA,E2TB,E3TC,WT
      REAL*8 :: DML(3,3),DBL(3,3),DCL(3,3),DSL(2,2),QM(3,3,0:4)
      REAL*8 :: THICK,GMA
      INTEGER :: I,G,IU,IV,IW,IRX,IRY,IRZ
      IF(MINVAL(HN).LE.0.D0) THEN
        WRITE(*,*) '*ERROR in mitc3p_k20_nodal: nonpositive thickness'
        CALL EXIT(201)
      ENDIF
      J(1,1)=X(2,1)-X(1,1)
      J(1,2)=X(2,2)-X(1,2)
      J(2,1)=X(3,1)-X(1,1)
      J(2,2)=X(3,2)-X(1,2)
      DET=J(1,1)*J(2,2)-J(1,2)*J(2,1)
      IF(DET.LE.1.D-14) THEN
        WRITE(*,*) '*ERROR in mitc3p_k20: nonpositive triangle area'
        CALL EXIT(201)
      ENDIF
      JI(1,1)= J(2,2)/DET
      JI(1,2)=-J(1,2)/DET
      JI(2,1)=-J(2,1)/DET
      JI(2,2)= J(1,1)/DET
C     Seven-point Dunavant rule, weights normalized to reference area 1/2.
      RQ(1)=1.D0/3.D0
      SQ(1)=1.D0/3.D0
      WQ(1)=0.1125D0
      RQ(2)=0.059715871789770D0
      SQ(2)=0.470142064105115D0
      RQ(3)=0.470142064105115D0
      SQ(3)=0.059715871789770D0
      RQ(4)=0.470142064105115D0
      SQ(4)=0.470142064105115D0
      WQ(2:4)=0.066197076394253D0
      RQ(5)=0.797426985353087D0
      SQ(5)=0.101286507323456D0
      RQ(6)=0.101286507323456D0
      SQ(6)=0.797426985353087D0
      RQ(7)=0.101286507323456D0
      SQ(7)=0.101286507323456D0
      WQ(5:7)=0.062969590272414D0
      D=1.D-4
C     Build the six published shear-tie rows in covariant coordinates.
      CALL mitc3p_bshear(JI,J,1.D0/6.D0,2.D0/3.D0,
     &     BRTA,BSTA)
      CALL mitc3p_bshear(JI,J,2.D0/3.D0,1.D0/6.D0,
     &     BRTB,BSTB)
      CALL mitc3p_bshear(JI,J,1.D0/6.D0,1.D0/6.D0,
     &     BRTC,BSTC)
      CALL mitc3p_bshear(JI,J,1.D0/3.D0+D,1.D0/3.D0-2.D0*D,
     &     BRTD,BSCR)
      CALL mitc3p_bshear(JI,J,1.D0/3.D0-2.D0*D,1.D0/3.D0+D,
     &     BWORK,BSTE)
      CALL mitc3p_bshear(JI,J,1.D0/3.D0+D,1.D0/3.D0+D,
     &     BRTF,BSTF)
      CALL mitc3p_drill_gamma(X,HN,GD,GMA)
      QM=RESHAPE(SEC(1:45),(/3,3,5/))
      K=0.D0
      DO G=1,7
        R=RQ(G)
        S=SQ(G)
        CALL mitc3p_thickness(R,S,HN,THICK)
        DML=THICK*QM(:,:,0)
        DCL=THICK**2*QM(:,:,1)
        DBL=THICK**3*QM(:,:,2)
        DSL=THICK*RESHAPE(SEC(46:49),(/2,2/))
        H(1)=1.D0-R-S
        H(2)=R
        H(3)=S
        HR=(/-1.D0,1.D0,0.D0/)
        HS=(/-1.D0,0.D0,1.D0/)
        DO I=1,3
          DHX(I)=JI(1,1)*HR(I)+JI(1,2)*HS(I)
          DHY(I)=JI(2,1)*HR(I)+JI(2,2)*HS(I)
        ENDDO
        CALL mitc3p_shape(R,S,F,FR,FS)
        DO I=1,4
          DFX(I)=JI(1,1)*FR(I)+JI(1,2)*FS(I)
          DFY(I)=JI(2,1)*FR(I)+JI(2,2)*FS(I)
        ENDDO
        BM=0.D0
        BB=0.D0
        BDR=0.D0
        DO I=1,3
          IU=6*(I-1)+1
          IV=IU+1
          IW=IU+2
          IRX=IU+3
          IRY=IU+4
          IRZ=IU+5
          BM(1,IU)=DHX(I)
          BM(2,IV)=DHY(I)
          BM(3,IU)=DHY(I)
          BM(3,IV)=DHX(I)
          BB(1,IRY)=DFX(I)
          BB(2,IRX)=-DFY(I)
          BB(3,IRX)=-DFX(I)
          BB(3,IRY)=DFY(I)
          BDR(IU)=0.5D0*DHY(I)
          BDR(IV)=-0.5D0*DHX(I)
          BDR(IRZ)=H(I)
        ENDDO
        BB(1,20)=DFX(4)
        BB(2,19)=-DFY(4)
        BB(3,19)=-DFX(4)
        BB(3,20)=DFY(4)
        DO I=1,20
          E1TA=(2.D0*BSTA(I)-BRTA(I))/DSQRT(5.D0)
          E2TB=(2.D0*BRTB(I)-BSTB(I))/DSQRT(5.D0)
          E3TC=-(BRTC(I)+BSTC(I))/DSQRT(2.D0)
          ERT0=DSQRT(5.D0)*E2TB/3.D0-
     &         DSQRT(2.D0)*E3TC/3.D0
          EST0=DSQRT(5.D0)*E1TA/3.D0-
     &         DSQRT(2.D0)*E3TC/3.D0
          CHAT=(BRTF(I)-BRTD(I))-(BSTF(I)-BSTE(I))
          ERT=ERT0+CHAT*(3.D0*S-1.D0)/3.D0
          EST=EST0+CHAT*(1.D0-3.D0*R)/3.D0
          BS(1,I)=JI(1,1)*ERT+JI(1,2)*EST
          BS(2,I)=JI(2,1)*ERT+JI(2,2)*EST
        ENDDO
        WT=DET*WQ(G)
        K=K+(MATMUL(TRANSPOSE(BM),MATMUL(DML,BM))+
     &       MATMUL(TRANSPOSE(BB),MATMUL(DBL,BB))+
     &       MATMUL(TRANSPOSE(BM),MATMUL(DCL,BB))+
     &       MATMUL(TRANSPOSE(BB),MATMUL(DCL,BM))+
     &       MATMUL(TRANSPOSE(BS),MATMUL(DSL,BS))+
     &       GMA*MATMUL(RESHAPE(BDR,(/20,1/)),
     &       RESHAPE(BDR,(/1,20/))))*WT
      ENDDO
      RETURN
      END

      SUBROUTINE mitc3p_bshear(JI,J,R,S,BRT,BST)
C     Linear covariant shear operator from the S3 midsurface fields.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: JI(2,2),J(2,2),R,S
      REAL*8, INTENT(OUT) :: BRT(20),BST(20)
      REAL*8 :: HR(3),HS(3),F(4),FR(4),FS(4)
      REAL*8 :: DHX(3),DHY(3),DFX(4),DFY(4),BX(20),BY(20)
      INTEGER :: I,IU,IV,IW,IRX,IRY
      HR=(/-1.D0,1.D0,0.D0/)
      HS=(/-1.D0,0.D0,1.D0/)
      DO I=1,3
        DHX(I)=JI(1,1)*HR(I)+JI(1,2)*HS(I)
        DHY(I)=JI(2,1)*HR(I)+JI(2,2)*HS(I)
      ENDDO
      CALL mitc3p_shape(R,S,F,FR,FS)
      DO I=1,4
        DFX(I)=JI(1,1)*FR(I)+JI(1,2)*FS(I)
        DFY(I)=JI(2,1)*FR(I)+JI(2,2)*FS(I)
      ENDDO
      BX=0.D0
      BY=0.D0
      DO I=1,3
        IU=6*(I-1)+1
        IV=IU+1
        IW=IU+2
        IRX=IU+3
        IRY=IU+4
        BX(IW)=DHX(I)
        BX(IRY)=F(I)
        BY(IW)=DHY(I)
        BY(IRX)=-F(I)
      ENDDO
      BX(20)=F(4)
      BY(19)=-F(4)
      BRT=J(1,1)*BX+J(1,2)*BY
      BST=J(2,1)*BX+J(2,2)*BY
      RETURN
      END

      SUBROUTINE mitc3p_condense(K20,K18)
C     Static condensation of the two internal bubble rotations.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: K20(20,20)
      REAL*8, INTENT(OUT) :: K18(18,18)
      REAL*8 :: A(2,2),AI(2,2),B(18,2),C(2,18)
      REAL*8 :: DET
      A=K20(19:20,19:20)
      DET=A(1,1)*A(2,2)-A(1,2)*A(2,1)
      IF(ABS(DET).LE.1.D-14*MAX(1.D0,MAXVAL(ABS(A))**2)) THEN
        WRITE(*,*) '*ERROR in mitc3p_condense: singular bubble block'
        CALL EXIT(201)
      ENDIF
      AI(1,1)= A(2,2)/DET
      AI(1,2)=-A(1,2)/DET
      AI(2,1)=-A(2,1)/DET
      AI(2,2)= A(1,1)/DET
      B=K20(1:18,19:20)
      C=K20(19:20,1:18)
      K18=K20(1:18,1:18)-MATMUL(B,MATMUL(AI,C))
      RETURN
      END

      SUBROUTINE mitc3p_condense_residual(K20,R20,R18,K18,DBUB)
C     Linearize local equilibrium in the two internal bubble rotations.
C     Returns the Newton correction DBUB=-Kbb^-1*Rb, the condensed
C     residual Rc-Kcb*Kbb^-1*Rb, and the consistent Schur tangent.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: K20(20,20),R20(20)
      REAL*8, INTENT(OUT) :: R18(18),K18(18,18),DBUB(2)
      REAL*8 :: A(2,2),AI(2,2),B(18,2),C(2,18),DET
      REAL*8 :: RB(2),RC(18),WORK(2)
      A=K20(19:20,19:20)
      DET=A(1,1)*A(2,2)-A(1,2)*A(2,1)
      IF(ABS(DET).LE.1.D-14*MAX(1.D0,MAXVAL(ABS(A))**2)) THEN
        WRITE(*,*) '*ERROR in mitc3p_condense_residual:'
        WRITE(*,*) '       singular bubble tangent block'
        CALL EXIT(201)
      ENDIF
      AI(1,1)= A(2,2)/DET
      AI(1,2)=-A(1,2)/DET
      AI(2,1)=-A(2,1)/DET
      AI(2,2)= A(1,1)/DET
      B=K20(1:18,19:20)
      C=K20(19:20,1:18)
      RC=R20(1:18)
      RB=R20(19:20)
      WORK=MATMUL(AI,RB)
      DBUB=-WORK
      R18=RC-MATMUL(B,WORK)
      K18=K20(1:18,1:18)-MATMUL(B,MATMUL(AI,C))
      RETURN
      END

      SUBROUTINE mitc3p_csys(XG,TM,TMG)
C     Orthonormal frame and six-DOF nodal transform for a flat S3 facet.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3)
      REAL*8, INTENT(OUT) :: TM(3,3),TMG(18,18)
      REAL*8 :: E1(3),E2(3),N(3),V1(3),V2(3),NORM1,NORM2
      INTEGER :: I,IA,IB,IC,ID
      V1=XG(2,:)-XG(1,:)
      V2=XG(3,:)-XG(1,:)
      NORM1=SQRT(DOT_PRODUCT(V1,V1))
      N(1)=V1(2)*V2(3)-V1(3)*V2(2)
      N(2)=V1(3)*V2(1)-V1(1)*V2(3)
      N(3)=V1(1)*V2(2)-V1(2)*V2(1)
      NORM2=SQRT(DOT_PRODUCT(N,N))
      IF(NORM1.LE.1.D-14.OR.NORM2.LE.1.D-14) THEN
        WRITE(*,*) '*ERROR in mitc3p_csys: degenerate triangle frame'
        CALL EXIT(201)
      ENDIF
      E1=V1/NORM1
      N=N/NORM2
      E2(1)=N(2)*E1(3)-N(3)*E1(2)
      E2(2)=N(3)*E1(1)-N(1)*E1(3)
      E2(3)=N(1)*E1(2)-N(2)*E1(1)
      TM(1,:)=E1
      TM(2,:)=E2
      TM(3,:)=N
      TMG=0.D0
      DO I=1,3
        DO IA=0,3,3
          DO IC=1,3
            IB=6*(I-1)+IA+IC
            DO ID=1,3
              TMG(IB,6*(I-1)+IA+ID)=TM(IC,ID)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END

C     Nonlinear objective Hughes-Brezzi drilling stabilization. The
C     energy is integrated from the nodal drilling rotations relative to
C     the current midsurface frame. Its gradient is centrally differenced;
C     the solver uses the matching linear drilling tangent as its Newton
C     approximation.
      SUBROUTINE mitc3p_tl_drilling_force(XG,DU,ROT,GAMMA,FDRILL)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),GAMMA
      REAL*8, INTENT(OUT) :: FDRILL(18)
      REAL*8 :: UWORK(3,3),RWORK(3,3),EP,EM,EPS,LSCALE
      INTEGER :: I,N,C,IDOF
      FDRILL=0.D0
      IF(GAMMA.LE.0.D0) RETURN
      UWORK=DU
      RWORK=ROT
C     Step relative to element size: an absolute floor is unit dependent.
      LSCALE=MAX(SQRT(DOT_PRODUCT(XG(2,:)-XG(1,:),
     &     XG(2,:)-XG(1,:))),SQRT(DOT_PRODUCT(XG(3,:)-XG(1,:),
     &     XG(3,:)-XG(1,:))))
      DO IDOF=1,18
        N=(IDOF-1)/6+1
        C=MOD(IDOF-1,6)+1
        IF(C.LE.3) THEN
          EPS=1.D-6*LSCALE
          UWORK(C,N)=DU(C,N)+EPS
          CALL mitc3p_tl_drilling_energy(XG,UWORK,RWORK,GAMMA,EP)
          UWORK(C,N)=DU(C,N)-EPS
          CALL mitc3p_tl_drilling_energy(XG,UWORK,RWORK,GAMMA,EM)
          UWORK(C,N)=DU(C,N)
        ELSE
          EPS=1.D-6
          RWORK(C-3,N)=ROT(C-3,N)+EPS
          CALL mitc3p_tl_drilling_energy(XG,UWORK,RWORK,GAMMA,EP)
          RWORK(C-3,N)=ROT(C-3,N)-EPS
          CALL mitc3p_tl_drilling_energy(XG,UWORK,RWORK,GAMMA,EM)
          RWORK(C-3,N)=ROT(C-3,N)
        ENDIF
        FDRILL(IDOF)=(EP-EM)/(2.D0*EPS)
      ENDDO
      RETURN
      END

      SUBROUTINE mitc3p_tl_drilling_tangent(XG,DU,ROT,GAMMA,KDRILL)
C     Consistent Hessian of the objective drilling energy in additive
C     total-rotation-vector coordinates. The mixed central differences are
C     formed directly from energy, avoiding a nested finite difference of
C     the already finite-differenced drilling force.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),GAMMA
      REAL*8, INTENT(OUT) :: KDRILL(18,18)
      REAL*8 :: UWORK(3,3),RWORK(3,3),EP,EM,EPS(18),LSCALE
      REAL*8 :: EPP,EPM,EMP,EMM,EZERO
      INTEGER :: I,J,N1,N2,C1,C2
      KDRILL=0.D0
      IF(GAMMA.LE.0.D0) RETURN
      UWORK=DU
      RWORK=ROT
C     Step relative to element size: an absolute floor is unit dependent.
      LSCALE=MAX(SQRT(DOT_PRODUCT(XG(2,:)-XG(1,:),
     &     XG(2,:)-XG(1,:))),SQRT(DOT_PRODUCT(XG(3,:)-XG(1,:),
     &     XG(3,:)-XG(1,:))))
      DO I=1,18
        C1=MOD(I-1,6)+1
        IF(C1.LE.3) THEN
          EPS(I)=1.D-4*LSCALE
        ELSE
          EPS(I)=1.D-4
        ENDIF
      ENDDO
      CALL mitc3p_tl_drilling_energy(XG,UWORK,RWORK,GAMMA,EZERO)
      DO I=1,18
        N1=(I-1)/6+1
        C1=MOD(I-1,6)+1
        IF(C1.LE.3) THEN
          UWORK(C1,N1)=DU(C1,N1)+EPS(I)
          CALL mitc3p_tl_drilling_energy(XG,UWORK,RWORK,GAMMA,EP)
          UWORK(C1,N1)=DU(C1,N1)-EPS(I)
          CALL mitc3p_tl_drilling_energy(XG,UWORK,RWORK,GAMMA,EM)
          UWORK(C1,N1)=DU(C1,N1)
        ELSE
          RWORK(C1-3,N1)=ROT(C1-3,N1)+EPS(I)
          CALL mitc3p_tl_drilling_energy(XG,UWORK,RWORK,GAMMA,EP)
          RWORK(C1-3,N1)=ROT(C1-3,N1)-EPS(I)
          CALL mitc3p_tl_drilling_energy(XG,UWORK,RWORK,GAMMA,EM)
          RWORK(C1-3,N1)=ROT(C1-3,N1)
        ENDIF
        KDRILL(I,I)=(EP-2.D0*EZERO+EM)/(EPS(I)*EPS(I))
      ENDDO
      DO I=1,17
        N1=(I-1)/6+1
        C1=MOD(I-1,6)+1
        DO J=I+1,18
          N2=(J-1)/6+1
          C2=MOD(J-1,6)+1
          IF(C1.LE.3) THEN
            UWORK(C1,N1)=DU(C1,N1)+EPS(I)
          ELSE
            RWORK(C1-3,N1)=ROT(C1-3,N1)+EPS(I)
          ENDIF
          IF(C2.LE.3) THEN
            UWORK(C2,N2)=DU(C2,N2)+EPS(J)
          ELSE
            RWORK(C2-3,N2)=ROT(C2-3,N2)+EPS(J)
          ENDIF
          CALL mitc3p_tl_drilling_energy(XG,UWORK,RWORK,GAMMA,EPP)
          IF(C2.LE.3) THEN
            UWORK(C2,N2)=DU(C2,N2)-EPS(J)
          ELSE
            RWORK(C2-3,N2)=ROT(C2-3,N2)-EPS(J)
          ENDIF
          CALL mitc3p_tl_drilling_energy(XG,UWORK,RWORK,GAMMA,EPM)
          IF(C1.LE.3) THEN
            UWORK(C1,N1)=DU(C1,N1)-EPS(I)
          ELSE
            RWORK(C1-3,N1)=ROT(C1-3,N1)-EPS(I)
          ENDIF
          IF(C2.LE.3) THEN
            UWORK(C2,N2)=DU(C2,N2)+EPS(J)
          ELSE
            RWORK(C2-3,N2)=ROT(C2-3,N2)+EPS(J)
          ENDIF
          CALL mitc3p_tl_drilling_energy(XG,UWORK,RWORK,GAMMA,EMP)
          IF(C2.LE.3) THEN
            UWORK(C2,N2)=DU(C2,N2)-EPS(J)
          ELSE
            RWORK(C2-3,N2)=ROT(C2-3,N2)-EPS(J)
          ENDIF
          CALL mitc3p_tl_drilling_energy(XG,UWORK,RWORK,GAMMA,EMM)
          KDRILL(I,J)=(EPP-EPM-EMP+EMM)/
     &         (4.D0*EPS(I)*EPS(J))
          KDRILL(J,I)=KDRILL(I,J)
          UWORK=DU
          RWORK=ROT
        ENDDO
      ENDDO
      RETURN
      END

      SUBROUTINE mitc3p_tl_drilling_energy(XG,DU,ROT,GAMMA,ENERGY)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),DU(3,3),ROT(3,3),GAMMA
      REAL*8, INTENT(OUT) :: ENERGY
      REAL*8 :: TM(3,3),TMG(18,18),RPOL(3,3)
      REAL*8 :: RNODE(3,3),RLOCAL(3,3),DREL(3,3),FDEF(3,3)
      REAL*8 :: V1(3),V2(3),NN(3),ULOC(3,3),A1(3),A2(3)
      REAL*8 :: PHI(3,3),RQ(7),SQ(7),WQ(7),R,S,N(3),EPHI,AREA2
      REAL*8 :: DET,XLEN,XSKEW,C11,C12,C22,ROOTDET,ROOTTRACE
      REAL*8 :: INVDET
      INTEGER :: I,G
      ENERGY=0.D0
      CALL mitc3p_csys(XG,TM,TMG)
      DO I=1,3
        ULOC(:,I)=MATMUL(TM,DU(:,I))
      ENDDO
      A1=MATMUL(TM,XG(2,:)-XG(1,:))
      A2=MATMUL(TM,XG(3,:)-XG(1,:))
      V1=A1+ULOC(:,2)-ULOC(:,1)
      V2=A2+ULOC(:,3)-ULOC(:,1)
      NN(1)=V1(2)*V2(3)-V1(3)*V2(2)
      NN(2)=V1(3)*V2(1)-V1(1)*V2(3)
      NN(3)=V1(1)*V2(2)-V1(2)*V2(1)
      AREA2=SQRT(DOT_PRODUCT(NN,NN))
      IF(AREA2.LE.1.D-14) RETURN
      NN=NN/AREA2
      XLEN=SQRT(DOT_PRODUCT(A1,A1))
      FDEF(:,1)=V1/XLEN
      XSKEW=A2(2)
      FDEF(:,2)=(V2-FDEF(:,1)*A2(1))/XSKEW
      FDEF(:,3)=NN
C     The third deformation-gradient column is the current surface normal;
C     it is orthogonal to the first two. Thus FDEF^T*FDEF is a 2-by-2 SPD
C     in-plane block plus an independent unit normal. Use the exact closed
C     form C^(-1/2)=sqrt(trace(C)+2*sqrt(det(C)))*(C+sqrt(det(C))*I)^(-1)
C     rather than iterating a full 3-by-3 Newton polar factor 12 times.
      C11=DOT_PRODUCT(FDEF(:,1),FDEF(:,1))
      C12=DOT_PRODUCT(FDEF(:,1),FDEF(:,2))
      C22=DOT_PRODUCT(FDEF(:,2),FDEF(:,2))
      DET=C11*C22-C12*C12
      IF(DET.LE.1.D-28) RETURN
      ROOTDET=SQRT(DET)
      ROOTTRACE=SQRT(C11+C22+2.D0*ROOTDET)
      INVDET=(C11+ROOTDET)*(C22+ROOTDET)-C12*C12
      IF(INVDET.LE.1.D-28) RETURN
      RPOL(:,1)=ROOTTRACE*(FDEF(:,1)*(C22+ROOTDET)-
     &     FDEF(:,2)*C12)/INVDET
      RPOL(:,2)=ROOTTRACE*(FDEF(:,2)*(C11+ROOTDET)-
     &     FDEF(:,1)*C12)/INVDET
      RPOL(:,3)=FDEF(:,3)
      DO I=1,3
        CALL rotationvectorinv(RNODE,ROT(:,I))
        RLOCAL=MATMUL(TM,MATMUL(RNODE,TRANSPOSE(TM)))
        DREL=MATMUL(TRANSPOSE(RPOL),RLOCAL)
        CALL rotationvector(DREL,PHI(:,I))
      ENDDO
      RQ(1)=1.D0/3.D0
      SQ(1)=1.D0/3.D0
      WQ(1)=0.1125D0
      RQ(2)=0.059715871789770D0
      SQ(2)=0.470142064105115D0
      RQ(3)=0.470142064105115D0
      SQ(3)=0.059715871789770D0
      WQ(2:4)=0.066197076394253D0
      RQ(4)=0.470142064105115D0
      SQ(4)=0.470142064105115D0
      RQ(5)=0.797426985353087D0
      SQ(5)=0.101286507323456D0
      RQ(6)=0.101286507323456D0
      SQ(6)=0.797426985353087D0
      RQ(7)=0.101286507323456D0
      SQ(7)=0.101286507323456D0
      WQ(5:7)=0.062969590272414D0
      DO G=1,7
        R=RQ(G)
        S=SQ(G)
        N=(/1.D0-R-S,R,S/)
        EPHI=DOT_PRODUCT(N,PHI(3,:))
        ENERGY=ENERGY+0.5D0*GAMMA*AREA2*WQ(G)*EPHI*EPHI
      ENDDO
      RETURN
      END

      SUBROUTINE mitc3p_kglobal_nodal(XG,HN,E,NU,KG)
C     Isotropic form of mitc3p_kglobal_nodal_mat.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),HN(3),E,NU
      REAL*8, INTENT(OUT) :: KG(18,18)
      REAL*8 :: SEC(49),GD,DF(5,5,3),RZF(3,3)
      CALL mitc_iso_section(E,NU,SEC,GD,DF,RZF)
      CALL mitc3p_kglobal_nodal_mat(XG,HN,SEC,GD,KG)
      RETURN
      END
      SUBROUTINE mitc3p_kglobal_nodal_mat(XG,HN,SEC,GD,KG)
C     MITC3+ linear stiffness using linear corner thickness interpolation.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),HN(3),SEC(49),GD
      REAL*8, INTENT(OUT) :: KG(18,18)
      REAL*8 :: TM(3,3),TMG(18,18),XC(3),XL(3,3)
      REAL*8 :: K20(20,20),KL(18,18)
      INTEGER :: I
      XC=(XG(1,:)+XG(2,:)+XG(3,:))/3.D0
      CALL mitc3p_csys(XG,TM,TMG)
      DO I=1,3
        XL(I,:)=MATMUL(TM,XG(I,:)-XC)
      ENDDO
      CALL mitc3p_k20_nodal_mat(XL,HN,SEC,GD,K20)
      CALL mitc3p_condense(K20,KL)
      KG=MATMUL(TRANSPOSE(TMG),MATMUL(KL,TMG))
      RETURN
      END

      SUBROUTINE mitc3p_kglobal(XG,DM,DB,DS,GAMMA,KG)
C     Transform a condensed local MITC3+ stiffness to global nodal axes.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),DM(3,3),DB(3,3),DS(2,2),GAMMA
      REAL*8, INTENT(OUT) :: KG(18,18)
      REAL*8 :: TM(3,3),TMG(18,18),XC(3),XL(3,3)
      REAL*8 :: K20(20,20),KL(18,18)
      INTEGER :: I
      XC=(XG(1,:)+XG(2,:)+XG(3,:))/3.D0
      CALL mitc3p_csys(XG,TM,TMG)
      DO I=1,3
        XL(I,:)=MATMUL(TM,XG(I,:)-XC)
      ENDDO
      CALL mitc3p_k20(XL,DM,DB,DS,GAMMA,K20)
      CALL mitc3p_condense(K20,KL)
      KG=MATMUL(TRANSPOSE(TMG),MATMUL(KL,TMG))
      RETURN
      END

      SUBROUTINE mitc3p_offset_matrix(XG,H,OFFSET,AOFF)
C     Map reference-surface DOFs to the flat S3 midsurface DOFs.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),H,OFFSET
      REAL*8, INTENT(OUT) :: AOFF(18,18)
      REAL*8 :: TM(3,3),TMG(18,18),XC(3),D(3),DIST,SCALE
      INTEGER :: I,BASE
      AOFF=0.D0
      DO I=1,18
        AOFF(I,I)=1.D0
      ENDDO
      IF(ABS(OFFSET).LE.1.D-30) RETURN
      CALL mitc3p_csys(XG,TM,TMG)
      XC=(XG(1,:)+XG(2,:)+XG(3,:))/3.D0
      SCALE=0.D0
      DO I=1,3
        SCALE=MAX(SCALE,SQRT(DOT_PRODUCT(XG(I,:)-XC,XG(I,:)-XC)))
        DIST=ABS(DOT_PRODUCT(XG(I,:)-XC,TM(3,:)))
        IF(DIST.GT.1.D-8*MAX(SCALE,1.D0)) THEN
          WRITE(*,*) '*ERROR in mitc3p_offset_matrix: nonplanar S3'
          CALL EXIT(201)
        ENDIF
      ENDDO
      D=-OFFSET*H*TM(3,:)
      DO I=1,3
        BASE=6*(I-1)
C       u_mid = u_ref + theta cross d.
        AOFF(BASE+1,BASE+5)= D(3)
        AOFF(BASE+1,BASE+6)=-D(2)
        AOFF(BASE+2,BASE+4)=-D(3)
        AOFF(BASE+2,BASE+6)= D(1)
        AOFF(BASE+3,BASE+4)= D(2)
        AOFF(BASE+3,BASE+5)=-D(1)
      ENDDO
      RETURN
      END
      SUBROUTINE mitc3p_offset_matrix_nodal(XG,HN,OFFSET,AOFF)
C     Map reference-surface DOFs to the flat S3 midsurface DOFs.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),HN(3),OFFSET
      REAL*8, INTENT(OUT) :: AOFF(18,18)
      REAL*8 :: TM(3,3),TMG(18,18),XC(3),D(3),DIST,SCALE
      INTEGER :: I,BASE
      AOFF=0.D0
      DO I=1,18
        AOFF(I,I)=1.D0
      ENDDO
      IF(ABS(OFFSET).LE.1.D-30) RETURN
      CALL mitc3p_csys(XG,TM,TMG)
      XC=(XG(1,:)+XG(2,:)+XG(3,:))/3.D0
      SCALE=0.D0
      DO I=1,3
        SCALE=MAX(SCALE,SQRT(DOT_PRODUCT(XG(I,:)-XC,XG(I,:)-XC)))
        DIST=ABS(DOT_PRODUCT(XG(I,:)-XC,TM(3,:)))
        IF(DIST.GT.1.D-8*MAX(SCALE,1.D0)) THEN
          WRITE(*,*) '*ERROR in mitc3p_offset_matrix: nonplanar S3'
          CALL EXIT(201)
        ENDIF
      ENDDO
      DO I=1,3
        IF(HN(I).LE.0.D0) THEN
          WRITE(*,*) '*ERROR in mitc3p_offset_matrix_nodal'
          CALL EXIT(201)
        ENDIF
        D=-OFFSET*HN(I)*TM(3,:)
        BASE=6*(I-1)
C       u_mid = u_ref + theta cross d.
        AOFF(BASE+1,BASE+5)= D(3)
        AOFF(BASE+1,BASE+6)=-D(2)
        AOFF(BASE+2,BASE+4)=-D(3)
        AOFF(BASE+2,BASE+6)= D(1)
        AOFF(BASE+3,BASE+4)= D(2)
        AOFF(BASE+3,BASE+5)=-D(1)
      ENDDO
      RETURN
      END

      SUBROUTINE mitc3p_offset_state(XG,HN,OFFSET,UL,UMID,T)
C     Finite-rotation offset map for NLGEOM. The offset vector D of a node
C     rotates with the shell normal: u_mid=u_ref+R(theta)*D-D. T is the
C     derivative of UMID with respect to the additive DOFs UL; at zero
C     rotation it equals mitc3p_offset_matrix_nodal.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),HN(3),OFFSET,UL(18)
      REAL*8, INTENT(OUT) :: UMID(18),T(18,18)
      REAL*8 :: TM(3,3),TMG(18,18),D(3),V(3)
      INTEGER :: I,B
      CALL mitc3p_offset_matrix_nodal(XG,HN,OFFSET,T)
      UMID=UL
      IF(OFFSET.EQ.0.D0) RETURN
      CALL mitc3p_csys(XG,TM,TMG)
      DO I=1,3
        B=6*(I-1)
        D=-OFFSET*HN(I)*TM(3,:)
        CALL mitc3p_director_state(D,UL(B+4),V,T(B+1:B+3,B+4:B+6))
        UMID(B+1:B+3)=UL(B+1:B+3)+(V-D)
      ENDDO
      RETURN
      END
      SUBROUTINE mitc3p_offset_tangent(XG,HN,OFFSET,UL,FMID,T,K)
C     Map a midsurface tangent to reference DOFs: T^T*K*T plus the second
C     derivative of the offset map weighted by the midsurface forces.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),HN(3),OFFSET,UL(18),FMID(18)
      REAL*8, INTENT(IN) :: T(18,18)
      REAL*8, INTENT(INOUT) :: K(18,18)
      REAL*8 :: TM(3,3),TMG(18,18),D(3),HV(3,3,3)
      INTEGER :: I,L,M,B
      IF(OFFSET.EQ.0.D0) RETURN
      K=MATMUL(TRANSPOSE(T),MATMUL(K,T))
      CALL mitc3p_csys(XG,TM,TMG)
      DO I=1,3
        B=6*(I-1)
        D=-OFFSET*HN(I)*TM(3,:)
        CALL mitc3p_director_hessian(D,UL(B+4),HV)
        DO M=1,3
          DO L=1,3
            K(B+3+L,B+3+M)=K(B+3+L,B+3+M)+
     &           DOT_PRODUCT(FMID(B+1:B+3),HV(:,L,M))
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END
      SUBROUTINE mitc3p_offset_transform(XG,H,OFFSET,K)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),H,OFFSET
      REAL*8, INTENT(INOUT) :: K(18,18)
      REAL*8 :: AOFF(18,18)
      CALL mitc3p_offset_matrix(XG,H,OFFSET,AOFF)
      K=MATMUL(TRANSPOSE(AOFF),MATMUL(K,AOFF))
      RETURN
      END
      SUBROUTINE mitc3p_offset_transform_nodal(XG,HN,OFFSET,K)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),HN(3),OFFSET
      REAL*8, INTENT(INOUT) :: K(18,18)
      REAL*8 :: AOFF(18,18)
      CALL mitc3p_offset_matrix_nodal(XG,HN,OFFSET,AOFF)
      K=MATMUL(TRANSPOSE(AOFF),MATMUL(K,AOFF))
      RETURN
      END

      SUBROUTINE mitc3p_recover(XG,QMAT,UL,H,OFFSET,ST,EP)
C     Linear section recovery at three triangle points and two faces.
C     Output order is xx,yy,zz,xy,xz,yz; bottom then top at each point.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),QMAT(3,3),UL(18),H,OFFSET
      REAL*8, INTENT(OUT) :: ST(6,6),EP(6,6)
      REAL*8 :: TM(3,3),TMG(18,18),AOFF(18,18),XC(3),XL(3,3)
      REAL*8 :: DM(3,3),DB(3,3),DS(2,2),K20(20,20),U20(20)
      REAL*8 :: KBB(2,2),KBN(2,18),DET,UB(2),JI(2,2),J(2,2)
      REAL*8 :: BRTA(20),BSTA(20),BRTB(20),BSTB(20),BRTC(20),BSTC(20)
      REAL*8 :: BRTD(20),BSTE(20),BRTF(20),BSTF(20)
      REAL*8 :: BM(3,20),BB(3,20),HR(3),HS(3)
      REAL*8 :: F(4),FR(4),FS(4),DX(3),DY(3),DFX(4),DFY(4)
      REAL*8 :: ERTA,ESTA,ERTB,ESTB,ERTC,ESTC,ERTD,ESTE,ERTF,ESTF
      REAL*8 :: ERTR,ESTR,EPS(3),KAP(3),GAM(2),SIG(3),Z,D,G
      REAL*8 :: SL(3,3),EL(3,3),SG(3,3),EG(3,3),R,S,RP(3),SP(3)
      INTEGER :: I,IP,ISIDE,IU,IV,IRX,IRY,IDX
      IF(H.LE.0.D0) THEN
        WRITE(*,*) '*ERROR in mitc3p_recover: nonpositive thickness'
        CALL EXIT(201)
      ENDIF
      XC=(XG(1,:)+XG(2,:)+XG(3,:))/3.D0
      CALL mitc3p_csys(XG,TM,TMG)
      CALL mitc3p_offset_matrix(XG,H,OFFSET,AOFF)
      DO I=1,3
        XL(I,:)=MATMUL(TM,XG(I,:)-XC)
      ENDDO
      J(1,1)=XL(2,1)-XL(1,1)
      J(1,2)=XL(2,2)-XL(1,2)
      J(2,1)=XL(3,1)-XL(1,1)
      J(2,2)=XL(3,2)-XL(1,2)
      D=J(1,1)*J(2,2)-J(1,2)*J(2,1)
      IF(D.LE.1.D-14) THEN
        WRITE(*,*) '*ERROR in mitc3p_recover: invalid triangle area'
        CALL EXIT(201)
      ENDIF
      JI(1,1)= J(2,2)/D
      JI(1,2)=-J(1,2)/D
      JI(2,1)=-J(2,1)/D
      JI(2,2)= J(1,1)/D
      DM=H*QMAT
      DB=(H**3/12.D0)*QMAT
      G=QMAT(3,3)
      DS=0.D0
      DS(1,1)=5.D0*G*H/6.D0
      DS(2,2)=DS(1,1)
      CALL mitc3p_k20(XL,DM,DB,DS,G*H,K20)
      U20(1:18)=MATMUL(TMG,MATMUL(AOFF,UL))
      KBB=K20(19:20,19:20)
      KBN=K20(19:20,1:18)
      DET=KBB(1,1)*KBB(2,2)-KBB(1,2)*KBB(2,1)
      IF(ABS(DET).LE.1.D-14) THEN
        WRITE(*,*) '*ERROR in mitc3p_recover: singular bubble block'
        CALL EXIT(201)
      ENDIF
      UB(1)=-(KBB(2,2)*DOT_PRODUCT(KBN(1,:),U20(1:18))-
     &        KBB(1,2)*DOT_PRODUCT(KBN(2,:),U20(1:18)))/DET
      UB(2)=-(-KBB(2,1)*DOT_PRODUCT(KBN(1,:),U20(1:18))+
     &        KBB(1,1)*DOT_PRODUCT(KBN(2,:),U20(1:18)))/DET
      U20(19:20)=UB
      CALL mitc3p_bshear(JI,J,1.D0/6.D0,2.D0/3.D0,BRTA,BSTA)
      CALL mitc3p_bshear(JI,J,2.D0/3.D0,1.D0/6.D0,BRTB,BSTB)
      CALL mitc3p_bshear(JI,J,1.D0/6.D0,1.D0/6.D0,BRTC,BSTC)
      CALL mitc3p_bshear(JI,J,1.D0/3.D0+1.D-4,
     &     1.D0/3.D0-2.D-4,BRTD,BSTE)
      CALL mitc3p_bshear(JI,J,1.D0/3.D0-2.D-4,
     &     1.D0/3.D0+1.D-4,BRTF,BSTF)
      ERTA=DOT_PRODUCT(BRTA,U20)
      ESTA=DOT_PRODUCT(BSTA,U20)
      ERTB=DOT_PRODUCT(BRTB,U20)
      ESTB=DOT_PRODUCT(BSTB,U20)
      ERTC=DOT_PRODUCT(BRTC,U20)
      ESTC=DOT_PRODUCT(BSTC,U20)
      ERTD=DOT_PRODUCT(BRTD,U20)
      ESTE=DOT_PRODUCT(BSTE,U20)
      ERTF=DOT_PRODUCT(BRTF,U20)
      ESTF=DOT_PRODUCT(BSTF,U20)
      RP=(/2.D0/3.D0,1.D0/6.D0,1.D0/6.D0/)
      SP=(/1.D0/6.D0,2.D0/3.D0,1.D0/6.D0/)
      ST=0.D0
      EP=0.D0
      DO IP=1,3
        R=RP(IP)
        S=SP(IP)
        HR=(/-1.D0,1.D0,0.D0/)
        HS=(/-1.D0,0.D0,1.D0/)
        DO I=1,3
          DX(I)=JI(1,1)*HR(I)+JI(1,2)*HS(I)
          DY(I)=JI(2,1)*HR(I)+JI(2,2)*HS(I)
        ENDDO
        CALL mitc3p_shape(R,S,F,FR,FS)
        DO I=1,4
          DFX(I)=JI(1,1)*FR(I)+JI(1,2)*FS(I)
          DFY(I)=JI(2,1)*FR(I)+JI(2,2)*FS(I)
        ENDDO
        BM=0.D0
        BB=0.D0
        DO I=1,3
          IU=6*(I-1)+1
          IV=IU+1
          IRX=IU+3
          IRY=IU+4
          BM(1,IU)=DX(I)
          BM(2,IV)=DY(I)
          BM(3,IU)=DY(I)
          BM(3,IV)=DX(I)
          BB(1,IRY)=DFX(I)
          BB(2,IRX)=-DFY(I)
          BB(3,IRX)=-DFX(I)
          BB(3,IRY)=DFY(I)
        ENDDO
        BB(1,20)=DFX(4)
        BB(2,19)=-DFY(4)
        BB(3,19)=-DFX(4)
        BB(3,20)=DFY(4)
        CALL mitc3p_shear_field(R,S,ERTA,ESTA,ERTB,ESTB,ERTC,ESTC,
     &       ERTD,ESTE,ERTF,ESTF,ERTR,ESTR)
        EPS=MATMUL(BM,U20)
        KAP=MATMUL(BB,U20)
        GAM(1)=JI(1,1)*ERTR+JI(1,2)*ESTR
        GAM(2)=JI(2,1)*ERTR+JI(2,2)*ESTR
        DO ISIDE=1,2
          Z=-H/2.D0
          IF(ISIDE.EQ.2) Z=H/2.D0
          EL=0.D0
          SL=0.D0
          EL(1,1)=EPS(1)+Z*KAP(1)
          EL(2,2)=EPS(2)+Z*KAP(2)
          EL(1,2)=0.5D0*(EPS(3)+Z*KAP(3))
          EL(2,1)=EL(1,2)
          EL(1,3)=0.5D0*GAM(1)
          EL(3,1)=EL(1,3)
          EL(2,3)=0.5D0*GAM(2)
          EL(3,2)=EL(2,3)
          EL(3,3)=-QMAT(1,2)/(QMAT(1,1)-QMAT(1,2))*
     &            (EL(1,1)+EL(2,2))
          SIG(1)=QMAT(1,1)*EL(1,1)+QMAT(1,2)*EL(2,2)
          SIG(2)=QMAT(2,1)*EL(1,1)+QMAT(2,2)*EL(2,2)
          SIG(3)=QMAT(3,3)*(EPS(3)+Z*KAP(3))
          SL(1,1)=SIG(1)
          SL(2,2)=SIG(2)
          SL(1,2)=SIG(3)
          SL(2,1)=SIG(3)
          SL(1,3)=5.D0*G*GAM(1)/6.D0
          SL(3,1)=SL(1,3)
          SL(2,3)=5.D0*G*GAM(2)/6.D0
          SL(3,2)=SL(2,3)
          SG=MATMUL(TRANSPOSE(TM),MATMUL(SL,TM))
          EG=MATMUL(TRANSPOSE(TM),MATMUL(EL,TM))
          IDX=2*(IP-1)+ISIDE
          ST(:,IDX)=(/SG(1,1),SG(2,2),SG(3,3),SG(1,2),
     &                SG(1,3),SG(2,3)/)
          EP(:,IDX)=(/EG(1,1),EG(2,2),EG(3,3),EG(1,2),
     &                EG(1,3),EG(2,3)/)
        ENDDO
      ENDDO
      RETURN
      END
      SUBROUTINE mitc3p_recover_nodal(XG,QMAT,UL,HN,OFFSET,ST,EP)
C     Isotropic form of mitc3p_recover_nodal_mat.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),QMAT(3,3),UL(18),HN(3),OFFSET
      REAL*8, INTENT(OUT) :: ST(6,6),EP(6,6)
      REAL*8 :: SEC(49),GD,DF(5,5,3),RZF(3,3),NU,STMID(6,3),SLIN(6,6)
      REAL*8 :: E3(5,3,3)
      NU=QMAT(1,2)/QMAT(1,1)
      CALL mitc_iso_section(QMAT(1,1)*(1.D0-NU*NU),NU,SEC,
     &     GD,DF,RZF)
      CALL mitc3p_recover_nodal_mat(XG,SEC,DF,RZF,GD,UL,HN,
     &     OFFSET,ST,EP,STMID,SLIN,E3)
      RETURN
      END
      SUBROUTINE mitc3p_recover_nodal_mat(XG,SEC,DF,RZF,GD,UL,HN,
     &     OFFSET,ST,EP,STMID,SLIN,E3)
C     Linear section recovery at three triangle points, at both faces and
C     at the midsurface; SLIN as in mitc3p_recover_nl_mat.
C     Output order is xx,yy,zz,xy,xz,yz; bottom then top at each point.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),SEC(49),DF(5,5,3),RZF(3,3),GD
      REAL*8, INTENT(IN) :: UL(18),HN(3),OFFSET
      REAL*8, INTENT(OUT) :: ST(6,6),EP(6,6),STMID(6,3),SLIN(6,6)
      REAL*8, INTENT(OUT) :: E3(5,3,3)
      REAL*8 :: TM(3,3),TMG(18,18),AOFF(18,18),XC(3),XL(3,3)
      REAL*8 :: DM(3,3),DB(3,3),DS(2,2),K20(20,20),U20(20)
      REAL*8 :: KBB(2,2),KBN(2,18),DET,UB(2),JI(2,2),J(2,2)
      REAL*8 :: BRTA(20),BSTA(20),BRTB(20),BSTB(20),BRTC(20),BSTC(20)
      REAL*8 :: BRTD(20),BSTE(20),BRTF(20),BSTF(20)
      REAL*8 :: BM(3,20),BB(3,20),HR(3),HS(3)
      REAL*8 :: F(4),FR(4),FS(4),DX(3),DY(3),DFX(4),DFY(4)
      REAL*8 :: ERTA,ESTA,ERTB,ESTB,ERTC,ESTC,ERTD,ESTE,ERTF,ESTF
      REAL*8 :: ERTR,ESTR,EPS(3),KAP(3),GAM(2),SIG(5),EV(5),Z,D
      REAL*8 :: SL(3,3),EL(3,3),SG(3,3),EG(3,3),R,S,RP(3),SP(3)
      REAL*8 :: THICK,QM(3,3,0:4),SN(3),SM(3)
      INTEGER :: I,IP,ISIDE,IU,IV,IRX,IRY,IDX
      IF(MINVAL(HN).LE.0.D0) CALL EXIT(201)
      XC=(XG(1,:)+XG(2,:)+XG(3,:))/3.D0
      CALL mitc3p_csys(XG,TM,TMG)
      CALL mitc3p_offset_matrix_nodal(XG,HN,OFFSET,AOFF)
      DO I=1,3
        XL(I,:)=MATMUL(TM,XG(I,:)-XC)
      ENDDO
      J(1,1)=XL(2,1)-XL(1,1)
      J(1,2)=XL(2,2)-XL(1,2)
      J(2,1)=XL(3,1)-XL(1,1)
      J(2,2)=XL(3,2)-XL(1,2)
      D=J(1,1)*J(2,2)-J(1,2)*J(2,1)
      IF(D.LE.1.D-14) THEN
        WRITE(*,*) '*ERROR in mitc3p_recover: invalid triangle area'
        CALL EXIT(201)
      ENDIF
      JI(1,1)= J(2,2)/D
      JI(1,2)=-J(1,2)/D
      JI(2,1)=-J(2,1)/D
      JI(2,2)= J(1,1)/D
      CALL mitc3p_k20_nodal_mat(XL,HN,SEC,GD,K20)
      QM=RESHAPE(SEC(1:45),(/3,3,5/))
      U20(1:18)=MATMUL(TMG,MATMUL(AOFF,UL))
      KBB=K20(19:20,19:20)
      KBN=K20(19:20,1:18)
      DET=KBB(1,1)*KBB(2,2)-KBB(1,2)*KBB(2,1)
      IF(ABS(DET).LE.1.D-14) THEN
        WRITE(*,*) '*ERROR in mitc3p_recover: singular bubble block'
        CALL EXIT(201)
      ENDIF
      UB(1)=-(KBB(2,2)*DOT_PRODUCT(KBN(1,:),U20(1:18))-
     &        KBB(1,2)*DOT_PRODUCT(KBN(2,:),U20(1:18)))/DET
      UB(2)=-(-KBB(2,1)*DOT_PRODUCT(KBN(1,:),U20(1:18))+
     &        KBB(1,1)*DOT_PRODUCT(KBN(2,:),U20(1:18)))/DET
      U20(19:20)=UB
      CALL mitc3p_bshear(JI,J,1.D0/6.D0,2.D0/3.D0,BRTA,BSTA)
      CALL mitc3p_bshear(JI,J,2.D0/3.D0,1.D0/6.D0,BRTB,BSTB)
      CALL mitc3p_bshear(JI,J,1.D0/6.D0,1.D0/6.D0,BRTC,BSTC)
      CALL mitc3p_bshear(JI,J,1.D0/3.D0+1.D-4,
     &     1.D0/3.D0-2.D-4,BRTD,BSTE)
      CALL mitc3p_bshear(JI,J,1.D0/3.D0-2.D-4,
     &     1.D0/3.D0+1.D-4,BRTF,BSTF)
      ERTA=DOT_PRODUCT(BRTA,U20)
      ESTA=DOT_PRODUCT(BSTA,U20)
      ERTB=DOT_PRODUCT(BRTB,U20)
      ESTB=DOT_PRODUCT(BSTB,U20)
      ERTC=DOT_PRODUCT(BRTC,U20)
      ESTC=DOT_PRODUCT(BSTC,U20)
      ERTD=DOT_PRODUCT(BRTD,U20)
      ESTE=DOT_PRODUCT(BSTE,U20)
      ERTF=DOT_PRODUCT(BRTF,U20)
      ESTF=DOT_PRODUCT(BSTF,U20)
      RP=(/2.D0/3.D0,1.D0/6.D0,1.D0/6.D0/)
      SP=(/1.D0/6.D0,2.D0/3.D0,1.D0/6.D0/)
      ST=0.D0
      EP=0.D0
      DO IP=1,3
        R=RP(IP)
        S=SP(IP)
        CALL mitc3p_thickness(R,S,HN,THICK)
        HR=(/-1.D0,1.D0,0.D0/)
        HS=(/-1.D0,0.D0,1.D0/)
        DO I=1,3
          DX(I)=JI(1,1)*HR(I)+JI(1,2)*HS(I)
          DY(I)=JI(2,1)*HR(I)+JI(2,2)*HS(I)
        ENDDO
        CALL mitc3p_shape(R,S,F,FR,FS)
        DO I=1,4
          DFX(I)=JI(1,1)*FR(I)+JI(1,2)*FS(I)
          DFY(I)=JI(2,1)*FR(I)+JI(2,2)*FS(I)
        ENDDO
        BM=0.D0
        BB=0.D0
        DO I=1,3
          IU=6*(I-1)+1
          IV=IU+1
          IRX=IU+3
          IRY=IU+4
          BM(1,IU)=DX(I)
          BM(2,IV)=DY(I)
          BM(3,IU)=DY(I)
          BM(3,IV)=DX(I)
          BB(1,IRY)=DFX(I)
          BB(2,IRX)=-DFY(I)
          BB(3,IRX)=-DFX(I)
          BB(3,IRY)=DFY(I)
        ENDDO
        BB(1,20)=DFX(4)
        BB(2,19)=-DFY(4)
        BB(3,19)=-DFX(4)
        BB(3,20)=DFY(4)
        CALL mitc3p_shear_field(R,S,ERTA,ESTA,ERTB,ESTB,ERTC,ESTC,
     &       ERTD,ESTE,ERTF,ESTF,ERTR,ESTR)
        EPS=MATMUL(BM,U20)
        KAP=MATMUL(BB,U20)
        GAM(1)=JI(1,1)*ERTR+JI(1,2)*ESTR
        GAM(2)=JI(2,1)*ERTR+JI(2,2)*ESTR
        SN=MATMUL(QM(:,:,0),EPS)+THICK*MATMUL(QM(:,:,1),KAP)
        SM=MATMUL(QM(:,:,1),EPS)+THICK*MATMUL(QM(:,:,2),KAP)
C       1,2: faces, 3: midsurface, 4,5: linear section stress
        DO ISIDE=1,5
          Z=-THICK/2.D0
          IF(ISIDE.EQ.2) Z=THICK/2.D0
          IF(ISIDE.EQ.3) Z=0.D0
          EL=0.D0
          SL=0.D0
          EV(1:3)=EPS+Z*KAP
          EV(4:5)=GAM
          IF(ISIDE.LE.3) E3(:,ISIDE,IP)=EV
          SIG=MATMUL(DF(:,:,MIN(ISIDE,3)),EV)
          IF(ISIDE.GE.4) SIG(1:3)=SN+DBLE(12*ISIDE-54)*SM
          EL(1,1)=EV(1)
          EL(2,2)=EV(2)
          EL(1,2)=0.5D0*EV(3)
          EL(2,1)=EL(1,2)
          EL(1,3)=0.5D0*EV(4)
          EL(3,1)=EL(1,3)
          EL(2,3)=0.5D0*EV(5)
          EL(3,2)=EL(2,3)
          EL(3,3)=DOT_PRODUCT(RZF(:,MIN(ISIDE,3)),EV(1:3))
          SL(1,1)=SIG(1)
          SL(2,2)=SIG(2)
          SL(1,2)=SIG(3)
          SL(2,1)=SIG(3)
          SL(1,3)=SIG(4)
          SL(3,1)=SL(1,3)
          SL(2,3)=SIG(5)
          SL(3,2)=SL(2,3)
          SG=MATMUL(TRANSPOSE(TM),MATMUL(SL,TM))
          EG=MATMUL(TRANSPOSE(TM),MATMUL(EL,TM))
          IF(ISIDE.EQ.3) THEN
            STMID(:,IP)=(/SG(1,1),SG(2,2),SG(3,3),SG(1,2),
     &           SG(1,3),SG(2,3)/)
            CYCLE
          ELSEIF(ISIDE.GE.4) THEN
            SLIN(:,2*IP+ISIDE-5)=(/SG(1,1),SG(2,2),SG(3,3),SG(1,2),
     &           SG(1,3),SG(2,3)/)
            CYCLE
          ENDIF
          IDX=2*(IP-1)+ISIDE
          ST(:,IDX)=(/SG(1,1),SG(2,2),SG(3,3),SG(1,2),
     &                SG(1,3),SG(2,3)/)
          EP(:,IDX)=(/EG(1,1),EG(2,2),EG(3,3),EG(1,2),
     &                EG(1,3),EG(2,3)/)
        ENDDO
      ENDDO
      RETURN
      END
      SUBROUTINE mitc3p_follower_pressure(X,P,F,K)
C     Consistent follower pressure on the oriented current S3 area vector.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(3,3),P
      REAL*8, INTENT(OUT) :: F(18),K(18,18)
      REAL*8 :: E1(3),E2(3),AV(3),C1(3,3),C2(3,3),JAC(3,3,3)
      INTEGER :: I,J,L,M,ROW,COL
      F=0.D0
      K=0.D0
      E1=X(2,:)-X(1,:)
      E2=X(3,:)-X(1,:)
      AV(1)=0.5D0*(E1(2)*E2(3)-E1(3)*E2(2))
      AV(2)=0.5D0*(E1(3)*E2(1)-E1(1)*E2(3))
      AV(3)=0.5D0*(E1(1)*E2(2)-E1(2)*E2(1))
      C1=0.D0
      C2=0.D0
      C1(1,2)=-E1(3)
      C1(1,3)= E1(2)
      C1(2,1)= E1(3)
      C1(2,3)=-E1(1)
      C1(3,1)=-E1(2)
      C1(3,2)= E1(1)
      C2(1,2)=-E2(3)
      C2(1,3)= E2(2)
      C2(2,1)= E2(3)
      C2(2,3)=-E2(1)
      C2(3,1)=-E2(2)
      C2(3,2)= E2(1)
      JAC(:,:,1)=C2-C1
      JAC(:,:,2)=-C2
      JAC(:,:,3)=C1
      DO I=1,3
        ROW=6*(I-1)
        F(ROW+1:ROW+3)=P*AV/3.D0
        DO J=1,3
          COL=6*(J-1)
          DO L=1,3
            DO M=1,3
              K(ROW+L,COL+M)=P*JAC(L,M,J)/6.D0
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END
