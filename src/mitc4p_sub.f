      SUBROUTINE mitc4p_thickness(R,S,HN,H)
C     MITC4 shell geometry interpolation, Ko et al. (2016), Eq. (1).
C     CalculiX S4 node order is 1=(-1,-1), 2=(1,-1), 3=(1,1),
C     4=(-1,1) in the parent coordinate system.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: R,S,HN(4)
      REAL*8, INTENT(OUT) :: H
      H=0.25D0*((1.D0-R)*(1.D0-S)*HN(1)+
     &          (1.D0+R)*(1.D0-S)*HN(2)+
     &          (1.D0+R)*(1.D0+S)*HN(3)+
     &          (1.D0-R)*(1.D0+S)*HN(4))
      RETURN
      END

      SUBROUTINE mitc4p_director_state(V0,ROT,V,DV)
C     S4 counterpart of mitc3p_director_state: rotate the reference shell
C     normal with CalculiX's total rotation vector and return its Jacobian.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: V0(3),ROT(3)
      REAL*8, INTENT(OUT) :: V(3),DV(3,3)
      REAL*8 :: K(3,3),K2(3,3),DK(3,3),DC(3,3),C(3,3)
      REAL*8 :: TH2,TH,A,B,DA,DB
      INTEGER :: L
      TH2=DOT_PRODUCT(ROT,ROT)
      TH=SQRT(TH2)
      K(1,:)=(/0.D0,-ROT(3),ROT(2)/)
      K(2,:)=(/ROT(3),0.D0,-ROT(1)/)
      K(3,:)=(/-ROT(2),ROT(1),0.D0/)
      K2=MATMUL(K,K)
      C=0.D0
      C(1,1)=1.D0
      C(2,2)=1.D0
      C(3,3)=1.D0
      IF(TH.LT.1.D-5) THEN
        A=1.D0-TH2/6.D0+TH2*TH2/120.D0
        B=0.5D0-TH2/24.D0+TH2*TH2/720.D0
      ELSE
        A=SIN(TH)/TH
        B=(1.D0-COS(TH))/TH2
      ENDIF
      C=C+A*K+B*K2
      V=MATMUL(C,V0)
      DO L=1,3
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
        IF(TH.LT.1.D-5) THEN
          DA=(-1.D0/3.D0+TH2/30.D0)*ROT(L)
          DB=(-1.D0/12.D0+TH2/180.D0)*ROT(L)
        ELSE
          DA=(TH*COS(TH)-SIN(TH))*ROT(L)/(TH**3)
          DB=(TH*SIN(TH)-2.D0*(1.D0-COS(TH)))*ROT(L)/(TH**4)
        ENDIF
        DC=A*DK+DA*K+B*(MATMUL(DK,K)+MATMUL(K,DK))+DB*K2
        DV(:,L)=MATMUL(DC,V0)
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_tl_incremental_map(ROT,F24,K24)
C     Map total rotation-vector derivatives to the left-composed spatial
C     increments used by addshell, following the S3 update convention.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: ROT(3,4)
      REAL*8, INTENT(INOUT) :: F24(24),K24(24,24)
      REAL*8 :: T(24,24),KN(24,24),FN(24),HROT(3,3,3,4)
      REAL*8 :: DEL(3),RP(3),RM(3),RPP(3),RPM(3),RMP(3),RMM(3)
      REAL*8 :: C0(3,3),CD(3,3),CP(3,3),CM(3,3),CROSS(3),EPS
      INTEGER :: I,J,K,A,BASE
      EPS=1.D-4
      T=0.D0
      DO I=1,24
        T(I,I)=1.D0
      ENDDO
      DO I=1,4
        BASE=6*(I-1)+3
        CALL mitc4p_rotation_matrix(ROT(:,I),C0)
        DO J=1,3
          DEL=0.D0
          DEL(J)=EPS
          CALL mitc4p_rotation_matrix(DEL,CD)
          CP=MATMUL(CD,C0)
          CALL mitc4p_rotation_vector(CP,RP)
          DEL(J)=-EPS
          CALL mitc4p_rotation_matrix(DEL,CD)
          CM=MATMUL(CD,C0)
          CALL mitc4p_rotation_vector(CM,RM)
          T(BASE+J,BASE+J)=(RP(J)-RM(J))/(2.D0*EPS)
          DO A=1,3
            T(BASE+A,BASE+J)=(RP(A)-RM(A))/(2.D0*EPS)
            HROT(A,J,J,I)=(RP(A)-2.D0*ROT(A,I)+RM(A))/EPS**2
          ENDDO
          DO K=J+1,3
            DEL=0.D0
            DEL(J)= EPS
            DEL(K)= EPS
            CALL mitc4p_rotation_matrix(DEL,CD)
            CALL mitc4p_rotation_vector(MATMUL(CD,C0),RPP)
            DEL(K)=-EPS
            CALL mitc4p_rotation_matrix(DEL,CD)
            CALL mitc4p_rotation_vector(MATMUL(CD,C0),RPM)
            DEL(J)=-EPS
            DEL(K)= EPS
            CALL mitc4p_rotation_matrix(DEL,CD)
            CALL mitc4p_rotation_vector(MATMUL(CD,C0),RMP)
            DEL(K)=-EPS
            CALL mitc4p_rotation_matrix(DEL,CD)
            CALL mitc4p_rotation_vector(MATMUL(CD,C0),RMM)
            HROT(:,J,K,I)=(RPP-RPM-RMP+RMM)/(4.D0*EPS**2)
            HROT(:,K,J,I)=HROT(:,J,K,I)
          ENDDO
        ENDDO
      ENDDO
      FN=MATMUL(TRANSPOSE(T),F24)
      KN=MATMUL(TRANSPOSE(T),MATMUL(K24,T))
      DO I=1,4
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
     &             F24(BASE+A)*(HROT(A,J,K,I)+0.5D0*
     &             (T(BASE+A,BASE+1)*CROSS(1)+
     &              T(BASE+A,BASE+2)*CROSS(2)+
     &              T(BASE+A,BASE+3)*CROSS(3)))
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      F24=FN
      K24=0.5D0*(KN+TRANSPOSE(KN))
      RETURN
      END

      SUBROUTINE mitc4p_rotation_vector(C,ROT)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: C(3,3)
      REAL*8, INTENT(OUT) :: ROT(3)
      REAL*8 :: TH
      TH=ACOS(MAX(-1.D0,MIN(1.D0,
     &     0.5D0*(C(1,1)+C(2,2)+C(3,3)-1.D0))))
      IF(TH.LT.1.D-8) THEN
        ROT=(/0.5D0*(C(3,2)-C(2,3)),
     &        0.5D0*(C(1,3)-C(3,1)),
     &        0.5D0*(C(2,1)-C(1,2))/)
      ELSE
        ROT=TH/(2.D0*SIN(TH))*(/C(3,2)-C(2,3),
     &        C(1,3)-C(3,1),C(2,1)-C(1,2)/)
      ENDIF
      RETURN
      END

      SUBROUTINE mitc4p_tl_drilling_energy(XG,DU,ROT,GAMMA,ENERGY)
C     Objective drilling energy GAMMA/2*(A/4)*sum(phi_i**2): phi_i is the
C     nodal rotation about the normal relative to the polar rotation of
C     the mean midsurface deformation gradient. Drilling is not part of
C     the published MITC4+ element; see mitc4p_drill_gamma for GAMMA.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),GAMMA
      REAL*8, INTENT(OUT) :: ENERGY
      REAL*8 :: TM(3,3),TMG(24,24),XL(4,3),UL(3,4),RL(3,4)
      REAL*8 :: GR0(3),GS0(3),GR(3),GS(3),N0(3),NN(3)
      REAL*8 :: TREF(3,3),RPOL(3,3),RNODE(3,3),F(3,2),RC(3,3)
      REAL*8 :: C11,C12,C22,RD,RT,DI,X1,Y1,Y2
      REAL*8 :: DREL(3,3),PHI(3),AREA
      REAL*8 :: ANG
      INTEGER :: I
      ENERGY=0.D0
      IF(GAMMA.LE.0.D0) RETURN
      CALL mitc4p_csys(XG,TM,TMG)
      DO I=1,4
        XL(I,:)=MATMUL(TM,XG(I,:))
        UL(:,I)=MATMUL(TM,DU(:,I))
        RL(:,I)=MATMUL(TM,ROT(:,I))
      ENDDO
      GR0=0.25D0*(-XL(1,:)+XL(2,:)+XL(3,:)-XL(4,:))
      GS0=0.25D0*(-XL(1,:)-XL(2,:)+XL(3,:)+XL(4,:))
      GR=GR0+0.25D0*(-UL(:,1)+UL(:,2)+UL(:,3)-UL(:,4))
      GS=GS0+0.25D0*(-UL(:,1)-UL(:,2)+UL(:,3)+UL(:,4))
      N0(1)=GR0(2)*GS0(3)-GR0(3)*GS0(2)
      N0(2)=GR0(3)*GS0(1)-GR0(1)*GS0(3)
      N0(3)=GR0(1)*GS0(2)-GR0(2)*GS0(1)
      NN(1)=GR(2)*GS(3)-GR(3)*GS(2)
      NN(2)=GR(3)*GS(1)-GR(1)*GS(3)
      NN(3)=GR(1)*GS(2)-GR(2)*GS(1)
      AREA=SQRT(DOT_PRODUCT(NN,NN))
      IF(AREA.LE.1.D-14) RETURN
      N0=N0/SQRT(DOT_PRODUCT(N0,N0))
      NN=NN/AREA
      TREF(:,1)=GR0/SQRT(DOT_PRODUCT(GR0,GR0))
      TREF(:,3)=N0
      TREF(:,2)=(/N0(2)*TREF(3,1)-N0(3)*TREF(2,1),
     &     N0(3)*TREF(1,1)-N0(1)*TREF(3,1),
     &     N0(1)*TREF(2,1)-N0(2)*TREF(1,1)/)
C     In-plane deformation gradient columns along TREF(:,1:2), then the
C     closed-form polar factor R=F*C**(-1/2).
      X1=DOT_PRODUCT(GR0,TREF(:,1))
      Y1=DOT_PRODUCT(GS0,TREF(:,1))
      Y2=DOT_PRODUCT(GS0,TREF(:,2))
      F(:,1)=GR/X1
      F(:,2)=(GS-Y1*F(:,1))/Y2
      C11=DOT_PRODUCT(F(:,1),F(:,1))
      C12=DOT_PRODUCT(F(:,1),F(:,2))
      C22=DOT_PRODUCT(F(:,2),F(:,2))
      RD=SQRT(MAX(C11*C22-C12*C12,1.D-28))
      RT=SQRT(C11+C22+2.D0*RD)
      DI=(C11+RD)*(C22+RD)-C12*C12
      RC(:,1)=RT*(F(:,1)*(C22+RD)-F(:,2)*C12)/DI
      RC(:,2)=RT*(F(:,2)*(C11+RD)-F(:,1)*C12)/DI
      RC(:,3)=NN
      RPOL=MATMUL(RC,TRANSPOSE(TREF))
      DO I=1,4
        CALL mitc4p_rotation_matrix(RL(:,I),RNODE)
        DREL=MATMUL(TRANSPOSE(RPOL),RNODE)
        ANG=ACOS(MAX(-1.D0,MIN(1.D0,
     &       0.5D0*(DREL(1,1)+DREL(2,2)+DREL(3,3)-1.D0))))
        IF(ANG.LT.1.D-8) THEN
          PHI=(/0.5D0*(DREL(3,2)-DREL(2,3)),
     &         0.5D0*(DREL(1,3)-DREL(3,1)),
     &         0.5D0*(DREL(2,1)-DREL(1,2))/)
        ELSE
          PHI=ANG/(2.D0*SIN(ANG))*(/DREL(3,2)-DREL(2,3),
     &         DREL(1,3)-DREL(3,1),DREL(2,1)-DREL(1,2)/)
        ENDIF
        ENERGY=ENERGY+0.5D0*GAMMA*AREA*
     &       DOT_PRODUCT(PHI,N0)**2
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_tl_drilling_tangent(XG,DU,ROT,GAMMA,KD)
C     Energy Hessian in the additive coordinates used by resultsini.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),GAMMA
      REAL*8, INTENT(OUT) :: KD(24,24)
      REAL*8 :: U(6,4),U0(6,4),EPS(24),LSCALE,E0,EP,EM
      REAL*8 :: EPP,EPM,EMP,EMM
      INTEGER :: I,J,N1,N2,C1,C2
      KD=0.D0
      IF(GAMMA.LE.0.D0) RETURN
      U0(1:3,:)=DU
      U0(4:6,:)=ROT
      U=U0
C     Step relative to element size: an absolute floor is unit dependent.
      LSCALE=0.D0
      DO I=1,4
        LSCALE=MAX(LSCALE,SQRT(SUM((XG(I,:)-XG(1,:))**2)))
      ENDDO
      DO I=1,24
        EPS(I)=1.D-4
        IF(MOD(I-1,6).LT.3) EPS(I)=EPS(I)*LSCALE
      ENDDO
      CALL mitc4p_tl_drilling_energy(XG,DU,ROT,GAMMA,E0)
      DO I=1,24
        N1=(I-1)/6+1
        C1=MOD(I-1,6)+1
        U(C1,N1)=U0(C1,N1)+EPS(I)
        CALL mitc4p_tl_drilling_energy(XG,U(1:3,:),U(4:6,:),
     &       GAMMA,EP)
        U(C1,N1)=U0(C1,N1)-EPS(I)
        CALL mitc4p_tl_drilling_energy(XG,U(1:3,:),U(4:6,:),
     &       GAMMA,EM)
        U=U0
        KD(I,I)=(EP-2.D0*E0+EM)/EPS(I)**2
        DO J=I+1,24
          N2=(J-1)/6+1
          C2=MOD(J-1,6)+1
          U(C1,N1)=U0(C1,N1)+EPS(I)
          U(C2,N2)=U0(C2,N2)+EPS(J)
          CALL mitc4p_tl_drilling_energy(XG,U(1:3,:),U(4:6,:),
     &         GAMMA,EPP)
          U(C2,N2)=U0(C2,N2)-EPS(J)
          CALL mitc4p_tl_drilling_energy(XG,U(1:3,:),U(4:6,:),
     &         GAMMA,EPM)
          U(C1,N1)=U0(C1,N1)-EPS(I)
          CALL mitc4p_tl_drilling_energy(XG,U(1:3,:),U(4:6,:),
     &         GAMMA,EMM)
          U(C2,N2)=U0(C2,N2)+EPS(J)
          CALL mitc4p_tl_drilling_energy(XG,U(1:3,:),U(4:6,:),
     &         GAMMA,EMP)
          U=U0
          KD(I,J)=(EPP-EPM-EMP+EMM)/(4.D0*EPS(I)*EPS(J))
          KD(J,I)=KD(I,J)
        ENDDO
      ENDDO
      END

      SUBROUTINE mitc4p_rotation_matrix(ROT,C)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: ROT(3)
      REAL*8, INTENT(OUT) :: C(3,3)
      REAL*8 :: K(3,3),K2(3,3),TH,TH2,A,B
      TH2=DOT_PRODUCT(ROT,ROT)
      TH=SQRT(TH2)
      K(1,:)=(/0.D0,-ROT(3),ROT(2)/)
      K(2,:)=(/ROT(3),0.D0,-ROT(1)/)
      K(3,:)=(/-ROT(2),ROT(1),0.D0/)
      K2=MATMUL(K,K)
      IF(TH.LT.1.D-5) THEN
        A=1.D0-TH2/6.D0+TH2*TH2/120.D0
        B=0.5D0-TH2/24.D0+TH2*TH2/720.D0
      ELSE
        A=SIN(TH)/TH
        B=(1.D0-COS(TH))/TH2
      ENDIF
      C=0.D0
      C(1,1)=1.D0
      C(2,2)=1.D0
      C(3,3)=1.D0
      C=C+A*K+B*K2
      RETURN
      END

      SUBROUTINE mitc4p_tl_drilling_force(XG,DU,ROT,GAMMA,FDRILL)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),GAMMA
      REAL*8, INTENT(OUT) :: FDRILL(24)
      REAL*8 :: UWORK(3,4),RWORK(3,4),EP,EM,EPS,LSCALE
      INTEGER :: I,C,IDOF,NODE
      FDRILL=0.D0
      IF(GAMMA.LE.0.D0) RETURN
      UWORK=DU
      RWORK=ROT
C     Step relative to element size: an absolute floor is unit dependent.
      LSCALE=0.D0
      DO I=1,4
        LSCALE=MAX(LSCALE,SQRT(DOT_PRODUCT(XG(I,:)-XG(1,:),
     &       XG(I,:)-XG(1,:))))
      ENDDO
      DO IDOF=1,24
        NODE=(IDOF-1)/6+1
        C=MOD(IDOF-1,6)+1
        IF(C.LE.3) THEN
          EPS=1.D-6*LSCALE
          UWORK(C,NODE)=DU(C,NODE)+EPS
          CALL mitc4p_tl_drilling_energy(XG,UWORK,RWORK,GAMMA,EP)
          UWORK(C,NODE)=DU(C,NODE)-EPS
          CALL mitc4p_tl_drilling_energy(XG,UWORK,RWORK,GAMMA,EM)
          UWORK(C,NODE)=DU(C,NODE)
        ELSE
          EPS=1.D-6
          RWORK(C-3,NODE)=ROT(C-3,NODE)+EPS
          CALL mitc4p_tl_drilling_energy(XG,UWORK,RWORK,GAMMA,EP)
          RWORK(C-3,NODE)=ROT(C-3,NODE)-EPS
          CALL mitc4p_tl_drilling_energy(XG,UWORK,RWORK,GAMMA,EM)
          RWORK(C-3,NODE)=ROT(C-3,NODE)
        ENDIF
        FDRILL(IDOF)=(EP-EM)/(2.D0*EPS)
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_recover_nl(XG,DU,ROT,H,E,NU,ST,EP)
C     Constant-thickness form of mitc4p_recover_nl_nodal.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),H,E,NU
      REAL*8, INTENT(OUT) :: ST(6,8),EP(6,8)
      REAL*8 :: HN(4)
      HN=H
      CALL mitc4p_recover_field(XG,DU,ROT,HN,E,NU,1,ST,EP)
      RETURN
      END

      SUBROUTINE mitc4p_recover_nl_nodal(XG,DU,ROT,HN,E,NU,ST,EP)
C     Nonlinear S4 section recovery at the four Gauss points and both
C     faces. Stress/strain tensors are returned in global axes.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),HN(4),E,NU
      REAL*8, INTENT(OUT) :: ST(6,8),EP(6,8)
      CALL mitc4p_recover_field(XG,DU,ROT,HN,E,NU,1,ST,EP)
      RETURN
      END

      SUBROUTINE mitc4p_recover_field(XG,DU,ROT,HN,E,NU,NONLIN,ST,EP)
C     Isotropic form of mitc4p_recover_field_mat.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),HN(4),E,NU
      INTEGER, INTENT(IN) :: NONLIN
      REAL*8, INTENT(OUT) :: ST(6,8),EP(6,8)
      REAL*8 :: SEC(49),GD,DF(5,5,3),RZF(3,3),STMID(6,4),SLIN(6,8)
      REAL*8 :: E3(5,3,4),F3(3,3,3,4)
      CALL mitc_iso_section(E,NU,SEC,GD,DF,RZF)
      CALL mitc4p_recover_field_mat(XG,DU,ROT,HN,SEC,DF,RZF,NONLIN,
     &     ST,EP,STMID,SLIN,E3,F3)
      RETURN
      END

      SUBROUTINE mitc4p_recover_field_mat(XG,DU,ROT,HN,SEC,DF,RZF,
     &     NONLIN,ST,EP,STMID,SLIN,E3,F3)
C     Section stress and strain from the element's own assumed strain
C     field at the four Gauss points, bottom then top face, in global
C     axes (xx,yy,zz,xy,xz,yz). NONLIN=0 uses its linear part; NONLIN=1
C     returns Cauchy stress and Green-Lagrange strain, like S3.
C     STMID: stress at the midsurface. SLIN: linear stress distribution
C     with the same section force and moment (bottom, top per point).
C     E3, F3: strain in element axes and deformation gradient at the
C     bottom, the top and the midsurface. SEC, DF, RZF: see
C     mitc_shell_section.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),HN(4)
      REAL*8, INTENT(IN) :: SEC(49),DF(5,5,3),RZF(3,3)
      INTEGER, INTENT(IN) :: NONLIN
      REAL*8, INTENT(OUT) :: ST(6,8),EP(6,8),STMID(6,4),SLIN(6,8)
      REAL*8, INTENT(OUT) :: E3(5,3,4),F3(3,3,3,4)
      REAL*8 :: Q(2),TM(3,3),TMG(24,24),SV(5),RZ(3),T(6),SN(3),SM(3)
      REAL*8 :: QM(3,3,0:4),E1(3),E2(3),DET(3),ZT(3)
      INTEGER :: I,J,IP,ISIDE
      Q=(/-1.D0/SQRT(3.D0),1.D0/SQRT(3.D0)/)
      QM=RESHAPE(SEC(1:45),(/3,3,5/))
      CALL mitc4p_csys(XG,TM,TMG)
      CALL mitc4p_section_strain(XG,DU,ROT,HN,NONLIN,E3)
      ZT=(/-1.D0,1.D0,0.D0/)
      DET=1.D0
      F3=0.D0
      DO I=1,3
        F3(I,I,:,:)=1.D0
      ENDDO
      DO IP=1,4
        I=1+MOD(IP-1,2)
        J=1+(IP-1)/2
        DO ISIDE=1,3
          IF(NONLIN.EQ.1) CALL mitc4p_defgrad(XG,DU,ROT,HN,Q(I),Q(J),
     &         ZT(ISIDE),F3(1,1,ISIDE,IP),DET(ISIDE))
          SV=MATMUL(DF(:,:,ISIDE),E3(:,ISIDE,IP))
          CALL mitc4p_section_tensor(TM,SV,0.D0,F3(1,1,ISIDE,IP),
     &         DET(ISIDE),T)
          IF(ISIDE.EQ.3) THEN
            STMID(:,IP)=T
          ELSE
            ST(:,2*IP-2+ISIDE)=T
C           Zero normal stress, Poisson contraction in the thickness.
            RZ=RZF(:,ISIDE)
            SV=E3(:,ISIDE,IP)
            SV(3:5)=0.5D0*SV(3:5)
            CALL mitc4p_section_tensor(TM,SV,
     &           DOT_PRODUCT(RZ,E3(1:3,ISIDE,IP)),F3(1,1,ISIDE,IP),0.D0,
     &           T)
            EP(:,2*IP-2+ISIDE)=T
          ENDIF
        ENDDO
C       Strain polynomial in z/h; section force/h and moment/h**2.
        E1=E3(1:3,2,IP)-E3(1:3,1,IP)
        E2=2.D0*(E3(1:3,1,IP)+E3(1:3,2,IP))-4.D0*E3(1:3,3,IP)
        SN=MATMUL(QM(:,:,0),E3(1:3,3,IP))+MATMUL(QM(:,:,1),E1)+
     &       MATMUL(QM(:,:,2),E2)
        SM=MATMUL(QM(:,:,1),E3(1:3,3,IP))+MATMUL(QM(:,:,2),E1)+
     &       MATMUL(QM(:,:,3),E2)
        SV=MATMUL(DF(:,:,3),E3(:,3,IP))
        DO ISIDE=1,2
          SV(1:3)=SN+DBLE(12*ISIDE-18)*SM
          CALL mitc4p_section_tensor(TM,SV,0.D0,F3(1,1,3,IP),DET(3),T)
          SLIN(:,2*IP-2+ISIDE)=T
        ENDDO
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_section_tensor(TM,V,V33,F,DET,T)
C     Tensor V (11,22,12,13,23) and V33 in the element axes TM as
C     (xx,yy,zz,xy,xz,yz) in global axes; for DET>0 also pushed forward
C     to the Cauchy stress F*V*F^T/DET.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: TM(3,3),V(5),V33,F(3,3),DET
      REAL*8, INTENT(OUT) :: T(6)
      REAL*8 :: A(3,3)
      A(1,:)=(/V(1),V(3),V(4)/)
      A(2,:)=(/V(3),V(2),V(5)/)
      A(3,:)=(/V(4),V(5),V33/)
      A=MATMUL(TRANSPOSE(TM),MATMUL(A,TM))
      IF(DET.GT.1.D-12) A=MATMUL(F,MATMUL(A,TRANSPOSE(F)))/DET
      T=(/A(1,1),A(2,2),A(3,3),A(1,2),A(1,3),A(2,3)/)
      RETURN
      END

      SUBROUTINE mitc4p_layer_state(XG,DU,ROT,HN,NONLIN,E3,F2)
C     Strains E3 as in mitc4p_section_strain, and the deformation gradient
C     at the midsurface F2(:,:,1,IP) and its difference between the top
C     and the bottom F2(:,:,2,IP), for mitc_layer_stress.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),HN(4)
      INTEGER, INTENT(IN) :: NONLIN
      REAL*8, INTENT(OUT) :: E3(5,3,4),F2(3,3,2,4)
      REAL*8 :: Q(2),F(3,3),DET
      INTEGER :: I,J,IP
      CALL mitc4p_section_strain(XG,DU,ROT,HN,NONLIN,E3)
      F2=0.D0
      DO I=1,3
        F2(I,I,1,:)=1.D0
      ENDDO
      IF(NONLIN.NE.1) RETURN
      Q=(/-1.D0/SQRT(3.D0),1.D0/SQRT(3.D0)/)
      DO IP=1,4
        I=1+MOD(IP-1,2)
        J=1+(IP-1)/2
        CALL mitc4p_defgrad(XG,DU,ROT,HN,Q(I),Q(J),0.D0,F2(1,1,1,IP),
     &       DET)
        CALL mitc4p_defgrad(XG,DU,ROT,HN,Q(I),Q(J),1.D0,F2(1,1,2,IP),
     &       DET)
        CALL mitc4p_defgrad(XG,DU,ROT,HN,Q(I),Q(J),-1.D0,F,DET)
        F2(:,:,2,IP)=F2(:,:,2,IP)-F
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_section_strain(XG,DU,ROT,HN,NONLIN,E3)
C     Strains (e11,e22,g12,g13,g23) in element axes at the bottom, the
C     top and the midsurface of the four Gauss points: the strain maps of
C     mitc4p_tl_metric_prepare applied to the products of the nodal state
C     (NONLIN=1) or to their linear part.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),HN(4)
      INTEGER, INTENT(IN) :: NONLIN
      REAL*8, INTENT(OUT) :: E3(5,3,4)
      REAL*8 :: Q(2),H,PE(5,5),A(5,28,0:2),DM(28),E0(5),E1(5),E2(5)
      REAL*8 :: C(4,3),Y0(3,7),Y(3,7),VN0(3),DV(3,3)
      INTEGER :: I,J,K,IP
      Q=(/-1.D0/SQRT(3.D0),1.D0/SQRT(3.D0)/)
      C(:,1)=0.25D0*(/-1.D0,1.D0,1.D0,-1.D0/)
      C(:,2)=0.25D0*(/-1.D0,-1.D0,1.D0,1.D0/)
      C(:,3)=0.25D0*(/1.D0,-1.D0,1.D0,-1.D0/)
      CALL mitc4p_normal(XG,VN0)
      Y0(:,1:3)=MATMUL(TRANSPOSE(XG),C)
      Y(:,1:3)=MATMUL(DU,C)
      DO I=1,4
        Y0(:,3+I)=VN0
        IF(NONLIN.EQ.1) THEN
          CALL mitc4p_director_state(VN0,ROT(:,I),Y(:,3+I),DV)
          Y(:,3+I)=Y(:,3+I)-VN0
        ELSE
          CALL mitc4p_cross(ROT(1,I),VN0,Y(1,3+I))
        ENDIF
      ENDDO
C     Y is the change of the vectors: products without cancellation.
      K=0
      DO J=1,7
        DO I=1,J
          K=K+1
          DM(K)=DOT_PRODUCT(Y(:,I),Y0(:,J))+DOT_PRODUCT(Y0(:,I),Y(:,J))
          IF(NONLIN.EQ.1) DM(K)=DM(K)+DOT_PRODUCT(Y(:,I),Y(:,J))
        ENDDO
      ENDDO
      DO IP=1,4
        I=1+MOD(IP-1,2)
        J=1+(IP-1)/2
        CALL mitc4p_thickness(Q(I),Q(J),HN,H)
        CALL mitc4p_element_map(XG,Q(I),Q(J),H,PE)
        CALL mitc4p_tl_metric_poly(XG,HN,Q(I),Q(J),A)
        E0=MATMUL(PE,MATMUL(A(:,:,0),DM))
        E1=MATMUL(PE,MATMUL(A(:,:,1),DM))
        E2=MATMUL(PE,MATMUL(A(:,:,2),DM))
        E3(:,1,IP)=E0-0.5D0*E1+0.25D0*E2
        E3(:,2,IP)=E0+0.5D0*E1+0.25D0*E2
        E3(:,3,IP)=E0
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_element_map(XG,R,S,H,PE)
C     Covariant engineering strains -> element axes of mitc4p_csys. The
C     point frame of mitc4p_tl_strain_map has the same normal.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),R,S,H
      REAL*8, INTENT(OUT) :: PE(5,5)
      REAL*8 :: P(5,5),RLOC(3,3),TM(3,3),TMG(24,24),C,D,T(5,5)
      CALL mitc4p_tl_strain_map(XG,R,S,H,P,RLOC)
      CALL mitc4p_csys(XG,TM,TMG)
      C=DOT_PRODUCT(RLOC(1,:),TM(1,:))
      D=DOT_PRODUCT(RLOC(1,:),TM(2,:))
      T=0.D0
      T(1,1:3)=(/C*C,D*D,-C*D/)
      T(2,1:3)=(/D*D,C*C,C*D/)
      T(3,1:3)=(/2.D0*C*D,-2.D0*C*D,C*C-D*D/)
      T(4,4:5)=(/C,-D/)
      T(5,4:5)=(/D,C/)
      PE=MATMUL(T,P)
      RETURN
      END

      SUBROUTINE mitc4p_tl_metric_poly(XG,HN,R,S,A)
C     mitc4p_tl_metric_map as polynomial A(0)+x*A(1)+x*x*A(2) in x=z/h.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),HN(4),R,S
      REAL*8, INTENT(OUT) :: A(5,28,0:2)
      REAL*8 :: AB(5,28),AT(5,28)
      CALL mitc4p_tl_metric_map(XG,HN,R,S,-1.D0,AB)
      CALL mitc4p_tl_metric_map(XG,HN,R,S,1.D0,AT)
      CALL mitc4p_tl_metric_map(XG,HN,R,S,0.D0,A(1,1,0))
      A(:,:,1)=AT-AB
      A(:,:,2)=2.D0*(AT+AB)-4.D0*A(:,:,0)
      RETURN
      END

      SUBROUTINE mitc4p_defgrad(XG,DU,ROT,HN,R,S,ZETA,F,DET)
C     Deformation gradient F in global axes from the current and the
C     reference base vectors, and its determinant.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),HN(4),R,S,ZETA
      REAL*8, INTENT(OUT) :: F(3,3),DET
      REAL*8 :: N(4),DR(4),DS(4),H,VN0(3),V(3),DV(3,3),G0(3,3),G(3,3)
      REAL*8 :: GI(3,3),C(3),DET0
      INTEGER :: I,K,L,M
      CALL mitc4p_thickness(R,S,HN,H)
      CALL mitc4p_shape(R,S,N,DR,DS)
      CALL mitc4p_normal(XG,VN0)
      G0(:,1)=MATMUL(DR,XG)
      G0(:,2)=MATMUL(DS,XG)
      G0(:,3)=0.5D0*H*VN0
      G(:,1)=G0(:,1)+MATMUL(DU,DR)
      G(:,2)=G0(:,2)+MATMUL(DU,DS)
      G(:,3)=0.D0
      DO I=1,4
        CALL mitc4p_director_state(VN0,ROT(:,I),V,DV)
        G(:,1)=G(:,1)+0.5D0*ZETA*H*DR(I)*V
        G(:,2)=G(:,2)+0.5D0*ZETA*H*DS(I)*V
        G(:,3)=G(:,3)+0.5D0*H*N(I)*V
      ENDDO
      DO K=1,3
        L=MOD(K,3)+1
        M=MOD(L,3)+1
        CALL mitc4p_cross(G0(1,L),G0(1,M),C)
        GI(K,:)=C
      ENDDO
      DET0=DOT_PRODUCT(G0(:,1),GI(1,:))
      GI=GI/DET0
      CALL mitc4p_cross(G(1,2),G(1,3),C)
      DET=DOT_PRODUCT(G(:,1),C)/DET0
      F=MATMUL(G,GI)
      RETURN
      END

      SUBROUTINE mitc4p_tl_integral(XG,DU,ROT,H,E,NU,ENERGY,
     &     FINT,KT)
C     Four-point quadrilateral integration and three thickness points,
C     using the same StVK/plane-stress principle as MITC3+.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),H,E,NU
      REAL*8, INTENT(OUT) :: ENERGY,FINT(24),KT(24,24)
      REAL*8 :: Q(2),ZQ(3),WZ(3),EST(6),BM(6,24),HS(6,24,24)
      REAL*8 :: ENPT,SPT(5),FPT(24),KPT(24,24),G,FACTOR
      REAL*8 :: TM(3,3),TMG(24,24),XL(4,3),N(4),DNR(4),DNS(4)
      REAL*8 :: JM(2,2),IJM(2,2),DJ,DIJ,DX(4),DY(4)
      INTEGER :: I,J,K
      IF(H.LE.0.D0.OR.E.LE.0.D0.OR.NU.LE.-1.D0.OR.NU.GE.0.5D0) THEN
        WRITE(*,*) '*ERROR in mitc4p_tl_integral: invalid properties'
        CALL EXIT(201)
      ENDIF
      Q=(/ -1.D0/SQRT(3.D0),1.D0/SQRT(3.D0) /)
      ZQ=(/-SQRT(3.D0/5.D0),0.D0,SQRT(3.D0/5.D0)/)
      WZ=(/5.D0/9.D0,8.D0/9.D0,5.D0/9.D0/)
      G=E/(2.D0*(1.D0+NU))
      CALL mitc4p_csys(XG,TM,TMG)
      DO I=1,4
        XL(I,:)=MATMUL(TM,XG(I,:))
      ENDDO
      ENERGY=0.D0
      FINT=0.D0
      KT=0.D0
      DO J=1,2
        DO I=1,2
          CALL mitc4p_parent(Q(I),Q(J),XL,N,DNR,DNS,JM,IJM,
     &         DJ,DIJ,DX,DY)
          DO K=1,3
            CALL mitc4p_tl_assumed_current(XG,DU,ROT,H,Q(I),Q(J),
     &           ZQ(K),EST,BM)
            CALL mitc4p_tl_assumed_hessian(XG,DU,ROT,H,Q(I),Q(J),
     &           ZQ(K),HS)
            CALL mitc4p_tl_point(XG,Q(I),Q(J),H,EST,BM,HS,E,NU,
     &           5.D0*G/6.D0,ENPT,SPT,FPT,KPT)
            FACTOR=DJ*H*WZ(K)/2.D0
            ENERGY=ENERGY+FACTOR*ENPT
            FINT=FINT+FACTOR*FPT
            KT=KT+FACTOR*KPT
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_tl_metric_prepare(XG,HN,E,NU,CM)
C     Isotropic form of mitc4p_tl_metric_prepare_mat.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),HN(4),E,NU
      REAL*8, INTENT(OUT) :: CM(28,28)
      REAL*8 :: SEC(49),GD,DF(5,5,3),RZF(3,3)
      CALL mitc_iso_section(E,NU,SEC,GD,DF,RZF)
      CALL mitc4p_tl_metric_prepare_mat(XG,HN,SEC,CM)
      RETURN
      END

      SUBROUTINE mitc4p_tl_metric_prepare_mat(XG,HN,SEC,CM)
C     Preintegrated S4 response: every assumed covariant strain is a fixed
C     linear map of the change of the 28 products Yi.Yj of the vectors
C     Y=(x_r,x_s,x_d,V1..V4), i.e. the three shape vectors of the mean
C     surface and the four nodal directors. Integrating over the element
C     gives ENERGY=dm^T*CM*dm/2 with CM depending on reference geometry,
C     thickness and section only. The strain is quadratic in x=z/h, so the
C     moments SEC of the section (mitc_shell_section) integrate it exactly
C     through the thickness, for any number of layers. For an isotropic
C     shell this equals mitc4p_tl_integral_nodal, which is kept as
C     reference operator.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),HN(4),SEC(49)
      REAL*8, INTENT(OUT) :: CM(28,28)
      REAL*8 :: Q(2),PE(5,5),QM(3,3,0:4),SH(2,2),XM(0:4),A(5,28,0:2)
      REAL*8 :: B(5,28,0:2),DB(5,28),H,FAC,GR(3),GS(3),GN(3)
      REAL*8 :: N(4),DR(4),DS(4)
      INTEGER :: I,J,K,L
      IF(MINVAL(HN).LE.0.D0) THEN
        WRITE(*,*) '*ERROR in mitc4p_tl_metric_prepare: invalid data'
        CALL EXIT(201)
      ENDIF
      Q=(/-1.D0/SQRT(3.D0),1.D0/SQRT(3.D0)/)
      QM=RESHAPE(SEC(1:45),(/3,3,5/))
      SH=RESHAPE(SEC(46:49),(/2,2/))
      XM=(/1.D0,0.D0,1.D0/12.D0,0.D0,1.D0/80.D0/)
      CM=0.D0
      DO J=1,2
        DO I=1,2
          CALL mitc4p_thickness(Q(I),Q(J),HN,H)
          CALL mitc4p_element_map(XG,Q(I),Q(J),H,PE)
          CALL mitc4p_shape(Q(I),Q(J),N,DR,DS)
          GR=MATMUL(DR,XG)
          GS=MATMUL(DS,XG)
          CALL mitc4p_cross(GR,GS,GN)
          CALL mitc4p_normal(XG,GR)
          FAC=DOT_PRODUCT(GN,GR)*H
          CALL mitc4p_tl_metric_poly(XG,HN,Q(I),Q(J),A)
          DO K=0,2
            B(:,:,K)=MATMUL(PE,A(:,:,K))
          ENDDO
          DO K=0,2
            DB=0.D0
            DO L=0,2
              DB(1:3,:)=DB(1:3,:)+MATMUL(QM(:,:,K+L),B(1:3,:,L))
              IF(MOD(K+L,2).EQ.0) DB(4:5,:)=DB(4:5,:)+
     &             XM(K+L)*MATMUL(SH,B(4:5,:,L))
            ENDDO
            CM=CM+FAC*MATMUL(TRANSPOSE(B(:,:,K)),DB)
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_shape(R,S,N,DR,DS)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: R,S
      REAL*8, INTENT(OUT) :: N(4),DR(4),DS(4)
      N=0.25D0*(/(1.D0-R)*(1.D0-S),(1.D0+R)*(1.D0-S),
     &     (1.D0+R)*(1.D0+S),(1.D0-R)*(1.D0+S)/)
      DR=0.25D0*(/-(1.D0-S),1.D0-S,1.D0+S,-(1.D0+S)/)
      DS=0.25D0*(/-(1.D0-R),-(1.D0+R),1.D0+R,1.D0-R/)
      RETURN
      END

      SUBROUTINE mitc4p_tl_metric_map(XG,HN,R,S,ZETA,A)
C     Covariant engineering strains (rr,ss,rs,rz,sz) as a linear map of
C     the 28 products, ordered (i<=j) column by column.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),HN(4),R,S,ZETA
      REAL*8, INTENT(OUT) :: A(5,28)
      REAL*8 :: H,N(4),DR(4),DS(4),CR(7),CS(7),CA(7),CB(7),ROW(28)
      REAL*8 :: X0(3,4),AC(5),W(3,5),T(4),SG
      INTEGER :: I
      A=0.D0
C     In-plane part: displacement-based, minus its mid-surface terms, plus
C     the assumed MITC4+ mid-surface terms.
      CALL mitc4p_thickness(R,S,HN,H)
      CALL mitc4p_shape(R,S,N,DR,DS)
      CR=0.D0
      CS=0.D0
      CR(1)=1.D0
      CR(3)=S
      CS(2)=1.D0
      CS(3)=R
      CALL mitc4p_tl_metric_row(CR,CR,ROW)
      A(1,:)=-ROW
      CALL mitc4p_tl_metric_row(CS,CS,ROW)
      A(2,:)=-ROW
      CALL mitc4p_tl_metric_row(CR,CS,ROW)
      A(3,:)=-2.D0*ROW
      CR(4:7)=0.5D0*ZETA*H*DR
      CS(4:7)=0.5D0*ZETA*H*DS
      CALL mitc4p_tl_metric_row(CR,CR,ROW)
      A(1,:)=A(1,:)+ROW
      CALL mitc4p_tl_metric_row(CS,CS,ROW)
      A(2,:)=A(2,:)+ROW
      CALL mitc4p_tl_metric_row(CR,CS,ROW)
      A(3,:)=A(3,:)+2.D0*ROW
      X0=TRANSPOSE(XG)
      CALL mitc4p_membrane_coef(X0,AC)
      CALL mitc4p_membrane_weights(AC,R,S,W)
      W(3,:)=2.D0*W(3,:)
      DO I=1,5
        CA=0.D0
        SG=1.D0
        IF(I.EQ.2.OR.I.EQ.4) SG=-1.D0
        IF(I.LE.2.OR.I.EQ.5) CA(1)=1.D0
        IF(I.EQ.3.OR.I.EQ.4) CA(2)=1.D0
        IF(I.LE.4) CA(3)=SG
        CB=CA
        IF(I.EQ.5) THEN
          CB=0.D0
          CB(2)=1.D0
        ENDIF
        CALL mitc4p_tl_metric_row(CA,CB,ROW)
        A(1,:)=A(1,:)+W(1,I)*ROW
        A(2,:)=A(2,:)+W(2,I)*ROW
        A(3,:)=A(3,:)+W(3,I)*ROW
      ENDDO
C     Transverse shear from the four edge ties.
      T=(/0.5D0*(1.D0+S),0.5D0*(1.D0-S),0.5D0*(1.D0+R),
     &     0.5D0*(1.D0-R)/)
      DO I=1,4
        SG=1.D0
        IF(I.EQ.2.OR.I.EQ.4) SG=-1.D0
        CA=0.D0
        CB=0.D0
        IF(I.LE.2) THEN
          CALL mitc4p_thickness(0.D0,SG,HN,H)
          CALL mitc4p_shape(0.D0,SG,N,DR,DS)
          CA(1)=1.D0
          CA(4:7)=0.5D0*ZETA*H*DR
        ELSE
          CALL mitc4p_thickness(SG,0.D0,HN,H)
          CALL mitc4p_shape(SG,0.D0,N,DR,DS)
          CA(2)=1.D0
          CA(4:7)=0.5D0*ZETA*H*DS
        ENDIF
        CA(3)=SG
        CB(4:7)=0.5D0*H*N
        CALL mitc4p_tl_metric_row(CA,CB,ROW)
        IF(I.LE.2) THEN
          A(4,:)=A(4,:)+2.D0*T(I)*ROW
        ELSE
          A(5,:)=A(5,:)+2.D0*T(I)*ROW
        ENDIF
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_tl_metric_row(CA,CB,ROW)
C     0.5*(sum CA_i*Yi).(sum CB_j*Yj) in terms of the products Yi.Yj.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: CA(7),CB(7)
      REAL*8, INTENT(OUT) :: ROW(28)
      INTEGER :: I,J,K
      K=0
      DO J=1,7
        DO I=1,J
          K=K+1
          ROW(K)=0.5D0*CA(I)*CB(J)
          IF(I.NE.J) ROW(K)=ROW(K)+0.5D0*CA(J)*CB(I)
        ENDDO
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_tl_metric_eval(CM,XG,DU,ROT,ITANGENT,ENERGY,
     &     FINT,KT)
C     Energy, internal force and (ITANGENT=1) consistent tangent in the
C     global additive nodal DOFs, without drilling.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: CM(28,28),XG(4,3),DU(3,4),ROT(3,4)
      INTEGER, INTENT(IN) :: ITANGENT
      REAL*8, INTENT(OUT) :: ENERGY,FINT(24),KT(24,24)
      REAL*8 :: Y(3,7),DY(3,7,24),VN0(3)
      REAL*8 :: DM(28),W(28),BM(28,24),CB(28,24),KG(24,24)
      CALL mitc4p_tl_metric_kin(XG,DU,ROT,Y,DY,VN0,DM,BM)
      W=MATMUL(CM,DM)
      ENERGY=0.5D0*DOT_PRODUCT(DM,W)
      FINT=MATMUL(W,BM)
      IF(ITANGENT.EQ.0) RETURN
      CB=MATMUL(CM,BM)
      KT=MATMUL(TRANSPOSE(BM),CB)
      CALL mitc4p_tl_metric_geo(Y,DY,VN0,ROT,W,KG)
      KT=KT+KG
      RETURN
      END

      SUBROUTINE mitc4p_tl_metric_buckle(CM,XG,DU,ROT,U1,KG)
C     Change KG of the tangent of mitc4p_tl_metric_eval with the section
C     resultants that the small displacements U1 cause in the deformed
C     element; the geometry stays at DU, ROT.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: CM(28,28),XG(4,3),DU(3,4),ROT(3,4),U1(24)
      REAL*8, INTENT(OUT) :: KG(24,24)
      REAL*8 :: Y(3,7),DY(3,7,24),VN0(3),DM(28),W(28),BM(28,24)
      CALL mitc4p_tl_metric_kin(XG,DU,ROT,Y,DY,VN0,DM,BM)
      W=MATMUL(CM,MATMUL(BM,U1))
      CALL mitc4p_tl_metric_geo(Y,DY,VN0,ROT,W,KG)
      RETURN
      END

      SUBROUTINE mitc4p_tl_metric_kin(XG,DU,ROT,Y,DY,VN0,DM,BM)
C     Vectors Y of mitc4p_tl_metric_prepare_mat, their derivatives DY, the
C     change DM of their products and its derivative BM.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4)
      REAL*8, INTENT(OUT) :: Y(3,7),DY(3,7,24),VN0(3),DM(28),BM(28,24)
      REAL*8 :: C(4,3),Y0(3,7),DV(3,3),X(3,4)
      INTEGER :: I,J,K,L,A,M
      C(:,1)=0.25D0*(/-1.D0,1.D0,1.D0,-1.D0/)
      C(:,2)=0.25D0*(/-1.D0,-1.D0,1.D0,1.D0/)
      C(:,3)=0.25D0*(/1.D0,-1.D0,1.D0,-1.D0/)
      Y0(:,1:3)=MATMUL(TRANSPOSE(XG),C)
      CALL mitc4p_normal(XG,VN0)
      X=DU
      Y(:,1:3)=Y0(:,1:3)+MATMUL(X,C)
      DY=0.D0
      DO I=1,4
        Y0(:,3+I)=VN0
        CALL mitc4p_director_state(VN0,ROT(:,I),Y(:,3+I),DV)
        DO A=1,3
          DO L=1,3
            DY(A,L,6*I-6+A)=C(I,L)
          ENDDO
          DY(:,3+I,6*I-3+A)=DV(:,A)
        ENDDO
      ENDDO
      K=0
      DO J=1,7
        DO I=1,J
          K=K+1
          DM(K)=DOT_PRODUCT(Y(:,I),Y(:,J))-DOT_PRODUCT(Y0(:,I),Y0(:,J))
          DO M=1,24
            BM(K,M)=DY(1,I,M)*Y(1,J)+DY(2,I,M)*Y(2,J)+
     &           DY(3,I,M)*Y(3,J)+Y(1,I)*DY(1,J,M)+
     &           Y(2,I)*DY(2,J,M)+Y(3,I)*DY(3,J,M)
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_tl_metric_geo(Y,DY,VN0,ROT,W,KG)
C     Geometric part of the tangent for the resultants W, conjugate to the
C     products of the vectors Y.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Y(3,7),DY(3,7,24),VN0(3),ROT(3,4),W(28)
      REAL*8, INTENT(OUT) :: KG(24,24)
      REAL*8 :: SW(7,7),PY(3,7),JY(21,24),SJ(21,24),SY(3,7,24)
      REAL*8 :: HV(3,3,3)
      INTEGER :: I,J,K,L,A,M
      K=0
      DO J=1,7
        DO I=1,J
          K=K+1
          SW(I,J)=W(K)
          SW(J,I)=W(K)
          IF(I.EQ.J) SW(I,I)=2.D0*W(K)
        ENDDO
      ENDDO
      PY=MATMUL(Y,SW)
      DO M=1,24
        SY(:,:,M)=MATMUL(DY(:,:,M),SW)
      ENDDO
      JY=RESHAPE(DY,(/21,24/))
      SJ=RESHAPE(SY,(/21,24/))
      KG=MATMUL(TRANSPOSE(JY),SJ)
      DO I=1,4
        CALL mitc4p_director_hessian(VN0,ROT(:,I),HV)
        DO L=1,3
          DO A=1,3
            KG(6*I-3+A,6*I-3+L)=KG(6*I-3+A,6*I-3+L)+
     &           DOT_PRODUCT(PY(:,3+I),HV(:,A,L))
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_normal(XG,VN)
C     Element normal, the third axis of mitc4p_csys.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3)
      REAL*8, INTENT(OUT) :: VN(3)
      REAL*8 :: TM(3,3),TMG(24,24)
      CALL mitc4p_csys(XG,TM,TMG)
      VN=TM(3,:)
      RETURN
      END

      SUBROUTINE mitc4p_tl_drilling_response(XG,DU,ROT,GAMMA,ITANGENT,
     &     F,K)
C     Exact first and second derivatives of mitc4p_tl_drilling_energy.
C     The energy is GAMMA/2*AR*sum(phi_i**2). AR and the polar axes RC
C     depend on the six components of (GR,GS) only, the rotated reference
C     axes w=R(theta_i)*TREF on the nodal rotation only, and
C       phi=f(c)*(RC2.w1-RC1.w2), c=(RC1.w1+RC2.w2+RC3.w3-1)/2,
C       f(c)=acos(c)/(2*sin(acos(c))).
C     Derivatives with respect to (GR,GS) are carried in small arrays
C     J(0)=value, J(1:6)=gradient, J(7:42)=Hessian.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),GAMMA
      INTEGER, INTENT(IN) :: ITANGENT
      REAL*8, INTENT(OUT) :: F(24),K(24,24)
      REAL*8 :: GR0(3),GS0(3),GR(3),GS(3),N0(3),T(3,3),XI(4),ET(4)
      REAL*8 :: X1,Y1,Y2,VAL,F1(0:42,3),F2(0:42,3),RC(0:42,3,3)
      REAL*8 :: C11(0:42),C12(0:42),C22(0:42),RD(0:42),RT(0:42)
      REAL*8 :: DI(0:42),AR(0:42),A(0:42),B(0:42),C(0:42)
      REAL*8 :: W(3,3),DW(3,3,3),HW(3,3,3,3),SV,TV,SG(9),TG(9)
      REAL*8 :: SH(9,9),TH(9,9),CV,FC,F1C,F2C,PHI,PG(9),PH(9,9)
      REAL*8 :: EG(9),EH(9,9),AG(9),AH(9,9),MAP(9,24),GQ(3,6),AREA0
      INTEGER :: I,J,L,M,N,Q
      F=0.D0
      K=0.D0
      IF(GAMMA.LE.0.D0) RETURN
      XI=0.25D0*(/-1.D0,1.D0,1.D0,-1.D0/)
      ET=0.25D0*(/-1.D0,-1.D0,1.D0,1.D0/)
      GR0=MATMUL(XI,XG)
      GS0=MATMUL(ET,XG)
      GR=GR0+MATMUL(DU,XI)
      GS=GS0+MATMUL(DU,ET)
      CALL mitc4p_cross(GR0,GS0,N0)
      N0=N0/SQRT(DOT_PRODUCT(N0,N0))
      X1=SQRT(DOT_PRODUCT(GR0,GR0))
      T(:,1)=GR0/X1
      T(:,3)=N0
      CALL mitc4p_cross(N0,T(1,1),T(1,2))
      Y1=DOT_PRODUCT(GS0,T(:,1))
      Y2=DOT_PRODUCT(GS0,T(:,2))
C     Normal and area first: a collapsed surface has no drilling energy.
      CALL mitc4p_cross(GR,GS,EG)
      AREA0=SQRT(EG(1)**2+EG(2)**2+EG(3)**2)
      IF(AREA0.LE.1.D-14) RETURN
      F1=0.D0
      F2=0.D0
      DO L=1,3
        F1(0,L)=GR(L)/X1
        F1(L,L)=1.D0/X1
        F2(0,L)=(GS(L)-Y1*F1(0,L))/Y2
        F2(3+L,L)=1.D0/Y2
        F2(L,L)=-Y1/(X1*Y2)
      ENDDO
      CALL mitc4p_jet_dot(F1,F1,C11)
      CALL mitc4p_jet_dot(F1,F2,C12)
      CALL mitc4p_jet_dot(F2,F2,C22)
      CALL mitc4p_jet_mul(C11,C22,A)
      CALL mitc4p_jet_mul(C12,C12,B)
      A=A-B
      A(0)=MAX(A(0),1.D-28)
      CALL mitc4p_jet_pow(A,0.5D0,RD)
C     |GR x GS| = det(F)*X1*Y2, since GR=X1*F1, GS=Y1*F1+Y2*F2.
      AR=X1*Y2*RD
      A=C11+C22+2.D0*RD
      CALL mitc4p_jet_pow(A,0.5D0,RT)
      A=C11+RD
      B=C22+RD
      CALL mitc4p_jet_mul(A,B,C)
      CALL mitc4p_jet_mul(C12,C12,A)
      C=C-A
      CALL mitc4p_jet_pow(C,-1.D0,DI)
      CALL mitc4p_jet_mul(RT,DI,C)
      DO L=1,3
        CALL mitc4p_jet_mul(F1(0,L),B,A)
        CALL mitc4p_jet_mul(F2(0,L),C12,DI)
        A=A-DI
        CALL mitc4p_jet_mul(C,A,RC(0,L,1))
        A=C11+RD
        CALL mitc4p_jet_mul(F2(0,L),A,DI)
        CALL mitc4p_jet_mul(F1(0,L),C12,A)
        DI=DI-A
        CALL mitc4p_jet_mul(C,DI,RC(0,L,2))
      ENDDO
C     Third axis RC1 x RC2.
      DO L=1,3
        M=MOD(L,3)+1
        N=MOD(M,3)+1
        CALL mitc4p_jet_mul(RC(0,M,1),RC(0,N,2),A)
        CALL mitc4p_jet_mul(RC(0,N,1),RC(0,M,2),B)
        RC(:,L,3)=A-B
      ENDDO
      AG=0.D0
      AH=0.D0
      AG(1:6)=AR(1:6)
      AH(1:6,1:6)=RESHAPE(AR(7:42),(/6,6/))
      DO I=1,4
        DO L=1,3
          CALL mitc4p_director_state(T(1,L),ROT(1,I),W(1,L),DW(1,1,L))
          IF(ITANGENT.NE.0) CALL mitc4p_director_hessian(T(1,L),
     &         ROT(1,I),HW(1,1,1,L))
        ENDDO
C       SV=RC2.w1-RC1.w2 and TV=sum(RC_l.w_l), variables (GR,GS,theta).
        SV=0.D0
        TV=0.D0
        SG=0.D0
        TG=0.D0
        SH=0.D0
        TH=0.D0
        CALL mitc4p_drill_pair(RC(0,1,2),W(1,1),DW(1,1,1),HW(1,1,1,1),
     &       1.D0,ITANGENT,SV,SG,SH)
        CALL mitc4p_drill_pair(RC(0,1,1),W(1,2),DW(1,1,2),HW(1,1,1,2),
     &       -1.D0,ITANGENT,SV,SG,SH)
        DO L=1,3
          CALL mitc4p_drill_pair(RC(0,1,L),W(1,L),DW(1,1,L),
     &         HW(1,1,1,L),1.D0,ITANGENT,TV,TG,TH)
        ENDDO
        CV=0.5D0*(TV-1.D0)
        TG=0.5D0*TG
        TH=0.5D0*TH
        CALL mitc4p_drill_factor(CV,FC,F1C,F2C)
        PHI=FC*SV
        PG=FC*SG+F1C*SV*TG
        VAL=0.5D0*AR(0)*PHI*PHI
        EG=AR(0)*PHI*PG+0.5D0*PHI*PHI*AG
        MAP=0.D0
        DO J=1,4
          DO L=1,3
            MAP(L,6*J-6+L)=XI(J)
            MAP(3+L,6*J-6+L)=ET(J)
          ENDDO
        ENDDO
        DO L=1,3
          MAP(6+L,6*I-3+L)=1.D0
        ENDDO
        F=F+GAMMA*MATMUL(EG,MAP)
        IF(ITANGENT.NE.0) THEN
          DO M=1,9
            DO L=1,9
              PH(L,M)=FC*SH(L,M)+F1C*(SG(L)*TG(M)+TG(L)*SG(M)+
     &             SV*TH(L,M))+F2C*SV*TG(L)*TG(M)
              EH(L,M)=AR(0)*(PG(L)*PG(M)+PHI*PH(L,M))+
     &             PHI*(PG(L)*AG(M)+AG(L)*PG(M))+
     &             0.5D0*PHI*PHI*AH(L,M)
            ENDDO
          ENDDO
          K=K+GAMMA*MATMUL(TRANSPOSE(MAP),MATMUL(EH,MAP))
        ENDIF
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_drill_pair(RC,W,DW,HW,SGN,ITANGENT,V,G,H)
C     Add SGN*RC(q).W(theta) and derivatives in the nine variables.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: RC(0:42,3),W(3),DW(3,3),HW(3,3,3),SGN
      INTEGER, INTENT(IN) :: ITANGENT
      REAL*8, INTENT(INOUT) :: V,G(9),H(9,9)
      REAL*8 :: T
      INTEGER :: L,M,Q
      DO Q=1,3
        V=V+SGN*RC(0,Q)*W(Q)
        DO L=1,6
          G(L)=G(L)+SGN*RC(L,Q)*W(Q)
        ENDDO
        DO L=1,3
          G(6+L)=G(6+L)+SGN*RC(0,Q)*DW(Q,L)
        ENDDO
        IF(ITANGENT.EQ.0) CYCLE
        DO M=1,6
          DO L=1,6
            H(L,M)=H(L,M)+SGN*RC(6*M+L,Q)*W(Q)
          ENDDO
          DO L=1,3
            T=SGN*RC(M,Q)*DW(Q,L)
            H(6+L,M)=H(6+L,M)+T
            H(M,6+L)=H(M,6+L)+T
          ENDDO
        ENDDO
        DO M=1,3
          DO L=1,3
            H(6+L,6+M)=H(6+L,6+M)+SGN*RC(0,Q)*HW(Q,L,M)
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_drill_factor(C,F,F1,F2)
C     F=acos(C)/(2*sin(acos(C))) and its derivatives with respect to C.
C     With x=1-C, g=2F satisfies (2x-x*x)*g'=1-(1-x)*g; the series has
C     g_n=n*g_(n-1)/(2n+1).
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: C
      REAL*8, INTENT(OUT) :: F,F1,F2
      REAL*8 :: X,G,G1,G2,CN,S2
      INTEGER :: N
      X=1.D0-MIN(1.D0,MAX(-0.9999999999D0,C))
      IF(X.LT.0.5D0) THEN
        G=1.D0
        G1=0.D0
        G2=0.D0
        CN=1.D0
        DO N=1,28
          CN=CN*DBLE(N)/DBLE(2*N+1)
          G=G+CN*X**N
          G1=G1+DBLE(N)*CN*X**(N-1)
          IF(N.GE.2) G2=G2+DBLE(N*(N-1))*CN*X**(N-2)
        ENDDO
      ELSE
        S2=2.D0*X-X*X
        G=ACOS(1.D0-X)/SQRT(S2)
        G1=(1.D0-(1.D0-X)*G)/S2
        G2=(G-3.D0*(1.D0-X)*G1)/S2
      ENDIF
      F=0.5D0*G
      F1=-0.5D0*G1
      F2=0.5D0*G2
      RETURN
      END

      SUBROUTINE mitc4p_jet_mul(A,B,C)
C     Product with first and second derivatives in six variables.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: A(0:42),B(0:42)
      REAL*8, INTENT(OUT) :: C(0:42)
      INTEGER :: L,M
      C=A(0)*B+B(0)*A
      C(0)=A(0)*B(0)
      DO M=1,6
        DO L=1,6
          C(6*M+L)=C(6*M+L)+A(L)*B(M)+A(M)*B(L)
        ENDDO
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_jet_dot(A,B,C)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: A(0:42,3),B(0:42,3)
      REAL*8, INTENT(OUT) :: C(0:42)
      REAL*8 :: T(0:42)
      INTEGER :: I
      C=0.D0
      DO I=1,3
        CALL mitc4p_jet_mul(A(0,I),B(0,I),T)
        C=C+T
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_jet_pow(A,P,C)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: A(0:42),P
      REAL*8, INTENT(OUT) :: C(0:42)
      REAL*8 :: F1,F2
      INTEGER :: L,M
      F1=P*A(0)**(P-1.D0)
      F2=P*(P-1.D0)*A(0)**(P-2.D0)
      C=F1*A
      C(0)=A(0)**P
      DO M=1,6
        DO L=1,6
          C(6*M+L)=C(6*M+L)+F2*A(L)*A(M)
        ENDDO
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_tl_integral_nodal(XG,DU,ROT,HN,E,NU,ENERGY,
     &     FINT,KT)
C     Four-point in-plane and three-point thickness integration with the
C     local bilinear shell thickness at each MITC4+ quadrature point.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),HN(4),E,NU
      REAL*8, INTENT(OUT) :: ENERGY,FINT(24),KT(24,24)
      REAL*8 :: Q(2),ZQ(3),WZ(3),EST(6),BM(6,24),HS(6,24,24)
      REAL*8 :: ENPT,SPT(5),FPT(24),KPT(24,24),G,FACTOR,H
      REAL*8 :: TM(3,3),TMG(24,24),XL(4,3),N(4),DNR(4),DNS(4)
      REAL*8 :: JM(2,2),IJM(2,2),DJ,DIJ,DX(4),DY(4)
      INTEGER :: I,J,K
      IF(E.LE.0.D0.OR.NU.LE.-1.D0.OR.NU.GE.0.5D0.OR.
     &   MINVAL(HN).LE.0.D0) THEN
        WRITE(*,*) '*ERROR in mitc4p_tl_integral_nodal: invalid data'
        CALL EXIT(201)
      ENDIF
      Q=(/ -1.D0/SQRT(3.D0),1.D0/SQRT(3.D0) /)
      ZQ=(/-SQRT(3.D0/5.D0),0.D0,SQRT(3.D0/5.D0)/)
      WZ=(/5.D0/9.D0,8.D0/9.D0,5.D0/9.D0/)
      G=E/(2.D0*(1.D0+NU))
      CALL mitc4p_csys(XG,TM,TMG)
      DO I=1,4
        XL(I,:)=MATMUL(TM,XG(I,:))
      ENDDO
      ENERGY=0.D0
      FINT=0.D0
      KT=0.D0
      DO J=1,2
        DO I=1,2
          CALL mitc4p_parent(Q(I),Q(J),XL,N,DNR,DNS,JM,IJM,
     &         DJ,DIJ,DX,DY)
          CALL mitc4p_thickness(Q(I),Q(J),HN,H)
          DO K=1,3
            CALL mitc4p_tl_assumed_current_nodal(XG,DU,ROT,HN,
     &           Q(I),Q(J),ZQ(K),EST,BM)
            CALL mitc4p_tl_assumed_hessian_nodal(XG,DU,ROT,HN,
     &           Q(I),Q(J),ZQ(K),HS)
            CALL mitc4p_tl_point(XG,Q(I),Q(J),H,EST,BM,HS,E,NU,
     &           5.D0*G/6.D0,ENPT,SPT,FPT,KPT)
            FACTOR=DJ*H*WZ(K)/2.D0
            ENERGY=ENERGY+FACTOR*ENPT
            FINT=FINT+FACTOR*FPT
            KT=KT+FACTOR*KPT
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_tl_strain_map(XG,R,S,H,P,RLOC)
C     Covariant engineering strains -> orthonormal point frame, and the
C     rows of that frame in global axes.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),R,S,H
      REAL*8, INTENT(OUT) :: P(5,5),RLOC(3,3)
      REAL*8 :: TM(3,3),TMG(24,24),XL(4,3),N(4),DNR(4),DNS(4)
      REAL*8 :: JM(2,2),IJM(2,2),DJ,DIJ,DX(4),DY(4)
      REAL*8 :: GR(2),GSS(2),DUALR(2),DUALS(2),E1(2),E2(2)
      REAL*8 :: A1,A2,B1,B2,DET
      INTEGER :: I
      CALL mitc4p_csys(XG,TM,TMG)
      DO I=1,4
        XL(I,:)=MATMUL(TM,XG(I,:))
      ENDDO
      CALL mitc4p_parent(R,S,XL,N,DNR,DNS,JM,IJM,DJ,DIJ,DX,DY)
      GR=0.D0
      GSS=0.D0
      DO I=1,4
        GR=GR+DNR(I)*XL(I,1:2)
        GSS=GSS+DNS(I)*XL(I,1:2)
      ENDDO
      DET=GR(1)*GSS(2)-GR(2)*GSS(1)
      IF(ABS(DET).LE.1.D-14) THEN
        WRITE(*,*) '*ERROR in mitc4p_tl_strain_map: singular metric'
        CALL EXIT(201)
      ENDIF
C     Columns of the inverse surface metric, not its rows.
      DUALR=(/GSS(2),-GSS(1)/)/DET
      DUALS=(/-GR(2),GR(1)/)/DET
      E1=GR/SQRT(DOT_PRODUCT(GR,GR))
      E2=(/-E1(2),E1(1)/)
      A1=DOT_PRODUCT(E1,DUALR)
      A2=DOT_PRODUCT(E1,DUALS)
      B1=DOT_PRODUCT(E2,DUALR)
      B2=DOT_PRODUCT(E2,DUALS)
      P=0.D0
      P(1,1)=A1*A1
      P(1,2)=A2*A2
      P(1,3)=A1*A2
      P(2,1)=B1*B1
      P(2,2)=B2*B2
      P(2,3)=B1*B2
      P(3,1)=2.D0*A1*B1
      P(3,2)=2.D0*A2*B2
      P(3,3)=A1*B2+A2*B1
C     The third covariant tangent is dX/dzeta=(H/2)*normal.
C     Its dual contributes 2/H to physical transverse shear strains.
      P(4,4)=2.D0*A1/H
      P(4,5)=2.D0*A2/H
      P(5,4)=2.D0*B1/H
      P(5,5)=2.D0*B2/H
      RLOC(1,:)=E1(1)*TM(1,:)+E1(2)*TM(2,:)
      RLOC(2,:)=E2(1)*TM(1,:)+E2(2)*TM(2,:)
      RLOC(3,:)=TM(3,:)
      RETURN
      END

      SUBROUTINE mitc4p_tl_point(XG,R,S,H,ESTRAIN,BMAT,HSTRAIN,
     &     E,NU,GS,ENERGY,STRESS,FINT,KT)
C     Plane-stress StVK response in the local orthonormal shell frame.
C     Unlike the triangular S3 map, this uses the pointwise bilinear
C     quadrilateral metric to transform covariant strains and Hessians.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),R,S,H,ESTRAIN(6),BMAT(6,24)
      REAL*8, INTENT(IN) :: HSTRAIN(6,24,24),E,NU,GS
      REAL*8, INTENT(OUT) :: ENERGY,STRESS(5),FINT(24),KT(24,24)
      REAL*8 :: P(5,5),RLOC(3,3),D(5,5),ECOV(5),BENG(5,24)
      REAL*8 :: HV(5),HENG(5,24,24),KGEO(24,24)
      INTEGER :: I,J,K
      CALL mitc4p_tl_strain_map(XG,R,S,H,P,RLOC)
      ECOV=(/ESTRAIN(1),ESTRAIN(2),2.D0*ESTRAIN(4),
     &     2.D0*ESTRAIN(5),2.D0*ESTRAIN(6)/)
      BENG(1,:)=BMAT(1,:)
      BENG(2,:)=BMAT(2,:)
      BENG(3,:)=2.D0*BMAT(4,:)
      BENG(4,:)=2.D0*BMAT(5,:)
      BENG(5,:)=2.D0*BMAT(6,:)
      BENG=MATMUL(P,BENG)
      D=0.D0
      D(1,1)=E/(1.D0-NU*NU)
      D(1,2)=NU*D(1,1)
      D(2,1)=D(1,2)
      D(2,2)=D(1,1)
      D(3,3)=E/(2.D0*(1.D0+NU))
      D(4,4)=GS
      D(5,5)=GS
      STRESS=MATMUL(D,MATMUL(P,ECOV))
      ENERGY=0.5D0*DOT_PRODUCT(MATMUL(P,ECOV),STRESS)
      FINT=MATMUL(TRANSPOSE(BENG),STRESS)
      KT=MATMUL(TRANSPOSE(BENG),MATMUL(D,BENG))
      DO I=1,24
        DO J=1,24
          HV=(/HSTRAIN(1,I,J),HSTRAIN(2,I,J),
     &         2.D0*HSTRAIN(4,I,J),2.D0*HSTRAIN(5,I,J),
     &         2.D0*HSTRAIN(6,I,J)/)
          HENG(:,I,J)=MATMUL(P,HV)
          KGEO(I,J)=DOT_PRODUCT(STRESS,HENG(:,I,J))
        ENDDO
      ENDDO
      KT=KT+KGEO
      RETURN
      END

      SUBROUTINE mitc4p_director_hessian(V0,ROT,HESS)
C     Exact director second derivative, matching MITC3+'s exponential map.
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

      SUBROUTINE mitc4p_membrane_coef(X,A)
C     Geometric coefficients a_A..a_E, Eqs. (13)-(15e) of Ko, Lee and
C     Bathe, "The MITC4+ shell element in geometric nonlinear analysis",
C     Comput. Struct. 185 (2017) 1-14. X(:,i) are the four node positions.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(3,4)
      REAL*8, INTENT(OUT) :: A(5)
      REAL*8 :: XR(3),XS(3),XD(3),RR,SS,RS,DET,RD,SD,CR,CS,D
      XR=0.25D0*(-X(:,1)+X(:,2)+X(:,3)-X(:,4))
      XS=0.25D0*(-X(:,1)-X(:,2)+X(:,3)+X(:,4))
      XD=0.25D0*( X(:,1)-X(:,2)+X(:,3)-X(:,4))
      RR=DOT_PRODUCT(XR,XR)
      SS=DOT_PRODUCT(XS,XS)
      RS=DOT_PRODUCT(XR,XS)
      DET=RR*SS-RS*RS
      IF(DET.LE.1.D-14*RR*SS) THEN
        A=0.D0
        RETURN
      ENDIF
      RD=DOT_PRODUCT(XR,XD)
      SD=DOT_PRODUCT(XS,XD)
      CR=(SS*RD-RS*SD)/DET
      CS=(RR*SD-RS*RD)/DET
      D=CR*CR+CS*CS-1.D0
C     D is negative for a convex quadrilateral and vanishes when it
C     degenerates; leave such trial shapes to the Jacobian checks.
      IF(D.GT.-1.D-6) D=-1.D-6
      A(1)=CR*(CR-1.D0)/(2.D0*D)
      A(2)=CR*(CR+1.D0)/(2.D0*D)
      A(3)=CS*(CS-1.D0)/(2.D0*D)
      A(4)=CS*(CS+1.D0)/(2.D0*D)
      A(5)=2.D0*CR*CS/D
      RETURN
      END

      SUBROUTINE mitc4p_membrane_weights(A,R,S,W)
C     Interpolation weights of Eqs. (15b)-(15d): rows rr,ss,rs; columns
C     are the metric components rr(A), rr(B), ss(C), ss(D), rs(E).
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: A(5),R,S
      REAL*8, INTENT(OUT) :: W(3,5)
      W(1,1)=0.5D0*(1.D0-2.D0*A(1)+S+2.D0*A(1)*S*S)
      W(1,2)=0.5D0*(1.D0-2.D0*A(2)-S+2.D0*A(2)*S*S)
      W(1,3:5)=A(3:5)*(S*S-1.D0)
      W(2,1:2)=A(1:2)*(R*R-1.D0)
      W(2,3)=0.5D0*(1.D0-2.D0*A(3)+R+2.D0*A(3)*R*R)
      W(2,4)=0.5D0*(1.D0-2.D0*A(4)-R+2.D0*A(4)*R*R)
      W(2,5)=A(5)*(R*R-1.D0)
      W(3,1)=0.25D0*R+A(1)*R*S
      W(3,2)=-0.25D0*R+A(2)*R*S
      W(3,3)=0.25D0*S+A(3)*R*S
      W(3,4)=-0.25D0*S+A(4)*R*S
      W(3,5)=1.D0+A(5)*R*S
      RETURN
      END

      SUBROUTINE mitc4p_tl_membrane(XG,DU,R,S,EC,BC,HC)
C     Difference between the assumed MITC4+ (2017) and the displacement-
C     based covariant mid-surface strain (rr,ss,rs tensor components), to
C     be added to the raw strain, Eq. (16). BC and HC are its first and
C     second derivatives with respect to the element-frame nodal
C     displacements. On flat elements both fields coincide.
C     The paper evaluates the coefficients for the current shape but holds
C     them fixed in the variations, so its tangent is not the derivative
C     of its force. They depend on the in-plane shape only, which changes
C     by the order of the membrane strain. Reference-shape coefficients
C     give the same published benchmark results and an exact energy,
C     force and tangent.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),R,S
      REAL*8, INTENT(OUT) :: EC(3),BC(3,24),HC(3,24,24)
      REAL*8 :: TM(3,3),TMG(24,24),X0(3,4),X(3,4),A0(5)
      REAL*8 :: W(3,5),XI(4),ET(4),CA(4,7),CB(4,7)
      REAL*8 :: YA(3,7),YB(3,7),Y0A(3,7),Y0B(3,7),V(3,7),C
      INTEGER :: I,J,K,Q,T
      XI=(/-1.D0,1.D0,1.D0,-1.D0/)
      ET=(/-1.D0,-1.D0,1.D0,1.D0/)
      CALL mitc4p_csys(XG,TM,TMG)
      DO I=1,4
        X0(:,I)=MATMUL(TM,XG(I,:))
        X(:,I)=X0(:,I)+MATMUL(TM,DU(:,I))
      ENDDO
      CALL mitc4p_membrane_coef(X0,A0)
      CALL mitc4p_membrane_weights(A0,R,S,W)
C     Every metric term is a product of two nodal combinations: the five
C     ties, then the displacement-based rr/ss/rs terms at (R,S).
      CA(:,1)=0.25D0*(XI+XI*ET)
      CA(:,2)=0.25D0*(XI-XI*ET)
      CA(:,3)=0.25D0*(ET+XI*ET)
      CA(:,4)=0.25D0*(ET-XI*ET)
      CB(:,1:4)=CA(:,1:4)
      CA(:,5)=0.25D0*XI
      CB(:,5)=0.25D0*ET
      CA(:,6)=0.25D0*(XI+S*XI*ET)
      CB(:,6)=CA(:,6)
      CA(:,7)=0.25D0*(ET+R*XI*ET)
      CB(:,7)=CA(:,7)
      V=0.D0
      V(:,1:5)=W
      V(1,6)=-1.D0
      V(2,7)=-1.D0
      YA=MATMUL(X,CA)
      YB=MATMUL(X,CB)
      Y0A=MATMUL(X0,CA)
      Y0B=MATMUL(X0,CB)
      EC=0.D0
      BC=0.D0
      HC=0.D0
      DO T=1,7
        EC=EC+0.5D0*V(:,T)*(DOT_PRODUCT(YA(:,T),YB(:,T))-
     &       DOT_PRODUCT(Y0A(:,T),Y0B(:,T)))
        DO I=1,4
          DO Q=1,3
            K=6*(I-1)+Q
            BC(:,K)=BC(:,K)+0.5D0*V(:,T)*
     &           (CA(I,T)*YB(Q,T)+CB(I,T)*YA(Q,T))
          ENDDO
          DO J=1,4
            C=0.5D0*(CA(I,T)*CB(J,T)+CB(I,T)*CA(J,T))
            DO Q=1,3
              HC(:,6*(I-1)+Q,6*(J-1)+Q)=
     &             HC(:,6*(I-1)+Q,6*(J-1)+Q)+V(:,T)*C
            ENDDO
          ENDDO
        ENDDO
      ENDDO
C     The rs term of the displacement-based strain couples entries 6, 7.
      EC(3)=EC(3)-0.5D0*(DOT_PRODUCT(YA(:,6),YA(:,7))-
     &     DOT_PRODUCT(Y0A(:,6),Y0A(:,7)))
      DO I=1,4
        DO Q=1,3
          K=6*(I-1)+Q
          BC(3,K)=BC(3,K)-0.5D0*(CA(I,6)*YA(Q,7)+CA(I,7)*YA(Q,6))
        ENDDO
        DO J=1,4
          C=0.5D0*(CA(I,6)*CA(J,7)+CA(I,7)*CA(J,6))
          DO Q=1,3
            HC(3,6*(I-1)+Q,6*(J-1)+Q)=HC(3,6*(I-1)+Q,6*(J-1)+Q)-C
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_tl_assumed_current_nodal(XG,DU,ROT,HN,R,S,
     &     ZETA,ESTRAIN,BMAT)
C     MITC4+ (2017) total-Lagrangian strains, local bilinear thickness:
C     assumed membrane part plus displacement-based bending part and
C     the four MITC4 edge ties for transverse shear.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),HN(4),R,S,ZETA
      REAL*8, INTENT(OUT) :: ESTRAIN(6),BMAT(6,24)
      REAL*8 :: H,HT(4),ERAW(6),BRAW(6,24),ETIE(6,4),BTIE(6,24,4)
      REAL*8 :: EC(3),BC(3,24),HC(3,24,24)
      CALL mitc4p_thickness(R,S,HN,H)
      CALL mitc4p_tl_raw(XG,DU,ROT,H,R,S,ZETA,ERAW,BRAW)
      ESTRAIN=ERAW
      BMAT=BRAW
      CALL mitc4p_tl_membrane(XG,DU,R,S,EC,BC,HC)
      ESTRAIN(1:2)=ESTRAIN(1:2)+EC(1:2)
      ESTRAIN(4)=ESTRAIN(4)+EC(3)
      BMAT(1:2,:)=BMAT(1:2,:)+BC(1:2,:)
      BMAT(4,:)=BMAT(4,:)+BC(3,:)
      CALL mitc4p_thickness(0.D0, 1.D0,HN,HT(1))
      CALL mitc4p_thickness(0.D0,-1.D0,HN,HT(2))
      CALL mitc4p_tl_raw(XG,DU,ROT,HT(1),0.D0, 1.D0,ZETA,
     &     ETIE(:,1),BTIE(:,:,1))
      CALL mitc4p_tl_raw(XG,DU,ROT,HT(2),0.D0,-1.D0,ZETA,
     &     ETIE(:,2),BTIE(:,:,2))
      ESTRAIN(5)=0.5D0*((1.D0+S)*ETIE(5,1)+
     &     (1.D0-S)*ETIE(5,2))
      BMAT(5,:)=0.5D0*((1.D0+S)*BTIE(5,:,1)+
     &     (1.D0-S)*BTIE(5,:,2))
      CALL mitc4p_thickness( 1.D0,0.D0,HN,HT(3))
      CALL mitc4p_thickness(-1.D0,0.D0,HN,HT(4))
      CALL mitc4p_tl_raw(XG,DU,ROT,HT(3), 1.D0,0.D0,ZETA,
     &     ETIE(:,3),BTIE(:,:,3))
      CALL mitc4p_tl_raw(XG,DU,ROT,HT(4),-1.D0,0.D0,ZETA,
     &     ETIE(:,4),BTIE(:,:,4))
      ESTRAIN(6)=0.5D0*((1.D0+R)*ETIE(6,3)+
     &     (1.D0-R)*ETIE(6,4))
      BMAT(6,:)=0.5D0*((1.D0+R)*BTIE(6,:,3)+
     &     (1.D0-R)*BTIE(6,:,4))
      RETURN
      END

      SUBROUTINE mitc4p_tl_assumed_hessian_nodal(XG,DU,ROT,HN,R,S,
     &     ZETA,HSTRAIN)
C     Hessian counterpart of mitc4p_tl_assumed_current_nodal.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),HN(4),R,S,ZETA
      REAL*8, INTENT(OUT) :: HSTRAIN(6,24,24)
      REAL*8 :: H,HT(4),HTIE(6,24,24,4)
      REAL*8 :: EC(3),BC(3,24),HC(3,24,24)
      INTEGER :: J,K
      CALL mitc4p_thickness(R,S,HN,H)
      CALL mitc4p_tl_raw_hessian(XG,DU,ROT,H,R,S,ZETA,HSTRAIN)
      CALL mitc4p_tl_membrane(XG,DU,R,S,EC,BC,HC)
      HSTRAIN(1:2,:,:)=HSTRAIN(1:2,:,:)+HC(1:2,:,:)
      HSTRAIN(4,:,:)=HSTRAIN(4,:,:)+HC(3,:,:)
      CALL mitc4p_thickness(0.D0, 1.D0,HN,HT(1))
      CALL mitc4p_thickness(0.D0,-1.D0,HN,HT(2))
      CALL mitc4p_tl_raw_hessian(XG,DU,ROT,HT(1),0.D0, 1.D0,ZETA,
     &     HTIE(:,:,:,1))
      CALL mitc4p_tl_raw_hessian(XG,DU,ROT,HT(2),0.D0,-1.D0,ZETA,
     &     HTIE(:,:,:,2))
      DO J=1,24
        DO K=1,24
          HSTRAIN(5,J,K)=0.5D0*((1.D0+S)*HTIE(5,J,K,1)+
     &         (1.D0-S)*HTIE(5,J,K,2))
        ENDDO
      ENDDO
      CALL mitc4p_thickness( 1.D0,0.D0,HN,HT(3))
      CALL mitc4p_thickness(-1.D0,0.D0,HN,HT(4))
      CALL mitc4p_tl_raw_hessian(XG,DU,ROT,HT(3), 1.D0,0.D0,ZETA,
     &     HTIE(:,:,:,3))
      CALL mitc4p_tl_raw_hessian(XG,DU,ROT,HT(4),-1.D0,0.D0,ZETA,
     &     HTIE(:,:,:,4))
      DO J=1,24
        DO K=1,24
          HSTRAIN(6,J,K)=0.5D0*((1.D0+R)*HTIE(6,J,K,3)+
     &         (1.D0-R)*HTIE(6,J,K,4))
        ENDDO
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_tl_assumed_current(XG,DU,ROT,H,R,S,ZETA,
     &     ESTRAIN,BMAT)
C     Constant-thickness form of mitc4p_tl_assumed_current_nodal.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),H,R,S,ZETA
      REAL*8, INTENT(OUT) :: ESTRAIN(6),BMAT(6,24)
      REAL*8 :: HN(4)
      HN=H
      CALL mitc4p_tl_assumed_current_nodal(XG,DU,ROT,HN,R,S,ZETA,
     &     ESTRAIN,BMAT)
      RETURN
      END

      SUBROUTINE mitc4p_tl_assumed_hessian(XG,DU,ROT,H,R,S,ZETA,
     &     HSTRAIN)
C     Constant-thickness form of mitc4p_tl_assumed_hessian_nodal.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),H,R,S,ZETA
      REAL*8, INTENT(OUT) :: HSTRAIN(6,24,24)
      REAL*8 :: HN(4)
      HN=H
      CALL mitc4p_tl_assumed_hessian_nodal(XG,DU,ROT,HN,R,S,ZETA,
     &     HSTRAIN)
      RETURN
      END

      SUBROUTINE mitc4p_tl_raw_hessian(XG,DU,ROT,H,R,S,ZETA,
     &     HSTRAIN)
C     Exact Hessian of covariant Green-Lagrange strain at one quadrature
C     point. Translation second derivatives vanish; director curvature is
C     block-diagonal by node, as for MITC3+ but with four corner nodes.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),H,R,S,ZETA
      REAL*8, INTENT(OUT) :: HSTRAIN(6,24,24)
      REAL*8 :: TM(3,3),TMG(24,24),XL(4,3),DUL(3,4),ROTL(3,4)
      REAL*8 :: N(4),DNR(4),DNS(4),JM(2,2),IJM(2,2)
      REAL*8 :: DJ,DIJ,DX(4),DY(4),VN0(3),VN(3,4),DV(3,3,4)
      REAL*8 :: HV(3,3,3,4),XCUR(3,4),G(3,3),DG(3,3,24)
      REAL*8 :: D2G(3,3,24,24),UNIT(3),Z,HZ
      INTEGER :: I,J,K,L,M,A,B
      CALL mitc4p_csys(XG,TM,TMG)
      DO I=1,4
        XL(I,:)=MATMUL(TM,XG(I,:))
        DUL(:,I)=MATMUL(TM,DU(:,I))
        ROTL(:,I)=MATMUL(TM,ROT(:,I))
      ENDDO
      CALL mitc4p_parent(R,S,XL,N,DNR,DNS,JM,IJM,DJ,DIJ,DX,DY)
      VN0=(/0.D0,0.D0,1.D0/)
      DO I=1,4
        CALL mitc4p_director_state(VN0,ROTL(:,I),VN(:,I),DV(:,:,I))
        CALL mitc4p_director_hessian(VN0,ROTL(:,I),HV(:,:,:,I))
        XCUR(:,I)=XL(I,:)+DUL(:,I)
      ENDDO
      Z=0.5D0*ZETA*H
      HZ=0.5D0*H
      G=0.D0
      DO I=1,4
        G(:,1)=G(:,1)+DNR(I)*(XCUR(:,I)+Z*VN(:,I))
        G(:,2)=G(:,2)+DNS(I)*(XCUR(:,I)+Z*VN(:,I))
        G(:,3)=G(:,3)+HZ*N(I)*VN(:,I)
      ENDDO
      DG=0.D0
      D2G=0.D0
      DO K=1,24
        I=(K-1)/6+1
        J=MOD(K-1,6)+1
        IF(J.LE.3) THEN
          UNIT=0.D0
          UNIT(J)=1.D0
          DG(:,1,K)=DNR(I)*UNIT
          DG(:,2,K)=DNS(I)*UNIT
        ELSE
          L=J-3
          DG(:,1,K)=DNR(I)*Z*DV(:,L,I)
          DG(:,2,K)=DNS(I)*Z*DV(:,L,I)
          DG(:,3,K)=HZ*N(I)*DV(:,L,I)
          DO M=1,24
            A=(M-1)/6+1
            B=MOD(M-1,6)+1
            IF(A.NE.I.OR.B.LE.3) CYCLE
            D2G(:,1,K,M)=DNR(I)*Z*HV(:,L,B-3,I)
            D2G(:,2,K,M)=DNS(I)*Z*HV(:,L,B-3,I)
            D2G(:,3,K,M)=HZ*N(I)*HV(:,L,B-3,I)
          ENDDO
        ENDIF
      ENDDO
      DO I=1,24
        DO J=1,24
          HSTRAIN(1,I,J)=DOT_PRODUCT(DG(:,1,I),DG(:,1,J))+
     &         DOT_PRODUCT(G(:,1),D2G(:,1,I,J))
          HSTRAIN(2,I,J)=DOT_PRODUCT(DG(:,2,I),DG(:,2,J))+
     &         DOT_PRODUCT(G(:,2),D2G(:,2,I,J))
          HSTRAIN(3,I,J)=DOT_PRODUCT(DG(:,3,I),DG(:,3,J))+
     &         DOT_PRODUCT(G(:,3),D2G(:,3,I,J))
          HSTRAIN(4,I,J)=0.5D0*(DOT_PRODUCT(DG(:,1,I),DG(:,2,J))+
     &         DOT_PRODUCT(DG(:,1,J),DG(:,2,I))+
     &         DOT_PRODUCT(G(:,1),D2G(:,2,I,J))+
     &         DOT_PRODUCT(G(:,2),D2G(:,1,I,J)))
          HSTRAIN(5,I,J)=0.5D0*(DOT_PRODUCT(DG(:,1,I),DG(:,3,J))+
     &         DOT_PRODUCT(DG(:,1,J),DG(:,3,I))+
     &         DOT_PRODUCT(G(:,1),D2G(:,3,I,J))+
     &         DOT_PRODUCT(G(:,3),D2G(:,1,I,J)))
          HSTRAIN(6,I,J)=0.5D0*(DOT_PRODUCT(DG(:,2,I),DG(:,3,J))+
     &         DOT_PRODUCT(DG(:,2,J),DG(:,3,I))+
     &         DOT_PRODUCT(G(:,2),D2G(:,3,I,J))+
     &         DOT_PRODUCT(G(:,3),D2G(:,2,I,J)))
        ENDDO
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_tl_raw(XG,DU,ROT,H,R,S,ZETA,ESTRAIN,BMAT)
C     Raw covariant Green-Lagrange strain and its exact first derivative.
C     The director exponential and derivative are shared with MITC3+;
C     the quadrilateral shape functions and four-node topology are S4-only.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),H,R,S,ZETA
      REAL*8, INTENT(OUT) :: ESTRAIN(6),BMAT(6,24)
      REAL*8 :: TM(3,3),TMG(24,24),XC(3),XL(4,3)
      REAL*8 :: DUL(3,4),ROTL(3,4)
      REAL*8 :: N(4),DNR(4),DNS(4),JM(2,2),IJM(2,2)
      REAL*8 :: DJ,DIJ,DX(4),DY(4),VN0(3),VN(3,4),DV(3,3,4)
      REAL*8 :: XCUR(3,4),G0(3,3),G(3,3),DG(3,3),UNIT(3)
      REAL*8 :: Z,HZ
      INTEGER :: I,J,K,IDOF,NODE,DIR
      CALL mitc4p_csys(XG,TM,TMG)
      XC=0.D0
      DO I=1,4
        XC=XC+0.25D0*XG(I,:)
        XL(I,:)=MATMUL(TM,XG(I,:))
        DUL(:,I)=MATMUL(TM,DU(:,I))
        ROTL(:,I)=MATMUL(TM,ROT(:,I))
      ENDDO
      CALL mitc4p_parent(R,S,XL,N,DNR,DNS,JM,IJM,DJ,DIJ,DX,DY)
      VN0=(/0.D0,0.D0,1.D0/)
      DO I=1,4
        CALL mitc4p_director_state(VN0,ROTL(:,I),VN(:,I),DV(:,:,I))
        XCUR(:,I)=XL(I,:)+DUL(:,I)
      ENDDO
      Z=0.5D0*ZETA*H
      HZ=0.5D0*H
      G0=0.D0
      G=0.D0
      DO I=1,4
        G0(:,1)=G0(:,1)+DNR(I)*(XL(I,:)+Z*VN0)
        G0(:,2)=G0(:,2)+DNS(I)*(XL(I,:)+Z*VN0)
        G0(:,3)=G0(:,3)+HZ*N(I)*VN0
        G(:,1)=G(:,1)+DNR(I)*(XCUR(:,I)+Z*VN(:,I))
        G(:,2)=G(:,2)+DNS(I)*(XCUR(:,I)+Z*VN(:,I))
        G(:,3)=G(:,3)+HZ*N(I)*VN(:,I)
      ENDDO
      ESTRAIN(1)=0.5D0*(DOT_PRODUCT(G(:,1),G(:,1))-
     &     DOT_PRODUCT(G0(:,1),G0(:,1)))
      ESTRAIN(2)=0.5D0*(DOT_PRODUCT(G(:,2),G(:,2))-
     &     DOT_PRODUCT(G0(:,2),G0(:,2)))
      ESTRAIN(3)=0.5D0*(DOT_PRODUCT(G(:,3),G(:,3))-
     &     DOT_PRODUCT(G0(:,3),G0(:,3)))
      ESTRAIN(4)=0.5D0*(DOT_PRODUCT(G(:,1),G(:,2))-
     &     DOT_PRODUCT(G0(:,1),G0(:,2)))
      ESTRAIN(5)=0.5D0*(DOT_PRODUCT(G(:,1),G(:,3))-
     &     DOT_PRODUCT(G0(:,1),G0(:,3)))
      ESTRAIN(6)=0.5D0*(DOT_PRODUCT(G(:,2),G(:,3))-
     &     DOT_PRODUCT(G0(:,2),G0(:,3)))
      BMAT=0.D0
      DO IDOF=1,24
        NODE=(IDOF-1)/6+1
        DIR=MOD(IDOF-1,6)+1
        DG=0.D0
        IF(DIR.LE.3) THEN
          UNIT=0.D0
          UNIT(DIR)=1.D0
          DG(:,1)=DNR(NODE)*UNIT
          DG(:,2)=DNS(NODE)*UNIT
        ELSE
          K=DIR-3
          DG(:,1)=DNR(NODE)*Z*DV(:,K,NODE)
          DG(:,2)=DNS(NODE)*Z*DV(:,K,NODE)
          DG(:,3)=HZ*N(NODE)*DV(:,K,NODE)
        ENDIF
        BMAT(1,IDOF)=DOT_PRODUCT(G(:,1),DG(:,1))
        BMAT(2,IDOF)=DOT_PRODUCT(G(:,2),DG(:,2))
        BMAT(3,IDOF)=DOT_PRODUCT(G(:,3),DG(:,3))
        BMAT(4,IDOF)=0.5D0*(DOT_PRODUCT(G(:,1),DG(:,2))+
     &       DOT_PRODUCT(G(:,2),DG(:,1)))
        BMAT(5,IDOF)=0.5D0*(DOT_PRODUCT(G(:,1),DG(:,3))+
     &       DOT_PRODUCT(G(:,3),DG(:,1)))
        BMAT(6,IDOF)=0.5D0*(DOT_PRODUCT(G(:,2),DG(:,3))+
     &       DOT_PRODUCT(G(:,3),DG(:,2)))
      ENDDO
      RETURN
      END
      SUBROUTINE mitc4p_kg(Xg,STRES,H,KG)
C     Initial-stress stiffness for a four-node MITC4+ shell.  The stress
C     samples are the four in-plane Gauss points on each shell surface.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3),STRES(6,8),H
      REAL*8, INTENT(OUT) :: KG(24,24)
      REAL*8 :: X(4,3),tm(3,3),tmg(24,24),xc(3),kl(24,24)
      REAL*8 :: N(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      REAL*8 :: detJm,detinvJm,dx(4),dy(4),gp(2),r,s,z
      REAL*8 :: G(2,3,24),sigg(3,3),sigl(3,3),sig(2,2)
      REAL*8 :: weight,value,fac
      INTEGER :: i,j,k,node,p,q,ip,iside
      xc=0.d0
      DO i=1,4
        xc=xc+0.25d0*Xg(i,:)
      ENDDO
      CALL mitc4p_csys(Xg,tm,tmg)
      DO i=1,4
        X(i,:)=MATMUL(tm,Xg(i,:)-xc)
      ENDDO
      gp(1)=-1.d0/DSQRT(3.d0)
      gp(2)= 1.d0/DSQRT(3.d0)
      kl=0.d0
      DO j=1,2
        DO i=1,2
          ip=i+2*(j-1)
          r=gp(i)
          s=gp(j)
          CALL mitc4p_parent(r,s,X,N,dNr,dNs,Jm,invJm,
     &         detJm,detinvJm,dx,dy)
          weight=ABS(detJm)
          DO iside=1,2
            z=-0.5d0*H
            IF(iside.eq.2) z=0.5d0*H
            k=2*(ip-1)+iside
            sigg=0.d0
            sigg(1,1)=STRES(1,k)
            sigg(2,2)=STRES(2,k)
            sigg(3,3)=STRES(3,k)
            sigg(1,2)=STRES(4,k)
            sigg(2,1)=STRES(4,k)
            sigg(1,3)=STRES(5,k)
            sigg(3,1)=STRES(5,k)
            sigg(2,3)=STRES(6,k)
            sigg(3,2)=STRES(6,k)
            sigl=MATMUL(tm,MATMUL(sigg,TRANSPOSE(tm)))
            sig(1,1)=sigl(1,1)
            sig(2,2)=sigl(2,2)
            sig(1,2)=sigl(1,2)
            sig(2,1)=sigl(2,1)
            G=0.d0
            DO node=1,4
              p=6*(node-1)
              G(1,1,p+1)=dx(node)
              G(2,1,p+1)=dy(node)
              G(1,2,p+2)=dx(node)
              G(2,2,p+2)=dy(node)
              G(1,3,p+3)=dx(node)
              G(2,3,p+3)=dy(node)
              G(1,2,p+4)=-z*dx(node)
              G(2,2,p+4)=-z*dy(node)
              G(1,1,p+5)= z*dx(node)
              G(2,1,p+5)= z*dy(node)
            ENDDO
            fac=weight*H*0.5d0
            DO p=1,24
              DO q=1,24
                value=0.d0
                DO node=1,3
                  value=value+sig(1,1)*G(1,node,p)*G(1,node,q)
     &                 +sig(2,2)*G(2,node,p)*G(2,node,q)
     &                 +sig(1,2)*(G(1,node,p)*G(2,node,q)+
     &                 G(2,node,p)*G(1,node,q))
                ENDDO
                kl(p,q)=kl(p,q)-fac*value
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      KG=MATMUL(TRANSPOSE(tmg),MATMUL(kl,tmg))
      RETURN
      END
      SUBROUTINE mitc4p_kg_nodal(Xg,STRES,HN,KG)
C     Initial-stress stiffness for a four-node MITC4+ shell.  The stress
C     samples are the four in-plane Gauss points on each shell surface.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3),STRES(6,8),HN(4)
      REAL*8, INTENT(OUT) :: KG(24,24)
      REAL*8 :: X(4,3),tm(3,3),tmg(24,24),xc(3),kl(24,24)
      REAL*8 :: N(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      REAL*8 :: detJm,detinvJm,dx(4),dy(4),gp(2),r,s,z,h
      REAL*8 :: G(2,3,24),sigg(3,3),sigl(3,3),sig(2,2)
      REAL*8 :: weight,value,fac
      INTEGER :: i,j,k,node,p,q,ip,iside
      xc=0.d0
      DO i=1,4
        xc=xc+0.25d0*Xg(i,:)
      ENDDO
      CALL mitc4p_csys(Xg,tm,tmg)
      DO i=1,4
        X(i,:)=MATMUL(tm,Xg(i,:)-xc)
      ENDDO
      gp(1)=-1.d0/DSQRT(3.d0)
      gp(2)= 1.d0/DSQRT(3.d0)
      kl=0.d0
      DO j=1,2
        DO i=1,2
          ip=i+2*(j-1)
          r=gp(i)
          s=gp(j)
          CALL mitc4p_parent(r,s,X,N,dNr,dNs,Jm,invJm,
     &         detJm,detinvJm,dx,dy)
          CALL mitc4p_thickness(r,s,HN,h)
          IF(h.LE.0.d0) THEN
            WRITE(*,*) '*ERROR in mitc4p_kg_nodal: nonpositive'
            WRITE(*,*) '       interpolated thickness'
            CALL EXIT(201)
          ENDIF
          weight=ABS(detJm)
          DO iside=1,2
            z=-0.5d0*h
            IF(iside.eq.2) z=0.5d0*h
            k=2*(ip-1)+iside
            sigg=0.d0
            sigg(1,1)=STRES(1,k)
            sigg(2,2)=STRES(2,k)
            sigg(3,3)=STRES(3,k)
            sigg(1,2)=STRES(4,k)
            sigg(2,1)=STRES(4,k)
            sigg(1,3)=STRES(5,k)
            sigg(3,1)=STRES(5,k)
            sigg(2,3)=STRES(6,k)
            sigg(3,2)=STRES(6,k)
            sigl=MATMUL(tm,MATMUL(sigg,TRANSPOSE(tm)))
            sig(1,1)=sigl(1,1)
            sig(2,2)=sigl(2,2)
            sig(1,2)=sigl(1,2)
            sig(2,1)=sigl(2,1)
            G=0.d0
            DO node=1,4
              p=6*(node-1)
              G(1,1,p+1)=dx(node)
              G(2,1,p+1)=dy(node)
              G(1,2,p+2)=dx(node)
              G(2,2,p+2)=dy(node)
              G(1,3,p+3)=dx(node)
              G(2,3,p+3)=dy(node)
              G(1,2,p+4)=-z*dx(node)
              G(2,2,p+4)=-z*dy(node)
              G(1,1,p+5)= z*dx(node)
              G(2,1,p+5)= z*dy(node)
            ENDDO
            fac=weight*h*0.5d0
            DO p=1,24
              DO q=1,24
                value=0.d0
                DO node=1,3
                  value=value+sig(1,1)*G(1,node,p)*G(1,node,q)
     &                 +sig(2,2)*G(2,node,p)*G(2,node,q)
     &                 +sig(1,2)*(G(1,node,p)*G(2,node,q)+
     &                 G(2,node,p)*G(1,node,q))
                ENDDO
                kl(p,q)=kl(p,q)-fac*value
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      KG=MATMUL(TRANSPOSE(tmg),MATMUL(kl,tmg))
      RETURN
      END
      SUBROUTINE mitc4p_mglobal(Xg,Rho,H,Mg)
C     Consistent translational and in-plane rotary shell mass matrix.
C     The drilling rotation has no independent rotary inertia.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3),Rho,H
      REAL*8, INTENT(OUT) :: Mg(24,24)
      REAL*8 :: X(4,3),xc(3),tm(3,3),tmg(24,24),Ml(24,24)
      REAL*8 :: N(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      REAL*8 :: detJm,detinvJm,dx(4),dy(4),gp(2),r,s,weight
      REAL*8 :: mtrans,mrot
      INTEGER :: i,j,k,l,ii
      xc=0.d0
      DO i=1,4
        xc=xc+0.25d0*Xg(i,:)
      ENDDO
      CALL mitc4p_csys(Xg,tm,tmg)
      DO i=1,4
        X(i,:)=MATMUL(tm,Xg(i,:)-xc)
      ENDDO
      Ml=0.d0
      gp(1)=-1.d0/dsqrt(3.d0)
      gp(2)= 1.d0/dsqrt(3.d0)
      mtrans=Rho*H
      mrot=Rho*H**3/12.d0
      DO j=1,2
        DO i=1,2
          r=gp(i)
          s=gp(j)
          CALL mitc4p_parent(r,s,X,N,dNr,dNs,Jm,invJm,
     &         detJm,detinvJm,dx,dy)
          weight=detJm
          DO k=1,4
            DO l=1,4
              DO ii=1,3
                Ml(6*(k-1)+ii,6*(l-1)+ii)=
     &              Ml(6*(k-1)+ii,6*(l-1)+ii)+
     &              mtrans*N(k)*N(l)*weight
              ENDDO
              DO ii=4,5
                Ml(6*(k-1)+ii,6*(l-1)+ii)=
     &              Ml(6*(k-1)+ii,6*(l-1)+ii)+
     &              mrot*N(k)*N(l)*weight
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      Mg=MATMUL(TRANSPOSE(tmg),MATMUL(Ml,tmg))
      RETURN
      END
      SUBROUTINE mitc4p_offset_matrix(Xg,H,Offset,Aoff)
C     Map reference-surface shell DOFs to midsurface DOFs. The offset uses
C     the element normal, which is also the director at all four nodes, so
C     the midsurface is a translated copy and the element may be warped.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3),H,Offset
      REAL*8, INTENT(OUT) :: Aoff(24,24)
      REAL*8 :: tm(3,3),tmg(24,24),normal(3),d(3)
      INTEGER :: i,j,k,base
      Aoff=0.d0
      DO i=1,24
        Aoff(i,i)=1.d0
      ENDDO
      IF(Offset.EQ.0.d0) RETURN
      CALL mitc4p_csys(Xg,tm,tmg)
      normal=tm(3,:)
      d=-Offset*H*normal
      DO i=1,4
        base=6*(i-1)
C       u_mid = u_ref + theta cross d.
        Aoff(base+1,base+5)= d(3)
        Aoff(base+1,base+6)=-d(2)
        Aoff(base+2,base+4)=-d(3)
        Aoff(base+2,base+6)= d(1)
        Aoff(base+3,base+4)= d(2)
        Aoff(base+3,base+5)=-d(1)
      ENDDO
      RETURN
      END
      SUBROUTINE mitc4p_offset_matrix_nodal(Xg,HN,Offset,Aoff)
C     Map reference-surface shell DOFs to midsurface DOFs. The offset uses
C     the element normal, which is also the director at all four nodes, so
C     the midsurface is a translated copy and the element may be warped.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3),HN(4),Offset
      REAL*8, INTENT(OUT) :: Aoff(24,24)
      REAL*8 :: tm(3,3),tmg(24,24),normal(3),d(3)
      INTEGER :: i,j,k,base
      Aoff=0.d0
      DO i=1,24
        Aoff(i,i)=1.d0
      ENDDO
      IF(Offset.EQ.0.d0) RETURN
      CALL mitc4p_csys(Xg,tm,tmg)
      normal=tm(3,:)
      DO i=1,4
        IF(HN(i).LE.0.d0) THEN
          WRITE(*,*) '*ERROR in mitc4p_offset_matrix_nodal'
          CALL EXIT(201)
        ENDIF
        d=-Offset*HN(i)*normal
        base=6*(i-1)
C       u_mid = u_ref + theta cross d.
        Aoff(base+1,base+5)= d(3)
        Aoff(base+1,base+6)=-d(2)
        Aoff(base+2,base+4)=-d(3)
        Aoff(base+2,base+6)= d(1)
        Aoff(base+3,base+4)= d(2)
        Aoff(base+3,base+5)=-d(1)
      ENDDO
      RETURN
      END
      SUBROUTINE mitc4p_offset_state(XG,HN,OFFSET,UL,UMID,T)
C     Finite-rotation offset map for NLGEOM. The offset vector D of a node
C     rotates with the shell normal: u_mid=u_ref+R(theta)*D-D. T is the
C     derivative of UMID with respect to the additive DOFs UL; at zero
C     rotation it equals mitc4p_offset_matrix_nodal.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),HN(4),OFFSET,UL(24)
      REAL*8, INTENT(OUT) :: UMID(24),T(24,24)
      REAL*8 :: TM(3,3),TMG(24,24),D(3),V(3)
      INTEGER :: I,B
      CALL mitc4p_offset_matrix_nodal(XG,HN,OFFSET,T)
      UMID=UL
      IF(OFFSET.EQ.0.D0) RETURN
      CALL mitc4p_csys(XG,TM,TMG)
      DO I=1,4
        B=6*(I-1)
        D=-OFFSET*HN(I)*TM(3,:)
        CALL mitc4p_director_state(D,UL(B+4),V,T(B+1:B+3,B+4:B+6))
        UMID(B+1:B+3)=UL(B+1:B+3)+(V-D)
      ENDDO
      RETURN
      END
      SUBROUTINE mitc4p_offset_tangent(XG,HN,OFFSET,UL,FMID,T,K)
C     Map a midsurface tangent to reference DOFs: T^T*K*T plus the second
C     derivative of the offset map weighted by the midsurface forces.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),HN(4),OFFSET,UL(24),FMID(24)
      REAL*8, INTENT(IN) :: T(24,24)
      REAL*8, INTENT(INOUT) :: K(24,24)
      REAL*8 :: TM(3,3),TMG(24,24),D(3),HV(3,3,3)
      INTEGER :: I,L,M,B
      IF(OFFSET.EQ.0.D0) RETURN
      K=MATMUL(TRANSPOSE(T),MATMUL(K,T))
      CALL mitc4p_csys(XG,TM,TMG)
      DO I=1,4
        B=6*(I-1)
        D=-OFFSET*HN(I)*TM(3,:)
        CALL mitc4p_director_hessian(D,UL(B+4),HV)
        DO M=1,3
          DO L=1,3
            K(B+3+L,B+3+M)=K(B+3+L,B+3+M)+
     &           DOT_PRODUCT(FMID(B+1:B+3),HV(:,L,M))
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END
      SUBROUTINE mitc4p_offset_transform(Xg,H,Offset,K)
C     Transform a midsurface matrix to the shell reference-surface DOFs.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3),H,Offset
      REAL*8, INTENT(INOUT) :: K(24,24)
      REAL*8 :: Aoff(24,24)
      CALL mitc4p_offset_matrix(Xg,H,Offset,Aoff)
      K=MATMUL(TRANSPOSE(Aoff),MATMUL(K,Aoff))
      RETURN
      END
      SUBROUTINE mitc4p_offset_transform_nodal(Xg,HN,Offset,K)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3),HN(4),Offset
      REAL*8, INTENT(INOUT) :: K(24,24)
      REAL*8 :: Aoff(24,24)
      CALL mitc4p_offset_matrix_nodal(Xg,HN,Offset,Aoff)
      K=MATMUL(TRANSPOSE(Aoff),MATMUL(K,Aoff))
      RETURN
      END
      SUBROUTINE mitc4p_coriolis(Xg,Rho,H,Omx,Axis,Offset,C)
C     Consistent translational Coriolis matrix for a rotating shell.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3),Rho,H,Omx,Axis(3),Offset
      REAL*8, INTENT(INOUT) :: C(24,24)
      REAL*8 :: X(4,3),xc(3),tm(3,3),tmg(24,24),N(4)
      REAL*8 :: dNr(4),dNs(4),Jm(2,2),invJm(2,2),detJm
      REAL*8 :: detinvJm,dx(4),dy(4),gp(2),r,s,weight,factor
      REAL*8 :: spin(3,3)
      INTEGER :: i,j,k,l,ii,jj
      xc=0.d0
      DO i=1,4
        xc=xc+0.25d0*Xg(i,:)
      ENDDO
      CALL mitc4p_csys(Xg,tm,tmg)
      DO i=1,4
        X(i,:)=MATMUL(tm,Xg(i,:)-xc)
      ENDDO
      spin(1,1)=0.d0
      spin(1,2)=-Axis(3)
      spin(1,3)= Axis(2)
      spin(2,1)= Axis(3)
      spin(2,2)=0.d0
      spin(2,3)=-Axis(1)
      spin(3,1)=-Axis(2)
      spin(3,2)= Axis(1)
      spin(3,3)=0.d0
      gp(1)=-1.d0/DSQRT(3.d0)
      gp(2)= 1.d0/DSQRT(3.d0)
      DO j=1,2
        DO i=1,2
          r=gp(i)
          s=gp(j)
          CALL mitc4p_parent(r,s,X,N,dNr,dNs,Jm,invJm,
     &         detJm,detinvJm,dx,dy)
          weight=ABS(detJm)
          factor=2.d0*Rho*H*DSQRT(Omx)*weight
          DO k=1,4
            DO l=1,4
              DO ii=1,3
                DO jj=1,3
                  C(6*(k-1)+ii,6*(l-1)+jj)=
     &                 C(6*(k-1)+ii,6*(l-1)+jj)+
     &                 factor*N(k)*N(l)*spin(ii,jj)
                ENDDO
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      CALL mitc4p_offset_transform(Xg,H,Offset,C)
      RETURN
      END
      SUBROUTINE mitc4p_coriolis_nodal(Xg,Rho,HN,Omx,Axis,Offset,C)
C     Consistent translational Coriolis matrix for a rotating shell.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3),Rho,HN(4),Omx,Axis(3),Offset
      REAL*8, INTENT(INOUT) :: C(24,24)
      REAL*8 :: X(4,3),xc(3),tm(3,3),tmg(24,24),N(4)
      REAL*8 :: dNr(4),dNs(4),Jm(2,2),invJm(2,2),detJm
      REAL*8 :: detinvJm,dx(4),dy(4),gp(2),r,s,weight,factor
      REAL*8 :: spin(3,3),h,Aoff(24,24)
      INTEGER :: i,j,k,l,ii,jj
      xc=0.d0
      DO i=1,4
        xc=xc+0.25d0*Xg(i,:)
      ENDDO
      CALL mitc4p_csys(Xg,tm,tmg)
      DO i=1,4
        X(i,:)=MATMUL(tm,Xg(i,:)-xc)
      ENDDO
      spin(1,1)=0.d0
      spin(1,2)=-Axis(3)
      spin(1,3)= Axis(2)
      spin(2,1)= Axis(3)
      spin(2,2)=0.d0
      spin(2,3)=-Axis(1)
      spin(3,1)=-Axis(2)
      spin(3,2)= Axis(1)
      spin(3,3)=0.d0
      gp(1)=-1.d0/DSQRT(3.d0)
      gp(2)= 1.d0/DSQRT(3.d0)
      DO j=1,2
        DO i=1,2
          r=gp(i)
          s=gp(j)
          CALL mitc4p_parent(r,s,X,N,dNr,dNs,Jm,invJm,
     &         detJm,detinvJm,dx,dy)
          weight=ABS(detJm)
          CALL mitc4p_thickness(r,s,HN,h)
          IF(h.LE.0.d0) CALL EXIT(201)
          factor=2.d0*Rho*h*DSQRT(Omx)*weight
          DO k=1,4
            DO l=1,4
              DO ii=1,3
                DO jj=1,3
                  C(6*(k-1)+ii,6*(l-1)+jj)=
     &                 C(6*(k-1)+ii,6*(l-1)+jj)+
     &                 factor*N(k)*N(l)*spin(ii,jj)
                ENDDO
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      CALL mitc4p_offset_matrix_nodal(Xg,HN,Offset,Aoff)
      C=MATMUL(TRANSPOSE(Aoff),MATMUL(C,Aoff))
      RETURN
      END
      SUBROUTINE mitc4p_kglobal_nodal(Xg,HN,E,NU,Kg)
C     Isotropic form of mitc4p_kglobal_nodal_mat.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3),HN(4),E,NU
      REAL*8, INTENT(OUT) :: Kg(24,24)
      REAL*8 :: SEC(49),GD,DF(5,5,3),RZF(3,3)
      CALL mitc_iso_section(E,NU,SEC,GD,DF,RZF)
      CALL mitc4p_kglobal_nodal_mat(Xg,HN,SEC,GD,Kg)
      RETURN
      END
      SUBROUTINE mitc4p_kglobal_nodal_mat(Xg,HN,SEC,GD,Kg)
C     Linear stiffness: tangent of the total-Lagrangian MITC4+ response at
C     zero displacement, plus the drilling stabilization.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3),HN(4),SEC(49),GD
      REAL*8, INTENT(OUT) :: Kg(24,24)
      REAL*8 :: CM(28,28),ZU(3,4),F(24),Kd(24,24),energy,gamma
      ZU=0.D0
      CALL mitc4p_tl_metric_prepare_mat(Xg,HN,SEC,CM)
      CALL mitc4p_tl_metric_eval(CM,Xg,ZU,ZU,1,energy,F,Kg)
      CALL mitc4p_drill_gamma(Xg,HN,GD,gamma)
      CALL mitc4p_kdrill(Xg,gamma,Kd)
      Kg=Kg+Kd
      RETURN
      END
      SUBROUTINE mitc4p_recover(Xg,D,UL,H,ST,EP)
C     Constant-thickness form of mitc4p_recover_nodal.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3),D(3,3),UL(24),H
      REAL*8, INTENT(OUT) :: ST(6,8),EP(6,8)
      REAL*8 :: HN(4)
      HN=H
      CALL mitc4p_recover_nodal(Xg,D,UL,HN,ST,EP)
      RETURN
      END
      SUBROUTINE mitc4p_recover_nodal(XG,D,UL,HN,ST,EP)
C     Linear section recovery; D is the isotropic plane-stress matrix and
C     UL the global nodal displacements.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),D(3,3),UL(24),HN(4)
      REAL*8, INTENT(OUT) :: ST(6,8),EP(6,8)
      REAL*8 :: DU(3,4),ROT(3,4),E,NU
      INTEGER :: I
      NU=D(1,2)/D(1,1)
      E=D(1,1)*(1.D0-NU*NU)
      DO I=1,4
        DU(:,I)=UL(6*I-5:6*I-3)
        ROT(:,I)=UL(6*I-2:6*I)
      ENDDO
      CALL mitc4p_recover_field(XG,DU,ROT,HN,E,NU,0,ST,EP)
      RETURN
      END
      SUBROUTINE mitc4p_csys(Xg,tm,tmg)
C     Quadrilateral coordinate system and six-DOF nodal transform.
C     Same interface and row convention as the US3 us3_csys routine.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3)
      REAL*8, INTENT(OUT) :: tm(3,3),tmg(24,24)
      REAL*8 :: gr(3),gs(3),n(3),e1(3),e2(3),nr,n1
      INTEGER :: i,j,a,b,io,il,ig
      INTEGER :: element,orientation
      COMMON /mitc4p_error_context/ element,orientation
!$OMP THREADPRIVATE(/mitc4p_error_context/)
      gr=0.25d0*(-Xg(1,:)+Xg(2,:)+Xg(3,:)-Xg(4,:))
      gs=0.25d0*(-Xg(1,:)-Xg(2,:)+Xg(3,:)+Xg(4,:))
      n(1)=gr(2)*gs(3)-gr(3)*gs(2)
      n(2)=gr(3)*gs(1)-gr(1)*gs(3)
      n(3)=gr(1)*gs(2)-gr(2)*gs(1)
      n1=SQRT(DOT_PRODUCT(gr,gr))
      nr=SQRT(DOT_PRODUCT(n,n))
      IF(n1.LE.1.d-14.OR.nr.LE.1.d-14) THEN
        WRITE(*,*) '*ERROR in mitc4p_csys: degenerate element frame'
        IF(element.GT.0) THEN
          WRITE(*,*) '  degenerate element:',element
          IF(orientation.GE.0) THEN
            WRITE(*,*) '  orientation index:',orientation
          ENDIF
        ELSE
          WRITE(*,*) '  element/orientation context unavailable'
        ENDIF
        CALL EXIT(201)
      ENDIF
      e1=gr/n1
      n=n/nr
      e2(1)=n(2)*e1(3)-n(3)*e1(2)
      e2(2)=n(3)*e1(1)-n(1)*e1(3)
      e2(3)=n(1)*e1(2)-n(2)*e1(1)
      tm(1,:)=e1
      tm(2,:)=e2
      tm(3,:)=n
      tmg=0.d0
      DO i=1,4
        DO io=0,3,3
          DO a=1,3
            il=6*(i-1)+io+a
            DO b=1,3
              ig=6*(i-1)+io+b
              tmg(il,ig)=tm(a,b)
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_set_context(element_in,orientation_in)
      IMPLICIT NONE
      INTEGER, INTENT(IN) :: element_in,orientation_in
      INTEGER :: element,orientation
      COMMON /mitc4p_error_context/ element,orientation
!$OMP THREADPRIVATE(/mitc4p_error_context/)
      element=element_in
      orientation=orientation_in
      RETURN
      END

      BLOCK DATA mitc4p_error_context_init
      IMPLICIT NONE
      INTEGER :: element,orientation
      COMMON /mitc4p_error_context/ element,orientation
!$OMP THREADPRIVATE(/mitc4p_error_context/)
      DATA element,orientation /0,0/
      END
      SUBROUTINE mitc4p_drill_gamma(XG,HN,G,GAMMA)
C     Drilling coefficient G*h*min(1,h**2/A). The membrane value G*h
C     over-constrains the nodal rotations of thin shells whose elements
C     are not coplanar, because bending rotations then have components
C     about the neighbouring normals. Scaling with h**2/A keeps the
C     stabilization comparable with the bending stiffness.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),HN(4),G
      REAL*8, INTENT(OUT) :: GAMMA
      REAL*8 :: V1(3),V2(3),VN(3),H,AREA
      H=0.25D0*SUM(HN)
      V1=0.5D0*(XG(3,:)-XG(1,:))
      V2=XG(4,:)-XG(2,:)
      CALL mitc4p_cross(V1,V2,VN)
      AREA=SQRT(DOT_PRODUCT(VN,VN))
      GAMMA=G*H*MIN(1.D0,H*H/MAX(AREA,1.D-300))
      RETURN
      END
      SUBROUTINE mitc4p_kdrill(X,gamma,Kd)
C     Linear drilling stiffness: exact Hessian of
C     mitc4p_tl_drilling_energy at zero displacement, in the axes of X.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3),gamma
      REAL*8, INTENT(OUT) :: Kd(24,24)
      REAL*8 :: gr(3),gs(3),gn(3),dr(3),ds(3),w(3),b(24),bi(24)
      REAL*8 :: xi(4),et(4),da
      INTEGER :: i,j,k
      IF(gamma.LT.0.d0) THEN
        WRITE(*,*) '*ERROR in mitc4p_kdrill: negative coefficient'
        CALL EXIT(201)
      ENDIF
      xi=(/-0.25d0,0.25d0,0.25d0,-0.25d0/)
      et=(/-0.25d0,-0.25d0,0.25d0,0.25d0/)
      gr=MATMUL(xi,X)
      gs=MATMUL(et,X)
      CALL mitc4p_cross(gr,gs,gn)
      da=SQRT(DOT_PRODUCT(gn,gn))
      IF(da.LE.1.d-28) THEN
        WRITE(*,*) '*ERROR in mitc4p_kdrill: degenerate surface'
        CALL EXIT(201)
      ENDIF
C     Mean spin 0.5*n.curl(u)=0.5*((n x g^r).u_r+(n x g^s).u_s) with
C     n x g^r = gs/da and n x g^s = -gr/da.
      dr=gs/da
      ds=-gr/da
      gn=gn/da
      b=0.d0
      DO i=1,4
        w=0.5d0*(xi(i)*dr+et(i)*ds)
        b(6*i-5:6*i-3)=-w
      ENDDO
      Kd=0.d0
      DO i=1,4
        bi=b
        bi(6*i-2:6*i)=bi(6*i-2:6*i)+gn
        DO k=1,24
          DO j=1,24
            Kd(j,k)=Kd(j,k)+gamma*da*bi(j)*bi(k)
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END
      SUBROUTINE mitc4p_parent(r,s,x,N,dNr,dNs,Jm,invJm,detJm,
     &     detinvJm,dx,dy)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: r,s,x(4,3)
      REAL*8, INTENT(OUT) :: N(4),dNr(4),dNs(4),Jm(2,2)
      REAL*8, INTENT(OUT) :: invJm(2,2),detJm,detinvJm,dx(4),dy(4)
      INTEGER :: i
      N(1)=0.25d0*(1.d0-r)*(1.d0-s)
      N(2)=0.25d0*(1.d0+r)*(1.d0-s)
      N(3)=0.25d0*(1.d0+r)*(1.d0+s)
      N(4)=0.25d0*(1.d0-r)*(1.d0+s)
      dNr(1)=-0.25d0*(1.d0-s)
      dNr(2)= 0.25d0*(1.d0-s)
      dNr(3)= 0.25d0*(1.d0+s)
      dNr(4)=-0.25d0*(1.d0+s)
      dNs(1)=-0.25d0*(1.d0-r)
      dNs(2)=-0.25d0*(1.d0+r)
      dNs(3)= 0.25d0*(1.d0+r)
      dNs(4)= 0.25d0*(1.d0-r)
      Jm=0.d0
      DO i=1,4
        Jm(1,1)=Jm(1,1)+dNr(i)*x(i,1)
        Jm(1,2)=Jm(1,2)+dNr(i)*x(i,2)
        Jm(2,1)=Jm(2,1)+dNs(i)*x(i,1)
        Jm(2,2)=Jm(2,2)+dNs(i)*x(i,2)
      ENDDO
      detJm=Jm(1,1)*Jm(2,2)-Jm(1,2)*Jm(2,1)
      IF(detJm.LE.0.d0) THEN
        WRITE(*,*) '*ERROR in mitc4p_parent: nonpositive Jacobian'
        CALL EXIT(201)
      ENDIF
      detinvJm=1.d0/detJm
      invJm(1,1)= Jm(2,2)*detinvJm
      invJm(1,2)=-Jm(1,2)*detinvJm
      invJm(2,1)=-Jm(2,1)*detinvJm
      invJm(2,2)= Jm(1,1)*detinvJm
      DO i=1,4
        dx(i)=invJm(1,1)*dNr(i)+invJm(1,2)*dNs(i)
        dy(i)=invJm(2,1)*dNr(i)+invJm(2,2)*dNs(i)
      ENDDO
      RETURN
      END
      SUBROUTINE mitc4p_follower_pressure(X,P,F,K)
C     Consistent follower pressure and tangent on the current S4 surface.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3),P
      REAL*8, INTENT(OUT) :: F(24),K(24,24)
      REAL*8 :: Q(2),R,S,N(4),DR(4),DS(4),XR(3),XS(3),AV(3)
      REAL*8 :: E(3),DAV(3),D1(3),D2(3),WT
      INTEGER :: IQ,JQ,A,I,C,D,ROW,COL
      Q=(/-1.D0/SQRT(3.D0),1.D0/SQRT(3.D0)/)
      F=0.D0
      K=0.D0
      DO JQ=1,2
        S=Q(JQ)
        DO IQ=1,2
          R=Q(IQ)
          N(1)=0.25D0*(1.D0-R)*(1.D0-S)
          N(2)=0.25D0*(1.D0+R)*(1.D0-S)
          N(3)=0.25D0*(1.D0+R)*(1.D0+S)
          N(4)=0.25D0*(1.D0-R)*(1.D0+S)
          DR(1)=-0.25D0*(1.D0-S)
          DR(2)= 0.25D0*(1.D0-S)
          DR(3)= 0.25D0*(1.D0+S)
          DR(4)=-0.25D0*(1.D0+S)
          DS(1)=-0.25D0*(1.D0-R)
          DS(2)=-0.25D0*(1.D0+R)
          DS(3)= 0.25D0*(1.D0+R)
          DS(4)= 0.25D0*(1.D0-R)
          XR=0.D0
          XS=0.D0
          DO A=1,4
            XR=XR+DR(A)*X(A,:)
            XS=XS+DS(A)*X(A,:)
          ENDDO
          CALL mitc4p_cross(XR,XS,AV)
          WT=1.D0
          DO I=1,4
            ROW=6*(I-1)
            F(ROW+1:ROW+3)=F(ROW+1:ROW+3)+P*N(I)*AV*WT
            DO A=1,4
              DO D=1,3
                E=0.D0
                E(D)=1.D0
                CALL mitc4p_cross(E,XS,D1)
                CALL mitc4p_cross(XR,E,D2)
                DAV=DR(A)*D1+DS(A)*D2
                COL=6*(A-1)+D
                K(ROW+1:ROW+3,COL)=K(ROW+1:ROW+3,COL)+
     &               P*N(I)*DAV*WT
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END
      SUBROUTINE mitc4p_mglobal_nodal(Xg,Rho,HN,Mg)
C     One-layer form of mitc4p_mglobal_section.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3),Rho,HN(4)
      REAL*8, INTENT(OUT) :: Mg(24,24)
      CALL mitc4p_mglobal_section(Xg,Rho,1.d0,HN,Mg)
      RETURN
      END
      SUBROUTINE mitc4p_mglobal_section(Xg,Rho,Rrot,HN,Mg)
C     MITC4+ consistent mass with the paper's bilinear local thickness,
C     about the centre of mass of the section; see mitc_section_mass.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3),Rho,Rrot,HN(4)
      REAL*8, INTENT(OUT) :: Mg(24,24)
      REAL*8 :: X(4,3),xc(3),tm(3,3),tmg(24,24),Ml(24,24)
      REAL*8 :: N(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      REAL*8 :: detJm,detinvJm,dx(4),dy(4),gp(2),r,s,weight,h
      REAL*8 :: mtrans,mrot
      INTEGER :: i,j,k,l,ii
      xc=0.d0
      DO i=1,4
        xc=xc+0.25d0*Xg(i,:)
      ENDDO
      CALL mitc4p_csys(Xg,tm,tmg)
      DO i=1,4
        X(i,:)=MATMUL(tm,Xg(i,:)-xc)
      ENDDO
      Ml=0.d0
      gp(1)=-1.d0/DSQRT(3.d0)
      gp(2)= 1.d0/DSQRT(3.d0)
      DO j=1,2
        DO i=1,2
          r=gp(i)
          s=gp(j)
          CALL mitc4p_parent(r,s,X,N,dNr,dNs,Jm,invJm,
     &         detJm,detinvJm,dx,dy)
          CALL mitc4p_thickness(r,s,HN,h)
          IF(h.LE.0.d0) THEN
            WRITE(*,*) '*ERROR in mitc4p_mglobal_nodal: nonpositive'
            WRITE(*,*) '       interpolated thickness'
            CALL EXIT(201)
          ENDIF
          weight=detJm
          mtrans=Rho*h
          mrot=Rrot*Rho*h**3/12.d0
          DO k=1,4
            DO l=1,4
              DO ii=1,3
                Ml(6*(k-1)+ii,6*(l-1)+ii)=
     &              Ml(6*(k-1)+ii,6*(l-1)+ii)+
     &              mtrans*N(k)*N(l)*weight
              ENDDO
              DO ii=4,5
                Ml(6*(k-1)+ii,6*(l-1)+ii)=
     &              Ml(6*(k-1)+ii,6*(l-1)+ii)+
     &              mrot*N(k)*N(l)*weight
              ENDDO
            ENDDO
          ENDDO
        ENDDO
      ENDDO
      Mg=MATMUL(TRANSPOSE(tmg),MATMUL(Ml,tmg))
      RETURN
      END

      SUBROUTINE mitc4p_cross(A,B,C)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: A(3),B(3)
      REAL*8, INTENT(OUT) :: C(3)
      C(1)=A(2)*B(3)-A(3)*B(2)
      C(2)=A(3)*B(1)-A(1)*B(3)
      C(3)=A(1)*B(2)-A(2)*B(1)
      RETURN
      END
