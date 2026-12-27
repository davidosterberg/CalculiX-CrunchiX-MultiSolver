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

      SUBROUTINE mitc4p_kmem(X,Dm,Ki)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3),Dm(3,3)
      REAL*8, INTENT(OUT) :: Ki(24,24)
      REAL*8 :: N(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      REAL*8 :: detJm,detinvJm,dx(4),dy(4),g(2),area(4)
      REAL*8 :: gamma(4),BA(3,24),BB(3,24),BC(3,24),BD(3,24)
      REAL*8 :: B0(3,24),Br(3,24),Bs(3,24),B(3,24),Bt(3,24)
      REAL*8 :: ri,si,tri_area3,gr(3),gs(3),gn(3),e1(3),e2(3)
      REAL*8 :: dualr(3),duals(3),normr,normn,detmetric
      REAL*8 :: a1,a2,b1,b2,weight
      INTEGER :: i,j,k
      ! MITC4+ membrane ties are formed from four flat triangular domains.
      ! CalculiX S4 order is rotated relative to the paper's node order:
      ! paper nodes (1,2,3,4) map to CalculiX nodes (3,4,1,2).
      area(1)=tri_area3(X(3,:),X(4,:),X(2,:))
      area(2)=tri_area3(X(4,:),X(1,:),X(2,:))
      area(3)=tri_area3(X(3,:),X(4,:),X(1,:))
      area(4)=tri_area3(X(3,:),X(1,:),X(2,:))
      IF((area(1)+area(2).LE.0.d0).OR.
     &   (area(3)+area(4).LE.0.d0)) THEN
        WRITE(*,*) '*ERROR in mitc4p_kmem: degenerate triangle area'
        CALL EXIT(201)
      ENDIF
      gamma(3)=area(1)/(6.d0*(area(1)+area(2)))+
     &         area(3)/(6.d0*(area(3)+area(4)))+
     &         area(4)/(6.d0*(area(3)+area(4)))
      gamma(4)=area(1)/(6.d0*(area(1)+area(2)))+
     &         area(2)/(6.d0*(area(1)+area(2)))+
     &         area(3)/(6.d0*(area(3)+area(4)))
      gamma(1)=area(2)/(6.d0*(area(1)+area(2)))+
     &         area(3)/(6.d0*(area(3)+area(4)))+
     &         area(4)/(6.d0*(area(3)+area(4)))
      gamma(2)=area(1)/(6.d0*(area(1)+area(2)))+
     &         area(2)/(6.d0*(area(1)+area(2)))+
     &         area(4)/(6.d0*(area(3)+area(4)))
      CALL mitc4p_tritie(X,gamma,3,4,0.d0, 1.d0,BA)
      CALL mitc4p_tritie(X,gamma,1,2,0.d0,-1.d0,BB)
      CALL mitc4p_tritie(X,gamma,2,3,1.d0, 0.d0,BC)
      CALL mitc4p_tritie(X,gamma,4,1,-1.d0,0.d0,BD)
      B0=0.25d0*(BA+BB+BC+BD)
      Br=0.5d0*(-BD+BC)
      Bs=0.5d0*(-BB+BA)
      Ki=0.d0
      g(1)=-1.d0/dsqrt(3.d0)
      g(2)= 1.d0/dsqrt(3.d0)
      DO j=1,2
        DO i=1,2
          ri=g(i)
          si=g(j)
          CALL mitc4p_parent(ri,si,X,N,dNr,dNs,Jm,invJm,
     &         detJm,detinvJm,dx,dy)
          B=B0+ri*Br+si*Bs
          gr=0.d0
          gs=0.d0
          DO k=1,4
            gr=gr+dNr(k)*X(k,:)
            gs=gs+dNs(k)*X(k,:)
          ENDDO
          gn(1)=gr(2)*gs(3)-gr(3)*gs(2)
          gn(2)=gr(3)*gs(1)-gr(1)*gs(3)
          gn(3)=gr(1)*gs(2)-gr(2)*gs(1)
          weight=SQRT(DOT_PRODUCT(gn,gn))
          normr=SQRT(DOT_PRODUCT(gr,gr))
          normn=SQRT(DOT_PRODUCT(gn,gn))
          IF(weight.LE.1.d-14.OR.normr.LE.1.d-14) THEN
            WRITE(*,*) '*ERROR in mitc4p_kmem: degenerate surface'
            CALL EXIT(201)
          ENDIF
          e1=gr/normr
          gn=gn/normn
          e2(1)=gn(2)*e1(3)-gn(3)*e1(2)
          e2(2)=gn(3)*e1(1)-gn(1)*e1(3)
          e2(3)=gn(1)*e1(2)-gn(2)*e1(1)
          detmetric=weight**2
          dualr=(DOT_PRODUCT(gs,gs)*gr-
     &         DOT_PRODUCT(gr,gs)*gs)/detmetric
          duals=(DOT_PRODUCT(gr,gr)*gs-
     &         DOT_PRODUCT(gr,gs)*gr)/detmetric
          a1=DOT_PRODUCT(e1,dualr)
          a2=DOT_PRODUCT(e1,duals)
          b1=DOT_PRODUCT(e2,dualr)
          b2=DOT_PRODUCT(e2,duals)
          Bt(1,:)=a1**2*B(1,:)+a2**2*B(2,:)+a1*a2*B(3,:)
          Bt(2,:)=b1**2*B(1,:)+b2**2*B(2,:)+b1*b2*B(3,:)
          Bt(3,:)=2.d0*a1*b1*B(1,:)+2.d0*a2*b2*B(2,:)+
     &         (a1*b2+a2*b1)*B(3,:)
          Ki=Ki+MATMUL(MATMUL(TRANSPOSE(Bt),Dm),Bt)*weight
        ENDDO
      ENDDO
      RETURN
      END
      SUBROUTINE mitc4p_kmem_nodal(X,HN,Q,Ki)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3),HN(4),Q(3,3)
      REAL*8, INTENT(OUT) :: Ki(24,24)
      REAL*8 :: N(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      REAL*8 :: detJm,detinvJm,dx(4),dy(4),g(2),area(4)
      REAL*8 :: gamma(4),BA(3,24),BB(3,24),BC(3,24),BD(3,24)
      REAL*8 :: B0(3,24),Br(3,24),Bs(3,24),B(3,24),Bt(3,24)
      REAL*8 :: ri,si,tri_area3,gr(3),gs(3),gn(3),e1(3),e2(3)
      REAL*8 :: dualr(3),duals(3),normr,normn,detmetric
      REAL*8 :: a1,a2,b1,b2,weight,H
      INTEGER :: i,j,k
      ! MITC4+ membrane ties are formed from four flat triangular domains.
      ! CalculiX S4 order is rotated relative to the paper's node order:
      ! paper nodes (1,2,3,4) map to CalculiX nodes (3,4,1,2).
      area(1)=tri_area3(X(3,:),X(4,:),X(2,:))
      area(2)=tri_area3(X(4,:),X(1,:),X(2,:))
      area(3)=tri_area3(X(3,:),X(4,:),X(1,:))
      area(4)=tri_area3(X(3,:),X(1,:),X(2,:))
      IF((area(1)+area(2).LE.0.d0).OR.
     &   (area(3)+area(4).LE.0.d0)) THEN
        WRITE(*,*) '*ERROR in mitc4p_kmem: degenerate triangle area'
        CALL EXIT(201)
      ENDIF
      gamma(3)=area(1)/(6.d0*(area(1)+area(2)))+
     &         area(3)/(6.d0*(area(3)+area(4)))+
     &         area(4)/(6.d0*(area(3)+area(4)))
      gamma(4)=area(1)/(6.d0*(area(1)+area(2)))+
     &         area(2)/(6.d0*(area(1)+area(2)))+
     &         area(3)/(6.d0*(area(3)+area(4)))
      gamma(1)=area(2)/(6.d0*(area(1)+area(2)))+
     &         area(3)/(6.d0*(area(3)+area(4)))+
     &         area(4)/(6.d0*(area(3)+area(4)))
      gamma(2)=area(1)/(6.d0*(area(1)+area(2)))+
     &         area(2)/(6.d0*(area(1)+area(2)))+
     &         area(4)/(6.d0*(area(3)+area(4)))
      CALL mitc4p_tritie(X,gamma,3,4,0.d0, 1.d0,BA)
      CALL mitc4p_tritie(X,gamma,1,2,0.d0,-1.d0,BB)
      CALL mitc4p_tritie(X,gamma,2,3,1.d0, 0.d0,BC)
      CALL mitc4p_tritie(X,gamma,4,1,-1.d0,0.d0,BD)
      B0=0.25d0*(BA+BB+BC+BD)
      Br=0.5d0*(-BD+BC)
      Bs=0.5d0*(-BB+BA)
      Ki=0.d0
      g(1)=-1.d0/dsqrt(3.d0)
      g(2)= 1.d0/dsqrt(3.d0)
      DO j=1,2
        DO i=1,2
          ri=g(i)
          si=g(j)
          CALL mitc4p_parent(ri,si,X,N,dNr,dNs,Jm,invJm,
     &         detJm,detinvJm,dx,dy)
          CALL mitc4p_thickness(ri,si,HN,H)
          IF(H.LE.0.d0) CALL EXIT(201)
          B=B0+ri*Br+si*Bs
          gr=0.d0
          gs=0.d0
          DO k=1,4
            gr=gr+dNr(k)*X(k,:)
            gs=gs+dNs(k)*X(k,:)
          ENDDO
          gn(1)=gr(2)*gs(3)-gr(3)*gs(2)
          gn(2)=gr(3)*gs(1)-gr(1)*gs(3)
          gn(3)=gr(1)*gs(2)-gr(2)*gs(1)
          weight=SQRT(DOT_PRODUCT(gn,gn))
          normr=SQRT(DOT_PRODUCT(gr,gr))
          normn=SQRT(DOT_PRODUCT(gn,gn))
          IF(weight.LE.1.d-14.OR.normr.LE.1.d-14) THEN
            WRITE(*,*) '*ERROR in mitc4p_kmem: degenerate surface'
            CALL EXIT(201)
          ENDIF
          e1=gr/normr
          gn=gn/normn
          e2(1)=gn(2)*e1(3)-gn(3)*e1(2)
          e2(2)=gn(3)*e1(1)-gn(1)*e1(3)
          e2(3)=gn(1)*e1(2)-gn(2)*e1(1)
          detmetric=weight**2
          dualr=(DOT_PRODUCT(gs,gs)*gr-
     &         DOT_PRODUCT(gr,gs)*gs)/detmetric
          duals=(DOT_PRODUCT(gr,gr)*gs-
     &         DOT_PRODUCT(gr,gs)*gr)/detmetric
          a1=DOT_PRODUCT(e1,dualr)
          a2=DOT_PRODUCT(e1,duals)
          b1=DOT_PRODUCT(e2,dualr)
          b2=DOT_PRODUCT(e2,duals)
          Bt(1,:)=a1**2*B(1,:)+a2**2*B(2,:)+a1*a2*B(3,:)
          Bt(2,:)=b1**2*B(1,:)+b2**2*B(2,:)+b1*b2*B(3,:)
          Bt(3,:)=2.d0*a1*b1*B(1,:)+2.d0*a2*b2*B(2,:)+
     &         (a1*b2+a2*b1)*B(3,:)
          Ki=Ki+MATMUL(MATMUL(TRANSPOSE(Bt),Q),Bt)*
     &         (H*weight)
        ENDDO
      ENDDO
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
C     Objective drilling energy from nodal spin relative to the polar
C     rotation of the deformed quadrilateral midsurface.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),GAMMA
      REAL*8, INTENT(OUT) :: ENERGY
      REAL*8 :: TM(3,3),TMG(24,24),XL(4,3),UL(3,4),RL(3,4)
      REAL*8 :: GR0(3),GS0(3),GR(3),GS(3),N0(3),NN(3)
      REAL*8 :: TREF(3,3),TCUR(3,3),RPOL(3,3),RNODE(3,3)
      REAL*8 :: DREL(3,3),PHI(3),V1(3),V2(3),AREA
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
      TCUR(:,1)=GR/SQRT(DOT_PRODUCT(GR,GR))
      TCUR(:,3)=NN
      TCUR(:,2)=(/NN(2)*TCUR(3,1)-NN(3)*TCUR(2,1),
     &     NN(3)*TCUR(1,1)-NN(1)*TCUR(3,1),
     &     NN(1)*TCUR(2,1)-NN(2)*TCUR(1,1)/)
      RPOL=MATMUL(TCUR,TRANSPOSE(TREF))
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
        ENERGY=ENERGY+0.125D0*GAMMA*AREA*PHI(3)*PHI(3)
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
C     Nonlinear S4 section recovery at the four Gauss points and both faces.
C     Stress/strain tensors are returned in global axes, as in recover().
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),H,E,NU
      REAL*8, INTENT(OUT) :: ST(6,8),EP(6,8)
      REAL*8 :: Q(2),TM(3,3),TMG(24,24),XL(4,3),N(4),DNR(4),DNS(4)
      REAL*8 :: JM(2,2),IJM(2,2),DJ,DIJ,DX(4),DY(4)
      REAL*8 :: GR(2),GSS(2),DUALR(2),DUALS(2),E1(2),E2(2)
      REAL*8 :: A1,A2,B1,B2,P(5,5),EST(6),BM(6,24),HS(6,24,24)
      REAL*8 :: SPT(5),FPT(24),KPT(24,24),ENPT,ECOV(5),ELOC(6)
      REAL*8 :: SL(3,3),EL(3,3),RLOC(3,3),SG(3,3),EG(3,3),DET
      REAL*8 :: E33
      INTEGER :: I,J,K,IP,ISIDE
      Q=(/-1.D0/SQRT(3.D0),1.D0/SQRT(3.D0)/)
      CALL mitc4p_csys(XG,TM,TMG)
      DO I=1,4
        XL(I,:)=MATMUL(TM,XG(I,:))
      ENDDO
      ST=0.D0
      EP=0.D0
      DO J=1,2
        DO I=1,2
          IP=I+2*(J-1)
          CALL mitc4p_parent(Q(I),Q(J),XL,N,DNR,DNS,JM,IJM,
     &         DJ,DIJ,DX,DY)
          GR=0.D0
          GSS=0.D0
          DO K=1,4
            GR=GR+DNR(K)*XL(K,1:2)
            GSS=GSS+DNS(K)*XL(K,1:2)
          ENDDO
          DET=GR(1)*GSS(2)-GR(2)*GSS(1)
C         Reciprocal tangents satisfy dual_i . g_j = delta_ij.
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
          P(4,4)=2.D0*A1/H
          P(4,5)=2.D0*A2/H
          P(5,4)=2.D0*B1/H
          P(5,5)=2.D0*B2/H
          RLOC(1,:)=E1(1)*TM(1,:)+E1(2)*TM(2,:)
          RLOC(2,:)=E2(1)*TM(1,:)+E2(2)*TM(2,:)
          RLOC(3,:)=TM(3,:)
          DO ISIDE=1,2
            CALL mitc4p_tl_assumed_current(XG,DU,ROT,H,Q(I),Q(J),
     &           DBLE(2*ISIDE-3),EST,BM)
            HS=0.D0
            CALL mitc4p_tl_point(XG,Q(I),Q(J),H,EST,BM,HS,E,NU,
     &           5.D0*E/(12.D0*(1.D0+NU)),ENPT,SPT,FPT,KPT)
            ECOV=(/EST(1),EST(2),2.D0*EST(4),
     &           2.D0*EST(5),2.D0*EST(6)/)
            ELOC=0.D0
            ELOC(1:5)=MATMUL(P,ECOV)
            E33=-NU*(ELOC(1)+ELOC(2))/(1.D0-NU)
            EL=0.D0
            EL(1,1)=ELOC(1)
            EL(2,2)=ELOC(2)
            EL(3,3)=E33
            EL(1,2)=0.5D0*ELOC(3)
            EL(2,1)=EL(1,2)
            EL(1,3)=0.5D0*ELOC(4)
            EL(3,1)=EL(1,3)
            EL(2,3)=0.5D0*ELOC(5)
            EL(3,2)=EL(2,3)
            SL=0.D0
            SL(1,1)=SPT(1)
            SL(2,2)=SPT(2)
            SL(1,2)=SPT(3)
            SL(2,1)=SPT(3)
            SL(1,3)=SPT(4)
            SL(3,1)=SPT(4)
            SL(2,3)=SPT(5)
            SL(3,2)=SPT(5)
            SG=MATMUL(TRANSPOSE(RLOC),MATMUL(SL,RLOC))
            EG=MATMUL(TRANSPOSE(RLOC),MATMUL(EL,RLOC))
            K=2*(IP-1)+ISIDE
            ST(:,K)=(/SG(1,1),SG(2,2),SG(3,3),SG(1,2),
     &           SG(1,3),SG(2,3)/)
            EP(:,K)=(/EG(1,1),EG(2,2),EG(3,3),EG(1,2),
     &           EG(1,3),EG(2,3)/)
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END

      SUBROUTINE mitc4p_recover_nl_nodal(XG,DU,ROT,HN,E,NU,ST,EP)
C     Nonlinear S4 section recovery at the four Gauss points and both faces.
C     Stress/strain tensors are returned in global axes, as in recover().
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),HN(4),E,NU
      REAL*8, INTENT(OUT) :: ST(6,8),EP(6,8)
      REAL*8 :: Q(2),TM(3,3),TMG(24,24),XL(4,3),N(4),DNR(4),DNS(4)
      REAL*8 :: JM(2,2),IJM(2,2),DJ,DIJ,DX(4),DY(4)
      REAL*8 :: GR(2),GSS(2),DUALR(2),DUALS(2),E1(2),E2(2)
      REAL*8 :: A1,A2,B1,B2,P(5,5),EST(6),BM(6,24),HS(6,24,24)
      REAL*8 :: SPT(5),FPT(24),KPT(24,24),ENPT,ECOV(5),ELOC(6)
      REAL*8 :: SL(3,3),EL(3,3),RLOC(3,3),SG(3,3),EG(3,3),DET
      REAL*8 :: E33,H
      INTEGER :: I,J,K,IP,ISIDE
      Q=(/-1.D0/SQRT(3.D0),1.D0/SQRT(3.D0)/)
      CALL mitc4p_csys(XG,TM,TMG)
      DO I=1,4
        XL(I,:)=MATMUL(TM,XG(I,:))
      ENDDO
      ST=0.D0
      EP=0.D0
      DO J=1,2
        DO I=1,2
          IP=I+2*(J-1)
          CALL mitc4p_parent(Q(I),Q(J),XL,N,DNR,DNS,JM,IJM,
     &         DJ,DIJ,DX,DY)
          CALL mitc4p_thickness(Q(I),Q(J),HN,H)
          GR=0.D0
          GSS=0.D0
          DO K=1,4
            GR=GR+DNR(K)*XL(K,1:2)
            GSS=GSS+DNS(K)*XL(K,1:2)
          ENDDO
          DET=GR(1)*GSS(2)-GR(2)*GSS(1)
C         Use the same reciprocal metric as the constant-thickness path.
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
          P(4,4)=2.D0*A1/H
          P(4,5)=2.D0*A2/H
          P(5,4)=2.D0*B1/H
          P(5,5)=2.D0*B2/H
          RLOC(1,:)=E1(1)*TM(1,:)+E1(2)*TM(2,:)
          RLOC(2,:)=E2(1)*TM(1,:)+E2(2)*TM(2,:)
          RLOC(3,:)=TM(3,:)
          DO ISIDE=1,2
            CALL mitc4p_tl_assumed_current_nodal(XG,DU,ROT,HN,Q(I),Q(J),
     &           DBLE(2*ISIDE-3),EST,BM)
            HS=0.D0
            CALL mitc4p_tl_point(XG,Q(I),Q(J),H,EST,BM,HS,E,NU,
     &           5.D0*E/(12.D0*(1.D0+NU)),ENPT,SPT,FPT,KPT)
            ECOV=(/EST(1),EST(2),2.D0*EST(4),
     &           2.D0*EST(5),2.D0*EST(6)/)
            ELOC=0.D0
            ELOC(1:5)=MATMUL(P,ECOV)
            E33=-NU*(ELOC(1)+ELOC(2))/(1.D0-NU)
            EL=0.D0
            EL(1,1)=ELOC(1)
            EL(2,2)=ELOC(2)
            EL(3,3)=E33
            EL(1,2)=0.5D0*ELOC(3)
            EL(2,1)=EL(1,2)
            EL(1,3)=0.5D0*ELOC(4)
            EL(3,1)=EL(1,3)
            EL(2,3)=0.5D0*ELOC(5)
            EL(3,2)=EL(2,3)
            SL=0.D0
            SL(1,1)=SPT(1)
            SL(2,2)=SPT(2)
            SL(1,2)=SPT(3)
            SL(2,1)=SPT(3)
            SL(1,3)=SPT(4)
            SL(3,1)=SPT(4)
            SL(2,3)=SPT(5)
            SL(3,2)=SPT(5)
            SG=MATMUL(TRANSPOSE(RLOC),MATMUL(SL,RLOC))
            EG=MATMUL(TRANSPOSE(RLOC),MATMUL(EL,RLOC))
            K=2*(IP-1)+ISIDE
            ST(:,K)=(/SG(1,1),SG(2,2),SG(3,3),SG(1,2),
     &           SG(1,3),SG(2,3)/)
            EP(:,K)=(/EG(1,1),EG(2,2),EG(3,3),EG(1,2),
     &           EG(1,3),EG(2,3)/)
          ENDDO
        ENDDO
      ENDDO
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

      SUBROUTINE mitc4p_tl_point(XG,R,S,H,ESTRAIN,BMAT,HSTRAIN,
     &     E,NU,GS,ENERGY,STRESS,FINT,KT)
C     Plane-stress StVK response in the local orthonormal shell frame.
C     Unlike the triangular S3 map, this uses the pointwise bilinear
C     quadrilateral metric to transform covariant strains and Hessians.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),R,S,H,ESTRAIN(6),BMAT(6,24)
      REAL*8, INTENT(IN) :: HSTRAIN(6,24,24),E,NU,GS
      REAL*8, INTENT(OUT) :: ENERGY,STRESS(5),FINT(24),KT(24,24)
      REAL*8 :: TM(3,3),TMG(24,24),XL(4,3),N(4),DNR(4),DNS(4)
      REAL*8 :: JM(2,2),IJM(2,2),DJ,DIJ,DX(4),DY(4)
      REAL*8 :: GR(2),GSS(2),DUALR(2),DUALS(2),E1(2),E2(2)
      REAL*8 :: A1,A2,B1,B2,P(5,5),D(5,5),ECOV(5),BENG(5,24)
      REAL*8 :: HV(5),HENG(5,24,24),KGEO(24,24)
      REAL*8 :: DET
      INTEGER :: I,J,K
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
        WRITE(*,*) '*ERROR in mitc4p_tl_point: singular metric'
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

      SUBROUTINE mitc4p_tl_assumed_current_nodal(XG,DU,ROT,HN,R,S,
     &     ZETA,ESTRAIN,BMAT)
C     MITC4 total-Lagrangian strains with local bilinear thickness.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),HN(4),R,S,ZETA
      REAL*8, INTENT(OUT) :: ESTRAIN(6),BMAT(6,24)
      REAL*8 :: H,HT(4),ERAW(6),BRAW(6,24),ETIE(6,4),BTIE(6,24,4)
      CALL mitc4p_thickness(R,S,HN,H)
      CALL mitc4p_tl_raw(XG,DU,ROT,H,R,S,ZETA,ERAW,BRAW)
      ESTRAIN=ERAW
      BMAT=BRAW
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
      INTEGER :: J,K
      CALL mitc4p_thickness(R,S,HN,H)
      CALL mitc4p_tl_raw_hessian(XG,DU,ROT,H,R,S,ZETA,HSTRAIN)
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
C     Total-current-state MITC4 strain. Membrane and bending strains use
C     the bilinear quadrilateral metric; transverse shears use the four
C     standard MITC4 edge tying points. Unlike MITC3+, S4 has no bubble.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),H,R,S,ZETA
      REAL*8, INTENT(OUT) :: ESTRAIN(6),BMAT(6,24)
      REAL*8 :: ERAW(6),BRAW(6,24),ETIE(6,4),BTIE(6,24,4)
      INTEGER :: I
      CALL mitc4p_tl_raw(XG,DU,ROT,H,R,S,ZETA,ERAW,BRAW)
      ESTRAIN=ERAW
      BMAT=BRAW
C     r-z shear: edge ties at (r=0,s=+/-1), interpolated in s.
      CALL mitc4p_tl_raw(XG,DU,ROT,H,0.D0, 1.D0,ZETA,
     &     ETIE(:,1),BTIE(:,:,1))
      CALL mitc4p_tl_raw(XG,DU,ROT,H,0.D0,-1.D0,ZETA,
     &     ETIE(:,2),BTIE(:,:,2))
      ESTRAIN(5)=0.5D0*((1.D0+S)*ETIE(5,1)+
     &     (1.D0-S)*ETIE(5,2))
      BMAT(5,:)=0.5D0*((1.D0+S)*BTIE(5,:,1)+
     &     (1.D0-S)*BTIE(5,:,2))
C     s-z shear: edge ties at (r=+/-1,s=0), interpolated in r.
      CALL mitc4p_tl_raw(XG,DU,ROT,H, 1.D0,0.D0,ZETA,
     &     ETIE(:,3),BTIE(:,:,3))
      CALL mitc4p_tl_raw(XG,DU,ROT,H,-1.D0,0.D0,ZETA,
     &     ETIE(:,4),BTIE(:,:,4))
      ESTRAIN(6)=0.5D0*((1.D0+R)*ETIE(6,3)+
     &     (1.D0-R)*ETIE(6,4))
      BMAT(6,:)=0.5D0*((1.D0+R)*BTIE(6,:,3)+
     &     (1.D0-R)*BTIE(6,:,4))
      RETURN
      END

      SUBROUTINE mitc4p_tl_assumed_hessian(XG,DU,ROT,H,R,S,ZETA,
     &     HSTRAIN)
C     Apply the four-edge MITC4 shear interpolation to exact Hessians.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(4,3),DU(3,4),ROT(3,4),H,R,S,ZETA
      REAL*8, INTENT(OUT) :: HSTRAIN(6,24,24)
      REAL*8 :: HTIE(6,24,24,4)
      INTEGER :: I,J,K
      CALL mitc4p_tl_raw_hessian(XG,DU,ROT,H,R,S,ZETA,HSTRAIN)
      CALL mitc4p_tl_raw_hessian(XG,DU,ROT,H,0.D0, 1.D0,ZETA,
     &     HTIE(:,:,:,1))
      CALL mitc4p_tl_raw_hessian(XG,DU,ROT,H,0.D0,-1.D0,ZETA,
     &     HTIE(:,:,:,2))
      DO J=1,24
        DO K=1,24
          HSTRAIN(5,J,K)=0.5D0*((1.D0+S)*HTIE(5,J,K,1)+
     &         (1.D0-S)*HTIE(5,J,K,2))
        ENDDO
      ENDDO
      CALL mitc4p_tl_raw_hessian(XG,DU,ROT,H, 1.D0,0.D0,ZETA,
     &     HTIE(:,:,:,3))
      CALL mitc4p_tl_raw_hessian(XG,DU,ROT,H,-1.D0,0.D0,ZETA,
     &     HTIE(:,:,:,4))
      DO J=1,24
        DO K=1,24
          HSTRAIN(6,J,K)=0.5D0*((1.D0+R)*HTIE(6,J,K,3)+
     &         (1.D0-R)*HTIE(6,J,K,4))
        ENDDO
      ENDDO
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
      SUBROUTINE mitc4p_tritie(X,gamma,n1,n2,r,s,B)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3),gamma(4),r,s
      INTEGER, INTENT(IN) :: n1,n2
      REAL*8, INTENT(OUT) :: B(3,24)
      REAL*8 :: N(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      REAL*8 :: detJm,detinvJm,dx(4),dy(4),x5(3),gr(3),gs(3)
      REAL*8 :: dualr(3),duals(3),gpr(3),gps(3),dettri
      REAL*8 :: agr,bgr,ags,bgs,er,es,ers,dr,ds,detmetric
      INTEGER :: i,q,icol
      CALL mitc4p_parent(r,s,X,N,dNr,dNs,Jm,invJm,detJm,
     &     detinvJm,dx,dy)
      x5=0.d0
      DO i=1,4
        x5=x5+gamma(i)*X(i,:)
      ENDDO
      gr=X(n1,:)-x5
      gs=X(n2,:)-x5
      detmetric=DOT_PRODUCT(gr,gr)*DOT_PRODUCT(gs,gs)-
     &     DOT_PRODUCT(gr,gs)**2
      IF(detmetric.LE.1.d-28) THEN
        WRITE(*,*) '*ERROR in mitc4p_tritie: degenerate triangle'
        CALL EXIT(201)
      ENDIF
      dettri=SQRT(detmetric)
      dualr=(DOT_PRODUCT(gs,gs)*gr-
     &     DOT_PRODUCT(gr,gs)*gs)/detmetric
      duals=(DOT_PRODUCT(gr,gr)*gs-
     &     DOT_PRODUCT(gr,gs)*gr)/detmetric
      DO i=1,24
        B(:,i)=0.d0
      ENDDO
      DO i=1,4
        DO q=1,3
          icol=q+6*(i-1)
          dr=0.d0
          ds=0.d0
          IF(i.EQ.n1) dr=dr+1.d0
          IF(i.EQ.n2) ds=ds+1.d0
          dr=dr-gamma(i)
          ds=ds-gamma(i)
          er=gr(q)*dr
          es=gs(q)*ds
          ers=gr(q)*ds+gs(q)*dr
          B(1,icol)=er
          B(2,icol)=es
          B(3,icol)=ers
        ENDDO
      ENDDO
      ! Parent tangents in 3D and their projections onto triangle duals.
      gpr=0.d0
      gps=0.d0
      DO i=1,4
        gpr=gpr+dNr(i)*X(i,:)
        gps=gps+dNs(i)*X(i,:)
      ENDDO
      agr=DOT_PRODUCT(gpr,dualr)
      bgr=DOT_PRODUCT(gpr,duals)
      ags=DOT_PRODUCT(gps,dualr)
      bgs=DOT_PRODUCT(gps,duals)
      DO icol=1,24
        er=B(1,icol)
        es=B(2,icol)
        ers=B(3,icol)
        B(1,icol)=agr**2*er+bgr**2*es+agr*bgr*ers
        B(2,icol)=ags**2*er+bgs**2*es+ags*bgs*ers
        B(3,icol)=2.d0*agr*ags*er+2.d0*bgr*bgs*es+
     &       (agr*bgs+bgr*ags)*ers
      ENDDO
      RETURN
      END
      REAL*8 FUNCTION tri_area3(a,b,c)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: a(3),b(3),c(3)
      REAL*8 :: ab(3),ac(3),cr(3)
      ab=b-a
      ac=c-a
      cr(1)=ab(2)*ac(3)-ab(3)*ac(2)
      cr(2)=ab(3)*ac(1)-ab(1)*ac(3)
      cr(3)=ab(1)*ac(2)-ab(2)*ac(1)
      tri_area3=0.5d0*SQRT(DOT_PRODUCT(cr,cr))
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
C     Map reference-surface shell DOFs to midsurface DOFs for a planar S4.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3),H,Offset
      REAL*8, INTENT(OUT) :: Aoff(24,24)
      REAL*8 :: tm(3,3),tmg(24,24),xc(3),normal(3),d(3)
      REAL*8 :: scale,dist
      INTEGER :: i,j,k,base
      Aoff=0.d0
      DO i=1,24
        Aoff(i,i)=1.d0
      ENDDO
      IF(Offset.EQ.0.d0) RETURN
      CALL mitc4p_csys(Xg,tm,tmg)
      xc=0.d0
      DO i=1,4
        xc=xc+0.25d0*Xg(i,:)
      ENDDO
      normal=tm(3,:)
      scale=0.d0
      DO i=1,4
        scale=MAX(scale,SQRT(DOT_PRODUCT(Xg(i,:)-xc,
     &       Xg(i,:)-xc)))
        dist=ABS(DOT_PRODUCT(Xg(i,:)-xc,normal))
        IF(dist.GT.1.d-8*MAX(scale,1.d0)) THEN
          WRITE(*,*) '*ERROR in mitc4p_offset_matrix: nonzero OFFSET'
          WRITE(*,*) '       currently requires a planar S4 element'
          CALL EXIT(201)
        ENDIF
      ENDDO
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
C     Map reference-surface shell DOFs to midsurface DOFs for a planar S4.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3),HN(4),Offset
      REAL*8, INTENT(OUT) :: Aoff(24,24)
      REAL*8 :: tm(3,3),tmg(24,24),xc(3),normal(3),d(3)
      REAL*8 :: scale,dist
      INTEGER :: i,j,k,base
      Aoff=0.d0
      DO i=1,24
        Aoff(i,i)=1.d0
      ENDDO
      IF(Offset.EQ.0.d0) RETURN
      CALL mitc4p_csys(Xg,tm,tmg)
      xc=0.d0
      DO i=1,4
        xc=xc+0.25d0*Xg(i,:)
      ENDDO
      normal=tm(3,:)
      scale=0.d0
      DO i=1,4
        scale=MAX(scale,SQRT(DOT_PRODUCT(Xg(i,:)-xc,
     &       Xg(i,:)-xc)))
        dist=ABS(DOT_PRODUCT(Xg(i,:)-xc,normal))
        IF(dist.GT.1.d-8*MAX(scale,1.d0)) THEN
          WRITE(*,*) '*ERROR in mitc4p_offset_matrix: nonzero OFFSET'
          WRITE(*,*) '       currently requires a planar S4 element'
          CALL EXIT(201)
        ENDIF
      ENDDO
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
      SUBROUTINE mitc4p_k6(X,Dm,Db,Ds,K)
C     Prototype local-frame six-DOF realization; see mitc4p_kglobal.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3),Dm(3,3),Db(3,3),Ds(2,2)
      REAL*8, INTENT(OUT) :: K(24,24)
      REAL*8 :: Km(24,24),Kb(24,24),Ks(24,24),Kd(24,24)
      REAL*8 :: gamma
      CALL mitc4p_drillcoef(Dm,gamma)
      CALL mitc4p_kmem(X,Dm,Km)
      CALL mitc4p_kbend(X,Db,Kb)
      CALL mitc4p_kshear(X,Ds,Ks)
      CALL mitc4p_kdrill(X,gamma,Kd)
      K=Km+Kb+Ks+Kd
      RETURN
      END
      SUBROUTINE mitc4p_kglobal_nodal(Xg,HN,E,NU,Kg)
C     MITC4+ linear stiffness using bilinear local thickness.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3),HN(4),E,NU
      REAL*8, INTENT(OUT) :: Kg(24,24)
      REAL*8 :: Xl(4,3),xc(3),tm(3,3),tmg(24,24),Kl(24,24)
      REAL*8 :: Q(3,3),Dm(3,3),Km(24,24),Kb(24,24),Ks(24,24)
      REAL*8 :: Kd(24,24),gamma,Havg,G
      INTEGER :: i
      IF(E.LE.0.D0.OR.NU.LE.-1.D0.OR.NU.GE.0.5D0) CALL EXIT(201)
      Q=0.D0
      Q(1,1)=E/(1.D0-NU*NU)
      Q(1,2)=NU*Q(1,1)
      Q(2,1)=Q(1,2)
      Q(2,2)=Q(1,1)
      Q(3,3)=E/(2.D0*(1.D0+NU))
      G=Q(3,3)
      Havg=SUM(HN)/4.D0
      Dm=Havg*Q
      CALL mitc4p_drillcoef(Dm,gamma)
      xc=0.d0
      DO i=1,4
        xc=xc+0.25d0*Xg(i,:)
      ENDDO
      CALL mitc4p_csys(Xg,tm,tmg)
      DO i=1,4
        Xl(i,:)=MATMUL(tm,Xg(i,:)-xc)
      ENDDO
      CALL mitc4p_kmem_nodal(Xl,HN,Q,Km)
      CALL mitc4p_kbend_nodal(Xl,HN,Q,Kb)
      CALL mitc4p_kshear_nodal(Xl,HN,G,Ks)
      CALL mitc4p_kdrill(Xl,gamma,Kd)
      Kl=Km+Kb+Ks+Kd
      Kg=MATMUL(TRANSPOSE(tmg),MATMUL(Kl,tmg))
      RETURN
      END
      SUBROUTINE mitc4p_kglobal(Xg,Dm,Db,Ds,Kg)
C     Transform a local-frame kernel to the global nodal coordinates.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3),Dm(3,3),Db(3,3),Ds(2,2)
      REAL*8, INTENT(OUT) :: Kg(24,24)
      REAL*8 :: Xl(4,3),xc(3),tm(3,3),tmg(24,24),Kl(24,24)
      INTEGER :: i
      xc=0.d0
      DO i=1,4
        xc=xc+0.25d0*Xg(i,:)
      ENDDO
      CALL mitc4p_csys(Xg,tm,tmg)
      DO i=1,4
        Xl(i,:)=MATMUL(tm,Xg(i,:)-xc)
      ENDDO
      CALL mitc4p_k6(Xl,Dm,Db,Ds,Kl)
      Kg=MATMUL(TRANSPOSE(tmg),MATMUL(Kl,tmg))
      RETURN
      END
      SUBROUTINE mitc4p_recover(Xg,D,UL,H,ST,EP)
C     Linear shell section stress/strain recovery at four Gauss points,
C     on the top and bottom surfaces. ST and EP use global tensor axes.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3),D(3,3),UL(24),H
      REAL*8, INTENT(OUT) :: ST(6,8),EP(6,8)
      REAL*8 :: X(4,3),tm(3,3),tmg(24,24),xc(3),ulocal(24)
      REAL*8 :: N(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      REAL*8 :: detJm,detinvJm,dx(4),dy(4),gamma(4),area(4)
      REAL*8 :: BA(3,24),BB(3,24),BC(3,24),BD(3,24)
      REAL*8 :: B0(3,24),Br(3,24),Bs(3,24),Bm(3,24),Bt(3,24)
      REAL*8 :: Bbend(3,24),gr(3),gs(3),gn(3),e1(3),e2(3)
      REAL*8 :: dualr(3),duals(3),normr,normn,detmetric
      REAL*8 :: a1,a2,b1,b2,gp(2),r,s,z,eps(3),kap(3),sig(3)
      REAL*8 :: sl(3,3),el(3,3),sg(3,3),eg(3,3),weight
      INTEGER :: i,j,k,ip,iside,icol,nrx,nry
      REAL*8 :: tri_area3
      xc=0.d0
      DO i=1,4
        xc=xc+0.25d0*Xg(i,:)
      ENDDO
      CALL mitc4p_csys(Xg,tm,tmg)
      DO i=1,4
        X(i,:)=MATMUL(tm,Xg(i,:)-xc)
      ENDDO
      ulocal=MATMUL(tmg,UL)
      area(1)=tri_area3(X(3,:),X(4,:),X(2,:))
      area(2)=tri_area3(X(4,:),X(1,:),X(2,:))
      area(3)=tri_area3(X(3,:),X(4,:),X(1,:))
      area(4)=tri_area3(X(3,:),X(1,:),X(2,:))
      gamma(3)=area(1)/(6.d0*(area(1)+area(2)))+
     &         area(3)/(6.d0*(area(3)+area(4)))+
     &         area(4)/(6.d0*(area(3)+area(4)))
      gamma(4)=area(1)/(6.d0*(area(1)+area(2)))+
     &         area(2)/(6.d0*(area(1)+area(2)))+
     &         area(3)/(6.d0*(area(3)+area(4)))
      gamma(1)=area(2)/(6.d0*(area(1)+area(2)))+
     &         area(3)/(6.d0*(area(3)+area(4)))+
     &         area(4)/(6.d0*(area(3)+area(4)))
      gamma(2)=area(1)/(6.d0*(area(1)+area(2)))+
     &         area(2)/(6.d0*(area(1)+area(2)))+
     &         area(4)/(6.d0*(area(3)+area(4)))
      CALL mitc4p_tritie(X,gamma,3,4,0.d0, 1.d0,BA)
      CALL mitc4p_tritie(X,gamma,1,2,0.d0,-1.d0,BB)
      CALL mitc4p_tritie(X,gamma,2,3,1.d0, 0.d0,BC)
      CALL mitc4p_tritie(X,gamma,4,1,-1.d0,0.d0,BD)
      B0=0.25d0*(BA+BB+BC+BD)
      Br=0.5d0*(-BD+BC)
      Bs=0.5d0*(-BB+BA)
      gp(1)=-1.d0/dsqrt(3.d0)
      gp(2)= 1.d0/dsqrt(3.d0)
      ST=0.d0
      EP=0.d0
      DO j=1,2
        DO i=1,2
          ip=i+2*(j-1)
          r=gp(i)
          s=gp(j)
          CALL mitc4p_parent(r,s,X,N,dNr,dNs,Jm,invJm,
     &         detJm,detinvJm,dx,dy)
          Bm=B0+r*Br+s*Bs
          gr=0.d0
          gs=0.d0
          DO k=1,4
            gr=gr+dNr(k)*X(k,:)
            gs=gs+dNs(k)*X(k,:)
          ENDDO
          gn(1)=gr(2)*gs(3)-gr(3)*gs(2)
          gn(2)=gr(3)*gs(1)-gr(1)*gs(3)
          gn(3)=gr(1)*gs(2)-gr(2)*gs(1)
          weight=SQRT(DOT_PRODUCT(gn,gn))
          normr=SQRT(DOT_PRODUCT(gr,gr))
          normn=SQRT(DOT_PRODUCT(gn,gn))
          IF(weight.LE.1.d-14.OR.normr.LE.1.d-14.OR.
     &       normn.LE.1.d-14) THEN
            WRITE(*,*) '*ERROR in mitc4p_recover: degenerate surface'
            CALL EXIT(201)
          ENDIF
          e1=gr/normr
          gn=gn/normn
          e2(1)=gn(2)*e1(3)-gn(3)*e1(2)
          e2(2)=gn(3)*e1(1)-gn(1)*e1(3)
          e2(3)=gn(1)*e1(2)-gn(2)*e1(1)
          detmetric=weight**2
          dualr=(DOT_PRODUCT(gs,gs)*gr-
     &         DOT_PRODUCT(gr,gs)*gs)/detmetric
          duals=(DOT_PRODUCT(gr,gr)*gs-
     &         DOT_PRODUCT(gr,gs)*gr)/detmetric
          a1=DOT_PRODUCT(e1,dualr)
          a2=DOT_PRODUCT(e1,duals)
          b1=DOT_PRODUCT(e2,dualr)
          b2=DOT_PRODUCT(e2,duals)
          Bt(1,:)=a1**2*Bm(1,:)+a2**2*Bm(2,:)+a1*a2*Bm(3,:)
          Bt(2,:)=b1**2*Bm(1,:)+b2**2*Bm(2,:)+b1*b2*Bm(3,:)
          Bt(3,:)=2.d0*a1*b1*Bm(1,:)+2.d0*a2*b2*Bm(2,:)+
     &         (a1*b2+a2*b1)*Bm(3,:)
          eps=MATMUL(Bt,ulocal)
          Bbend=0.d0
          DO nrx=1,4
            nry=nrx+4+5*(nrx-1)
            Bbend(1,nry)=dx(nrx)
            Bbend(2,nry-1)=-dy(nrx)
            Bbend(3,nry-1)=-dx(nrx)
            Bbend(3,nry)=dy(nrx)
          ENDDO
          kap=MATMUL(Bbend,ulocal)
          DO iside=1,2
            z=-0.5d0*H
            IF(iside.eq.2) z=0.5d0*H
            sig(1)=D(1,1)*(eps(1)+z*kap(1))+
     &             D(1,2)*(eps(2)+z*kap(2))+
     &             D(1,3)*(eps(3)+z*kap(3))
            sig(2)=D(2,1)*(eps(1)+z*kap(1))+
     &             D(2,2)*(eps(2)+z*kap(2))+
     &             D(2,3)*(eps(3)+z*kap(3))
            sig(3)=D(3,1)*(eps(1)+z*kap(1))+
     &             D(3,2)*(eps(2)+z*kap(2))+
     &             D(3,3)*(eps(3)+z*kap(3))
            sl=0.d0
            el=0.d0
            sl(1,1)=sig(1)
            sl(2,2)=sig(2)
            sl(1,2)=sig(3)
            sl(2,1)=sig(3)
            el(1,1)=eps(1)+z*kap(1)
            el(2,2)=eps(2)+z*kap(2)
            ! Plane-stress constitutive response has zero normal stress,
            ! but a nonzero thickness strain from Poisson contraction.
            el(3,3)=-D(1,2)/(D(1,1)-D(1,2))*
     &              (el(1,1)+el(2,2))
            el(1,2)=0.5d0*(eps(3)+z*kap(3))
            el(2,1)=el(1,2)
            sg=MATMUL(TRANSPOSE(tm),MATMUL(sl,tm))
            eg=MATMUL(TRANSPOSE(tm),MATMUL(el,tm))
            k=2*(ip-1)+iside
            ST(:,k)=(/sg(1,1),sg(2,2),sg(3,3),sg(1,2),
     &                sg(3,1),sg(2,3)/)
            EP(:,k)=(/eg(1,1),eg(2,2),eg(3,3),eg(1,2),
     &                eg(3,1),eg(2,3)/)
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END
      SUBROUTINE mitc4p_recover_nodal(Xg,D,UL,HN,ST,EP)
C     Linear shell section stress/strain recovery at four Gauss points,
C     on the top and bottom surfaces. ST and EP use global tensor axes.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3),D(3,3),UL(24),HN(4)
      REAL*8, INTENT(OUT) :: ST(6,8),EP(6,8)
      REAL*8 :: X(4,3),tm(3,3),tmg(24,24),xc(3),ulocal(24)
      REAL*8 :: N(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      REAL*8 :: detJm,detinvJm,dx(4),dy(4),gamma(4),area(4)
      REAL*8 :: BA(3,24),BB(3,24),BC(3,24),BD(3,24)
      REAL*8 :: B0(3,24),Br(3,24),Bs(3,24),Bm(3,24),Bt(3,24)
      REAL*8 :: Bbend(3,24),gr(3),gs(3),gn(3),e1(3),e2(3)
      REAL*8 :: dualr(3),duals(3),normr,normn,detmetric
      REAL*8 :: a1,a2,b1,b2,gp(2),r,s,z,h,eps(3),kap(3),sig(3)
      REAL*8 :: sl(3,3),el(3,3),sg(3,3),eg(3,3),weight
      INTEGER :: i,j,k,ip,iside,icol,nrx,nry
      REAL*8 :: tri_area3
      xc=0.d0
      DO i=1,4
        xc=xc+0.25d0*Xg(i,:)
      ENDDO
      CALL mitc4p_csys(Xg,tm,tmg)
      DO i=1,4
        X(i,:)=MATMUL(tm,Xg(i,:)-xc)
      ENDDO
      ulocal=MATMUL(tmg,UL)
      area(1)=tri_area3(X(3,:),X(4,:),X(2,:))
      area(2)=tri_area3(X(4,:),X(1,:),X(2,:))
      area(3)=tri_area3(X(3,:),X(4,:),X(1,:))
      area(4)=tri_area3(X(3,:),X(1,:),X(2,:))
      gamma(3)=area(1)/(6.d0*(area(1)+area(2)))+
     &         area(3)/(6.d0*(area(3)+area(4)))+
     &         area(4)/(6.d0*(area(3)+area(4)))
      gamma(4)=area(1)/(6.d0*(area(1)+area(2)))+
     &         area(2)/(6.d0*(area(1)+area(2)))+
     &         area(3)/(6.d0*(area(3)+area(4)))
      gamma(1)=area(2)/(6.d0*(area(1)+area(2)))+
     &         area(3)/(6.d0*(area(3)+area(4)))+
     &         area(4)/(6.d0*(area(3)+area(4)))
      gamma(2)=area(1)/(6.d0*(area(1)+area(2)))+
     &         area(2)/(6.d0*(area(1)+area(2)))+
     &         area(4)/(6.d0*(area(3)+area(4)))
      CALL mitc4p_tritie(X,gamma,3,4,0.d0, 1.d0,BA)
      CALL mitc4p_tritie(X,gamma,1,2,0.d0,-1.d0,BB)
      CALL mitc4p_tritie(X,gamma,2,3,1.d0, 0.d0,BC)
      CALL mitc4p_tritie(X,gamma,4,1,-1.d0,0.d0,BD)
      B0=0.25d0*(BA+BB+BC+BD)
      Br=0.5d0*(-BD+BC)
      Bs=0.5d0*(-BB+BA)
      gp(1)=-1.d0/dsqrt(3.d0)
      gp(2)= 1.d0/dsqrt(3.d0)
      ST=0.d0
      EP=0.d0
      DO j=1,2
        DO i=1,2
          ip=i+2*(j-1)
          r=gp(i)
          s=gp(j)
          CALL mitc4p_parent(r,s,X,N,dNr,dNs,Jm,invJm,
     &         detJm,detinvJm,dx,dy)
          CALL mitc4p_thickness(r,s,HN,h)
          IF(h.LE.0.d0) CALL EXIT(201)
          Bm=B0+r*Br+s*Bs
          gr=0.d0
          gs=0.d0
          DO k=1,4
            gr=gr+dNr(k)*X(k,:)
            gs=gs+dNs(k)*X(k,:)
          ENDDO
          gn(1)=gr(2)*gs(3)-gr(3)*gs(2)
          gn(2)=gr(3)*gs(1)-gr(1)*gs(3)
          gn(3)=gr(1)*gs(2)-gr(2)*gs(1)
          weight=SQRT(DOT_PRODUCT(gn,gn))
          normr=SQRT(DOT_PRODUCT(gr,gr))
          normn=SQRT(DOT_PRODUCT(gn,gn))
          IF(weight.LE.1.d-14.OR.normr.LE.1.d-14.OR.
     &       normn.LE.1.d-14) THEN
            WRITE(*,*) '*ERROR in mitc4p_recover: degenerate surface'
            CALL EXIT(201)
          ENDIF
          e1=gr/normr
          gn=gn/normn
          e2(1)=gn(2)*e1(3)-gn(3)*e1(2)
          e2(2)=gn(3)*e1(1)-gn(1)*e1(3)
          e2(3)=gn(1)*e1(2)-gn(2)*e1(1)
          detmetric=weight**2
          dualr=(DOT_PRODUCT(gs,gs)*gr-
     &         DOT_PRODUCT(gr,gs)*gs)/detmetric
          duals=(DOT_PRODUCT(gr,gr)*gs-
     &         DOT_PRODUCT(gr,gs)*gr)/detmetric
          a1=DOT_PRODUCT(e1,dualr)
          a2=DOT_PRODUCT(e1,duals)
          b1=DOT_PRODUCT(e2,dualr)
          b2=DOT_PRODUCT(e2,duals)
          Bt(1,:)=a1**2*Bm(1,:)+a2**2*Bm(2,:)+a1*a2*Bm(3,:)
          Bt(2,:)=b1**2*Bm(1,:)+b2**2*Bm(2,:)+b1*b2*Bm(3,:)
          Bt(3,:)=2.d0*a1*b1*Bm(1,:)+2.d0*a2*b2*Bm(2,:)+
     &         (a1*b2+a2*b1)*Bm(3,:)
          eps=MATMUL(Bt,ulocal)
          Bbend=0.d0
          DO nrx=1,4
            nry=nrx+4+5*(nrx-1)
            Bbend(1,nry)=dx(nrx)
            Bbend(2,nry-1)=-dy(nrx)
            Bbend(3,nry-1)=-dx(nrx)
            Bbend(3,nry)=dy(nrx)
          ENDDO
          kap=MATMUL(Bbend,ulocal)
          DO iside=1,2
            z=-0.5d0*h
            IF(iside.eq.2) z=0.5d0*h
            sig(1)=D(1,1)*(eps(1)+z*kap(1))+
     &             D(1,2)*(eps(2)+z*kap(2))+
     &             D(1,3)*(eps(3)+z*kap(3))
            sig(2)=D(2,1)*(eps(1)+z*kap(1))+
     &             D(2,2)*(eps(2)+z*kap(2))+
     &             D(2,3)*(eps(3)+z*kap(3))
            sig(3)=D(3,1)*(eps(1)+z*kap(1))+
     &             D(3,2)*(eps(2)+z*kap(2))+
     &             D(3,3)*(eps(3)+z*kap(3))
            sl=0.d0
            el=0.d0
            sl(1,1)=sig(1)
            sl(2,2)=sig(2)
            sl(1,2)=sig(3)
            sl(2,1)=sig(3)
            el(1,1)=eps(1)+z*kap(1)
            el(2,2)=eps(2)+z*kap(2)
            ! Plane-stress constitutive response has zero normal stress,
            ! but a nonzero thickness strain from Poisson contraction.
            el(3,3)=-D(1,2)/(D(1,1)-D(1,2))*
     &              (el(1,1)+el(2,2))
            el(1,2)=0.5d0*(eps(3)+z*kap(3))
            el(2,1)=el(1,2)
            sg=MATMUL(TRANSPOSE(tm),MATMUL(sl,tm))
            eg=MATMUL(TRANSPOSE(tm),MATMUL(el,tm))
            k=2*(ip-1)+iside
            ST(:,k)=(/sg(1,1),sg(2,2),sg(3,3),sg(1,2),
     &                sg(3,1),sg(2,3)/)
            EP(:,k)=(/eg(1,1),eg(2,2),eg(3,3),eg(1,2),
     &                eg(3,1),eg(2,3)/)
          ENDDO
        ENDDO
      ENDDO
      RETURN
      END
      SUBROUTINE mitc4p_csys(Xg,tm,tmg)
C     Quadrilateral coordinate system and six-DOF nodal transform.
C     Same interface and row convention as the US3 us3_csys routine.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3)
      REAL*8, INTENT(OUT) :: tm(3,3),tmg(24,24)
      REAL*8 :: gr(3),gs(3),n(3),e1(3),e2(3),nr,n1
      INTEGER :: i,a,b,io,il,ig
      gr=0.25d0*(-Xg(1,:)+Xg(2,:)+Xg(3,:)-Xg(4,:))
      gs=0.25d0*(-Xg(1,:)-Xg(2,:)+Xg(3,:)+Xg(4,:))
      n(1)=gr(2)*gs(3)-gr(3)*gs(2)
      n(2)=gr(3)*gs(1)-gr(1)*gs(3)
      n(3)=gr(1)*gs(2)-gr(2)*gs(1)
      n1=SQRT(DOT_PRODUCT(gr,gr))
      nr=SQRT(DOT_PRODUCT(n,n))
      IF(n1.LE.1.d-14.OR.nr.LE.1.d-14) THEN
        WRITE(*,*) '*ERROR in mitc4p_csys: degenerate element frame'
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
      SUBROUTINE mitc4p_drillcoef(Dm,gamma)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Dm(3,3)
      REAL*8, INTENT(OUT) :: gamma
      REAL*8 :: A(3,3),scale,off,tau,t,c,s,app,aqq,apq,akp,akq
      INTEGER :: i,j,k,p,q,iter
      A=Dm
      scale=MAXVAL(ABS(A))
      IF(scale.LE.0.d0) THEN
        WRITE(*,*) '*ERROR in mitc4p_drillcoef: zero membrane tangent'
        CALL EXIT(201)
      ENDIF
      IF(MAXVAL(ABS(A-TRANSPOSE(A))).GT.1.d-10*scale) THEN
        WRITE(*,*) '*ERROR in mitc4p_drillcoef: nonsymmetric tangent'
        CALL EXIT(201)
      ENDIF
      DO iter=1,50
        p=1
        q=2
        off=ABS(A(1,2))
        IF(ABS(A(1,3)).GT.off) THEN
          p=1
          q=3
          off=ABS(A(1,3))
        ENDIF
        IF(ABS(A(2,3)).GT.off) THEN
          p=2
          q=3
          off=ABS(A(2,3))
        ENDIF
        IF(off.LE.1.d-14*scale) EXIT
        app=A(p,p)
        aqq=A(q,q)
        apq=A(p,q)
        tau=(aqq-app)/(2.d0*apq)
        t=SIGN(1.d0,tau)/(ABS(tau)+SQRT(1.d0+tau*tau))
        c=1.d0/SQRT(1.d0+t*t)
        s=t*c
        A(p,p)=app-t*apq
        A(q,q)=aqq+t*apq
        A(p,q)=0.d0
        A(q,p)=0.d0
        DO k=1,3
          IF((k.NE.p).AND.(k.NE.q)) THEN
            akp=A(k,p)
            akq=A(k,q)
            A(k,p)=c*akp-s*akq
            A(p,k)=A(k,p)
            A(k,q)=s*akp+c*akq
            A(q,k)=A(k,q)
          ENDIF
        ENDDO
      ENDDO
      off=MAX(ABS(A(1,2)),ABS(A(1,3)),ABS(A(2,3)))
      IF(off.GT.1.d-12*scale) THEN
        WRITE(*,*) '*ERROR in mitc4p_drillcoef: eigen solve failed'
        CALL EXIT(201)
      ENDIF
      gamma=MIN(A(1,1),A(2,2),A(3,3))
      IF(gamma.LE.0.d0) THEN
        WRITE(*,*) '*ERROR in mitc4p_drillcoef: tangent not positive'
        CALL EXIT(201)
      ENDIF
      RETURN
      END
      SUBROUTINE mitc4p_kdrill(X,gamma,Kd)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3),gamma
      REAL*8, INTENT(OUT) :: Kd(24,24)
      REAL*8 :: N(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      REAL*8 :: detJm,detinvJm,dx(4),dy(4),g(2),Bd(24)
      INTEGER :: i,j,k,iu,iv,ir
      IF(gamma.LT.0.d0) THEN
        WRITE(*,*) '*ERROR in mitc4p_kdrill: negative coefficient'
        CALL EXIT(201)
      ENDIF
      Kd=0.d0
      g(1)=-1.d0/dsqrt(3.d0)
      g(2)= 1.d0/dsqrt(3.d0)
      DO j=1,2
        DO i=1,2
          CALL mitc4p_parent(g(i),g(j),X,N,dNr,dNs,Jm,invJm,
     &         detJm,detinvJm,dx,dy)
          Bd=0.d0
          DO k=1,4
            iu=1+6*(k-1)
            iv=iu+1
            ir=iu+5
            ! epsilon_d = theta_n - 0.5*(v_,x-u_,y)
            Bd(iu)= 0.5d0*dy(k)
            Bd(iv)=-0.5d0*dx(k)
            Bd(ir)=N(k)
          ENDDO
          Kd=Kd+gamma*MATMUL(RESHAPE(Bd,(/24,1/)),
     &         RESHAPE(Bd,(/1,24/)))*detJm
        ENDDO
      ENDDO
      RETURN
      END
      SUBROUTINE mitc4p_k5(X,Dm,Db,Ds,Ki)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3),Dm(3,3),Db(3,3),Ds(2,2)
      REAL*8, INTENT(OUT) :: Ki(20,20)
      REAL*8 :: Km24(24,24),Kb24(24,24),Ks24(24,24),K24(24,24)
      INTEGER :: i,j,ii,jj,ip,jp
      CALL mitc4p_kmem(X,Dm,Km24)
      CALL mitc4p_kbend(X,Db,Kb24)
      CALL mitc4p_kshear(X,Ds,Ks24)
      K24=Km24+Kb24+Ks24
      DO i=1,20
        ip=i+INT((i-1)/5)
        DO j=1,20
          jp=j+INT((j-1)/5)
          Ki(i,j)=K24(ip,jp)
        ENDDO
      ENDDO
      RETURN
      END
      SUBROUTINE mitc4p_kbend(X,Db,Ki)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3),Db(3,3)
      REAL*8, INTENT(OUT) :: Ki(24,24)
      REAL*8 :: N(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      REAL*8 :: detJm,detinvJm,dx(4),dy(4),B(3,24),g(2)
      INTEGER :: i,j,nrx,nry
      Ki=0.d0
      g(1)=-1.d0/dsqrt(3.d0)
      g(2)= 1.d0/dsqrt(3.d0)
      DO j=1,2
        DO i=1,2
          CALL mitc4p_parent(g(i),g(j),X,N,dNr,dNs,Jm,invJm,
     &         detJm,detinvJm,dx,dy)
          B=0.d0
          DO nrx=1,4
            nry=nrx+4+5*(nrx-1)
            ! Rotations rx, ry form the linear Kirchhoff bending strains.
            B(1,nry)=dx(nrx)
            B(2,nry-1)=-dy(nrx)
            B(3,nry-1)=-dx(nrx)
            B(3,nry)=dy(nrx)
          ENDDO
          Ki=Ki+MATMUL(MATMUL(TRANSPOSE(B),Db),B)*detJm
        ENDDO
      ENDDO
      RETURN
      END
      SUBROUTINE mitc4p_kbend_nodal(X,HN,Q,Ki)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3),HN(4),Q(3,3)
      REAL*8, INTENT(OUT) :: Ki(24,24)
      REAL*8 :: N(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      REAL*8 :: detJm,detinvJm,dx(4),dy(4),B(3,24),g(2),H
      INTEGER :: i,j,nrx,nry
      Ki=0.d0
      g(1)=-1.d0/dsqrt(3.d0)
      g(2)= 1.d0/dsqrt(3.d0)
      DO j=1,2
        DO i=1,2
          CALL mitc4p_parent(g(i),g(j),X,N,dNr,dNs,Jm,invJm,
     &         detJm,detinvJm,dx,dy)
          CALL mitc4p_thickness(g(i),g(j),HN,H)
          IF(H.LE.0.d0) CALL EXIT(201)
          B=0.d0
          DO nrx=1,4
            nry=nrx+4+5*(nrx-1)
            ! Rotations rx, ry form the linear Kirchhoff bending strains.
            B(1,nry)=dx(nrx)
            B(2,nry-1)=-dy(nrx)
            B(3,nry-1)=-dx(nrx)
            B(3,nry)=dy(nrx)
          ENDDO
          Ki=Ki+MATMUL(MATMUL(TRANSPOSE(B),Q),B)*
     &         (H**3*detJm/12.d0)
        ENDDO
      ENDDO
      RETURN
      END
      SUBROUTINE mitc4p_kshear(X,Ds,Ki)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3),Ds(2,2)
      REAL*8, INTENT(OUT) :: Ki(24,24)
      REAL*8 :: N(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      REAL*8 :: detJm,detinvJm,dx(4),dy(4),g(2),A(2,24)
      REAL*8 :: C(2,24),B(2,24),D(2,24),Bs(2,24)
      REAL*8 :: Gx(24),Gy(24)
      INTEGER :: i,j,k,iw,irx,iry
      ! MITC4 edge ties: gamma_xz on r=0 and gamma_yz on s=0.
      CALL mitc4p_parent(0.d0, 1.d0,X,N,dNr,dNs,Jm,invJm,
     &     detJm,detinvJm,dx,dy)
      A=0.d0
      DO k=1,4
        iw=k+2+5*(k-1)
        irx=iw+1
        iry=iw+2
        A(1,iw)=Jm(1,1)*dx(k)+Jm(1,2)*dy(k)
        A(1,irx)=-Jm(1,2)*N(k)
        A(1,iry)= Jm(1,1)*N(k)
      ENDDO
      CALL mitc4p_parent(0.d0,-1.d0,X,N,dNr,dNs,Jm,invJm,
     &     detJm,detinvJm,dx,dy)
      C=0.d0
      DO k=1,4
        iw=k+2+5*(k-1)
        irx=iw+1
        iry=iw+2
        C(1,iw)=Jm(1,1)*dx(k)+Jm(1,2)*dy(k)
        C(1,irx)=-Jm(1,2)*N(k)
        C(1,iry)= Jm(1,1)*N(k)
      ENDDO
      CALL mitc4p_parent(-1.d0,0.d0,X,N,dNr,dNs,Jm,invJm,
     &     detJm,detinvJm,dx,dy)
      B=0.d0
      DO k=1,4
        iw=k+2+5*(k-1)
        irx=iw+1
        B(2,iw)=Jm(2,1)*dx(k)+Jm(2,2)*dy(k)
        B(2,irx)=-Jm(2,2)*N(k)
        B(2,irx+1)=Jm(2,1)*N(k)
      ENDDO
      CALL mitc4p_parent(1.d0,0.d0,X,N,dNr,dNs,Jm,invJm,
     &     detJm,detinvJm,dx,dy)
      D=0.d0
      DO k=1,4
        iw=k+2+5*(k-1)
        irx=iw+1
        D(2,iw)=Jm(2,1)*dx(k)+Jm(2,2)*dy(k)
        D(2,irx)=-Jm(2,2)*N(k)
        D(2,irx+1)=Jm(2,1)*N(k)
      ENDDO
      Ki=0.d0
      g(1)=-1.d0/dsqrt(3.d0)
      g(2)= 1.d0/dsqrt(3.d0)
      DO j=1,2
        DO i=1,2
          CALL mitc4p_parent(g(i),g(j),X,N,dNr,dNs,Jm,invJm,
     &         detJm,detinvJm,dx,dy)
          Gx=0.5d0*((1.d0+g(j))*A(1,:)+
     &         (1.d0-g(j))*C(1,:))
          Gy=0.5d0*((1.d0-g(i))*B(2,:)+
     &         (1.d0+g(i))*D(2,:))
          Bs(1,:)=invJm(1,1)*Gx+invJm(1,2)*Gy
          Bs(2,:)=invJm(2,1)*Gx+invJm(2,2)*Gy
          Ki=Ki+MATMUL(MATMUL(TRANSPOSE(Bs),Ds),Bs)*detJm
        ENDDO
      ENDDO
      RETURN
      END
      SUBROUTINE mitc4p_kshear_nodal(X,HN,GMOD,Ki)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: X(4,3),HN(4),GMOD
      REAL*8, INTENT(OUT) :: Ki(24,24)
      REAL*8 :: N(4),dNr(4),dNs(4),Jm(2,2),invJm(2,2)
      REAL*8 :: detJm,detinvJm,dx(4),dy(4),g(2),A(2,24)
      REAL*8 :: C(2,24),B(2,24),D(2,24),Bs(2,24)
      REAL*8 :: Gx(24),Gy(24),H,DS(2,2)
      INTEGER :: i,j,k,iw,irx,iry
      ! MITC4 edge ties: gamma_xz on r=0 and gamma_yz on s=0.
      CALL mitc4p_parent(0.d0, 1.d0,X,N,dNr,dNs,Jm,invJm,
     &     detJm,detinvJm,dx,dy)
      A=0.d0
      DO k=1,4
        iw=k+2+5*(k-1)
        irx=iw+1
        iry=iw+2
        A(1,iw)=Jm(1,1)*dx(k)+Jm(1,2)*dy(k)
        A(1,irx)=-Jm(1,2)*N(k)
        A(1,iry)= Jm(1,1)*N(k)
      ENDDO
      CALL mitc4p_parent(0.d0,-1.d0,X,N,dNr,dNs,Jm,invJm,
     &     detJm,detinvJm,dx,dy)
      C=0.d0
      DO k=1,4
        iw=k+2+5*(k-1)
        irx=iw+1
        iry=iw+2
        C(1,iw)=Jm(1,1)*dx(k)+Jm(1,2)*dy(k)
        C(1,irx)=-Jm(1,2)*N(k)
        C(1,iry)= Jm(1,1)*N(k)
      ENDDO
      CALL mitc4p_parent(-1.d0,0.d0,X,N,dNr,dNs,Jm,invJm,
     &     detJm,detinvJm,dx,dy)
      B=0.d0
      DO k=1,4
        iw=k+2+5*(k-1)
        irx=iw+1
        B(2,iw)=Jm(2,1)*dx(k)+Jm(2,2)*dy(k)
        B(2,irx)=-Jm(2,2)*N(k)
        B(2,irx+1)=Jm(2,1)*N(k)
      ENDDO
      CALL mitc4p_parent(1.d0,0.d0,X,N,dNr,dNs,Jm,invJm,
     &     detJm,detinvJm,dx,dy)
      D=0.d0
      DO k=1,4
        iw=k+2+5*(k-1)
        irx=iw+1
        D(2,iw)=Jm(2,1)*dx(k)+Jm(2,2)*dy(k)
        D(2,irx)=-Jm(2,2)*N(k)
        D(2,irx+1)=Jm(2,1)*N(k)
      ENDDO
      Ki=0.d0
      g(1)=-1.d0/dsqrt(3.d0)
      g(2)= 1.d0/dsqrt(3.d0)
      DO j=1,2
        DO i=1,2
          CALL mitc4p_parent(g(i),g(j),X,N,dNr,dNs,Jm,invJm,
     &         detJm,detinvJm,dx,dy)
          CALL mitc4p_thickness(g(i),g(j),HN,H)
          IF(H.LE.0.d0) CALL EXIT(201)
          DS=0.D0
          DS(1,1)=5.D0*GMOD*H/6.D0
          DS(2,2)=DS(1,1)
          Gx=0.5d0*((1.d0+g(j))*A(1,:)+
     &         (1.d0-g(j))*C(1,:))
          Gy=0.5d0*((1.d0-g(i))*B(2,:)+
     &         (1.d0+g(i))*D(2,:))
          Bs(1,:)=invJm(1,1)*Gx+invJm(1,2)*Gy
          Bs(2,:)=invJm(2,1)*Gx+invJm(2,2)*Gy
          Ki=Ki+MATMUL(MATMUL(TRANSPOSE(Bs),Ds),Bs)*detJm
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
C     MITC4+ consistent mass with the paper's bilinear local thickness.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: Xg(4,3),Rho,HN(4)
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
          mrot=Rho*h**3/12.d0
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
