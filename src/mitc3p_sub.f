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

      SUBROUTINE mitc3p_offset_transform(XG,H,OFFSET,K)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),H,OFFSET
      REAL*8, INTENT(INOUT) :: K(18,18)
      REAL*8 :: AOFF(18,18)
      CALL mitc3p_offset_matrix(XG,H,OFFSET,AOFF)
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
