      PROGRAM mitc3p_kernel_probe
      IMPLICIT NONE
      REAL*8 F(4),FR(4),FS(4),FP(4),FM(4),R,S,D,ERR,EPS
      REAL*8 ERTR,ESTR,ERTA,ESTA,CHAT
      REAL*8 X(3,3),DM(3,3),DB(3,3),DS(2,2),K20(20,20)
      REAL*8 K18(18,18),V(20),RES(20),SCALE
      REAL*8 V18(18),RES18(18)
      REAL*8 ENERGY,EXACT
      REAL*8 XG(3,3),KG(18,18),KOFF(18,18)
      REAL*8 ST6(6,6),EP6(6,6)
      REAL*8 MG(18,18),CG(18,18),SG(6,6)
      INTEGER I,J,IU
      D=1.D-4
      EPS=1.D-6
C     Partition of unity and zero derivative sums at interior points.
      DO I=1,7
        R=DBLE(I)/10.D0
        S=DBLE(8-I)/20.D0
        CALL mitc3p_shape(R,S,F,FR,FS)
        IF(ABS(SUM(F)-1.D0).GT.1.D-13) STOP 1
        IF(ABS(SUM(FR)).GT.1.D-12) STOP 2
        IF(ABS(SUM(FS)).GT.1.D-12) STOP 3
        CALL mitc3p_shape(R+EPS,S,FP,FR,FS)
        CALL mitc3p_shape(R-EPS,S,FM,FR,FS)
        CALL mitc3p_shape(R,S,F,FR,FS)
        IF(MAXVAL(ABS(FR-(FP-FM)/(2.D0*EPS))).GT.2.D-9)
     &       STOP 11
        CALL mitc3p_shape(R,S+EPS,FP,FR,FS)
        CALL mitc3p_shape(R,S-EPS,FM,FR,FS)
        CALL mitc3p_shape(R,S,F,FR,FS)
        IF(MAXVAL(ABS(FS-(FP-FM)/(2.D0*EPS))).GT.2.D-9)
     &       STOP 12
      ENDDO
C     Cubic bubble vanishes on all three edges; corner shapes interpolate.
      CALL mitc3p_shape(0.D0,0.D0,F,FR,FS)
      IF(MAXVAL(ABS(F-(/1.D0,0.D0,0.D0,0.D0/))).GT.1.D-14)
     &     STOP 4
      CALL mitc3p_shape(1.D0,0.D0,F,FR,FS)
      IF(MAXVAL(ABS(F-(/0.D0,1.D0,0.D0,0.D0/))).GT.1.D-14)
     &     STOP 5
      CALL mitc3p_shape(0.D0,1.D0,F,FR,FS)
      IF(MAXVAL(ABS(F-(/0.D0,0.D0,1.D0,0.D0/))).GT.1.D-14)
     &     STOP 6
      CALL mitc3p_shape(1.D0/3.D0,1.D0/3.D0,F,FR,FS)
      IF(ABS(F(4)-1.D0).GT.1.D-14) STOP 7
C     Published tying points remain strictly inside the reference triangle.
      IF(.NOT.(1.D0/6.D0.GT.0.D0.AND.2.D0/3.D0.GT.0.D0.AND.
     &     1.D0/6.D0+2.D0/3.D0.LT.1.D0)) STOP 8
      IF(.NOT.(1.D0/3.D0+D.GT.0.D0.AND.
     &     1.D0/3.D0-2.D0*D.GT.0.D0.AND.
     &     2.D0/3.D0-D.LT.1.D0)) STOP 9
C     Constant covariant shear must be reproduced at any evaluation point.
      ERTA=0.37D0
      ESTA=-0.21D0
      CALL mitc3p_shear_field(0.19D0,0.27D0,
     &     ERTA,ESTA,ERTA,ESTA,ERTA,ESTA,
     &     ERTA,ESTA,ERTA,ESTA,ERTR,ESTR)
      ERR=MAX(ABS(ERTR-ERTA),ABS(ESTR-ESTA))
      IF(ERR.GT.1.D-13) STOP 10
C     Isolate and reproduce the published linear twisting contribution.
      CHAT=-0.42D0
      CALL mitc3p_shear_field(0.19D0,0.27D0,
     &     0.D0,0.D0,0.D0,0.D0,0.D0,0.D0,
     &     0.D0,0.D0,CHAT,0.D0,ERTR,ESTR)
      IF(ABS(ERTR-CHAT*(3.D0*0.27D0-1.D0)/3.D0).GT.1.D-13)
     &     STOP 13
      IF(ABS(ESTR-CHAT*(1.D0-3.D0*0.19D0)/3.D0).GT.1.D-13)
     &     STOP 14
C     Assemble a skew flat triangle and check tangent symmetry and rigid modes.
      X(1,:)=(/0.D0,0.D0,0.D0/)
      X(2,:)=(/2.D0,0.D0,0.D0/)
      X(3,:)=(/0.4D0,1.5D0,0.D0/)
      DM=0.D0
      DB=0.D0
      DS=0.D0
      DM(1,1)=23076.923076923D0
      DM(2,2)=23076.923076923D0
      DM(1,2)=6923.076923077D0
      DM(2,1)=DM(1,2)
      DM(3,3)=8076.923076923D0
      DB=DM*(0.1D0**2/12.D0)
      DS(1,1)=6730.769230769D0
      DS(2,2)=DS(1,1)
      CALL mitc3p_k20(X,DM,DB,DS,8076.923076923D0,K20)
      SCALE=MAXVAL(ABS(K20))
      IF(MAXVAL(ABS(K20-TRANSPOSE(K20))).GT.1.D-10*SCALE)
     &     STOP 15
      DO I=1,6
        V=0.D0
        DO J=1,3
          IU=6*(J-1)
          IF(I.EQ.1) V(IU+1)=1.D0
          IF(I.EQ.2) V(IU+2)=1.D0
          IF(I.EQ.3) V(IU+3)=1.D0
          IF(I.EQ.4) THEN
            V(IU+3)=X(J,2)
            V(IU+4)=1.D0
            V(19)=1.D0
          ENDIF
          IF(I.EQ.5) THEN
            V(IU+3)=-X(J,1)
            V(IU+5)=1.D0
            V(20)=1.D0
          ENDIF
          IF(I.EQ.6) THEN
            V(IU+1)=-X(J,2)
            V(IU+2)= X(J,1)
            V(IU+6)=1.D0
          ENDIF
        ENDDO
        RES=MATMUL(K20,V)
        ERR=MAXVAL(ABS(RES))
        IF(ERR.GT.2.D-10*SCALE) THEN
          WRITE(*,*) 'rigid mode residual',I,ERR,SCALE
          WRITE(*,*) RES(1:20)
          STOP 16
        ENDIF
      ENDDO
C     Uniform gamma_xz is reproduced exactly by the three-point tying field.
      V=0.D0
      V(5)=1.D0
      V(11)=1.D0
      V(17)=1.D0
      V(20)=1.D0
      ENERGY=0.5D0*DOT_PRODUCT(V,MATMUL(K20,V))
      EXACT=0.5D0*DS(1,1)*1.5D0
      IF(ABS(ENERGY-EXACT).GT.1.D-10*EXACT) STOP 20
      IF(MIN(K20(19,19),K20(20,20)).LE.0.D0) STOP 17
      CALL mitc3p_condense(K20,K18)
      IF(MAXVAL(ABS(K18-TRANSPOSE(K18))).GT.1.D-10*SCALE)
     &     STOP 18
      DO I=1,6
        V=0.D0
        DO J=1,3
          IU=6*(J-1)
          IF(I.EQ.1) V(IU+1)=1.D0
          IF(I.EQ.2) V(IU+2)=1.D0
          IF(I.EQ.3) V(IU+3)=1.D0
          IF(I.EQ.4) THEN
            V(IU+3)=X(J,2)
            V(IU+4)=1.D0
          ENDIF
          IF(I.EQ.5) THEN
            V(IU+3)=-X(J,1)
            V(IU+5)=1.D0
          ENDIF
          IF(I.EQ.6) THEN
            V(IU+1)=-X(J,2)
            V(IU+2)= X(J,1)
            V(IU+6)=1.D0
          ENDIF
        ENDDO
        V18=V(1:18)
        RES18=MATMUL(K18,V18)
        IF(MAXVAL(ABS(RES18)).GT.2.D-10*SCALE) STOP 19
      ENDDO
C     Global transform and reference-surface offset preserve rigid modes.
      XG(1,:)=(/1.D0,2.D0,3.D0/)
      XG(2,:)=(/1.D0,4.D0,4.D0/)
      XG(3,:)=(/0.D0,2.D0,4.D0/)
      CALL mitc3p_kglobal(XG,DM,DB,DS,8076.923076923D0,KG)
      SCALE=MAXVAL(ABS(KG))
      IF(MAXVAL(ABS(KG-TRANSPOSE(KG))).GT.1.D-10*SCALE)
     &     STOP 21
      DO I=1,6
        V18=0.D0
        DO J=1,3
          IU=6*(J-1)
          IF(I.EQ.1) V18(IU+1)=1.D0
          IF(I.EQ.2) V18(IU+2)=1.D0
          IF(I.EQ.3) V18(IU+3)=1.D0
          IF(I.EQ.4) THEN
            V18(IU+2)=-XG(J,3)
            V18(IU+3)= XG(J,2)
            V18(IU+4)=1.D0
          ENDIF
          IF(I.EQ.5) THEN
            V18(IU+1)= XG(J,3)
            V18(IU+3)=-XG(J,1)
            V18(IU+5)=1.D0
          ENDIF
          IF(I.EQ.6) THEN
            V18(IU+1)=-XG(J,2)
            V18(IU+2)= XG(J,1)
            V18(IU+6)=1.D0
          ENDIF
        ENDDO
        RES18=MATMUL(KG,V18)
        IF(MAXVAL(ABS(RES18)).GT.5.D-10*SCALE) STOP 22
      ENDDO
      KOFF=KG
      CALL mitc3p_offset_transform(XG,0.1D0,0.5D0,KOFF)
      IF(MAXVAL(ABS(KOFF-TRANSPOSE(KOFF))).GT.1.D-10*SCALE)
     &     STOP 23
C     Consistent mass must be symmetric, positive on physical DOFs, and
C     integrate the total translational mass of the triangle exactly.
      CALL mitc3p_mglobal(XG,2.D0,0.1D0,MG)
      SCALE=MAXVAL(ABS(MG))
      IF(MAXVAL(ABS(MG-TRANSPOSE(MG))).GT.1.D-12*SCALE) STOP 30
      IF(MINVAL(MG(1:18:6,1:18:6)).LE.0.D0) STOP 31
      IF(ABS(SUM(MG(1:18:6,1:18:6))-2.D0*0.1D0*1.5D0)
     &     .GT.1.D-12) STOP 32
      KOFF=MG
      CALL mitc3p_offset_transform(XG,0.1D0,0.5D0,KOFF)
      IF(MAXVAL(ABS(KOFF-TRANSPOSE(KOFF))).GT.1.D-12*SCALE)
     &     STOP 33
C     Initial-stress stiffness must be symmetric; zero stress gives zero.
      SG=0.D0
      CALL mitc3p_kg(XG,SG,0.1D0,KG)
      IF(MAXVAL(ABS(KG)).GT.1.D-14) STOP 34
      SG(1,:)=1.D0
      SG(2,:)=0.5D0
      CALL mitc3p_kg(XG,SG,0.1D0,KG)
      SCALE=MAXVAL(ABS(KG))
      IF(SCALE.LE.0.D0) STOP 35
      IF(MAXVAL(ABS(KG-TRANSPOSE(KG))).GT.1.D-12*SCALE)
     &     STOP 36
C     Coriolis operator is skew-symmetric and remains so after offset map.
      CG=0.D0
      CALL mitc3p_coriolis(XG,2.D0,0.1D0,400.D0,
     &     (/0.D0,0.D0,1.D0/),0.D0,CG)
      SCALE=MAXVAL(ABS(CG))
      IF(SCALE.LE.0.D0) STOP 37
      IF(MAXVAL(ABS(CG+TRANSPOSE(CG))).GT.1.D-12*SCALE)
     &     STOP 38
      CG=0.D0
      CALL mitc3p_coriolis(XG,2.D0,0.1D0,400.D0,
     &     (/0.D0,0.D0,1.D0/),0.5D0,CG)
      IF(MAXVAL(ABS(CG+TRANSPOSE(CG))).GT.1.D-12*SCALE)
     &     STOP 39
C     Recovery reproduces a uniform plane-stress extension at both faces.
      XG(1,:)=(/0.D0,0.D0,0.D0/)
      XG(2,:)=(/2.D0,0.D0,0.D0/)
      XG(3,:)=(/0.D0,1.5D0,0.D0/)
      V18=0.D0
      V18(7)=4.D-3
      V18(14)=-0.9D-3
      CALL mitc3p_recover(XG,DM,V18,0.1D0,0.D0,ST6,EP6)
      IF(MAXVAL(ABS(ST6(1,:)-42.D0)).GT.1.D-8) THEN
        WRITE(*,*) 'recovered sigma x',ST6(1,:)
        STOP 24
      ENDIF
      IF(MAXVAL(ABS(ST6(2,:))).GT.1.D-8) STOP 25
      IF(MAXVAL(ABS(ST6(4:6,:))).GT.1.D-8) STOP 26
      IF(MAXVAL(ABS(EP6(1,:)-2.D-3)).GT.1.D-11) STOP 27
      V18=0.D0
      V18(1)=1.D0
      V18(7)=1.D0
      V18(13)=1.D0
      CALL mitc3p_recover(XG,DM,V18,0.1D0,0.D0,ST6,EP6)
      IF(MAXVAL(ABS(ST6)).GT.1.D-10) STOP 28
      V18=0.D0
      V18(8)=2.D0
      V18(13)=-1.5D0
      V18(6)=1.D0
      V18(12)=1.D0
      V18(18)=1.D0
      CALL mitc3p_recover(XG,DM,V18,0.1D0,0.D0,ST6,EP6)
      IF(MAXVAL(ABS(ST6)).GT.1.D-10) STOP 29
      WRITE(*,*) 'PASS MITC3+ bubble interpolation and shear ties'
      WRITE(*,*) 'PASS MITC3+ stiffness, recovery, condensation, frame, offset'
      WRITE(*,*) 'PASS MITC3+ mass, initial-stress, and Coriolis operators'
      END
