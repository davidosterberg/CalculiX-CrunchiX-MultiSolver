      PROGRAM mitc3p_kernel_probe
      IMPLICIT NONE
      REAL*8 GDRILL
      REAL*8 F(4),FR(4),FS(4),FP(4),FM(4),R,S,D,ERR,EPS
      REAL*8 ERTR,ESTR,ERTA,ESTA,CHAT
      REAL*8 X(3,3),DM(3,3),DB(3,3),DS(2,2),K20(20,20)
      REAL*8 K18(18,18),V(20),RES(20),SCALE
      REAL*8 V18(18),RES18(18)
      REAL*8 RCOND(18),DBUB(2),RTEST(20),KCOND(18,18)
      REAL*8 ENERGY,EXACT
      REAL*8 XG(3,3),KG(18,18),KOFF(18,18)
      REAL*8 ST6(6,6),EP6(6,6)
      REAL*8 STMID6(6,3)
      REAL*8 MG(18,18),CG(18,18),SG(6,6)
      REAL*8 VN(3),V1(3),V2(3),VNEW(3)
      REAL*8 GCV(3,3),DU(3,3),ALPHA4(4),BETA4(4)
      REAL*8 VN4(3,4),V14(3,4),V24(3,4),ESTRAIN(6)
      REAL*8 BMAT(6,20),EPLUS(6),EMINUS(6),ALPHASAVE
      REAL*8 BMAT0(6,20),U3SAVE,ROTSAVE
      REAL*8 ENMAT,ENPLUS,ENMINUS,STRESS5(5),FINT20(20)
      REAL*8 KMAT20(20,20),ROTBASE
      REAL*8 FBASE(20)
      REAL*8 ROTMAT(3,3),SBASEMAT(3,3),SRMAT(3,3)
      REAL*8 VMBASE,VMROT
      REAL*8 HSTRAIN(6,20,20),BPLUS(6,20),BMINUS(6,20)
      REAL*8 HRTIEPROBE(6,20,20),HSTIEPROBE(6,20,20)
      REAL*8 KDIRPROBE(20,20),KGREFPROBE(20,20)
      REAL*8 KGEO(20,20),KFULL(20,20)
      REAL*8 STRESSBASE(5)
      REAL*8 VBUB(3),VBPLUS(3),VBMINUS(3),VBSAVE(3),VZERO(3)
      REAL*8 VB1(3),VB2(3),VBP(3),VBN(3),VBC(3)
      REAL*8 EB0(6),EBAP(6),EBAM(6),EBBP(6),EBBM(6)
      REAL*8 EBPP(6),EBPM(6),EBMP(6),EBMM(6),HBFD(6)
      REAL*8 EPP(6),EPM(6),EMP(6),EMM(6)
      REAL*8 XFLAT(3,3),UZERO(3,3),RZERO(3,3),EBUB
      REAL*8 FBUB(20),KMBUB(20,20),KFBUB(20,20)
      REAL*8 FBUB0(20)
      REAL*8 KFBUB0(20,20),ENBASE
      REAL*8 FBO(20),FBMOPT(20)
      REAL*8 KBBPROBE(2,2),EFORCEONLY,THESSTIME
      REAL*8 TSTRAINPROBE,TMATERIALPROBE,TGEOPROBE
      REAL*8 EPPB,EPMB,EMPB,EMMB
      REAL*8 VNBASE(3),FBP(20),FBM(20),FDFB(20,20)
      REAL*8 F18B(18),K18B(18,18),VBOUT(3)
      REAL*8 SCOM(3,2),SBAS(3,2),STRIAL(3,2),SSAVE(3,2)
      REAL*8 ENAP,ENAM,ENBP,ENBM,ENPP,ENPM,ENMP,ENMM
      REAL*8 EFULL,FFULL(20),KINTMAT(20,20),KINTFULL(20,20)
      REAL*8 KINTFD(20,20),FIP(20),FIM(20)
      REAL*8 EINTEG,FEL(20),KEL(20,20)
      REAL*8 KBASE(20,20),KFD(20,20),FPLUS20(20),FMINUS20(20)
      REAL*8 HN3(3),HLOCAL
      REAL*8 ROTV(3),DV(3,3),VPLUS(3),VMINUS(3),VSTATE(3)
      REAL*8 HESS3(3,3,3),DVP(3,3),DVM(3,3)
      REAL*8 ROTA(3),ROTB(3),RVA(3),RVB(3),RVC(3)
      REAL*8 CA(3,3),CB(3,3),CC(3,3),VC(3),VSEQ(3)
      REAL*8 ROT3(3,3),U3(3,3),C3(3,3),E6(6),AXIS3(3)
      REAL*8 FMAP18(18),KMAP18(18,18),FAP18(18),FAM18(18)
      REAL*8 KTMP18(18,18),ROTSAV3(3,3),ROTPERT3(3,3),DUSAV3(3,3)
      REAL*8 DMSAVE3(3,3),DBSAVE3(3,3),DSSAVE3(2,2)
      REAL*8 QMAT3(3,3),ST6N(6,6),EP6N(6,6)
      REAL*8 DELT3(3),ROTNEW3(3),VBASE3(3),VOUT3(3)
      INTEGER I,J,IU,IDOF,INODE,ICOMP,K,IBUB,LOC(2),NITER,IFAIL
      HN3=(/1.D0,2.D0,4.D0/)
      CALL mitc3p_thickness(0.D0,0.D0,HN3,HLOCAL)
      IF(ABS(HLOCAL-1.D0).GT.1.D-14) STOP 99
      CALL mitc3p_thickness(1.D0,0.D0,HN3,HLOCAL)
      IF(ABS(HLOCAL-2.D0).GT.1.D-14) STOP 100
      CALL mitc3p_thickness(0.D0,1.D0,HN3,HLOCAL)
      IF(ABS(HLOCAL-4.D0).GT.1.D-14) STOP 101
      CALL mitc3p_thickness(1.D0/3.D0,1.D0/3.D0,HN3,HLOCAL)
      IF(ABS(HLOCAL-7.D0/3.D0).GT.1.D-14) STOP 102
      D=1.D-4
      SCOM(:,1)=(/0.D0,0.D0,1.D0/)
      SCOM(:,2)=(/1.D0,0.D0,0.D0/)
      SSAVE=SCOM
      CALL mitc_state_begin(3,2,SCOM,SBAS,STRIAL)
      IF(MAXVAL(ABS(SBAS-SCOM)).GT.0.D0.OR.
     &     MAXVAL(ABS(STRIAL-SCOM)).GT.0.D0) STOP 95
      STRIAL(:,1)=(/0.1D0,0.D0,0.995D0/)
      CALL mitc_state_reject(3,2,SCOM,SBAS,STRIAL)
      IF(MAXVAL(ABS(SCOM-SSAVE)).GT.0.D0.OR.
     &     MAXVAL(ABS(STRIAL-SSAVE)).GT.0.D0) STOP 96
      CALL mitc_state_begin(3,2,SCOM,SBAS,STRIAL)
      STRIAL(:,2)=(/0.D0,0.2D0,0.98D0/)
      CALL mitc_state_accept(3,2,SCOM,SBAS,STRIAL)
      IF(MAXVAL(ABS(SCOM-STRIAL)).GT.0.D0.OR.
     &     MAXVAL(ABS(SBAS-STRIAL)).GT.0.D0) STOP 97
      STRIAL=0.D0
      CALL mitc_state_begin(3,2,SCOM,SBAS,STRIAL)
      IF(MAXVAL(ABS(STRIAL-SCOM)).GT.0.D0) STOP 98
      VZERO=0.D0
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
C     Incremental director rotations use the current director frame and
C     preserve director length for finite rotations.
      VN=(/0.D0,0.D0,1.D0/)
      V1=(/1.D0,0.D0,0.D0/)
      V2=(/0.D0,1.D0,0.D0/)
      CALL mitc3p_rotate_director(VN,V1,V2,0.5D0*3.141592653589793D0,
     &     0.D0,VNEW)
      IF(MAXVAL(ABS(VNEW-(/0.D0,-1.D0,0.D0/))).GT.1.D-13)
     &     STOP 40
      CALL mitc3p_rotate_director(VN,V1,V2,0.D0,
     &     0.5D0*3.141592653589793D0,VNEW)
      IF(MAXVAL(ABS(VNEW-(/1.D0,0.D0,0.D0/))).GT.1.D-13)
     &     STOP 41
      CALL mitc3p_rotate_director(VN,V1,V2,0.7D0,-0.4D0,VNEW)
      IF(ABS(DOT_PRODUCT(VNEW,VNEW)-1.D0).GT.1.D-13) STOP 42
C     Total-rotation-vector reconstruction follows CalculiX's exp map;
C     its analytical director derivative agrees with centered differences.
      ROTV=(/0.31D0,-0.22D0,0.17D0/)
      CALL mitc3p_director_state(VN,ROTV,VSTATE,DV)
      IF(ABS(DOT_PRODUCT(VSTATE,VSTATE)-1.D0).GT.1.D-13) STOP 46
      ROTV(2)=ROTV(2)+1.D-7
      CALL mitc3p_director_state(VN,ROTV,VPLUS,DV)
      ROTV(2)=ROTV(2)-2.D-7
      CALL mitc3p_director_state(VN,ROTV,VMINUS,DV)
      ROTV(2)=ROTV(2)+1.D-7
      CALL mitc3p_director_state(VN,ROTV,VSTATE,DV)
      IF(MAXVAL(ABS((VPLUS-VMINUS)/2.D-7-DV(:,2))).GT.2.D-9)
     &     STOP 47
      CALL mitc3p_director_hessian(VN,ROTV,HESS3)
      DO I=1,3
        ROTA=ROTV
        ROTA(I)=ROTA(I)+1.D-6
        CALL mitc3p_director_state(VN,ROTA,VPLUS,DVP)
        ROTA(I)=ROTV(I)-1.D-6
        CALL mitc3p_director_state(VN,ROTA,VMINUS,DVM)
        DO J=1,3
          IF(MAXVAL(ABS((DVP(:,J)-DVM(:,J))/2.D-6-
     &         HESS3(:,J,I))).GT.2.D-8) STOP 58
        ENDDO
      ENDDO
C     Two noncommuting increments collapse to the same director when
C     represented by CalculiX's composed total rotation vector.
      ROTA=(/0.43D0,-0.16D0,0.08D0/)
      ROTB=(/-0.11D0,0.37D0,0.24D0/)
      CALL rotationvectorinv(CA,ROTA)
      CALL rotationvectorinv(CB,ROTB)
      CC=MATMUL(CB,CA)
      CALL rotationvector(CC,RVC)
      CALL mitc3p_director_state(VN,ROTA,VSEQ,DV)
      VSEQ=MATMUL(CB,VSEQ)
      CALL mitc3p_director_state(VN,RVC,VC,DV)
      IF(MAXVAL(ABS(VC-VSEQ)).GT.2.D-13) STOP 48
C     The bubble's two local increments update its stored director in the
C     convected frame; reversing noncommuting increments changes the state.
      CALL mitc3p_bubble_frame(VN,V1,V2)
      IF(ABS(DOT_PRODUCT(VN,V1)).GT.1.D-13.OR.
     &     ABS(DOT_PRODUCT(VN,V2)).GT.1.D-13.OR.
     &     ABS(DOT_PRODUCT(V1,V2)).GT.1.D-13) STOP 66
      IF(ABS(DOT_PRODUCT(V1,V1)-1.D0).GT.1.D-13.OR.
     &     ABS(DOT_PRODUCT(V2,V2)-1.D0).GT.1.D-13) STOP 67
      CALL mitc3p_bubble_update(VN,0.31D0,-0.17D0,VPLUS)
      CALL mitc3p_rotate_director(VN,V1,V2,0.31D0,-0.17D0,VMINUS)
      IF(MAXVAL(ABS(VPLUS-VMINUS)).GT.1.D-14) STOP 68
      CALL mitc3p_bubble_update(VPLUS,-0.22D0,0.28D0,VSEQ)
      CALL mitc3p_bubble_update(VN,-0.22D0,0.28D0,VPLUS)
      CALL mitc3p_bubble_update(VPLUS,0.31D0,-0.17D0,VMINUS)
      IF(MAXVAL(ABS(VSEQ-VMINUS)).LT.1.D-5) STOP 69
      IF(ABS(DOT_PRODUCT(VSEQ,VSEQ)-1.D0).GT.2.D-13.OR.
     &     ABS(DOT_PRODUCT(VMINUS,VMINUS)-1.D0).GT.2.D-13)
     &     STOP 70
C     A uniform incremental translation has zero covariant strain.
      GCV=0.D0
      GCV(1,1)=1.D0
      GCV(2,2)=1.D0
      GCV(3,3)=0.05D0
      DU(1,:)=0.12D0
      DU(2,:)=-0.08D0
      DU(3,:)=0.03D0
      ALPHA4=0.D0
      BETA4=0.D0
      VN4(1,:)=0.D0
      VN4(2,:)=0.D0
      VN4(3,:)=1.D0
      V14(1,:)=1.D0
      V14(2:3,:)=0.D0
      V24(1,:)=0.D0
      V24(2,:)=1.D0
      V24(3,:)=0.D0
      CALL mitc3p_tl_increment(0.23D0,0.31D0,0.4D0,0.1D0,
     &     GCV,DU,ALPHA4,BETA4,VN4,V14,V24,ESTRAIN,BMAT)
      IF(MAXVAL(ABS(ESTRAIN)).GT.1.D-13) STOP 43
C     A small rigid rotation about x is strain-free to the retained
C     quadratic director-increment order.
      EPS=1.D-4
      DU=0.D0
      DU(2,3)=COS(EPS)-1.D0
      DU(3,3)=SIN(EPS)
      ALPHA4=EPS
      CALL mitc3p_tl_increment(0.23D0,0.31D0,0.4D0,0.1D0,
     &     GCV,DU,ALPHA4,BETA4,VN4,V14,V24,ESTRAIN,BMAT)
      IF(MAXVAL(ABS(ESTRAIN)).GT.2.D-12) STOP 44
C     The analytical strain variation matches a centered difference for
C     a corner director-rotation degree of freedom.
      ALPHASAVE=ALPHA4(2)
      ALPHA4(2)=ALPHASAVE+1.D-7
      CALL mitc3p_tl_increment(0.23D0,0.31D0,0.4D0,0.1D0,
     &     GCV,DU,ALPHA4,BETA4,VN4,V14,V24,EPLUS,BMAT)
      ALPHA4(2)=ALPHASAVE-1.D-7
      CALL mitc3p_tl_increment(0.23D0,0.31D0,0.4D0,0.1D0,
     &     GCV,DU,ALPHA4,BETA4,VN4,V14,V24,EMINUS,BMAT)
      ALPHA4(2)=ALPHASAVE
      CALL mitc3p_tl_increment(0.23D0,0.31D0,0.4D0,0.1D0,
     &     GCV,DU,ALPHA4,BETA4,VN4,V14,V24,ESTRAIN,BMAT)
      IF(MAXVAL(ABS((EPLUS-EMINUS)/2.D-7-BMAT(:,10))).GT.2.D-9)
     &     STOP 45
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
      RTEST=(/(0.03D0*DBLE(I),I=1,20)/)
      CALL mitc3p_condense_residual(K20,RTEST,RCOND,KCOND,DBUB)
      IF(MAXVAL(ABS(KCOND-K18)).GT.1.D-12*SCALE) STOP 63
      IF(MAXVAL(ABS(RTEST(19:20)+
     &     MATMUL(K20(19:20,19:20),DBUB))).GT.1.D-12*SCALE)
     &     STOP 64
      IF(MAXVAL(ABS(RCOND-(RTEST(1:18)+
     &     MATMUL(K20(1:18,19:20),DBUB)))).GT.1.D-12*SCALE)
     &     STOP 65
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
C     Linear stiffness profile preserves the uniform MITC3+ kernel.
      DMSAVE3=DM
      DBSAVE3=DB
      DSSAVE3=DS
      DM=0.D0
      DM(1,1)=210000.D0/(1.D0-0.3D0**2)
      DM(1,2)=0.3D0*DM(1,1)
      DM(2,1)=DM(1,2)
      DM(2,2)=DM(1,1)
      DM(3,3)=210000.D0/(2.D0*(1.D0+0.3D0))
      DB=(2.D0**3/12.D0)*DM
      DS=0.D0
      DS(1,1)=5.D0*DM(3,3)*2.D0/6.D0
      DS(2,2)=DS(1,1)
      DM=2.D0*DM
      HN3=2.D0
      CALL mitc3p_drill_gamma(XG,HN3,DM(3,3)/2.D0,GDRILL)
      CALL mitc3p_kglobal(XG,DM,DB,DS,GDRILL,KG)
      CALL mitc3p_kglobal_nodal(XG,HN3,210000.D0,0.3D0,KOFF)
      IF(MAXVAL(ABS(KG-KOFF)).GT.1.D-11*
     &     MAXVAL(ABS(KG))) THEN
        WRITE(*,*) 'uniform nodal stiffness difference',
     &       MAXVAL(ABS(KG-KOFF)),MAXVAL(ABS(KG))
        STOP 111
      ENDIF
      HN3=(/1.D0,2.D0,4.D0/)
      CALL mitc3p_kglobal_nodal(XG,HN3,210000.D0,0.3D0,KOFF)
      IF(MAXVAL(ABS(KG-KOFF)).LT.1.D-8*
     &     MAXVAL(ABS(KG))) STOP 112
      DM=DMSAVE3
      DB=DBSAVE3
      DS=DSSAVE3
      QMAT3=0.D0
      QMAT3(1,1)=210000.D0/(1.D0-0.3D0**2)
      QMAT3(1,2)=0.3D0*QMAT3(1,1)
      QMAT3(2,1)=QMAT3(1,2)
      QMAT3(2,2)=QMAT3(1,1)
      QMAT3(3,3)=210000.D0/(2.D0*(1.D0+0.3D0))
      DO I=1,18
        V18(I)=SIN(DBLE(I))
      ENDDO
      HN3=2.D0
      CALL mitc3p_recover(XG,QMAT3,V18,2.D0,0.25D0,ST6,EP6)
      CALL mitc3p_recover_nodal(XG,QMAT3,V18,HN3,0.25D0,
     &     ST6N,EP6N)
      IF(MAXVAL(ABS(ST6-ST6N)).GT.1.D-11*
     &     MAXVAL(ABS(ST6))) STOP 113
      IF(MAXVAL(ABS(EP6-EP6N)).GT.1.D-11*
     &     MAXVAL(ABS(EP6))) STOP 114
      HN3=(/1.D0,2.D0,4.D0/)
      CALL mitc3p_recover_nodal(XG,QMAT3,V18,HN3,0.25D0,
     &     ST6N,EP6N)
      IF(MAXVAL(ABS(ST6-ST6N)).LT.1.D-8*
     &     MAXVAL(ABS(ST6))) STOP 115
C     Constant nodal thickness reproduces the legacy mass exactly.
      HN3=2.D0
      CALL mitc3p_mglobal(XG,7.D0,2.D0,MG)
      CALL mitc3p_mglobal_nodal(XG,7.D0,HN3,CG)
      IF(MAXVAL(ABS(MG-CG)).GT.1.D-12*MAXVAL(ABS(MG))) STOP 103
C     Variable thickness integrates to area times the nodal mean.
      HN3=(/1.D0,2.D0,4.D0/)
      CALL mitc3p_mglobal_nodal(XG,7.D0,HN3,CG)
      SCALE=0.D0
      DO I=1,3
        DO J=1,3
          SCALE=SCALE+CG(6*(I-1)+1,6*(J-1)+1)
        ENDDO
      ENDDO
      IF(ABS(SCALE-24.5D0).GT.1.D-10) STOP 104
C     The nodal initial-stress operator matches its uniform counterpart.
      ST6=0.D0
      ST6(1,:)=3.D0
      ST6(2,:)=-1.D0
      ST6(4,:)=0.4D0
      HN3=2.D0
      CALL mitc3p_kg(XG,ST6,2.D0,KG)
      CALL mitc3p_kg_nodal(XG,ST6,HN3,KOFF)
      IF(MAXVAL(ABS(KG-KOFF)).GT.1.D-12*
     &     MAXVAL(ABS(KG))) STOP 105
      HN3=(/1.D0,2.D0,4.D0/)
      CALL mitc3p_kg_nodal(XG,ST6,HN3,KOFF)
      IF(MAXVAL(ABS(KG-KOFF)).LT.1.D-8*
     &     MAXVAL(ABS(KG))) STOP 106
      IF(MAXVAL(ABS(KOFF-TRANSPOSE(KOFF))).GT.1.D-12*
     &     MAXVAL(ABS(KOFF))) STOP 107
      HN3=2.D0
      CALL mitc3p_probe_offset()
      CALL mitc3p_offset_matrix(XG,2.D0,0.25D0,KG)
      CALL mitc3p_offset_matrix_nodal(XG,HN3,0.25D0,KOFF)
      IF(MAXVAL(ABS(KG-KOFF)).GT.1.D-14) STOP 108
      HN3=2.D0
      CG=0.D0
      CALL mitc3p_coriolis(XG,7.D0,2.D0,4.D0,
     &     (/0.D0,0.D0,1.D0/),0.D0,CG)
      MG=0.D0
      CALL mitc3p_coriolis_nodal(XG,7.D0,HN3,4.D0,
     &     (/0.D0,0.D0,1.D0/),0.D0,MG)
      IF(MAXVAL(ABS(CG-MG)).GT.1.D-12*
     &     MAXVAL(ABS(CG))) STOP 109
      HN3=(/1.D0,2.D0,4.D0/)
      MG=0.D0
      CALL mitc3p_coriolis_nodal(XG,7.D0,HN3,4.D0,
     &     (/0.D0,0.D0,1.D0/),0.D0,MG)
      IF(MAXVAL(ABS(CG-MG)).LT.1.D-8*
     &     MAXVAL(ABS(CG))) STOP 110
C     Total-current-configuration strain is objective under a large rigid
C     rotation of the flat element, including its director field.
      AXIS3=(/0.3D0,-0.4D0,0.5D0/)
      AXIS3=AXIS3/SQRT(DOT_PRODUCT(AXIS3,AXIS3))
      ROTV=1.2D0*AXIS3
      CALL rotationvectorinv(C3,ROTV)
      DO I=1,3
        ROT3(:,I)=ROTV
        U3(:,I)=MATMUL(C3,XG(I,:))-XG(I,:)
      ENDDO
      CALL mitc3p_tl_drilling_force(XG,U3,ROT3,8076.923076923D0,
     &     F18B)
      IF(MAXVAL(ABS(F18B)).GT.1.D-5) THEN
        WRITE(*,*) 'finite rigid-rotation drilling force',
     &       MAXVAL(ABS(F18B))
        STOP 110
      ENDIF
      DU=0.D0
      ROT3=0.D0
      DO I=1,3
        DU(:,I)=1.D-4*(/DBLE(I),-0.5D0*DBLE(I),
     &       0.25D0*DBLE(I)/)
        ROT3(:,I)=1.D-4*(/0.2D0*DBLE(I),-0.3D0*DBLE(I),
     &       0.4D0*DBLE(I)/)
        V18(6*(I-1)+1:6*(I-1)+3)=DU(:,I)
        V18(6*(I-1)+4:6*(I-1)+6)=ROT3(:,I)
      ENDDO
      CALL mitc3p_tl_drilling_force(XG,DU,ROT3,8076.923076923D0,
     &     F18B)
      CALL mitc3p_kglobal(XG,DM,DB,DS,8076.923076923D0,KG)
      CALL mitc3p_kglobal(XG,DM,DB,DS,0.D0,KOFF)
      FAP18=MATMUL(KG-KOFF,V18)
      IF(MAXVAL(ABS(F18B-FAP18)).GT.
     &     5.D-4*MAXVAL(ABS(FAP18))+1.D-8) THEN
        WRITE(*,*) 'linear drilling tangent mismatch',
     &       MAXVAL(ABS(F18B-FAP18)),MAXVAL(ABS(FAP18))
        STOP 111
      ENDIF
      ROTV=1.2D0*AXIS3
      CALL rotationvectorinv(C3,ROTV)
      DO I=1,3
        ROT3(:,I)=ROTV
        U3(:,I)=MATMUL(C3,XG(I,:))-XG(I,:)
      ENDDO
      DO I=1,3
        CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &       0.21D0,0.32D0,-1.D0+DBLE(I-1),E6,BMAT,VZERO)
        IF(MAXVAL(ABS(E6)).GT.2.D-13) STOP 49
      ENDDO
      ALPHASAVE=ROT3(1,1)
      ROT3(1,1)=ALPHASAVE+1.D-6
      CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,EPLUS,BMAT,VZERO)
      ROT3(1,1)=ALPHASAVE-1.D-6
      CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,EMINUS,BMAT,VZERO)
      ROT3(1,1)=ALPHASAVE
      CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,E6,BMAT,VZERO)
      IF(MAXVAL(ABS((EPLUS-EMINUS)/2.D-6-BMAT(:,4))).GT.2.D-9)
     &     STOP 50
      BMAT0=BMAT
      DO IDOF=1,18
        INODE=(IDOF-1)/6+1
        ICOMP=MOD(IDOF-1,6)+1
        IF(ICOMP.LE.3) THEN
          U3SAVE=U3(ICOMP,INODE)
          U3(ICOMP,INODE)=U3SAVE+1.D-6
        ELSE
          K=ICOMP-3
          ROTSAVE=ROT3(K,INODE)
          ROT3(K,INODE)=ROTSAVE+1.D-6
        ENDIF
        CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &       0.21D0,0.32D0,0.25D0,EPLUS,BMAT,VZERO)
        IF(ICOMP.LE.3) THEN
          U3(ICOMP,INODE)=U3SAVE-1.D-6
        ELSE
          ROT3(K,INODE)=ROTSAVE-1.D-6
        ENDIF
        CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &       0.21D0,0.32D0,0.25D0,EMINUS,BMAT,VZERO)
        IF(ICOMP.LE.3) THEN
          U3(ICOMP,INODE)=U3SAVE
        ELSE
          ROT3(K,INODE)=ROTSAVE
        ENDIF
        IF(MAXVAL(ABS((EPLUS-EMINUS)/2.D-6-
     &       BMAT0(:,IDOF))).GT.2.D-8) THEN
          WRITE(*,*) 'assumed-current B column',IDOF
          STOP 51
        ENDIF
      ENDDO
      U3(1,2)=U3(1,2)+0.01D0
      ROT3(:,1)=ROT3(:,1)+(/0.13D0,-0.09D0,0.07D0/)
      CALL mitc3p_tl_assumed_hessian(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,HSTRAIN,VZERO)
      DO IDOF=1,18
        INODE=(IDOF-1)/6+1
        ICOMP=MOD(IDOF-1,6)+1
        IF(ICOMP.LE.3) THEN
          U3SAVE=U3(ICOMP,INODE)
          U3(ICOMP,INODE)=U3SAVE+1.D-6
        ELSE
          K=ICOMP-3
          ROTSAVE=ROT3(K,INODE)
          ROT3(K,INODE)=ROTSAVE+1.D-6
        ENDIF
        CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &       0.21D0,0.32D0,0.25D0,EPLUS,BPLUS,VZERO)
        IF(ICOMP.LE.3) THEN
          U3(ICOMP,INODE)=U3SAVE-1.D-6
        ELSE
          ROT3(K,INODE)=ROTSAVE-1.D-6
        ENDIF
        CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &       0.21D0,0.32D0,0.25D0,EMINUS,BMINUS,VZERO)
        IF(ICOMP.LE.3) THEN
          U3(ICOMP,INODE)=U3SAVE
        ELSE
          ROT3(K,INODE)=ROTSAVE
        ENDIF
        IF(MAXVAL(ABS((BPLUS-BMINUS)/2.D-6-
     &       HSTRAIN(:,:,IDOF))).GT.5.D-8) THEN
          WRITE(*,*) 'assumed-current Hessian column',IDOF,
     &         MAXVAL(ABS((BPLUS-BMINUS)/2.D-6-
     &         HSTRAIN(:,:,IDOF)))
          STOP 59
        ENDIF
      ENDDO
      U3(1,2)=U3(1,2)-0.01D0
      ROT3(:,1)=ROT3(:,1)-(/0.13D0,-0.09D0,0.07D0/)
      CALL mitc3p_bubble_update(VN,0.19D0,-0.12D0,VBUB)
      CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,E6,BMAT,VBUB)
      CALL mitc3p_tl_assumed_hessian(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,HSTRAIN,VBUB)
      BMAT0=BMAT
      DO IDOF=1,18
        INODE=(IDOF-1)/6+1
        ICOMP=MOD(IDOF-1,6)+1
        IF(ICOMP.LE.3) THEN
          U3SAVE=U3(ICOMP,INODE)
          U3(ICOMP,INODE)=U3SAVE+1.D-6
        ELSE
          K=ICOMP-3
          ROTSAVE=ROT3(K,INODE)
          ROT3(K,INODE)=ROTSAVE+1.D-6
        ENDIF
        CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &       0.21D0,0.32D0,0.25D0,EPLUS,BPLUS,VBUB)
        IF(ICOMP.LE.3) THEN
          U3(ICOMP,INODE)=U3SAVE-1.D-6
        ELSE
          ROT3(K,INODE)=ROTSAVE-1.D-6
        ENDIF
        CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &       0.21D0,0.32D0,0.25D0,EMINUS,BMINUS,VBUB)
        IF(ICOMP.LE.3) THEN
          U3(ICOMP,INODE)=U3SAVE
        ELSE
          ROT3(K,INODE)=ROTSAVE
        ENDIF
        IF(MAXVAL(ABS((BPLUS-BMINUS)/2.D-6-
     &       HSTRAIN(:,:,IDOF))).GT.7.D-8) THEN
          WRITE(*,*) 'bubble-state corner Hessian column',IDOF,
     &         MAXVAL(ABS((BPLUS-BMINUS)/2.D-6-
     &         HSTRAIN(:,:,IDOF)))
          STOP 71
        ENDIF
      ENDDO
      CALL mitc3p_bubble_update(VBUB,1.D-6,0.D0,VBPLUS)
      CALL mitc3p_bubble_update(VBUB,-1.D-6,0.D0,VBMINUS)
      CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,EPLUS,BMAT,VBPLUS)
      CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,EMINUS,BMAT,VBMINUS)
      IF(MAXVAL(ABS((EPLUS-EMINUS)/2.D-6-BMAT0(:,19))).GT.2.D-8)
     &     STOP 72
      CALL mitc3p_bubble_update(VBUB,0.D0,1.D-6,VBPLUS)
      CALL mitc3p_bubble_update(VBUB,0.D0,-1.D-6,VBMINUS)
      CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,EPLUS,BMAT,VBPLUS)
      CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,EMINUS,BMAT,VBMINUS)
      IF(MAXVAL(ABS((EPLUS-EMINUS)/2.D-6-BMAT0(:,20))).GT.2.D-8)
     &     STOP 73
C     Bubble Hessian block: keep the base convected frame fixed while
C     perturbing its two local incremental rotation coordinates.
      CALL mitc3p_bubble_frame(VBUB,VB1,VB2)
      CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,EB0,BMAT,VBUB)
      CALL mitc3p_rotate_director(VBUB,VB1,VB2,1.D-4,0.D0,VBP)
      CALL mitc3p_rotate_director(VBUB,VB1,VB2,-1.D-4,0.D0,VBN)
      CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,EBAP,BMAT,VBP)
      CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,EBAM,BMAT,VBN)
      HBFD=(EBAP-2.D0*EB0+EBAM)/(1.D-8)
      IF(MAXVAL(ABS(HBFD-HSTRAIN(:,19,19))).GT.2.D-5) THEN
        WRITE(*,*) 'bubble alpha-alpha Hessian',HBFD
        WRITE(*,*) HSTRAIN(:,19,19)
        STOP 74
      ENDIF
      CALL mitc3p_rotate_director(VBUB,VB1,VB2,0.D0,1.D-4,VBP)
      CALL mitc3p_rotate_director(VBUB,VB1,VB2,0.D0,-1.D-4,VBN)
      CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,EBBP,BMAT,VBP)
      CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,EBBM,BMAT,VBN)
      HBFD=(EBBP-2.D0*EB0+EBBM)/(1.D-8)
      IF(MAXVAL(ABS(HBFD-HSTRAIN(:,20,20))).GT.2.D-5)
     &     STOP 75
      CALL mitc3p_rotate_director(VBUB,VB1,VB2,1.D-4,1.D-4,VBC)
      CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,EBPP,BMAT,VBC)
      CALL mitc3p_rotate_director(VBUB,VB1,VB2,1.D-4,-1.D-4,VBC)
      CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,EBPM,BMAT,VBC)
      CALL mitc3p_rotate_director(VBUB,VB1,VB2,-1.D-4,1.D-4,VBC)
      CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,EBMP,BMAT,VBC)
      CALL mitc3p_rotate_director(VBUB,VB1,VB2,-1.D-4,-1.D-4,VBC)
      CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,EBMM,BMAT,VBC)
      HBFD=(EBPP-EBPM-EBMP+EBMM)/(4.D-8)
      IF(MAXVAL(ABS(HBFD-HSTRAIN(:,19,20))).GT.2.D-5)
     &     STOP 76
      DO I=1,6
        IF(MAXVAL(ABS(HSTRAIN(I,:,:)-
     &       TRANSPOSE(HSTRAIN(I,:,:)))).GT.2.D-12) STOP 77
      ENDDO
      DO IBUB=19,20
        DO IDOF=1,18
          IF(IBUB.EQ.19) THEN
            CALL probe_bubble_eval(XG,U3,ROT3,VBUB,VB1,VB2,IDOF,
     &           1.D-4,1.D-4,0.D0,EPP)
            CALL probe_bubble_eval(XG,U3,ROT3,VBUB,VB1,VB2,IDOF,
     &           1.D-4,-1.D-4,0.D0,EPM)
            CALL probe_bubble_eval(XG,U3,ROT3,VBUB,VB1,VB2,IDOF,
     &           -1.D-4,1.D-4,0.D0,EMP)
            CALL probe_bubble_eval(XG,U3,ROT3,VBUB,VB1,VB2,IDOF,
     &           -1.D-4,-1.D-4,0.D0,EMM)
          ELSE
            CALL probe_bubble_eval(XG,U3,ROT3,VBUB,VB1,VB2,IDOF,
     &           1.D-4,0.D0,1.D-4,EPP)
            CALL probe_bubble_eval(XG,U3,ROT3,VBUB,VB1,VB2,IDOF,
     &           1.D-4,0.D0,-1.D-4,EPM)
            CALL probe_bubble_eval(XG,U3,ROT3,VBUB,VB1,VB2,IDOF,
     &           -1.D-4,0.D0,1.D-4,EMP)
            CALL probe_bubble_eval(XG,U3,ROT3,VBUB,VB1,VB2,IDOF,
     &           -1.D-4,0.D0,-1.D-4,EMM)
          ENDIF
          HBFD=(EPP-EPM-EMP+EMM)/(4.D-8)
          IF(MAXVAL(ABS(HBFD-HSTRAIN(:,IDOF,IBUB))).GT.2.D-5) THEN
            WRITE(*,*) 'mixed bubble Hessian',IDOF,IBUB,
     &           MAXVAL(ABS(HBFD-HSTRAIN(:,IDOF,IBUB)))
            STOP 78
          ENDIF
        ENDDO
      ENDDO
      XFLAT(1,:)=(/0.D0,0.D0,0.D0/)
      XFLAT(2,:)=(/2.D0,0.D0,0.D0/)
      XFLAT(3,:)=(/0.D0,1.5D0,0.D0/)
      CALL mitc3p_state_init(XFLAT,VBOUT,IFAIL)
      IF(IFAIL.NE.0.OR.MAXVAL(ABS(VBOUT-
     &     (/0.D0,0.D0,1.D0/))).GT.1.D-14) STOP 99
      UZERO=0.D0
      RZERO=0.D0
      CALL mitc3p_tl_full_integral_bubble(XFLAT,UZERO,RZERO,
     &     (/0.D0,0.D0,1.D0/),0.1D0,210000.D0,0.3D0,
     &     EBUB,FBUB,KMBUB,KFBUB)
      IF(ABS(EBUB).GT.1.D-10) STOP 79
      IF(MAXVAL(ABS(FBUB)).GT.1.D-7) STOP 80
      SCALE=MAXVAL(ABS(KFBUB))
       IF(MAXVAL(ABS(KFBUB-TRANSPOSE(KFBUB))).GT.
     &     2.D-10*SCALE) STOP 81
       UZERO(3,3)=0.025D0
       RZERO(1,2)=0.08D0
       VNBASE=(/0.D0,0.D0,1.D0/)
       CALL mitc3p_tl_assumed_current(XFLAT,UZERO,RZERO,0.1D0,
     &     1.D0/3.D0,1.D0/3.D0,0.D0,ESTRAIN,BMAT,VNBASE)
       CALL mitc3p_tl_point_material(XFLAT,0.1D0,ESTRAIN,BMAT,210000.D0,
     &     0.3D0,5.D0*210000.D0/(6.D0*2.6D0),ENMAT,STRESS5,
     &     FINT20,KMAT20)
       CALL mitc3p_tl_assumed_hessian_prepare(XFLAT,UZERO,RZERO,
     &     0.1D0,0.D0,VNBASE,HRTIEPROBE,HSTIEPROBE)
       CALL mitc3p_tl_assumed_hessian_eval(XFLAT,UZERO,RZERO,0.1D0,
     &     1.D0/3.D0,1.D0/3.D0,0.D0,VNBASE,HRTIEPROBE,
     &     HSTIEPROBE,HSTRAIN)
       CALL mitc3p_tl_point_geometric(XFLAT,0.1D0,HSTRAIN,STRESS5,KGREFPROBE)
       CALL mitc3p_tl_assumed_point_geometric_direct(XFLAT,UZERO,
     &     RZERO,0.1D0,1.D0/3.D0,1.D0/3.D0,0.D0,VNBASE,STRESS5,
     &     HRTIEPROBE,HSTIEPROBE,KDIRPROBE)
       IF(MAXVAL(ABS(KDIRPROBE-KGREFPROBE)).GT.1.D-10*
     &     MAX(1.D0,MAXVAL(ABS(KGREFPROBE)))) THEN
         WRITE(*,*) 'direct tied geometric mismatch',
     &       MAXVAL(ABS(KDIRPROBE-KGREFPROBE))
         STOP 123
       ENDIF
       CALL mitc3p_tl_full_integral_bubble(XFLAT,UZERO,RZERO,
     &     (/0.D0,0.D0,1.D0/),0.1D0,210000.D0,0.3D0,
     &     EBUB,FBUB,KMBUB,KFBUB)
      SCALE=MAXVAL(ABS(KFBUB))
      IF(MAXVAL(ABS(KFBUB-TRANSPOSE(KFBUB))).GT.
     &     2.D-10*SCALE) STOP 82
      IF(MIN(KFBUB(19,19),KFBUB(20,20)).LE.0.D0) STOP 83
      CALL mitc3p_tl_bubble_equilibrium_integral(XFLAT,UZERO,RZERO,
     &     (/0.D0,0.D0,1.D0/),0.1D0,210000.D0,0.3D0,
     &     EBUB,FBO,KBBPROBE,0,THESSTIME,TSTRAINPROBE,
     &     TMATERIALPROBE,TGEOPROBE)
      SCALE=MAX(1.D0,MAXVAL(ABS(KFBUB)))
      IF(MAXVAL(ABS(FBO-FBUB)).GT.1.D-12*
     &     MAX(1.D0,MAXVAL(ABS(FBUB)))) STOP 120
      IF(MAXVAL(ABS(KBBPROBE-KFBUB(19:20,19:20))).GT.
     &     1.D-10*SCALE) STOP 121
      CALL mitc3p_tl_bubble_force_integral(XFLAT,UZERO,RZERO,
     &     (/0.D0,0.D0,1.D0/),0.1D0,210000.D0,0.3D0,
     &     EFORCEONLY,FBMOPT)
      IF(MAXVAL(ABS(FBMOPT-FBUB)).GT.1.D-12*
     &     MAX(1.D0,MAXVAL(ABS(FBUB)))) STOP 122
      FBUB0=FBUB
      KFBUB0=KFBUB
      ENBASE=EBUB
      VNBASE=(/0.D0,0.D0,1.D0/)
C     The perturbation axes must belong to this base director.
      CALL mitc3p_bubble_frame(VNBASE,VB1,VB2)
      DO IDOF=1,20
        IF(IDOF.LE.18) THEN
          CALL probe_bubble_force(XFLAT,UZERO,RZERO,VNBASE,VB1,VB2,
     &         IDOF,1.D-6,0.D0,0.D0,FBP)
          CALL probe_bubble_force(XFLAT,UZERO,RZERO,VNBASE,VB1,VB2,
     &         IDOF,-1.D-6,0.D0,0.D0,FBM)
        ELSEIF(IDOF.EQ.19) THEN
          CALL probe_bubble_force(XFLAT,UZERO,RZERO,VNBASE,VB1,VB2,
     &         0,0.D0,1.D-6,0.D0,FBP)
          CALL probe_bubble_force(XFLAT,UZERO,RZERO,VNBASE,VB1,VB2,
     &         0,0.D0,-1.D-6,0.D0,FBM)
        ELSE
          CALL probe_bubble_force(XFLAT,UZERO,RZERO,VNBASE,VB1,VB2,
     &         0,0.D0,0.D0,1.D-6,FBP)
          CALL probe_bubble_force(XFLAT,UZERO,RZERO,VNBASE,VB1,VB2,
     &         0,0.D0,0.D0,-1.D-6,FBM)
        ENDIF
        FDFB(:,IDOF)=(FBP-FBM)/2.D-6
      ENDDO
      SCALE=MAXVAL(ABS(KFBUB0))
      ERR=MAXVAL(ABS(FDFB-KFBUB0))/SCALE
      IF(ERR.GT.4.D-4) THEN
        LOC=MAXLOC(ABS(FDFB-KFBUB0))
        WRITE(*,*) 'integrated bubble force tangent relative error',ERR
        WRITE(*,*) 'worst row/column/value',LOC,
     &       FDFB(LOC(1),LOC(2)),KFBUB0(LOC(1),LOC(2))
        STOP 91
      ENDIF
      CALL mitc3p_tl_bubble_equilibrium(XFLAT,UZERO,RZERO,VNBASE,
     &     0.1D0,210000.D0,0.3D0,1.D-8,20,EBUB,F18B,K18B,
     &     VBOUT,NITER,IFAIL,0)
      IF(IFAIL.NE.0.OR.NITER.LE.0) STOP 92
      CALL mitc3p_tl_full_integral_bubble(XFLAT,UZERO,RZERO,VBOUT,
     &     0.1D0,210000.D0,0.3D0,EBUB,FBUB,KMBUB,KFBUB)
      IF(SQRT(DOT_PRODUCT(FBUB(19:20),FBUB(19:20))).GT.
     &     1.D-8*MAX(1.D0,SQRT(DOT_PRODUCT(FBUB(1:18),
     &     FBUB(1:18))))) STOP 93
      IF(MAXVAL(ABS(K18B-TRANSPOSE(K18B))).GT.
     &     2.D-10*MAXVAL(ABS(K18B))) STOP 94
       CALL mitc3p_bubble_frame((/0.D0,0.D0,1.D0/),VB1,VB2)
      CALL mitc3p_rotate_director((/0.D0,0.D0,1.D0/),VB1,VB2,
     &     1.D-4,0.D0,VBP)
      CALL mitc3p_tl_full_integral_bubble(XFLAT,UZERO,RZERO,VBP,
     &     0.1D0,210000.D0,0.3D0,ENAP,FBUB,KMBUB,KFBUB)
      CALL mitc3p_rotate_director((/0.D0,0.D0,1.D0/),VB1,VB2,
     &     -1.D-4,0.D0,VBN)
      CALL mitc3p_tl_full_integral_bubble(XFLAT,UZERO,RZERO,VBN,
     &     0.1D0,210000.D0,0.3D0,ENAM,FBUB,KMBUB,KFBUB)
      IF(ABS((ENAP-ENAM)/2.D-4-FBUB0(19)).GT.
     &     5.D-5*MAX(1.D0,ABS(FBUB0(19)))) STOP 84
      CALL mitc3p_rotate_director((/0.D0,0.D0,1.D0/),VB1,VB2,
     &     0.D0,1.D-4,VBP)
      CALL mitc3p_tl_full_integral_bubble(XFLAT,UZERO,RZERO,VBP,
     &     0.1D0,210000.D0,0.3D0,ENBP,FBUB,KMBUB,KFBUB)
      CALL mitc3p_rotate_director((/0.D0,0.D0,1.D0/),VB1,VB2,
     &     0.D0,-1.D-4,VBN)
      CALL mitc3p_tl_full_integral_bubble(XFLAT,UZERO,RZERO,VBN,
     &     0.1D0,210000.D0,0.3D0,ENBM,FBUB,KMBUB,KFBUB)
      IF(ABS((ENBP-ENBM)/2.D-4-FBUB0(20)).GT.
     &     5.D-5*MAX(1.D0,ABS(FBUB0(20)))) STOP 85
      IF(ABS((ENAP-2.D0*ENBASE+ENAM)/1.D-8-
     &     KFBUB0(19,19)).GT.2.D-4*
     &     MAX(1.D0,ABS(KFBUB0(19,19)))) STOP 86
      IF(ABS((ENBP-2.D0*ENBASE+ENBM)/1.D-8-
     &     KFBUB0(20,20)).GT.2.D-4*
     &     MAX(1.D0,ABS(KFBUB0(20,20)))) STOP 87
      CALL mitc3p_rotate_director((/0.D0,0.D0,1.D0/),VB1,VB2,
     &     1.D-4,1.D-4,VBP)
      CALL mitc3p_tl_full_integral_bubble(XFLAT,UZERO,RZERO,VBP,
     &     0.1D0,210000.D0,0.3D0,ENPP,FBUB,KMBUB,KFBUB)
      CALL mitc3p_rotate_director((/0.D0,0.D0,1.D0/),VB1,VB2,
     &     1.D-4,-1.D-4,VBP)
      CALL mitc3p_tl_full_integral_bubble(XFLAT,UZERO,RZERO,VBP,
     &     0.1D0,210000.D0,0.3D0,ENPM,FBUB,KMBUB,KFBUB)
      CALL mitc3p_rotate_director((/0.D0,0.D0,1.D0/),VB1,VB2,
     &     -1.D-4,1.D-4,VBP)
      CALL mitc3p_tl_full_integral_bubble(XFLAT,UZERO,RZERO,VBP,
     &     0.1D0,210000.D0,0.3D0,ENMP,FBUB,KMBUB,KFBUB)
      CALL mitc3p_rotate_director((/0.D0,0.D0,1.D0/),VB1,VB2,
     &     -1.D-4,-1.D-4,VBP)
      CALL mitc3p_tl_full_integral_bubble(XFLAT,UZERO,RZERO,VBP,
     &     0.1D0,210000.D0,0.3D0,ENMM,FBUB,KMBUB,KFBUB)
      IF(ABS((ENPP-ENPM-ENMP+ENMM)/4.D-8-
     &     KFBUB0(19,20)).GT.3.D-4*
     &     MAX(1.D0,ABS(KFBUB0(19,20)))) STOP 88
      U3SAVE=UZERO(3,3)
      UZERO(3,3)=U3SAVE+1.D-4
      CALL mitc3p_rotate_director((/0.D0,0.D0,1.D0/),VB1,VB2,
     &     1.D-4,0.D0,VBP)
      CALL mitc3p_tl_full_integral_bubble(XFLAT,UZERO,RZERO,VBP,
     &     0.1D0,210000.D0,0.3D0,ENPP,FBUB,KMBUB,KFBUB)
      CALL mitc3p_rotate_director((/0.D0,0.D0,1.D0/),VB1,VB2,
     &     -1.D-4,0.D0,VBP)
      CALL mitc3p_tl_full_integral_bubble(XFLAT,UZERO,RZERO,VBP,
     &     0.1D0,210000.D0,0.3D0,ENPM,FBUB,KMBUB,KFBUB)
      UZERO(3,3)=U3SAVE-1.D-4
      CALL mitc3p_rotate_director((/0.D0,0.D0,1.D0/),VB1,VB2,
     &     1.D-4,0.D0,VBP)
      CALL mitc3p_tl_full_integral_bubble(XFLAT,UZERO,RZERO,VBP,
     &     0.1D0,210000.D0,0.3D0,ENMP,FBUB,KMBUB,KFBUB)
      CALL mitc3p_rotate_director((/0.D0,0.D0,1.D0/),VB1,VB2,
     &     -1.D-4,0.D0,VBP)
      CALL mitc3p_tl_full_integral_bubble(XFLAT,UZERO,RZERO,VBP,
     &     0.1D0,210000.D0,0.3D0,ENMM,FBUB,KMBUB,KFBUB)
      UZERO(3,3)=U3SAVE
      IF(ABS((ENPP-ENPM-ENMP+ENMM)/4.D-8-
     &     KFBUB0(15,19)).GT.3.D-4*
     &     MAX(1.D0,ABS(KFBUB0(15,19)))) STOP 89
      DO IBUB=19,20
        DO IDOF=1,18
          IF(IBUB.EQ.19) THEN
            CALL probe_bubble_energy(XFLAT,UZERO,RZERO,VB1,VB2,
     &           IDOF,1.D-4,1.D-4,0.D0,EPPB)
            CALL probe_bubble_energy(XFLAT,UZERO,RZERO,VB1,VB2,
     &           IDOF,1.D-4,-1.D-4,0.D0,EPMB)
            CALL probe_bubble_energy(XFLAT,UZERO,RZERO,VB1,VB2,
     &           IDOF,-1.D-4,1.D-4,0.D0,EMPB)
            CALL probe_bubble_energy(XFLAT,UZERO,RZERO,VB1,VB2,
     &           IDOF,-1.D-4,-1.D-4,0.D0,EMMB)
          ELSE
            CALL probe_bubble_energy(XFLAT,UZERO,RZERO,VB1,VB2,
     &           IDOF,1.D-4,0.D0,1.D-4,EPPB)
            CALL probe_bubble_energy(XFLAT,UZERO,RZERO,VB1,VB2,
     &           IDOF,1.D-4,0.D0,-1.D-4,EPMB)
            CALL probe_bubble_energy(XFLAT,UZERO,RZERO,VB1,VB2,
     &           IDOF,-1.D-4,0.D0,1.D-4,EMPB)
            CALL probe_bubble_energy(XFLAT,UZERO,RZERO,VB1,VB2,
     &           IDOF,-1.D-4,0.D0,-1.D-4,EMMB)
          ENDIF
          ERR=ABS((EPPB-EPMB-EMPB+EMMB)/4.D-8-
     &         KFBUB0(IDOF,IBUB))
          IF(ERR.GT.4.D-4*MAX(1.D0,ABS(KFBUB0(IDOF,IBUB)))
     &         ) THEN
            WRITE(*,*) 'integrated corner-bubble Hessian',IDOF,IBUB,
     &           ERR
            STOP 90
          ENDIF
        ENDDO
      ENDDO
      CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,E6,BMAT,VZERO)
      CALL mitc3p_tl_point_material(XG,0.1D0,E6,BMAT,210000.D0,0.3D0,
     &     5.D0/6.D0*210000.D0/(2.D0*1.3D0),ENMAT,STRESS5,
     &     FINT20,KMAT20)
      FBASE=FINT20
      ROTBASE=ROT3(1,1)
      ROT3(1,1)=ROTBASE+1.D-6
      CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,EPLUS,BMAT,VZERO)
      CALL mitc3p_tl_point_material(XG,0.1D0,EPLUS,BMAT,210000.D0,0.3D0,
     &     5.D0/6.D0*210000.D0/(2.D0*1.3D0),ENPLUS,STRESS5,
     &     FINT20,KMAT20)
      ROT3(1,1)=ROTBASE-1.D-6
      CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,EMINUS,BMAT,VZERO)
      CALL mitc3p_tl_point_material(XG,0.1D0,EMINUS,BMAT,210000.D0,0.3D0,
     &     5.D0/6.D0*210000.D0/(2.D0*1.3D0),ENMINUS,STRESS5,
     &     FINT20,KMAT20)
      ROT3(1,1)=ROTBASE
      IF(ABS((ENPLUS-ENMINUS)/2.D-6-FBASE(4)).GT.
     &     2.D-7*MAX(1.D0,ABS(FBASE(4)))) STOP 52
C     The full point energy Hessian contains geometric terms beyond B^T*C*B.
      U3(1,2)=U3(1,2)+0.01D0
      CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,E6,BMAT,VZERO)
      CALL mitc3p_tl_point_material(XG,0.1D0,E6,BMAT,210000.D0,0.3D0,
     &     5.D0/6.D0*210000.D0/(2.D0*1.3D0),ENMAT,STRESS5,
     &     FINT20,KBASE)
      STRESSBASE=STRESS5
      KFD=0.D0
      DO IDOF=1,18
        INODE=(IDOF-1)/6+1
        ICOMP=MOD(IDOF-1,6)+1
        IF(ICOMP.LE.3) THEN
          U3SAVE=U3(ICOMP,INODE)
          U3(ICOMP,INODE)=U3SAVE+1.D-6
        ELSE
          K=ICOMP-3
          ROTSAVE=ROT3(K,INODE)
          ROT3(K,INODE)=ROTSAVE+1.D-6
        ENDIF
        CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &       0.21D0,0.32D0,0.25D0,EPLUS,BMAT,VZERO)
      CALL mitc3p_tl_point_material(XG,0.1D0,EPLUS,BMAT,210000.D0,
     &       0.3D0,5.D0/6.D0*210000.D0/(2.D0*1.3D0),ENMAT,
     &       STRESS5,FPLUS20,KMAT20)
        IF(ICOMP.LE.3) THEN
          U3(ICOMP,INODE)=U3SAVE-1.D-6
        ELSE
          ROT3(K,INODE)=ROTSAVE-1.D-6
        ENDIF
        CALL mitc3p_tl_assumed_current(XG,U3,ROT3,0.1D0,
     &       0.21D0,0.32D0,0.25D0,EMINUS,BMAT,VZERO)
      CALL mitc3p_tl_point_material(XG,0.1D0,EMINUS,BMAT,210000.D0,
     &       0.3D0,5.D0/6.D0*210000.D0/(2.D0*1.3D0),ENMAT,
     &       STRESS5,FMINUS20,KMAT20)
        IF(ICOMP.LE.3) THEN
          U3(ICOMP,INODE)=U3SAVE
        ELSE
          ROT3(K,INODE)=ROTSAVE
        ENDIF
        KFD(:,IDOF)=(FPLUS20-FMINUS20)/2.D-6
      ENDDO
      SCALE=MAXVAL(ABS(KFD))
      IF(MAXVAL(ABS(KFD-TRANSPOSE(KFD))).GT.2.D-6*SCALE)
     &     STOP 56
      IF(MAXVAL(ABS(KFD-KBASE)).LT.1.D-8*SCALE) STOP 57
      CALL mitc3p_tl_assumed_hessian(XG,U3,ROT3,0.1D0,
     &     0.21D0,0.32D0,0.25D0,HSTRAIN,VZERO)
      CALL mitc3p_tl_point_geometric(XG,0.1D0,HSTRAIN,STRESSBASE,KGEO)
      KFULL=KBASE+KGEO
      IF(MAXVAL(ABS(KFD-KFULL)).GT.3.D-5*SCALE) THEN
        WRITE(*,*) 'material+geometric tangent error',
     &       MAXVAL(ABS(KFD-KFULL))/SCALE
        STOP 60
      ENDIF
      U3(1,2)=U3(1,2)-0.01D0
      U3(1,2)=U3(1,2)+0.01D0
      ROT3(:,2)=ROT3(:,2)+(/0.04D0,0.02D0,-0.03D0/)
      CALL mitc3p_tl_full_integral(XG,U3,ROT3,0.1D0,
     &     210000.D0,0.3D0,EFULL,FFULL,KINTMAT,KINTFULL)
      KINTFD=0.D0
      DO IDOF=1,18
        INODE=(IDOF-1)/6+1
        ICOMP=MOD(IDOF-1,6)+1
        IF(ICOMP.LE.3) THEN
          U3SAVE=U3(ICOMP,INODE)
          U3(ICOMP,INODE)=U3SAVE+1.D-6
        ELSE
          K=ICOMP-3
          ROTSAVE=ROT3(K,INODE)
          ROT3(K,INODE)=ROTSAVE+1.D-6
        ENDIF
        CALL mitc3p_tl_material_integral(XG,U3,ROT3,0.1D0,
     &       210000.D0,0.3D0,ENPLUS,FIP,KEL)
        IF(ICOMP.LE.3) THEN
          U3(ICOMP,INODE)=U3SAVE-1.D-6
        ELSE
          ROT3(K,INODE)=ROTSAVE-1.D-6
        ENDIF
        CALL mitc3p_tl_material_integral(XG,U3,ROT3,0.1D0,
     &       210000.D0,0.3D0,ENMINUS,FIM,KEL)
        IF(ICOMP.LE.3) THEN
          U3(ICOMP,INODE)=U3SAVE
        ELSE
          ROT3(K,INODE)=ROTSAVE
        ENDIF
        KINTFD(:,IDOF)=(FIP-FIM)/2.D-6
      ENDDO
      SCALE=MAXVAL(ABS(KINTFD))
      IF(MAXVAL(ABS(KINTFD-KINTFULL)).GT.5.D-5*SCALE) THEN
        WRITE(*,*) 'integrated full tangent error',
     &       MAXVAL(ABS(KINTFD-KINTFULL))/SCALE
        STOP 61
      ENDIF
      IF(MAXVAL(ABS(KINTFULL-TRANSPOSE(KINTFULL))).GT.
     &     1.D-9*SCALE) STOP 62
      U3(1,2)=U3(1,2)-0.01D0
      ROT3(:,2)=ROT3(:,2)-(/0.04D0,0.02D0,-0.03D0/)
      CALL mitc3p_tl_material_integral(XG,U3,ROT3,0.1D0,
     &     210000.D0,0.3D0,EINTEG,FEL,KEL)
      IF(ABS(EINTEG).GT.1.D-10) STOP 53
      IF(MAXVAL(ABS(FEL)).GT.1.D-7) STOP 54
      IF(MAXVAL(ABS(KEL-TRANSPOSE(KEL))).GT.
     &     1.D-11*MAXVAL(ABS(KEL))) STOP 55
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
C     Nonlinear output recovery must not turn a finite rigid rotation into
C     stress. This used to fail because the output path used linear B*u.
      XG(1,:)=(/0.D0,0.D0,0.D0/)
      XG(2,:)=(/2.D0,0.D0,0.D0/)
      XG(3,:)=(/0.D0,1.5D0,0.D0/)
      ROTBASE=0.9D0
      DU=0.D0
      ROT3=0.D0
      DO I=1,3
        DU(1,I)=COS(ROTBASE)*XG(I,1)+SIN(ROTBASE)*XG(I,3)-XG(I,1)
        DU(2,I)=XG(I,2)-XG(I,2)
        DU(3,I)=-SIN(ROTBASE)*XG(I,1)+COS(ROTBASE)*XG(I,3)-XG(I,3)
        ROT3(2,I)=ROTBASE
      ENDDO
      VZERO=0.D0
      CALL mitc3p_recover_nl(XG,DU,ROT3,VZERO,0.1D0,210000.D0,
     &     0.3D0,ST6,EP6,STMID6,IFAIL,0)
      IF(IFAIL.NE.0) STOP 146
      IF(MAXVAL(ABS(ST6)).GT.1.D-7) THEN
        WRITE(*,*) 'rigid-rotation stress',MAXVAL(ABS(ST6))
        STOP 130
      ENDIF
      IF(MAXVAL(ABS(STMID6)).GT.1.D-7) THEN
        WRITE(*,*) 'rigid-rotation midsurface stress',
     &       MAXVAL(ABS(STMID6))
        STOP 140
      ENDIF
      IF(MAXVAL(ABS(EP6)).GT.1.D-12) THEN
        WRITE(*,*) 'rigid-rotation strain',MAXVAL(ABS(EP6))
        STOP 131
      ENDIF
C     A collapsed/reversed current triangle reports a rejected trial instead
C     of terminating the process; assembly routes the status to cutback.
      XG(1,:)=(/0.D0,0.D0,0.D0/)
      XG(2,:)=(/1.D0,0.D0,0.D0/)
      XG(3,:)=(/0.D0,1.D0,0.D0/)
      DU=0.D0
      DU(2,3)=-2.D0
      ROT3=0.D0
      VZERO=0.D0
      CALL mitc3p_check_j_nl(XG,DU,ROT3,VZERO,0.1D0,IFAIL)
      IF(IFAIL.NE.1) STOP 153
      CALL mitc3p_recover_nl(XG,DU,ROT3,VZERO,0.1D0,210000.D0,
     &     0.3D0,ST6,EP6,STMID6,IFAIL,17)
      IF(IFAIL.NE.1) STOP 147
C     The condensed bubble equilibrium must follow a rigid 90-degree
C     rotation of an XZ triangle about global Z without changing director.
      XG(1,:)=(/0.D0,0.D0,0.D0/)
      XG(2,:)=(/2.D0,0.D0,0.D0/)
      XG(3,:)=(/0.D0,0.D0,1.5D0/)
      ROTBASE=0.5D0*3.141592653589793D0
      DU=0.D0
      ROT3=0.D0
      DO I=1,3
        DU(1,I)=COS(ROTBASE)*XG(I,1)-SIN(ROTBASE)*XG(I,2)-XG(I,1)
        DU(2,I)=SIN(ROTBASE)*XG(I,1)+COS(ROTBASE)*XG(I,2)-XG(I,2)
        DU(3,I)=XG(I,3)-XG(I,3)
        ROT3(3,I)=ROTBASE
      ENDDO
      CALL mitc3p_state_init(XG,VBUB,IFAIL)
      IF(IFAIL.NE.0) STOP 142
      CALL mitc3p_tl_bubble_equilibrium(XG,DU,ROT3,VBUB,0.1D0,
     &     210000.D0,0.3D0,1.D-8,30,EBUB,F18B,K18B,VBOUT,NITER,
     &     IFAIL,0)
      IF(IFAIL.NE.0) STOP 143
      CALL mitc3p_director_state(VBUB,(/0.D0,0.D0,ROTBASE/),
     &     VPLUS,DV)
      IF(MAXVAL(ABS(VBOUT-VPLUS)).GT.1.D-6.OR.
     &     ABS(EBUB).GT.1.D-8) STOP 144
      VBUB=VPLUS
      CALL mitc3p_tl_bubble_equilibrium(XG,DU,ROT3,VBUB,0.1D0,
     &     210000.D0,0.3D0,1.D-8,30,EBUB,F18B,K18B,VBOUT,NITER,
     &     IFAIL,0)
      IF(IFAIL.NE.0.OR.MAXVAL(ABS(VBOUT-VPLUS)).GT.1.D-6)
     &     STOP 145
C     Reproduce the spiral's high-displacement element state that exposed
C     an antipodal bubble director in the full solver run.
      XG(1,:)=(/0.D0,0.D0,-2.D0/)
      XG(2,:)=(/2.485708582D0,0.D0,-2.D0/)
      XG(3,:)=(/2.485708582D0,0.D0,0.D0/)
      DU(:,1)=(/-11.1976388516D0,52.7405021128D0,0.D0/)
      DU(:,2)=(/-11.6256433938D0,54.1349917108D0,0.D0/)
      DU(:,3)=DU(:,2)
      ROT3=0.D0
      ROT3(3,1)=0.592385650866D0
      ROT3(3,2)=0.598807843098D0
      ROT3(3,3)=ROT3(3,2)
      CALL mitc3p_state_init(XG,VZERO,IFAIL)
      CALL mitc3p_tl_bubble_equilibrium(XG,DU,ROT3,VZERO,0.1D0,
     &     210000.D0,0.3D0,1.D-8,30,EBUB,F18B,K18B,VBOUT,NITER,
     &     IFAIL,0)
      IF(IFAIL.NE.0) STOP 137
      CALL mitc3p_recover_nl(XG,DU,ROT3,VBOUT,0.1D0,210000.D0,
     &     0.3D0,ST6,EP6,STMID6,IFAIL,0)
      IF(IFAIL.NE.0) STOP 148
C     A rigid spatial rotation of a finitely stretched patch must rotate
C     the Cauchy tensor without changing its von Mises invariant.
      VZERO=0.D0
      XG(1,:)=(/0.D0,0.D0,0.D0/)
      XG(2,:)=(/2.D0,0.D0,0.D0/)
      XG(3,:)=(/0.D0,1.5D0,0.D0/)
      DU=0.D0
      ROT3=0.D0
      DO I=1,3
        DU(1,I)=0.03D0*XG(I,1)
      ENDDO
      CALL mitc3p_recover_nl(XG,DU,ROT3,VZERO,0.1D0,210000.D0,
     &     0.3D0,ST6,EP6,STMID6,IFAIL,0)
      IF(IFAIL.NE.0) STOP 149
      SBASEMAT(1,1)=ST6(1,1)
      SBASEMAT(2,2)=ST6(2,1)
      SBASEMAT(3,3)=ST6(3,1)
      SBASEMAT(1,2)=ST6(4,1)
      SBASEMAT(2,1)=ST6(4,1)
      SBASEMAT(1,3)=ST6(5,1)
      SBASEMAT(3,1)=ST6(5,1)
      SBASEMAT(2,3)=ST6(6,1)
      SBASEMAT(3,2)=ST6(6,1)
      VMBASE=SQRT(((ST6(1,1)-ST6(2,1))**2+
     &     (ST6(2,1)-ST6(3,1))**2+
     &     (ST6(3,1)-ST6(1,1))**2)/2.D0+
     &     3.D0*(ST6(4,1)**2+ST6(5,1)**2+ST6(6,1)**2))
      ROTBASE=0.73D0
      ROTMAT=0.D0
      ROTMAT(1,1)=COS(ROTBASE)
      ROTMAT(1,2)=-SIN(ROTBASE)
      ROTMAT(2,1)=SIN(ROTBASE)
      ROTMAT(2,2)=COS(ROTBASE)
      ROTMAT(3,3)=1.D0
      DO I=1,3
        DU(:,I)=MATMUL(ROTMAT,
     &       (/1.03D0*XG(I,1),XG(I,2),XG(I,3)/))-XG(I,:)
        ROT3(3,I)=ROTBASE
      ENDDO
      CALL mitc3p_recover_nl(XG,DU,ROT3,VZERO,0.1D0,210000.D0,
     &     0.3D0,ST6,EP6,STMID6,IFAIL,0)
      IF(IFAIL.NE.0) STOP 150
      SRMAT(1,1)=ST6(1,1)
      SRMAT(2,2)=ST6(2,1)
      SRMAT(3,3)=ST6(3,1)
      SRMAT(1,2)=ST6(4,1)
      SRMAT(2,1)=ST6(4,1)
      SRMAT(1,3)=ST6(5,1)
      SRMAT(3,1)=ST6(5,1)
      SRMAT(2,3)=ST6(6,1)
      SRMAT(3,2)=ST6(6,1)
      SRMAT=MATMUL(ROTMAT,MATMUL(SBASEMAT,TRANSPOSE(ROTMAT)))
      IF(MAXVAL(ABS(SRMAT-RESHAPE((/ST6(1,1),ST6(4,1),ST6(5,1),
     &     ST6(4,1),ST6(2,1),ST6(6,1),ST6(5,1),ST6(6,1),ST6(3,1)/),
     &     (/3,3/)))).GT.1.D-7*MAX(1.D0,MAXVAL(ABS(SRMAT)))) STOP 132
      VMROT=SQRT(((ST6(1,1)-ST6(2,1))**2+
     &     (ST6(2,1)-ST6(3,1))**2+
     &     (ST6(3,1)-ST6(1,1))**2)/2.D0+
     &     3.D0*(ST6(4,1)**2+ST6(5,1)**2+ST6(6,1)**2))
      IF(ABS(VMROT-VMBASE).GT.1.D-7*MAX(1.D0,VMBASE)) STOP 133
C     Repeat rigid objectivity for both diagonal orientations in the
C     probe's initial x-z shell plane under global-Z rotation.
      XG(1,:)=(/0.D0,0.D0,-2.D0/)
      XG(2,:)=(/2.5D0,0.D0,-2.D0/)
      XG(3,:)=(/2.5D0,0.D0,0.D0/)
      ROTBASE=0.37D0
      DU=0.D0
      ROT3=0.D0
      DO I=1,3
        DU(1,I)=COS(ROTBASE)*XG(I,1)-SIN(ROTBASE)*XG(I,2)-XG(I,1)
        DU(2,I)=SIN(ROTBASE)*XG(I,1)+COS(ROTBASE)*XG(I,2)-XG(I,2)
        ROT3(3,I)=ROTBASE
      ENDDO
      CALL mitc3p_recover_nl(XG,DU,ROT3,VZERO,0.1D0,210000.D0,
     &     0.3D0,ST6,EP6,STMID6,IFAIL,0)
      IF(IFAIL.NE.0) STOP 151
      IF(MAXVAL(ABS(ST6)).GT.1.D-7.OR.MAXVAL(ABS(EP6)).GT.1.D-12)
     &     STOP 134
      XG(2,:)=(/2.5D0,0.D0,0.D0/)
      XG(3,:)=(/0.D0,0.D0,0.D0/)
      DO I=1,3
        DU(1,I)=COS(ROTBASE)*XG(I,1)-SIN(ROTBASE)*XG(I,2)-XG(I,1)
        DU(2,I)=SIN(ROTBASE)*XG(I,1)+COS(ROTBASE)*XG(I,2)-XG(I,2)
      ENDDO
      CALL mitc3p_recover_nl(XG,DU,ROT3,VZERO,0.1D0,210000.D0,
     &     0.3D0,ST6,EP6,STMID6,IFAIL,0)
      IF(IFAIL.NE.0) STOP 152
      IF(MAXVAL(ABS(ST6)).GT.1.D-7.OR.MAXVAL(ABS(EP6)).GT.1.D-12)
     &     STOP 135
C     Match the first triangle of the two-element NLGEOM patch: unit
C     right-triangle geometry and its small out-of-plane corner motion.
C     Exercise local bubble convergence and Schur symmetry away from the
C     undeformed state used by the initial bubble checks.
      XFLAT(1,:)=(/0.D0,0.D0,0.D0/)
      XFLAT(2,:)=(/1.D0,0.D0,0.D0/)
      XFLAT(3,:)=(/0.D0,1.D0,0.D0/)
      UZERO=0.D0
      UZERO(3,3)=1.D-3
      RZERO=0.D0
      CALL mitc3p_tl_bubble_equilibrium(XFLAT,UZERO,RZERO,VNBASE,
     &     0.1D0,210000.D0,0.3D0,1.D-8,30,EBUB,F18B,K18B,
     &     VBOUT,NITER,IFAIL,0)
      IF(IFAIL.NE.0.OR.NITER.LE.0) STOP 100
      IF(MAXVAL(ABS(K18B-TRANSPOSE(K18B))).GT.
     &     2.D-9*MAXVAL(ABS(K18B))) STOP 101
      VBSAVE=VBOUT
      KBASE(1:18,1:18)=K18B
      DO IDOF=1,18
        INODE=(IDOF-1)/6+1
        ICOMP=MOD(IDOF-1,6)+1
        IF(ICOMP.LE.3) THEN
          UZERO(ICOMP,INODE)=UZERO(ICOMP,INODE)+1.D-6
        ELSE
          RZERO(ICOMP-3,INODE)=RZERO(ICOMP-3,INODE)+1.D-6
        ENDIF
        CALL mitc3p_tl_bubble_equilibrium(XFLAT,UZERO,RZERO,VBSAVE,
     &       0.1D0,210000.D0,0.3D0,1.D-11,30,EBUB,F18B,K18B,
     &       VBOUT,NITER,IFAIL,0)
        IF(IFAIL.NE.0) STOP 102
        FIP(1:18)=F18B
        IF(ICOMP.LE.3) THEN
          UZERO(ICOMP,INODE)=UZERO(ICOMP,INODE)-2.D-6
        ELSE
          RZERO(ICOMP-3,INODE)=RZERO(ICOMP-3,INODE)-2.D-6
        ENDIF
        CALL mitc3p_tl_bubble_equilibrium(XFLAT,UZERO,RZERO,VBSAVE,
     &       0.1D0,210000.D0,0.3D0,1.D-11,30,EBUB,F18B,K18B,
     &       VBOUT,NITER,IFAIL,0)
        IF(IFAIL.NE.0) STOP 103
        FIM(1:18)=F18B
        IF(ICOMP.LE.3) THEN
          UZERO(ICOMP,INODE)=UZERO(ICOMP,INODE)+1.D-6
        ELSE
          RZERO(ICOMP-3,INODE)=RZERO(ICOMP-3,INODE)+1.D-6
        ENDIF
        ERR=MAXVAL(ABS((FIP(1:18)-FIM(1:18))/2.D-6-
     &       KBASE(1:18,IDOF)))/MAX(1.D0,
     &       MAXVAL(ABS(KBASE(1:18,IDOF))))
        IF(ERR.GT.2.D-3) THEN
          WRITE(*,*) 'patch bubble condensed tangent column/error',
     &         IDOF,ERR
          STOP 104
        ENDIF
      ENDDO
C     Finite-angle rotation-increment mapping must reproduce centered
C     differences of the mapped force under the same left-composed update
C     used by addshell. This catches both per-node retraction Hessians and
C     the noncommutative derivative of the increment Jacobian.
      UZERO=0.D0
      UZERO(3,3)=1.D-3
      ROT3=0.D0
      ROT3(:,1)=(/0.20D0,-0.13D0,0.07D0/)
      ROT3(:,2)=(/-0.11D0,0.23D0,0.15D0/)
      ROT3(:,3)=(/0.09D0,0.16D0,-0.21D0/)
      VBUB=(/0.D0,0.D0,1.D0/)
      CALL mitc3p_tl_bubble_equilibrium(XFLAT,UZERO,ROT3,VBUB,
     &     0.1D0,210000.D0,0.3D0,1.D-12,50,EBUB,FMAP18,KMAP18,
     &     VBASE3,NITER,IFAIL,0)
      IF(IFAIL.NE.0) STOP 105
      ROTSAV3=ROT3
      DUSAV3=UZERO
      CALL mitc3p_tl_incremental_map(ROT3,FMAP18,KMAP18)
      DO IDOF=1,18
        INODE=(IDOF-1)/6+1
        ICOMP=MOD(IDOF-1,6)+1
        DO J=1,2
          IF(J.EQ.1) THEN
            D=1.D-6
          ELSE
            D=-1.D-6
          ENDIF
          UZERO=DUSAV3
          ROTPERT3=ROTSAV3
          IF(ICOMP.LE.3) THEN
            UZERO(ICOMP,INODE)=UZERO(ICOMP,INODE)+D
          ELSE
            DELT3=0.D0
            DELT3(ICOMP-3)=D
            CALL mitc3p_rotation_retract(ROTSAV3(:,INODE),DELT3,
     &           ROTNEW3)
            ROTPERT3(:,INODE)=ROTNEW3
          ENDIF
          CALL mitc3p_tl_bubble_equilibrium(XFLAT,UZERO,ROTPERT3,
     &         VBASE3,0.1D0,210000.D0,0.3D0,1.D-12,50,EBUB,
     &         F18B,K18B,VOUT3,NITER,IFAIL,0)
          IF(IFAIL.NE.0) STOP 106
          FAP18=F18B
          KTMP18=0.D0
          CALL mitc3p_tl_incremental_map(ROTPERT3,FAP18,KTMP18)
          IF(J.EQ.1) THEN
            FAM18=FAP18
          ELSE
            FAM18=(FAM18-FAP18)/2.D-6
          ENDIF
        ENDDO
        ERR=MAXVAL(ABS(FAM18-KMAP18(:,IDOF)))/
     &       MAX(1.D-8,MAXVAL(ABS(KMAP18(:,IDOF))))
        IF(ERR.GT.5.D-4) THEN
          WRITE(*,*) 'finite-angle increment mapping column/error',
     &         IDOF,ERR
          STOP 107
        ENDIF
      ENDDO
      CALL probe_weighted_packed_hessian()
      WRITE(*,*) 'PASS MITC3+ bubble interpolation and shear ties'
      WRITE(*,*) 'PASS MITC3+ stiffness, recovery, condensation, frame, offset'
      WRITE(*,*) 'PASS MITC3+ mass, initial-stress, and Coriolis operators'
      END

      SUBROUTINE probe_weighted_packed_hessian()
C     Compare both packed contraction paths with the independent dense
C     raw Hessian, including the zero-bubble fallback and bubble diagonals.
C     Include vertices, the midsurface, and sparse in-plane weights so
C     the branch-free pass and sparse overwrites are tested independently.
      IMPLICIT NONE
      REAL*8 X(3,3),U(3,3),ROT(3,3),VB(3),W(3,3)
      REAL*8 VN(3,3),DV(3,3,3),HV(3,3,3,3),XC(3,3)
      REAL*8 HS(6,20,20),KG(20,20),REF(20,20),ERR,SCALE
      REAL*8 RP(5),SP(5),ZP(5)
      INTEGER IB,IW,IP
      RP=(/0.21D0,0.D0,1.D0,0.D0,0.27D0/)
      SP=(/0.32D0,0.D0,0.D0,1.D0,0.41D0/)
      ZP=(/-0.4D0,0.D0,-1.D0,1.D0,0.7D0/)
      X(1,:)=(/0.D0,0.D0,0.D0/)
      X(2,:)=(/2.D0,0.2D0,0.4D0/)
      X(3,:)=(/0.1D0,1.3D0,0.26D0/)
      U=0.D0
      U(:,2)=(/0.01D0,-0.002D0,0.003D0/)
      ROT(:,1)=(/0.13D0,-0.09D0,0.07D0/)
      ROT(:,2)=(/-0.05D0,0.04D0,0.08D0/)
      ROT(:,3)=(/0.06D0,0.02D0,-0.03D0/)
      CALL mitc3p_tl_director_cache(X,U,ROT,VN,DV,HV,XC)
      DO IP=1,5
        DO IB=1,3
          VB=0.D0
          IF(IB.EQ.2) VB=(/0.17D0,-0.11D0,0.97D0/)
          IF(IB.EQ.3) VB=(/0.17D-16,-0.11D-16,0.97D-16/)
          CALL mitc3p_tl_current_hessian(X,U,ROT,0.1D0,RP(IP),
     &        SP(IP),ZP(IP),HS,VB)
          DO IW=1,5
            W(1,:)=(/1.2D0,-0.3D0,0.17D0/)
            W(2,:)=(/-0.3D0,-0.4D0,0.23D0/)
            W(3,:)=(/0.17D0,0.23D0,0.8D0/)
            IF(IW.NE.2) THEN
              W(3,:)=0.D0
              W(:,3)=0.D0
            ENDIF
            IF(IW.EQ.3) W=0.D0
            IF(IW.EQ.4) THEN
              W(1,1)=0.D0
              W(2,2)=0.D0
            ELSEIF(IW.EQ.5) THEN
              W(1,2)=0.D0
              W(2,1)=0.D0
            ENDIF
            CALL mitc3p_tl_current_hessian_weighted(X,U,ROT,0.1D0,
     &          RP(IP),SP(IP),ZP(IP),W,KG,VB,VN,DV,HV,XC)
            REF=W(1,1)*HS(1,:,:)+W(2,2)*HS(2,:,:)+
     &          W(3,3)*HS(3,:,:)+2.D0*W(1,2)*HS(4,:,:)+
     &          2.D0*W(1,3)*HS(5,:,:)+2.D0*W(2,3)*HS(6,:,:)
            SCALE=MAX(1.D0,MAXVAL(ABS(REF)))
            ERR=MAXVAL(ABS(KG-REF))/SCALE
            IF(ERR.GT.1.D-12) THEN
              WRITE(*,*) 'packed weighted Hessian mismatch',
     &            IP,IB,IW,ERR
              STOP 108
            ENDIF
          ENDDO
        ENDDO
      ENDDO
      WRITE(*,*) 'PASS packed Hessian in-plane/general/zero weights'
      END

       SUBROUTINE ccx_element_state_mitc3p_metric_get(IELEM,KEY,CM,MREF,
     &     FOUND)
       IMPLICIT NONE
       INTEGER IELEM
       REAL*8 KEY(12),CM(21,21),MREF(21)
       INTEGER FOUND
       FOUND=0
       END

       SUBROUTINE ccx_element_state_mitc3p_metric_put(IELEM,KEY,CM,MREF)
       IMPLICIT NONE
       INTEGER IELEM
       REAL*8 KEY(12),CM(21,21),MREF(21)
       END

       SUBROUTINE ccx_nldiag_bubble_reference_prepare_add(SECONDS,HIT)
       IMPLICIT NONE
       REAL*8 SECONDS
       INTEGER HIT
       END

       SUBROUTINE probe_bubble_eval(XG,DU0,ROT0,VBUB,V1B,V2B,IDOF,
     &     DDOF,ALPHA,BETA,ESTRAIN)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),DU0(3,3),ROT0(3,3),VBUB(3)
      REAL*8, INTENT(IN) :: V1B(3),V2B(3),DDOF,ALPHA,BETA
      REAL*8, INTENT(OUT) :: ESTRAIN(6)
      INTEGER, INTENT(IN) :: IDOF
      REAL*8 :: DU(3,3),ROT(3,3),VNEW(3),BMAT(6,20)
      INTEGER :: INODE,ICOMP,K
      DU=DU0
      ROT=ROT0
      IF(IDOF.LE.3) THEN
        DU(IDOF,1)=DU(IDOF,1)+DDOF
      ELSEIF(IDOF.LE.6) THEN
        ROT(IDOF-3,1)=ROT(IDOF-3,1)+DDOF
      ELSEIF(IDOF.LE.9) THEN
        DU(IDOF-6,2)=DU(IDOF-6,2)+DDOF
      ELSEIF(IDOF.LE.12) THEN
        ROT(IDOF-9,2)=ROT(IDOF-9,2)+DDOF
      ELSEIF(IDOF.LE.15) THEN
        DU(IDOF-12,3)=DU(IDOF-12,3)+DDOF
      ELSE
        ROT(IDOF-15,3)=ROT(IDOF-15,3)+DDOF
      ENDIF
      CALL mitc3p_rotate_director(VBUB,V1B,V2B,ALPHA,BETA,VNEW)
      CALL mitc3p_tl_assumed_current(XG,DU,ROT,0.1D0,
     &     0.21D0,0.32D0,0.25D0,ESTRAIN,BMAT,VNEW)
      RETURN
      END

      SUBROUTINE probe_bubble_energy(XG,DU0,ROT0,V1B,V2B,IDOF,
     &     DDOF,ALPHA,BETA,ENERGY)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),DU0(3,3),ROT0(3,3),V1B(3),V2B(3)
      REAL*8, INTENT(IN) :: DDOF,ALPHA,BETA
      REAL*8, INTENT(OUT) :: ENERGY
      INTEGER, INTENT(IN) :: IDOF
      REAL*8 :: DU(3,3),ROT(3,3),VN(3),FINT(20),KMAT(20,20)
      REAL*8 :: KFULL(20,20)
      INTEGER :: INODE,ICOMP
      DU=DU0
      ROT=ROT0
      INODE=(IDOF-1)/6+1
      ICOMP=MOD(IDOF-1,6)+1
      IF(ICOMP.LE.3) THEN
        DU(ICOMP,INODE)=DU(ICOMP,INODE)+DDOF
      ELSE
        ROT(ICOMP-3,INODE)=ROT(ICOMP-3,INODE)+DDOF
      ENDIF
      CALL mitc3p_rotate_director((/0.D0,0.D0,1.D0/),V1B,V2B,
     &     ALPHA,BETA,VN)
      CALL mitc3p_tl_full_integral_bubble(XG,DU,ROT,VN,0.1D0,
     &     210000.D0,0.3D0,ENERGY,FINT,KMAT,KFULL)
      RETURN
      END

      SUBROUTINE probe_bubble_force(XG,DU0,ROT0,VN0,V1B,V2B,
     &     IDOF,DDOF,ALPHA,BETA,FBASE)
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: XG(3,3),DU0(3,3),ROT0(3,3),VN0(3)
      REAL*8, INTENT(IN) :: V1B(3),V2B(3),DDOF,ALPHA,BETA
      REAL*8, INTENT(OUT) :: FBASE(20)
      INTEGER, INTENT(IN) :: IDOF
      REAL*8 :: DU(3,3),ROT(3,3),ROTV(3),VN(3),DV(3,3)
      REAL*8 :: ENERGY,FINT(20),KMAT(20,20),KFULL(20,20)
      REAL*8 :: V1C(3),V2C(3),DVA(3),DVB(3),QA(3),QB(3),MOM(3)
      REAL*8 :: JMAP(2,2),FLOC(2)
      INTEGER :: INODE,ICOMP
      DU=DU0
      ROT=ROT0
      IF(IDOF.GE.1.AND.IDOF.LE.18) THEN
        INODE=(IDOF-1)/6+1
        ICOMP=MOD(IDOF-1,6)+1
        IF(ICOMP.LE.3) THEN
          DU(ICOMP,INODE)=DU(ICOMP,INODE)+DDOF
        ELSE
          ROT(ICOMP-3,INODE)=ROT(ICOMP-3,INODE)+DDOF
        ENDIF
      ENDIF
      ROTV=ALPHA*V1B+BETA*V2B
      CALL mitc3p_director_state(VN0,ROTV,VN,DV)
      CALL mitc3p_tl_full_integral_bubble(XG,DU,ROT,VN,0.1D0,
     &     210000.D0,0.3D0,ENERGY,FINT,KMAT,KFULL)
      CALL mitc3p_bubble_frame(VN,V1C,V2C)
      DVA=MATMUL(DV,V1B)
      DVB=MATMUL(DV,V2B)
      QA=-V2C
      QB= V1C
      JMAP(1,1)=DOT_PRODUCT(QA,DVA)
      JMAP(2,1)=DOT_PRODUCT(QB,DVA)
      JMAP(1,2)=DOT_PRODUCT(QA,DVB)
      JMAP(2,2)=DOT_PRODUCT(QB,DVB)
      FLOC=FINT(19:20)
      MOM=FLOC(1)*QA+FLOC(2)*QB
      FBASE=FINT
      FBASE(19)=DOT_PRODUCT(DVA,MOM)
      FBASE(20)=DOT_PRODUCT(DVB,MOM)
      RETURN
      END

      subroutine mitc3p_probe_offset()
C     The offset map is a rigid rotation of the offset vector; check its
C     first and second derivatives and the linear limit.
      implicit none
      real*8 x(3,3),hn(3),ul(18),up(18),um(18),umm(18),t(18,18),tp(18,18)
      real*8 tm2(18,18),k(18,18),f(18),err(4),eps,off,d
      integer i,j
      eps=1.d-6
      off=.35d0
      err=0.d0
      x=0.d0
      do i=1,3
        hn(i)=.1d0+.02d0*i
        x(i,1)=2.d0*cos(1.4d0*i)
        x(i,2)=2.d0*sin(1.4d0*i)
      enddo
      do j=1,18
        ul(j)=.9d0*sin(2.1d0*j)
        f(j)=cos(1.7d0*j)
      enddo
      call mitc3p_offset_state(x,hn,off,ul,um,t)
      k=0.d0
      call mitc3p_offset_tangent(x,hn,off,ul,f,t,k)
      do j=1,18
        up=ul
        up(j)=ul(j)+eps
        call mitc3p_offset_state(x,hn,off,up,um,tp)
        up(j)=ul(j)-eps
        call mitc3p_offset_state(x,hn,off,up,umm,tm2)
        err(1)=max(err(1),maxval(abs((um-umm)/(2.d0*eps)-t(:,j))))
        err(2)=max(err(2),maxval(abs(
     &       matmul(transpose(tp-tm2),f)/(2.d0*eps)-k(:,j))))
      enddo
      call mitc3p_offset_state(x,hn,off,0.d0*ul,um,t)
      call mitc3p_offset_matrix_nodal(x,hn,off,k)
      err(3)=maxval(abs(t-k))
C     Half a turn about an in-plane axis reverses the offset vector.
      ul=0.d0
      ul(4)=acos(-1.d0)
      call mitc3p_offset_state(x,hn,off,ul,um,t)
      d=2.d0*off*hn(1)
      err(4)=abs(sqrt(sum(um(1:3)**2))-d)
      if(maxval(err(1:2)).gt.1.d-8.or.maxval(err(3:4)).gt.1.d-14) then
        print *, 'offset map error ',err
        stop 36
      endif
      print *, 'PASS finite-rotation offset map and derivatives'
      end

