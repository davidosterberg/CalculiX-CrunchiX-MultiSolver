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
