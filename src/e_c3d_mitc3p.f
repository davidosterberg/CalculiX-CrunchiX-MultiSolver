      subroutine e_c3d_mitc3p(co,vcur,kon,indexe,nelem,s,sm,ff,
     &     elcon,
     &     nelcon,rhcon,nrhcon,alcon,nalcon,alzero,ielmat,ielorien,
     &     norien,orab,ntmat_,t0,t1,ithermal,iperturb,plicon,nplicon,
     &     plkcon,nplkcon,npmat_,xstiff,ncmat_,mi,dtime,matname,
     &     thicke,mass,nmethod,buckling,rhsi,stx,sti,offset1,nload,
     &     nelemload,sideload,xload,nbody,p1,omx,p2,coriolis,bodyfx,
     &     element_state_values,element_state_offset,
     &     element_state_length,element_state_schema)
      implicit none
      integer mi(*)
      integer*8 element_state_offset,element_state_length,
     &     element_state_schema
      integer indexe,nelem,kon(*),nelcon(2,*),nrhcon(*),nalcon(2,*),
     &     ielmat(mi(3),*),ielorien(mi(3),*),norien,ntmat_,ithermal(*),
     &     iperturb(*),nplicon(0:ntmat_,*),nplkcon(0:ntmat_,*),npmat_,
     &     ncmat_,mass,nmethod,buckling,rhsi,coriolis,nload,
     &     nelemload(2,*),nbody,imat,iorien,ihyper,istiff,mattyp,kode,
     &     iint,i,j,k,l,node,id,iload
      real*8 co(3,*),element_state_values(*),vcur(0:mi(2),*),
     &     s(60,60),sm(60,60),
     &     ff(60),p1(3),p2(3),
     &     elcon(0:ncmat_,ntmat_,*),rhcon(0:1,ntmat_,*),
     &     alcon(0:6,ntmat_,*),alzero(*),orab(7,*),t0(*),t1(*),
     &     plicon(0:2*npmat_,ntmat_,*),plkcon(0:2*npmat_,ntmat_,*),
     &     xstiff(27,mi(1),*),dtime,thicke(mi(3),*),stx(6,mi(1),*),
     &     sti(6,mi(1),*),offset1,omx,bodyfx(3),xg(3,3),dm(3,3),
     &     db(3,3),ds(2,2),kg(18,18),mg(18,18),cg(18,18),q(3,3),
     &     stiff(21),rho,accnod(18),const,axisproj,
     &     coords(3),ul(18),t0l,t1l,elconloc(ncmat_),eth(6),
     &     plconloc(802),
     &     h,e,un,g,du(3,3),rot(3,3),vbub(3),vbout(3),
     &     uoff(18),aoff(18,18),f18(18),fdrill(18),fbody(18),
     &     ktl(18,18),kbase(18,18),kdrill(18,18),energy
      integer niter,ifail
      character*80 matname(*),amat
      character*20 sideload(*)
        real*8 xload(2,*),xcur(3,3),pres,fpres(18),kpres(18,18)
        real*8 hn(3),gdrill

       if(element_state_length.gt.0) then
        if(element_state_schema.ne.1.or.element_state_length.lt.3) then
          write(*,*) '*ERROR in e_c3d_mitc3p: invalid element state'
          write(*,*) ' element ',nelem
          call exit(201)
        endif
      endif

      if((nmethod.ne.1).and.(nmethod.ne.2).and.(nmethod.ne.3)) then
        write(*,*) '*ERROR in e_c3d_mitc3p: only linear static,'
        write(*,*) '       modal, and buckling analyses are supported'
        call exit(201)
      endif
      if(ithermal(1).ne.0) then
        write(*,*) '*ERROR in e_c3d_mitc3p: thermal coupling is not'
        write(*,*) '       implemented for the native S3 path'
        call exit(201)
      endif
      imat=ielmat(1,nelem)
      if(imat.le.0) then
        write(*,*) '*ERROR in e_c3d_mitc3p: missing material'
        call exit(201)
      endif
      iorien=0
      if(norien.gt.0) iorien=max(0,ielorien(1,nelem))
      if(iorien.ne.0) then
        write(*,*) '*ERROR in e_c3d_mitc3p: material orientations'
        write(*,*) '       are not implemented for the native S3 path'
        call exit(201)
      endif
      if(nelcon(1,imat).ne.2) then
        write(*,*) '*ERROR in e_c3d_mitc3p: only isotropic elastic'
        write(*,*) '       materials are supported at this stage'
        call exit(201)
      endif

      h=0.d0
      hn=0.d0
      coords=0.d0
      t0l=0.d0
      t1l=0.d0
      do j=1,3
        node=kon(indexe+j)
        hn(j)=thicke(1,indexe+j)
        h=h+hn(j)/3.d0
        do i=1,6
          ul(6*(j-1)+i)=vcur(i,node)
        enddo
        do i=1,3
          xg(j,i)=co(i,node)
          coords(i)=coords(i)+co(i,node)/3.d0
        enddo
      enddo
      if(h.le.0.d0) then
        write(*,*) '*ERROR in e_c3d_mitc3p: nonpositive thickness'
        call exit(201)
      endif
      if(minval(hn).le.0.d0) then
        write(*,*) '*ERROR in e_c3d_mitc3p: nonpositive nodal thickness'
        call exit(201)
      endif
      if((element_state_length.gt.0).and.
     &   (maxval(abs(hn-h)).gt.1.d-10*h)) then
        write(*,*) '*ERROR in e_c3d_mitc3p: nonlinear nodal thickness'
        write(*,*) '       is not yet supported'
        call exit(201)
      endif
      amat=matname(imat)
      kode=nelcon(1,imat)
      ihyper=0
      istiff=0
      iint=1
      call materialdata_me(elcon,nelcon,rhcon,nrhcon,alcon,nalcon,
     &     imat,amat,iorien,coords,orab,ntmat_,stiff,rho,nelem,
     &     ithermal,alzero,mattyp,t0l,t1l,ihyper,istiff,elconloc,
     &     eth,kode,plicon,nplicon,plkcon,nplkcon,npmat_,plconloc,
     &     mi(1),dtime,iint,xstiff,ncmat_,iperturb)
      if(ithermal(1).eq.0) rho=rhcon(1,1,imat)
      e=elconloc(1)
      un=elconloc(2)
      if((e.le.0.d0).or.(un.le.-1.d0).or.(un.ge.0.5d0)) then
        write(*,*) '*ERROR in e_c3d_mitc3p: invalid elastic constants'
        call exit(201)
      endif
      g=e/(2.d0*(1.d0+un))
      q=0.d0
      q(1,1)=e/(1.d0-un*un)
      q(1,2)=un*q(1,1)
      q(2,1)=q(1,2)
      q(2,2)=q(1,1)
      q(3,3)=g
      dm=h*q
      db=(h**3/12.d0)*q
      ds=0.d0
      ds(1,1)=5.d0*g*h/6.d0
      ds(2,2)=ds(1,1)
      s=0.d0
      sm=0.d0
      ff=0.d0
      kbase=0.d0
       call mitc3p_kglobal_nodal(xg,hn,e,un,kg)
       call mitc3p_offset_transform_nodal(xg,hn,offset1,kg)
       kbase=kg
      if(buckling.eq.1) then
        call mitc3p_kg_nodal(xg,stx(1,1,nelem),hn,kg)
        call mitc3p_offset_transform_nodal(xg,hn,offset1,kg)
        sm(1:18,1:18)=kg
        return
      endif
      s(1:18,1:18)=kg
      if((iperturb(1).eq.1).or.(iperturb(2).eq.1)) then
        call mitc3p_kg_nodal(xg,sti(1,1,nelem),hn,kg)
        call mitc3p_offset_transform_nodal(xg,hn,offset1,kg)
        s(1:18,1:18)=s(1:18,1:18)-kg
      endif
      call mitc3p_offset_matrix_nodal(xg,hn,offset1,aoff)
C     During an active nonlinear increment, replace the linear shell
C     tangent and return the force correction relative to the linear
C     internal-force recovery used by resultsmech_mitc3p. Keep the
C     Hughes-Brezzi drilling stabilization in both force and tangent.
      if((element_state_length.eq.3).and.(nmethod.eq.1)) then
        do i=1,3
          vbub(i)=element_state_values(element_state_offset+i)
        enddo
        call mitc3p_offset_state(xg,hn,offset1,ul,uoff,aoff)
        do i=1,3
          do j=1,3
            du(j,i)=uoff(6*(i-1)+j)
            rot(j,i)=uoff(6*(i-1)+j+3)
          enddo
        enddo
        call mitc3p_tl_bubble_equilibrium(xg,du,rot,vbub,h,e,un,
     &       1.d-8,30,energy,f18,ktl,vbout,niter,ifail,nelem)
        if(ifail.ne.0) then
          write(*,*) '*ERROR in e_c3d_mitc3p: bubble equilibrium failed'
          write(*,*) ' element, total seed iterations ',nelem,niter
          write(*,*) ' max abs translation, rotation ',
     &         maxval(abs(du)),maxval(abs(rot))
          write(*,*) ' starting bubble director ',vbub
          flush(6)
          nmethod=-999
          return
        endif
        call mitc3p_check_j_nl(xg,du,rot,vbout,h,ifail)
        if(ifail.ne.0) then
          write(*,*) '*INFO MITC3+ assembly rejected: invalid J',
     &         ' element=',nelem,' status=',ifail
          flush(6)
          nmethod=-999
          return
        endif
C       Keep the force and tangent in the element kernel's total
C       rotation-vector coordinates. The active solver update is additive;
C       the left-composed addshell update is dormant.
        call mitc3p_drill_gamma(xg,hn,g,gdrill)
        call mitc3p_tl_drilling_force(xg,du,rot,gdrill,fdrill)
        f18=f18+fdrill
C       ff is accumulated into fext during RHS assembly, whereas the
C       nonlinear internal force is recovered separately by resultsmech.
C       Keep applied pressure/body terms below in ff but do not leak the
C       internal-force reconstruction correction into fext.
        call mitc3p_tl_drilling_tangent(xg,du,rot,gdrill,kdrill)
        ktl=ktl+kdrill
        call mitc3p_offset_tangent(xg,hn,offset1,ul,f18,aoff,ktl)
        f18=matmul(transpose(aoff),f18)
        if(rhsi.eq.1) then
          ff(1:18)=0.d0
        else
          ff(1:18)=matmul(kbase,ul)-f18
        endif
        s(1:18,1:18)=ktl
        do i=1,3
          element_state_values(element_state_offset+i)=vbout(i)
        enddo
      endif
      if(nload.gt.0) then
        call nident2(nelemload,nelem,nload,id)
        if((id.gt.0).and.(nelemload(1,id).eq.nelem)) then
          do iload=id,1,-1
            if(nelemload(1,iload).ne.nelem) exit
            if(sideload(iload)(1:2).eq.'P2') then
              pres=-xload(1,iload)
            elseif((sideload(iload)(1:2).eq.'P1').or.
     &             (sideload(iload)(1:2).eq.'P ')) then
              pres=xload(1,iload)
            else
              write(*,*) '*ERROR in e_c3d_mitc3p: unsupported DLOAD'
              write(*,*) ' label ',sideload(iload)
              call exit(201)
            endif
            do j=1,3
              node=kon(indexe+j)
              do i=1,3
                xcur(j,i)=co(i,node)
                if((iperturb(1).eq.1).or.(iperturb(2).eq.1))
     &               xcur(j,i)=xcur(j,i)+vcur(i,node)
              enddo
            enddo
            call mitc3p_follower_pressure(xcur,pres,fpres,kpres)
            kpres=0.5d0*(kpres+transpose(kpres))
            ff(1:18)=ff(1:18)+fpres
            s(1:18,1:18)=s(1:18,1:18)-kpres
          enddo
        endif
      endif
      if((mass.eq.1).or.(coriolis.eq.1)) then
        if(rho.le.0.d0) then
          write(*,*) '*ERROR in e_c3d_mitc3p: positive density is'
          write(*,*) '       required for modal analysis'
          call exit(201)
        endif
         call mitc3p_mglobal_nodal(xg,rho,hn,kg)
         call mitc3p_offset_transform_nodal(xg,hn,offset1,kg)
        sm(1:18,1:18)=kg
        if(coriolis.eq.1) then
          cg=0.d0
           call mitc3p_coriolis_nodal(xg,rho,hn,omx,p2,offset1,cg)
          sm(1:18,1:18)=sm(1:18,1:18)+cg
        endif
      endif
      if((nbody.gt.0).or.(omx.gt.0.d0).or.
     &   (dabs(bodyfx(1)).gt.1.d-30).or.
     &   (dabs(bodyfx(2)).gt.1.d-30).or.
     &   (dabs(bodyfx(3)).gt.1.d-30)) then
        if(rho.le.0.d0) then
          write(*,*) '*ERROR in e_c3d_mitc3p: positive density is'
          write(*,*) '       required for body-force loading'
          call exit(201)
        endif
         call mitc3p_mglobal_nodal(xg,rho,hn,mg)
C       Centrifugal-load stiffness, matching the US3 convention:
C       rho*N_i*N_j*omega^2*(axis*axis^T-I).
        if(omx.gt.0.d0) then
          do i=1,3
            do j=1,3
              do k=1,3
                do l=1,3
                  const=p2(k)*p2(l)
                  if(k.eq.l) const=const-1.d0
                  s(6*(i-1)+k,6*(j-1)+l)=
     &                s(6*(i-1)+k,6*(j-1)+l)+
     &                omx*mg(6*(i-1)+k,6*(j-1)+l)*const
                enddo
              enddo
            enddo
          enddo
        endif
C       Consistent body and centrifugal force vector. The centrifugal
C       acceleration varies linearly over a triangle, so nodal values
C       integrate it exactly with the consistent shell mass matrix.
        if(rhsi.eq.1) then
          accnod=0.d0
          do i=1,3
            do k=1,3
              accnod(6*(i-1)+k)=bodyfx(k)
            enddo
            if(omx.gt.0.d0) then
              node=kon(indexe+i)
              axisproj=0.d0
              do k=1,3
                axisproj=axisproj+(co(k,node)-p1(k))*p2(k)
              enddo
              do k=1,3
                accnod(6*(i-1)+k)=accnod(6*(i-1)+k)+
     &              omx*((co(k,node)-p1(k))-axisproj*p2(k))
              enddo
            endif
          enddo
C         Inertia forces act on the midsurface. With a finite rotation the
C         offset arm turns with the shell, which also gives a load stiffness.
          fbody=matmul(mg,accnod)
          ff(1:18)=ff(1:18)+matmul(transpose(aoff),fbody)
          if((element_state_length.eq.3).and.(nmethod.eq.1)) then
            ktl=0.d0
            call mitc3p_offset_tangent(xg,hn,offset1,ul,fbody,aoff,ktl)
            s(1:18,1:18)=s(1:18,1:18)-ktl
          endif
        endif
      endif
      return
      end
