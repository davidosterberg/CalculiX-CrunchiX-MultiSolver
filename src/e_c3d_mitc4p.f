      subroutine e_c3d_mitc4p(co,vcur,kon,indexe,nelem,s,sm,ff,elcon,
     &     nelcon,rhcon,nrhcon,alcon,nalcon,alzero,ielmat,ielorien,
     &     norien,orab,ntmat_,t0,t1,ithermal,iperturb,plicon,nplicon,
     &     plkcon,nplkcon,npmat_,xstiff,ncmat_,mi,dtime,matname,
     &     thicke,mass,nmethod,buckling,rhsi,stx,sti,offset1,nload,
     &     nelemload,sideload,xload,nbody,p1,omx,p2,
     &     coriolis,bodyfx,element_state_values,
     &     element_state_offset,element_state_length,
     &     element_state_schema)
      implicit none
      integer mi(*)
      integer*8 element_state_offset,element_state_length,
     &     element_state_schema
      integer indexe,nelem,kon(*),nelcon(2,*),nrhcon(*),nalcon(2,*),
     &     ielmat(mi(3),*),ielorien(mi(3),*),norien,ntmat_,ithermal(*),
     &     iperturb(*),nplicon(0:ntmat_,*),nplkcon(0:ntmat_,*),npmat_,
     &     ncmat_,mass,nmethod,buckling,rhsi,coriolis,nload,
     &     nelemload(2,*),
     &     nbody,
     &     imat,iorien,ihyper,istiff,mattyp,kode,iint,i,j,k,l,node,
     &     id,iload
      real*8 co(3,*),vcur(0:mi(2),*),element_state_values(*),
     &     xload(2,*),p1(3),
     &     s(60,60),sm(60,60),ff(60),p2(3),
     &     elcon(0:ncmat_,ntmat_,*),rhcon(0:1,ntmat_,*),
     &     alcon(0:6,ntmat_,*),alzero(*),orab(7,*),t0(*),t1(*),
     &     plicon(0:2*npmat_,ntmat_,*),plkcon(0:2*npmat_,ntmat_,*),
     &     xstiff(27,mi(1),*),dtime,thicke(mi(3),*),stx(6,mi(1),*),
     &     sti(6,mi(1),*),offset1,
     &     omx,bodyfx(3),
     &     xg(4,3),dm(3,3),db(3,3),ds(2,2),kg(24,24),mg(24,24),
     &     q(3,3),
     &     stiff(21),rho,coords(3),t0l,t1l,elconloc(ncmat_),eth(6),
     &     plconloc(802),h,e,un,g,ul(24),uoff(24),aoff(24,24),
     &     kbase(24,24),kdrill(24,24),fint(24),ktl(24,24),energy,
     &     du(3,4),rot(3,4),
     &     gdrill,fdrill(24),accnod(24),mgload(24,24),
     &     axisproj,const
      real*8 tmg(24,24),tm(3,3)
      real*8 hn(4)
      real*8 xcur(4,3),pres,fpres(24),kpres(24,24)
      character*20 sideload(*)
      character*80 matname(*),amat

      if((nmethod.ne.1).and.(nmethod.ne.2).and.(nmethod.ne.3)) then
        write(*,*) '*ERROR in e_c3d_mitc4p: only linear static and'
        write(*,*) '       linear frequency and buckling analyses'
        write(*,*) '       are supported'
        call exit(201)
      endif
      if(ithermal(1).ne.0) then
        write(*,*) '*ERROR in e_c3d_mitc4p: thermal coupling is not'
        write(*,*) '       implemented for the native S4 path'
        call exit(201)
      endif

      imat=ielmat(1,nelem)
      if(imat.le.0) then
        write(*,*) '*ERROR in e_c3d_mitc4p: missing material'
        call exit(201)
      endif
      iorien=0
      if(norien.gt.0) iorien=max(0,ielorien(1,nelem))
      if(iorien.ne.0) then
        write(*,*) '*ERROR in e_c3d_mitc4p: material orientations'
        write(*,*) '       are not implemented for the native S4 path'
        call exit(201)
      endif
      if(nelcon(1,imat).ne.2) then
        write(*,*) '*ERROR in e_c3d_mitc4p: only isotropic elastic'
        write(*,*) '       materials are supported at this stage'
        call exit(201)
      endif

      h=0.d0
      hn=0.d0
      coords=0.d0
      t0l=0.d0
      t1l=0.d0
      do j=1,4
        node=kon(indexe+j)
        hn(j)=thicke(1,indexe+j)
        h=h+0.25d0*hn(j)
        do i=1,3
          xg(j,i)=co(i,node)
          coords(i)=coords(i)+0.25d0*co(i,node)
        enddo
      enddo
      if(h.le.0.d0) then
        write(*,*) '*ERROR in e_c3d_mitc4p: nonpositive thickness'
        call exit(201)
      endif
      if(minval(hn).le.0.d0) then
        write(*,*) '*ERROR in e_c3d_mitc4p: nonpositive nodal thickness'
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
      e=elconloc(1)
      un=elconloc(2)
      if(ithermal(1).eq.0) rho=rhcon(1,1,imat)
      if((e.le.0.d0).or.(un.le.-1.d0).or.(un.ge.0.5d0)) then
        write(*,*) '*ERROR in e_c3d_mitc4p: invalid elastic constants'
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
      call mitc4p_kglobal_nodal(xg,hn,e,un,kg)
      call mitc4p_offset_transform_nodal(xg,hn,offset1,kg)
      kbase=kg
      s=0.d0
      sm=0.d0
      ff=0.d0
      if(buckling.eq.1) then
        call mitc4p_kg_nodal(xg,stx(1,1,nelem),hn,kg)
        call mitc4p_offset_transform_nodal(xg,hn,offset1,kg)
        sm(1:24,1:24)=kg
        return
      endif
      s(1:24,1:24)=kg
      if((iperturb(1).eq.1).or.(iperturb(2).eq.1)) then
        call mitc4p_kg_nodal(xg,sti(1,1,nelem),hn,kg)
        call mitc4p_offset_transform_nodal(xg,hn,offset1,kg)
        s(1:24,1:24)=s(1:24,1:24)-kg
      endif
      if(element_state_length.gt.0) then
        if(element_state_schema.ne.1.or.element_state_length.ne.1) then
          write(*,*) '*ERROR in e_c3d_mitc4p: invalid element state'
          write(*,*) ' element ',nelem
          call exit(201)
        endif
      endif
C     A state record is supplied only during active nonlinear increments.
C     The results-output flag is not set during Newton assembly.
      if((element_state_length.eq.1).and.(nmethod.eq.1)) then
        do j=1,4
          node=kon(indexe+j)
          do i=1,6
            ul(6*(j-1)+i)=vcur(i,node)
          enddo
        enddo
        call mitc4p_offset_matrix_nodal(xg,hn,offset1,aoff)
        uoff=matmul(aoff,ul)
        do j=1,4
          do i=1,3
            du(i,j)=uoff(6*(j-1)+i)
            rot(i,j)=uoff(6*(j-1)+i+3)
          enddo
        enddo
C       Use nodal thickness kinematics and total additive rotation-vector
C       derivatives, matching resultsini's active DOF update.
        call mitc4p_tl_integral_nodal(xg,du,rot,hn,e,un,energy,
     &       fint,ktl)
        call mitc4p_csys(xg,tm,tmg)
        fint=matmul(transpose(tmg),fint)
        ktl=matmul(transpose(tmg),matmul(ktl,tmg))
        fint=matmul(transpose(aoff),fint)
        ktl=matmul(transpose(aoff),matmul(ktl,aoff))
        call mitc4p_drill_gamma(xg,hn,g,gdrill)
        call mitc4p_tl_drilling_force(xg,du,rot,gdrill,fdrill)
        fint=fint+matmul(transpose(aoff),fdrill)
        call mitc4p_tl_drilling_tangent(xg,du,rot,gdrill,kdrill)
        ktl=ktl+matmul(transpose(aoff),matmul(kdrill,aoff))
C       RHS assembly accumulates ff into fext; resultsmech independently
C       recovers fint. Only force recovery needs the baseline correction.
        if(rhsi.eq.1) then
          ff(1:24)=0.d0
        else
          ff(1:24)=matmul(kbase,ul)-fint
        endif
        s(1:24,1:24)=ktl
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
              write(*,*) '*ERROR in e_c3d_mitc4p: unsupported DLOAD'
              write(*,*) ' label ',sideload(iload)
              call exit(201)
            endif
            do j=1,4
              node=kon(indexe+j)
              do i=1,3
                xcur(j,i)=co(i,node)
                if((iperturb(1).eq.1).or.(iperturb(2).eq.1))
     &               xcur(j,i)=xcur(j,i)+vcur(i,node)
              enddo
            enddo
            call mitc4p_follower_pressure(xcur,pres,fpres,kpres)
            kpres=0.5d0*(kpres+transpose(kpres))
            ff(1:24)=ff(1:24)+fpres
            s(1:24,1:24)=s(1:24,1:24)-kpres
          enddo
        endif
      endif
      if((nbody.gt.0).or.(omx.gt.0.d0).or.
     &   (dabs(bodyfx(1)).gt.1.d-30).or.
     &   (dabs(bodyfx(2)).gt.1.d-30).or.
     &   (dabs(bodyfx(3)).gt.1.d-30)) then
        if(rho.le.0.d0) then
          write(*,*) '*ERROR in e_c3d_mitc4p: positive density is'
          write(*,*) '       required for body-force loading'
          call exit(201)
        endif
        call mitc4p_mglobal_nodal(xg,rho,hn,mgload)
        call mitc4p_offset_transform_nodal(xg,hn,offset1,mgload)
C       Centrifugal stiffness matches the native S3 / US3 convention.
        if(omx.gt.0.d0) then
          do i=1,4
            do j=1,4
              do k=1,3
                do l=1,3
                  const=p2(k)*p2(l)
                  if(k.eq.l) const=const-1.d0
                  s(6*(i-1)+k,6*(j-1)+l)=
     &                 s(6*(i-1)+k,6*(j-1)+l)+
     &                 omx*mgload(6*(i-1)+k,6*(j-1)+l)*const
                enddo
              enddo
            enddo
          enddo
        endif
        if(rhsi.eq.1) then
          accnod=0.d0
          do i=1,4
            node=kon(indexe+i)
            do k=1,3
              accnod(6*(i-1)+k)=bodyfx(k)
            enddo
            if(omx.gt.0.d0) then
              axisproj=0.d0
              do k=1,3
                axisproj=axisproj+(co(k,node)-p1(k))*p2(k)
              enddo
              do k=1,3
                accnod(6*(i-1)+k)=accnod(6*(i-1)+k)+
     &               omx*((co(k,node)-p1(k))-axisproj*p2(k))
              enddo
            endif
          enddo
          ff(1:24)=ff(1:24)+matmul(mgload,accnod)
        endif
      endif
      if((mass.eq.1).or.(coriolis.eq.1)) then
        if(rho.le.0.d0) then
          write(*,*) '*ERROR in e_c3d_mitc4p: positive density is'
          write(*,*) '       required for modal analysis'
          call exit(201)
        endif
        call mitc4p_mglobal_nodal(xg,rho,hn,mg)
        call mitc4p_offset_transform_nodal(xg,hn,offset1,mg)
        sm(1:24,1:24)=mg
        if(coriolis.eq.1) then
          call mitc4p_coriolis_nodal(xg,rho,hn,omx,p2,offset1,sm)
        endif
      endif
      return
      end
