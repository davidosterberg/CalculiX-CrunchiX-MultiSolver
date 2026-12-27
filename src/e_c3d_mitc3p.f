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
      logical nonlin,loadstiff
      real*8 xr(3,3),an(3,3),arm(3,3),armcg(3,3)
      real*8 ucg(18),u1(18),umid(18)
      integer mi(*)
      integer*8 element_state_offset,element_state_length,
     &     element_state_schema
      integer indexe,nelem,kon(*),nelcon(2,*),nrhcon(*),nalcon(2,*),
     &     ielmat(mi(3),*),ielorien(mi(3),*),norien,ntmat_,ithermal(*),
     &     iperturb(*),nplicon(0:ntmat_,*),nplkcon(0:ntmat_,*),npmat_,
     &     ncmat_,mass,nmethod,buckling,rhsi,coriolis,nload,
     &     nelemload(2,*),nbody,imat,nlayer,islin,i,j,k,l,node,id,iload
      real*8 co(3,*),element_state_values(*),vcur(0:mi(2),*),
     &     s(60,60),sm(60,60),
     &     ff(60),p1(3),p2(3),
     &     elcon(0:ncmat_,ntmat_,*),rhcon(0:1,ntmat_,*),
     &     alcon(0:6,ntmat_,*),alzero(*),orab(7,*),t0(*),t1(*),
     &     plicon(0:2*npmat_,ntmat_,*),plkcon(0:2*npmat_,ntmat_,*),
     &     xstiff(27,mi(1),*),dtime,thicke(mi(3),*),stx(6,mi(1),*),
     &     sti(6,mi(1),*),offset1,omx,bodyfx(3),xg(3,3),
     &     kg(18,18),mg(18,18),cg(18,18),tm(3,3),tmg(18,18),
     &     sec(49),df(5,5,3),rzf(3,3),zcg,rrot,offcg,
     &     acg(18,18),xl(0:mi(3)),ql(3,3,mi(3)),rzl(3,mi(3)),
     &     gl(2,2,0:mi(3)),rho,accnod(18),const,axisproj,
     &     coords(3),ul(18),h,g,du(3,3),rot(3,3),vbub(3),vbout(3),
     &     uoff(18),aoff(18,18),f18(18),fdrill(18),fbody(18),
     &     ktl(18,18),kbase(18,18),kdrill(18,18),energy
      integer niter,ifail
      character*80 matname(*)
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
      call mitc_layer_count(mi,ielmat(1,nelem),nlayer)
      call mitc_section_mass(rhcon,ntmat_,mi,ielmat(1,nelem),
     &     thicke(1,indexe+1),3,hn,rho,zcg,rrot)
      h=0.d0
      coords=0.d0
      do j=1,3
        node=kon(indexe+j)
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
C     The element is that of the midsurface; the nodes are on the
C     reference surface, at the distance arm (offset).
      xr=xg
      call mitc_midsurface(3,nelem,xr,hn,offset1,xg,an)
      call mitc3p_csys(xg,tm,tmg)
      call mitc_shell_section(elcon,nelcon,ncmat_,ntmat_,mi,
     &     ielmat(1,nelem),ielorien(1,nelem),norien,orab,
     &     thicke(1,indexe+1),coords,tm,nelem,sec,g,df,rzf,xl,ql,rzl,
     &     gl)
C     Offset of the centre of mass, for mass, body forces and Coriolis.
      offcg=offset1-zcg
      do i=1,3
        arm(:,i)=-offset1*hn(i)*an(:,i)
        armcg(:,i)=-offcg*hn(i)*an(:,i)
      enddo
C     Section points with the linear stress distribution of a laminate.
      islin=1
      if(nlayer.gt.1) islin=13
C     The state is supplied in nonlinear increments and in a perturbation
C     frequency or buckling step about a nonlinear solution, see
C     mafillsmmain. A buckling step has no load stiffness.
      nonlin=(element_state_length.eq.3).and.(nmethod.le.2)
      loadstiff=(nonlin.and.(iperturb(1).ne.1)).or.(mass.eq.1)
      s=0.d0
      sm=0.d0
      ff=0.d0
      kbase=0.d0
       call mitc3p_kglobal_nodal_mat(xg,hn,sec,g,kg)
       call mitc_arm_transform(3,arm,kg)
       kbase=kg
      if((buckling.eq.1).and.
     &   (maxval(abs(hn-h)).le.1.d-10*h)) then
C       Stresses of the buckling load in the shell, which has the deformed
C       shape of a nonlinear preload. The offset arm carries the change of
C       the midsurface forces. Variable thickness: see below.
        do j=1,3
          call ccx_element_state_get_buckling(kon(indexe+j),
     &         ul(6*j-5),u1(6*j-5))
        enddo
        call mitc_arm_state(3,arm,ul,uoff,aoff)
        do j=1,3
          do i=1,3
            du(i,j)=uoff(6*(j-1)+i)
            rot(i,j)=uoff(6*(j-1)+i+3)
          enddo
        enddo
        umid=matmul(aoff,u1)
        do i=1,3
          vbub(i)=tm(3,i)
          if(element_state_length.eq.3)
     &         vbub(i)=element_state_values(element_state_offset+i)
        enddo
        call mitc3p_tl_bubble_equilibrium_mat(xg,du,rot,vbub,h,sec,
     &         1.d-8,30,energy,f18,ktl,vbout,niter,ifail,nelem)
        if(ifail.ne.0) then
          write(*,*) '*ERROR in e_c3d_mitc3p: bubble equilibrium'
          write(*,*) '       failed for buckling, element ',nelem
          call exit(201)
        endif
        call mitc3p_tl_buckle_mat(xg,du,rot,vbout,h,sec,umid,kg)
        umid=matmul(ktl,umid)
        call mitc_arm_tangent(3,arm,ul,umid,aoff,kg)
        sm(1:18,1:18)=-kg
C       Body forces of the buckling load act at the end of the arms.
        if((nbody.gt.0).or.(omx.gt.0.d0)) then
          call mitc3p_mglobal_section(xg,rho,rrot,hn,kg)
          call mitc_arm_state(3,armcg,ul,ucg,acg)
          call mitc_inertia_load(3,xr,armcg,ucg,bodyfx,omx,p1,p2,
     &         kg,fbody,ktl)
          ktl=0.d0
          call mitc_arm_tangent(3,armcg,ul,fbody,acg,ktl)
          sm(1:18,1:18)=sm(1:18,1:18)+ktl
        endif
        return
      endif
      if(buckling.eq.1) then
        call mitc3p_kg_nodal(xg,stx(1,islin,nelem),hn,kg)
        call mitc_arm_transform(3,arm,kg)
        sm(1:18,1:18)=kg
        return
      endif
      s(1:18,1:18)=kg
      if((iperturb(1).eq.1).or.(iperturb(2).eq.1)) then
        call mitc3p_kg_nodal(xg,sti(1,islin,nelem),hn,kg)
        call mitc_arm_transform(3,arm,kg)
        s(1:18,1:18)=s(1:18,1:18)-kg
      endif
C     During an active nonlinear increment, replace the linear shell
C     tangent and return the force correction relative to the linear
C     internal-force recovery used by resultsmech_mitc3p. Keep the
C     Hughes-Brezzi drilling stabilization in both force and tangent.
      if(nonlin) then
        do i=1,3
          vbub(i)=element_state_values(element_state_offset+i)
        enddo
        call mitc_arm_state(3,arm,ul,uoff,aoff)
        do i=1,3
          do j=1,3
            du(j,i)=uoff(6*(i-1)+j)
            rot(j,i)=uoff(6*(i-1)+j+3)
          enddo
        enddo
        call mitc3p_tl_bubble_equilibrium_mat(xg,du,rot,vbub,h,sec,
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
        call mitc_arm_tangent(3,arm,ul,f18,aoff,ktl)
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
C     Buckling about a nonlinear solution: the loads of the preload are
C     no longer known, but its body forces still act on the turned arms.
      if(nonlin.and.(.not.loadstiff)) then
        call mitc_body_force(nelem,3,0,fbody)
        call mitc_arm_state(3,armcg,ul,ucg,acg)
        ktl=0.d0
        call mitc_arm_tangent(3,armcg,ul,fbody,acg,ktl)
        s(1:18,1:18)=s(1:18,1:18)-ktl
      elseif(nonlin.and.(iperturb(1).ne.1)) then
        fbody=0.d0
        call mitc_body_force(nelem,3,1,fbody)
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
C           Load stiffness: not in a linear static or buckling step, as for
C           the other elements.
            if(loadstiff.and.(nonlin.or.(iperturb(1).eq.1).or.
     &           (iperturb(2).eq.1)))
     &           s(1:18,1:18)=s(1:18,1:18)-kpres
          enddo
        endif
      endif
      if((mass.eq.1).or.(coriolis.eq.1)) then
        if(rho.le.0.d0) then
          write(*,*) '*ERROR in e_c3d_mitc3p: positive density is'
          write(*,*) '       required for modal analysis'
          call exit(201)
        endif
         call mitc3p_mglobal_section(xg,rho,rrot,hn,kg)
        if(nonlin) then
          call mitc_arm_state(3,armcg,ul,ucg,acg)
          call mitc_current_mass(3,tm(3,:),ul,kg)
          kg=matmul(transpose(acg),matmul(kg,acg))
        else
          call mitc_arm_transform(3,armcg,kg)
        endif
        sm(1:18,1:18)=kg
        if(coriolis.eq.1) then
          cg=0.d0
           call mitc3p_coriolis_nodal(xg,rho,hn,omx,p2,0.d0,cg)
          call mitc_arm_transform(3,armcg,cg)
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
        call mitc3p_mglobal_section(xg,rho,rrot,hn,mg)
C       The forces act on the centre of mass. In NLGEOM they follow its
C       current position; the offset arm turns with the shell. As for the
C       other elements the centrifugal stiffness is not used in a linear
C       static analysis.
        ucg=0.d0
        if(nonlin) then
          call mitc_arm_state(3,armcg,ul,ucg,acg)
        else
          call mitc_arm_matrix(3,armcg,acg)
        endif
        call mitc_inertia_load(3,xr,armcg,ucg,bodyfx,omx,p1,p2,
     &       mg,fbody,ktl)
        if(rhsi.eq.1) ff(1:18)=ff(1:18)+
     &       matmul(transpose(acg),fbody)
        if(nonlin.and.(iperturb(1).ne.1))
     &       call mitc_body_force(nelem,3,1,fbody)
        if(nonlin.and.loadstiff) then
          call mitc_arm_tangent(3,armcg,ul,fbody,acg,ktl)
          s(1:18,1:18)=s(1:18,1:18)-ktl
        elseif(loadstiff) then
          s(1:18,1:18)=s(1:18,1:18)-
     &         matmul(transpose(acg),matmul(ktl,acg))
        endif
      endif
      return
      end
