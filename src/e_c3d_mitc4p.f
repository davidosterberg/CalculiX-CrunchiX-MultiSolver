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
      logical nonlin,loadstiff
      real*8 xr(4,3),an(3,4),arm(3,4),armcg(3,4)
      real*8 ucg(24),u1(24),umid(24)
      integer mi(*)
      integer*8 element_state_offset,element_state_length,
     &     element_state_schema
      integer indexe,nelem,kon(*),nelcon(2,*),nrhcon(*),nalcon(2,*),
     &     ielmat(mi(3),*),ielorien(mi(3),*),norien,ntmat_,ithermal(*),
     &     iperturb(*),nplicon(0:ntmat_,*),nplkcon(0:ntmat_,*),npmat_,
     &     ncmat_,mass,nmethod,buckling,rhsi,coriolis,nload,
     &     nelemload(2,*),
     &     nbody,
     &     imat,nlayer,islin,i,j,k,l,node,id,iload
      real*8 co(3,*),vcur(0:mi(2),*),element_state_values(*),
     &     xload(2,*),p1(3),
     &     s(60,60),sm(60,60),ff(60),p2(3),
     &     elcon(0:ncmat_,ntmat_,*),rhcon(0:1,ntmat_,*),
     &     alcon(0:6,ntmat_,*),alzero(*),orab(7,*),t0(*),t1(*),
     &     plicon(0:2*npmat_,ntmat_,*),plkcon(0:2*npmat_,ntmat_,*),
     &     xstiff(27,mi(1),*),dtime,thicke(mi(3),*),stx(6,mi(1),*),
     &     sti(6,mi(1),*),offset1,
     &     omx,bodyfx(3),
     &     xg(4,3),kg(24,24),mg(24,24),cg(24,24),rho,coords(3),h,g,
     &     ul(24),uoff(24),aoff(24,24),acg(24,24),
     &     kdrill(24,24),fint(24),ktl(24,24),energy,cm(28,28),
     &     tm(3,3),tmg(24,24),sec(49),df(5,5,3),rzf(3,3),zcg,rrot,offcg,
     &     xl(0:mi(3)),ql(3,3,mi(3)),rzl(3,mi(3)),gl(2,2,0:mi(3)),
     &     du(3,4),rot(3,4),
     &     gdrill,fdrill(24),fbody(24),accnod(24),mgload(24,24),
     &     axisproj,const
      real*8 hn(4)
      real*8 xcur(4,3),pres,fpres(24),kpres(24,24)
      character*20 sideload(*)
      character*80 matname(*)

      call mitc4p_set_context(nelem,-1)
      if(norien.gt.0) then
        call mitc4p_set_context(nelem,ielorien(1,nelem))
      endif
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
      call mitc_layer_count(mi,ielmat(1,nelem),nlayer)
      call mitc_section_mass(rhcon,ntmat_,mi,ielmat(1,nelem),
     &     thicke(1,indexe+1),4,hn,rho,zcg,rrot)

      h=0.d0
      coords=0.d0
      do j=1,4
        node=kon(indexe+j)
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

C     The element is that of the midsurface; the nodes are on the
C     reference surface, at the distance arm (offset).
      xr=xg
      call mitc_midsurface(4,nelem,xr,hn,offset1,xg,an)
      call mitc4p_csys(xg,tm,tmg)
      call mitc_shell_section(elcon,nelcon,ncmat_,ntmat_,mi,
     &     ielmat(1,nelem),ielorien(1,nelem),norien,orab,
     &     thicke(1,indexe+1),coords,tm,nelem,sec,g,df,rzf,xl,ql,rzl,
     &     gl)
C     Offset of the centre of mass, for mass, body forces and Coriolis.
      offcg=offset1-zcg
      do i=1,4
        arm(:,i)=-offset1*hn(i)*an(:,i)
        armcg(:,i)=-offcg*hn(i)*an(:,i)
      enddo
C     Section points with the linear stress distribution of a laminate.
      islin=1
      if(nlayer.gt.1) islin=17
C     The state is supplied in nonlinear increments and in a perturbation
C     frequency or buckling step about a nonlinear solution, see
C     mafillsmmain. A buckling step has no load stiffness.
      nonlin=(element_state_length.eq.1).and.(nmethod.le.2)
      loadstiff=(nonlin.and.(iperturb(1).ne.1)).or.(mass.eq.1)
      s=0.d0
      sm=0.d0
      ff=0.d0
      if(buckling.eq.1) then
C       Stresses of the buckling load in the shell, which has the deformed
C       shape of a nonlinear preload. The offset arm carries the change of
C       the midsurface forces.
        do j=1,4
          call ccx_element_state_get_buckling(kon(indexe+j),
     &         ul(6*j-5),u1(6*j-5))
        enddo
        call mitc_arm_state(4,arm,ul,uoff,aoff)
        do j=1,4
          do i=1,3
            du(i,j)=uoff(6*(j-1)+i)
            rot(i,j)=uoff(6*(j-1)+i+3)
          enddo
        enddo
        umid=matmul(aoff,u1)
        call mitc4p_tl_metric_prepare_mat(xg,hn,sec,cm)
        call mitc4p_tl_metric_eval(cm,xg,du,rot,1,energy,fint,ktl)
        call mitc4p_tl_metric_buckle(cm,xg,du,rot,umid,kg)
        umid=matmul(ktl,umid)
        call mitc_arm_tangent(4,arm,ul,umid,aoff,kg)
        sm(1:24,1:24)=-kg
C       Body forces of the buckling load act at the end of the arms.
        if((nbody.gt.0).or.(omx.gt.0.d0)) then
          call mitc4p_mglobal_section(xg,rho,rrot,hn,kg)
          call mitc_arm_state(4,armcg,ul,ucg,acg)
          call mitc_inertia_load(4,xr,armcg,ucg,bodyfx,omx,p1,p2,
     &         kg,fbody,ktl)
          ktl=0.d0
          call mitc_arm_tangent(4,armcg,ul,fbody,acg,ktl)
          sm(1:24,1:24)=sm(1:24,1:24)+ktl
        endif
        return
      endif
      if(element_state_length.gt.0) then
        if(element_state_schema.ne.1.or.element_state_length.ne.1) then
          write(*,*) '*ERROR in e_c3d_mitc4p: invalid element state'
          write(*,*) ' element ',nelem
          call exit(201)
        endif
      endif
      if(nonlin) then
        do j=1,4
          node=kon(indexe+j)
          do i=1,6
            ul(6*(j-1)+i)=vcur(i,node)
          enddo
        enddo
        call mitc_arm_state(4,arm,ul,uoff,aoff)
        do j=1,4
          do i=1,3
            du(i,j)=uoff(6*(j-1)+i)
            rot(i,j)=uoff(6*(j-1)+i+3)
          enddo
        enddo
C       Total additive rotation-vector derivatives, matching resultsini's
C       active DOF update. The internal force is recovered separately in
C       resultsmech_mitc4p, so ff holds external loads only.
        call mitc4p_tl_metric_prepare_mat(xg,hn,sec,cm)
        call mitc4p_tl_metric_eval(cm,xg,du,rot,1,energy,fint,ktl)
        call mitc4p_drill_gamma(xg,hn,g,gdrill)
        call mitc4p_tl_drilling_response(xg,du,rot,gdrill,1,fdrill,
     &       kdrill)
        ktl=ktl+kdrill
        fint=fint+fdrill
        call mitc_arm_tangent(4,arm,ul,fint,aoff,ktl)
        s(1:24,1:24)=ktl
      else
        call mitc4p_kglobal_nodal_mat(xg,hn,sec,g,kg)
        call mitc_arm_transform(4,arm,kg)
        s(1:24,1:24)=kg
        if((iperturb(1).eq.1).or.(iperturb(2).eq.1)) then
          call mitc4p_kg_nodal(xg,sti(1,islin,nelem),hn,kg)
          call mitc_arm_transform(4,arm,kg)
          s(1:24,1:24)=s(1:24,1:24)-kg
        endif
      endif
C     Buckling about a nonlinear solution: the loads of the preload are
C     no longer known, but its body forces still act on the turned arms.
      if(nonlin.and.(.not.loadstiff)) then
        call mitc_body_force(nelem,4,0,fbody)
        call mitc_arm_state(4,armcg,ul,ucg,acg)
        ktl=0.d0
        call mitc_arm_tangent(4,armcg,ul,fbody,acg,ktl)
        s(1:24,1:24)=s(1:24,1:24)-ktl
      elseif(nonlin.and.(iperturb(1).ne.1)) then
        fbody=0.d0
        call mitc_body_force(nelem,4,1,fbody)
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
C           Load stiffness: not in a linear static or buckling step, as for
C           the other elements.
            if(loadstiff.and.(nonlin.or.(iperturb(1).eq.1).or.
     &           (iperturb(2).eq.1)))
     &           s(1:24,1:24)=s(1:24,1:24)-kpres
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
        call mitc4p_mglobal_section(xg,rho,rrot,hn,mgload)
C       The forces act on the centre of mass. In NLGEOM they follow its
C       current position; the offset arm turns with the shell. As for the
C       other elements the centrifugal stiffness is not used in a linear
C       static analysis.
        ucg=0.d0
        if(nonlin) then
          call mitc_arm_state(4,armcg,ul,ucg,acg)
        else
          call mitc_arm_matrix(4,armcg,acg)
        endif
        call mitc_inertia_load(4,xr,armcg,ucg,bodyfx,omx,p1,p2,
     &       mgload,fbody,ktl)
        if(rhsi.eq.1) ff(1:24)=ff(1:24)+
     &       matmul(transpose(acg),fbody)
        if(nonlin.and.(iperturb(1).ne.1))
     &       call mitc_body_force(nelem,4,1,fbody)
        if(nonlin.and.loadstiff) then
          call mitc_arm_tangent(4,armcg,ul,fbody,acg,ktl)
          s(1:24,1:24)=s(1:24,1:24)-ktl
        elseif(loadstiff) then
          s(1:24,1:24)=s(1:24,1:24)-
     &         matmul(transpose(acg),matmul(ktl,acg))
        endif
      endif
      if((mass.eq.1).or.(coriolis.eq.1)) then
        if(rho.le.0.d0) then
          write(*,*) '*ERROR in e_c3d_mitc4p: positive density is'
          write(*,*) '       required for modal analysis'
          call exit(201)
        endif
        call mitc4p_mglobal_section(xg,rho,rrot,hn,mg)
        if(nonlin) then
          call mitc_arm_state(4,armcg,ul,ucg,acg)
          call mitc_current_mass(4,tm(3,:),ul,mg)
          mg=matmul(transpose(acg),matmul(mg,acg))
        else
          call mitc_arm_transform(4,armcg,mg)
        endif
        sm(1:24,1:24)=mg
        if(coriolis.eq.1) then
          cg=0.d0
          call mitc4p_coriolis_nodal(xg,rho,hn,omx,p2,0.d0,cg)
          call mitc_arm_transform(4,armcg,cg)
          sm(1:24,1:24)=sm(1:24,1:24)+cg
        endif
      endif
      return
      end
