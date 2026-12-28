      subroutine resultsmech_mitc3p(co,kon,ipkon,nelem,v,stx,eme,
     &     elcon,nelcon,rhcon,nrhcon,alcon,nalcon,alzero,ielmat,
     &     ielorien,norien,orab,ntmat_,t0,t1,ithermal,iperturb,
     &     plicon,nplicon,plkcon,nplkcon,npmat_,xstiff,ncmat_,mi,
     &     dtime,matname,thicke,prop,ielprop,fn,calcul_fn,nmethod)
      implicit none
C     xr: nodes, xg: midsurface; tmr: element axes of the nodes, used for
C     local output (mitc_output_axes)
      real*8 xr(3,3),an(3,3),arm(3,3),tmr(3,3)
      integer mi(*),kon(*),ipkon(*),nelem,nelcon(2,*),nrhcon(*),
     &     nalcon(2,*),ielmat(mi(3),*),ielorien(mi(3),*),norien,
     &     ntmat_,ithermal(*),iperturb(*),nplicon(0:ntmat_,*),
     &     nplkcon(0:ntmat_,*),npmat_,ncmat_,nmethod,calcul_fn,
     &     ielprop(*),masszero,nloadzero,nbodyzero,neldummy(2,1),
     &     i,j,k,node,indexe,rhsizero,nlgeom_mitc3p,state_capacity,
     &     iperturb_base(2),nlayer
        integer niter,ifail,irecover
       integer*8 state_offset,state_length,state_schema,
     &     state_schema_out
       integer state_length_out
      character*80 matname(*)
      character*20 sideloadzero(1)
      real*8 co(3,*),v(0:mi(2),*),stx(6,mi(1),*),eme(6,mi(1),*),
     &     elcon(0:ncmat_,ntmat_,*),rhcon(0:1,ntmat_,*),
     &     alcon(0:6,ntmat_,*),alzero(*),orab(7,*),t0(*),t1(*),
     &     plicon(0:2*npmat_,ntmat_,*),plkcon(0:2*npmat_,ntmat_,*),
     &     xstiff(27,mi(1),*),dtime,thicke(mi(3),*),prop(*),
     &     fn(0:mi(2),*),xg(3,3),st(6,6),ep(6,6),
     &     ul(18),flocal(18),s(60,60),sbase(18,18),sm(60,60),
     &     ff(60),h,offset,
     &     omzero,bodyzero(3),p2(3),
     &     state_values(3),uoff(18),aoff(18,18),du(3,3),
     &     rot(3,3),vbub(3),stmid(6,3),xloadzero(2,1)
      real*8 bubble_total_time,bubble_loop_time,bubble_final_time,
     &     bubble_hessian_time,bubble_strain_time,
     &     bubble_material_time,bubble_geometric_time,energy
       real*8 hn3(3),tm(3,3),tmg(18,18),coords(3),sec(49),
     &     gd,df(5,5,3),rzf(3,3),slin(6,6),duref(3,3),
     &     e3(5,3,3),f3(3,3,3,3),xl(0:mi(3)),ql(3,3,mi(3)),
     &     rzl(3,mi(3)),gl(2,2,0:mi(3))
       indexe=ipkon(nelem)
       h=0.d0
       hn3=0.d0
       call mitc_layer_count(mi,ielmat(1,nelem),nlayer)
       do j=1,3
         node=kon(indexe+j)
         do k=1,nlayer
           hn3(j)=hn3(j)+thicke(k,indexe+j)
         enddo
         h=h+hn3(j)/3.d0
        do k=1,3
          xg(j,k)=co(k,node)
        enddo
        do k=1,6
          ul(6*(j-1)+k)=v(k,node)
        enddo
      enddo
      if(ielmat(1,nelem).le.0) then
        write(*,*) '*ERROR in resultsmech_mitc3p: missing material'
        call exit(201)
      endif
      if(h.le.0.d0) then
        write(*,*) '*ERROR in resultsmech_mitc3p: invalid thickness'
        call exit(201)
      endif
      do k=1,3
        coords(k)=(xg(1,k)+xg(2,k)+xg(3,k))/3.d0
      enddo
      offset=prop(ielprop(nelem)+1)
      xr=xg
      call mitc3p_csys(xr,tmr,tmg)
      call mitc_midsurface(3,nelem,xr,hn3,offset,xg,an)
      do i=1,3
        arm(:,i)=-offset*hn3(i)*an(:,i)
      enddo
      call mitc3p_csys(xg,tm,tmg)
      call mitc_shell_section(elcon,nelcon,ncmat_,ntmat_,mi,
     &     ielmat(1,nelem),ielorien(1,nelem),norien,orab,
     &     thicke(1,indexe+1),coords,tm,nelem,sec,gd,df,rzf,
     &     xl,ql,rzl,gl)
       call ccx_element_state_get_nlgeom(nlgeom_mitc3p)
      call mitc_arm_matrix(3,arm,aoff)
      uoff=matmul(aoff,ul)
      call mitc3p_recover_nodal_mat(xg,sec,df,rzf,gd,uoff,hn3,
     &     0.d0,st,ep,stmid,slin,e3)
      if((nlgeom_mitc3p.eq.1).and.(nmethod.eq.1)) then
        call mitc_arm_state(3,arm,ul,uoff,aoff)
        do j=1,3
          do k=1,3
            du(k,j)=uoff(6*(j-1)+k)
            rot(k,j)=uoff(6*(j-1)+k+3)
          enddo
        enddo
      endif
      stx(1:6,1:mi(1),nelem)=0.d0
      eme(1:6,1:mi(1),nelem)=0.d0
      stx(1:6,1:6,nelem)=st
      eme(1:6,1:6,nelem)=ep
      stx(1:6,7:9,nelem)=stmid
C     Section points of S3: 1-6 faces, 7-9 midsurface, 10-12 surface
C     axes for local output, for a laminate also 13-18 linear section
C     stress for the initial-stress stiffness (one layer uses the face
C     stresses) and 19-36 the strains and the deformation gradient from
C     which mitc_layer_output recovers the layers when they are written.
      duref=0.d0
      call mitc_surface_frame(3,xg,duref,tmr,eme(1,10,nelem))
      stx(1:6,10:12,nelem)=eme(1:6,10:12,nelem)
      if(nlayer.gt.1) then
        stx(1:6,13:18,nelem)=slin
        call mitc_layer_record(e3,f3,0,stx(1,19,nelem))
      endif
       if(calcul_fn.ne.1) then
         if((nlgeom_mitc3p.eq.1).and.(nmethod.eq.1)) then
           state_capacity=3
           call ccx_element_state_get_trial(nelem,state_values,
     &          state_capacity,state_length_out,state_schema_out)
           if((state_length_out.eq.3).and.(state_schema_out.eq.1)) then
             vbub=state_values(1:3)
             call mitc3p_recover_nl_mat(xg,du,rot,vbub,h,sec,df,
     &            rzf,st,ep,stmid,slin,e3,f3,irecover,nelem)
             if(irecover.ne.0) then
                return
              endif
             stx(1:6,1:6,nelem)=st
             stx(1:6,7:9,nelem)=stmid
             call mitc_surface_frame(3,xg,du,tmr,stx(1,10,nelem))
             if(nlayer.gt.1) then
               stx(1:6,13:18,nelem)=slin
               call mitc_layer_record(e3,f3,1,stx(1,19,nelem))
             endif
             eme(1:6,1:6,nelem)=ep
           endif
         endif
         return
       endif
      masszero=0
      nloadzero=0
      nbodyzero=0
      rhsizero=0
      neldummy=0
      sideloadzero=' '
      xloadzero=0.d0
      omzero=0.d0
      bodyzero=0.d0
      p2=0.d0
       call ccx_element_state_get_nlgeom(nlgeom_mitc3p)
      state_offset=0
      state_length=0
      state_schema=0
       state_values=0.d0
       s=0.d0
       sm=0.d0
       ff=0.d0
       if((nlgeom_mitc3p.eq.1).and.(nmethod.eq.1)) then
C       Use the current trial state directly for nonlinear recovery.
         state_capacity=3
         call ccx_element_state_get_trial(nelem,state_values,
     &       state_capacity,state_length_out,state_schema_out)
          if((state_length_out.ne.3).or.(state_schema_out.ne.1)) then
           iperturb_base=0
           state_offset=0
           state_length=0
           state_schema=0
            call e_c3d_mitc3p(co,v,kon,indexe,nelem,s,sm,ff,
     &       elcon,nelcon,rhcon,nrhcon,alcon,nalcon,alzero,ielmat,
     &       ielorien,norien,orab,ntmat_,t0,t1,ithermal,iperturb_base,
     &       plicon,nplicon,plkcon,nplkcon,npmat_,xstiff,ncmat_,mi,
     &       dtime,matname,thicke,masszero,nmethod,0,rhsizero,stx,stx,
     &       offset,nloadzero,neldummy,sideloadzero,xloadzero,nbodyzero,
     &       p2,omzero,p2,0,bodyzero,state_values,state_offset,
     &       state_length,state_schema)
           flocal=matmul(s(1:18,1:18),ul)
           goto 100
         endif
C       The copied record starts at state_values(1); offsets are zero-based.
         state_offset=0
          state_length=3
          state_schema=state_schema_out
          call mitc3p_tl_internal_force_recovery(xg,du,rot,
     &       state_values,aoff,h,sec,gd,nelem,
     &       0,energy,flocal,vbub,niter,
     &       ifail,bubble_total_time,bubble_loop_time,
     &       bubble_final_time,bubble_hessian_time,bubble_strain_time,
     &       bubble_material_time,bubble_geometric_time)
          if(ifail.ne.0) then
            write(*,*) '*ERROR in resultsmech_mitc3p:'
            write(*,*) '       bubble equilibrium failed'
            write(*,*) ' element, total seed iterations ',nelem,niter
            write(*,*) ' starting bubble director ',state_values
            flush(6)
            nmethod=-999
            return
          endif
          call mitc3p_recover_nl_mat(xg,du,rot,vbub,h,sec,df,
     &       rzf,st,ep,stmid,slin,e3,f3,irecover,nelem)
          if(irecover.ne.0) then
            return
           endif
          state_values=vbub
          call ccx_element_state_set_trial(nelem,state_values,
     &         state_length_out,state_schema_out)
         stx(1:6,1:6,nelem)=st
         stx(1:6,7:9,nelem)=stmid
             call mitc_surface_frame(3,xg,du,tmr,stx(1,10,nelem))
             if(nlayer.gt.1) then
               stx(1:6,13:18,nelem)=slin
               call mitc_layer_record(e3,f3,1,stx(1,19,nelem))
             endif
         eme(1:6,1:6,nelem)=ep
        else
         state_offset=0
         state_length=0
         state_schema=0
          call e_c3d_mitc3p(co,v,kon,indexe,nelem,s,sm,ff,elcon,
     &     nelcon,rhcon,nrhcon,alcon,nalcon,alzero,ielmat,ielorien,
     &     norien,orab,ntmat_,t0,t1,ithermal,iperturb,plicon,nplicon,
     &     plkcon,nplkcon,npmat_,xstiff,ncmat_,mi,dtime,matname,thicke,
     &     masszero,nmethod,0,rhsizero,stx,stx,offset,nloadzero,
     &     neldummy,sideloadzero,xloadzero,nbodyzero,p2,omzero,p2,
     &     0,bodyzero,state_values,state_offset,state_length,
     &     state_schema)
         flocal=matmul(s(1:18,1:18),ul)
       endif
 100  continue
       do j=1,3
         node=kon(indexe+j)
         do k=1,6
           fn(k,node)=fn(k,node)+flocal(6*(j-1)+k)
         enddo
       enddo
        return
      end

       subroutine resultsmech_mitc4p(co,kon,ipkon,nelem,v,stx,eme,
     &     elcon,nelcon,rhcon,nrhcon,alcon,nalcon,alzero,ielmat,
     &     ielorien,norien,orab,ntmat_,t0,t1,ithermal,iperturb,
     &     plicon,nplicon,plkcon,nplkcon,npmat_,xstiff,ncmat_,mi,
     &     dtime,matname,thicke,prop,ielprop,fn,calcul_fn,nmethod)
      implicit none
      real*8 xr(4,3),an(3,4),arm(3,4),tmr(3,3)
      integer mi(*),kon(*),ipkon(*),nelem,nelcon(2,*),nrhcon(*),
     &     nalcon(2,*),ielmat(mi(3),*),ielorien(mi(3),*),norien,
     &     ntmat_,ithermal(*),iperturb(*),nplicon(0:ntmat_,*),
     &     nplkcon(0:ntmat_,*),npmat_,ncmat_,nmethod,calcul_fn,
     &     ielprop(*),masszero,nloadzero,nbodyzero,neldummy(2,1),
     &     j,k,node,indexe,nlgeom_mitc4p,state_capacity,
     &     state_length_out,nlayer
       integer*8 state_offset,state_length,state_schema,state_schema_out
       character*80 matname(*)
       character*20 sideloadzero(1)
      real*8 co(3,*),v(0:mi(2),*),stx(6,mi(1),*),eme(6,mi(1),*),
     &     elcon(0:ncmat_,ntmat_,*),rhcon(0:1,ntmat_,*),
     &     alcon(0:6,ntmat_,*),alzero(*),orab(7,*),t0(*),t1(*),
     &     plicon(0:2*npmat_,ntmat_,*),plkcon(0:2*npmat_,ntmat_,*),
     &     xstiff(27,mi(1),*),dtime,thicke(mi(3),*),prop(*),
     &     fn(0:mi(2),*),xg(4,3),st(6,8),ep(6,8),
     &     ul(24),flocal(24),aoff(24,24),cm(28,28),fdrill(24),
     &     kdummy(24,24),gdrill,energy,
     &     s(60,60),sm(60,60),ff(60),
     &     h,offset,gd,omzero,p2(3),bodyzero(3),
     &     state_values(1),uoff(24),du(3,4),rot(3,4),stmid(6,4),
     &     xloadzero(2,1),hn(4),tm(3,3),tmg(24,24),coords(3),sec(49),
     &     df(5,5,3),rzf(3,3),slin(6,8),e3(5,3,4),f3(3,3,3,4),
     &     duref(3,4),xl(0:mi(3)),ql(3,3,mi(3)),rzl(3,mi(3)),
     &     gl(2,2,0:mi(3))
       indexe=ipkon(nelem)
       h=0.d0
       hn=0.d0
       ul=0.d0
       coords=0.d0
       call mitc_layer_count(mi,ielmat(1,nelem),nlayer)
       do j=1,4
         node=kon(indexe+j)
         do k=1,nlayer
           hn(j)=hn(j)+thicke(k,indexe+j)
         enddo
         h=h+0.25d0*hn(j)
        do k=1,3
          xg(j,k)=co(k,node)
          coords(k)=coords(k)+0.25d0*co(k,node)
        enddo
        do k=1,6
          ul(6*(j-1)+k)=v(k,node)
        enddo
      enddo
      if((ielmat(1,nelem).le.0).or.(h.le.0.d0)) then
        write(*,*) '*ERROR in resultsmech_mitc4p: invalid material'
        write(*,*) '       or thickness data'
        call exit(201)
      endif
      offset=prop(ielprop(nelem)+1)
      xr=xg
      call mitc4p_set_context(nelem,-1)
      call mitc4p_csys(xr,tmr,tmg)
      call mitc_midsurface(4,nelem,xr,hn,offset,xg,an)
      do j=1,4
        arm(:,j)=-offset*hn(j)*an(:,j)
      enddo
      call mitc4p_csys(xg,tm,tmg)
      call mitc_shell_section(elcon,nelcon,ncmat_,ntmat_,mi,
     &     ielmat(1,nelem),ielorien(1,nelem),norien,orab,
     &     thicke(1,indexe+1),coords,tm,nelem,sec,gd,df,rzf,
     &     xl,ql,rzl,gl)
       call mitc_arm_matrix(4,arm,aoff)
C      ul stays in reference-surface DOFs: the element matrices below
C      already contain the offset map.
       uoff=matmul(aoff,ul)
       state_offset=0
       state_length=0
       state_schema=0
       state_values=0.d0
       call ccx_element_state_get_nlgeom(nlgeom_mitc4p)
       if((nlgeom_mitc4p.eq.1).and.(nmethod.eq.1)) then
         state_capacity=1
         call ccx_element_state_get_trial(nelem,state_values,
     &        state_capacity,state_length_out,state_schema_out)
         if((state_length_out.eq.1).and.(state_schema_out.eq.1)) then
           state_length=1
           state_schema=1
           call mitc_arm_state(4,arm,ul,uoff,aoff)
         endif
       endif
       do j=1,4
         do k=1,3
           du(k,j)=uoff(6*(j-1)+k)
           rot(k,j)=uoff(6*(j-1)+k+3)
         enddo
       enddo
       call mitc4p_recover_field_mat(xg,du,rot,hn,sec,df,rzf,
     &      int(state_length),st,ep,stmid,slin,e3,f3)
C      Section points of S4: 1-8 faces, 9-12 midsurface, 13-16 surface
C      axes for local output, for a laminate also 17-24 linear section
C      stress for the initial-stress stiffness (one layer uses the face
C      stresses), 25-28 the midsurface displacements and rotations and 29
C      the flag for NLGEOM, from which mitc_layer_output recovers the
C      layers when they are written.
       stx(1:6,1:mi(1),nelem)=0.d0
       eme(1:6,1:mi(1),nelem)=0.d0
       stx(1:6,1:8,nelem)=st
       stx(1:6,9:12,nelem)=stmid
       eme(1:6,1:8,nelem)=ep
       duref=0.d0
       call mitc_surface_frame(4,xg,duref,tmr,eme(1,13,nelem))
       if(state_length.eq.1) then
         call mitc_surface_frame(4,xg,du,tmr,stx(1,13,nelem))
       else
         stx(1:6,13:16,nelem)=eme(1:6,13:16,nelem)
       endif
       if(nlayer.gt.1) then
         stx(1:6,17:24,nelem)=slin
         do j=1,4
           stx(1:6,24+j,nelem)=uoff(6*j-5:6*j)
         enddo
         stx(1,29,nelem)=dble(state_length)
       endif
       if(calcul_fn.ne.1) return
       if(state_length.eq.1) then
         call mitc4p_tl_metric_prepare_mat(xg,hn,sec,cm)
         call mitc4p_tl_metric_eval(cm,xg,du,rot,0,energy,flocal,
     &        kdummy)
         call mitc4p_drill_gamma(xg,hn,gd,gdrill)
         call mitc4p_tl_drilling_response(xg,du,rot,gdrill,0,fdrill,
     &        kdummy)
         flocal=matmul(transpose(aoff),flocal+fdrill)
       else
         masszero=0
         nloadzero=0
         nbodyzero=0
         neldummy=0
         sideloadzero=' '
         xloadzero=0.d0
         omzero=0.d0
         p2=0.d0
         bodyzero=0.d0
         call e_c3d_mitc4p(co,v,kon,indexe,nelem,s,sm,ff,elcon,nelcon,
     &     rhcon,nrhcon,alcon,nalcon,alzero,ielmat,ielorien,norien,
     &     orab,ntmat_,t0,t1,ithermal,iperturb,plicon,nplicon,plkcon,
     &     nplkcon,npmat_,xstiff,ncmat_,mi,dtime,matname,thicke,
     &     masszero,nmethod,0,0,stx,stx,offset,nloadzero,neldummy,
     &     sideloadzero,xloadzero,nbodyzero,p2,omzero,p2,0,bodyzero,
     &     state_values,
     &     state_offset,state_length,state_schema)
         flocal=matmul(s(1:24,1:24),ul)
       endif
      do j=1,4
        node=kon(indexe+j)
        do k=1,6
          fn(k,node)=fn(k,node)+flocal(6*(j-1)+k)
        enddo
      enddo
      return
      end
