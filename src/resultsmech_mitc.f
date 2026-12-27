      subroutine resultsmech_mitc3p(co,kon,ipkon,nelem,v,stx,eme,
     &     elcon,nelcon,rhcon,nrhcon,alcon,nalcon,alzero,ielmat,
     &     ielorien,norien,orab,ntmat_,t0,t1,ithermal,iperturb,
     &     plicon,nplicon,plkcon,nplkcon,npmat_,xstiff,ncmat_,mi,
     &     dtime,matname,thicke,prop,ielprop,fn,calcul_fn,nmethod)
      implicit none
      integer mi(*),kon(*),ipkon(*),nelem,nelcon(2,*),nrhcon(*),
     &     nalcon(2,*),ielmat(mi(3),*),ielorien(mi(3),*),norien,
     &     ntmat_,ithermal(*),iperturb(*),nplicon(0:ntmat_,*),
     &     nplkcon(0:ntmat_,*),npmat_,ncmat_,nmethod,calcul_fn,
     &     ielprop(*),masszero,nloadzero,nbodyzero,neldummy(2,1),
     &     i,j,k,node,indexe,rhsizero,nlgeom_mitc3p,state_capacity,
     &     iperturb_base(2)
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
     &     fn(0:mi(2),*),xg(3,3),q(3,3),st(6,6),ep(6,6),
     &     ul(18),flocal(18),s(60,60),sbase(18,18),sm(60,60),
     &     ff(60),h,offset,
     &     emitc,numitc,gmitc,omzero,bodyzero(3),p2(3),
     &     state_values(3),uoff(18),aoff(18,18),du(3,3),
     &     rot(3,3),vbub(3),stmid(6,3),xloadzero(2,1)
      real*8 bubble_total_time,bubble_loop_time,bubble_final_time,
     &     bubble_hessian_time,bubble_strain_time,
     &     bubble_material_time,bubble_geometric_time,energy
       real*8 hn3(3)
       indexe=ipkon(nelem)
       h=0.d0
       hn3=0.d0
       do j=1,3
         node=kon(indexe+j)
         hn3(j)=thicke(1,indexe+j)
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
      emitc=elcon(1,1,ielmat(1,nelem))
      numitc=elcon(2,1,ielmat(1,nelem))
      if((emitc.le.0.d0).or.(numitc.le.-1.d0).or.
     &   (numitc.ge.0.5d0).or.(h.le.0.d0)) then
        write(*,*) '*ERROR in resultsmech_mitc3p: invalid material'
        write(*,*) '       or thickness data'
        call exit(201)
      endif
      gmitc=emitc/(2.d0*(1.d0+numitc))
      q=0.d0
      q(1,1)=emitc/(1.d0-numitc*numitc)
      q(1,2)=numitc*q(1,1)
      q(2,1)=q(1,2)
      q(2,2)=q(1,1)
      q(3,3)=gmitc
      offset=prop(ielprop(nelem)+1)
       call ccx_element_state_get_nlgeom(nlgeom_mitc3p)
      call mitc3p_recover_nodal(xg,q,ul,hn3,offset,st,ep)
      if((nlgeom_mitc3p.eq.1).and.(nmethod.eq.1)) then
        call mitc3p_offset_matrix_nodal(xg,hn3,offset,aoff)
        uoff=matmul(aoff,ul)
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
      do j=1,3
        stmid(:,j)=0.5d0*(st(:,2*j-1)+st(:,2*j))
      enddo
      stx(1:6,7:9,nelem)=stmid
       if(calcul_fn.ne.1) then
         if((nlgeom_mitc3p.eq.1).and.(nmethod.eq.1)) then
           state_capacity=3
           call ccx_element_state_get_trial(nelem,state_values,
     &          state_capacity,state_length_out,state_schema_out)
           if((state_length_out.eq.3).and.(state_schema_out.eq.1)) then
             vbub=state_values(1:3)
             call mitc3p_recover_nl(xg,du,rot,vbub,h,emitc,numitc,
     &            st,ep,stmid,irecover,nelem)
             if(irecover.ne.0) then
                return
              endif
             stx(1:6,1:6,nelem)=st
             stx(1:6,7:9,nelem)=stmid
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
     &       state_values,aoff,h,emitc,numitc,nelem,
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
          call mitc3p_recover_nl(xg,du,rot,vbub,h,emitc,numitc,
     &       st,ep,stmid,irecover,nelem)
          if(irecover.ne.0) then
            return
           endif
          state_values=vbub
          call ccx_element_state_set_trial(nelem,state_values,
     &         state_length_out,state_schema_out)
         stx(1:6,1:6,nelem)=st
         stx(1:6,7:9,nelem)=stmid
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
      integer mi(*),kon(*),ipkon(*),nelem,nelcon(2,*),nrhcon(*),
     &     nalcon(2,*),ielmat(mi(3),*),ielorien(mi(3),*),norien,
     &     ntmat_,ithermal(*),iperturb(*),nplicon(0:ntmat_,*),
     &     nplkcon(0:ntmat_,*),npmat_,ncmat_,nmethod,calcul_fn,
     &     ielprop(*),masszero,nloadzero,nbodyzero,neldummy(2,1),
     &     j,k,node,indexe,nlgeom_mitc4p,state_capacity,
     &     state_length_out,iperturb_base(2)
       integer*8 state_offset,state_length,state_schema,state_schema_out
       character*80 matname(*)
       character*20 sideloadzero(1)
      real*8 co(3,*),v(0:mi(2),*),stx(6,mi(1),*),eme(6,mi(1),*),
     &     elcon(0:ncmat_,ntmat_,*),rhcon(0:1,ntmat_,*),
     &     alcon(0:6,ntmat_,*),alzero(*),orab(7,*),t0(*),t1(*),
     &     plicon(0:2*npmat_,ntmat_,*),plkcon(0:2*npmat_,ntmat_,*),
     &     xstiff(27,mi(1),*),dtime,thicke(mi(3),*),prop(*),
     &     fn(0:mi(2),*),xg(4,3),q(3,3),st(6,8),ep(6,8),
     &     ul(24),flocal(24),aoff(24,24),sbase(24,24),
     &     s(60,60),sm(60,60),ff(60),
     &     h,offset,emitc,numitc,gmitc,omzero,p2(3),bodyzero(3),
     &     state_values(1),uoff(24),du(3,4),rot(3,4),stmid(6,4),
     &     xloadzero(2,1)
       real*8 hn(4)
       indexe=ipkon(nelem)
       h=0.d0
       hn=0.d0
       ul=0.d0
       do j=1,4
         node=kon(indexe+j)
         hn(j)=thicke(1,indexe+j)
         h=h+0.25d0*hn(j)
        do k=1,3
          xg(j,k)=co(k,node)
        enddo
        do k=1,6
          ul(6*(j-1)+k)=v(k,node)
        enddo
      enddo
      emitc=elcon(1,1,ielmat(1,nelem))
      numitc=elcon(2,1,ielmat(1,nelem))
      if((emitc.le.0.d0).or.(numitc.le.-1.d0).or.
     &   (numitc.ge.0.5d0).or.(h.le.0.d0)) then
        write(*,*) '*ERROR in resultsmech_mitc4p: invalid material'
        write(*,*) '       or thickness data'
        call exit(201)
      endif
      gmitc=emitc/(2.d0*(1.d0+numitc))
      q=0.d0
      q(1,1)=emitc/(1.d0-numitc*numitc)
      q(1,2)=numitc*q(1,1)
      q(2,1)=q(1,2)
      q(2,2)=q(1,1)
      q(3,3)=gmitc
      offset=prop(ielprop(nelem)+1)
       call mitc4p_offset_matrix_nodal(xg,hn,offset,aoff)
C      ul stays in reference-surface DOFs: the element matrices below
C      already contain the offset map.
       uoff=matmul(aoff,ul)
        call mitc4p_recover_nodal(xg,q,uoff,hn,st,ep)
       stx(1:6,1:8,nelem)=st
       do j=1,4
         stx(1:6,8+j,nelem)=0.5d0*(st(1:6,2*j-1)+st(1:6,2*j))
       enddo
       eme(1:6,1:8,nelem)=ep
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
           do j=1,4
             do k=1,3
               du(k,j)=uoff(6*(j-1)+k)
               rot(k,j)=uoff(6*(j-1)+k+3)
             enddo
           enddo
            call mitc4p_recover_nl_nodal(xg,du,rot,hn,emitc,
     &           numitc,st,ep)
           stx(1:6,1:8,nelem)=st
           do j=1,4
             stmid(:,j)=0.5d0*(st(:,2*j-1)+st(:,2*j))
             stx(1:6,8+j,nelem)=stmid(:,j)
           enddo
           eme(1:6,1:8,nelem)=ep
         endif
       endif
       if(calcul_fn.ne.1) return
       masszero=0
       nloadzero=0
       nbodyzero=0
        neldummy=0
        sideloadzero=' '
        xloadzero=0.d0
       omzero=0.d0
       p2=0.d0
       bodyzero=0.d0
       if((state_length.eq.1).and.(nlgeom_mitc4p.eq.1).and.
     &     (nmethod.eq.1)) then
C        Match kbase in assembly: exclude initial-stress stiffness from
C        this purely linear baseline used to reconstruct internal force.
         iperturb_base=0
         state_length=0
         state_schema=0
         call e_c3d_mitc4p(co,v,kon,indexe,nelem,s,sm,ff,elcon,nelcon,
     &       rhcon,nrhcon,alcon,nalcon,alzero,ielmat,ielorien,norien,
     &       orab,ntmat_,t0,t1,ithermal,iperturb_base,plicon,nplicon,
     &       plkcon,
     &       nplkcon,npmat_,xstiff,ncmat_,mi,dtime,matname,thicke,
     &       masszero,nmethod,0,0,stx,stx,offset,nloadzero,neldummy,
     &       sideloadzero,xloadzero,nbodyzero,p2,omzero,p2,0,bodyzero,
     &       state_values,
     &       state_offset,state_length,state_schema)
         sbase=s(1:24,1:24)
         state_length=1
         state_schema=1
       endif
       call e_c3d_mitc4p(co,v,kon,indexe,nelem,s,sm,ff,elcon,nelcon,
     &     rhcon,nrhcon,alcon,nalcon,alzero,ielmat,ielorien,norien,
     &     orab,ntmat_,t0,t1,ithermal,iperturb,plicon,nplicon,plkcon,
     &     nplkcon,npmat_,xstiff,ncmat_,mi,dtime,matname,thicke,
     &     masszero,nmethod,0,0,stx,stx,offset,nloadzero,neldummy,
     &     sideloadzero,xloadzero,nbodyzero,p2,omzero,p2,0,bodyzero,
     &     state_values,
     &     state_offset,state_length,state_schema)
       if((state_length.eq.1).and.(nlgeom_mitc4p.eq.1).and.
     &     (nmethod.eq.1)) then
         flocal=matmul(sbase,ul)-ff(1:24)
       else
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
