program mitc3p_metric_probe
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  implicit none
  real*8 :: x(3,3),u(3,3),rot(3,3),vb(3),cm(21,21),mref(21),h,e,nu
  real*8 :: vn(3,3),dv(3,3,3),hv(3,3,3,3),xc(3,3)
  real*8 :: energy,e0,f(20),f0(20),km(20,20),km0(20,20),kf(20,20),kf0(20,20),kb(2,2)
  real*8 :: tt,ts,tm,tg,err,maximum,times(11)
  real*8 :: ef,ef0,ff(18),ff0(18),kk(18,18),kk0(18,18),bout(3),bout0(3)
  real*8 :: saved_energy,saved_force(18),saved_k(18,18),saved_b(3)
  integer :: it,i,j,mode,niter,niter0,ifail,ifail0,saved_iter,saved_fail,limit
  maximum=0.d0
  do it=1,40
    x(1,:)=[0.1d0,-0.2d0,0.3d0]
    x(2,:)=x(1,:)+[2.d0+0.01d0*it,0.2d0,0.4d0]
    x(3,:)=x(1,:)+[0.1d0,1.3d0+0.005d0*it,0.26d0]
    do j=1,3
      do i=1,3
        u(i,j)=0.01d0*sin(dble(3*i+7*j+it))
        rot(i,j)=0.15d0*cos(dble(5*i+2*j+it))
      enddo
    enddo
    if(mod(it,10).eq.0) rot=10.d0*rot
    if(it.eq.1) then
      u=0.d0
      rot=0.d0
    endif
    h=0.01d0+0.002d0*it
    e=100000.d0+1000.d0*it
    nu=0.2d0+0.003d0*it
    call mitc3p_nodal_director(x,rot,vb)
    call mitc3p_tl_metric_prepare(x,h,e,nu,cm,mref)
    call mitc3p_tl_director_cache(x,u,rot,vn,dv,hv,xc)
    do mode=0,2
      call mitc3p_tl_metric_eval_cached(cm,mref,vb,vn,dv,hv,xc,mode,energy,f,km,kf,0,ts,tm,tg)
      if(any([ts,tm,tg].ne.0.d0)) stop 201
      km0=0.d0
      kf0=0.d0
      if(mode.eq.1) then
        call mitc3p_tl_full_integral_bubble(x,u,rot,vb,h,e,nu,e0,f0,km0,kf0)
      else if(mode.eq.2) then
        call mitc3p_tl_bubble_equilibrium_integral(x,u,rot,vb,h,e,nu,e0,f0,kb,0,tt,ts,tm,tg)
        kf0(19:20,19:20)=kb
      else
        call mitc3p_tl_bubble_force_integral(x,u,rot,vb,h,e,nu,e0,f0)
      endif
      err=abs(energy-e0)/max(1.d0,abs(e0))
      err=max(err,maxval(abs(f-f0))/max(1.d0,maxval(abs(f0))))
      if(mode.eq.1) err=max(err,maxval(abs(km-km0))/max(1.d0,maxval(abs(km0))))
      err=max(err,maxval(abs(kf-kf0))/max(1.d0,maxval(abs(kf0))))
      if(.not.ieee_is_finite(err).or.err.gt.1.d-11) then
        print *, 'FAIL metric/quadrature response',it,mode,err
        stop 202
      endif
      maximum=max(maximum,err)
    enddo
    if(it.ne.1) then
      vb=vb+[0.01d0,-0.01d0,0.015d0]
      vb=vb/sqrt(dot_product(vb,vb))
    endif
    do mode=0,1
      do limit=1,30,29
        call reference_equilibrium(x,u,rot,vb,h,e,nu,limit,mode,ef0,ff0,kk0,bout0,niter0,ifail0)
        call production_equilibrium(0,ef,ff,kk,bout,niter,ifail)
        if(ifail.ne.ifail0.or.niter.ne.niter0) then
          print *, 'FAIL metric bubble status/iterations',it,mode,limit,niter,niter0,ifail,ifail0
          stop 203
        endif
        if(any(times.ne.0.d0)) stop 204
        if(ifail.eq.0) then
          err=abs(ef-ef0)/max(1.d0,abs(ef0))
          err=max(err,maxval(abs(ff-ff0))/max(1.d0,maxval(abs(ff0))))
          err=max(err,maxval(abs(kk-kk0))/max(1.d0,maxval(abs(kk0))))
          err=max(err,maxval(abs(bout-bout0)))
          ! Both seeds may reach the same minimum; rounding then selects either one. The
          ! force-only response is first order in their 1.d-8 bubble tolerance.
          if(.not.ieee_is_finite(err).or.err.gt.merge(1.d-7,1.d-8,mode.eq.1)) then
            print *, 'FAIL metric bubble selected state/response',it,mode,err
            stop 205
          endif
        endif
        saved_energy=ef
        saved_force=ff
        saved_k=kk
        saved_b=bout
        saved_iter=niter
        saved_fail=ifail
        call production_equilibrium(1,ef,ff,kk,bout,niter,ifail)
        if(any(times.lt.0.d0).or.any(.not.ieee_is_finite(times))) stop 206
        if(ef.ne.saved_energy.or.any(ff.ne.saved_force).or.any(kk.ne.saved_k).or.any(bout.ne.saved_b)) stop 207
        if(niter.ne.saved_iter.or.ifail.ne.saved_fail) stop 208
        ! A retry with the same input must not inherit another call's bubble.
        call production_equilibrium(0,ef,ff,kk,bout,niter,ifail)
        if(any(ff.ne.saved_force).or.any(bout.ne.saved_b)) stop 209
      enddo
    enddo
  enddo
  print *, 'PASS metric/quadrature energy, forces, material/full/bubble tangents; max error',maximum
  print *, 'PASS metric two-seed selection, force-only recovery, iteration-limit failure and retry'
  print *, 'PASS metric timers are observational and disabled timers are zero'
  ! Read-only preparation may be shared; each evaluation must own its state.
  call mitc3p_tl_metric_eval_cached(cm,mref,vb,vn,dv,hv,xc,1,e0,f0,km0,kf0,0,ts,tm,tg)
  err=0.d0
!$omp parallel do num_threads(4) private(energy,f,km,kf,ts,tm,tg) reduction(max:err)
  do i=1,32
    call mitc3p_tl_metric_eval_cached(cm,mref,vb,vn,dv,hv,xc,1,energy,f,km,kf,0,ts,tm,tg)
    err=max(err,maxval(abs(f-f0)),maxval(abs(kf-kf0)))
  enddo
!$omp end parallel do
  if(err.ne.0.d0) stop 210
  print *, 'PASS metric concurrent evaluations do not share mutable state'
contains
  subroutine production_equilibrium(timer,en,force,tangent,b,ni,status)
    integer, intent(in) :: timer
    real*8, intent(out) :: en,force(18),tangent(18,18),b(3)
    integer, intent(out) :: ni,status
    call mitc3p_tl_bubble_equilibrium_mode(x,u,rot,vb,h,e,nu,1.d-8,limit,en,force,tangent,b,ni,status, &
      0,timer,mode,times(1),times(2),times(3),times(4),times(5),times(6),times(7), &
      times(8),times(9),times(10),times(11))
  end subroutine

  subroutine reference_seed(x,u,rot,vb,h,e,nu,maxit,forceonly,en,force,tangent,b,ni,status)
    ! Independent quadrature oracle for the original seed algorithm.
    real*8, intent(in) :: x(3,3),u(3,3),rot(3,3),vb(3),h,e,nu
    integer, intent(in) :: maxit,forceonly
    real*8, intent(out) :: en,force(18),tangent(18,18),b(3)
    integer, intent(out) :: ni,status
    real*8 :: f(20),km(20,20),kf(20,20),a(2,2),rb(2),db(2),bn(3),det,dnorm,scale
    real*8 :: th,ts,tm,tg,vn(3,3),dv(3,3,3),xc(3,3)
    integer :: k
    b=vb/sqrt(dot_product(vb,vb))
    force=0.d0
    tangent=0.d0
    status=1
    call mitc3p_tl_director_state_cache(x,u,rot,vn,dv,xc)
    do k=1,maxit
      ni=k
      call mitc3p_tl_bubble_equilibrium_integral_cached(x,u,rot,b,h,e,nu,en,f,a,0,th,ts,tm,tg,vn,dv,xc)
      rb=f(19:20)
      dnorm=sqrt(dot_product(rb,rb))
      scale=max(1.d0,sqrt(dot_product(f(1:18),f(1:18))))
      if(dnorm.le.1.d-8*scale) exit
      det=a(1,1)*a(2,2)-a(1,2)*a(2,1)
      if(abs(det).le.1.d-14*max(1.d0,maxval(abs(a))**2)) return
      db(1)=-(a(2,2)*rb(1)-a(1,2)*rb(2))/det
      db(2)=-(-a(2,1)*rb(1)+a(1,1)*rb(2))/det
      call mitc3p_bubble_update(b,db(1),db(2),bn)
      b=bn
    enddo
    if(forceonly.ne.0) then
      call mitc3p_tl_bubble_force_integral_cached(x,u,rot,b,h,e,nu,en,f,vn,dv,xc)
    else
      call mitc3p_tl_full_integral_bubble(x,u,rot,b,h,e,nu,en,f,km,kf)
    endif
    dnorm=sqrt(dot_product(f(19:20),f(19:20)))
    scale=max(1.d0,sqrt(dot_product(f(1:18),f(1:18))))
    if(dnorm.gt.1.d-8*scale) return
    if(forceonly.ne.0) then
      force=f(1:18)
    else
      call mitc3p_condense_residual(kf,f,force,tangent,db)
    endif
    status=0
  end subroutine

  subroutine reference_equilibrium(x,u,rot,vb,h,e,nu,maxit,forceonly,en,force,tangent,b,ni,status)
    real*8, intent(in) :: x(3,3),u(3,3),rot(3,3),vb(3),h,e,nu
    integer, intent(in) :: maxit,forceonly
    real*8, intent(out) :: en,force(18),tangent(18,18),b(3)
    integer, intent(out) :: ni,status
    real*8 :: mean(3),em,fm(18),km(18,18),bm(3),dist
    integer :: im,sm
    call mitc3p_nodal_director(x,rot,mean)
    dist=sqrt(dot_product(vb-mean,vb-mean))
    call reference_seed(x,u,rot,vb,h,e,nu,maxit,forceonly,en,force,tangent,b,ni,status)
    if(dist.le.1.d-8) return
    call reference_seed(x,u,rot,mean,h,e,nu,maxit,forceonly,em,fm,km,bm,im,sm)
    ni=ni+im
    if(sm.eq.0) then
      if(status.ne.0.or.em.lt.en) then
        en=em
        force=fm
        tangent=km
        b=bm
        status=0
      endif
    endif
  end subroutine
end program

subroutine ccx_element_state_mitc3p_metric_get(ielem,key,cm,mref,found)
  implicit none
  integer, intent(in) :: ielem
  real*8, intent(in) :: key(12)
  real*8, intent(out) :: cm(21,21),mref(21)
  integer, intent(out) :: found
  found=0
end subroutine

subroutine ccx_element_state_mitc3p_metric_put(ielem,key,cm,mref)
  implicit none
  integer, intent(in) :: ielem
  real*8, intent(in) :: key(12),cm(21,21),mref(21)
end subroutine

subroutine ccx_nldiag_bubble_reference_prepare_add(seconds,hit)
  implicit none
  real*8, intent(in) :: seconds
  integer, intent(in) :: hit
end subroutine
