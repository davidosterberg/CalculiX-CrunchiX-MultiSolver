program us3_j2_tangent_driver
  use iso_fortran_env, only: real64
  implicit none
  integer, parameter :: dp = real64
  real(dp) :: bm(3,18), bb(3,18), q(18), f(18), k(18,18)
  real(dp) :: fp(18), fm(18), kp(18,18), km(18,18), fd(18,18)
  real(dp) :: peeq(3)
  real(dp) :: gp3(3,2), gptest(9,2), vals(9), interp, wsum, x2sum
  real(dp) :: e, nu, h, area, d(3,3), rel, asym, step, scale
  integer :: mode, j, ierr

  e = 210000.0_dp
  nu = 0.3_dp
  h = 0.1_dp
  area = 0.73_dp
  d = 0.0_dp
  d(1,1) = e/(1.0_dp-nu*nu)
  d(1,2) = nu*d(1,1)
  d(2,1) = d(1,2)
  d(2,2) = d(1,1)
  d(3,3) = e/(2.0_dp*(1.0_dp+nu))

  bm = 0.0_dp
  bb = 0.0_dp
  bm(1,1) = 1.0_dp
  bm(1,7) = -0.25_dp
  bm(2,2) = 1.0_dp
  bm(2,8) = 0.20_dp
  bm(3,3) = 0.5_dp
  bm(3,9) = 1.0_dp
  bb(1,4) = 1.0_dp
  bb(1,10) = 0.10_dp
  bb(2,5) = 1.0_dp
  bb(2,11) = -0.15_dp
  bb(3,6) = 0.8_dp
  bb(3,12) = 0.20_dp
  gp3(:,1) = [-1.0_dp,0.0_dp,1.0_dp]
  gp3(:,2) = [1.0_dp/3.0_dp,4.0_dp/3.0_dp,1.0_dp/3.0_dp]

  step = 1.0e-8_dp
  do mode = 1, 3
    q = 0.0_dp
    select case (mode)
    case (1) ! elastic at every thickness point
      q(1) = 5.0e-5_dp
      q(2) = 4.0e-5_dp
      q(3) = 1.0e-5_dp
    case (2) ! uniform plastic state through thickness
      q(1) = 8.0e-4_dp
      q(2) = 6.0e-4_dp
      q(3) = 1.0e-4_dp
    case (3) ! plasticity differs between the outer thickness points
      q(1) = 3.5e-4_dp
      q(2) = 3.0e-4_dp
      q(3) = 5.0e-5_dp
      q(4) = 6.0e-3_dp
      q(5) = 2.0e-3_dp
    end select

    call evaluate(q, bm, bb, d, e, nu, h, area, f, k, peeq)
    if (mode == 1 .and. maxval(abs(peeq)) > 1.0e-14_dp) stop 3
    if (mode == 2 .and. minval(peeq) < 1.0e-8_dp) stop 4
    if (mode == 3 .and. (minval(peeq) > 1.0e-12_dp .or. &
                         maxval(peeq) < 1.0e-8_dp)) stop 5
    write(*,'(a,3(1x,es12.4))') '  thickness-point PEEQ:', peeq
    do j = 1, 18
      q(j) = q(j) + step
      call evaluate(q, bm, bb, d, e, nu, h, area, fp, kp, peeq)
      q(j) = q(j) - 2.0_dp*step
      call evaluate(q, bm, bb, d, e, nu, h, area, fm, km, peeq)
      q(j) = q(j) + step
      fd(:,j) = (fp-fm)/(2.0_dp*step)
    end do
    scale = max(1.0_dp, sqrt(sum(fd*fd)))
    rel = sqrt(sum((fd-k)**2))/scale
    asym = sqrt(sum((k-transpose(k))**2))/max(1.0_dp,sqrt(sum(k*k)))
    if (rel > 2.0e-7_dp .or. asym > 2.0e-12_dp) then
      write(*,'(a,i0,2(a,es12.4))') 'FAIL case ', mode, &
        ' relative tangent error=', rel, ' asymmetry=', asym
      stop 1
    end if
    write(*,'(a,i0,2(a,es12.4))') 'PASS case ', mode, &
      ' relative tangent error=', rel, ' asymmetry=', asym
  end do

  call check_ideal_plastic_bending(e,nu,h)
  do mode=3,9,2
    call us3_thickness_quadrature(mode,gptest(1:mode,:),ierr)
    if(ierr.ne.0) stop 10
    wsum=sum(gptest(1:mode,2))
    x2sum=sum(gptest(1:mode,2)*gptest(1:mode,1)**2)
    if(abs(wsum-2.0_dp).gt.1.0e-12_dp) stop 11
    if(abs(x2sum-2.0_dp/3.0_dp).gt.1.0e-12_dp) stop 12
    vals(1:mode)=1.0_dp+2.0_dp*gptest(1:mode,1) &
                 +3.0_dp*gptest(1:mode,1)**2
    call us3_thickness_value(mode,gptest(1:mode,:),vals(1:mode), &
                             0.4_dp,interp)
    if(abs(interp-(1.0_dp+0.8_dp+3.0_dp*0.16_dp)) &
       .gt.1.0e-10_dp) stop 13
  enddo
  write(*,*) 'PASS quadrature moments and through-thickness extrapolation N=3,5,7,9'

contains

  subroutine evaluate(qv, bmem, bbend, elastic, young, poisson, thick, ar, &
                      force, tangent, peeq)
    real(dp), intent(in) :: qv(18), bmem(3,18), bbend(3,18), elastic(3,3)
    real(dp), intent(in) :: young, poisson, thick, ar
    real(dp), intent(out) :: force(18), tangent(18,18)
    real(dp), intent(out) :: peeq(3)
    real(dp) :: cgp(3,3,3), dsgp(3,3), strain(3), stress(3), epf(4), epfnew(4)
    real(dp) :: epnew, xi(3), pl(802), ctan(3,3)
    integer :: g, err

    pl = 0.0_dp
    pl(1:4) = [0.0_dp,100.0_dp,0.1_dp,300.0_dp]
    pl(801) = 2.0_dp
    xi = [-1.0_dp,0.0_dp,1.0_dp]
    epf = 0.0_dp
    do g = 1, 3
      strain = matmul(bmem + 0.5_dp*thick*xi(g)*bbend, qv)
      call us3_j2_plane_stress(young, poisson, pl, strain, 0.0_dp, epf, &
                               0, stress, ctan, epnew, epfnew, err)
      if (err /= 0) then
        write(*,*) 'J2 material update failed, thickness point ', g, err
        stop 2
      end if
      cgp(:,:,g) = ctan
      dsgp(:,g) = stress-matmul(elastic,strain)
      peeq(g) = epnew
    end do
    call us3_j2_shell_terms(bmem,bbend,elastic,cgp,dsgp,thick,ar, &
                            force,tangent,3,gp3)
  end subroutine evaluate

  subroutine check_ideal_plastic_bending(young, poisson, thick)
    real(dp), intent(in) :: young, poisson, thick
    real(dp) :: pl(802), gp(20,2), z, kappa, sy, epsx, epsy
    real(dp) :: eps(3), stress(3), ctan(3,3), epfold(4), epfnew(4), epnew
    real(dp) :: cgp(3,3,20), dsgp(3,20), q(3,3), moment
    real(dp) :: my, mcontinuum, curvature_y, peeq(20), relerr
    integer :: g, err, ngp, iquad

    sy = 100.0_dp
    curvature_y = 2.0_dp*sy/(young*thick)
    kappa = 2.0_dp*curvature_y
    pl = 0.0_dp
    pl(1:4) = [0.0_dp,sy,0.1_dp,sy]
    pl(801) = 2.0_dp
    q = 0.0_dp
    q(1,1) = young/(1.0_dp-poisson*poisson)
    q(1,2) = poisson*q(1,1)
    q(2,1) = q(1,2)
    q(2,2) = q(1,1)
    q(3,3) = young/(2.0_dp*(1.0_dp+poisson))
    my = sy*thick**2/6.0_dp
    mcontinuum = 11.0_dp*sy*thick**2/48.0_dp
    do ngp=3,9,2
      call us3_thickness_quadrature(ngp,gp(1:ngp,:),iquad)
      if(iquad.ne.0) stop 6
      moment=0.0_dp
      epfold=0.0_dp
      do g=1,ngp
        z=0.5_dp*thick*gp(g,1)
        epsx=kappa*z
        if(abs(epsx).le.sy/young) then
          epsy=-poisson*epsx
        else
          epsy=-poisson*sign(sy,epsx)/young &
               -0.5_dp*(epsx-sign(sy,epsx)/young)
        endif
        eps=[epsx,epsy,0.0_dp]
        call us3_j2_plane_stress(young,poisson,pl,eps,0.0_dp,epfold, &
                                 0,stress,ctan,epnew,epfnew,err)
        if(err.ne.0) stop 7
        if(abs(stress(2)).gt.1.0e-8_dp*sy) stop 8
        moment=moment+0.5_dp*thick*gp(g,2)*z*stress(1)
        peeq(g)=epnew
      enddo
      relerr=abs(moment-mcontinuum)/mcontinuum
      if(ngp.eq.3.and.abs(moment/my-1.0_dp).gt.1.0e-10_dp) stop 9
      write(*,'(a,i0,a,es12.4,a,es12.4,a,es12.4)') &
        'ideal-plastic bending N=',ngp,' M/My=',moment/my, &
        ' continuum M/My=',mcontinuum/my,' relative error=',relerr
    enddo
  end subroutine check_ideal_plastic_bending

end program us3_j2_tangent_driver
