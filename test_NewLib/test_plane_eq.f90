! Linear interpolation between three points (plane_eq.f).
program test_plane_eq
  implicit none
  real(8), parameter :: x(3)=[-0.7d0,0.9d0,0.1d0], y(3)=[-0.4d0,-0.2d0,0.8d0]
  real(8) :: z
  logical :: ok
  ok = .true.
  call plane('constant', 3d0, 0d0, 0d0)
  call plane('shifted', 1d0, 1d0, 0d0)
  call plane('through the origin', 0d0, 1d0, 2d0)
  call plane('close to the origin', 1d-14, 1d0, -2d0)
  call plane('zero', 0d0, 0d0, 0d0)
  ! exactly representable planes through the origin
  call plane_eq(0d0,0d0,0d0, 1d0,0d0,1d0, 0d0,1d0,0d0, 0.25d0,0.25d0, z)
  call check('z=x', z, 0.25d0)
  call plane_eq(0d0,0d0,0d0, 1d0,0d0,1d0, 0d0,1d0,2d0, 0.25d0,0.25d0, z)
  call check('z=x+2y', z, 0.75d0)
  ! collinear points: value of the nearest one
  call plane_eq(0d0,0d0,5d0, 1d0,0d0,6d0, 2d0,0d0,7d0, 1.1d0,0.3d0, z)
  call check('collinear', z, 6d0)
  call plane_eq(1d0,1d0,5d0, 1d0,1d0,5d0, 1d0,1d0,5d0, 0d0,0d0, z)
  call check('coincident', z, 5d0)
  if (.not. ok) stop 1
  print *, 'plane_eq tests passed'
contains
  subroutine plane(name, a, b, c)
    character(*), intent(in) :: name
    real(8), intent(in) :: a, b, c
    real(8) :: v(3), r
    v = a + b*x + c*y
    ! inside, at a vertex and outside of the triangle
    call plane_eq(x(1),y(1),v(1),x(2),y(2),v(2),x(3),y(3),v(3),0.2d0,0.1d0,r)
    call check(name, r, a + b*0.2d0 + c*0.1d0)
    call plane_eq(x(1),y(1),v(1),x(2),y(2),v(2),x(3),y(3),v(3),x(2),y(2),r)
    call check(name, r, v(2))
    call plane_eq(x(1),y(1),v(1),x(2),y(2),v(2),x(3),y(3),v(3),-1d0,1d0,r)
    call check(name, r, a - b + c)
  end subroutine
  subroutine check(name, actual, expected)
    character(*), intent(in) :: name
    real(8), intent(in) :: actual, expected
    if (.not. abs(actual-expected) <= 1d-13*max(1d0,abs(expected))) then
      print *, 'FAILED ', name, ': expected', expected, ' actual', actual
      ok = .false.
    end if
  end subroutine
end program
