program test_beam_circular_stress
  implicit none
  real(8) :: force(6), stress(6), radius, area, inertia, pi
  logical :: ok
  pi = acos(-1d0)
  radius = 2d0
  area = pi*radius**2
  inertia = area*radius**2/4d0
  ok = .true.

  force = 0d0
  force(1) = 12d0
  call beam_circular_stress(force,radius,0d0,0d0,stress)
  call check('uniform axial stress at center',stress(1),12d0/area)
  call beam_circular_stress(force,radius,radius,0d0,stress)
  call check('uniform axial stress at perimeter',stress(1),12d0/area)

  force = 0d0
  force(5) = 3d0
  call beam_circular_stress(force,radius,0d0,radius,stress)
  call check('bending normal stress',stress(1),-3d0*radius/inertia)

  force = 0d0
  force(2) = 9d0
  call beam_circular_stress(force,radius,0d0,0d0,stress)
  call check('transverse shear maximum at center',stress(4), &
       4d0*9d0/(3d0*area))
  call beam_circular_stress(force,radius,radius,0d0,stress)
  call check('transverse shear zero at force-axis extreme',stress(4),0d0)

  force = 0d0
  force(4) = 5d0
  call beam_circular_stress(force,radius,radius,0d0,stress)
  call check('torsional shear at perimeter',stress(5), &
       5d0*radius/(2d0*inertia))
  call beam_circular_stress(force,radius,0d0,0d0,stress)
  call check('torsional shear zero at center',stress(4),0d0)

  if (.not. ok) stop 1
  print *, 'beam circular stress tests passed'
contains
  subroutine check(name, actual, expected)
    character(*), intent(in) :: name
    real(8), intent(in) :: actual, expected
    if (abs(actual-expected) > 1d-12*max(1d0,abs(expected))) then
      print *, 'FAILED ', name, ': expected', expected, ' actual', actual
      ok = .false.
    end if
  end subroutine
end program
