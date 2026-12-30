!     CalculiX - A 3-dimensional finite element program
!              Copyright (C) 1998-2015 Guido Dhondt
!
!     This program is free software; you can redistribute it and/or
!     modify it under the terms of the GNU General Public License as
!     published by the Free Software Foundation (version 2).
!
!     Beam-theory stress recovery for a solid circular beam section.
!     Resultant order: N, V2, V3, T, M2, M3.
!     Point coordinates are in the local section axes 2 and 3.
!     Stress order: 11, 22, 33, 12, 13, 23.
      subroutine beam_circular_stress(resultant,radius,y,z,stress)
      implicit none
      real*8 resultant(6),radius,y,z,stress(6),area,inertia
      real*8 torsion,transverse2,transverse3

      area=3.1415926535897932384626433832795d0*radius*radius
      inertia=area*radius*radius/4.d0
      stress(1)=resultant(1)/area+
     &     (resultant(6)*y-resultant(5)*z)/inertia
      stress(2)=0.d0
      stress(3)=0.d0

!     Jourawski beam-theory distribution for a solid circular section.
      transverse2=4.d0*resultant(2)/(3.d0*area)*
     &     (1.d0-y*y/(radius*radius))
      transverse3=4.d0*resultant(3)/(3.d0*area)*
     &     (1.d0-z*z/(radius*radius))
      torsion=resultant(4)/(2.d0*inertia)
      stress(4)=transverse2-torsion*z
      stress(5)=transverse3+torsion*y
      stress(6)=0.d0
      return
      end
