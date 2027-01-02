!     
!     CalculiX - A 3-dimensional finite element program
!     Copyright (C) 1998-2026 Guido Dhondt
!     
!     This program is free software; you can redistribute it and/or
!     modify it under the terms of the GNU General Public License as
!     published by the Free Software Foundation(version 2);
!     
!     
!     This program is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied warranty of 
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the 
!     GNU General Public License for more details.
!     
!     You should have received a copy of the GNU General Public License
!     along with this program; if not, write to the Free Software
!     Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.
!     
      subroutine face2darea(lakonl,konl,jface,co,thicke,thickn,mi,
     &     nopes,nodef,iloc,areanodal,t,xn,npt,ics,xnode,ier)
!     
!     area of face jface of a shell, membrane, plane stress, plane
!     strain or axisymmetric element BEFORE its expansion, split among
!     the nodes of the face (which come from face2dnodes.f)
!     
!     complete element (jface<=2): areanodal(i)=int N_i dA
!     edge, shell or membrane:     areanodal(i)=int N_i*t ds
!     edge, plane stress/strain:   areanodal(i)=int N_i ds (the thickness
!                                  is not yet known: *SOLID SECTION is
!                                  read after *COUPLING)
!     edge, axisymmetric:          areanodal(i)=int N_i*r ds
!     (t: thickness, r: radius; the factor 2*pi is dropped since only
!     the ratio of the areas is used)
!     
!     t(i):    thickness in node i if the face is the edge of a shell
!              or a membrane, else 0
!     xn(*,i): direction of this thickness, i.e. the direction from
!              edgenormals.f (fields ics and xnode with npt nodes) or, if
!              there are several, the normal on the element. Zero if
!              npt=0
!     
      implicit none
!     
      logical edge,shell
!     
      character*8 lakonl
!     
      integer konl(*),jface,mi(*),nopes,nodef(*),iloc(*),ier,i,j,k,m,
     &     mint,nope,iflag,npt,ics(2,*),id
!     
      real*8 co(3,*),thicke(mi(3),*),thickn(2,*),areanodal(*),t(*),
     &     xn(3,*),xl(3,8),xs(3,7),xsj(3),shp(7,8),xi,weight,fac,dd,
     &     xnode(3,*)
!     
      include "gauss.f"
!     
      data iflag /2/
!     
      edge=(jface.gt.2)
      shell=((lakonl(1:1).eq.'S').or.(lakonl(1:1).eq.'M'))
!     
      if(lakonl(1:1).eq.'S') then
        read(lakonl(2:2),'(i1)') nope
      else
        read(lakonl(4:4),'(i1)') nope
      endif
!     
      do i=1,nopes
        areanodal(i)=0.d0
        t(i)=0.d0
        do j=1,3
          xn(j,i)=0.d0
        enddo
      enddo
!     
      if(.not.edge) then
!     
!     complete element
!     
        do i=1,nope
          do j=1,3
            xl(j,i)=co(j,konl(i))
          enddo
        enddo
!     
        if(nope.eq.3) then
          mint=1
        elseif(nope.eq.6) then
          mint=3
        elseif(nope.eq.4) then
          mint=4
        else
          mint=9
        endif
!     
        do m=1,mint
          if(nope.eq.3) then
            weight=weight2d4(m)
            call shape3tri(gauss2d4(1,m),gauss2d4(2,m),xl,xsj,xs,shp,
     &           iflag)
          elseif(nope.eq.6) then
            weight=weight2d5(m)
            call shape6tri(gauss2d5(1,m),gauss2d5(2,m),xl,xsj,xs,shp,
     &           iflag)
          elseif(nope.eq.4) then
            weight=weight2d2(m)
            call shape4q(gauss2d2(1,m),gauss2d2(2,m),xl,xsj,xs,shp,
     &           iflag)
          else
            weight=weight2d3(m)
            call shape8q(gauss2d3(1,m),gauss2d3(2,m),xl,xsj,xs,shp,
     &           iflag)
          endif
          dd=weight*dsqrt(xsj(1)**2+xsj(2)**2+xsj(3)**2)
          do i=1,nopes
            areanodal(i)=areanodal(i)+dd*shp(4,i)
          enddo
        enddo
        return
      endif
!     
!     edge of a shell or membrane: thickness in the nodes. The layers of
!     a composite are added; thicke<0 means that the thickness was
!     defined in the nodes (*NODAL THICKNESS)
!     
      if(shell) then
        do i=1,nopes
          if(thicke(1,iloc(i)).lt.-0.5d0) then
            t(i)=thickn(1,nodef(i))
          else
            do k=1,mi(3)
              t(i)=t(i)+thicke(k,iloc(i))
            enddo
          endif
          if(t(i).le.0.d0) then
            write(*,*) '*ERROR reading *DISTRIBUTING: the thickness'
            write(*,*) '       in node ',nodef(i),' of a shell edge'
            write(*,*) '       is not defined'
            ier=1
            return
          endif
        enddo
      endif
!     
!     edge: integration along the edge; order of the nodes for the
!     line shape functions: first corner, (midside node), last corner
!     
      do j=1,3
        xl(j,1)=co(j,nodef(1))
        xl(j,nopes)=co(j,nodef(2))
        if(nopes.eq.3) xl(j,2)=co(j,nodef(3))
      enddo
!     
      do m=1,3
        xi=gauss1d3(1,m)
        if(nopes.eq.2) then
          call shape2l(xi,xl,xsj,xs,shp,iflag)
        else
          call shape3l(xi,xl,xsj,xs,shp,iflag)
!     
!     shp(4,*) in the order of nodef
!     
          dd=shp(4,2)
          shp(4,2)=shp(4,3)
          shp(4,3)=dd
        endif
        fac=0.d0
        do i=1,nopes
          if(lakonl(1:2).eq.'CA') then
            fac=fac+shp(4,i)*co(1,nodef(i))
          elseif(shell) then
            fac=fac+shp(4,i)*t(i)
          endif
        enddo
        if(lakonl(1:2).eq.'CP') fac=1.d0
        dd=fac*weight1d3(m)*dsqrt(xsj(1)**2+xsj(2)**2+xsj(3)**2)
        do i=1,nopes
          areanodal(i)=areanodal(i)+dd*shp(4,i)
        enddo
      enddo
!     
      if((.not.shell).or.(npt.eq.0)) return
!     
!     direction of the thickness in the nodes of the edge
!     
      do i=1,nope
        do j=1,3
          xl(j,i)=co(j,konl(i))
        enddo
      enddo
!     
      do i=1,nopes
        call nident2(ics,nodef(i),npt,id)
        if(xnode(1,id)**2+xnode(2,id)**2+xnode(3,id)**2.gt.0.5d0) then
          do j=1,3
            xn(j,i)=xnode(j,id)
          enddo
        else
          call shellnormal(nope,iloc(i),xl,xn(1,i))
        endif
      enddo
!     
      return
      end
