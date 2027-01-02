!
!     CalculiX - A 3-dimensional finite element program
!              Copyright (C) 1998-2026 Guido Dhondt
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
      subroutine beamrotpivot(ipompc,nodempc,coefmpc,labmpc,nmpc,
     &     ikmpc,ilmpc,ikboun,nboun,indexmax)
!
!     dependent term of the mean rotation MPC nmpc of a beam section
!
!     Up to three rotation MPC's can be defined in one beam node, all
!     of them on the same four corner nodes. Their dependent terms
!     must be independent of each other, else the MPC's cannot be
!     solved for them (zero pivot in cascade.c). Therefore, the
!     dependent terms of the rotation MPC's which were already defined
!     in this node are first eliminated from the new MPC (Gauss) and
!     a large remaining coefficient is taken.
!
!     The last corner node is left to the translational MPC's
!     u_1+u_2+u_3+u_4=4*u. These may or may not be present, so the
!     coefficient is checked without (m=1) and with (m=2) elimination
!     of the last node; the smaller one counts.
!
!     OUTPUT:
!
!     indexmax           position of the dependent term in nodempc
!                        (0 if there is none)
!
      implicit none
!
      character*20 labmpc(*)
!
      integer ipompc(*),nodempc(3,*),nmpc,ikmpc(*),ilmpc(*),ikboun(*),
     &     nboun,indexmax,index,i,j,k,l,m,n,id,impc,idof(12),iterm(12),
     &     mpc(10),ipiv(10)
!
      real*8 coefmpc(*),row(12,10),w(9,10),score(9),amax,fac
!
!     terms of the new MPC: 3 dofs in each of the 4 corner nodes
!
      index=ipompc(nmpc)
      amax=0.d0
      do i=1,12
        idof(i)=8*(nodempc(1,index)-1)+nodempc(2,index)
        iterm(i)=index
        amax=max(amax,dabs(coefmpc(index)))
        index=nodempc(3,index)
      enddo
!
!     n rotation MPC's already defined in this node, in the order of
!     their definition; a dof used in any MPC or SPC gets a negative
!     score
!
      n=0
      do i=1,9
        score(i)=1.d30
        call nident(ikboun,idof(i),nboun,id)
        if(id.gt.0) then
          if(ikboun(id).eq.idof(i)) score(i)=-1.d0
        endif
        call nident(ikmpc,idof(i),nmpc-1,id)
        if(id.gt.0) then
          if(ikmpc(id).eq.idof(i)) then
            score(i)=-1.d0
            impc=ilmpc(id)
            if(labmpc(impc)(1:10).eq.'MEANROTBSB') then
              n=n+1
              j=n
              do
                if(j.eq.1) exit
                if(mpc(j-1).lt.impc) exit
                mpc(j)=mpc(j-1)
                ipiv(j)=ipiv(j-1)
                j=j-1
              enddo
              mpc(j)=impc
              ipiv(j)=i
            endif
          endif
        endif
      enddo
      mpc(n+1)=nmpc
!
      do l=1,n+1
        do i=1,12
          row(i,l)=0.d0
        enddo
        index=ipompc(mpc(l))
        do
          if(index.eq.0) exit
          k=8*(nodempc(1,index)-1)+nodempc(2,index)
          do i=1,12
            if(idof(i).eq.k) row(i,l)=row(i,l)+coefmpc(index)
          enddo
          index=nodempc(3,index)
        enddo
      enddo
!
      do m=1,2
        do l=1,n+1
          do i=1,9
            w(i,l)=row(i,l)
            if(m.eq.2) w(i,l)=w(i,l)-row(10+mod(i-1,3),l)
          enddo
        enddo
        do l=1,n
          if(dabs(w(ipiv(l),l)).lt.1.d-10*amax) cycle
          do k=l+1,n+1
            fac=w(ipiv(l),k)/w(ipiv(l),l)
            do i=1,9
              w(i,k)=w(i,k)-fac*w(i,l)
            enddo
          enddo
        enddo
        do i=1,9
          score(i)=min(score(i),dabs(w(i,n+1)))
        enddo
      enddo
!
!     largest coefficient in the first corner node which has a
!     coefficient of at least 10 % of the overall maximum
!
      indexmax=0
      fac=0.d0
      do i=1,9
        fac=max(fac,score(i))
      enddo
      if(fac.lt.1.d-5*amax) return
      amax=0.1d0*fac
!
      do i=1,9
        if(score(i).ge.amax) then
          if((indexmax.eq.0).or.(score(i).gt.amax)) then
            amax=score(i)
            indexmax=iterm(i)
          endif
        endif
        if((mod(i,3).eq.0).and.(indexmax.ne.0)) exit
      enddo
!
      return
      end
