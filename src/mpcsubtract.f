!
!     CalculiX - A 3-dimensional finite element program
!              Copyright (C) 1998-2015 Guido Dhondt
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
      subroutine mpcsubtract(impc,impcp,node,idir,ipompc,nodempc,
     &     coefmpc,mpcfree)
!     
!     eliminates the term in node "node" and direction "idir" from MPC
!     impc by subtracting a multiple of MPC impcp, which contains this
!     term, too
!     
      implicit none
!     
      integer impc,impcp,node,idir,ipompc(*),nodempc(3,*),mpcfree,
     &     index,indexold,indexp
!     
      real*8 coefmpc(*),factor,coefp,coefmax
!     
      coefp=0.d0
      indexp=ipompc(impcp)
      do while(indexp.ne.0)
        if((nodempc(1,indexp).eq.node).and.
     &       (nodempc(2,indexp).eq.idir)) coefp=coefp+coefmpc(indexp)
        indexp=nodempc(3,indexp)
      enddo
!     
      factor=0.d0
      coefmax=0.d0
      index=ipompc(impc)
      do while(index.ne.0)
        if((nodempc(1,index).eq.node).and.
     &       (nodempc(2,index).eq.idir)) factor=factor+coefmpc(index)
        coefmax=max(coefmax,dabs(coefmpc(index)))
        index=nodempc(3,index)
      enddo
      if((coefp.eq.0.d0).or.(factor.eq.0.d0)) return
      factor=factor/coefp
!     
!     removing the term to be eliminated (first, in order to free some
!     memory)
!     
      indexold=ipompc(impc)
      index=nodempc(3,indexold)
      do while(index.ne.0)
        if((nodempc(1,index).eq.node).and.
     &       (nodempc(2,index).eq.idir)) then
          nodempc(3,indexold)=nodempc(3,index)
          nodempc(3,index)=mpcfree
          mpcfree=index
        else
          indexold=index
        endif
        index=nodempc(3,indexold)
      enddo
!     
!     subtracting the other terms; new terms are added at the end
!     
      indexp=ipompc(impcp)
      do while(indexp.ne.0)
        if((nodempc(1,indexp).ne.node).or.
     &       (nodempc(2,indexp).ne.idir)) then
          index=ipompc(impc)
          do while(index.ne.0)
            if((nodempc(1,index).eq.nodempc(1,indexp)).and.
     &           (nodempc(2,index).eq.nodempc(2,indexp))) exit
            indexold=index
            index=nodempc(3,index)
          enddo
          if(index.ne.0) then
            coefmpc(index)=coefmpc(index)-factor*coefmpc(indexp)
          else
            index=mpcfree
            mpcfree=nodempc(3,index)
            if(mpcfree.eq.0) then
              write(*,*) '*ERROR in mpcsubtract: increase memmpc_'
              call exit(201)
            endif
            nodempc(1,index)=nodempc(1,indexp)
            nodempc(2,index)=nodempc(2,indexp)
            nodempc(3,index)=0
            coefmpc(index)=-factor*coefmpc(indexp)
            nodempc(3,indexold)=index
          endif
        endif
        indexp=nodempc(3,indexp)
      enddo
!     
!     removing the terms which vanished (not the first one, which is
!     the dependent term: it does not occur in MPC impcp)
!     
      indexold=ipompc(impc)
      index=nodempc(3,indexold)
      do while(index.ne.0)
        if(dabs(coefmpc(index)).lt.1.d-10*coefmax) then
          nodempc(3,indexold)=nodempc(3,index)
          nodempc(3,index)=mpcfree
          mpcfree=index
        else
          indexold=index
        endif
        index=nodempc(3,indexold)
      enddo
!     
      return
      end
!     
!     adds incr to nodeocc(k,node) for each term of MPC impc
!     
      subroutine mpccount(impc,incr,ipompc,nodempc,nodeocc)
!     
      implicit none
!     
      integer impc,incr,ipompc(*),nodempc(3,*),nodeocc(3,*),index,k
!     
      index=ipompc(impc)
      do while(index.ne.0)
        k=nodempc(2,index)
        if((k.ge.1).and.(k.le.3)) nodeocc(k,nodempc(1,index))=
     &       nodeocc(k,nodempc(1,index))+incr
        index=nodempc(3,index)
      enddo
!     
      return
      end
