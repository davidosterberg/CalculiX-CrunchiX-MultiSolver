      SUBROUTINE mitc_iso_section(E,NU,SEC,GD,DF,RZF)
C     Section data of one isotropic layer, see mitc_shell_section.
      IMPLICIT NONE
      REAL*8, INTENT(IN) :: E,NU
      REAL*8, INTENT(OUT) :: SEC(49),GD,DF(5,5,3),RZF(3,3)
      REAL*8 :: D(5,5),Q(3,3,0:4)
      INTEGER :: I
      IF(E.LE.0.D0.OR.NU.LE.-1.D0.OR.NU.GE.0.5D0) THEN
        WRITE(*,*) '*ERROR in mitc_iso_section: invalid material'
        CALL EXIT(201)
      ENDIF
      D=0.D0
      D(1,1)=E/(1.D0-NU*NU)
      D(2,2)=D(1,1)
      D(1,2)=NU*D(1,1)
      D(2,1)=D(1,2)
      D(3,3)=E/(2.D0*(1.D0+NU))
      D(4,4)=5.D0*D(3,3)/6.D0
      D(5,5)=D(4,4)
      GD=D(3,3)
      Q=0.D0
      Q(:,:,0)=D(1:3,1:3)
      Q(:,:,2)=D(1:3,1:3)/12.D0
      Q(:,:,4)=D(1:3,1:3)/80.D0
      SEC(1:45)=RESHAPE(Q,(/45/))
      SEC(46:49)=RESHAPE(D(4:5,4:5),(/4/))
      DO I=1,3
        DF(:,:,I)=D
        RZF(:,I)=(/-NU/(1.D0-NU),-NU/(1.D0-NU),0.D0/)
      ENDDO
      RETURN
      END
