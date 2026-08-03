
       SUBROUTINE UEL(RHS,AMATRX,SVARS,ENERGY,NDOFEL,NRHS,NSVARS,
     1 PROPS,NPROPS,COORDS,MCRD,NNODE,U,DU,V,A,JTYPE,TIME,DTIME,
     2 KSTEP,KINC,JELEM,PARAMS,NDLOAD,JDLTYP,ADLMAG,PREDEF,NPREDF,
     3 LFLAGS,MLVARX,DDLMAG,MDLOAD,PNEWDT,JPROPS,NJPROP,PERIOD)
C
       INCLUDE 'ABA_PARAM.INC'
C
       DIMENSION RHS(MLVARX,*),AMATRX(NDOFEL,NDOFEL),PROPS(*),
     1 SVARS(*),ENERGY(8),COORDS(MCRD,NNODE),U(NDOFEL),
     2 DU(MLVARX,*),V(NDOFEL),A(NDOFEL),TIME(2),PARAMS(*),
     3 JDLTYP(MDLOAD,*),ADLMAG(MDLOAD,*),DDLMAG(MDLOAD,*),
     4 PREDEF(2,NPREDF,NNODE),LFLAGS(*),JPROPS(*)

       integer i,j,matflag
       real*8 elprop(2),elcoord(3,8),elsol(24),elfint(24),
     >        eltng(24,24), svarsn(1), svarsnew(1)
               
       write(0,*) 'I am here'       
       write(0,*) 'This is increment ', KINC
       write(0,*) 'This is lflags(2) ', lflags(2)
c       if(lflags(2).EQ.1) then
c              write(0,*)  'This is small displacement formulation'
c              write(0,*) 'Your analysis is not consistent with this formulation'
c              call XIT()
c       endif      
       write(0,*) 'This is JELEM ', JELEM
c       write(0,*) 'This is lflags(3) ', lflags(3)
c       write(0,*) 'This are props ', PROPS(1), PROPS(2)
c       write(0,*) 'This is jprops ', JPROPS(1)

c Material model flag
c 1 : St. Venant-Kirchhoff, 2: Compressible Neo-Hookean

       matflag = JPROPS(1)
c	   write(*,*) 'This is matflag ', matflag

       do i=1,NPROPS
        elprop(i) = PROPS(i)
       enddo 

       if(lflags(3).eq.1) then
c-----------------------------------------------------------------------	             
c Here if you have any history variables, you can reach the values
c at t_n through SVARS variable. 				 
c-----------------------------------------------------------------------	             
c An example

c	    do i=1,...
c		 svarsn(i) = SVARS(i)
c        enddo 

        do i=1,3
         do j=1,8
          elcoord(i,j) = COORDS(i,j)
         enddo
        enddo

        do i=1,24
         elsol(i) = U(i)
        enddo
		
c You have to calculate internal force column and the element tangent stiffness
c You can do it by a subroutine 
c Here is an example
c		call brick_eight(elsol,svarsn,elcoord,elprop,elfint,eltng,
c     >                    svarsnew,matflag,JELEM)
c elfint and eltng are the internal force column and element tangent stiffness
c You are going to assign them to RHS and AMATRX see below
c If there are solution dependent variables (history variables such as plastic strains)
c You need to calculate their updated values in yout brick_eight subroutine and
c assign them to SVARS; see below.

c        do i=1,...
c         RHS(i,1) = elfint(i)
c         do j=1,...
c          AMATRX(i,j) = eltng(i,j)  
c         enddo
c        enddo  
    
c--------------------------------------------------------------	             
c Here if you have any history variables, you have to update.	
c SVARS variable have to be updated.			 
c--------------------------------------------------------------	             
c An example
c	    do i=1,...
c		 SVARS(i) = svarsnew(i) 
c       enddo 

				        
       endif ! end of if(lflags(3).eq.1) then   

       if(lflags(3).eq.4) then
c Called once at the beginning of the analysis (mass matrix)
c Should be zero.                

c        do i=1,....
c         do j=1,....
c          AMATRX(i,j) = 0.d0
c         enddo
c        enddo
        
       endif ! end of if(lflags(3).eq.4) then

       RETURN
       END

c***********************************************
c***********************************************
      subroutine brick_eight(elid)

      implicit none
      integer elid
c here comes user coding 
      return
      end
