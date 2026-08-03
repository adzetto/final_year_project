
      subroutine brick_eight(elsol,svarsn,elcoord,elprop,elfint,
     >                        eltng,svarsnew,matflag,elid)

      implicit none          

      real*8 elsol(...),svarsn(...),elcoord(3,8),elprop(2),elfint(...),
     >       eltng(...,...),svarsnew(...)

      integer matflag,elid
      real*8 LC1,LC2
  
c
c Local variables
c
      integer i,j,k,l,m,n,ngp,.....
      real*8 gpcoord(8,3),gpw(8),xi,eta,zeta,....

      LC1 = elprop(1)     ! Lame constant 1
      LC2 = elprop(2)     ! Lame constant 2
   
      ngp = 8
c     call gpcoord & gpw subroutine
      call gpdata(ngp, gpcoord, gpw)                               
                                       
      do i = 1,....       
       elfint(i) = 0.0d0
      enddo

      do i=1,....
       do j=1,.....
        eltng(i,j) = 0.d0
       enddo
      enddo

c------------------------------------
c Loop over integration points starts
c------------------------------------
      do i=1,ngp

       xi = gpcoord(i,1)
       eta = gpcoord(i,2)
       zeta = gpcoord(i,3)      

c User coding 
c You will calculate fint and eltng here
c

      enddo ! end of loop over integration points      
	  
      return
      end

c--------------------------------------------------------
c shape functions
c--------------------------------------------------------
      subroutine sfps(i, xi, eta, zeta, sfval)   
       implicit none
       integer i
       real*8 xi, eta, zeta, sfval 
         
c user coding for shape functions      

      return
      end  
                       
c--------------------------------------------------------
c derivative of shape function w.r.t. xi      
c--------------------------------------------------------
      subroutine sfprg(i, xi, eta, zeta, sfprval)
      implicit none
       integer i
       real*8 xi, eta, zeta, sfprval
       
c user coding for shape function derivatives
       
      return
      end
       

c--------------------------------------------------------
c derivative of shape function w.r.t. eta      
c--------------------------------------------------------
      subroutine sfprh(i, xi, eta, zeta, sfprval)
      implicit none
       integer i
       real*8 xi, eta, zeta, sfprval
       

c user coding for shape function derivatives       

      return
      end
       


c--------------------------------------------------------
c derivative of shape function w.r.t. zeta      
c--------------------------------------------------------
      subroutine sfprr(i, xi, eta, zeta, sfprval)
      implicit none
       integer i
       real*8 xi, eta, zeta, sfprval
       

c user coding for shape function derivatives       

      return
      end
       



c--------------------------------------------------------------------------      
c inverse of the isoparametric jacobian and the determinant of the jacobian 
c are calculated.              
c--------------------------------------------------------------------------      
      subroutine jacobps(elncrd, xi, eta, zeta, invJJ, detJ)      
      implicit none 

       integer i,j 
       real*8 elncrd(3,8), xi, eta, zeta, invJJ(3,3), detJ
       real*8 JJ(3,3), sfprval
       
       do i=1,3
        do j=1,3
         JJ(i,j) = 0.d0
        enddo
       enddo       
        
c user coding for JJ (Jacobian)

c Dthree calculate the determinant of a 3 by 3 matrix
       call Dthree(JJ,detJ)

c invthree calculates the inverse of a 3 by 3 matrix
	   call invthree(JJ,invJJ) 

      return 
      end 
       
c--------------------------------------------------------------------------      
c subroutine for determinant calculation (3 by 3)
c--------------------------------------------------------------------------      

      subroutine Dthree(J,detJ)
      implicit none
      
      real*8 J(3,3), detJ
      real*8 t1,t2,t3

      t1 = J(1,1)*( J(2,2)*J(3,3) - J(3,2)*J(2,3) )  
      t2 = J(1,2)*( J(2,1)*J(3,3) - J(2,3)*J(3,1) )  
      t3 = J(1,3)*( J(2,1)*J(3,2) - J(2,2)*J(3,1) )  
      detJ = t1-t2+t3


      return
      end


c--------------------------------------------------------------------------      
c subroutine to calculate the inverse of 3 by 3 matrix
c--------------------------------------------------------------------------      

      subroutine invthree(A,Ainv)
      implicit none
       real*8 A(3,3),Ainv(3,3),Ascf(3,3)

       integer i,j
       real*8 detA
      
       call Dthree(A,detA)

	   Ascf(1,1) = A(2,2)*A(3,3)-A(2,3)*A(3,2)
	   Ascf(1,2) = -( A(2,1)*A(3,3)-A(2,3)*A(3,1) ) 
	   Ascf(1,3) = A(2,1)*A(3,2)-A(2,2)*A(3,1)

	   Ascf(2,1) = -( A(1,2)*A(3,3)-A(1,3)*A(3,2) )
	   Ascf(2,2) =  A(1,1)*A(3,3)-A(1,3)*A(3,1)
	   Ascf(2,3) = -( A(1,1)*A(3,2)-A(1,2)*A(3,1) )

	   Ascf(3,1) =  A(1,2)*A(2,3)-A(2,2)*A(1,3) 
	   Ascf(3,2) = -( A(1,1)*A(2,3)-A(1,3)*A(2,1) )
	   Ascf(3,3) =  A(1,1)*A(2,2)-A(1,2)*A(2,1)

       do i=1,3
	    do j=1,3
	     Ainv(i,j) = 1.d0/detA*Ascf(j,i)
        enddo
       enddo
      
      return
      end
     