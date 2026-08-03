c----------------------------------------------------------------------
      program flagshyp08v30
c----------------------------------------------------------------------
c
c     Finite element LArGe Strain HYperelasticity Plasticity Program
c
c     Written by: J.Bonet & R.D.Wood
c                 Civil & Computational Mechanics Centre
c                 School of Engineering 
c                 Swansea University 
c                 SA2 8PP, Wales, UK
c
c     This program has been written in order to demonstrate the
c     concepts and theory explained in the book "Introduction to
c     Nonlinear Continuum Mechanics for Finite Element Analysis", 
c     by J. Bonet & R.D. Wood. Second Edition. March 2008.
c
c     Copyright (c) J.Bonet & R.D.Wood
c
c     LAST UPDATE ----->  6 March 2008  at Swansea
c
c-----------------------------------------------------------------------
c
c     THIS PROGRAM IS LICENSED FREE OF CHARGE. THERE IS NO WARRANTY
c     FOR THE PROGRAM, TO THE EXTENT PERMITTED BY APPLICABLE LAW. 
C     EXCEPT WHEN OTHERWISE STATED IN WRITING THE COPYRIGHT HOLDERS
c     AND/OR OTHER PARTIES PROVIDE THE PROGRAM "AS IS" WITHOUT 
c     WARRANTY OF ANY KIND, EITHER EXPRESSED OR IMPLIED, INCLUDING,
c     BUT NOT LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY 
c     AND FITNESS FOR A PARTICULAR PURPOSE.  THE ENTIRE RISK AS
c     TO THE QUALITY AND PERFORMANCE OF THE PROGRAM IS WITH YOU.  
c     SHOULD THE PROGRAM PROVE DEFECTIVE, YOU ASSUME THE COST OF ALL 
c     NECESSARY SERVICING, REPAIR OR CORRECTION.
C
c-----------------------------------------------------------------------
c
c     Program 08 Version 2.30 6/03/2008
c     ======================
c
c     Materials implemented:
c
c        1 --> plane strain (or 3d) compressible neo-Hookean
c        2 --> one dimensional stretched based hyperelastic plastic
c        3 --> plane strain (or 3d) hyperelastic in principal directions
c        4 --> plane stress hyperelastic in principal directions
c        5 --> plane strain (or 3d) nearly incompressible neo-Hookean 
c        6 --> plane stress incompressible neo-Hookean
c        7 --> plane strain (or 3d) nearly incompressible in principal 
c              directions
c        8 --> plane stress incompressible in principal directions
c       17 --> plane strain (or 3d) nearly incompressible hyperelastic
c              plastic in principal directions
c
c
c     Elements implemented:
c
c     Linear 3-noded triangle (tria3)
c     Quadratic 6-noded triangle (tria6)
c     Bi-linear 4-noded quadrilateral (quad4)
c     Linear 4-noded tetrahedron  (tetr4)
c     Quadratic 10-noded tetrahedron (tetr10)
c     Tri-linear 8-noded hexahedron  (hexa8)
c     Truss 2-node element (truss2)
c
c ---- elements to be removed
c  
c-----------------------------------------------------------------------
c
c     The following parameters are used to adjust the maximum size 
c     of the problem that the program can handle:
c
c     mpoin --> maximum number of nodes
c     melem --> maximum number of elements
c     mdgof --> maximum number of degrees of freedom
c     mprof --> maximum number of off-diagonal terms in tangent matrix
c     mnode --> maximum number of nodes per element
c     mgaus --> maximum number of Gauss poits per element
c     mmats --> maximum number of materials 
c     mbpel --> maximum number of pressure elements
c
c-----------------------------------------------------------------------     
c
      implicit double precision (a-h,o-z)
      parameter (mpoin=1200)
      parameter (melem=600)
      parameter (mdgof=2250)
      parameter (mprof=280000)
      parameter (mnode=8)
      parameter (mgaus=8)
      parameter (mmats=20)
      parameter (mbpel=100)
      parameter (mstat=7) 
c
      character*80 title, outfile 
      character*10 eltyp,ans_MAT*1
      logical rest,afail,farcl
c
c     Dimensions nodal arrays, elemental arrays; degree of freedom
c     arrays and material properties vector
c
      dimension x(3,mpoin),x0(3,mpoin),icode(mpoin),ldgof(3,mpoin)
      dimension lnods(mnode,melem),eledb(4,mnode+1,mgaus),
     &         stres(6,mgaus,melem),matno(melem),elecd(4,mnode,mgaus),
     &         vinc(mgaus),vol0(melem),el0(melem),elacd(4,mnode),
     &         elbdb(3,mnode+1,mgaus),lbnod(mnode,mbpel),press(mbpel)
      
c	dimension stifd(mdgof),stifp(mprof),kprof(mdgof),eload(mdgof),
c     &         pdisp(mdgof),resid(mdgof),displ(mdgof),xincr(mdgof),
c     &         react(mdgof),tload(mdgof)
      dimension props(8,mmats),gravt(3),matyp(mmats),
     &         statn(mstat,mgaus,melem),stato(mstat,mgaus,melem)
c      dimension nconn(2,mhalf),ndque(mprof)


	  dimension kprof(mdgof),eload(mdgof),
     &         pdisp(mdgof),resid(mdgof),displ(mdgof),xincr(mdgof),
     &         react(mdgof),tload(mdgof)
c 
c     complier dependent statements
c     real(kind=8),dimension(:),allocatable::stifd,stifp
c     real(kind=2),dimension(:),allocatable::stifd,stifp
      real*8,dimension(:),allocatable::stifd,stifp
 	  integer,dimension(:,:),allocatable::nconn
      integer,dimension(:),allocatable::ndque
c
c     Welcomes the user and determines whether the problem is being
c     restarted or a data file is to be read.
c
      call welcome(title,rest,outfile,ans_MAT)
      if(.not.rest) then
c
c     Reads in the initial nodal positions and boundary codes; 
c     determines the element type to use and reads in the element
c     connectivities
c
         call elinfo(mnode,mgaus,ndime,nnode,ngaus,nnodb,ngaub,eledb,
     &               elbdb,eltyp,nstrs,nstat)
         call innodes(mpoin,ndime,npoin,x,icode,ldgof)
         call inelems(melem,nelem,nnode,lnods,matno,nmats)
c
c-----Write out the mesh in MAT format so it can be checked before
c     going any further in the program
c
         call init_mesh(npoin, ndime, x, nnode, nelem, lnods, 
     &                  eltyp, outfile,ans_MAT)
c
c     Obtains degree of freedom numbers and profile information
c     in an optimum manner, by first finding the node to node
c     connexions, then numbering the degrees of feedom following the node
c     to node connections and finally finds the profile addresses.
c
c
	   mhalf=mprof/2
 	   allocate(nconn(2,mhalf),ndque(mprof)) 
	   nconn=0;ndque=0 
c	                
         call nodecon(npoin,nelem,nnode,lnods,nconn)
         call degfrm (mdgof,npoin,ndime,nconn,ndgof,negdf,ldgof,ndque)
c        De-allocate and allocate         
	     deallocate(nconn,ndque) 
         allocate(stifd(mdgof),stifp(mprof))
c        End of de-allocate and allocate
         call profile(mprof,ndgof,nelem,nnode,ndime,lnods,ldgof,
     &                nprof,kprof)
c
c     Reads in the external loads and prescribed displacements; the
c     material parameters and the iteration control information.
c
         call matprop(ndime,nmats,matyp,props,eltyp)
         call inloads(ndime,npoin,ndgof,negdf,nnodb,mbpel,ldgof,eload,
     &                pdisp,gravt,nprs,nbpel,lbnod,press)
         call incontr(nincr,xlmax,dlamb,miter,cnorm,searc,arcln,11,
     &                incout,itarget,farcl,nwant,iwant,ndime,npoin)
c
c     Initialises load increment variables 
c
         xlamb=0.0
         incrm=0
         ikount=0
         iterold=itarget
         afail=.false.
c
c     Initializes elemental values, obtains element forces and
c     the initial stiffness matrix
c
         call initno(ndime,npoin,ndgof,nprof,x,x0,stifd,stifp,resid,
     &               react,xincr)
         call initel(ndime,nnode,ngaus,nelem,gravt,x,eledb,
     &              lnods,matno,matyp,props,ldgof,eload,kprof,stifd,
     &              stifp,vinc,elecd,elacd,vol0,el0,eltyp)
         call in_stat(rest,ndime,ngaus,nstat,nelem,eltyp,statn,stato)
c
c    Dumps everything to file
c
         call dump(title,eltyp,ndime,npoin,nnode,ngaus,nstrs,nstat,
     &            nelem,ndgof,negdf,nprs,nprof,nmats,incrm,xlamb,nbpel,
     &            nnodb,ngaub,matyp,props,matno,lnods,x,x0 ,kprof,
     &            stifd,stifp,resid,eload,ldgof,icode,eledb,pdisp,
     &            vol0,elbdb,lbnod,press,xincr,dlamb,ikount,incout,
     &            itarget,iterold,nincr,miter,cnorm,searc,arcln,
     &            el0,nwant,iwant,stato)
      else
c
c     Re-start the analysis from previous values
c
         call restar1(title,eltyp,ndime,npoin,nnode,ngaus,nstrs,nstat,
     &               nelem,ndgof,negdf,nprs ,nprof,nmats,incrm,xlamb,
     &               nbpel,nnodb,ngaub,dlamb,ikount,incout,itarget,
     &               iterold,nincr,miter,cnorm,searc,arcln,nwant,iwant)
         call restar2(ndime,npoin,nnode,ngaus,nstat,nelem,ndgof,negdf,
     &               nprof,nmats,nnodb,ngaub,nbpel,matyp,props,matno,
     &               lnods,x,x0,kprof,stifd,stifp,resid,eload,ldgof,
     &               icode,eledb,pdisp,vol0 ,elbdb,lbnod,press,xincr,
     &               el0,stato)
         call in_stat(rest,ndime,ngaus,nstat,nelem,eltyp,statn,stato)
         call incontr(nincr,xlmax,dlamb,miter,cnorm,searc,arcln,5,
     &               incout,itarget,farcl,nwant,iwant,ndime,npoin)
      endif
c
c     Starts the load increment loop
c
      do while((xlamb.lt.xlmax).and.(incrm.lt.nincr))
         incrm=incrm+1

         if(arcln.eq.0.0) then
            xlamb=xlamb+dlamb
         else
            if(.not.afail) then
c       
c        arclength adjusted to achieve target iterations per increment
c        but arbitrarily dampened by 0.7 factor
c            
               if(.not.farcl) then
                  arcln=arcln*(float(itarget)/float(iterold))**0.7
               endif
            endif
         endif
c
         call force(ndgof,dlamb,eload,tload,resid)
         call bpress(ndime,nnodb,ngaub,nbpel,dlamb,elbdb,lbnod,press,
     &               x,ldgof,tload,react,resid,kprof,stifd,stifp)               

c
c     If required imposes prescribed displacements, in which case the
c     stiffness matrix and the residuals need to be re-evaluated     
c
         if(nprs.gt.0) then
            call prescx(ndime,npoin,ldgof,pdisp,x0,x,xlamb) 
            call initrk(ndgof,nprof,negdf,xlamb,eload,tload,resid,react,
     &                 stifd,stifp)
            call bpress(ndime,nnodb,ngaub,nbpel,xlamb,elbdb,lbnod,press,
     &                 x,ldgof,tload,react,resid,kprof,stifd,stifp)               
            call elemtk(ndime,nnode,ngaus,nstrs,nstat,nelem,x,x0,eledb,
     &                 lnods,matno,matyp,props,ldgof,stres,resid,kprof,
     &                 stifd,stifp,react,vinc,elecd,elacd,vol0,el0,
     &                 eltyp,statn,stato) 
         endif
c
c     Starts the Newton-Raphson iteration
c
         niter=0
         rnorm=2.*cnorm
         do while((rnorm.gt.cnorm).and.(niter.lt.miter))
            niter=niter+1
c
c     Calls the profile solver routines to obtain the displacement. 
c     Also obtains the product r.u used for line searches.
c           
            call datri(stifp,stifp,stifd,kprof,ndgof,.false.,6)
            call dasol(stifp,stifp,stifd,resid,displ,kprof,ndgof,6,rtu0)
c
c     If the arc length method is to be used, obtains the force
c     component of the displacement
c 
            if(arcln.ne.0.0) then
               call dasol(stifp,stifp,stifd,tload,resid,kprof,ndgof,6,r)
               call arclen(incrm,ndgof,niter,arcln,displ,resid,xincr,
     &                    xlamb,dlamb,afail,farcl)
              if(afail) then 
                 arcold=arcln
                 goto 99
              endif
            endif
c
c     Starts the line search iteration. The total number of line search
c     iterations is limitted to 
c
            eta0=0.
            eta=1.
            nsear=0
            rtu=rtu0*searc*2.
            do while((abs(rtu).gt.abs(rtu0*searc)).and.(nsear.lt.5))
               nsear=nsear+1
c
c     Updates the geometry and obtains the new residual forces and if
c     required implements the line search method
c
               call update(ndime,npoin,ldgof,x,displ,eta-eta0)
               call initrk(ndgof,nprof,negdf,xlamb,eload,tload,resid,
     &                     react,stifd,stifp)
               call bpress(ndime,nnodb,ngaub,nbpel,xlamb,elbdb,lbnod,
     &                     press,x,ldgof,tload,react,resid,kprof,stifd,
     &                     stifp)
               call elemtk(ndime,nnode,ngaus,nstrs,nstat,nelem,x,x0,
     &                    eledb,lnods,matno,matyp,props,ldgof,stres,
     &                    resid,kprof,stifd,stifp,react,vinc,elecd,
     &                    elacd,vol0,el0,eltyp,statn,stato)
               if(abs(arcln).gt.0.0) nsear=999
                 call search(ndgof,resid,displ,eta0,eta,rtu0,rtu)
               enddo 
c
c     Checks for equilibrium convergence
c
               call checkr(incrm,niter,ndgof,negdf,xlamb,resid,tload,
     &                     react,rnorm)
               iterold=niter
            enddo
c
c     If convergence was not achieved restarts from previous results
c     or negative sqrt. in arclength subroutine, indicated by 'afail'.
c
   99   if(niter.ge.miter.or.afail) then
         rest=.true.
         call restar1(title,eltyp,ndime,npoin,nnode,ngaus,nstrs,nstat,
     &               nelem,ndgof,negdf,nprs ,nprof,nmats,incrm,xlamb,
     &               nbpel,nnodb,ngaub,dlamb,ikount,incout,itarget,
     &               iterold,nincr,miter,cnorm,searc,arcln,nwant,iwant)
         call restar2(ndime,npoin,nnode,ngaus,nstat,nelem,ndgof,negdf,
     &               nprof,nmats,nnodb,ngaub,nbpel,matyp,props,matno,
     &               lnods,x,x0,kprof,stifd,stifp,resid,eload,ldgof,
     &               icode,eledb,pdisp,vol0 ,elbdb,lbnod,press,xincr,
     &               el0,stato)
         call in_stat(rest,ndime,ngaus,nstat,nelem,eltyp,statn,stato)
c     
         if(afail) then
c
c      If a failure occurs in arclength subroutine reduce arcln arbitrarily
c      to a 10th. of previous value and automatically restart. 
c      This can cause continuous looping.
c 
             write(6,100)
             arcln=arcold/10.0
         else 
             write(6,101)
             call incontr(nincr,xlmax,dlamb,miter,cnorm,searc,arcln,5,
     &                   incout,itarget,farcl,nwant,iwant,ndime,npoin)
         endif
c
c     Otherwise writes results and dumps information to enable a
c     future restart if required
c
        else 
c         
c     update converged state variables
c
            call state_update(nstat,ngaus,nelem,statn,stato)  
c
            call output(ndime,nnode,ngaus,nstrs,npoin,nelem,eltyp,title,
     &                 icode,incrm,xlamb,x,lnods,ldgof,matno,stres,
     &                 tload,react,ikount,incout,arcln,nwant,iwant,
     &                 outfile,ans_MAT)
            call dump(title,eltyp,ndime,npoin,nnode,ngaus,nstrs,nstat,
     &                nelem,ndgof,negdf,nprs,nprof,nmats,incrm,xlamb,
     &                nbpel,nnodb,ngaub,matyp,props,matno,lnods,x,x0,
     &                kprof,stifd,stifp,resid,eload,ldgof,icode,eledb,
     &                pdisp,vol0,elbdb,lbnod,press,xincr,dlamb,ikount,
     &                incout,itarget,iterold,nincr,miter,cnorm,searc,
     &                arcln,el0,nwant,iwant,stato)
        endif
      enddo
      stop
c         
 100  format(' Negative square root in arclength'/
     &      ' Reducing arcln and restarting'/)
 101  format(' Solution not converged, restart from previous step'/)          
      end
c
c-----------------------------------------------------------------------
      subroutine welcome(title,rest,outfile,ans_MAT)
c-----------------------------------------------------------------------
c
c     Opens input, output and restart files
c
c     title  --> example title
c     rest   --> logical variable: .true. if problem is restarted,
c                                 .false. if problem started from scratch.
c
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      logical rest
      character*80 name
      character*80 title, outfile
      character*1 ans,ans_MAT
      data ans /' '/
c
      rest=.true.  
c
c     Writes initial title
c
      write(6,100)
      write(6,101)
      read(5,'(a1)') ans 
c
c     Reads in the input file name
c
      if(ans.eq.'y') then
 10      write(6,102)
         read(5,'(a)') name
         open(11,file=name,status='old',form='formatted',err=10)
         read(11,'(a)',err=10) title
         rest=.false. 
      endif
c
c     Opens the output file
c
 20   write(6,103)
      read(5,'(a)') outfile
c
      if(.not.rest) then
        open(12,file=outfile,status='unknown',form='formatted',err=20)
      else
         open(12,file=outfile,status='old',form='formatted',err=20)
c     &         , access='append')
c     status= 'append' was 'old'
      endif
c         
c     Temporary output file for load deflection graph plotting 
c
      open(8,file='flag.out',status='unknown',form='formatted')
c
c     Tempory ouptput file for convergence and arclength output 
c
         open(9,file='flag_info.out',status='unknown',form='formatted')
c
c     Opens the restart file
c
 30   write(6,104)
      read(5,'(a)') name
      open(13,file=name,status='unknown',form='unformatted'
     &       ,err=30)
c
c-----Ask for the MATLAB files are to be written out or not...?!
c
      ans_MAT = 'n'
      write(6,106)
      read(5,'(a)') ans_MAT
      return
c  
 100  format(//////,
     &      5x,'P R O G R A M    F L a g S H y P 2008v30',//,
     &      5x,'Finite element LArGe Strain HYperelasticity ',
     &      'Plasticity Program',//
     &      5x,'written by Javier Bonet and Richard D. Wood',//,
     &      5x,'Swansea University, Wales, U.K.',////)
 101  format(' Is the problem starting from scratch (y/n) ?: ',$)
 111  format(' Is the problem an arclength restart  (y/n) ?: ',$) 
 102  format(' Enter the data    file name: ',$)
 103  format(' Enter the results file name: ',$)
 104  format(' Enter the restart file name: ',$) 
 106  format(/' Do you want the MATLAB files to be written (y/n) ?: ',$) 
      end
c    
c
c-----------------------------------------------------------------------
      subroutine elinfo(mnode,mgaus,ndime,nnode,ngaus,nnodb,ngaub,
     &                  eledb,elbdb,eltyp,nstrs,nstat) 
c-----------------------------------------------------------------------
c
c
c     Obtains element information
c
c     mnode   -->  maximum number of nodes per element
c     mgaus   -->  maximum number of gauss points per element
c     nnode   -->  number of nodes per element
c     ngaus   -->  number of gauss points per element
c     ndime   -->  number of dimensions for the given element
c     nnodb   -->  number of nodes per boundary element
c     ngaub   -->  number of gauss points per boundary element
c     eledb   -->  element data matrix of dimensions (ndime+1,nnode+1,ngaus):
c
c               |  N1, N2,.., Nnnode,  wgt |
c               |                          |
c               | dN1 dN2     dNnnode      |
c               | ---,---,...,-------, xi  |
c               | dxi dxi       dxi        |  X number of Gauss points
c               |                          |
c               | dN1 dN2     dNnnode      |
c               | ---,---,...,-------, eta |
c               | det det       det        |
c
c     elbdb   -->   boundary elements data, format as above
c     eltyp   -->   element type
c     nstrs  -->  stress array dimension
c     nstat  -->  state variable array dimension  
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension elbdb(3,mnode+1,mgaus),eledb(4,mnode+1,mgaus)
      character*10 eltyp
c
c     First reads the element type then finds element information
c
      read(11,'(a10)',err=10) eltyp 
c     
c     Three noded linear triangle
c
      if(eltyp(1:5).eq.'tria3') then
         ndime=2
         nnode=3
         ngaus=1
         nnodb=2
         ngaub=1
         call tria3db(eledb)
         call lin2db(elbdb) 
c
c     Six noded quadratic triangle
c
      else if(eltyp(1:5).eq.'tria6') then
         ndime=2
         nnode=6
         ngaus=3
         nnodb=3
         ngaub=2
         call tria6db(eledb)
         call qua3db(elbdb) 
c
c     Four noded bi-linear quadrilateral
c
      else if(eltyp(1:5).eq.'quad4') then
         ndime=2
         nnode=4
         ngaus=4
         nnodb=2
         ngaub=1
         call quad4db(eledb)
         call lin2db(elbdb)
c
c     Four noded linear tetrahedron
c
      else if (eltyp(1:5).eq.'tetr4') then
         ndime=3
         nnode=4
         ngaus=1
         nnodb=3
         ngaub=1
         call tetr4db(eledb)
         call tria3db(elbdb) 
c
c     Ten noded quadratic tetrahedron
c
      else if (eltyp(1:6).eq.'tetr10') then
         ndime=3
         nnode=10
         ngaus=5
         nnodb=6
         ngaub=3
         call tetr10db(eledb)
         call tria6db(elbdb) 
c
c     Tri-linear brick element
c
      else if(eltyp(1:5).eq.'hexa8') then
         ndime=3
         nnode=8
         ngaus=8
         nnodb=4
         ngaub=4
         call hexa8db(eledb)
         call quad4db(elbdb)
c
c     Two noded truss element
c
      else if(eltyp(1:6).eq.'truss2') then
         ndime=3
         nnode=2
         ngaus=1
         nnodb=2
         ngaub=1
c     last 2 statements dummies, not needed for explicit truss formulation
c     no calls to element setup routines
c
c     No more elements implemented yet
c
      else
         write(6,'(a)') ' Unknown element type'
         stop
      endif 
c     
c     set up stress dimension and state variable dimension 
c
      nstrs=4
      nstat=4
      if(ndime.eq.3) then
        nstrs=6
        nstat=7
      endif
c     see subroutine trusstk for why nstrs=3 and not =1
      if(eltyp(1:6).eq.'truss2') then
        nstrs=3
        nstat=2
      endif
c
c     Checks that the maximum dimensions are OK
c
      if(ngaus.gt.mgaus) then
         write(6,100) ngaus
         stop
      else if(nnode.gt.mnode) then
         write(6,101) nnode
         stop
      endif           
      return
c
 10   write(6,'(a)') ' Error reading element type'
      stop
 100  format(' problem dimensions exceed maximum, set mgaus to:',i10)
 101  format(' problem dimensions exceed maximum, set mnode to:',i10)
      end
c
c-----------------------------------------------------------------------
      subroutine lin2db(eledb)
c-----------------------------------------------------------------------
c
c     Two noded linear element
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension eledb(2,3,1)
c
      eledb(1,1,1)=0.5
      eledb(2,1,1)=-0.5
      eledb(1,2,1)=0.5
      eledb(2,2,1)=0.5
      eledb(1,3,1)=2.
      eledb(2,3,1)=0.
      return
      end
c
c-----------------------------------------------------------------------
      subroutine qua3db(eledb)
c-----------------------------------------------------------------------
c
c     Three noded quadratic element
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension eledb(2,4,2),gauss(2)
      data gauss /-0.577350269189626,0.577350269189626/
c
      shap1(xi)=xi*(xi-1.)/2.
      shap2(xi)=1.-xi*xi
      shap3(xi)=xi*(xi+1)/2.
      dshp1(xi)=xi-0.5
      dshp2(xi)=-2.*xi
      dshp3(xi)=xi+0.5      
c
      do ig=1,2
         xi=gauss(ig)
         eledb(1,1,ig)=shap1(xi)
         eledb(2,1,ig)=dshp1(xi)
         eledb(1,2,ig)=shap2(xi)
         eledb(2,2,ig)=dshp2(xi)
         eledb(1,3,ig)=shap3(xi)
         eledb(2,3,ig)=dshp3(xi)
         eledb(1,4,ig)=1.
         eledb(2,4,ig)=xi
      enddo      
      return
      end
c
c-----------------------------------------------------------------------
      subroutine tria3db(eledb)
c-----------------------------------------------------------------------
c
c     Three noded linear triangle
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension eledb(3,4,1)
c
c     Gauss point and wiegth
c
      eledb(1,4,1)=1./2.
      eledb(2,4,1)=1./3.
      eledb(3,4,1)=1./3.
c
c     shape function and derivatives at gauss point
c                                                  
      eledb(1,1,1)= 1./3.
      eledb(2,1,1)=-1.
      eledb(3,1,1)=-1.
      eledb(1,2,1)= 1./3.
      eledb(2,2,1)= 1.
      eledb(3,2,1)= 0.
      eledb(1,3,1)= 1./3.
      eledb(2,3,1)= 0.
      eledb(3,3,1)= 1.
      return
      end
c
c-----------------------------------------------------------------------
      subroutine tria6db(eledb)
c-----------------------------------------------------------------------
c
c     Six noded linear triangle with midside integration
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension eledb(3,7,3),gauss(2,3)
      data (gauss(i,1),i=1,2) /0.5,0.0/
      data (gauss(i,2),i=1,2) /0.5,0.5/
      data (gauss(i,3),i=1,2) /0.0,0.5/ 
c
c     Shape functions and derivatives
c
      shap1(xi,et)=(xi+et-1.)*(2.*xi+2.*et-1.)
      shap2(xi,et)=4.*xi*(1.-xi-et)
      shap3(xi,et)=xi*(2.*xi-1.)
      shap4(xi,et)=4.*xi*et
      shap5(xi,et)=et*(2.*et-1.)
      shap6(xi,et)=4.*et*(1.-xi-et)
      dsh1x(xi,et)=4.*xi+4.*et-3.
      dsh2x(xi,et)=4.-8.*xi-4.*et
      dsh3x(xi,et)=4.*xi-1.
      dsh4x(xi,et)=4.*et
      dsh5x(xi,et)=0.
      dsh6x(xi,et)=-4.*et
      dsh1e(xi,et)=4.*xi+4.*et-3.
      dsh2e(xi,et)=-4.*xi
      dsh3e(xi,et)=0.
      dsh4e(xi,et)=4.*xi
      dsh5e(xi,et)=4.*et-1.
      dsh6e(xi,et)=4.-4.*xi-8.*et
c
c     Constructs the data base. First Gauss point position and weight
c                               
      do ig=1,3
         eledb(1,7,ig)=1./6.
         xi=gauss(1,ig)
         et=gauss(2,ig)
         eledb(2,7,ig)=xi
         eledb(3,7,ig)=et
c
c     Shape functions and derivatives
c
         eledb(1,1,ig)=shap1(xi,et)
         eledb(2,1,ig)=dsh1x(xi,et)
         eledb(3,1,ig)=dsh1e(xi,et)
         eledb(1,2,ig)=shap2(xi,et)
         eledb(2,2,ig)=dsh2x(xi,et)
         eledb(3,2,ig)=dsh2e(xi,et)
         eledb(1,3,ig)=shap3(xi,et)
         eledb(2,3,ig)=dsh3x(xi,et)
         eledb(3,3,ig)=dsh3e(xi,et)
         eledb(1,4,ig)=shap4(xi,et)
         eledb(2,4,ig)=dsh4x(xi,et)
         eledb(3,4,ig)=dsh4e(xi,et)
         eledb(1,5,ig)=shap5(xi,et)
         eledb(2,5,ig)=dsh5x(xi,et)
         eledb(3,5,ig)=dsh5e(xi,et)
         eledb(1,6,ig)=shap6(xi,et)
         eledb(2,6,ig)=dsh6x(xi,et)
         eledb(3,6,ig)=dsh6e(xi,et)
      enddo
      return
      end
c      
c-----------------------------------------------------------------------
      subroutine tetr4db(eledb)
c-----------------------------------------------------------------------
c
c     Four noded linear tetrahedron
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension eledb(4,5,1)
c
c     Gauss point and wiegth
c
      eledb(1,5,1)=1./6.
      eledb(2,5,1)=1./4.
      eledb(3,5,1)=1./4.
      eledb(4,5,1)=1./4.
c
c     shape function and derivatives at gauss point
c                                                  
      eledb(1,1,1)= 1./4.
      eledb(2,1,1)=-1.
      eledb(3,1,1)=-1.
      eledb(4,1,1)=-1.
      eledb(1,2,1)= 1./4.
      eledb(2,2,1)= 1.
      eledb(3,2,1)= 0.
      eledb(4,2,1)= 0.
      eledb(1,3,1)= 1./4.
      eledb(2,3,1)= 0.
      eledb(3,3,1)= 1.
      eledb(4,3,1)= 0.
      eledb(1,4,1)= 1./4.
      eledb(2,4,1)= 0.
      eledb(3,4,1)= 0.
      eledb(4,4,1)= 1.
      return
      end
c
c-----------------------------------------------------------------------
      subroutine tetr10db(eledb)
c-----------------------------------------------------------------------
c
c     Ten noded quadratic tetrahedron
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z) 
      parameter (sixth=0.166666666666667)
      dimension eledb(4,11,5),gauss(3,5)
c
c     Gauss point positions
c
      data (gauss(i,1),i=1,3) /0.25,0.25,0.25/
      data (gauss(i,2),i=1,3) /sixth,sixth,sixth/
      data (gauss(i,3),i=1,3) /0.5,sixth,sixth/
      data (gauss(i,4),i=1,3) /sixth,0.5,sixth/
      data (gauss(i,5),i=1,3) /sixth,sixth,0.5/
c
c     Shape functions and derivatives
c
      shap1(xi,et,ze)=(1.-2.*xi-2.*et-2.*ze)*(1.-xi-et-ze)
      shap2(xi,et,ze)=xi*(2.*xi-1.)
      shap3(xi,et,ze)=et*(2.*et-1.)
      shap4(xi,et,ze)=ze*(2.*ze-1.)
      shap5(xi,et,ze)=4.*xi*(1.-xi-et-ze)
      shap6(xi,et,ze)=4.*xi*et
      shap7(xi,et,ze)=4.*et*(1.-xi-et-ze)
      shap8(xi,et,ze)=4.*ze*(1.-xi-et-ze)
      shap9(xi,et,ze)=4.*xi*ze
      shap0(xi,et,ze)=4.*ze*et
c
      dsh1x(xi,et,ze)= 4.*(xi+et+ze)-3.
      dsh2x(xi,et,ze)= 4.*xi-1.
      dsh3x(xi,et,ze)= 0.
      dsh4x(xi,et,ze)= 0.
      dsh5x(xi,et,ze)= 4.*(1.-2.*xi-et-ze)
      dsh6x(xi,et,ze)= 4.*et
      dsh7x(xi,et,ze)=-4.*et
      dsh8x(xi,et,ze)=-4.*ze
      dsh9x(xi,et,ze)= 4.*ze
      dsh0x(xi,et,ze)= 0.
c      
      dsh1e(xi,et,ze)= 4.*(xi+et+ze)-3.
      dsh2e(xi,et,ze)= 0.
      dsh3e(xi,et,ze)= 4.*et-1.
      dsh4e(xi,et,ze)= 0.
      dsh5e(xi,et,ze)=-4.*xi
      dsh6e(xi,et,ze)= 4.*xi
      dsh7e(xi,et,ze)= 4.*(1.-xi-2.*et-ze)
      dsh8e(xi,et,ze)=-4.*ze
      dsh9e(xi,et,ze)= 0.
      dsh0e(xi,et,ze)= 4.*ze
c      
      dsh1z(xi,et,ze)= 4.*(xi+et+ze)-3.
      dsh2z(xi,et,ze)= 0.
      dsh3z(xi,et,ze)= 0.
      dsh4z(xi,et,ze)= 4.*ze-1.
      dsh5z(xi,et,ze)=-4.*xi
      dsh6z(xi,et,ze)= 0.
      dsh7z(xi,et,ze)=-4.*et
      dsh8z(xi,et,ze)= 4.*(1.-xi-et-2.*ze)
      dsh9z(xi,et,ze)= 4.*xi
      dsh0z(xi,et,ze)= 4.*et
c
c     Constructs the data base. First Gauss point position and weight
c                               
      do ig=1,5
         if(ig.eq.1) then
            eledb(1,11,ig)=-0.1333333333333333
         else
            eledb(1,11,ig)=0.075
         endif
         xi=gauss(1,ig)
         et=gauss(2,ig)
         ze=gauss(3,ig)         
         eledb(2,11,ig)=xi
         eledb(3,11,ig)=et
         eledb(4,11,ig)=ze
c
c     Shape functions and derivatives
c
         eledb(1,1,ig)=shap1(xi,et,ze)
         eledb(2,1,ig)=dsh1x(xi,et,ze)
         eledb(3,1,ig)=dsh1e(xi,et,ze)
         eledb(4,1,ig)=dsh1z(xi,et,ze)         
         eledb(1,2,ig)=shap2(xi,et,ze)
         eledb(2,2,ig)=dsh2x(xi,et,ze)
         eledb(3,2,ig)=dsh2e(xi,et,ze)
         eledb(4,2,ig)=dsh2z(xi,et,ze)         
         eledb(1,3,ig)=shap3(xi,et,ze)
         eledb(2,3,ig)=dsh3x(xi,et,ze)
         eledb(3,3,ig)=dsh3e(xi,et,ze)
         eledb(4,3,ig)=dsh3z(xi,et,ze)         
         eledb(1,4,ig)=shap4(xi,et,ze)
         eledb(2,4,ig)=dsh4x(xi,et,ze)
         eledb(3,4,ig)=dsh4e(xi,et,ze)
         eledb(4,4,ig)=dsh4z(xi,et,ze)         
         eledb(1,5,ig)=shap5(xi,et,ze)
         eledb(2,5,ig)=dsh5x(xi,et,ze)
         eledb(3,5,ig)=dsh5e(xi,et,ze)
         eledb(4,5,ig)=dsh5z(xi,et,ze)         
         eledb(1,6,ig)=shap6(xi,et,ze)
         eledb(2,6,ig)=dsh6x(xi,et,ze)
         eledb(3,6,ig)=dsh6e(xi,et,ze)
         eledb(4,6,ig)=dsh6z(xi,et,ze)         
         eledb(1,7,ig)=shap7(xi,et,ze)
         eledb(2,7,ig)=dsh7x(xi,et,ze)
         eledb(3,7,ig)=dsh7e(xi,et,ze)
         eledb(4,7,ig)=dsh7z(xi,et,ze)         
         eledb(1,8,ig)=shap8(xi,et,ze)
         eledb(2,8,ig)=dsh8x(xi,et,ze)
         eledb(3,8,ig)=dsh8e(xi,et,ze)
         eledb(4,8,ig)=dsh8z(xi,et,ze)         
         eledb(1,9,ig)=shap9(xi,et,ze)
         eledb(2,9,ig)=dsh9x(xi,et,ze)
         eledb(3,9,ig)=dsh9e(xi,et,ze)
         eledb(4,9,ig)=dsh9z(xi,et,ze)         
         eledb(1,10,ig)=shap0(xi,et,ze)
         eledb(2,10,ig)=dsh0x(xi,et,ze)
         eledb(3,10,ig)=dsh0e(xi,et,ze)
         eledb(4,10,ig)=dsh0z(xi,et,ze)         
      enddo
      return
      end      
c
c-----------------------------------------------------------------------
      subroutine quad4db(eledb)
c-----------------------------------------------------------------------
c
c     Four noded quadrilateral definintion
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      parameter (gauss=0.577350269189626)
      dimension eledb(3,5,4),node(2,4)
c
c     Positions of the nodes (and Gauss points if multiplied by 0.57735...) 
c     in the parametric plane
c
      data (node(i,1),i=1,2) /-1,-1/
      data (node(i,2),i=1,2) / 1,-1/
      data (node(i,3),i=1,2) / 1, 1/
      data (node(i,4),i=1,2) /-1, 1/
c
c     shape functions and derivatives
c
      shap(xi,et,in)=(1.+node(1,in)*xi)*(1.+node(2,in)*et)/4.
      dshx(xi,et,in)=node(1,in)*(1.+node(2,in)*et)/4.
      dshe(xi,et,in)=node(2,in)*(1.+node(1,in)*xi)/4.
c
c     constructs the data base. first positions of Gauss points and weights
c
      do ig=1,4
         xi=float(node(1,ig))*gauss
         et=float(node(2,ig))*gauss
         eledb(1,5,ig)=1.
         eledb(2,5,ig)=xi            
         eledb(3,5,ig)=et
c
c     Shape functions and derivatives
c
         do in=1,4
            eledb(1,in,ig)=shap(xi,et,in)
            eledb(2,in,ig)=dshx(xi,et,in)
            eledb(3,in,ig)=dshe(xi,et,in)
         enddo
      enddo
      return
      end
c
c-----------------------------------------------------------------------
      subroutine hexa8db(eledb)
c-----------------------------------------------------------------------
c
c     Eight noded hexahedron definintion
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      parameter (gauss=0.577350269189626)
      dimension eledb(4,9,8),node(3,8)
c
c     Positions of the nodes (and Gauss points if multiplied by 0.57735...) 
c     in the parametric plane
c
      data (node(i,1),i=1,3) /-1,-1,-1/
      data (node(i,2),i=1,3) / 1,-1,-1/
      data (node(i,3),i=1,3) / 1, 1,-1/
      data (node(i,4),i=1,3) /-1, 1,-1/
      data (node(i,5),i=1,3) /-1,-1, 1/
      data (node(i,6),i=1,3) / 1,-1, 1/
      data (node(i,7),i=1,3) / 1, 1, 1/
      data (node(i,8),i=1,3) /-1, 1, 1/
c
c     shape functions and derivatives
c
      shap(xi,et,ze,in)=(1.+node(1,in)*xi)*(1.+node(2,in)*et)*
     &                  (1.+node(3,in)*ze)/8.
      dshx(xi,et,ze,in)=node(1,in)*(1.+node(2,in)*et)*
     &                             (1.+node(3,in)*ze)/8.
      dshe(xi,et,ze,in)=node(2,in)*(1.+node(1,in)*xi)*
     &                             (1.+node(3,in)*ze)/8.
      dshz(xi,et,ze,in)=node(3,in)*(1.+node(2,in)*et)*
     &                             (1.+node(1,in)*xi)/8.
c
c     constructs the data base. First positions of Gauss points and weights
c
      do ig=1,8
         eledb(1,9,ig)=1.
         xi=float(node(1,ig))*gauss
         et=float(node(2,ig))*gauss
         ze=float(node(3,ig))*gauss
         eledb(2,9,ig)=xi           
         eledb(3,9,ig)=et
         eledb(4,9,ig)=ze

c
c     Shape functions and derivatives
c
         do in=1,8
            eledb(1,in,ig)=shap(xi,et,ze,in)
            eledb(2,in,ig)=dshx(xi,et,ze,in)
            eledb(3,in,ig)=dshe(xi,et,ze,in)
            eledb(4,in,ig)=dshz(xi,et,ze,in)
         enddo
      enddo
      return
      end
c
c-----------------------------------------------------------------------
      subroutine innodes(mpoin,ndime,npoin,x,icode,ldgof)
c-----------------------------------------------------------------------
c
c     Reads initial nodal coordinates
c
c     mpoin    -->  maximum number of nodes
c     ndime    -->  number of dimensions
c     npoin    -->  number of points
c     x        -->  nodal coordinates
c     icode    -->  boundary codes:
c                      
c                    0: free
c                    1: x fixed
c                    2: y fixed
c                    3: x+y fixed 
c                    4: z fixed
c                    5: x+z fixed
c                    6: y+z fixed
c                    7: x+y+z fixed 
c
c     ldgof    -->  boundary code (1 or 0) for each degree of freedom 
c                   corresponding to each node. Later degree of freedom
c                   numbers for each node.
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension x(ndime,*),icode(*),ldgof(ndime,*)
c
c     First reads in the total number of nodes
c
      read(11,*,err=10) npoin
      if(npoin.gt.mpoin) then
         write(6,100) npoin
         stop
      endif
c 
c     Reads nodal coordinates and boundary codes
c
      do jp=1,npoin 
         read(11,*,err=10) ip,icode(ip),(x(id,ip),id=1,ndime)
      enddo
c
c     Initialises the degree of freedom array ldgof 
c
      do ip=1,npoin
         ic=icode(ip)
         do id=1,ndime
            ic0=ic
            ic=ic/2
            ldgof(id,ip)=ic0-ic*2
         enddo
      enddo
      return 
c
 10   write(6,'(a)') ' error reading nodal coordinates'
      stop
c
 100  format(' problem dimensions exceed maximum, set mpoin to:',i10)
      end
c
c-----------------------------------------------------------------------
      subroutine inelems(melem,nelem,nnode,lnods,matno,nmats) 
c-----------------------------------------------------------------------
c
c     Reads in the element connectivities
c
c     melem   --> maximum number of elements
c     nelem   --> number of elements
c     nnode   --> number of nodes per element
c     lnods   --> nodal conectivities of dimensions (nnode,nelem)
c     matno   --> material number of each element
c     nmats   --> number of materials
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension lnods(nnode,*),matno(*)
c
c     First reads the number of elements
c
      read(11,*,err=10) nelem
      if(nelem.gt.melem) then
         write(6,100) nelem
         stop
      endif
      nmats=0
c
c     Reads in element connectivities and material types
c
      do je=1,nelem
         read(11,*,err=10) ie,matno(ie),(lnods(in,ie),in=1,nnode)
         nmats=max(nmats,matno(ie))
      enddo
      return
c
 10   write(6,'(a)') ' Error reading element connectivities'
      stop
 100  format(' problem dimensions exceed maximum, set melem to:',i10)
      end
c      
c-----------------------------------------------------------------------
      subroutine nodecon(npoin,nelem,nnode,lnods,nconn)
c-----------------------------------------------------------------------
c
c     Determines the node to node connectivities and stores them
c     in nconn as a linked list
c
c     npoin  -->  number of mesh nodes
c     nelem  -->  number of elements
c     nnode  -->  number of nodes per element
c     lnods  -->  element nodal connectivities
c     nconn  -->  nodal connectivities as a linked list of
c                 dimensions (2,total number of node to node connexions):
c
c                 | number of nodes connected to node 1,.... |
c                 | position of next node conected to 1,.... |    
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension lnods(nnode,*),nconn(2,*)
c
c     Initialises the matrix nconn to zero and sets the first free position 
c     in nconn to npoin+1
c
      do ip=1,npoin
         nconn(1,ip)=0
         nconn(2,ip)=0
      enddo
      nfree=npoin+1
c
c     Loop over the elements to examine all nodal connexions
c                                                           
      do ie=1,nelem
         do in=1,nnode
            ip=lnods(in,ie)
            do jn=1,nnode
               jp=lnods(jn,ie)
               if(jp.ne.ip) then
c
c     Node jp is connected to node ip. Jumps along the linked list
c     until no more connections are found
c
                  naddr=nconn(2,ip)
                  nadd0=ip
                  do while(naddr.gt.0)
                     kp=nconn(1,naddr)
                     if(kp.eq.jp) goto 10
                     nadd0=naddr
                     naddr=nconn(2,nadd0)
                  enddo
c
c     Puts the new node jp as a connection to ip and creaes a new cell
c     in the link list at position nfree
c
                  nconn(2,nadd0)=nfree 
                  nconn(1,nfree)=jp
                  nconn(2,nfree)=0
                  nconn(1,ip)=nconn(1,ip)+1
                  nfree=nfree+1
 10            endif
            enddo
         enddo
      enddo
      return
      end                                              
c
c-----------------------------------------------------------------------
      subroutine degfrm(mdgof,npoin,ndime,nconn,ndgof,negdf,ldgof,ndque)
c-----------------------------------------------------------------------
c
c     Determines the profile solver information, in particular degrees
c     of freedom corresponding to each node.
c     The degree of freedom numbering is performed in such as way
c     that the profile size is reasonable.
c
c     mdgof -->  maximum number of degrees of freedom allowed
c     npoin -->  number of points
c     ndime -->  number of dimensions
c     nconn -->  node to node connectivity array
c     ndgof -->  number of degrees of freedom
c     negdf -->  number of fixed degrees of freedom
c     ldgof -->  degrees of freedom of each node, array of dimensions
c                (ndime,npoin)
c     ndque -->  circular queue, storing next nodes' degrees of freedom
c                to number
c
c-----------------------------------------------------------------------
c                                                                       
      implicit double precision (a-h,o-z)
      dimension nconn(2,*),ldgof(ndime,*),ndque(*)
c
c     Initialize the queue by puting node 1 in it.
c     numbn -->  number of nodes already dealt with
c 
      ndque(1)=1
      nconn(1,1)=0
      lqbeg=1
      lqend=1
      numbn=0
      ndgof=0
      negdf=0
c
c     Loops while there are points to be nmbered. If the queue is empty
c     finds the first node unnumbered.
c
      do while(numbn.lt.npoin)
         if(lqend.lt.lqbeg) then
            ip=2
            do while(nconn(1,ip).le.0)
               ip=ip+1
            enddo
c
c     Otherwise takes the first node in the queue and removes it from
c     the queue
c
         else
            lqb=1+mod(lqbeg-1,npoin)
            ip=ndque(lqb)
            lqbeg=lqbeg+1
         endif
         numbn=numbn+1
c
c     Adds nodes connected to ip to the queue
c
         naddr=nconn(2,ip)
         do while (naddr.gt.0)
            jp=nconn(1,naddr)
            naddr=nconn(2,naddr)
            if(nconn(1,jp).gt.0) then
               lqend=lqend+1
               ndque(lqend)=jp
               nconn(1,jp)=0
            endif
         enddo
c
c     Defines the degree of freedom numbers for node ip. If fixed sets
c     the corresponding position to 0. 
c
         do id=1,ndime
            if(ldgof(id,ip).eq.0) then 
               ndgof=ndgof+1
               ldgof(id,ip)=ndgof
            else
               negdf=negdf+1
               ldgof(id,ip)=-negdf
            endif
         enddo
      enddo
c
c     Checks that the total number of degrees of freedom is OK
c
      if(ndgof.gt.mdgof) then
         write(6,100) ndgof
         stop
      endif
c
      return
  100 format(' problem dimensions exceed maximum, set mdgof to:',i10)
      end
c
c-----------------------------------------------------------------------
      subroutine profile(mprof,ndgof,nelem,nnode,ndime,lnods,ldgof,
     &                   nprof,kprof)
c-----------------------------------------------------------------------
c
c     Determines the profile solver information, in particular profile
c     heights and then profile addresses.
c
c     mprof -->  maximum number of degrees of freedom allowed
c     nelem -->  number of elements
c     ndime -->  number of dimensions
c     nnode -->  number of nodes per element
c     ndgof -->  number of degrees of freedom
c     lnods -->  element connectivities
c     ldgof -->  degrees of freedom of each node, array of dimensions
c                (ndime,npoin) 
c     nprof -->  number of entries in the out of diagonal part of K
c     kprof -->  first height of each profile column, then address in
c                stifp of each column.
c
c-----------------------------------------------------------------------
c                                                                       
      implicit double precision (a-h,o-z)
      dimension ldgof(ndime,*),kprof(*),lnods(nnode,*)
c
c     Initialise  kprof to 0
c
      do ig=1,ndgof
         kprof(ig)=0
      enddo
c
c     Loops over each element and first finds the lowest degree of freedom
c     in that element (lg) 
c
      do ie=1,nelem
c!c         lg=5**5
         lg = ndgof
         do in=1,nnode
            ip=lnods(in,ie)
            do id=1,ndime
               ig=ldgof(id,ip)
               if(ig.gt.0) lg=min(lg,ig)
            enddo
         enddo
c
c     Then finds the difference between other degrees of freedom in the 
c     element and lg.
c
         do in=1,nnode
            ip=lnods(in,ie)
            do id=1,ndime
               ig=ldgof(id,ip)
               if(ig.gt.0) kprof(ig)=max(kprof(ig),ig-lg)
            enddo
         enddo
      enddo
c
c     Transforms the height information into addresses of each column in 
c     stifp, by simply accumulating the heights of each column. Also finds
c     the total nmber of spaces need to store stifp.
c
      kprof(1)=0
      do ig=2,ndgof
         kprof(ig)=kprof(ig)+kprof(ig-1)
      enddo
      nprof=kprof(ndgof)   
c
c     Checks that there is enough storage alocatted to stifp.
c
      if(nprof.gt.mprof) then
         write(6,100) nprof
         stop
      endif
      return 
c
  100 format(' problem dimensions exceed maximum, set mprof to:',i10)
      end
c
c-----------------------------------------------------------------------
      subroutine matprop(ndime,nmats,matyp,props,eltyp)
c-----------------------------------------------------------------------
c
c     Reads in the material type and material properties. Also
c     re-arranges the properties to save time later on
c
c     ndime --> number of dimensions
c     matyp --> material type
c     props --> vector of properties. The first is always the initial
c               density, the rest depend on the material type as:
c
c    |----------|--------|--------|--------|--------|--------|--------|
c    | material |props(1)|props(2)|props(3)|props(4)|props(5)|props(6)|
c    |==========|========|========|========|========|========|========|
c    |     1    |  rho   |   mu   | lambda |   -    |   -    |   -    |
c    |----------|--------|--------|--------|--------|--------|--------|
c    |     2    |  rho   |   E    |upsilon |  area  |ystress | Hparam |
c    |----------|--------|--------|--------|--------|--------|--------|
c    |     3    |  rho   |   mu   | lambda |   -    |   -    |   -    |
c    |----------|--------|--------|--------|--------|--------|--------|
c    |     4    |  rho   |   mu   | lambda | thick. |   -    |   -    |
c    |----------|--------|--------|--------|--------|--------|--------|
c    |     5    |  rho   |   mu   | -2mu/3 | kappa  |   -    |   -    |
c    |----------|--------|--------|--------|--------|--------|--------|
c    |     6    |  rho   |   mu   |   2mu  | thick. |   -    |   -    |
c    |----------|--------|--------|--------|--------|--------|--------|
c    |     7    |  rho   |   mu   | -2mu/3 | kappa  |   -    |   -    |
c    |----------|--------|--------|--------|--------|--------|--------|
c    |     8    |  rho   |   mu   |   2mu  | thick. |   -    |   -    |
c    |----------|--------|--------|--------|--------|--------|--------|
c    |    17    |  rho   |   mu   | lambda | kappa  |ystress | Hparam |
c    |----------|--------|--------|--------|--------|--------|--------|
c
c     Material types:
c
c        1 --> plane strain (or 3d) compressible neo-Hookean
c        2 --> one dimensional stretched based hyperelastic 
c        3 --> plane strain (or 3d) hyperelastic in principal directions
c        4 --> plane stress hyperelastic in principal directions
c        5 --> plane strain (or 3d) nearly incompressible neo-Hookean
c        6 --> plane stress incompressible neo-Hookean
c        7 --> plane strain (or 3d) nearly incompressible in principal 
c              directions
c        8 --> plane stress incompressible in principal directions 
c       17 --> plane strain (or 3d) nearly incompressible hyperelastic
c              plastic in principal directions
c        
c-----------------------------------------------------------------------
c                             
      implicit double precision (a-h,o-z)
      character*10 eltyp 
      dimension props(8,*),matyp(*)
c
c     First makes sure that the number of materials coincides with the
c     number obtained from element information
c
      read(11,*,err=10) nmat2
      if(nmat2.ne.nmats) go to 10
c
c     Loops over all the material types
c
      do jm=1,nmats
         read(11,*,err=10) im,matyp(im)
c
c     Check that the material is implemented and re-arranges parameters
c
         if(matyp(im).eq.1) then
            read(11,*,err=10) props(1,im),props(2,im),props(3,im)
         else if(matyp(im).eq.2) then
            read(11,*,err=10) props(1,im),props(2,im),
     &                        props(3,im),props(4,im),props(5,im),
     &                        props(6,im)

         else if(matyp(im).eq.3) then
            read(11,*,err=10) props(1,im),props(2,im),props(3,im)
c
c     For plane stress material obtains the effective Lambda coefficient
c     and the parameter gamma (see equation 5.68) 
c
         else if(matyp(im).eq.4) then
            read(11,*,err=10) (props(i,im),i=1,4)
            xmu=props(2,im)
            xla=props(3,im)
            gam=2.*xmu/(xla+2.*xmu)
            props(5,im)=gam
            props(3,im)=gam*xla
            if(props(4,im).eq.0.0) props(4,im)=1.
c
c     Incompressible materials. sets lambda equal to minus two thirds of
c     mu for the evaluation of the initial stiffness matrix.
c
         else if(matyp(im).eq.5) then
            read(11,*,err=10) props(1,im),props(2,im),props(4,im)
            props(3,im)=-2.*props(2,im)/3.
         else if(matyp(im).eq.7) then
            read(11,*,err=10) props(1,im),props(2,im),props(4,im)
            props(3,im)=-2.*props(2,im)/3.
c
c     Plane stress incompressibility is enforced exactly.
c
         else if(matyp(im).eq.6) then
            read(11,*,err=10) props(1,im),props(2,im),props(4,im)
            props(3,im)=2.*props(2,im)
            if(props(4,im).eq.0.0) props(4,im)=1.
         else if(matyp(im).eq.8) then
            read(11,*,err=10) props(1,im),props(2,im),props(4,im)
            props(3,im)=2.*props(2,im)
            if(props(4,im).eq.0.0) props(4,im)=1.
c            
c        elasto-plastic material
c            
         else if(matyp(im).eq.17) then
            read(11,*,err=10) props(1,im),props(2,im),props(3,im),
     &                        props(5,im),props(6,im)
c     
c        Bulk modulus: kappa=lambda+(2/3)*mu  Eqn(6.102b)
c    
            props(4,im)=props(3,im)+2.0*props(2,im)/3.0
            props(3,im)=-2.0*props(2,im)/3.0
         else
            write(6,101) matyp(im)
            stop
         end if
c
c     Checks that plane stress materials are used with ndime=2
c
         if(eltyp(1:6).ne.'truss2') then
            imt=matyp(im)/2
            imt=2*imt
            if((imt.eq.matyp(im)).and.(ndime.ne.2)) then
               write(6,102)
               stop
            endif 
          else
            if(matyp(im).ne.2)then
               write(6,102)
               stop
            endif  
          endif
      enddo
      return
c
 10   write(6,'(a)') ' error reading material properties'
      stop
c
  101 format(' Material type not implemented: ',i3)
  102 format(' Wrong material for number of dimensions')
      end
c
c-----------------------------------------------------------------------
      subroutine inloads(ndime,npoin,ndgof,negdf,nnodb,mbpel,ldgof,
     &                   eload,pdisp,gravt,nprs,nbpel,lbnod,press)
c-----------------------------------------------------------------------
c
c     Reads in loads and prescribed positions
c
c     ndime --> number of dimensions
c     npoin --> number of points
c     ndgof --> number of degrees of freedom 
c     negdf --> number of fixed degrees of freedom
c     nnodb --> number of nodes per boundary element
c     mbpel --> maximum number of boundary pressure elements
c     ldgof --> array containing the degrees of freedom of each node or
c               0 for fixed nodes. If the coordinate of these fixed
c               nodes is to be prescribed, the number stored will be 
c               -(the prescribed condition number)
c     eload --> external load on each degree of freedom
c     pdisp --> prescribed positions of fixed nodes
c     gravt --> gravity acceleration vector
c     npsr  --> number of prescribed displacements 
c     nbpel --> number of boundary pressure elements
c     lbnod --> pressure elements connectivity matrix
c     press --> applied pressures
c     
c-----------------------------------------------------------------------
c     
      implicit double precision (a-h,o-z)
      dimension ldgof(ndime,*),eload(*),pdisp(*),gravt(ndime),force(3),
     &          press(*),lbnod(nnodb,*)          
c
c     Reads the number of ponts loads, prescribed displacements and
c     gravity vector
c
      read(11,*,err=10) nplds,nprs,nbpel,gravt
c
c     Initialises the force vector and prescribed displacements
c
      do ig=1,ndgof
         eload(ig)=0.0
      enddo
      do ig=1,negdf
         pdisp(ig)=0.0
      enddo
c
c     Reads point loads and allocates them accordingly
c                                                     
      do il=1,nplds
         read(11,*,err=10) ip,(force(id),id=1,ndime)
         if(ip.gt.npoin) goto 10
         do id=1,ndime
            ig=ldgof(id,ip)
            if(ig.gt.0) eload(ig)=force(id)
         enddo
      enddo
c
c     Reads in prescribed displacements. This must applied to only
c     fixed degrees of freedom 
c                                       
      do i=1,nprs
         read(11,*,err=10) ip,id,presc
         if(ip.gt.npoin) goto 10
         il=ldgof(id,ip)
         if(il.gt.0) goto 10
         pdisp(-il)=presc
      enddo
c
c     Reads in pressure elements
c
      if(nbpel.eq.0) return
      if(nbpel.gt.mbpel) go to 10
      do ie=1,nbpel
         read(11,*,err=10) je,(lbnod(i,je),i=1,nnodb),press(je)
      enddo
      return
c
 10   write(6,'(a)') ' error reading nodal forces'
      stop
      end 
c
c-----------------------------------------------------------------------
      subroutine incontr(nincr,xlmax,dlamb,miter,cnorm,searc,arcln,lun,
     &                   incout,itarget,farcl,nwant,iwant,ndime,npoin)
c-----------------------------------------------------------------------
c
c     Reads in parameters to control the solution process
c
c     nincr --> number of load increments
c     xlmax --> maximum load parameter
c     dlamb --> load parameter increment  
c     miter --> maximum number of iterations per increment
c     cnorm --> convergence norm
c     searc --> line search parameter (=0.0 means no line search)
c     arcln --> arc-length parameter (=0.0 means no arc length)
c     lun   --> logical unit from which the above are read
c     incout -> increment steps for output
c     itarget-> target number of iterations/increment
c     farcl --> true if fixed arcln
c     nwant --> output node
c     iwant --> output degree of freedom
c
c     Note that arc length and line search methods canot be used together
c      
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z) 
      logical farcl
c    
      farcl=.false.
      if(lun.eq.5) write(6,100)
      read(lun,*,err=10) nincr,xlmax,dlamb,miter,cnorm,searc,arcln,
     &                   incout,itarget,nwant,iwant
      write(6,200) nincr,xlmax,dlamb,miter,cnorm,searc,arcln, 
     &            incout,itarget,nwant,iwant      
c
c-----Check the selected node and D.O.F 
c
      if((iwant.lt.0.or.iwant.gt.ndime).or.
     &   (nwant.lt.0.or.nwant.gt.npoin)) then
         write(6,*) 'Error..!! in data file (control parameters line)'
         write(6,*) 'Check the selected node and the associated D.O.F'
         stop
      endif
c
      if(searc*abs(arcln).ne.0.0) goto 10
      if(searc.eq.0.0) searc=1.e5
      if(arcln.lt.1.0e-20) then
        farcl=.true.
        arcln=abs(arcln)
      endif
      return
c 
 10   write(6,'(a)') ' error reading solution control parameters'
      stop
 100  format(' Enter:'/' Total no. off increments'/
     &       ' max. load parameter'/
     &       ' load parameter increment'/' max. No. of iterations'/ 
     &       ' convergence norm'/' line search'/' arc length values'/
     &       ' incremental output step'/' target no. of iterations'/
     &       ' output node'/' output degree of freedom'/) 
 200  format(/' Total no. off increments  ',i20/
     &      ' max. load parameter       ',f20.5/
     &      ' load parameter increment  ',f20.5/
     &      ' max. No. of iterations    ',i20/ 
     &      ' convergence norm          ',e20.6/
     &      ' line search               ',f20.5/
     &      ' arc length values         ',f20.5/
     &      ' incremental output step   ',i20/
     &      ' target no. of iterations  ',i20/
     &      ' output node               ',i20/
     &      ' output degree of freedom  ',i20/)          
      end 
c
c-----------------------------------------------------------------------
      subroutine initno(ndime,npoin,ndgof,nprof,x,x0,stifd,stifp,resid,
     &                  react,xincr)
c-----------------------------------------------------------------------
c
c     Initializes nodal data such as initial coordinates, stiffness
c     matrix and residual forces
c
c     ndime  -->  number of dimensions
c     npoin  -->  number of points
c     ndgof  -->  number of degrees of freedom
c     nprof  -->  number of profile entries
c     x      -->  nodal coordinates
c     x0     -->  initial nodal coordinates
c     stifd  -->  diagonal of K
c     stifp  -->  profile part of K 
c     resid  -->  residual forces
c     xincr  -->  incremental displacement
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension x(ndime,*),x0(ndime,*),stifd(*),stifp(*),resid(*),
     &          xincr(*),react(*)
c
c     initialises the stiffness matrix to zero
c
      do ig=1,ndgof
         stifd(ig)=0.d0
         resid(ig)=0.d0
         react(ig)=0.d0
         xincr(ig)=0.d0
      enddo
      do ip=1,nprof
         stifp(ip)=0.d0
      enddo
c
c     copies the nodal coordinates to the initial nodal coordinates
c
      do ip=1,npoin
         do id=1,ndime
            x0(id,ip)=x(id,ip)
         enddo
      enddo
      return
      end
c
c-----------------------------------------------------------------------
      subroutine initel(ndime,nnode,ngaus,nelem,gravt,x,eledb,
     &                lnods,matno,matyp,props,ldgof,eload,kprof,stifd,
     &                stifp,vinc,elecd,elacd,vol0,el0,eltyp)
c-----------------------------------------------------------------------
c
c     Initializes element data such as initial stiffness matrix, 
c     element loads,state variables,...
c
c     ndime  -->  number of dimensions
c     nnode  -->  number of nodes
c     ngaus  -->  number of Gauss points
c     nelem  -->  gravity vector
c     gravt  -->  gravity vector
c     x      -->  nodal coordinates
c     eledb  -->  element data base
c     lnods  -->  element connectivities
c     matno  -->  materal number
c     matyp  -->  material type
c     props  -->  material properties
c     ldgof  -->  degree of freedom number
c     eload  -->  nodal point and body forces
c     kprof  -->  profile addresses
c     stifd  -->  diagonal of K
c     stifp  -->  profile part of K
c     vinc   -->  jacobian at each gauss point
c     elecd  -->  element Cartesian derivatives at each Gauss point
c     elacd  -->  element average Cartesian derivatives
c     vol0   -->  initial element volume
c     el0    -->  initial element length for truss member
c     eltyp  -->  element type name
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      character*10 eltyp
      dimension gravt(ndime),lnods(nnode,*),props(8,*),ldgof(ndime,*),
     &          eload(*),kprof(*),stifd(*),stifp(*),x(ndime,*),vol0(*),
     &          eledb(ndime+1,nnode+1,ngaus),vinc(*),elacd(ndime,*),
     &          ctens(3,3,3,3),matno(*),matyp(*),elecd(ndime,nnode,*),
     &          el0(*)

c
c     Loops over all the elements. First finds the Cartesian derivatives 
c     of the shape function for each Gauss point
c
c     Zero total volume
c
      totv=0.d0
c    
c                
      if(eltyp(1:6).eq.'truss2') then
         call truss_initel(ndime,nnode,nelem,gravt,x,lnods,
     &                  matno,props,ldgof,eload,kprof,stifd,stifp,
     &                  totv,vol0,el0)
      else
        do ie=1,nelem
           vol0(ie)=0.0
           im=matno(ie)
           mat=matyp(im)
           call gradsh(ie,ndime,nnode,ngaus,eledb,lnods,x,elecd,vinc)
c
c     For incompressible and elasto-plastic type of elements finds the 
c     volumetric component of the tangent matrix
c
           if((mat.eq.5).or.(mat.eq.7).or.(mat.eq.17)) then
              xkapp=props(4,im)
              call kvolume(ndime,nnode,ngaus,xkapp,vinc,elecd,elacd,
     &                  lnods(1,ie),ldgof,kprof,stifd,stifp) 
           endif
c
c     Loops over the element Gauss points
c
           do ig=1,ngaus
c
c     For plane stress materials takes the initial thickness into account
c
              imm=mat/2
              if(mat.eq.2*imm) vinc(ig)=vinc(ig)*props(4,im)
c
c     Finds forces due to gravity  and adds them to the global vector eload
c
              do in=1,nnode
                 shape=eledb(1,in,ig)*props(1,im)*vinc(ig)
                 ip=lnods(in,ie)
                 do id=1,ndime
                    if=ldgof(id,ip)
                    if(if.gt.0) then
                       eload(if)=eload(if)+gravt(id)*shape
                    endif
                 enddo
              enddo
c
c     Evaluates the initial stiffness matrix and adds the volume 
c     contribution
c
c     props(2,im)=mu, props(3,im)=lambda
            if(mat.le.17)
     &        call cisotp(ndime,props(3,im),props(2,im),ctens)
              call kconst(ndime,nnode,lnods(1,ie),ldgof,ctens,
     &                  elecd(1,1,ig),vinc(ig),kprof,stifd,stifp)
             totv=totv+vinc(ig)
             vol0(ie)=vol0(ie)+vinc(ig)
           enddo
        enddo
        write(6,101) totv
      endif
      return
c
 101  format(' Total mesh volume is: ',g15.5)
      end 
c
c
c-----------------------------------------------------------------------
      subroutine in_stat(rest,ndime,ngaus,nstat,nelem,eltyp,statn,stato)
c-----------------------------------------------------------------------
c
c     Initializes state variables
c 
c     rest   -->  logical restart indicator
c     ndime  -->  number of dimensions
c     ngaus  -->  number of Gauss points
c     nstat  -->  number of state variables
c     nelem  -->  gravity vector
c     eltyp  -->  element type name
c     statn  -->  eqv. plastic strain and plastic strain (truss2) or CPinv tensor
c     stato  -->  previous step converged statn
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      character*10 eltyp
      logical rest
      dimension statn(nstat,ngaus,*),stato(nstat,ngaus,*)
c  
c     initialze state variables: 2 to nstat are Cp inverse stored as a vector
c
      if(.not.rest) then
      do ie=1,nelem
         do ig=1,ngaus
            stato(1,ig,ie)=0.0d0
            do istat=2,nstat
               stato(istat,ig,ie)=0.0d0
            enddo
c            
c     Set diagonal positions to unity, ie. set Cp inverse to unity 
c                  
             if(ndime.eq.3.and.eltyp(1:6).ne.'truss2') then
                stato(2,ig,ie)=1.0d0
                stato(5,ig,ie)=1.0d0
                stato(7,ig,ie)=1.0d0
             else if (ndime.eq.2) then
                stato(2,ig,ie)=1.0d0
                stato(4,ig,ie)=1.0d0
             endif
             if(eltyp(1:6).eq.'truss2')then
                stato(2,ig,ie)=0.0d0
             endif   
         enddo
      enddo
      endif 
c      
      do ie=1,nelem
         do ig=1,ngaus
            statn(1,ig,ie)= stato(1,ig,ie)
            do istat=2,nstat
               statn(istat,ig,ie)= stato(istat,ig,ie)
            enddo
c            
c     Set statn to stato
c                  
             if(ndime.eq.3.and.eltyp(1:6).ne.'truss2') then
                statn(2,ig,ie)=stato(2,ig,ie)
                statn(5,ig,ie)=stato(5,ig,ie)
                statn(7,ig,ie)=stato(7,ig,ie)            
             else if (ndime.eq.2) then
                statn(2,ig,ie)=stato(2,ig,ie)
                statn(4,ig,ie)=stato(4,ig,ie)
             endif
             if(eltyp(1:6).eq.'truss2')then
                statn(2,ig,ie)=stato(2,ig,ie)
             endif   
         enddo
      enddo
      return
      end
c
c-----------------------------------------------------------------------
      subroutine truss_initel(ndime,nnode,nelem,gravt,x,lnods,matno,
     &                       props,ldgof,eload,kprof,stifd,
     &                       stifp,totv,vol0,el0)
c-----------------------------------------------------------------------  
c
c     Initializes element data such as initial stiffness matrix, 
c     element loads,...
c
c     ndime  -->  number of dimensions
c     nnode  -->  number of nodes
c     nelem  -->  number of elements
c     ngaus  -->  number of gaus points (=1 for truss2)
c     nstat  -->  number of state variables
c     gravt  -->  gravity vector
c     x      -->  nodal coordinates
c     lnods  -->  element connectivities
c     matno  -->  materal number
c     props  -->  material properties
c     ldgof  -->  degree of freedom number
c     eload  -->  nodal point and body forces
c     kprof  -->  profile addresses
c     stifd  -->  diagonal of K
c     stifp  -->  profile part of K
c     vol0   -->  initial element volume
c     el0    -->  initial element length for truss member
c     eltyp  -->  element type name
c     statn  -->  eqv. plastic strain and plastic strain (truss2) or CPinv tensor
c     stato  -->  previous step converged statn
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension gravt(ndime),lnods(nnode,*),props(8,*),ldgof(ndime,*),
     &          eload(*),kprof(*),stifd(*),stifp(*),x(ndime,*),vol0(*),
     &          matno(*),el0(*)
      dimension delta(2,2),vn(3)
c
      delta(1,1)= 1.d0
      delta(2,2)= 1.d0
      delta(1,2)=-1.d0
c
c     Loops over all the elements. 
c
      do ie=1,nelem
         im=matno(ie)
         density=props(1,im)
         young  =props(2,im)
         area   =props(4,im) 
         n1=lnods(1,ie)
         n2=lnods(2,ie)
         dx=x(1,n2)-x(1,n1)
         dy=x(2,n2)-x(2,n1)
         dz=x(3,n2)-x(3,n1)
         el=sqrt(dx*dx+dy*dy+dz*dz)
c
         if(el.le.0d0) then
          write(6,*) 'Warning!!!'
          write(6,*) 'Check element No.:', ie, el
          stop
         endif
c
         el0(ie)=el
         vol0(ie)=el*area 
         vn(1)=dx/el
         vn(2)=dy/el
         vn(3)=dz/el
         totv=totv+el*area
         const=young*area/el
c
c     Loops over nodes and dimensions (rows)
c          
      do in=1,nnode
         ip=lnods(in,ie)
         do id=1,ndime
            if=ldgof(id,ip)
            if(if.le.0) goto 10
c
c     Loops again over nodes and dimensions (columns)
c
            do jn=in,nnode
               jp=lnods(jn,ie)
               do jd=1,ndime
                  if((in.eq.jn).and.(jd.lt.id)) goto 20
                  jf=ldgof(jd,jp)
                  if(jf.le.0) goto 20
c
c     calculate stiffness coefficent
c
                     stiff=const*vn(id)*vn(jd)*delta(in,jn)

c
c     Assembles sum in the right place. First case: diagonal term.
c
                  if(jf.eq.if) then
                     stifd(if)=stifd(if)+stiff
                  else
c
c     Then the off-diagonal terms into the profile.
c                        
                     jc=max(jf,if)
                     ir=min(jf,if)
                     lp=kprof(jc)-jc+ir+1                          
                     stifp(lp)=stifp(lp)+stiff
                  endif
 20            enddo
            enddo
 10      enddo
      enddo
c
c     Finds forces due to gravity  and adds them to the global vector eload
c
          do in=1,nnode
             ip=lnods(in,ie)
             do id=1,ndime
                if=ldgof(id,ip)
                if(if.gt.0) then
                   eload(if)=eload(if)+0.5*gravt(id)*density*el*area
                endif
             enddo
          enddo
      enddo
      return
      end
c
c-----------------------------------------------------------------------
      subroutine initrk(ndgof,nprof,negdf,xlamb,eload,tload,resid,react,
     &                  stifd,stifp)
c-----------------------------------------------------------------------
c
c     Initialises the residual vector and the stiffness matrices
c
c     ndgof  --> number of degrees of freedom
c     nprof  --> number of entries in the profile
c     negdf  --> negative degrees of freedom
c     xlamb  --> current load parameter value
c     resid  --> residual force
c     react  --> reactions
c     eload  --> nominal nodal loads
c     tload  --> total loads including pressure
c     stifd  --> diagonal component of the stiffness matrix
c     stifp  --> upper profile component of stiffness
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension resid(*),eload(*),stifd(*),stifp(*),react(*),tload(*)
c
c     Initialises the diagonal stiffness vector, the residual vector and
c     the total loads
c
      do id=1,ndgof
         stifd(id)=0.d0
         resid(id)=xlamb*eload(id)
         tload(id)=eload(id)
      enddo
c
c     Initialises the reactions
c
      do id=1,negdf
         react(id)=0.d0
      enddo
c
c     Initialises the profile of K
c
      do id=1,nprof
         stifp(id)=0.d0
      enddo
c
      return
      end
c
c-----------------------------------------------------------------------
      subroutine bpress(ndime,nnodb,ngaub,nbpel,xlamb,elbdb,lbnod,press,
     &                  x,ldgof,tload,react,resid,kprof,stifd,stifp)
c-----------------------------------------------------------------------
c
c     Evaluates the nodal forces due to boundary normal pressure and 
c     assembles the corresponding component of the tangent matrix
c
c     ndime --> number of dimensions
c     nnodb --> number of nodes per boundary element
c     ngaub --> number of Gauss points per boundary element
c     nbpel --> number of boundary elements with applied pressure 
c     xlamb --> force factor lambda
c     elbdb --> bondary elements information
c     lbnod --> boundary element connectivities
c     press --> applied pressure
c     x     --> nodal coordinates
c     ldgof --> degrees of freedom number of each node
c     tload --> total nominal load
c     react --> reactions
c     resid --> residual forces
c     kprof --> profile addresses
c     stifd --> diagonal stiffness
c     stifp --> profile component of tangent matrix
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension elbdb(ndime,nnodb+1,*),lbnod(nnodb,*),press(*),
     &          x(ndime,*),ldgof(ndime,*),tload(*),react(*),resid(*),
     &          kprof(*),stifd(*),stifp(*),dxis(3,2)
      data ((dxis(i,j),i=1,3),j=1,2) /0.,0.,0.,0.,0.,0./
c
c     If no pressure elements are present returns
c                                                
      if(nbpel.eq.0) return
c
c     otherwise loops over the elements and Gauss points and finds the
c     value of the applied pressure
c
      do ie=1,nbpel
         epres=press(ie)
         do ig=1,ngaub 
c
c     Initialises the tangential vectors dx/dxi and dx/deta:. For 2-D 
c     sets dx/deta=(0,0,-1)
c
            if(ndime.eq.2) dxis(3,2)=-1.
c
c     Evaluates the derivatives using equation ???
c
            do id=1,ndime
               do jd=1,ndime-1
                  dxis(id,jd)=0.0
                  do in=1,nnodb
                     ip=lbnod(in,ie)
                     dxis(id,jd)=dxis(id,jd)+x(id,ip)*elbdb(jd+1,in,ig)
                  enddo
               enddo
            enddo
c
c     Finds and assembles the nodal forces
c
            call pforce(ndime,nnodb,epres,xlamb,elbdb(1,1,ig),
     &                  lbnod(1,ie),ldgof,tload,resid,react,dxis)
            apres=epres*xlamb
c
c     Finds and assembles the tangent matrix component
c
            call kpress(ndime,nnodb,apres,elbdb(1,1,ig),lbnod(1,ie),
     &                  ldgof,dxis,kprof,stifd,stifp)
         enddo
      enddo
      return
      end
c
c-----------------------------------------------------------------------
      subroutine pforce(ndime,nnodb,press,xlamb,elbdb,lbnod,ldgof,tload,
     &                  resid,react,dxis)
c-----------------------------------------------------------------------
c
c     Evaluates the nodal forces due to boundary normal pressure and 
c     assembles it into the residual and total nominal load vector
c
c     ndime --> number of dimensions
c     nnodb --> number of nodes per boundary element
c     press --> applied pressure
c     xlamb --> force factor lambda
c     elbdb --> bondary elements information
c     lbnod --> boundary element connectivities
c     ldgof --> degrees of freedom number of each node
c     tload --> total nominal load
c     react --> reactions
c     resid --> residual forces
c     react --> reactions
c     dxis  --> derivatives of geometry with respect isoparametric
c               coordinates
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension elbdb(ndime,nnodb+1),lbnod(nnodb),dxis(3,2),xnorm(3),
     &          ldgof(ndime,*),tload(*),react(*),resid(*)
c
c     First finds the normal vector
c
      xnorm(1)=dxis(2,1)*dxis(3,2)-dxis(2,2)*dxis(3,1) 
      xnorm(2)=dxis(1,2)*dxis(3,1)-dxis(1,1)*dxis(3,2)
      xnorm(3)=dxis(1,1)*dxis(2,2)-dxis(1,2)*dxis(2,1)
c
c     Obtains and assembles the nodal forces
c
      do in=1,nnodb
         ip=lbnod(in)
         vl=press*elbdb(1,in)*elbdb(1,nnodb+1)
         do id=1,ndime
            if=ldgof(id,ip)
            if(if.gt.0) then
               tload(if)=tload(if)+xnorm(id)*vl
               resid(if)=resid(if)+xnorm(id)*vl*xlamb
            else
               react(-if)=react(-if)-xnorm(id)*vl*xlamb
            endif
         enddo
      enddo               
      return
      end                     
c                  
c-----------------------------------------------------------------------
      subroutine kpress(ndime,nnodb,press,elbdb,lbnod,ldgof,dxis,kprof,
     &                  stifd,stifp)
c-----------------------------------------------------------------------
c
c     Obtains and assembles the pressure component of the stiffness matrix     
c
c     ndime  -->  number of dimensions
c     nnodb  -->  number of nodes
c     press  -->  pressure
c     elbdb  -->  element information
c     lbnod  -->  element connectivities
c     ldgof  -->  nodal degrees of freedom
c     dxis   -->  tangent vectors
c     kprof  -->  profile addresses
c     stifd  -->  diagonal stiffness matrix
c     stifp  -->  profile component of K
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension lbnod(*),ldgof(ndime,*),dxis(3,2),elbdb(ndime,*),
     &          kprof(*),stifd(*),stifp(*),eps(3,3,3)
      data ((eps(i,j,1),i=1,3),j=1,3) /0.,0.,0.,0.,0.,-1.,0.,1.,0./
      data ((eps(i,j,2),i=1,3),j=1,3) /0.,0.,1.,0.,0.,0.,-1.,0.,0./
      data ((eps(i,j,3),i=1,3),j=1,3) /0.,-1.,0.,1.,0.,0.,0.,0.,0./
c
c     Loops over nodes 
c
      val=-press*elbdb(1,nnodb+1)/2.         
      do in=1,nnodb
         ip=lbnod(in)
         do jn=in,nnodb
            jp=lbnod(jn)
            val2=val*(elbdb(1,in)*elbdb(2,jn)-elbdb(1,jn)*elbdb(2,in))
            val3=0.
            if(ndime.eq.3) val3=val*(elbdb(1,in)*elbdb(3,jn)-
     &                               elbdb(1,jn)*elbdb(3,in))
c
c     Loops over dimensions
c
            do 10 id=1,ndime
               if=ldgof(id,ip)
               if(if.le.0) goto 10
               do 20 jd=1,ndime
                  jf=ldgof(jd,jp)
                  if(jf.le.0) goto 20
                  if((in.eq.jn).and.(jd.lt.id)) goto 20
               
c
c     Uses equation ??? to evaluate the constitutive component
c     of K in an indicial form
c
                  sum=0.0
                  do kd=1,3
                     sum=sum+eps(id,jd,kd)*(val2*dxis(kd,2)-
     &                                      val3*dxis(kd,1))
                  enddo
c
c     Assembles sum in the right place. First case: diagonal term.
c
                  if(jf.eq.if) then
                     stifd(if)=stifd(if)+sum
                  else
c
c     Then the off-diagonal terms into the profile.
c                        
                     jc=max(jf,if)
                     ir=min(jf,if)
                     lp=kprof(jc)-jc+ir+1                          
                     stifp(lp)=stifp(lp)+sum
                  endif
 20            continue
 10         continue
         enddo
      enddo
      return
      end
c
c-----------------------------------------------------------------------
      subroutine elemtk(ndime,nnode,ngaus,nstrs,nstat,nelem,x,x0,eledb,
     &                lnods,matno,matyp,props,ldgof,stres,resid,kprof,
     &                stifd,stifp,react,vinc,elecd,elacd,vol0,el0,
     &                eltyp,statn,stato)                 
c-----------------------------------------------------------------------
c
c     Obtains the elemental stresses, assembles the internal equivalent
c     forces and the tangent matrix
c
c     ndime  -->  number of dimensions
c     nnode  -->  number of nodes
c     ngaus  -->  number of Gauss points
c     nstrs  -->  number of stresses per Gauss point 
c     nstat  -->  number of state variables
c     nelem  -->  number of elements
c     x      -->  nodal coordinates
c     x0     -->  initial nodal coordinates
c     eledb  -->  element data base
c     lnods  -->  element connectivities
c     matno  -->  material number
c     matyp  -->  material type
c     props  -->  material properties
c     ldgof  -->  degree of freedom number
c     resid  -->  residual force
c     stres  -->  elemetal stresses
c     kprof  -->  profile addresses
c     stifd  -->  diagonal of K
c     stifp  -->  profile part of K
c     react  -->  accumulated reactions 
c     vinc   -->  jacobian at each Gauss point
c     elecd  -->  Cartesian derivatives at each Gauss point
c     elacd  -->  average Cartesian derivatives
c     vol0   -->  intial element volume
c     statn  -->  eqv. plastic strain and plastic strain (truss2) or CPinv tensor
c     stato  -->  previous step converged statn
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      character*10 eltyp
      dimension lnods(nnode,*),props(8,*),ldgof(ndime,*),kprof(*),
     &          stifd(*),stifp(*),x(ndime,*),x0(ndime,*),matno(*),
     &          eledb(ndime+1,nnode+1,ngaus),elacd(ndime,*),resid(*),
     &          ctens(3,3,3,3),sigma(3,3),finvr(3,3),ftens(3,3),
     &          btens(3,3),matyp(*),react(*),stres(nstrs,ngaus,*),
     &          stret(3),princ(3,3),sprin(3),vol0(*),vnorm(3),
     &          elecd(ndime,nnode,*),vinc(*),el0(*),
     &          statn(nstat,ngaus,*),stato(nstat,ngaus,*)
c
      do id=1,3
         do jd=1,3
            btens(id,jd)=0.0d0
         enddo
      enddo   
c

      if(eltyp(1:6).eq.'truss2') then
         call trusstk(ndime,nnode,nelem,x,lnods,ngaus,nstrs,
     &               nstat,matno,props,ldgof,kprof,stifd,stifp,
     &               vol0,el0,stres,react,resid,statn,stato)
      else
c     Loops over all the elements.
c     First finds the gradient of the shape functions and Jacobian at
c     each Gauss point
c
      do ie=1,nelem
         im=matno(ie)
         mat=matyp(im)
         call gradsh(ie,ndime,nnode,ngaus,eledb,lnods,x,elecd,vinc)
c
c     For incompressible types of elements finds the volumetric
c     component of the tangent matrix, theta (the volume ratio) 
c     and the element pressure. First for nearly incompressible
c     neo-Hookean materials.
c
c     Material checking
c
         if(mat.eq.5) then
            call getheta(ngaus,vol0(ie),vinc,theta)
            xkapp=props(4,im)
            press=xkapp*(theta-1.)
            xkapp=xkapp*theta
            call kvolume(ndime,nnode,ngaus,xkapp,vinc,elecd,elacd,
     &                  lnods(1,ie),ldgof,kprof,stifd,stifp)
c
c     Also for nearly incompressible material in principal directions
c     and elasto-plastic material
c
         else if ((mat.eq.7).or.(mat.eq.17)) then
            call getheta(ngaus,vol0(ie),vinc,theta)
            xkapp=props(4,im)
            press=xkapp*log(theta)/theta
            xkapp=(xkapp/theta)-press
            call kvolume(ndime,nnode,ngaus,xkapp,vinc,elecd,elacd,
     &                  lnods(1,ie),ldgof,kprof,stifd,stifp)

         endif
c
c     Loops over the Gauss points and first obtains the left 
c     Cauchy-Green tensor b and the deformation gradient tensor F
c     the inverse of F and the determinate of F
c
         do ig=1,ngaus
            call Flcg(ndime,nnode,lnods(1,ie),x0,elecd(1,1,ig),
     &                  detf,finvr,ftens,btens)
c
c     Material 1 compressible neo-Hookean
c
            if(mat.eq.1) then
               xlamb=props(3,im)/detf
               xmu=props(2,im)/detf
               xme=xmu-xlamb*log(detf)
               call stress1(ndime,xmu,xme,btens,sigma)
               call cisotp(ndime,xlamb,xme,ctens)
c
c     Material 3 hyperelasticity in principal directions
c
            else if(mat.eq.3) then
               xlam=props(3,im)/detf
               xmu=props(2,im)/detf
               call jacobi(btens,stret,princ)
               call stress3(ndime,xmu,xlam,detf,stret,princ,sigma,sprin)
               call cprinc(ndime,xlam,xmu,stret,princ,sprin,ctens) 
c
c     Material 4 plane stress hyperelastic in principal directions
c
            else if(mat.eq.4) then
               det3d=detf**props(5,im)
               xlam=props(3,im)/det3d
               xmu=props(2,im)/det3d
               call jacobi(btens,stret,princ)
               call stress3(ndime,xmu,xlam,detf,stret,princ,sigma,sprin)
               call cprinc(ndime,xlam,xmu,stret,princ,sprin,ctens)
               vinc(ig)=vinc(ig)*props(4,im)*det3d/detf
               stres(4,ig,ie)=props(4,im)*det3d/detf
c
c     Material 5 nearly incompressible neo-Hookean
c
            else if(mat.eq.5) then
               xmu=props(2,im)
               call stress5(ndime,xmu,detf,btens,sigma)
               call addpres(ndime,press,sigma)
               call cdevia(ndime,xmu,detf,btens,ctens)
               call cvolum(ndime,press,ctens)
c
c     Material 6 plane stress incompressible neo-Hookean
c
            else if(mat.eq.6) then
               xmu=props(2,im)
               xme=xmu/(detf*detf)
               xla=2.*xme
               call stress6(ndime,xmu,detf,btens,sigma)
               call cisotp(ndime,xla,xme,ctens)
               vinc(ig)=vinc(ig)*props(4,im)/detf
               stres(4,ig,ie)=props(4,im)/detf
c
c     Material 7 nearly incompressible in principal directions
c
            else if(mat.eq.7) then
               xmu=props(2,im)/detf
               xlam=-2.*xmu/3.
               call jacobi(btens,stret,princ)
               call stress3(ndime,xmu,xlam,detf,stret,princ,sigma,sprin)
               call addpres(ndime,press,sigma)
               call cprinc(ndime,xlam,xmu,stret,princ,sprin,ctens)
               call cvolum(ndime,press,ctens)
c
c     Material 8 plane stress incompressible in principal directions
c
            else if(mat.eq.8) then
               xmu=props(2,im)
               xlam=2.*xmu
               call jacobi(btens,stret,princ)
               call stress3(ndime,xmu,xlam,detf,stret,princ,sigma,sprin)
               call cprinc(ndime,xlam,xmu,stret,princ,sprin,ctens)
               vinc(ig)=vinc(ig)*props(4,im)/detf
               stres(4,ig,ie)=props(4,im)/detf
c
c     Material 17 elasto-plastic material in principal directions
c
            else if(mat.eq.17) then
c
c     Find trial left Cauchy-Green tensor, eqn:(7.40)
c
               call trlcg(ndime,ftens,stato(1,ig,ie),btens)
c     
c     Find principal directions and stretches of trial btens
c               
               call jacobi(btens,stret,princ)
c
c     Find trial principal and Cartesian deviatoric KIRCHHOFF stresses 
c     (3 for plane strain required for yield function evaluation) 
c
               xmu=props(2,im)
               xlam=-2.0*xmu/3.0
               call stress3(3,xmu,xlam,detf,stret,princ,sigma,sprin)
c
c     Check yield function
c
               ystrs0=props(5,im)
               hparam=props(6,im)
               eqstrn=stato(1,ig,ie)
               call yfunc17(sprin,sprinn,ystrs0,hparam,
     &                      eqstrn,yfunc)
c
               if(yfunc.le.0.0) then
c
c              Elastic case
c
c     Find CAUCHY principal stresses and Cartesian Cauchy stresses
c
               xmu=props(2,im)/detf
               xlam=-2.0*xmu/3.0
c               
c     Deviatoric Cauchy stresses
c          
               call stress3(3,xmu,xlam,detf,stret,princ,sigma,sprin)
c               
c     Add pressure component to Cartesian deviatoric stresses
c           
               call addpres(ndime,press,sigma)
c               
c     Find deviatoric component of tangent modulus
c          
               call cprinc(ndime,xlam,xmu,stret,princ,sprin,ctens)
c               
c     Add volumetric component to deviatoric tangent modulus
c          
               call cvolum(ndime,press,ctens)
c                             
               else
c
c              Plastic case
c
c    Find equivalent plastic strain (dgamma),update the trial Kirchhoff
c    stress and find updated elastic left Cauchy Green tensor 
c    using the radial return procedure
c
               call radialrtn(xmu,hparam,yfunc,sprin,sprinn,
     &                        princ,stret,vnorm,dgamma,btens)
c
c     Find the Cauchy stress tensor given the changed
c     deviatoric principal stresses and  principal directions
c     
c     Deviatoric Cauchy stresses
c          
               call strsP2C(ndime,princ,sigma,sprin,detf)
c               
c     Add pressure component to Cartesian deviatoric stresses
c         
               call addpres(ndime,press,sigma) 
c               
c     Find deviatoric component of tangent modulus
c
               call cprinep(ndime,xmu,stret,princ,sprin,detf,
     &                      vnorm,dgamma,hparam,sprinn,ctens)
c     
c     Add volumetric component to deviatoric tangent modulus
c          
               call cvolum(ndime,press,ctens)
c
c     Update inverse of the plastic Right Cauchy-Green tensor 
C     and equivalent plastic strain and 
c     store in current state varibales statn()
c
               call newstate(ndime,finvr,btens,dgamma,
     &                       statn(1,ig,ie),stato(1,ig,ie))
               endif
c ---------------------------------------------------------------------                   
c      End material checking
c                              
            endif
c
c     Evaluates the internal equivalent forces and tangent matrix
c
            call internal(ndime,nnode,lnods(1,ie),ldgof,sigma,
     &                    elecd(1,1,ig),vinc(ig),resid,react)               
            call kconst(ndime,nnode,lnods(1,ie),ldgof,ctens,
     &                  elecd(1,1,ig),vinc(ig),kprof,stifd,stifp)
            call ksigma(ndime,nnode,lnods(1,ie),ldgof,sigma,
     &                  elecd(1,1,ig),vinc(ig),kprof,stifd,stifp)
c
c     Stores the stresses in stres
c
            ks=1
            do id=1,ndime
               do jd=id,ndime
                  stres(ks,ig,ie)=sigma(id,jd)
                  ks=ks+1
               enddo
            enddo
c     End gauss integration loop            
         enddo
      enddo 
      endif
      return
      end
c
c-----------------------------------------------------------------------
      subroutine trusstk(ndime,nnode,nelem,x,lnods,ngaus,nstrs,
     &                  nstat,matno,props,ldgof,kprof,stifd,stifp,
     &                  vol0,el0,stres,react,resid,statn,stato) 
c-----------------------------------------------------------------------
c
c     sets up tangent stiffness matrix and residual forces for truss
c
c     ndime  -->  number of dimensions
c     nnode  -->  number of nodes
c     nelem  -->  number of elements
c     x      -->  nodal coordinates
c     lnods  -->  element connectivities
c     ngaus  -->  number of Gauss points
c     nstrs  -->  number of stresses per Gauss point 
c     nstat  -->  number of state variables
c     matno  -->  materal number
c     props  -->  material properties
c     ldgof  -->  degree of freedom number
c     eload  -->  nodal point and body forces
c     kprof  -->  profile addresses
c     stifd  -->  diagonal of K
c     stifp  -->  profile part of K
c     vol0   -->  initial element volume
c     el0    -->  initial element length for truss member 
c     statn  -->  eqv. plastic strain and plastic strain (truss2)
c     stato  -->  previous step converged statn
c     tan_mod-->  tangent modulus
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension lnods(nnode,*),props(8,*),ldgof(ndime,*),kprof(*),
     &         stifd(*),stifp(*),x(ndime,*),vol0(*),matno(*),el0(*),
     &         stres(nstrs,ngaus,*),statn(nstat,ngaus,*),
     &         stato(nstat,ngaus,*),react(*),resid(*)
      dimension delta(2,2),unit(3,3),force(3,2),vn(3)
c
      delta(1,1)= 1.0
      delta(2,2)= 1.0
      delta(1,2)=-1.0
      unit(1,1) = 1.0
      unit(2,2) = 1.0
      unit(3,3) = 1.0
      unit(1,2) = 0.0
      unit(1,3) = 0.0
      unit(2,1) = 0.0 
      unit(2,3) = 0.0 
      unit(3,1) = 0.0
      unit(3,2) = 0.0 
c
c     Loops over all the elements. 
c     
      do ie=1,nelem
         im=matno(ie)
         young  =props(2,im)
         poisson=props(3,im)
         area   =props(4,im)
         ystress=props(5,im)
         Hparam =props(6,im)
         n1=lnods(1,ie)
         n2=lnods(2,ie)
         dx=x(1,n2)-x(1,n1)
         dy=x(2,n2)-x(2,n1)
         dz=x(3,n2)-x(3,n1)
         el=sqrt(dx*dx+dy*dy+dz*dz)
         stretch=el/el0(ie)
c         
c        set up unit vector
c
         vn(1)=dx/el
         vn(2)=dy/el
         vn(3)=dz/el

c     Calls the subroutine, where the Cauchy stress for both elastic and
c     elastoplastic deformations is calculated
 
         call elas_plas(ie,nstat,ngaus,young,Hparam,ystress,stretch,
     &                 poisson,statn,stato,vol,vol0,
     &                 cstress,stressk,tan_mod)
         area=vol/el
         
         tension=cstress*area 
         
c    put values into stres array for output. 
c    Rows 2 and 3 used for possible output purposes.
                           
         stres(1,1,ie)=tension
         stres(2,1,ie)=stressk
         stres(3,1,ie)=log(stretch)
         const=(vol0(ie)*tan_mod*area/(vol*el)) - (2.0*tension/el)
c
c     obtains the internal nodal equivalent forces
c
         force(1,1)=-tension*vn(1)
         force(2,1)=-tension*vn(2)
         force(3,1)=-tension*vn(3)
         force(1,2)=+tension*vn(1)
         force(2,2)=+tension*vn(2)
         force(3,2)=+tension*vn(3)
c
c     Loops over nodes and dimensions (rows)
c          
      do in=1,nnode
         ip=lnods(in,ie)
         do id=1,ndime
            if=ldgof(id,ip)
            if(if.le.0) goto 10
c
c     Loops again over nodes and dimensions (columns)
c
            do jn=in,nnode
               jp=lnods(jn,ie)
               do jd=1,ndime
                  if((in.eq.jn).and.(jd.lt.id)) goto 20
                  jf=ldgof(jd,jp)
                  if(jf.le.0) goto 20
c
c     calculate stiffness coefficent
c
                     stiff=const*vn(id)*vn(jd)*delta(in,jn)
     &                     +(tension/el)*unit(id,jd)*delta(in,jn)

c
c     Assembles sum in the right place. First case: diagonal term.
c
                  if(jf.eq.if) then
                     stifd(if)=stifd(if)+stiff
                  else
c
c     Then the off-diagonal terms into the profile.
c                        
                     jc=max(jf,if)
                     ir=min(jf,if)
                     lp=kprof(jc)-jc+ir+1                          
                     stifp(lp)=stifp(lp)+stiff
                  endif
 20            enddo
            enddo
 10      enddo
      enddo
c
c    assembles the internal nodal equivalent forces
c
          do in=1,nnode
             ip=lnods(in,ie)
             do id=1,ndime
                ifp=ldgof(id,ip)
                if(ifp.gt.0) then
                  resid(ifp) =resid(ifp) -force(id,in)
                else
                  react(-ifp)=react(-ifp)+force(id,in)   
                endif
             enddo
          enddo
      enddo
      return
      end

c-----------------------------------------------------------------------          
   
      subroutine elas_plas (ie,nstat,ngaus,young,Hparam,ystress,stretch,
     &                     poisson,statn,stato,vol,vol0,
     &                     cstress,stressk,tan_mod)
c-----------------------------------------------------------------------
c
c     Calculates the Caunchy and Kirchoff stresses, tangent modulus
c     for elastic or elasto-plastic case

c     ie     -->  element number 
c     nstat  -->  number of state variables 
c     ngaus  -->  number of Gauss points
c     young  -->  Young's modulus
c     Hparam -->  hardening parameter
c     ystress-->  yield stress
c     stretch-->  current stretch
c     poisson-->  Poissons ratio
c     statn  -->  eqv. plastic strain and plastic strain (truss2)
c     stato  -->  previous step converged statn
c     vol    -->  current volume
c     vol0   -->  initial element volume 
c     cstress-->  Cauchy stress
c     stressk-->  Kirchoff stress
c     tan_mod-->  tangent modulus
c
c-------------------------------------------------------------------------------

      implicit double precision (a-h, o-z)
      dimension vol0(*),statn(nstat,ngaus,*),stato(nstat,ngaus,*)
c
c     Calculate elastic strain
c
      elstrain= (log(stretch)-stato(2,1,ie))
c
c     update volume due to elastic deformation  
c
      elstretch=exp(elstrain)
      vol=vol0(ie)*(elstretch)**(1.0-2.0*poisson)
c
c     Evaluate elastic predictor
c
      tstress= young*elstrain
c
c     Calculate the trial function
c
      Ftrial= ABS(tstress)-(ystress+(Hparam*stato(1,1,ie)))
c
c     Check yield condition
c
      if(Ftrial.LE.0.0) then
c
c     Calculate Kirchhoff and Cauchy stresses
c
         stressk = tstress
         cstress= stressk*(vol0(ie)/vol)
         tan_mod=young
      else 
c      
c     update tangent modulus 
c     
         tan_mod=(young*Hparam)/(young+Hparam) 
c      
c     Evaluate plastic corrector
c
         DGama= Ftrial/(young+Hparam)
c
c     Calculate kirchoff and Cauchy stresses
c
         stressk= (1.0-((DGama*young)/ABS(tstress)))*tstress
         cstress= stressk*(vol0(ie)/vol)
c
c     Update plastic strain
c    
          statn(2,1,ie)=stato(2,ngaus,ie)
     &                      +DGama*(tstress/ABS(tstress))
c
c     Update equivalent plastic strain
c
        statn(1,1,ie)=stato(1,1,ie)+DGama

       endif
       return
       end
c
c-----------------------------------------------------------------------
      subroutine gradsh(ie,ndime,nnode,ngaus,eledb,lnods,x,elecd,vinc)
c-----------------------------------------------------------------------
c
c     Evaluates the Cartesian derivatives of the shape functions
c     and the Jacobean at all Gauss points
c
c     ie     -->  element number
c     ndime  -->  number of dimensions
c     nnode  -->  number of nodes
c     ngaus  -->  number of Gauss points
c     eledb  -->  element data base
c     lnods  -->  element connectivities
c     x      -->  nodal coordinates
c     elecd  -->  Cartesian derivatives
c
c                | dN1/dx, dN2/dx,... |
c                | dN1/dy, dN2/dy,... | x  ngaus
c                | dN1/dz, dN2/dz,... |
c
c     vinc  -->  jacobian at each Gauss point
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension eledb(ndime+1,nnode+1,*),lnods(nnode,*),vinc(*),
     &          x(ndime,*),xj(3,3),xji(3,3),elecd(ndime,nnode,*)
      data ((xj(i,j),i=1,3),j=1,3) /0.,0.,0.,0.,0.,0.,0.,0.,0./
c
c     First loops over all the gauss poins. 
c
      do ig=1,ngaus
         weight=eledb(1,nnode+1,ig)
c
c     Initialises the jacobian matrix.
c     Puts a 1 in position 3,3 of xj so no special case is made for 2D.
c
         if(ndime.eq.2) xj(3,3)=1.0
c
c     creates the Jacobian matrix using equation ???
c 
         do id=1,ndime
            do jd=1,ndime
               xj(id,jd)=0.0
               do in=1,nnode
                  ip=lnods(in,ie)
                  xj(id,jd)=xj(id,jd)+x(id,ip)*eledb(jd+1,in,ig)
               enddo
            enddo
         enddo
c
c     Determines the determinant of xj and checks for zero values
c
         detjb=xj(1,1)*xj(2,2)*xj(3,3)+xj(1,2)*xj(2,3)*xj(3,1)+
     &         xj(1,3)*xj(2,1)*xj(3,2)-xj(1,3)*xj(2,2)*xj(3,1)-
     &         xj(1,2)*xj(2,1)*xj(3,3)-xj(1,1)*xj(2,3)*xj(3,2)
         vinc(ig)=detjb*weight
         if(detjb.le.0.0) then
            stop
            write(6,100) ie
         endif         
c
c     Determines the inverse of xj
c
         xji(1,1)=(xj(2,2)*xj(3,3)-xj(2,3)*xj(3,2))/detjb
         xji(1,2)=(xj(1,3)*xj(3,2)-xj(1,2)*xj(3,3))/detjb
         xji(1,3)=(xj(1,2)*xj(2,3)-xj(1,3)*xj(2,2))/detjb
         xji(2,1)=(xj(2,3)*xj(3,1)-xj(2,1)*xj(3,3))/detjb
         xji(2,2)=(xj(1,1)*xj(3,3)-xj(1,3)*xj(3,1))/detjb
         xji(2,3)=(xj(1,3)*xj(2,1)-xj(1,1)*xj(2,3))/detjb
         xji(3,1)=(xj(2,1)*xj(3,2)-xj(2,2)*xj(3,1))/detjb
         xji(3,2)=(xj(1,2)*xj(3,1)-xj(1,1)*xj(3,2))/detjb
         xji(3,3)=(xj(1,1)*xj(2,2)-xj(1,2)*xj(2,1))/detjb
c
c     Finally obtains the Cartesian gradients using equation ???
c
         do in=1,nnode
            do id=1,ndime
               elecd(id,in,ig)=0.0
               do jd=1,ndime
                  elecd(id,in,ig)=elecd(id,in,ig)+
     &                            xji(jd,id)*eledb(jd+1,in,ig)
               enddo
            enddo
         enddo
      enddo     
      return
c
 100  format(' Negative Jacobian for element: ',i6)
      end
c
c-----------------------------------------------------------------------
      subroutine Flcg(ndime,nnode,lnods,x0,gradn,detf,finvr,ftens,btens)
c-----------------------------------------------------------------------
c
c     Evaluates the deformation gradient and the left Cauchy-Green tensor
c     given the initial nodal positions and
c     the current shape function derivatives
c
c     ndime  -->  number of dimensions
c     nnode  -->  number of nodes
c     lnods  -->  element connectivities
c     x0     -->  initial nodal coordinates
c     gradn  -->  Cartesian gradient of shape functions
c     finvr  -->  inverse of the deformation gradient tensor
c     ftens  -->  deformation gradient tensor
c     detf   -->  determinant of F (i.e. J)
c     btens  -->  left Cauchy-Green tensor
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension lnods(nnode),gradn(ndime,nnode),x0(ndime,*),btens(3,3),
     &          finvr(3,3),ftens(3,3)
c      
      do id=1,3
         do jd=1,3
            finvr(id,jd)=0.0d0
         enddo
      enddo      
c
c     Initializes by putting a 1. in position 3,3 to cope with 2-D     
c
      if(ndime.eq.2) finvr(3,3)=1.0
c
c     Creates F inverse using equation ???
c 
      do id=1,ndime
         do jd=1,ndime
            finvr(id,jd)=0.0
            do in=1,nnode
               ip=lnods(in)
               finvr(id,jd)=finvr(id,jd)+x0(id,ip)*gradn(jd,in)
            enddo
         enddo
      enddo
c
c     Obtains the determinant
c
      detf=finvr(1,1)*finvr(2,2)*finvr(3,3)+
     &     finvr(1,2)*finvr(2,3)*finvr(3,1)+
     &     finvr(1,3)*finvr(2,1)*finvr(3,2)-
     &     finvr(1,3)*finvr(2,2)*finvr(3,1)-
     &     finvr(1,2)*finvr(2,1)*finvr(3,3)-
     &     finvr(1,1)*finvr(2,3)*finvr(3,2)
      if(detf.eq.0.0) detf=1.
      detf=1./detf
c
c     Determines F
c
      ftens(1,1)=(finvr(2,2)*finvr(3,3)-finvr(2,3)*finvr(3,2))*detf
      ftens(1,2)=(finvr(1,3)*finvr(3,2)-finvr(1,2)*finvr(3,3))*detf
      ftens(1,3)=(finvr(1,2)*finvr(2,3)-finvr(1,3)*finvr(2,2))*detf
      ftens(2,1)=(finvr(2,3)*finvr(3,1)-finvr(2,1)*finvr(3,3))*detf
      ftens(2,2)=(finvr(1,1)*finvr(3,3)-finvr(1,3)*finvr(3,1))*detf
      ftens(2,3)=(finvr(1,3)*finvr(2,1)-finvr(1,1)*finvr(2,3))*detf
      ftens(3,1)=(finvr(2,1)*finvr(3,2)-finvr(2,2)*finvr(3,1))*detf
      ftens(3,2)=(finvr(1,2)*finvr(3,1)-finvr(1,1)*finvr(3,2))*detf
      ftens(3,3)=(finvr(1,1)*finvr(2,2)-finvr(1,2)*finvr(2,1))*detf
c                                     
c     Finally obtains the tensor b using equation ???
c
      if(ndime.eq.2) btens(3,3)=1.0
      do id=1,ndime
         do jd=1,ndime
            btens(id,jd)=0.0
            do kd=1,ndime
               btens(id,jd)=btens(id,jd)+ftens(id,kd)*ftens(jd,kd)
            enddo
         enddo
      enddo      
      return
      end
c
c
c-----------------------------------------------------------------------
      subroutine trlcg(ndime,ftens,svaro,btens) 
c-----------------------------------------------------------------------
c
c     Evaluates the trial left Cauchy_Green tensor be using eqn: (7.40)
c
c     ndime  --> number of dimensions
c     ftens  --> current deformation gradient tensor
c     svaro  --> previous increment state variables
c     btens  -->  trial left Cauchy-Green tensor
c
c-------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension ftens(3,3),svaro(*),btens(3,3),cpiten(3,3)
c 
c     Extract previous converged increment plastic right Cauchy-Green tensor 
c
      iposn=1
      do id=1,ndime
         do jd=id,ndime
            iposn=iposn+1
            cpiten(id,jd)=svaro(iposn)
            cpiten(jd,id)=svaro(iposn)
         enddo
      enddo
c
c     Find trial btens
c 
      if(ndime.eq.2)then
         detcpinv=cpiten(1,1)*cpiten(2,2)-cpiten(1,2)*cpiten(2,1)
         btens(3,3)=1.0d00/detcpinv
      endif   
      do id=1,ndime
         do jd=1,ndime
            btens(id,jd)=0.0
            do kd=1,ndime
               do ld=1,ndime
                btens(id,jd)=btens(id,jd)+
     &                     ftens(id,kd)*cpiten(kd,ld)*ftens(jd,ld)
               enddo
            enddo
         enddo
      enddo             
      return 
      end      


c-----------------------------------------------------------------------
      subroutine jacobi(btens,stret,princ)
c-----------------------------------------------------------------------
c
c     Evaluates the stretches and principal directions given the b matrix
c     using the Jacobi iteration. Adapted from numerical recpies
c
c     btens  -->  left Cauchy-Green tensor
c     stret  -->  vector containing the stretches
c     princ  -->  matrix containing the three principal column vectors
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension btens(3,3),stret(3),princ(3,3)
c
c
c     Initialise princ to the identity
c     
      do i=1,3
         do j=1,3
            princ(i,j)=0.0
         enddo
         princ(i,i)=1.
         stret(i)=btens(i,i)
      enddo
c
c     Starts sweeping. 
c
      do is=1,50
         sum=0.0
         do ip=1,2
            do iq=ip+1,3
               sum=sum+abs(btens(ip,iq))
            enddo
         enddo
c
c     If the sum of off-diagonal terms is zero evaluates the 
c     stretches and returns
c
         if(sum.eq.0.0) then
            do i=1,3
               stret(i)=sqrt(stret(i))
            enddo
            return
         endif
c
c     Performs the sweep in three rotations. One per off diagonal term     
c
         do ip=1,2
            do iq=ip+1,3
               od=100.*abs(btens(ip,iq))
               if((od+abs(stret(ip)).ne.abs(stret(ip))).and.
     &            (od+abs(stret(iq)).ne.abs(stret(iq)))) then
                  hd=stret(iq)-stret(ip)
c
c    Evaluates the rotation angle 
c
                  if(abs(hd)+od.eq.abs(hd)) then
                    t=btens(ip,iq)/hd
                  else
                    theta=0.5*hd/btens(ip,iq)
                     t=1./(abs(theta)+sqrt(1.+theta**2))
                     if(theta.lt.0.) t=-t
                  endif
c
c     Re-evaluates the diagonal terms
c
                  c=1./sqrt(1.+t**2)
                  s=t*c
                  tau=s/(1.+c)
                  h=t*btens(ip,iq)
                  stret(ip)=stret(ip)-h
                  stret(iq)=stret(iq)+h
c
c     Re-evaluates the remaining off-diagonal terms         
c
                  ir=6-ip-iq
                  g=btens(min(ir,ip),max(ir,ip))
                  h=btens(min(ir,iq),max(ir,iq))
                  btens(min(ir,ip),max(ir,ip))=g-s*(h+g*tau)
                  btens(min(ir,iq),max(ir,iq))=h+s*(g-h*tau)
c
c     Rotates the eigenvectors
c
                  do ir=1,3
                     g=princ(ir,ip)
                     h=princ(ir,iq)
                     princ(ir,ip)=g-s*(h+g*tau)
                     princ(ir,iq)=h+s*(g-h*tau)
                  enddo
               endif
               btens(ip,iq)=0.0
            enddo
         enddo
      enddo
c
c     If convergence is not achieved stops
c
      write(6,100)
      stop
 100  format(' Jacobi iteration unable to converge')
      end
c
c-----------------------------------------------------------------------
      subroutine stress1(ndime,xmu,xme,btens,sigma)
c-----------------------------------------------------------------------
c
c     Determines the Cauchy stress tensor for compressible neo-Hookean
c     materials
c
c     ndime  -->  number of dimensions
c     xmu    -->  mu coefficient
c     xme    -->  effective mu coefficient
c     btens  -->  right Cauchy-Green tensor
c     sigma  -->  Cauchy stress tensor
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension sigma(3,3),btens(3,3)
c
c     Obtains the Cauchy stress using equation (5.29)
c
      do id=1,ndime      
         do jd=1,ndime
            sigma(id,jd)=xmu*btens(id,jd)
         enddo
         sigma(id,id)=sigma(id,id)-xme
      enddo
      return
      end
c
c-----------------------------------------------------------------------
      subroutine stress3(nsdim,xmu,xlamb,detf,stret,princ,sigma,sprin)
c-----------------------------------------------------------------------
c
c     Determines the Cauchy (or Kirchhoff) stress tensor for materials 
c     defined in principal directions
c
c     nsdim  -->  number of dimensions for stress calculation
c                 3d=3,plane strain elasto-plastic=3, 
c                 plane strain & plane stress elastic=2
c     xmu    -->  mu coefficient
c     xlamb  -->  lambda coefficient
c     detf   -->  determinant of F, i.e. J
c     stret  -->  vector containing the stretches
c     princ  -->  matrix containing the the principal directions
c     sigma  -->  Cauchy stress tensor
c     sprin  -->  principal stresses
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension sigma(3,3),princ(3,3),stret(3),sprin(3)
c
c     Obtains the principal stress using equation (5.60)
c
      do id=1,nsdim
         sprin(id)=xlamb*log(detf)+2.0*xmu*log(stret(id))
      enddo
c
c     Obtains the Cartesian Cauchy (or Kirchhoff) stress tensor
c     using eqn: (5.47) or eqn: (7.30)
c
      do jd=1,nsdim      
         do kd=1,nsdim
            sum=0.0
            do id=1,nsdim
               sum=sum+sprin(id)*princ(jd,id)*princ(kd,id)
            enddo
            sigma(jd,kd)=sum
         enddo
      enddo
      return
      end
c
c-----------------------------------------------------------------------
      subroutine stress5(ndime,xmu,detf,btens,sigma)
c-----------------------------------------------------------------------
c
c     Determines the Cauchy stress tensor for nearly incompressible 
c     neo-Hookean materials
c     
c
c     ndime  -->  number of dimensions
c     xmu    -->  mu coefficient
c     detf   -->  determinant of F
c     btens  -->  right Cauchy-Green tensor
c     sigma  -->  Cauchy stress tensor
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension sigma(3,3),btens(3,3)
c
c     Obtains the Cauchy stress using equation ???
c     First finds the trace
c
      trace=0.0
      do id=1,3
         trace=trace+btens(id,id)
      enddo
c
      xm=xmu/(detf**(5./3.))
      do id=1,ndime      
         do jd=1,ndime
            sigma(id,jd)=xm*btens(id,jd)
         enddo
         sigma(id,id)=sigma(id,id)-xm*trace/3.
      enddo
      return
      end
c
c-----------------------------------------------------------------------
      subroutine stress6(ndime,xmu,detf,btens,sigma)
c-----------------------------------------------------------------------
c
c     Determines the Cauchy stress tensor for plane stress incompressible 
c     neo-Hookean materials
c     
c
c     ndime  -->  number of dimensions
c     xmu    -->  mu coefficient
c     detf   -->  determinant of F
c     btens  -->  right Cauchy-Green tensor
c     sigma  -->  Cauchy stress tensor
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension sigma(3,3),btens(3,3)
c
c     Obtains the Cauchy stress using equation ???
c
      do id=1,ndime      
         do jd=1,ndime
            sigma(id,jd)=xmu*btens(id,jd)
         enddo
         sigma(id,id)=sigma(id,id)-xmu/(detf**2)
      enddo
      return
      end
c
c-----------------------------------------------------------------------
      subroutine yfunc17(sprin,sprinn,ystrs0,hparam,eqstrn,yfunc)
c-----------------------------------------------------------------------
c
c     Evaluates the yield function
c
c                 plane strain & plane stress elastic=2
c     sprin  -->  principal Kirchhoff stresses
c     sprinn -->  weighted (by sqrt(2/3)) norm of principal trial Kirchhoff stresses
c     ystrs  -->  Kirchhoff yield stress
c     hparam -->  hardening parameter
c     eqstrn -->  previous increment converged eqv. plastic strain
c     yfunc  -->  value of yield function
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension sprin(3)
c
c     Evaluate Von Mises equivalent deviatoric Kirchhoff stress
c
      eqstrs=0.0
      do id=1,3
         eqstrs=eqstrs+sprin(id)*sprin(id)
      enddo
      vmstrs=sqrt((3.0d0/2.0d0)*eqstrs)
c
c     Find current yield stress
c
      ystrs=ystrs0+hparam*eqstrn
c
c     Evaluate yield function
c      
      yfunc=vmstrs-ystrs
c
c     Evaluate weighted  norm of principal Kirchhoff stresses 
c
      sprinn=sqrt((2.0d0/3.0d0)*eqstrs)   
      return
      end
c
c-----------------------------------------------------------------------
      subroutine radialrtn(xmu,hparam,yfunc,sprin,sprinn,
     &                    princ,tstret,vnorm,dgamma,btens)
c-----------------------------------------------------------------------
c 
c    Find equivalent plastic strain (dgamma) and update the trial Kirchhoff
c    using the radial return procedure
c
c     xmu    -->  mu material coefficient
c     hparam -->  hardening parameter
c     yfunc  -->  value of yield function
c     sprin  -->  principal Kirchhoff stresses
c     sprinn -->  weighted (by sqrt(2/3)) norm of sprin
c     princ  -->  principal directions
c     tstret  --> vector containing the TRIAL stretches (remains unchanged)
c                 argument stret (which are the trial stretches) in calling statement
c     vnorm  -->  vector normal to the yield surface
c     dgamma -->  incremental Von Mises equivalent plastic strain 
c     btens  -->  updated elastic left Cauchy-Green tensor
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension sprin(3),stretn(3),princ(3,3),tstret(3),vnorm(3),
     &          btens(3,3)
c
c     Find vector normal to the yield surface Eqn: (7.50)
c
      do id=1,3
         vnorm(id)=sprin(id)/sprinn
      enddo
c
c     Find incremental plastic multiplier dgamma Eqn: (7.55)
c
      dgamma=yfunc/(3.0*xmu+hparam)
c
c     Recalculate current stretches as stretn Eqn: 7.44
c      
      do id=1,3
         stretn(id)=exp( log(tstret(id))-dgamma*vnorm(id) )
      enddo
c
c     Return map to update principal Kirchhoff stresses Eqn: (7.56) 
c
      factor=1.0-(2.0*xmu*dgamma/sprinn)
      do id=1,3
         sprin(id)=factor*sprin(id)
      enddo
c 
c     re-evaluate elastic left Cauchy-Green tensor Eqn: (7.45)
c      
      do id=1,3
         do jd=1,3
            sum=0.0
            do ialpha=1,3
               stretn2=stretn(ialpha)*stretn(ialpha)
               sum=sum+stretn2*princ(id,ialpha)*princ(jd,ialpha)
            enddo
            btens(id,jd)=sum
         enddo
      enddo      
c
       return
      end
      
      
c
c-----------------------------------------------------------------------
      subroutine strsP2C(ndime,princ,sigma,sprin,detf)
c-----------------------------------------------------------------------
c
c     Find the Cauchy stress tensor given the  changed deviatoric 
c     Kirchhoff principal stresses and  principal directions
c
c     ndime  -->  number of dimensions
c     sigma  -->  Cauchy stress tensor
c     sprin  -->  principal stresses
c     detf   -->  determinate of the deformation tensor
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension sigma(3,3),princ(3,3),sprin(3)
c
c     re-evaluate Kirchhoff principal stresses as Cauchy principal stresses      
c      
      do id=1,ndime
         sprin(id)=sprin(id)/detf
      enddo   
c
      do jd=1,ndime      
         do kd=1,ndime
            sum=0.0
            do id=1,ndime
               sum=sum+sprin(id)*princ(jd,id)*princ(kd,id)
            enddo
            sigma(jd,kd)=sum
         enddo
      enddo
      return
      end
c      
c
c-----------------------------------------------------------------------
      subroutine newstate(ndime,finvr,btens,dgamma,svarn,svaro)
c-----------------------------------------------------------------------
c
c     Update elastic left Cauchy-Green tensor,inverse of the plastic
c     Right Cauchy-Green tensor and equivalent plastic strain,
c     and update current state varibales statn()
c
c
c     ndime  -->  number of dimensions
c     finvr  -->  inverse of the deformation gradient tensor
c     btens  -->  updated elastic left Cauchy-Green tensor
c     dgamma -->  incremental Von Mises equivalent plastic strain
c     svarn  -->  eqv. plastic strain and plastic strain (truss2) or CPinv tensor  
c     stato  -->  previous step converged statn
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension finvr(3,3),btens(3,3),cpiten(3,3),svarn(*),svaro(*)      
      
c
c     re-evaluate inverse of the plastic right Cauchy-Green tensor
c
      do id=1,ndime
         do jd=1,ndime
            cpiten(id,jd)=0.0
            do kd=1,ndime
               do ld=1,ndime
                cpiten(id,jd)=cpiten(id,jd)+
     &                     finvr(id,kd)*btens(kd,ld)*finvr(jd,ld)
               enddo
            enddo
         enddo
      enddo
c
c    Put cpiten into svarn to be available for next LOAD increment
c
      iposn=1
      do id=1,ndime
         do jd=id,ndime
            iposn=iposn+1
            svarn(iposn)=cpiten(id,jd)
         enddo
      enddo
c
c     Update equivalent plastic strain to be available for next LOAD increment
c 
      svarn(1)=svaro(1)+dgamma
c
      return
      end
c
c-----------------------------------------------------------------------
      subroutine addpres(ndime,press,sigma)
c-----------------------------------------------------------------------
c
c     Adds the pressure the the deviatoric stresses
c
c     ndime  -->  number of dimensions
c     press  -->  pressure
c     sigma  -->  Cauchy stress tensor
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension sigma(3,3)
c
c     Obtains the Cauchy stress from deviatoric and pressure
c     components using equation ???
c
      do id=1,ndime      
         sigma(id,id)=sigma(id,id)+press
      enddo
      return
      end
c
c-----------------------------------------------------------------------
      subroutine getheta(ngaus,vol0,vinc,theta)
c-----------------------------------------------------------------------
c
c     Obtains the volume ratio between the current and initial volumes
c
c     ngaus  -->  number of Gauss points
c     vol0   -->  initial volume
c     vinc   -->  determinant of Jacobian at each Gauss point
c     theta  -->  volume ratio
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension vinc(*)
c
c     First finds the total volume
c
      evol=0.0
      do ig=1,ngaus
         evol=evol+vinc(ig)
      enddo
c
c     Then finds the volume ratio
c
      theta=evol/vol0
      return
      end
c
c-----------------------------------------------------------------------
      subroutine cisotp(ndime,xlamb,xmu,ctens)
c-----------------------------------------------------------------------
c
c     Determines the spatially isotropic tensor c(i,j,k,l). Valid
c     for compressible neo-Hookean materials and all isotropic
c     materials at the initial configuation.
c
c     ndime  -->  number of dimensions
c     xlamb  -->  effective lambda coefficient
c     xmu    -->  effective mu coefficient
c     ctens  -->  fourth order tensor c(i,j,k,l)
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension ctens(3,3,3,3),delta(3,3)
      data ((delta(i,j),i=1,3),j=1,3) /1.,0.,0.,0.,1.,0.,0.,0.,1./
c
c     Evalutes c by using equation ???
c
      do i=1,ndime
         do j=1,ndime
            do k=1,ndime
               do l=1,ndime
                  ctens(i,j,k,l)=xlamb*delta(i,j)*delta(k,l)+
     &                             xmu*delta(i,k)*delta(j,l)+
     &                             xmu*delta(i,l)*delta(j,k)
               enddo
            enddo
         enddo
      enddo
      return
      end 
c
c-----------------------------------------------------------------------
      subroutine cdevia(ndime,xmu,detf,btens,ctens)
c-----------------------------------------------------------------------
c
c     Determines the elasticity tensor for nearly incompressible
c     neo-Hokean materials.
c
c
c     ndime  -->  number of dimensions
c     xmu    -->  effective mu coefficient
c     detf   -->  determinant of F
c     btens  -->  left Cauchy-Green tensor
c     ctens  -->  fourth order tensor c(i,j,k,l)
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension ctens(3,3,3,3),delta(3,3),btens(3,3)
      data ((delta(i,j),i=1,3),j=1,3) /1.,0.,0.,0.,1.,0.,0.,0.,1./
c
c     First finds the trace of b and the effective mu
c
      xm=xmu/(3.*detf**(5./3.))
      trace=0.0 
      do id=1,3
         trace=trace+btens(id,id)
      enddo
c
c     Evalutes c by using equation ???
c
      do i=1,ndime
         do j=1,ndime
            do k=1,ndime
               do l=1,ndime
                  ctens(i,j,k,l)=(2.*xm*trace/3.)*delta(i,j)*delta(k,l)+
     &                                   xm*trace*delta(i,k)*delta(j,l)+
     &                                   xm*trace*delta(i,l)*delta(j,k)-
     &                                      2.*xm*btens(i,j)*delta(k,l)-
     &                                      2.*xm*delta(i,j)*btens(k,l)
               enddo
            enddo
         enddo
      enddo
      return
      end
c
c-----------------------------------------------------------------------
      subroutine cvolum(ndime,press,ctens)
c-----------------------------------------------------------------------
c
c     Adds the volumetric component to the elasicity tensor for
c     nearly incompressible materials
c
c
c     ndime  -->  number of dimensions
c     press  -->  pressure
c     ctens  -->  fourth order tensor c(i,j,k,l)
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension ctens(3,3,3,3),delta(3,3)
      data ((delta(i,j),i=1,3),j=1,3) /1.,0.,0.,0.,1.,0.,0.,0.,1./
c
c     Finds cvol using equaiotn ???
c
      do i=1,ndime
         do j=1,ndime
            do k=1,ndime
               do l=1,ndime
                  ctens(i,j,k,l)=ctens(i,j,k,l)+
     &                           press*delta(i,j)*delta(k,l)-
     &                           press*delta(i,k)*delta(j,l)-
     &                           press*delta(i,l)*delta(j,k)
               enddo
            enddo
         enddo
      enddo
      return
      end 
c
c-----------------------------------------------------------------------
      subroutine cprinc(ndime,xlamb,xmu,stret,princ,sprin,ctens)
c-----------------------------------------------------------------------
c
c     Determines the constitutitve tangent modulus for materials
c     defined in principal directions.

c
c     ndime  -->  number of dimensions
c     xlamb  -->  effective lambda coefficient
c     xmu    -->  effective mu coefficient
c     stret  -->  stretches
c     princ  -->  principal directions
c     sprin  -->  principal stresses
c     ctens  -->  fourth order tensor c(i,j,k,l)
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension ctens(3,3,3,3),stret(3),princ(3,3),sprin(3)
c
c     Evalutes c by using equation (5.56), (5.57) and (5.61)
c
      do k=1,ndime
         do l=1,ndime
            do m=1,ndime
               do n=1,ndime
c
c      First the two first terms in equation (5.56)
c
                  sum=0.0
                  do i=1,ndime
                     do j=1,ndime
                        sum=sum+xlamb*princ(k,i)*princ(l,i)*princ(m,j)*
     &                                princ(n,j)
                     enddo
                     sum=sum+2.*(xmu-sprin(i))*princ(k,i)*princ(l,i)*
     &                                         princ(m,i)*princ(n,i)
                  enddo 
c
c     Then the last term. For the case where the stretches are equal
c     equation (5.57) combined with equation (5.61) is used.
c
                  do i=1,ndime
                     do j=1,ndime
                        if(j.eq.i) go to 10
                        sti=stret(i)**2
                        stj=stret(j)**2
                        if(abs(sti-stj).ge.1.e-5) then
                           val=(sprin(i)*stj-sprin(j)*sti)/(sti-stj)
                        else
                           val=xmu-sprin(j)
                        endif
                        sum=sum+val*princ(k,i)*princ(l,j)*
     &                             (princ(m,i)*princ(n,j)+
     &                              princ(m,j)*princ(n,i)) 
 10                  enddo
                  enddo
                  ctens(k,l,m,n)=sum
               enddo
            enddo
         enddo
      enddo
      return
      end 
c
c
c-----------------------------------------------------------------------
      subroutine cprinep(ndime,xmu,stret,princ,sprin,detf,
     &                  vnorm,dgamma,hparam,sprinn,ctens)
c-----------------------------------------------------------------------
c
c     Determines the constitutitve tangent modulus for materials
c     defined in principal directions.

c
c     ndime  -->  number of dimensions
c     xmu    -->   mu coefficient (mu/detf)
c     stret  -->  stretches
c     princ  -->  principal directions
c     sprin  -->  principal stresses
c     detf   -->  determinate of the deformation gradient
c     dgamma -->  incremental plastic strain
c     hparam -->  hardening parameter
c     sprinn -->  weighted (by sqrt(2/3)) norm of principal trial Kirchhoff stresses
c     ctens  -->  fourth order tensor c(i,j,k,l)
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension ctens(3,3,3,3),stret(3),princ(3,3),sprin(3),vnorm(3)
c
c     Evalutes ctens by using Eqns: (7.58) (7.63)
c
c     re-establish actual mu value
c
c    
c     Set up some constants
c      
      ep1=1.0-(2.0*xmu*dgamma/sprinn)
      ep2=(4.0*xmu*xmu/(3.0*xmu+hparam))
     &        -8.0*xmu*xmu*dgamma/(3.0*sprinn)
      ep1=ep1/detf
      ep2=ep2/detf
c     
      do k=1,ndime
         do l=1,ndime
            do m=1,ndime
               do n=1,ndime
c               
                  sum=0.0
                  do i=1,ndime
                     do j=1,ndime
                        sum=sum+(ep1*(-2.0*xmu/3.0)
     &                         -ep2*vnorm(i)*vnorm(j))*
     &                  princ(k,i)*princ(l,i)*princ(m,j)*princ(n,j)
                     enddo
                        sum=sum+2.0*(ep1*xmu-sprin(i))*
     &                  princ(k,i)*princ(l,i)*princ(m,i)*princ(n,i)
                  enddo
c
c     Then the last term. For the case where the stretches are equal
c     equation (x.xx) combined with equation (y.yy) is used.
c
                  do i=1,ndime
                     do j=1,ndime
                        if(j.eq.i) go to 10
                        sti=stret(i)**2
                        stj=stret(j)**2
                        if(abs(sti-stj).ge.1.e-5) then
                           val=(sprin(i)*stj-sprin(j)*sti)/(sti-stj)
                        else
                           val=xmu/detf-sprin(j)
                        endif
                        sum=sum+val*princ(k,i)*princ(l,j)*
     &                             (princ(m,i)*princ(n,j)+
     &                              princ(m,j)*princ(n,i)) 
 10                  enddo
                  enddo
                  ctens(k,l,m,n)=sum
               enddo
            enddo
         enddo
      enddo
      return
      end 
c
c-----------------------------------------------------------------------
      subroutine internal(ndime,nnode,lnods,ldgof,sigma,gradn,vinc,
     &                    resid,react)
c-----------------------------------------------------------------------
c
c     Obtains and assembles the internal equivalent forces     
c
c     ndime  -->  number of dimensions
c     nnode  -->  number of nodes
c     lnods  -->  element connectivities
c     ldgof  -->  nodal degrees of freedom
c     sigma  -->  Cauchy stresses
c     gradn  -->  shape function gradient
c     vinc   -->  elemental volume
c     resid  -->  residual forces 
c     react  -->  reactions
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension lnods(nnode),ldgof(ndime,*),sigma(3,3),react(*),
     &          gradn(ndime,nnode),resid(*)
c
c     Loops over nodes and degrees of freedom
c          
      do in=1,nnode
         ip=lnods(in)
         do id=1,ndime
            if=ldgof(id,ip)
c
c     Evaluates the component id at node ip of the internal force using
c     equation ???
c
            sum=0.0
            do jd=1,ndime
               sum=sum+sigma(id,jd)*gradn(jd,in)*vinc
            enddo
c
c     If the corresponding degree of freedom is active, assembles 
c     the force. Otherwise acumulates the value as a reaction
c
            if(if.gt.0) then
               resid(if)=resid(if)-sum
            else
               react(-if)=react(-if)+sum
            endif
         enddo
      enddo
      return
      end
c
c-----------------------------------------------------------------------
      subroutine kconst(ndime,nnode,lnods,ldgof,ctens,gradn,vinc,kprof,
     &                  stifd,stifp)
c-----------------------------------------------------------------------
c
c     Obtains and assembles the constitutive component of the
c     stiffness matrix
c
c     ndime  -->  number of dimensions
c     nnode  -->  number of nodes
c     lnods  -->  element connectivities
c     ldgof  -->  nodal degrees of freedom
c     ctens  -->  fourth order constitutive tensor
c     gradn  -->  shape function gradient
c     vinc   -->  elemental volume
c     kprof  -->  profile addresses
c     stifd  -->  diagonal stiffness matrix
c     stifp  -->  profile component of K
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension lnods(nnode),ldgof(ndime,*),ctens(3,3,3,3),
     &          gradn(ndime,nnode),kprof(*),stifd(*),stifp(*)
c
c     Loops over nodes and dimensions (rows)
c          
      do in=1,nnode
         ip=lnods(in)
         do id=1,ndime
            if=ldgof(id,ip)
            if(if.le.0) goto 10
c
c     Loops again over nodes and dimensions (columns)
c
            do jn=in,nnode
               jp=lnods(jn)
               do jd=1,ndime
                  if((in.eq.jn).and.(jd.lt.id)) goto 20
                  jf=ldgof(jd,jp)
                  if(jf.le.0) goto 20
c
c     Uses equation ??? to evaluate the constitutive component
c     of K in an indicial form
c
                  sum=0.0
                  do kd=1,ndime
                     do ld=1,ndime
                        sum=sum+gradn(kd,in)*ctens(id,kd,jd,ld)*
     &                          gradn(ld,jn)*vinc
                     enddo
                  enddo 
c
c     Assembles sum in the right place. First case: diagonal term.
c
                  if(jf.eq.if) then
                     stifd(if)=stifd(if)+sum
                  else
c
c     Then the off-diagonal terms into the profile.
c                        
                     jc=max(jf,if)
                     ir=min(jf,if)
                     lp=kprof(jc)-jc+ir+1                          
                     stifp(lp)=stifp(lp)+sum
                  endif
 20            enddo
            enddo
 10      enddo
      enddo
      return
      end
c
c-----------------------------------------------------------------------
      subroutine ksigma(ndime,nnode,lnods,ldgof,sigma,gradn,vinc,kprof,
     &                  stifd,stifp)
c-----------------------------------------------------------------------
c
c     Obtains and assembles the initial component of the stiffness matrix     
c
c     ndime  -->  number of dimensions
c     nnode  -->  number of nodes
c     lnods  -->  element connectivities
c     ldgof  -->  nodal degrees of freedom
c     sigma  -->  Cauchy stresses
c     gradn  -->  shape function gradient
c     vinc   -->  elemental volume
c     kprof  -->  profile addresses
c     stifd  -->  diagonal stiffness matrix
c     stifp  -->  profile component of K
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension lnods(nnode),ldgof(ndime,*),sigma(3,3),
     *          gradn(ndime,nnode),kprof(*),stifd(*),stifp(*)
c
c     Loops over nodes 
c          
      do in=1,nnode
         ip=lnods(in)
         do jn=in,nnode
            jp=lnods(jn)
c
c     Uses equation ??? to evaluate the inital component
c     of K in an indicial form
c
            sum=0.0
            do kd=1,ndime
               do ld=1,ndime
                  sum=sum+gradn(kd,in)*sigma(kd,ld)*
     &                    gradn(ld,jn)*vinc
               enddo
            enddo
c
c     Assembles sum in the right places
c 

            do id=1,ndime
               if=ldgof(id,ip)
               jf=ldgof(id,jp)
               if((if.le.0).or.(jf.le.0)) goto 10
c
c     First case: diagonal term.
c
               if(jf.eq.if) then
                  stifd(if)=stifd(if)+sum
               else
c
c     Then the off-diagonal terms into the profile.
c                        
                  jc=max(jf,if)
                  ir=min(jf,if)
                  lp=kprof(jc)-jc+ir+1                          
                  stifp(lp)=stifp(lp)+sum
               endif
 10         enddo
         enddo
      enddo
      return
      end
c
c-----------------------------------------------------------------------
      subroutine kvolume(ndime,nnode,ngaus,xkapp,vinc,elecd,elacd,lnods,
     &                  ldgof,kprof,stifd,stifp)
c-----------------------------------------------------------------------
c
c     Obtains and assembles the volumetric component of the stiffness 
c     matrix needed for nearly incompressible materials.    
c
c     ndime  -->  number of dimensions
c     nnode  -->  number of nodes
c     ngaus  -->  number of gauss poins
c     xkapp  -->  effective kappa value
c     vinc   -->  jacobian determinant per gauss point
c     elecd  -->  Cartesian derivatives per Gauss point
c     elacd  -->  average Cartesian derivatives
c     lnods  -->  element connectivities
c     ldgof  -->  nodal degrees of freedom
c     kprof  -->  profile addresses
c     stifd  -->  diagonal stiffness matrix
c     stifp  -->  profile component of K
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension lnods(nnode),ldgof(ndime,*),vinc(*),elacd(ndime,nnode),
     &          elecd(ndime,nnode,*),kprof(*),stifd(*),stifp(*)
c
c     First initilises the average cartesian derivaives
c
      do in=1,nnode
         do id=1,ndime
            elacd(id,in)=0.0
         enddo
      enddo
c
c     Loops over Gauss points and finds the current volume and average
c     Cartesian derivatives
c
      evol=0.0          
      do ig=1,ngaus
         evol=evol+vinc(ig)
         do in=1,nnode
            do id=1,ndime
               elacd(id,in)=elacd(id,in)+elecd(id,in,ig)*vinc(ig)
            enddo
         enddo
      enddo
c
c     Constructs the volumetric tangent matrix. first loops over rows.
c
      do in=1,nnode
         ip=lnods(in)
         do 10 id=1,ndime
            if=ldgof(id,ip)
            if(if.le.0) goto 10 
c
c     Loops over columns
c
            do jn=in,nnode
               jp=lnods(jn)
               do 20 jd=1,ndime
                  if((in.eq.jn).and.(jd.lt.id)) goto 20
                  jf=ldgof(jd,jp)
                  if(jf.le.0) goto 20
c
c     Finds the value to be assembled using equation ??? .
c     First case: diagonal term.
c
                  sum=xkapp*elacd(id,in)*elacd(jd,jn)/evol
                  if(jf.eq.if) then
                     stifd(if)=stifd(if)+sum
                  else
c
c     Then the off-diagonal terms into the profile.
c                        
                     jc=max(jf,if)
                     ir=min(jf,if)
                     lp=kprof(jc)-jc+ir+1                          
                     stifp(lp)=stifp(lp)+sum
                  endif
 20            continue
            enddo
 10      continue
      enddo
      return
      end
c
c------------------------------------------------------------------------------
      subroutine datri(al,au,ad,jp,neq,flg,jfile)                              
c------------------------------------------------------------------------------
c                                                                              
c.... triangular decomposition of a matrix stored in profile form              
c                                                                              
c.... input parameters                                                         
c         al(jp(neq)) - lower triangular part of matrix                        
c         au(jp(neq)) - upper part of triangular matrix                        
c         ad(neq)     - diagonals of triangular matrix                         
c         jp(neq)     - pointers to bottom of colums of al and au arrays       
c         neq         - number of equations to be solved                       
c         flg         - if true equations are unsymmetric                      
c                       if false equations are symmetric and calling           
c                       address of al may be same as that for au               
c                       (i.e., au and al share same memory)                    
c         jfile       - unit number for printed output of warning              
c                       messages.                                              
c.... output parameters                                                        
c         al(jp(neq)) - lower triangular factor of matrix                      
c         au(jp(neq)) - upper triangular factor of matrix                      
c         ad(neq)     - inverse of diagonal matrix in triangular factor        
c                                                                              
c------------------------------------------------------------------------------ 
      implicit double precision (a-h,o-z)
      logical flg
      dimension al(*),au(*),ad(*),jp(*) 
      data tol /1.e-7/
c 
c.... n.b.  tol should be set to approximate half-word precision. 
c.... loop through the columns to perform the triangular decomposition 
c 
      jd = 1 
      do j = 1,neq 
         jr = jd + 1 
         jd = jp(j) 
         jh = jd - jr 
         if(jh.gt.0) then 
            is = j - jh 
            ie = j - 1 
c 
c.... if diagonal is 0.0 compute a norm for singularity test 
c 
            if(ad(j).eq.0.0) call datest(au(jr),jh,daval) 
            do i = is,ie 
               jr = jr + 1 
               id = jp(i) 
               ih = min0(id-jp(i-1),i-is+1) 
               if(ih.gt.0) then 
                  jrh = jr - ih 
                  idh = id - ih + 1 
                  au(jr) = au(jr) - dot(au(jrh),al(idh),ih) 
                  if(flg) al(jr) = al(jr) - dot(al(jrh),au(idh),ih) 
               endif 
            enddo
         endif 
c 
c.... reduce the diagonal 
c 
         if(jh.ge.0) then 
            dd = ad(j) 
            jr = jd - jh 
            jrh = j - jh - 1 
            call dredu(al(jr),au(jr),ad(jrh),jh+1,flg  ,ad(j)) 
c 
c.... check for possible errors and print warnings 
c 
            if(abs(ad(j)).lt.tol*abs(dd))  write(jfile,2000) j 
            if(dd.lt.0.0.and.ad(j).gt.0.0) write(jfile,2001) j 
            if(dd.gt.0.0.and.ad(j).lt.0.0) write(jfile,2001) j 
            if(ad(j) .eq.  0.0)            write(jfile,2002) j
c 
c.... complete rank test for a 0.0 diagonal case 
c 
            if(dd.eq.0.0.and.jh.gt.0) then 
               if(abs(ad(j)).lt.tol*daval)   write(jfile,2003) j 
            endif 
         endif 
c 
c.... store reciprocal of diagonal 
c 
         if(ad(j).ne.0.0) ad(j) = 1./ad(j)  
      enddo 
      return 
c  
 2000 format(' Solver warning: loss of at least 7 digits in', 
     & ' reducing diagonal n. ',i5) 
 2001 format(' Solver warning: sign of diagonal changed when', 
     & ' reducing equation',i5) 
 2002 format(' Solver warning: reduced diagonal is zero for', 
     & ' equation',i5) 
 2003 format(' Solver warning: rank failure for zero unreduced', 
     & ' diagonal in equation',i5) 
      end 
c  
c------------------------------------------------------------------------------
      subroutine dasol(al,au,ad,b,u,jp,neq,jfile, energy)                        
c------------------------------------------------------------------------------
c                                                                              
c.... solution of equations stored in profile form                             
c.... coefficient matrix must be decomposed into its triangular                
c.... factors using datri before using dasol.                                  
c                                                                              
c.... input parameters                                                         
c         al(jp(neq)  - lower triangular factor of matrix                      
c         au(jp(neq)  - upper triangular factor of matrix                      
c                       (au and al have same calling address for               
c                        symmetric matrices)                                   
c         ad(neq)     - reciprocal of diagonal of triangular factor            
c         b(neq)      - right hand side vector in equations                    
c         jp(neq)     - pointer array to bottom of columns of al and au        
c         neq         - number of equations to be solved                       
c         jfile       - unit number for printed warning message.               
c         energy      - energy norm for equations (rhs * soln)                 
c                                                                              
c.... output parameter                                                         
c         u(neq)      - solution of equations                                  
c                                                                              
c------------------------------------------------------------------------------
      implicit double precision (a-h,o-z)
      dimension al(*),au(*),ad(*),b(*),jp(*),u(*)
c 
c.... find the first non zero entry in the right hand side 
c 
      do is = 1,neq 
         u(is)=b(is)
        if(b(is).ne.0.0) go to 200 
      enddo 
      write(jfile,2000) 
      return
c 
c.... reduce the right hand side 
c 
 200  if(is.lt.neq) then 
         do j = is+1,neq 
            jr = jp(j-1) 
            jh = jp(j) - jr
            u(j)=b(j) 
            if(jh.gt.0) then 
               u(j) = u(j) - dot(al(jr+1),u(j-jh),jh) 
            endif 
         enddo 
      endif 
c 
c.... multiply by inverse of diagonal elements 
c 
      energy = 0.0 
      do j = is,neq 
         bd = u(j) 
         u(j) = u(j)*ad(j) 
         energy = energy + bd*u(j) 
      enddo 
c 
c.... backsubstitution 
c 
      if(neq.gt.1) then 
         j = neq
         do while(j.gt.1) 
            jr = jp(j-1) 
            jh = jp(j) - jr 
            if(jh.gt.0) then 
               call colred(au(jr+1),u(j),jh, u(j-jh)) 
            endif 
            j = j - 1 
         enddo  
      endif 
      return
c 
 2000 format(' Solver warning: zero right-hand-side vector') 
      end 
c  
c------------------------------------------------------------------------------
      subroutine datest(au,jh,daval)                                           
c------------------------------------------------------------------------------
c                                                                              
c.... test for rank                                                            
c                                                                              
c.... inputs                                                                   
c                                                                              
c         au(j)   -    column of unreduced elements in array                
c         jh      -    number of elements in column                            
c                                                                              
c.... outputs                                                                  
c                                                                              
c         daval   -    sum of absolute values                                  
c                                                                              
c------------------------------------------------------------------------------
      implicit double precision (a-h,o-z)
      dimension au(jh) 
c
      daval = 0.0 
      do 100 j = 1,jh 
         daval = daval + abs(au(j)) 
 100  continue 
      return 
      end 
c 
c------------------------------------------------------------------------------
      double precision function dot(a,b,n)                                                    
c------------------------------------------------------------------------------
c                                                                              
c.... vector dot product                                                       
c                                                                              
c.... input parameters                                                         
c         a(n),b(n) - two vectors                                              
c         n         - length of vectors                                        
c.... ouput parameters                                                          
c         dot       - dot product of a and b                                   
c                                                                              
c------------------------------------------------------------------------------
c 
      implicit double precision (a-h,o-z)
      dimension a(*),b(*) 
      dot = 0.0 
      do i = 1,n 
         dot = dot + a(i)*b(i) 
      enddo 
      return 
      end 
c 
c------------------------------------------------------------------------------
      subroutine dredu(al,au,ad,jh,flg ,dj)                                   
c------------------------------------------------------------------------------
c                                                                              
c.... reduce diagonal element in triangular decomposition                      
c                                                                              
c.... input parameters                                                         
c         au(jh)   - column of upper triangular part of matrix                 
c         al(jh)   - row of lower triangular part of matrix                    
c         ad(jh)   - reciprocal of diagonals in triangular factors             
c         jh       - number of terms in vectors                                
c         flg      - if .true.  equations are unsymmetric                      
c                    if .false. equations are symmetric                        
c         dj       - diagonal in matrix to be factored                         
c.... output parameter                                                         
c         dj       - reduced diagonal of factor                                
c                                                                              
c------------------------------------------------------------------------------
c 
      implicit double precision (a-h,o-z)
      logical flg 
      dimension al(jh),au(jh),ad(jh) 
c
      do j = 1,jh 
         ud = au(j)*ad(j) 
         dj = dj - al(j)*ud 
         au(j) = ud 
      enddo
c 
c.... finish computation of column of al for unsymmetric matrices 
c 
      if(flg) then 
         do j = 1,jh 
            al(j) = al(j)*ad(j)  
         enddo 
      endif 
      return 
      end 
c  
c------------------------------------------------------------------------------
      subroutine colred(au,xj,nn, b)                                           
c------------------------------------------------------------------------------
c                                                                              
c.... columnwise reduction for backsubstitution                                
c                                                                              
c.... input parameters                                                         
c         au(nn)  - column of upper triangular factor                          
c         xj      - solution of j-th equation                                  
c         nn      - number of terms in current column                          
c.... output parameter                                                         
c         b(nn)   - vector being modified to solution vector                   
c                                                                              
c------------------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension au(*),b(*)
c 
      do n = 1,nn 
        b(n) = b(n) - au(n)*xj 
      enddo
      return 
      end
c
c-----------------------------------------------------------------------
      subroutine force(ndgof,dlamb,eload,tload,resid)
c-----------------------------------------------------------------------
c
c     Obtains the current value of the external forces
c
c     ndgof --> number of degrees of freedom
c     resid --> residual vector
c     eload --> nominal point load vector
c     tload --> totla load vector
c     dlamb --> load factor increment
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension resid(*),eload(*),tload(*)
c
c     Evaluates loads and new residuals. Sets tload equal to eload
c
      do id=1,ndgof
         tload(id)=eload(id)
         resid(id)=resid(id)+dlamb*eload(id)
      enddo
      return
      end
c
c-----------------------------------------------------------------------
      subroutine prescx(ndime,npoin,ldgof,pdisp,x0,x,xlamb)
c-----------------------------------------------------------------------
c
c     Imposes the current prescribed dispacements
c
c     npoin --> number of points
c     ldgof --> nodal degrees of freedom
c     pdisp --> prescribed displacements
c     x0    --> initial coordinates
c     x     --> current coordinates
c     xlamb --> current load factor
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension ldgof(ndime,*),pdisp(*),x(ndime,*),x0(ndime,*)
c
c     Interpolates current positions given lambda 
c
      do ip=1,npoin
         do id=1,ndime
            ig=ldgof(id,ip)
            if(ig.lt.0) x(id,ip)=x0(id,ip)+xlamb*pdisp(-ig)
         enddo
      enddo
      return
      end
c
c-----------------------------------------------------------------------
      subroutine update(ndime,npoin,ldgof,x,displ,eta)
c-----------------------------------------------------------------------
c
c     Updates the current positions according to the displacement
c     vector displ and the arc length scaling factor eta
c
c     ndime  --> number of dimensions
c     npoin  --> number of points
c     ldgof  --> nodal degrees of freedom
c     x      --> nodal coordinates
c     displ  --> displacement vector
c     resid  --> residual force
c     cload  --> current loads
c     eta    --> scaling factor
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension ldgof(ndime,*),x(ndime,*),displ(*)
c
c
c     update geometry and write out      
c      
      do ip=1,npoin
         do id=1,ndime
            if=ldgof(id,ip)
            if(if.gt.0) x(id,ip)=x(id,ip)+eta*displ(if)
         enddo
c         write(9,100) ip,ifix, x(1,ip),x(2,ip)
      enddo
      return
  100 format(2i5,2f12.6)      
      end 
      
c
c-----------------------------------------------------------------------           
      subroutine state_update(nstat,ngaus,nelem,statn,stato)
c-----------------------------------------------------------------------
c
c     nstat  -->  number of state variables
c     ngaus  -->  number of Gauss points
c     nelem  -->  gravity vector
c     statn  -->  eqv. plastic strain and plastic strain (truss2) or CPinv tensor
c     stato  -->  previous step converged statn
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension statn(nstat,ngaus,*),stato(nstat,ngaus,*)
c      
c     update state variables ready for next load increment
c
      do ie=1,nelem
         do igaus=1,ngaus
            do istat=1,nstat
               stato(istat,igaus,ie)=statn(istat,igaus,ie)
            enddo
         enddo
      enddo 
      return
      end 
c                       
c
c-----------------------------------------------------------------------
      subroutine arclen(incrm,ndgof,niter,arcln,displ,dispf,xincr,
     &                 xlamb,dlamb,afail,farcl)
c-----------------------------------------------------------------------
c
c     Implements the arc-length method to obtain the load factor
c
c     modifacation of book subroutine (Aug. 1998 RDW)
c
c     incrm --> load increment 
c     ndgof --> number of degrees of freedom
c     niter --> number of iterations
c     arcln --> arc length (negative if fixed value)
c     displ --> Newton-Raphson displacement vector (u)
c     dispf --> load component of the displacement vector
c     xincr --> total displacement over the load increment
c     xlamb --> load factor
c     dlamb --> load factor increment
c     afail --> false if quadratic has real roots, else true
c     farcl --> true if fixed arcln
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      logical afail,farcl
      dimension displ(*),dispf(*),xincr(*)
c
      afail=.false.
c
c     First obtains all the dot products required
c
      ufuf=0.0
      ufdx=0.0
      ufur=0.0
      urur=0.0
      urdx=0.0
      dxdx=0.0
      cos1=0.0
      cos2=0.0
      gamm1=0.0
      gamm2=0.0 
      gamma=0.0
c      
      do id=1,ndgof
         ufuf=ufuf+dispf(id)*dispf(id)
         urur=urur+displ(id)*displ(id)
         ufur=ufur+dispf(id)*displ(id)
c
c     For the first iteration set up 
c     (current Uf)X(last incr. total incremental displ.)
c     then zero total incremental displ. ready for current increment
c
         ufdx=ufdx+dispf(id)*xincr(id)
         if(niter.eq.1) then
           xincr(id)=0.0
c           
c     a 'patch' because K(inverse)*residual should not be
c     included in the update on the 1st. increment.
c
           
           displ(id)=0.0
         else
            urdx=urdx+displ(id)*xincr(id) 
            dxdx=dxdx+xincr(id)*xincr(id)
         endif
      enddo
c
c     set up arcln for first increment, first iteration
c
      if(.not.farcl) then
         if(incrm*niter.eq.1) arcln=sqrt(urur) 
      endif
c      
c     use Feng's method of finding first iteration 
c     gamma and the sign of gamma      
c
      if(niter.eq.1) then
         gamma=arcln/sqrt(ufuf)
         gamma=sign(gamma,ufdx)
      else
c
c     solves equation (7.82a) to find gamma
c
c     Obtains the coefficients for equation (7.82a)
c
         a1=ufuf
         a2=2.*(ufdx+ufur)
         a3=dxdx+(2.*urdx)+urur-(arcln*arcln)
c        
         discr=(a2*a2-4.*a1*a3)
         if(discr.lt.0.0) then
            write(6,100)incrm,niter,a1,a2,a3
            afail=.true.
            return
         endif
         discr=sqrt(discr)
         if(a2.lt.0.0) discr=-discr
         discr=-(a2+discr)/2.
         gamm1=discr/a1
         gamm2=a3/discr
c
c     Determines which of the two solutions is better. 
c     using Crisfields generalised cosine check
c
         gamma=gamm1      
         cos1=urdx+gamm1*ufdx
         cos2=urdx+gamm2*ufdx
         if(cos2.gt.cos1) gamma=gamm2
      endif
c      write(9,'(2i5/,(a12,2e15.8))')incrm,niter,
c     &                ' urdx ufdx ',urdx,ufdx,' cos1 gamm1 ',
c     &             cos1,gamm1,' cos2 gamm2 ',cos2,gamm2,
c     &            ' gamma ',gamma
c
c     Updates the displacements and the accumulated displcements
c
      do id=1,ndgof
         displ(id)=displ(id)+gamma*dispf(id)
         xincr(id)=xincr(id)+displ(id)
      enddo
c           do iii=1,ndgof
c              write(9,'(g10.3)') xincr(iii)
c           enddo

c
c     Updates the values of the increment of lambda and lambda
c
      dlamb=dlamb+gamma
      xlamb=xlamb+gamma
  100 format(/' Negative square root in arcln '/
     &       ' incrm = ',i5,' niter = ',i5/
     &       ' a1 = ',e15.8/' a2 = ',e15.8/' a3 = ',e15.8/)
      return
      end
c
c-----------------------------------------------------------------------
      subroutine checkr(incrm,niter,ndgof,negdf,xlamb,resid,eload,react,
     &                  rnorm)
c-----------------------------------------------------------------------
c
c     Obtains the residual norm given the residual vector, the current
c     vector of loads and the accumulated reactions
c
c     incrm --> load increment
c     niter --> Newton-Raphson iteration
c     ndgof --> number of degrees of freedom
c     negdf --> number of negative degrees of freedom
c     xlamb --> current load parameter value
c     resid --> residual force
c     eload --> nominal loads
c     react --> accumulated reactions
c     rnorm --> residual norm     
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension resid(*),eload(*),react(*)
c
c     Evaluates the residual norm
c
      rnorm=0.0
      fnorm=0.0
      enorm=0.0
      do id=1,ndgof
         rnorm=rnorm+resid(id)*resid(id)
         fnorm=fnorm+eload(id)*eload(id)
      enddo
      fnorm=fnorm*xlamb*xlamb
c
c     Finds the reaction component
c
      do id=1,negdf
         enorm=enorm+react(id)*react(id)
      enddo
      rnorm=sqrt(rnorm/(fnorm+enorm))
      write(6,100) incrm,niter,rnorm,xlamb
      write(9,100) incrm,niter,rnorm,xlamb
      return
c
 100  format(' Step: ',i5,' iteration: ',i3,' residual: ',g10.3,
     &       ' load factor: ',g12.5)
      end
c
c-----------------------------------------------------------------------
      subroutine search(ndgof,resid,displ,eta0,eta,rtu0,rtu)
c-----------------------------------------------------------------------
c
c     Implements the line search algorithm
c
c     ndgof --> number of degrees of freedom
c     resid --> residual force
c     displ --> displacement 
c     eta0  --> previous value of the parameter eta
c     eta   --> displacement factor eta
c     rtu0  --> initial dot product of r by u
c     rtu   --> current dot product of r by u
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension resid(*),displ(*) 
c
c     First evaluates the dot product of r by u
c
      rtu=0.0
      do id=1,ndgof
         rtu=rtu+resid(id)*displ(id)
      enddo
      if(rtu.eq.0.0) return
      rtu1=(rtu-rtu0*(1.-eta))/(eta*eta)
      alpha=rtu0/rtu1
      eta0=eta
c
c     Takes different action depending on the value of alpha. For
c     negative alpha obtains the root between (0,1). Otherwise finds
c     the position of the minimum, provided that this is smaller than 1.
c
      if(alpha.lt.0.) then
         q=(alpha-sqrt(alpha*(alpha-4.)))/2.
         eta=alpha/q
      else if(alpha.lt.2.) then
         eta=alpha/2.
      else
         eta=1.
         rtu=0.0
      endif
      return
      end 

c-----------------------------------------------------------
c     SUBROUTINE {init_mesh}
c-----------------------------------------------------------

      subroutine init_mesh(npoin,ndime,x,nnode,nelem,lnods, 
     &                     eltyp,name,ans_MAT)
c
c-----------------------------------------------------------------------
c
c     ndime  --> number of dimensions
c     nnode  --> number of nodes per element
c     npoin  --> number of points
c     nelem  --> number of elements
c     eltyp  --> element type used
c     x      --> current nodal coordinates
c     lnods  --> element connectivities
c     name   --> main part of the output file name (not currenctly used)
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      character*10 eltyp, exten
      character*80 title, name, ans_MAT*1
c
      dimension x(ndime,*),lnods(nnode,*)
      
c
c-----Write out the MATLAB files...!!
c      
      nzero=0
        if(ans_MAT.eq.'y'.or.ans_MAT.eq.'Y')then     
          call MATPLOT_output(ndime,nnode,npoin,nelem,eltyp,nzero,
     &                     x,lnods)      
        endif
      return
      end
c
c-----------------------------------------------------------------------
      subroutine output(ndime,nnode,ngaus,nstrs,npoin,nelem,eltyp,title,
     &                  icode,nincr,xlamb,x,lnods,ldgof,matno,stres,
     &                  eload,react,ikount,incout,arcln,nwant,iwant,
     &                  outfile,ans_MAT)
c
c-----------------------------------------------------------------------
c
c     Writes formatted output
c
c     ndime  --> number of dimensions
c     nnode  --> number of nodes per element
c     ngaus  --> number of Gauss points per element
c     nstrs  --> number of stress components
c     npoin  --> number of points
c     nelem  --> number of elements
c     eltyp  --> element type used
c     title  --> problem title
c     icode  --> boundary code
c     nincr  --> increment or step number
c     xlamb  --> current load parameter
c     x      --> current nodal coordinates
c     lnods  --> element connectivities
c     ldgof  --> degree of freeedom numbers per node
c     matno  --> material number
c     stres  --> Gauss point stresses
c     eload  --> nominal loads
c     react  --> reactions
c     ikount --> output counter
c     incout --> output increment
c     arcln  --> arclength
c     nwant  --> output node
c     iwant  --> output degree of freedom
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      character*10 eltyp
      character*80 title, outfile,ans_MAT*1
c
      dimension x(ndime,*),lnods(nnode,*),stres(nstrs,ngaus,*),icode(*),
     &          matno(*),eload(*),react(*),force(3),ldgof(ndime,*)
c
c     Writes the step number into the title, prints the title and the
c     element type
c 
      ikount=ikount+1
      if(ikount.eq.incout) then
c
c-----Write out the MATLAB files...!!
c
        if(ans_MAT.eq.'y'.or.ans_MAT.eq.'Y')     
     &     call MATPLOT_output(ndime,nnode,npoin,nelem,eltyp,nincr,
     &                         x,lnods)
c
        write(title(41:80),100) nincr,xlamb 
        write(12,'(a)') title
        write(12,'(a)') eltyp 
      endif
c
c     Writes the number of nodes and nodal coordinates
c
      if(ikount.eq.incout) write(12,'(i5)') npoin
      DO ip=1,npoin
         do id=1,ndime
            im=ldgof(id,ip)
            if(im.gt.0) force(id)=xlamb*eload(im)
            if(im.lt.0) force(id)=react(-im)
         enddo         
         if(ikount.eq.incout) then
            write(12,'(2i4,6e12.4)') ip,icode(ip),
     &       (x(id,ip),id=1,ndime),(force(id),id=1,ndime)
         endif
c
c         deflection and corresponding load output to 'flag.out'
c  
          if(ip.eq.nwant) then
             open(8,file='flag.out',status='unknown',form='formatted'
     &         , access='append')
             write(8,'(i5,1x,g15.8,1x,g15.8,1x,g10.3,1x,g10.3)')
     &       nincr,x(iwant,nwant),force(iwant),xlamb,arcln 
             close(8)
          endif
      ENDDO
c
c     Writes the number of elements and nodal connectivities
c
      if(ikount.eq.incout) then
      write(12,'(2i5)') nelem
      do ie=1,nelem
         write(12,'(16i5)') ie,matno(ie),(lnods(in,ie),in=1,nnode)
      enddo
c
c     Writes in the stresses per Gauss point
c
      jstrs=nstrs
      if(eltyp(1:6).eq.'truss2') then 
         jstrs=1
      endif
c         
      do ie=1,nelem
         do ig=1,ngaus
            write(12,'(i10,6g15.5)')ie,(stres(is,ig,ie),is=1,jstrs)
         enddo
      enddo
      endif
      if(ikount.eq.incout) ikount=0
      return
c
 100  format(' increment:',i4,', load:',g10.3) 
 101  format(' increment:',i4,', arcln:',g10.3)
c
       end
c
c
c-----------------------------------------------------------------------
      subroutine dump(title,eltyp,ndime,npoin,nnode,ngaus,nstrs,nstat,
     &               nelem,ndgof,negdf,nprs ,nprof,nmats,incrm,xlamb,
     &               nbpel,nnodb,ngaub,matyp,props,matno,lnods,x,x0,
     &               kprof,stifd,stifp,resid,eload,ldgof,icode,eledb,
     &               pdisp,vol0,elbdb,lbnod,press,xincr,dlamb,ikount,
     &               incout,itarget,iterold,nincr,miter,cnorm,searc,
     &               arcln,el0,nwant,iwant,stato)
c-----------------------------------------------------------------------
c
c     Dumps onto file all information required to restart the program
c
c     title --> program title
c     eltyp --> element type
c     ndime --> number of dimensions
c     npoin --> number of points
c     nnode --> number of nodes per element
c     ngaus --> number of Gauss points per element
c     nstrs --> number of stresses per Gauss point
c     nstat --> number of state variables
c     nelem --> number of elements
c     ndgof --> number of degrees of freedom
c     negdf --> number of fixed dof
c     nprs  --> number of prescribed coordinates
c     nprof --> number of entries in the profile of K
c     nmats --> number of materials
c     incrm --> increment number
c     xlamb --> current load factor
c     nbpel --> number of boundary elements
c     nnodb --> number of nodes per boundary element
c     ngaub --> number of gauss points per boundary element
c     matyp --> material types
c     props --> material properties
c     matno --> material number of each element
c     lnods --> element connectivities
c     x     --> nodal coordinates
c     x0    --> initial nodal coordinates
c     kprof --> profile addresses
c     stifd --> diagonal stiffness
c     stifp --> profile part of stiffness
c     resid --> residual force
c     eload --> nodal forces
c     ldgof --> degree of freedom numbers
c     icode --> nodal boundary codes
c     eledb --> element database
c     pdisp --> prescribed coordinates 
c     vol0  --> initial element volumes
c     elbdb --> boundary elements information
c     lbnod --> boundary elements nodal connectivities
c     press --> external applied pressures
c     xincr --> incremental displacements
c     dlamb --> incremental load factor (maybe from arclength)
c     ikount--> output counter
c     incount-> output increment
c     itarget-> target iterations per increment
c     iterold-> number of iterations at dumped increment 
c     nincr --> number of load increments
c     miter --> maximum number of iterations per increment
c     cnorm --> convergence norm
c     searc --> line search parameter (=0.0 means no line search)
c     arcln --> arc-length parameter  (=0.0 means no arc length)
c     el0   --> initial truss2 element lengths
c     nwant --> output node
c     iwant --> output degree of freedom 
c     stato --> previous increment state variables
c               eqv. plastic strain and plastic strain (truss2) or CPinv tensor 
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      character*80 title
      character*10 eltyp
c
      dimension x(ndime,npoin),x0(ndime,npoin),icode(npoin),
     &          ldgof(ndime,npoin)
      dimension lnods(nnode,nelem),eledb(ndime+1,nnode+1,ngaus),
     &          matno(nelem),vol0(nelem),elbdb(ndime,nnodb+1,ngaub),
     &          lbnod(nnodb,nbpel),press(nbpel),xincr(ndgof),el0(nelem),
     &          stato(nstat,ngaus,nelem)
      dimension stifd(ndgof),stifp(nprof),kprof(ndgof),eload(ndgof),
     &          pdisp(negdf),resid(ndgof)
      dimension props(8,nmats),matyp(nmats)
c
c     Rewinds the file and writes scalar variables
c
      rewind 13
      write(13,err=10) title,eltyp,ndime,npoin,nnode,ngaus,nstrs,nstat,
     &                 nelem,ndgof,negdf,nprs ,nprof,nmats,incrm,xlamb,
     &                 nbpel,nnodb,ngaub,dlamb,ikount,incout,itarget,
     &                 iterold,nincr,miter,cnorm,searc,arcln,
     &                 nwant,iwant
c
c     Writes arrays
c
      write(13,err=10) matyp,props,eledb
      write(13,err=10) x
      write(13,err=10) x0
      write(13,err=10) icode
      write(13,err=10) ldgof
      write(13,err=10) lnods
      write(13,err=10) matno
      write(13,err=10) stifd
      write(13,err=10) stifp
      write(13,err=10) kprof
      write(13,err=10) eload
      write(13,err=10) resid
      write(13,err=10) pdisp 
      write(13,err=10) vol0
      write(13,err=10) el0
      write(13,err=10) elbdb
      write(13,err=10) stato
      if(nbpel.gt.0) then
         write(13,err=10) lbnod
         write(13,err=10) press
      endif
      write(13,err=10) xincr     
c           do iii=1,ndgof
c              write(9,'(g10.3)') xincr(iii)
c           enddo
      return
c 
 10   write(6,100)
      stop
100   format(' Error writing restart file')
      end                 
c
c-----------------------------------------------------------------------
      subroutine restar1(title,eltyp,ndime,npoin,nnode,ngaus,nstrs,
     &                  nstat,nelem,ndgof,negdf,nprs ,nprof,nmats,
     &                  incrm,xlamb,nbpel,nnodb,ngaub,dlamb,ikount,
     &                  incout,itarget,iterold,nincr,miter,cnorm,
     &                  searc,arcln,nwant,iwant)
c-----------------------------------------------------------------------
c     reads from file all scalar information required to restart 
c     the program from the last converged position
c
c     title --> program title
c     eltyp --> element type
c     ndime --> number of dimensions
c     npoin --> number of points
c     nnode --> number of nodes per element
c     ngaus --> number of Gauss points per element
c     nstrs --> number of stresses per Gauss point
c     nelem --> number of elements
c     ndgof --> number of degrees of freedom
c     negdf --> number of fixed degrees of freedom
c     nprs  --> number of prescribed coordinates
c     nprof --> number of entries in the profile of K
c     nmats --> number of materials
c     incrm --> increment number
c     xlamb --> current load factor
c     nbpel --> number of boundary elements
c     nnodb --> number of nodes per boundary element
c     ngaub --> number of gauss points per boundary element
c     ikount--> output counter
c     incout-> output increment
c     itarget-> target iterations per increment
c     iterold-> number of iterations at dumped increment 
c     nincr --> number of load increments
c     miter --> maximum number of iterations per increment
c     cnorm --> convergence norm
c     searc --> line search parameter (=0.0 means no line search)
c     arcln --> arc-length parameter  (=0.0 means no arc length)
c     nwant  --> output node
c     iwant  --> output degree of freedom
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      character*80 title
      character*10 eltyp
c
c     Rewinds the file and reads scalar variables
c
      rewind 13
      read(13,err=10)title,eltyp,ndime,npoin,nnode,ngaus,nstrs,nstat,
     &               nelem,ndgof,negdf,nprs ,nprof,nmats,incrm,xlamb,
     &               nbpel,nnodb,ngaub,dlamb,ikount,incout,itarget,
     &               iterold,nincr,miter,cnorm,searc,arcln,nwant,iwant
c
c     reset output counter
c
      ikount=ikount-1
      return
c 
 10   write(6,100)
      stop
100   format(' Error reading restart file, in restart1')
      end
c
c-----------------------------------------------------------------------  
      subroutine restar2(ndime,npoin,nnode,ngaus,nstat,nelem,ndgof,
     &                  negdf,nprof,nmats,nnodb,ngaub,nbpel,matyp,
     &                  props,matno,lnods,x,x0,kprof,stifd,stifp,
     &                  resid,eload,ldgof,icode,eledb,pdisp,vol0,
     &                  elbdb,lbnod,press,xincr,el0,stato)
c----------------------------------------------------------------------- 
c
c     Reads from file all vector information required to restart 
c     the program from the last converged position
c
c     ndime --> number of dimensions
c     npoin --> number of points
c     nnode --> number of nodes per element
c     ngaus --> number of Gauss points per element
c     nstat --> number of state variables
c     nelem --> number of elements
c     ndgof --> number of degrees of freedom
c     negdf --> number of fixed degrees of freedom
c     nprof --> number of entries in the profile of K
c     nmats --> number of materials
c     nbpel --> number of boundary elements
c     nnodb --> number of nodes per boundary element
c     ngaub --> number of gauss points per boundary element
c     matyp --> material types
c     props --> material properties
c     matno --> material number of each element
c     lnods --> element connectivities
c     x     --> nodal coordinates
c     x0    --> initial nodal coordinates
c     kprof --> profile addresses
c     stifd --> diagonal stiffness
c     stifp --> profile part of stiffness
c     resid --> residual force
c     eload --> nodal forces
c     ldgof --> degree of freedom numbers
c     icode --> nodal boundary codes
c     eledb --> element database
c     pdisp --> prescribed coordinates
c     vol0  --> initial volume of each element
c     elbdb --> boundary elements information
c     lbnod --> boundary elements nodal connectivities
c     press --> external applied pressures
c     xincr --> incremental displacement 
c     el0   --> initial truss2 element lengths
c     stato --> previous stae variables
c               eqv. plastic strain and plastic strain (truss2) or CPinv tensor
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      dimension x(ndime,npoin),x0(ndime,npoin),icode(npoin),
     &          ldgof(ndime,npoin)
      dimension lnods(nnode,nelem),eledb(ndime+1,nnode+1,ngaus),
     &          matno(nelem),vol0(nelem),elbdb(ndime,nnodb+1,ngaub),
     &          lbnod(nnodb,nbpel),press(nbpel),xincr(ndgof),el0(nelem),
     &          stato(nstat,ngaus,nelem)
      dimension stifd(ndgof),stifp(nprof),kprof(ndgof),eload(ndgof),
     &          pdisp(negdf),resid(ndgof)
      dimension props(8,nmats),matyp(nmats)
c
c     Reads arrays
c
      read(13,err=10) matyp,props,eledb     
      read(13,err=10) x
      read(13,err=10) x0
      read(13,err=10) icode
      read(13,err=10) ldgof
      read(13,err=10) lnods
      read(13,err=10) matno
      read(13,err=10) stifd
      read(13,err=10) stifp
      read(13,err=10) kprof
      read(13,err=10) eload
      read(13,err=10) resid
      read(13,err=10) pdisp 
      read(13,err=10) vol0
      read(13,err=10) el0
      read(13,err=10) elbdb
      read(13,err=10) stato
      if(nbpel.gt.0) then
         read(13,err=10) lbnod
         read(13,err=10) press
      endif
      read(13,err=10) xincr 
c           do iii=1,ndgof
c              write(9,'(g10.3)') xincr(iii)
c           enddo
c      STOP
      return
c
 10   write(6,100)
      stop
100   format(' Error reading restart file, in restart2')
      end 
c                   
c-----------------------------------------------------------------------
      subroutine 
     &      MATPLOT_output(ndime,nnode,npoin,nelem,eltyp,nincr,
     &                     x,lnods)
c-----------------------------------------------------------------------
c
c     name   --> main part of the output file name, used for MATLAB files!
c
c-----------------------------------------------------------------------
c
      implicit double precision (a-h,o-z)
      character*10 eltyp, exten
      character*80 MATname, MATfile
      dimension x(ndime,*),lnods(nnode,*)
c
c-----Based upon the "incout" write out the mesh and results for MATLAB plotting
c 
      MATname='matplot'
      lname  = index(MATname, ' ')
      write(exten,'(i8)') nincr
      iext    = len(exten)
      do istart=1,iext
       if(exten(istart:istart).ne.' ')then
        do istop=istart,iext
         if(exten(istop:istop).eq.' ') goto 307
        enddo
       endif
      enddo
 307  continue
c
c-----Open a file for the  mesh on increment 0
c 
      if(nincr.eq.0) then
        MATfile=MATname(1:lname-1)//'_'//exten(istart:istop-1)//'.els'
        open(30, file = MATfile, status='unknown', form ='formatted')
        do ielem=1,nelem 
           write (30, 21) ielem, (lnods(inode, ielem),inode=1,nnode) 
        enddo 
      endif
c
c-----Open a file for the coords 
c
      MATfile=MATname(1:lname-1)//'_'//exten(istart:istop-1)//'.xyz'
      open(20,file=MATfile,status='unknown',form='formatted') 
c      
      do ip=1, npoin
         write(20, 11) ip, (x(j, ip), j=1,ndime)
      enddo 

c
  11  format(i6, 1x, 3(e12.4,1x))
  21  format(9i6) 
c     
      close(20)
      close(30)
      return
      end 
           