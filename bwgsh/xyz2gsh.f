c
c     code by boschi & woodhouse (GJI, 2006). distribution from SPICE website/Lapo Boschi as of 08/2006
c
c     minor changes by thwbecker@post.harvard.edu
c
c     2026: double precision, arrays allocated at run time (no fixed
c     limits on lmax or the number of data points), the matrix A is no
c     longer stored, and the workspace passed to ylmv4 is the double
c     precision array (an undeclared single precision scalar was passed
c     before); coefficients are written with 15 digits
c
c---find expansion of xyz function over generalized (N=2 or N=4) or scalar spherical
c---harmonics (N=0) by solution of least squares problem. needed to express
c---maps of azimuthal anisotropy in terms of generalized s.h. coefficients.
c
c       CHANGED INPUT FORMAT
c
c       reads in lon lat dat    for scalar
c
c       and
c
c       lon lat e1 e2              for 2phi and 4phi
c
#include "prec.h"
      program xyz2gsh
      implicit double precision (a-h,o-z)
      character namein*1000,nameout*1000
      double precision, allocatable :: y(:),ypp(:),ytp(:),ypppp(:),
     &     ytppp(:),wkspc(:),xlons(:),xlats(:),dat(:),rowa(:),
     &     ata(:),x(:),dampcoef(:)
      integer*4 ldep_damp
      integer*8 ilata

      write(0,*)'lmax?'
      read *,lmax
      if(lmax.lt.0)stop 'lmax has to be >= 0'

      write(0,*)"term 0, 2, or 4?"
      read*,ialpha
      if(ialpha.eq.0)then
c     isotropic
         write(0,*)"input model?"
         read*,namein
         ncoef=(lmax+1)**2
      elseif(ialpha.eq.2.or.ialpha.eq.4)then
c     2phi/4phi
         if(ialpha.eq.2)then
            ncoef=(lmax-1)*(2*lmax+6)
            if(lmax.lt.2)then
               stop 'lmax needs to > 1 for 2phi'
            endif
         else
            ncoef=(lmax-3)*(2*lmax+10)
            if(lmax.lt.4)then
               stop 'lmax needs to > 3 for 4phi'
            endif
         endif
         write(0,*)"a1 a2 or a3 a4 input model?"
         read*,namein
      else
         stop "non-existing term"
      endif

      write(0,*)"output file?"
      read*,nameout
      write(0,*)"damping factor?"
      read*,damp
      write(0,*)"degree dependent damping (0/1)?"
      read*,ldep_damp
c
c     count the data points
c
      open(1,file=namein,status='old')
      npts=0
 10   continue
      read(1,*,end=11)xlon
      npts=npts+1
      goto 10
 11   continue
      rewind(1)
      if(npts.eq.0)stop 'no data'
c
c     allocate, sizes depend on lmax and the number of points
c
      ilata=(int(ncoef,8)*int(ncoef+1,8))/2
      lmx=max(lmax,4)
      allocate(y((lmx+1)**2),ypp((lmx-1)*(2*lmx+6)),
     &     ytp((lmx-1)*(2*lmx+6)),ypppp((lmx-3)*(2*lmx+10)),
     &     ytppp((lmx-3)*(2*lmx+10)),wkspc(9*(2*lmx+1)),
     &     xlons(npts),xlats(npts),dat(2*npts),rowa(ncoef),
     &     ata(ilata),x(ncoef),dampcoef(ncoef))
      do i=1,ilata
         ata(i)=0.d0
      enddo
      do i=1,ncoef
         x(i)=0.d0
      enddo
c
c     read the data and accumulate A^T A and A^T d
c
      ndat=0
      do ip=1,npts
         if(ialpha.eq.0)then
            read(1,*)xlons(ip),xlats(ip),dat(ndat+1)
            call ylmv4(xlats(ip),xlons(ip),lmx,y,ypp,ytp,ypppp,
     &           ytppp,wkspc)
            ndat=ndat+1
            call contribution_ata(y,dat(ndat),ncoef,ncoef,ilata,ata,x)
         else
            read(1,*)xlons(ip),xlats(ip),dat(ndat+1),dat(ndat+2)
            if(ialpha.eq.2)then
               dat(ndat+1)= -dat(ndat+1)
               dat(ndat+2)= -dat(ndat+2)
            endif
            call ylmv4(xlats(ip),xlons(ip),lmx,y,ypp,ytp,ypppp,
     &           ytppp,wkspc)
            if(ialpha.eq.2)then
               call contribution_ata(ypp,dat(ndat+1),ncoef,ncoef,ilata,
     &              ata,x)
               call contribution_ata(ytp,dat(ndat+2),ncoef,ncoef,ilata,
     &              ata,x)
            else
               call contribution_ata(ypppp,dat(ndat+1),ncoef,ncoef,
     &              ilata,ata,x)
               call contribution_ata(ytppp,dat(ndat+2),ncoef,ncoef,
     &              ilata,ata,x)
            endif
            ndat=ndat+2
         endif
      enddo
      close(1)
      if(ialpha.eq.0)then
         write(0,*)npts,' gridpoints read, scalar, ndat ',ndat
      else
         write(0,*)npts,' gridpoints read, 2phi or 4phi, ndat ',ndat
      endif
c
c     regularization
c
      k=0
      il0=ialpha
      damp_scale = dble(lmax)/2.0d0*(dble(lmax)/2.d0+1.0d0)
      do il=il0,lmax
         if(ialpha.eq.0)then
            immax=2*il+1
         else
            immax=2*(2*il+1)
         endif
         damp_fac = dble(il*(il+1))/damp_scale + 0.1d0
         do im=1,immax
            k=k+1
            dampcoef(k)= damp_fac
         enddo
      enddo
      k=0
      icount=0
      do ix=1,ncoef
         do iy=1,ix
            k=k+1
            if(iy.eq.ix)then
               icount=icount+1
               if(ldep_damp.ne.0)then
                  ata(k)=ata(k)+damp*dampcoef(icount)
               else
                  ata(k)=ata(k)+damp
               endif
            endif
         enddo
      enddo

      write(0,*)'using LAPACK Cholesky'
      call LAPACK_CFACTOR('U',ncoef,ata,nono)
      if(nono.ne.0)then
         write(0,*)'LAPACK factorization failed',nono
         stop
      endif
      call LAPACK_CSOLVER('U',ncoef,1,ata,x,ncoef,nono)
      if(nono.lt.0)then
         write(0,*)'LAPACK solve failed',nono
         stop
      endif
c
c     misfit, recomputing the rows of A
c
      truerms=0.d0
      realchisq=0.d0
      denom=0.d0
      ndat=0
      do ip=1,npts
         call ylmv4(xlats(ip),xlons(ip),lmx,y,ypp,ytp,ypppp,ytppp,wkspc)
         if(ialpha.eq.0)then
            call misfit_row(y,x,ncoef,dat(ndat+1),realchisq,truerms,
     &           denom)
            ndat=ndat+1
         elseif(ialpha.eq.2)then
            call misfit_row(ypp,x,ncoef,dat(ndat+1),realchisq,truerms,
     &           denom)
            call misfit_row(ytp,x,ncoef,dat(ndat+2),realchisq,truerms,
     &           denom)
            ndat=ndat+2
         else
            call misfit_row(ypppp,x,ncoef,dat(ndat+1),realchisq,truerms,
     &           denom)
            call misfit_row(ytppp,x,ncoef,dat(ndat+2),realchisq,truerms,
     &           denom)
            ndat=ndat+2
         endif
      enddo
      truerms=truerms/dble(ndat)
      varred=1.d0-realchisq/denom
      write(0,*)'NUMBER OF DATA:',ndat
      write(0,*)'CHI-SQUARE:',realchisq
      write(0,*)'RMS MISFIT OBTAINED:',truerms
      write(0,*)'VARIANCE REDUCTION:',varred
c
c     approximate norm
c
      xnorm = 0.d0
      do i=1,ncoef
         xnorm = xnorm + x(i)**2
      enddo
      xnorm = sqrt(xnorm)
      write(6,'(i1,1x,i4,1x,e12.4,1x,i8,1x,2(e20.7,1x),f10.7,1x,e20.7,
     &     1x,i1)')ialpha,lmax,damp,ndat,realchisq,truerms,varred,
     &     xnorm,ldep_damp
c
c     output
c
      open(2,file=nameout)
      write(2,*)lmax,ialpha
      write(2,'(5(e24.15))')(x(i),i=1,ncoef)
      close(2)
      end
c---------------------------------------------------------------------------
      subroutine misfit_row(rowa,x,ncoef,dat,chisq,absmis,denom)
c---- add the misfit of one datum, given the row of A, to the sums
      implicit double precision (a-h,o-z)
      dimension rowa(ncoef),x(ncoef)
      syn=0.d0
      do i=1,ncoef
         syn=syn+rowa(i)*x(i)
      enddo
      chisq=chisq+(syn-dat)**2
      absmis=absmis+abs(syn-dat)
      denom=denom+dat*dat
      return
      end
