c
c     gsh2xyz_fast: expansion of a (generalized) spherical harmonic
c     model on a regular grid, same input, output, and grid as gsh2xyz
c
c     gsh2xyz evaluates all basis functions with ylmv4 at every grid
c     point, which costs about lmax^2 per point. here, the sums over l
c     are done once per latitude ring (rotmx2 for each degree), and
c     the resulting Fourier series in longitude are evaluated along
c     the ring, so that the total cost is about lmax^3 for a global
c     grid. rotmx2 is called with the same N as in ylmv4, and the
c     results agree with gsh2xyz to rounding.
c
c     with the basis functions of ylmv4 (see xyz2gsh_quad.f), the
c     output for the 2phi term (sign as in gsh2xyz) is
c
c       e1 =  sum_m cos(m phi) sum_l c ( dp a1 + dm b1)
c           + sin(m phi) sum_l c (-dp a2 + dm b2)
c       e2 =  sum_m cos(m phi) sum_l c ( dp a2 + dm b2)
c           + sin(m phi) sum_l c ( dp a1 - dm b1)
c
c     with dp = d^l_2m, dm = d^l_2,-m, c = sqrt(2l+1)/(2 sqrt(pi)), and
c     the opposite sign for the 4phi term (N = 4)
c
c     written in 2026 with Claude, an AI assistant by Anthropic;
c     uses the ylmv4 conventions and rotmx2 by Boschi and Woodhouse
c
#include "prec.h"
      program gsh2xyz_fast
      implicit double precision (a-h,o-z)
      character namein*1000,nameout*1000
      double precision, allocatable :: cmod(:),xlats(:),xlons(:),
     &     cmp(:,:),smp(:,:),fc1(:),fs1(:),fc2(:),fs2(:),z1(:),z2(:),
     &     dmat(:,:)
c
c     input parameters, as in gsh2xyz
c
      write(0,*)"what input model?"
      read*,namein
      write(0,*)"what increment for grid?"
      read*,xincr
      write(0,*)"scale model by? (1 if no scale)"
      read*,scale
      open(1,file=namein,status='old')
      read(1,*)lmax,ialpha
      if((ialpha.ne.0).and.(ialpha.ne.2).and.(ialpha.ne.4))then
         print *,'ialpha read: ',ialpha
         stop "non-existing ialpha term"
      endif
      write(0,*)"maximum l=",lmax
      write(0,*)"interrupt expansion at l=? (-1 for default)"
      read*,lmaxuser
      if(lmaxuser.eq.-1)lmaxuser=lmax
      if(lmaxuser.gt.lmax)stop "cannot expand beyond lmax of the model"
      ncoef=ncoef_gsh_fast(lmax,ialpha)
      allocate(cmod(ncoef))
      read(1,*)(cmod(i),i=1,ncoef)
      close(1)
      lmax=lmaxuser
      do k=1,1000
         if(namein(k:k).eq.' ')goto 2
      enddo
 2    continue
      nameout=namein(1:k-1)//'.xyz'
c
c     grid, with the same loops as gsh2xyz so that the coordinates
c     are the same
c
      xtmp=xincr/2.d0
      nlat=0
      do xlat=-90.d0+xtmp,90.d0-xtmp,xincr
         nlat=nlat+1
      enddo
      nlon=0
      do xlon=0.d0,360.d0-xincr,xincr
         nlon=nlon+1
      enddo
      allocate(xlats(nlat),xlons(nlon))
      i=0
      do xlat=-90.d0+xtmp,90.d0-xtmp,xincr
         i=i+1
         xlats(i)=xlat
      enddo
      j=0
      do xlon=0.d0,360.d0-xincr,xincr
         j=j+1
         xlons(j)=xlon
      enddo
c
c     cos(m phi), sin(m phi)
c
      radian=57.295779513082321d0
      allocate(cmp(0:lmax,nlon),smp(0:lmax,nlon))
      do j=1,nlon
         phi=xlons(j)/radian
         do m=0,lmax
            cmp(m,j)=cos(dble(m)*phi)
            smp(m,j)=sin(dble(m)*phi)
         enddo
      enddo
      allocate(fc1(0:lmax),fs1(0:lmax),fc2(0:lmax),fs2(0:lmax),
     &     z1(nlon),z2(nlon),dmat(9,2*lmax+1))
c
c     rings
c
      open(2,file=nameout)
      do i=1,nlat
         xlat=xlats(i)
c     as in ylmv4, including the limit for the south pole
         theta=(90.d0-xlat)/radian
         if(theta.gt.3.14159265358979d0)theta=3.14159265358979d0
         call ring_fourier_coef(lmax,ialpha,theta,cmod,ncoef,dmat,
     &        fc1,fs1,fc2,fs2)
         call ring_eval(lmax,nlon,cmp,smp,fc1,fs1,z1)
         if(ialpha.ne.0)then
            call ring_eval(lmax,nlon,cmp,smp,fc2,fs2,z2)
         endif
         do j=1,nlon
            if(ialpha.eq.0)then
               write(2,*)xlons(j),xlat,z1(j)*scale
            else
               write(2,*)xlons(j),xlat,z1(j)*scale,z2(j)*scale
            endif
         enddo
      enddo
      close(2)
      end
c---------------------------------------------------------------------------
      subroutine ring_fourier_coef(lmax,ialpha,theta,cmod,ncoef,dmat,
     &     fc1,fs1,fc2,fs2)
c---- Fourier coefficients along one latitude ring, for the scalar
c---- field (fc1, fs1) or the two components of the 2phi or 4phi term
c---- (fc1, fs1 and fc2, fs2); rotmx2 is called with N = 0 for l < 2,
c---- N = 2 for l < 4, and N = 4 otherwise, as in ylmv4
      implicit double precision (a-h,o-z)
      dimension cmod(ncoef),dmat(9,2*lmax+1),fc1(0:lmax),fs1(0:lmax),
     &     fc2(0:lmax),fs2(0:lmax)
      data rr4pi/0.282094791773878d0/
      do m=0,lmax
         fc1(m)=0.d0
         fs1(m)=0.d0
         fc2(m)=0.d0
         fs2(m)=0.d0
      enddo
      if(ialpha.eq.0)then
         l0=0
         sgn=1.d0
      else
         l0=ialpha
         if(ialpha.eq.2)then
            sgn=1.d0
         else
            sgn=-1.d0
         endif
      endif
      do l=l0,lmax
         if(l.lt.2)then
            nmax=0
         elseif(l.lt.4)then
            nmax=2
         else
            nmax=4
         endif
         nrow=2*nmax+1
         call rotmx2(nmax,l,theta,dmat,nrow,2*lmax+1)
         c=rr4pi*sqrt(dble(2*l+1))
         if(ialpha.eq.0)then
c     row N = 0
            k0=l*l
            fc1(0)=fc1(0)+c*dmat_el(dmat,nrow,lmax,nmax+1,l+1)*cmod(k0+1)
            do m=1,l
               dd=c*dmat_el(dmat,nrow,lmax,nmax+1,l+1+m)
               fc1(m)=fc1(m)+dd*cmod(k0+2*m)
               fs1(m)=fs1(m)+dd*cmod(k0+2*m+1)
            enddo
         else
c     row N = ialpha
            irow=nmax+1+ialpha
            k0=2*l*l-2*ialpha*ialpha
            dp=sgn*c*dmat_el(dmat,nrow,lmax,irow,l+1)
            fc1(0)=fc1(0)+dp*cmod(k0+1)
            fc2(0)=fc2(0)+dp*cmod(k0+2)
            do m=1,l
               dp=sgn*c*dmat_el(dmat,nrow,lmax,irow,l+1+m)
               dm=sgn*c*dmat_el(dmat,nrow,lmax,irow,l+1-m)
               k=k0+4*m-1
               a1=cmod(k)
               a2=cmod(k+1)
               b1=cmod(k+2)
               b2=cmod(k+3)
               fc1(m)=fc1(m)+dp*a1+dm*b1
               fs1(m)=fs1(m)-dp*a2+dm*b2
               fc2(m)=fc2(m)+dp*a2+dm*b2
               fs2(m)=fs2(m)+dp*a1-dm*b1
            enddo
         endif
      enddo
      return
      end
c---------------------------------------------------------------------------
      double precision function dmat_el(dmat,nrow,lmax,i,j)
c---- element (i,j) of the rotmx2 output stored with leading dimension nrow
      implicit double precision (a-h,o-z)
      dimension dmat(*)
      dmat_el=dmat((j-1)*nrow+i)
      return
      end
c---------------------------------------------------------------------------
      subroutine ring_eval(lmax,nlon,cmp,smp,fc,fs,z)
c---- z(j) = sum_m fc(m) cos(m phi_j) + fs(m) sin(m phi_j)
      implicit double precision (a-h,o-z)
      dimension cmp(0:lmax,nlon),smp(0:lmax,nlon),fc(0:lmax),
     &     fs(0:lmax),z(nlon)
      do j=1,nlon
         s=0.d0
         do m=0,lmax
            s=s+fc(m)*cmp(m,j)+fs(m)*smp(m,j)
         enddo
         z(j)=s
      enddo
      return
      end
c---------------------------------------------------------------------------
      integer function ncoef_gsh_fast(lmax,ialpha)
c---- number of coefficients up to lmax, as ncoef_gsh in gsh2xyz.f
      integer lmax,ialpha
      if(ialpha.eq.0)then
         ncoef_gsh_fast=(lmax+1)**2
      elseif(ialpha.le.2)then
         ncoef_gsh_fast=(lmax-1)*(2*lmax+6)
      else
         ncoef_gsh_fast=(lmax-3)*(2*lmax+10)
      endif
      return
      end
