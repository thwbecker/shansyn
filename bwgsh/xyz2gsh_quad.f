c
c     xyz2gsh_quad: expansion of a scalar (term 0), 2phi (term 2), or
c     4phi (term 4) field on a regular global grid into the
c     (generalized) spherical harmonics of ylmv4, by quadrature
c
c     input and output formats are the same as for xyz2gsh (file
c     names are read as whole lines, so they may contain '/'):
c
c       input:  lon lat dat        for term 0
c               lon lat e1 e2      for terms 2 and 4
c       output: lmax term, then the coefficients, five per line
c
c     the grid has to be global and regular, with any order of the
c     lines: equally spaced longitudes covering 360 degrees (a repeated
c     column at 360 degrees is ignored), and equally spaced latitudes,
c     either cell centers, -90+dlat/2 ... 90-dlat/2 (Fejer's first
c     rule), or including the poles, -90 ... 90 (Clenshaw-Curtis rule)
c
c     the basis functions of ylmv4 are orthogonal on the sphere,
c     orthonormal for terms 2 and 4 under the inner product
c     int (c_pp c'_pp + c_tp c'_tp) dOmega, and with norm 1/2 for the
c     m > 0 scalar functions. the coefficients are therefore the
c     projections of the data onto the basis, computed with Fourier
c     sums along the latitude rings and rotmx2 for each ring and
c     degree. for a field that is band limited to lmax, this is exact
c     up to rounding as long as lmax <= (nlat-1)/2. unlike xyz2gsh,
c     there is no damping, and for data with power above lmax, the
c     result is the projection rather than a least squares fit.
c
c     written in 2026 with Claude, an AI assistant by Anthropic;
c     uses ylmv4 conventions and rotmx2 by Boschi and Woodhouse
c
#include "prec.h"
      program xyz2gsh_quad
      implicit double precision (a-h,o-z)
      character namein*1000,nameout*1000
      double precision, allocatable :: xlons(:),xlats(:),d1(:),d2(:),
     &     f1(:,:),f2(:,:),wlat(:),coef(:),cmp(:,:),smp(:,:),
     &     cs1(:),sn1(:),cs2(:),sn2(:),dmat(:,:)
      integer, allocatable :: ilat(:),ilon(:)
      logical poles

      write(0,*)'lmax?'
      read *,lmax
      write(0,*)"term 0, 2, or 4?"
      read*,ialpha
      if(ialpha.eq.0)then
         if(lmax.lt.0)stop 'lmax needs to be >= 0'
         ncoef=(lmax+1)**2
         nmx=0
      elseif(ialpha.eq.2)then
         if(lmax.lt.2)stop 'lmax needs to > 1 for 2phi'
         ncoef=(lmax-1)*(2*lmax+6)
         nmx=2
      elseif(ialpha.eq.4)then
         if(lmax.lt.4)stop 'lmax needs to > 3 for 4phi'
         ncoef=(lmax-3)*(2*lmax+10)
         nmx=4
      else
         stop "non-existing term"
      endif
      write(0,*)"input model?"
      read(*,'(a)')namein
      write(0,*)"output file?"
      read(*,'(a)')nameout
c
c     read the data
c
      open(1,file=namein,status='old')
      npts=0
 10   continue
      read(1,*,end=11)x
      npts=npts+1
      goto 10
 11   continue
      rewind(1)
      if(npts.eq.0)stop 'no data'
      allocate(xlons(npts),xlats(npts),d1(npts),d2(npts),
     &     ilat(npts),ilon(npts))
      do i=1,npts
         if(ialpha.eq.0)then
            read(1,*)xlons(i),xlats(i),d1(i)
            d2(i)=0.d0
         else
            read(1,*)xlons(i),xlats(i),d1(i),d2(i)
         endif
c     same sign convention as xyz2gsh
         if(ialpha.eq.2)then
            d1(i)=-d1(i)
            d2(i)=-d2(i)
         endif
      enddo
      close(1)
c
c     grid layout
c
      call grid_layout(npts,xlons,xlats,nlat,nlon,dlat,dlon,
     &     xlat0,xlon0,poles,ilat,ilon)
      write(0,'(a,i6,a,i6,a,f10.5,a,a)')' xyz2gsh_quad: grid nlat ',
     &     nlat,' nlon ',nlon,' dlat ',dlat,' registration ',
     &     merge('poles included','cell centers  ',poles)
      if(lmax.gt.(nlat-1)/2)then
         write(0,*)'xyz2gsh_quad: WARNING: quadrature is exact only',
     &        ' for lmax <= (nlat-1)/2 = ',(nlat-1)/2
      endif
      if(lmax.ge.nlon/2)then
         write(0,*)'xyz2gsh_quad: WARNING: lmax >= nlon/2, ',
     &        'longitudes are aliased'
      endif
      allocate(f1(nlat,nlon),f2(nlat,nlon))
      do i=1,npts
         if(ilon(i).gt.0)then
            f1(ilat(i),ilon(i))=d1(i)
            f2(ilat(i),ilon(i))=d2(i)
         endif
      enddo
c
c     weights for int dx, x = cos(theta), and cos/sin(m phi) tables
c
      allocate(wlat(nlat))
      call lat_quad_weights(nlat,poles,wlat)
      allocate(cmp(0:lmax,nlon),smp(0:lmax,nlon))
      pi=4.d0*atan(1.d0)
      dphi=2.d0*pi/dble(nlon)
      do j=1,nlon
         phi=xlon0*pi/180.d0+dble(j-1)*dphi
         do m=0,lmax
            cmp(m,j)=cos(dble(m)*phi)
            smp(m,j)=sin(dble(m)*phi)
         enddo
      enddo
c
c     projections, one latitude ring at a time
c
      allocate(coef(ncoef),cs1(0:lmax),sn1(0:lmax),cs2(0:lmax),
     &     sn2(0:lmax),dmat(2*nmx+1,2*lmax+1))
      do k=1,ncoef
         coef(k)=0.d0
      enddo
      do i=1,nlat
         xlat=xlat0+dble(i-1)*dlat
         theta=(90.d0-xlat)*pi/180.d0
c     rotmx2 uses pi = 3.14159265358979 and stops for larger theta;
c     at that value, it returns the exact theta = pi result
         if(theta.lt.0.d0)theta=0.d0
         if(theta.gt.3.14159265358979d0)theta=3.14159265358979d0
         w=wlat(i)*dphi
         call ring_fourier(nlat,nlon,lmax,i,f1,cmp,smp,cs1,sn1)
         if(ialpha.ne.0)then
            call ring_fourier(nlat,nlon,lmax,i,f2,cmp,smp,cs2,sn2)
         endif
         call ring_project(lmax,ialpha,nmx,theta,w,cs1,sn1,cs2,sn2,
     &        dmat,ncoef,coef)
      enddo
c     scalar functions with m > 0 have norm 1/2
      if(ialpha.eq.0)then
         do l=1,lmax
            do m=1,l
               k=l*l+2*m
               coef(k)=coef(k)*2.d0
               coef(k+1)=coef(k+1)*2.d0
            enddo
         enddo
      endif
c
c     output, as in xyz2gsh
c
      open(2,file=nameout)
      write(2,*)lmax,ialpha
      write(2,'(5(e24.15))')(coef(k),k=1,ncoef)
      close(2)
      end
c---------------------------------------------------------------------------
      subroutine grid_layout(npts,xlons,xlats,nlat,nlon,dlat,dlon,
     &     xlat0,xlon0,poles,ilat,ilon)
c---- determine the regular grid and the indices of the points;
c---- ilon = 0 marks points of a repeated column at xlon0+360
      implicit double precision (a-h,o-z)
      dimension xlons(npts),xlats(npts)
      integer ilat(npts),ilon(npts)
      logical poles
      integer, allocatable :: icount(:,:)
      xlat0=xlats(1)
      xlatmax=xlats(1)
      xlon0=xlons(1)
      xlonmax=xlons(1)
      do i=2,npts
         xlat0=min(xlat0,xlats(i))
         xlatmax=max(xlatmax,xlats(i))
         xlon0=min(xlon0,xlons(i))
         xlonmax=max(xlonmax,xlons(i))
      enddo
c     smallest positive distance to the first row and column
      dlat=1.d30
      dlon=1.d30
      do i=1,npts
         if(xlats(i)-xlat0.gt.1.d-9)dlat=min(dlat,xlats(i)-xlat0)
         if(xlons(i)-xlon0.gt.1.d-9)dlon=min(dlon,xlons(i)-xlon0)
      enddo
      if((dlat.gt.1.d29).or.(dlon.gt.1.d29))then
         write(0,*)'grid_layout: need more than one latitude and longitude'
         stop
      endif
      nlat=nint((xlatmax-xlat0)/dlat)+1
      nlon=nint(360.d0/dlon)
      tol=1.d-3
      if(abs(dble(nlon)*dlon-360.d0).gt.tol*dlon)then
         write(0,*)'grid_layout: longitude spacing ',dlon,
     &        ' does not divide 360'
         stop
      endif
      if((abs(xlat0+90.d0).lt.tol*dlat).and.
     &     (abs(xlatmax-90.d0).lt.tol*dlat))then
         poles=.true.
      elseif((abs(xlat0+90.d0-dlat/2.d0).lt.tol*dlat).and.
     &        (abs(xlatmax-90.d0+dlat/2.d0).lt.tol*dlat))then
         poles=.false.
      else
         write(0,*)'grid_layout: latitudes ',xlat0,xlatmax,
     &        ' do not cover the globe with spacing ',dlat
         stop
      endif
      if(abs(dble(nlat-1)*dlat-(xlatmax-xlat0)).gt.tol*dlat)
     &     stop 'grid_layout: irregular latitudes'
      allocate(icount(nlat,nlon))
      icount=0
      do i=1,npts
         rl=(xlats(i)-xlat0)/dlat
         rm=(xlons(i)-xlon0)/dlon
         if((abs(rl-nint(rl)).gt.tol).or.(abs(rm-nint(rm)).gt.tol))then
            write(0,*)'grid_layout: point off the grid ',xlons(i),
     &           xlats(i)
            stop
         endif
         ilat(i)=nint(rl)+1
         ilon(i)=nint(rm)+1
         if(ilon(i).eq.nlon+1)then
c     repeated column at xlon0 + 360
            ilon(i)=0
         elseif(ilon(i).gt.nlon)then
            write(0,*)'grid_layout: longitude range exceeds 360'
            stop
         else
            icount(ilat(i),ilon(i))=icount(ilat(i),ilon(i))+1
         endif
      enddo
      do i=1,nlat
         do j=1,nlon
            if(icount(i,j).ne.1)then
               write(0,*)'grid_layout: grid node ',i,j,
     &              ' given ',icount(i,j),' times'
               stop
            endif
         enddo
      enddo
      deallocate(icount)
      return
      end
c---------------------------------------------------------------------------
      subroutine lat_quad_weights(n,poles,w)
c---- weights for int_{-1}^{1} g(x) dx, x = cos(theta), on n
c---- equiangular nodes: Clenshaw-Curtis with the poles, theta_k =
c---- k pi/(n-1), or Fejer's first rule, theta_k = (k+1/2) pi/n
      implicit double precision (a-h,o-z)
      dimension w(n)
      logical poles
      pi=4.d0*atan(1.d0)
      if(poles)then
         nint1=n-1
         jmax=nint1/2
         do k=0,nint1
            theta=pi*dble(k)/dble(nint1)
            s=0.d0
            do j=1,jmax
               if(2*j.eq.nint1)then
                  b=1.d0
               else
                  b=2.d0
               endif
               s=s+b/(4.d0*dble(j)*dble(j)-1.d0)*cos(2.d0*dble(j)*theta)
            enddo
            w(k+1)=(1.d0-s)/dble(nint1)
            if((k.gt.0).and.(k.lt.nint1))w(k+1)=2.d0*w(k+1)
         enddo
      else
         jmax=n/2
         do k=0,n-1
            theta=pi*(dble(k)+0.5d0)/dble(n)
            s=0.d0
            do j=1,jmax
               s=s+cos(2.d0*dble(j)*theta)/(4.d0*dble(j)*dble(j)-1.d0)
            enddo
            w(k+1)=2.d0/dble(n)*(1.d0-2.d0*s)
         enddo
      endif
      return
      end
c---------------------------------------------------------------------------
      subroutine ring_fourier(nlat,nlon,lmax,i,f,cmp,smp,cs,sn)
c---- cs(m) = sum_j f(i,j) cos(m phi_j), sn(m) = sum_j f(i,j) sin(m phi_j)
      implicit double precision (a-h,o-z)
      dimension f(nlat,nlon),cmp(0:lmax,nlon),smp(0:lmax,nlon),
     &     cs(0:lmax),sn(0:lmax)
      do m=0,lmax
         cs(m)=0.d0
         sn(m)=0.d0
      enddo
      do j=1,nlon
         fij=f(i,j)
         do m=0,lmax
            cs(m)=cs(m)+fij*cmp(m,j)
            sn(m)=sn(m)+fij*smp(m,j)
         enddo
      enddo
      return
      end
c---------------------------------------------------------------------------
      subroutine ring_project(lmax,ialpha,nmx,theta,w,cs1,sn1,cs2,sn2,
     &     dmat,ncoef,coef)
c---- add the contribution of one latitude ring to the projections,
c---- with the basis functions and coefficient order of ylmv4:
c----
c---- scalar, per l and m: A (cos), and for m > 0 B (sin), with
c----   y = c d^l_0m cos(m phi), c d^l_0m sin(m phi)
c---- terms 2 and 4, per l and m: a1, a2, and for m > 0 b1, b2, with
c---- dp = d^l_Nm, dm = d^l_N,-m, N = 2 or 4, and (ypp, ytp) =
c----   a1: (-c dp cos, -c dp sin)    a2: ( c dp sin, -c dp cos)
c----   b1: (-c dm cos,  c dm sin)    b2: (-c dm sin, -c dm cos)
c---- where c = sqrt(2l+1)/(2 sqrt(pi))
      implicit double precision (a-h,o-z)
      dimension cs1(0:lmax),sn1(0:lmax),cs2(0:lmax),sn2(0:lmax),
     &     dmat(2*nmx+1,2*lmax+1),coef(ncoef)
      data rr4pi/0.282094791773878143d0/
      if(ialpha.eq.0)then
         l0=0
      else
         l0=ialpha
      endif
      irow=2*nmx+1
      do l=l0,lmax
         call rotmx2(nmx,l,theta,dmat,2*nmx+1,2*lmax+1)
         c=rr4pi*sqrt(dble(2*l+1))*w
         if(ialpha.eq.0)then
            k0=l*l
            coef(k0+1)=coef(k0+1)+c*dmat(1,l+1)*cs1(0)
            do m=1,l
               dd=c*dmat(1,l+1+m)
               coef(k0+2*m)  =coef(k0+2*m)  +dd*cs1(m)
               coef(k0+2*m+1)=coef(k0+2*m+1)+dd*sn1(m)
            enddo
         else
            k0=2*l*l-2*ialpha*ialpha
            dp=c*dmat(irow,l+1)
            coef(k0+1)=coef(k0+1)-dp*(cs1(0)+sn2(0))
            coef(k0+2)=coef(k0+2)+dp*(sn1(0)-cs2(0))
            do m=1,l
               dp=c*dmat(irow,l+1+m)
               dm=c*dmat(irow,l+1-m)
               k=k0+4*m-1
               coef(k)  =coef(k)  -dp*(cs1(m)+sn2(m))
               coef(k+1)=coef(k+1)+dp*(sn1(m)-cs2(m))
               coef(k+2)=coef(k+2)-dm*(cs1(m)-sn2(m))
               coef(k+3)=coef(k+3)-dm*(sn1(m)+cs2(m))
            enddo
         endif
      enddo
      return
      end
