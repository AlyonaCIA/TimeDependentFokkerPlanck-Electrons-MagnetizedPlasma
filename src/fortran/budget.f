      subroutine count(ib, total)
c
c  Total number of electrons in the half loop held in phi(.,.,.,ib),
c  using the dual-cell weights that make each transport operator
c  telescope: energy (e(k+1)-e(k-1))/2, pitch angle (dmu(l)+dmu(l+1))/2,
c  column depth dtau with half weight at the symmetric loop top m=0.
c
      include 'fkrplk.h'
      common /ctau/ dtau(ntaumax), rlmbda2(ntaumax)
      common /ce/ de(nemax), beta2(0:nemax), e(-1:nemax+1)
      common /cmu/ dmu(-nmumax+1:nmumax), onmu2(-nmumax:nmumax),
     +     onmu22(-nmumax+1:nmumax), rb3g2(0:nemax), bconv(0:ntaumax)
      integer ib
      double precision total, wm, wl, wk, sl
      total = 0.d0
      do 1 m=0,ntau
         wm = dtau(1)
         if(m .eq. 0) wm = 0.5d0*dtau(1)
         do 2 l=-nmu,nmu
            if(l .eq. -nmu)then
               wl = 0.5d0*dmu(-nmu+1)
            elseif(l .eq. nmu)then
               wl = 0.5d0*dmu(nmu)
            else
               wl = 0.5d0*(dmu(l)+dmu(l+1))
            endif
            sl = 0.d0
            do 3 k=0,ne
               wk = 0.5d0*(e(k+1)-e(k-1))
               sl = sl + wk*phi(k,l,m,ib)
 3          continue
            total = total + wm*wl*sl
 2       continue
 1    continue
      return
      end


      subroutine fpstep(ii, jj, symloop)
c
c  One operator-split step phi(jj) -> phi(jj), recording the change in
c  particle number produced by each operator.  tauup loses particles
c  only through the footpoint, eup only through the low-energy edge;
c  bcup and muup should conserve and their entries measure the error.
c
      include 'fkrplk.h'
      logical symloop
      integer ii, jj
      double precision n0, n1, n2, n3, n4
      call count(jj, n0)
      call tauup(jj,ii,symloop)
      call count(ii, n1)
      call eup(ii,jj)
      call count(jj, n2)
      call bcup(jj,ii)
      call count(ii, n3)
      call muup(ii,jj)
      call count(jj, n4)
      btau = btau + (n0-n1)
      beng = beng + (n1-n2)
      bmir = bmir + (n3-n2)
      bmu  = bmu  + (n4-n3)
      bnow = n4
      return
      end


      subroutine check(ib, t, phimin, nneg)
c
c  Stop on a non-finite value; report the most negative value and the
c  number of negative entries so that positivity can be audited.
c
      include 'fkrplk.h'
      integer ib, nneg
      phimin = 0.
      nneg = 0
      do 1 m=0,ntau
         do 2 l=-nmu,nmu
            do 3 k=0,ne
               p = phi(k,l,m,ib)
               if(.not.(p .eq. p) .or. abs(p) .gt. huge(p))then
                  print*,'ERROR: non-finite phi at t=',t,' k,l,m=',k,l,m
                  stop 2
               endif
               if(p .lt. 0.)then
                  nneg = nneg + 1
                  phimin = min(phimin, p)
               endif
 3          continue
 2       continue
 1    continue
      return
      end
