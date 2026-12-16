      subroutine bfield(s,b,dbds)
c
c  Returns the logarithmic derivative of the magnetic field 
c  dbds=dlnB/ds and magnetic field strength b 
c  at a given spatial position s.
c
c  B = b0*(1 + (rm-1)*s**2/xc**2), so that B(xc) = rm*b0.
c  b0, rm and xc come from common /phys/ (fkrplk.h).
c
      include 'fkrplk.h'
      b = b0*(1. + (rm-1.)*(s**2)/xc**2 )
      dbds = 2.*s*(rm-1.) / ( xc**2 + (rm-1.)*s**2 )
      return 
      end

      block data physdef
      include 'fkrplk.h'
      data rho0, xc, b0, rm, delta /1.0e11, 1.0e9, 100.0, 2.0, 5.0/
      end
