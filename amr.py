import numpy as np

L = 1e-13           #unit = 10^-13 m box size
R0 = 1e-15          #unit = 10^-15 m proton radius
maxcell = L/10      # maximum cell size (maximun coarsening)
mincell = R0/10     # minimum cell size (maximum refinement)

def phi_1D(x,x0):
    #numpy compatible for x variable
    return 1/(np.abs(x-x0))

def Laplace_expr_1D(hleft, hright, phi_left, phi_right):
    ratio = (hleft - hright)/(hleft + hright)
    Dphi = phi_left - phi_right
    Sphi = phi_left + phi_right
    Shsq = hleft**2 + hright**2
    return 1/2*(Sphi + Dphi*ratio + 1/2*Shsq)

print (phi_1D(1,8))