import numpy as np

L = 1e-13 #unit = 10^-3 
R0 = 0.01 

def phi_1D(x,x0):
    return 1/(np.maximum((x-x0),R0))

print (phi_1D(1,8))