import numpy as np
import matplotlib.pyplot as plt

R0 = 1e-15                                  # unit = m proton radius
L0 = 1e-13                                  # unit = m box size
e0 = 8.854187817e-12                        # unit = F/m vacuum permittivity
q0 = 1.602176634e-19                        # unit = C proton charge
x0 = L0/2                                   # unit = m particle position

class particle:
    def __init__(self, x, R):
        self.x = x                          # particle position
        self.R = R                          # particle radius

class cell:
    def __init__(self, h, phi, dirac):
        self.h = h                          # cell position
        self.phi = phi                      # potential value
        self.dirac = dirac                  # dirac ?

class amr_box:
    def __init__(self, L=L0, particle=particle(x0, R0)):
        self.particle = particle            # particle object
        self.L = L                          # box size
        self.maxcell = 5000                 # maximum cell size (maximun coarsening)
        self.mincell = 10                   # minimum cell size (maximum refinement)
        self.nbcells = self.maxcell + 3     # number of cells to keep track of
        self.mesh = []                      # subdivision positions of mesh

        for i in range(0, self.maxcell+1):
            self.mesh.append(cell(i*self.L/self.maxcell, 0, False))
        self.mesh.insert(0, cell(self.particle.x - self.particle.R, self.Potential_static_1D(self.particle.x - self.particle.R), True))
        self.mesh.insert(0, cell(self.particle.x + self.particle.R, self.Potential_static_1D(self.particle.x + self.particle.R), True))
        self.mesh.sort(key=lambda cell: cell.h)

    def Potential_static_1D(self, x):
        return (q0/e0)*(x*(self.L - x)/self.L)


def phi_1D(x,x0):
    #numpy compatible for x variable
    return 1/(np.abs(x-x0))

def Potential_expr_1D(box, index):
    if (box.mesh[index].dirac == True):
        return box.Potential_static_1D(box.mesh[index].h)
    else:
        hleft, hright, phi_left, phi_right = 0, 0, 0, 0
        if (index == 0):
            hleft = box.L/box.maxcell
            hright = box.mesh[index+1].h - box.mesh[index].h
            phi_right = box.mesh[index+1].phi
        elif (index == box.nbcells-1):
            hleft = box.mesh[index].h - box.mesh[index-1].h
            hright = box.L/box.maxcell
            phi_left = box.mesh[index-1].phi
        else:
            hleft = box.mesh[index].h - box.mesh[index-1].h
            hright = box.mesh[index+1].h - box.mesh[index].h
            phi_left = box.mesh[index-1].phi
            phi_right = box.mesh[index+1].phi
        phi = box.mesh[index].phi
        return (hright * phi_left + hleft * phi_right + phi * hleft * hright * (hleft + hright) / (2 * e0)) / (hleft + hright)



box = amr_box()
print(["{:.1e}".format(i.phi) for i in box.mesh])
for iter in range (100):
    next = []
    for node in range(len(box.mesh)):
        next.append(Potential_expr_1D(box, node))
    for node in range(len(box.mesh)):
        box.mesh[node].phi = next[node]
    del next
    print(["{:.1e}".format(i.phi) for i in box.mesh])

plt.plot([i.h for i in box.mesh], [i.phi for i in box.mesh], label=f'Iteration {iter+1}')
plt.xlabel('Position')
plt.ylabel('Potential')
plt.title('AMR Potential Evolution')
plt.legend()
plt.show()