import numpy as np

R0 = 1e-15          # unit = m proton radius
L0 = 1e-13          # unit = m box size
x0 = L0/2           # unit = m particle position

class particle:
    def __init__(self, x, R):
        self.x = x                          # particule position
        self.R = R                          # particule radius

class cell:
    def __init__(self, h, phi, phipp):
        self.h = h                          # cell position
        self.phi = phi                      # potential value
        self.phipp = phipp                  # dirac ?

class amr_box:
    def __init__(self, L=L0, particule=particle(x0, R0)):
        self.particule = particule          # particule object
        self.L = L                          # box size
        self.maxcell = 10                   # maximum cell size (maximun coarsening)
        self.mincell = 10                   # minimum cell size (maximum refinement)
        self.mesh = []                      # subdivision positions of mesh

        for i in range(0, self.maxcell+1):
            self.mesh.append(cell(i*self.L/self.maxcell, 0, 0))
        self.mesh.insert(0, cell(particule.x - particule.R, 1, 1))
        self.mesh.insert(0, cell(particule.x + particule.R, 1, 1))
        self.mesh.sort(key=lambda cell: cell.h)


def phi_1D(x,x0):
    #numpy compatible for x variable
    return 1/(np.abs(x-x0))

def Laplace_expr_1D(box, index, phipp):
    if (index == 0):
        return None
    elif (index == box.maxcell):
        return None
    else:
        hleft = box.mesh[index].h - box.mesh[index-1].h
        hright = box.mesh[index+1].h - box.mesh[index].h
        phi_left = box.mesh[index-1].phi
        phi_right = box.mesh[index+1].phi
        phipp = box.mesh[index].phipp
        ratio = (hleft - hright)/(hleft + hright)
        return (phi_left*(1 + ratio) + phi_right*(1 - ratio) - hleft*hright*phipp)/2



box = amr_box()
for i in range(len(box.mesh)):
    print(f"{i} : {box.mesh[i].h}")