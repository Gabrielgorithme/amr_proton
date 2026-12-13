from numpy import nan
import matplotlib.pyplot as plt

class node:
    def __init__(self, pos, value):
        self.pos = pos                      # node position
        self.value = value                  # node value

class mesh:
    def __init__(self, length, coarse, fine, trigger):
        self.length = length                # mesh length
        self.coarse = coarse                # coarse mesh initial size
        self.fine = fine                    # fine mesh size limit
        self.trigger = trigger              # trigger for refinement
        self.count = round(self.length/self.coarse)
        self.nodes = []
        for i in range(0, round(self.length/self.coarse)):
            self.nodes.append(node(i*self.coarse, nan))
        self.nodes[0].pos = 0.000244140625

    def initialize(self, func):
        for i in range(len(self.nodes)):
            self.nodes[i].value = func(self.nodes[i].pos)

    def refine(self):
        flag = False
        new_count = self.count
        for i in range(self.count):
            if self.trigger(self, i):
                self.nodes.append(node((self.nodes[i-1].pos + self.nodes[i].pos)/2, nan))
                flag = True
                new_count += 1
        self.count = new_count
        self.nodes.sort(key=lambda x: x.pos)
        return flag

def evaluate_trigger(mesh, node_index):
    if node_index == 0 or node_index == mesh.count-1:    
        return False
    else:
        try:
            left_derivative = (mesh.nodes[node_index].value - mesh.nodes[node_index-1].value) / (mesh.nodes[node_index].pos - mesh.nodes[node_index-1].pos)
            right_derivative = (mesh.nodes[node_index+1].value - mesh.nodes[node_index].value) / (mesh.nodes[node_index+1].pos - mesh.nodes[node_index].pos)
        except ZeroDivisionError as e:
            print(f"{node_index}::({mesh.nodes[node_index+1].pos}, {mesh.nodes[node_index].pos}, {mesh.nodes[node_index-1].pos}) -> {e}")
        if abs(left_derivative - right_derivative) > 5e-1 and abs(mesh.nodes[node_index].pos - mesh.nodes[node_index-1].pos) > mesh.fine:
            return True
    return False

MESH = mesh(3.0, 0.2, 0.01, evaluate_trigger)
MESH.initialize(lambda x : 1/x if x != 0 else nan)

flag  = True

while flag:
    flag = MESH.refine()
    for i in range(MESH.count):
        if MESH.nodes[i].value is nan:
            MESH.nodes[i].value = 1/MESH.nodes[i].pos

positions = [i.pos for i in MESH.nodes]
values = [i.value for i in MESH.nodes]

plt.plot(positions, values, 'o-')

ax = plt.gca()
ax.plot(positions, [0] * len(positions), '|',
        color='red',
        markersize=10,       # hauteur des traits
        markeredgewidth=0.8, # épaisseur des traits
        transform=ax.get_xaxis_transform(),
        clip_on=False)       # évite que les traits soient coupés par le cadre

plt.yscale('log')
plt.title('Adaptive Mesh Refinement on 1/x')
plt.xlabel('Position')
plt.ylabel('Value')
plt.grid(which='major', linestyle='-', linewidth='0.5', color='black')
plt.grid(which='minor', linestyle='-', linewidth='0.125', color='grey')
plt.show()