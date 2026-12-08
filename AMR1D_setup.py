from numpy import nan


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

    def initialize(self, func):
        for i in range(len(self.nodes)):
            self.nodes[i].value = func(self.nodes[i].pos)

    def refine(self):
        flag = True
        new_nodes = self.nodes.copy()
        new_count = self.count
        for i in range(self.count):
            if self.trigger(self, i):
                new_nodes.insert(i, node((new_nodes[i].pos + new_nodes[i+1].pos)/2, nan))
                new_count += 1
        if new_count == self.count:
            flag = False
        self.nodes = new_nodes
        self.count = new_count
        return flag

def evaluate_trigger(mesh, node_index):
    if node_index == 0 or node_index == mesh.count-1:    
        return False
    else:
        left_derivative = (mesh.nodes[node_index].value - mesh.nodes[node_index-1].value) / (mesh.nodes[node_index].pos - mesh.nodes[node_index-1].pos)
        right_derivative = (mesh.nodes[node_index+1].value - mesh.nodes[node_index].value) / (mesh.nodes[node_index+1].pos - mesh.nodes[node_index].pos)
        print(left_derivative, right_derivative, abs(left_derivative - right_derivative),mesh.nodes[node_index-1].pos , mesh.nodes[node_index].pos, mesh.nodes[node_index+1].pos)
        if abs(left_derivative - right_derivative) > 1e-3 and abs(mesh.nodes[node_index].pos - mesh.nodes[node_index-1].pos) > mesh.fine:
            return True
    return False

MESH = mesh(3.0, 0.2, 0.001, evaluate_trigger)
MESH.initialize(lambda x : 1/x if x != 0 else nan)

flag  = True

print(MESH.count)
print([i.pos for i in MESH.nodes])

while flag:
    flag = MESH.refine()
    for i in range(MESH.count):
        if MESH.nodes[i].value == nan and MESH.nodes[i].pos != 0:
            MESH.nodes[i].value = 1/MESH.nodes[i].pos
        else:
            MESH.nodes[i].value = nan
