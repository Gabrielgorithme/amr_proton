from math import sin, pi
import matplotlib.pyplot as plt

R0 = 1.0                                    # unit = fm proton radius
L0 = 100.0                                  # unit = fm box size
K0 = 1.44                                   # unit = MV.fm e/(4 pi e0)

COARSE = 10.0                               # unit = fm coarse mesh size
FINE = R0/8                                 # unit = fm fine mesh size limit
TOL = 0.01                                  # refinement trigger (relative error)
TOL_COARSE = TOL/4                          # coarsening trigger, smaller to avoid flip-flop
STEPS = 60                                  # number of time steps

def trajectory(t):
    return L0/2 + 30*sin(2*pi*t/STEPS)      # oscillation between 20 and 80 fm

def potential(x, x0):
    r = abs(x - x0)
    if r >= R0:
        return K0/r                         # outside : 1/r
    else:
        return K0*(3*R0**2 - r**2)/(2*R0**3)    # inside : uniformly charged sphere

class node:
    def __init__(self, pos, value, base):
        self.pos = pos                      # node position
        self.value = value                  # node value
        self.base = base                    # coarse mesh node, never removed

class mesh:
    def __init__(self, length, coarse, fine, trigger):
        self.length = length                # mesh length
        self.coarse = coarse                # coarse mesh initial size
        self.fine = fine                    # fine mesh size limit
        self.trigger = trigger              # trigger for refinement
        self.func = None                    # function on the mesh
        self.nodes = []
        for i in range(0, round(self.length/self.coarse)+1):
            self.nodes.append(node(i*self.coarse, 0, True))
        self.count = len(self.nodes)

    def initialize(self, func):
        self.func = func
        for i in range(self.count):
            self.nodes[i].value = func(self.nodes[i].pos)

    def refine(self):
        flag = False
        new_nodes = []
        for i in range(self.count-1):       # interval [i, i+1]
            if self.trigger(self, i):
                middle = (self.nodes[i].pos + self.nodes[i+1].pos)/2
                new_nodes.append(node(middle, self.func(middle), False))
                flag = True
        self.nodes += new_nodes
        self.nodes.sort(key=lambda x: x.pos)
        self.count = len(self.nodes)
        return flag

    def coarsen(self):
        flag = False
        i = 1
        while i < self.count-1:
            if not self.nodes[i].base and self.removable(i):
                del self.nodes[i]           # merge [i-1, i] and [i, i+1]
                self.count -= 1
                flag = True
            i += 1                          # never remove 2 neighbours in one pass
        return flag

    def removable(self, node_index):
        left, middle, right = self.nodes[node_index-1], self.nodes[node_index], self.nodes[node_index+1]
        interpolation = left.value + (right.value - left.value)*(middle.pos - left.pos)/(right.pos - left.pos)
        return abs(middle.value - interpolation)/abs(middle.value) < TOL_COARSE

    def adapt(self, func):
        self.initialize(func)               # proton moved, update values
        while self.coarsen():
            pass
        while self.refine():
            pass

def evaluate_trigger(mesh, interval_index):
    left, right = mesh.nodes[interval_index], mesh.nodes[interval_index+1]
    if (right.pos - left.pos)/2 < mesh.fine:
        return False
    middle = (left.pos + right.pos)/2
    exact = mesh.func(middle)
    interpolation = (left.value + right.value)/2
    return abs(exact - interpolation)/abs(exact) > TOL     # straight line error at the middle

def uniform_peak(count, x0):
    step = L0/(count-1)                     # uniform mesh, same number of nodes
    return max(potential(i*step, x0) for i in range(count))


MESH = mesh(L0, COARSE, FINE, evaluate_trigger)
history = []                                # (t, x0, positions, values)

for t in range(STEPS+1):
    x0 = trajectory(t)
    MESH.adapt(lambda x : potential(x, x0))
    positions = [i.pos for i in MESH.nodes]
    values = [i.value for i in MESH.nodes]
    history.append((t, x0, positions, values))
    print(f"t = {t:2d}  x0 = {x0:6.2f} fm  nodes = {MESH.count:3d}  "
          f"peak AMR = {max(values):.3f} MV  peak uniform = {uniform_peak(MESH.count, x0):.3f} MV")

smallest = min(min(b - a for a, b in zip(h[2], h[2][1:])) for h in history)   # smallest interval used by AMR
uniform_count = round(L0/smallest)+1
print(f"exact peak : {potential(0, 0):.3f} MV")
print(f"uniform mesh with h = {smallest:.3f} fm : {uniform_count} nodes")
print(f"AMR mesh : {min(len(h[2]) for h in history)} to {max(len(h[2]) for h in history)} nodes")

# figure 1 : potential and mesh at 3 instants, full box (top) and zoom on the proton (bottom)
fig, axes = plt.subplots(2, 3, figsize=(16, 9))
for col, t in enumerate([0, STEPS//4, STEPS//2]):
    _, x0, positions, values = history[t]
    step = L0/(len(positions)-1)
    uniform_x = [i*step for i in range(len(positions))]
    exact_x = [i*L0/20000 for i in range(20001)]
    for row in range(2):
        ax = axes[row][col]
        ax.plot(exact_x, [potential(x, x0) for x in exact_x], color='grey', linewidth=0.8, label='exact')
        ax.plot(positions, values, 'o-', markersize=3, label=f'AMR ({len(positions)} nodes)')
        ax.plot(uniform_x, [potential(x, x0) for x in uniform_x], 's--', markersize=3, label=f'uniform ({len(positions)} nodes)')
        ticks = [p for p in positions if row == 0 or abs(p - x0) <= 5]
        ax.plot(ticks, [0] * len(ticks), '|',
                color='red',
                markersize=10,
                markeredgewidth=0.8,
                transform=ax.get_xaxis_transform(),
                clip_on=False)              # évite que les traits soient coupés par le cadre
        ax.set_xlabel('Position (fm)')
        ax.grid(which='major', linestyle='-', linewidth='0.5', color='black')
        ax.grid(which='minor', linestyle='-', linewidth='0.125', color='grey')
    axes[0][col].set_yscale('log')
    axes[0][col].set_title(f't = {t}, proton at x0 = {x0:.1f} fm')
    axes[0][col].legend()
    axes[1][col].set_xlim(x0 - 5, x0 + 5)   # zoom +/- 5 fm
    axes[1][col].set_ylim(0, 2.4)
    axes[1][col].set_title('zoom on the proton')
axes[0][0].set_ylabel('Potential (MV)')
axes[1][0].set_ylabel('Potential (MV)')
plt.tight_layout()
plt.savefig('AMR proton snapshots.png')

# figure 2 : mesh nodes in the (x, t) plane
plt.figure(figsize=(8, 6))
for t, x0, positions, values in history:
    plt.plot(positions, [t] * len(positions), '.', color='red', markersize=2)
plt.plot([h[1] for h in history], [h[0] for h in history], color='blue', linewidth=0.8, label='proton trajectory x0(t)')
plt.title('AMR mesh following the moving proton')
plt.xlabel('Position (fm)')
plt.ylabel('Time step')
plt.legend()
plt.savefig('AMR proton mesh vs time.png')

# figure 3 : number of nodes, AMR vs uniform
plt.figure(figsize=(8, 5))
plt.plot([h[0] for h in history], [len(h[2]) for h in history], 'o-', label='AMR')
plt.axhline(uniform_count, color='red', linestyle='--', label=f'uniform with h = {smallest:.3f} fm')
plt.yscale('log')
plt.title('Number of nodes')
plt.xlabel('Time step')
plt.ylabel('Nodes')
plt.legend()
plt.grid(which='major', linestyle='-', linewidth='0.5', color='black')
plt.savefig('AMR proton node count.png')

plt.show()
