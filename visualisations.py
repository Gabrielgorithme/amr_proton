import matplotlib.pyplot as plt
import numpy as np

m10 = np.linspace(0.000244140625, 3.000244140625, 10)
m100 = np.linspace(0.000244140625, 3.000244140625, 100)
m1000 = np.linspace(0.000244140625, 3.000244140625, 1000)

plt.plot(m1000, 1/m1000, label='1000 nodes')
plt.plot(m100, 1/m100, label='100 nodes', linestyle='--')
plt.plot(m10, 1/m10, label='10 nodes', linestyle=':')
plt.yscale('log')
plt.xlabel('m')
plt.ylabel('1/m')
plt.grid(which='major', linestyle='-', linewidth='0.5', color='black')
plt.grid(which='minor', linestyle='-', linewidth='0.125', color='grey')
plt.legend()
plt.show()