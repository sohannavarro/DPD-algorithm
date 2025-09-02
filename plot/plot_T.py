#!/usr/bin/python3
#
# plot_E_1e3.py
# Equilibrium Monte Carlo simulation of the 2D Ising model
# Ricard Rodriguez & Sohan Navarro - (c) GNU GPLv3 2024
#

import matplotlib.pyplot as plt
import numpy as np

# Plot appearance settings.
plt.style.use('./mplstyle/science.mplstyle')
plt.rcParams.update({
    "text.usetex": False,
    "font.family": "STIXGeneral"
})

file_paths = [
   '../temperatures.dat'
]

plt.figure()

for i, file_path in enumerate(file_paths):
    data = np.loadtxt(file_path)
    steps = data[:, 0]  
    temp = data[:, 1]
    plt.plot(steps, temp, label = 'Temperature')#, label=labels[i])

plt.hlines(1, 0, len(steps), colors='k', linestyles='--')
plt.ylim(0,2)
plt.title('Temperature evolution')
plt.xlabel('Steps')
plt.ylabel('Temperature (reduced units)')
#plt.ylim(1, 3)
plt.legend(frameon = True)

plt.savefig('temperature_plot.pdf', format = 'pdf')
