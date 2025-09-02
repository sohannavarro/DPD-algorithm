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
   '../energies.dat'
]

plt.figure()

for i, file_path in enumerate(file_paths):
    data = np.loadtxt(file_path)
    steps = data[:, 0]  
    pot_en = data[:, 1]
    kin_en = data[:, 2]
    tot_en = data[:, 3]
    plt.plot(steps, pot_en, label = 'Potential energy')#, label=labels[i])
    plt.plot(steps, kin_en, label = 'Kinetic energy')
    plt.plot(steps, tot_en, label = 'Total energy')

plt.title('Energy evolution')
plt.xlabel('Steps')
plt.ylabel('Energy (reduced units)')
#plt.xlim(0, 1000)
plt.legend(frameon = True, loc = 'best')

plt.savefig('energy_plot.pdf', format = 'pdf')
