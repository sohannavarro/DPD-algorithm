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
   '../../gr.dat'
]

plt.figure()

for i, file_path in enumerate(file_paths):
    data = np.loadtxt(file_path)
    r = data[:, 0]  
    g = data[:, 1]
    plt.plot(r, g, label = 'g(r)')#, label=labels[i])

plt.title('Radial distribution function')
plt.xlabel('r*')
plt.ylabel('g(r)')
#plt.xlim(0, 1000)
plt.legend(frameon = True)

plt.savefig('gr_plot.pdf', format = 'pdf')
