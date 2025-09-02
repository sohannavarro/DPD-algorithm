import matplotlib.pyplot as plt
import numpy as np
from collections import defaultdict
import os

plt.style.use('./mplstyle/science.mplstyle')
plt.rcParams.update({
    "text.usetex": False,
    "font.family": "STIXGeneral"
})

# Set up plot
plt.figure(figsize=(6, 4))
plt.xlabel("Time step (red. units)", fontsize=12)
plt.ylabel("|$k_BT$-1|", fontsize=12)
plt.title("Convergence of temperature with time step", fontsize=14)

# Extraction functions
def extract_dt(filename):
    return float(filename.split("_dt")[1].split(".dat")[0])

def extract_l(filename):
    return float(filename.split("_l")[1].split("_dt")[0])

# Files to process - with added ../statistics/ path
base_path = "../statistics/"
files = [
    os.path.join(base_path, "statistics_l0.5000_dt0.0010.dat"),
    os.path.join(base_path, "statistics_l0.5000_dt0.0100.dat"),
    os.path.join(base_path, "statistics_l0.5000_dt0.1000.dat"),
    os.path.join(base_path, "statistics_l0.5000_dt0.0500.dat"),
    os.path.join(base_path, "statistics_l0.5000_dt0.0050.dat"),
    os.path.join(base_path, "statistics_l0.5000_dt0.0200.dat"),
    os.path.join(base_path, "statistics_l0.5000_dt0.0400.dat"),
    os.path.join(base_path, "statistics_l0.6500_dt0.0050.dat"),
    os.path.join(base_path, "statistics_l0.6500_dt0.1000.dat"),
    os.path.join(base_path, "statistics_l0.6500_dt0.0100.dat"),
    os.path.join(base_path, "statistics_l0.6500_dt0.0010.dat"),
    os.path.join(base_path, "statistics_l0.6500_dt0.0500.dat"),
    os.path.join(base_path, "statistics_l0.6500_dt0.0200.dat"),
    os.path.join(base_path, "statistics_l0.6500_dt0.0400.dat")
]

# Verify files exist
for f in files:
    if not os.path.exists(f):
        print(f"Warning: File not found - {f}")

# Group data by l value
data = defaultdict(list)
for file in files:
    try:
        with open(file) as f:
            lines = f.readlines()
            if len(lines) > 1:  # Ensure there's at least 2 lines
                y_value = abs(float(lines[1].split()[6])-1)  # 7th column
                y_err = float(lines[1].split()[7])
                data[extract_l(file)].append((extract_dt(file), y_value, y_err))
    except Exception as e:
        print(f"Error reading {file}: {str(e)}")

# Visual settings
# colors = plt.cm.plasma(np.linspace(0, 1, len(data)))  # Color gradient
colors = ['k', 'r', 'g']
markers = ['o', 's', 'D', '^', 'v', 'p', '*', 'h', 'X']  # Distinct markers

# Plot each series
for (l, points), color, marker in zip(data.items(), colors, markers):
    if points:  # Only plot if we have data
        dts, ys, yerrs = zip(*sorted(points))  # Sort by dt
        plt.plot(dts, ys, 
                 color=color,
                 marker=marker,
                 markersize=5,
                 linestyle='-',
                 linewidth=1,
                 label=f'$\lambda$ = {l:.4f}')
#        plt.errorbar(dts, ys,
#                     yerr=yerrs,
#                     color=color,
#                     fmt=marker,
#                     capsize=4,
#                     linewidth=2,
#                     alpha=0.8)

plt.grid(True, alpha=0.3)
plt.legend(fontsize=10, frameon=True)
plt.xscale('log')  # Logarithmic for dt values
plt.yscale('log')
plt.tight_layout()
plt.savefig("temp_vs_dt.pdf", format='pdf', dpi=300, bbox_inches='tight')
plt.show()
