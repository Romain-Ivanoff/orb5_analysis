import matplotlib
matplotlib.use("pgf") # Must be called before importing pyplot
from numpy import *
from matplotlib.pyplot import *
#from matplotlib import *

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import matplotlib
matplotlib.use("pdf") 
rcParams.update({

    # Font appearance
    "font.family": "serif",
    "mathtext.fontset": "cm",

    # Font sizes
    "font.size": 8,
    "axes.labelsize": 8,
    "axes.titlesize": 8,
    "legend.fontsize": 7,
    "xtick.labelsize": 7,
    "ytick.labelsize": 7,

    # Tick appearance
    "xtick.direction": "in",
    "ytick.direction": "in",
    "xtick.top": True,
    "ytick.right": True,

    # IMPORTANT: minimum readable line widths
    "axes.linewidth": 0.6,
    "lines.linewidth": 1.0,

    # Vector font embedding
    "pdf.fonttype": 42,
    "ps.fonttype": 42,

    # Clean legends
    "legend.frameon": False,
})

# Final physical size in journal
fig_width = 3.35   # inches ≈ 85 mm
fig_height = 3.0

fig2, ax2 = plt.subplots(figsize=(fig_width, fig_height))

x = np.linspace(0,10,400)

ax2.plot(x, np.sin(x), label=r'$\sin x$')

ax2.set_xlabel(r'$x$')
ax2.set_ylabel(r'$y$')

ax2.legend()

fig2.tight_layout()

# Preferred for line plots
fig2.savefig("figure.pdf")

plt.show()