import numpy as np
import matplotlib.pyplot as plt

from softpotato.geometry import PlanarGeometry
from softpotato.grid import Uniform1DMesh
from softpotato.reactions import ButlerVolmer, Species
from softpotato.techniques import simulate

ox = Species("O", diffusivity=1e-9, bulk_concentration=0)
red = Species("R", diffusivity=1e-9, bulk_concentration=1)
species = [ox, red]
kinetics = ButlerVolmer(k0=1e-3, alpha=0.5, E0=0, n=1)
geometry = PlanarGeometry(area=1e-4)
grid = Uniform1DMesh(x_min=0, x_max=1e-5, n_points=101)

# Chronopotentiometry
from softpotato.techniques import Chronopotentiometry
tech = Chronopotentiometry(1e-4, 10)
#sim = simulate(tech, species, geometry, kinetics=kinetics)
#sim.plot()
#plt.show()


i0_vals = np.logspace(-9, 0)
E = []
for i_app in i0_vals:
    tech = Chronopotentiometry(i_app, 10000)
    sim = simulate(tech, species, geometry, kinetics=kinetics, grid=grid)
    E.append(sim.E[-1])

plt.figure()
plt.plot(i0_vals, E, "-o")
plt.ylabel("$E$ / V")
plt.xlabel("$i$ / A")
plt.xscale("log")
plt.grid(alpha=0.5)
plt.savefig("CP.png", dpi=300)
plt.show()



