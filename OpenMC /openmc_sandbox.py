import openmc
import numpy as np
import matplotlib.pyplot

import os
os.environ['OPENMC_CROSS_SECTIONS'] = '/home/smross106/Documents/ProgramData/OpenMC/endfb-vii.1-hdf5/cross_sections.xml'


# =============================================================================
# MATERIALS
# =============================================================================

# UO2 fuel with 4.5% enrichment
fuel = openmc.Material(name='UO2 Fuel')
fuel.set_density('g/cm3', 10.4)
fuel.add_nuclide('U235', 0.045)  # 4.5% enriched
fuel.add_nuclide('U238', 0.955)
fuel.add_element('O', 2.0)
fuel.temperature = 900

# Zircaloy-4 cladding
clad = openmc.Material(name='Zircaloy-4')
clad.set_density('g/cm3', 6.55)
clad.add_element('Zr', 0.982)
clad.add_element('Sn', 0.015)
clad.add_element('Fe', 0.002)
clad.add_element('Cr', 0.001)
clad.temperature = 900

# Light water moderator with thermal scattering
water = openmc.Material(name='Light Water')
water.set_density('g/cm3', 1.0)
water.add_nuclide('H1', 2.0)
water.add_element('O', 1.0)
water.add_s_alpha_beta('c_H_in_H2O')  # Thermal scattering

# Create materials collection
materials = openmc.Materials([fuel, clad, water])
print("mats loaded")

# =============================================================================
# GEOMETRY
# =============================================================================

# Define surfaces
fuel_radius = 0.4096  # cm
clad_radius = 0.4750  # cm
pitch = 3.5          # cm (square lattice)

fuel_outer = openmc.ZCylinder(r=fuel_radius)
clad_outer = openmc.ZCylinder(r=clad_radius)

# Create square boundary
left = openmc.XPlane(-pitch/2, boundary_type='reflective')
right = openmc.XPlane(pitch/2, boundary_type='reflective')
bottom = openmc.YPlane(-pitch/2, boundary_type='reflective')
top = openmc.YPlane(pitch/2, boundary_type='reflective')

# Define regions using boolean operations
fuel_region = -fuel_outer
clad_region = +fuel_outer & -clad_outer
water_region = +clad_outer & +left & -right & +bottom & -top

# Create cells
fuel_cell = openmc.Cell(fill=fuel, region=fuel_region)
clad_cell = openmc.Cell(fill=clad, region=clad_region)
water_cell = openmc.Cell(fill=water, region=water_region)

# Create geometry
universe = openmc.Universe(cells=[fuel_cell, clad_cell, water_cell])
geometry = openmc.Geometry(universe)

print("geom loaded")

# =============================================================================
# SIMULATION SETTINGS
# =============================================================================

settings = openmc.Settings()
settings.particles = 10000
settings.batches = 100
settings.inactive = 20

# Set neutron source in the fuel region
source_region = openmc.stats.Box(
    [-fuel_radius, -fuel_radius, -1],
    [fuel_radius, fuel_radius, 1]
)
settings.source = openmc.IndependentSource(space=source_region)

# =============================================================================
# TALLIES
# =============================================================================


# Create tallies to get useful results
tallies = openmc.Tallies()

# Flux in each region
fuel_tally = openmc.Tally(name='fuel flux')
fuel_tally.filters = [openmc.CellFilter(fuel_cell)]
fuel_tally.scores = ['flux', 'nu-fission', 'absorption', 'heating']
tallies.append(fuel_tally)

clad_tally = openmc.Tally(name='clad flux')
clad_tally.filters = [openmc.CellFilter(clad_cell)]
clad_tally.scores = ['flux', 'absorption', 'heating']
tallies.append(clad_tally)

water_tally = openmc.Tally(name='water flux')
water_tally.filters = [openmc.CellFilter(water_cell)]
water_tally.scores = ['flux', 'absorption', 'heating']
tallies.append(water_tally)

# =============================================================================
# RUN SIMULATION
# =============================================================================

# Export model files and run
model = openmc.Model(geometry, materials, settings, tallies)

# Run OpenMC (returns path to statepoint file)
statepoint_path = model.run()

# Open statepoint and extract k-effective
sp = openmc.StatePoint(statepoint_path)
keff = sp.keff
print(f"k-effective: {keff.nominal_value:.5f} ± {keff.std_dev:.5f}")


# Load the results
sp = openmc.StatePoint('statepoint.100.h5')

# Basic information
print(f"k-effective = {sp.keff.nominal_value:.5f} ± {sp.keff.std_dev:.5f}")
