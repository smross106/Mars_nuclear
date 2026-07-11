import openmc
import numpy as np
import matplotlib.pyplot as plt

import os
os.environ['OPENMC_CROSS_SECTIONS'] = '/home/smross106/Documents/ProgramData/OpenMC/endfb-vii.1-hdf5/cross_sections.xml'

def run_calc(fuel_radius, reflector_thickness_radius=0.5):


    # =============================================================================
    # MATERIALS
    # =============================================================================
    enrichment = 0.97
    fuel = openmc.Material(name='UO2 Fuel')
    """  
    fuel.set_density('g/cm3', 5)
    fuel.add_nuclide('U235', 0.97)  # 97% enriched
    fuel.add_nuclide('U238', 0.03)
    fuel.add_element('O', 2.0)"""
    # Uranium oxide/tungsten cermet
    # 60%vol UO2 with density 10.97g/cm3 = 46.1%wt
    # 40%vol W with density 19.3g/cm3 = 53.95%wt
    # Average density 14.3g/cm2
    fuel.add_element('W',  53.95, 'wo')
    uranium_average_molar_weight = (235*enrichment) + (238 * (1-enrichment))
    weight_fraction_U = 0.461 * uranium_average_molar_weight / (uranium_average_molar_weight+32)
    weight_fraction_O = 0.461 * 32 / (uranium_average_molar_weight + 32)
    fuel.add_element('O', weight_fraction_O, 'wo')
    fuel.add_nuclide('U235', weight_fraction_U*enrichment, 'wo')
    fuel.add_nuclide('U235', weight_fraction_U * (1-enrichment), 'wo')

    fuel.set_density('g/cm3', 14.3)
    fuel.temperature = 2000#
    fuel.temperature = 900

    reflector = openmc.Material(name="BeO reflector")
    reflector.set_density('g/cm3', 1.7)
    reflector.add_element('Be', 1.0)
    reflector.add_element('O', 1.0)
    reflector.add_s_alpha_beta('c_Be_in_BeO')  # Thermal scattering



    materials = openmc.Materials([fuel, reflector])

    # =============================================================================
    # GEOMETRY
    # =============================================================================

    # Define surfaces
    aspect_ratio = 1.0
    fuel_radius = fuel_radius  # cm
    cladding_thickness = fuel_radius*reflector_thickness_radius  # cm

    core_sphere = openmc.Sphere(r=fuel_radius)              # Sphere at origin
    reflector_sphere = openmc.Sphere(r=fuel_radius+cladding_thickness, boundary_type='vacuum')

    core_region = -core_sphere
    reflector_region = +core_sphere & -reflector_sphere

    core_cell = openmc.Cell(fill=fuel, region=core_region)
    reflector_cell = openmc.Cell(fill=reflector, region=reflector_region)

    universe = openmc.Universe(cells=[core_cell, reflector_cell])
    geometry = openmc.Geometry(universe)

    # =============================================================================
    # SIMULATION SETTINGS
    # =============================================================================

    settings = openmc.Settings()
    settings.particles = 10000
    settings.batches = 100
    settings.inactive = 20

    settings.run_mode = 'eigenvalue'

    # Set neutron source in the fuel region
    source_region = openmc.stats.spherical_uniform(r_outer=fuel_radius)
    settings.source = openmc.IndependentSource(space=source_region)

    # Export model files and run
    model = openmc.Model(geometry, materials, settings)

    # Run OpenMC (returns path to statepoint file)
    statepoint_path = model.run(threads=12, output=False)

    sp = openmc.StatePoint(statepoint_path)
    keff = sp.keff
    print(f"Radius: {fuel_radius}cm; k-effective: {keff.nominal_value:.5f} ± {keff.std_dev:.5f}")

for i in range(10, 55, 5):
    run_calc(i)