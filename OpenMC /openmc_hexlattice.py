import openmc
import matplotlib.pyplot as plt
import gc

import os

from sipbuild.generator.python_slots import reflected_slot

os.environ['OPENMC_CROSS_SECTIONS'] = '/home/smross106/Documents/ProgramData/OpenMC/endfb-vii.1-hdf5/cross_sections.xml'


def make_hex_pin_reactor(fuel_type="UO2", coolant_type="H2O", reflector_type="BeO", reflector_thickness=1.5,  ring_count=5, enrichment=0.97, hex_pitch=2.5, pin_size=1.0, clad_thickness=0.129):

    if hex_pitch < (pin_size+clad_thickness)*2:
        print("Pitch too small to fit fuel pins")
        return()

    fuel = openmc.Material(name='fuel')
    if fuel_type=="UO2":
        fuel.add_element('U', 1.0, enrichment=enrichment*100)
        fuel.add_element('O', 2.0)
        fuel.set_density('g/cm3', 10.0)
        fuel.temperature = 1650
    elif fuel_type=="UC":
        fuel.add_element('U', 1.0, enrichment=enrichment*100)
        fuel.add_nuclide('C0', 2.0)
        fuel.set_density('g/cm3', 10.0)
        fuel.temperature = 1650

    moderator = openmc.Material(name='moderator')
    moderator.add_nuclide('C0', 1.0)
    moderator.set_density('g/cm3', 2)

    clad = openmc.Material(name="Zircaloy-4")
    clad.set_density("g/cm3", 6.55)
    clad.add_element("Zr", 0.982)
    clad.add_element("Sn", 0.015)
    clad.add_element("Fe", 0.002)
    clad.add_element("Cr", 0.001)

    coolant = openmc.Material(name='coolant')
    if coolant_type=="H2O":
        coolant.add_element('H', 2.0)
        coolant.add_element('O', 1.0)
        coolant.set_density('g/cm3', 1.0)
        coolant.add_s_alpha_beta('c_H_in_H2O')
        coolant.temperature = 500 + 273
        clad.temperature = 600 + 273
    elif coolant_type == "HeXe":
        # HeXe with 40g/mol average molecular weight
        # https://doi.org/10.1016/j.ijhydene.2020.11.255
        # Assumed pressure 7MPa, temperature of 800C
        coolant.add_element('He', 0.717)
        coolant.add_element('Xe', 0.283)
        coolant.set_density('g/cm3', 0.03138)
        coolant.temperature = 800 + 273
        clad.temperature = 900 + 273
    elif coolant_type == "He":
        # Assumed pressure 7MPa, temperature of 800C
        coolant.add_element('He', 1.0)
        coolant.set_density('g/cm3', 0.001569)
        coolant.temperature = 800 + 273
        clad.temperature = 900 + 273
    elif coolant_type == "Li":
        # Liquid lithium at 1350K [from RSMASS-D parameters]
        # Properties https://ntrs.nasa.gov/api/citations/19680018893/downloads/19680018893.pdf
        coolant.add_element('Li', 1.0)
        coolant.set_density('g/cm3', 1.3)
        coolant.temperature = 1350
        clad.temperature = 1350


    reflector = openmc.Material(name='reflector')
    if reflector_type=="BeO":
        reflector.set_density('g/cm3', 3.4)
        reflector.add_element("Be", 1.0)
        reflector.add_element("O", 1.0)
        reflector.add_s_alpha_beta('c_Be_in_BeO')

    materials = openmc.Materials((fuel, moderator, coolant, reflector, clad))

    reactor_radius = ring_count * hex_pitch
    reactor_height = reactor_radius*2

    bottom_zplane = openmc.ZPlane(z0=-reactor_height/2)
    top_zplane = openmc.ZPlane(z0=reactor_height/2)

    coolant_bottom_zplane = openmc.ZPlane(z0=-1.1 * reactor_height/2)
    coolant_top_zplane = openmc.ZPlane(z0=1.1 * reactor_height / 2)

    reflector_bottom_zplane = openmc.ZPlane(z0=-1.2*reflector_thickness * reactor_height/2, boundary_type='vacuum')
    reflector_top_zplane = openmc.ZPlane(z0=1.2*reflector_thickness * reactor_height / 2, boundary_type='vacuum')


    def create_fuel_hex():
        fuel_surf = openmc.ZCylinder(r=pin_size)
        clad_surf = openmc.ZCylinder(r=clad_thickness+pin_size)

        fuel_region = -fuel_surf & -top_zplane & +bottom_zplane
        clad_region = +fuel_surf & -clad_surf & -top_zplane & +bottom_zplane

        # Cells
        fuel_cell = openmc.Cell(fill=fuel, region=fuel_region)
        clad_cell = openmc.Cell(fill=clad, region=clad_region)

        hexagon = openmc.model.HexagonalPrism(
            edge_length=hex_pitch,  # Length of one hexagon side (cm)
            orientation='y'
        )
        hexagon_cell = openmc.Cell(region=+clad_surf & -hexagon & -top_zplane & +bottom_zplane, fill=coolant)

        hex_unit_universe = openmc.Universe(cells=[fuel_cell, clad_cell, hexagon_cell])

        return(hex_unit_universe)


    hex_universe = create_fuel_hex()

    hex_lattice = openmc.HexLattice()
    hex_lattice.center = [0.0, 0.0]
    hex_lattice.pitch = [hex_pitch]              # Single pitch value for hex
    hex_lattice.orientation = 'y'           # Flat-to-flat along y-axis

    hex_rings = []
    for i in range(ring_count):
        #print(ring_count, ring_count-i)
        hex_rings.append([hex_universe]*(ring_count-i)*6)
    hex_rings.append([hex_universe])        # Center pin

    hex_lattice.universes = hex_rings

    coolant_outer_surf = openmc.ZCylinder(r=hex_pitch*(ring_count+1))
    reflector_outer_surf = openmc.ZCylinder(r=hex_pitch*(ring_count+1)*reflector_thickness, boundary_type='vacuum')

    coolant_outer_region = -coolant_outer_surf & -coolant_top_zplane & +coolant_bottom_zplane
    coolant_top_region = -coolant_outer_surf & -coolant_top_zplane & +top_zplane
    coolant_bottom_region = -coolant_outer_surf & -bottom_zplane & +coolant_bottom_zplane

    reflector_outer_region = -reflector_outer_surf & +coolant_outer_surf & -reflector_top_zplane & +reflector_bottom_zplane
    reflector_top_region = -reflector_outer_surf & -reflector_top_zplane & +coolant_top_zplane
    reflector_bottom_region = -reflector_outer_surf & -coolant_bottom_zplane & +reflector_bottom_zplane

    coolant_outer_cell = openmc.Cell(region=coolant_outer_region, fill=coolant)
    coolant_top_cell = openmc.Cell(region=coolant_top_region, fill=coolant)
    coolant_bottom_cell = openmc.Cell(region=coolant_bottom_region, fill=coolant)

    reflector_outer_cell = openmc.Cell(region=reflector_outer_region, fill=reflector)
    reflector_top_cell = openmc.Cell(region=reflector_top_region, fill=reflector)
    reflector_bottom_cell = openmc.Cell(region=reflector_bottom_region, fill=reflector)

    hex_lattice.outer = openmc.Universe(cells=[coolant_outer_cell])

    assembly_cell = openmc.Cell(fill=hex_lattice, region=coolant_outer_region)

    universe = openmc.Universe(cells=[assembly_cell,
                                      coolant_outer_cell, coolant_top_cell, coolant_bottom_cell,
                                      reflector_outer_cell, reflector_top_cell, reflector_bottom_cell])
    geometry = openmc.Geometry(universe)

    #ax1 = geometry.plot(color_by="material", legend=True,
    #                    colors={fuel:"red", coolant:"blue", reflector:"green", moderator:"black", clad:"cyan"},
    #                    basis="xy", pixels=2**18)
    #ax2 = geometry.plot(color_by="material", legend=True,
    #              colors={fuel: "red", coolant: "blue", reflector: "green", moderator: "black", clad: "cyan"},
    #              basis="yz", width=[50, 50], pixels=2**18)
    #plt.show()


    settings = openmc.Settings()
    settings.particles = 10000
    settings.batches = 100
    settings.generations_per_batch = 1
    settings.inactive = 10
    settings.source = openmc.IndependentSource(space=openmc.stats.Point())

    settings.run_mode = 'eigenvalue'
    settings.temperature ={"method":"interpolation"}

    model = openmc.Model(geometry, materials, settings)

    statepoint_path = model.run(threads=12, output=True)

    sp = openmc.StatePoint(statepoint_path)
    keff = sp.keff
    #print(f"k-effective: {keff.nominal_value:.5f} ± {keff.std_dev:.5f}")
    print("[{:.2f}, {:.0f}, {:.2f}, {:.2f}, {:.2f}, {:.5f}, {:.5f}]".format(reflector_thickness, ring_count, enrichment, hex_pitch, pin_size, keff.nominal_value, keff.std_dev))


    del materials
    del geometry
    del model
    del universe
    del settings
    gc.collect()


make_hex_pin_reactor(coolant_type="Li")

"""reflector_thickness_range = [1.25, 1.5, 1.75]
ring_count_range = [4,5,6]
enrichment_range = [0.4, 0.6, 0.97]
hex_pitch_range= [1.75, 2, 3.25]
pin_size_range = [0.5, 1.0, 1.5]


for i1 in reflector_thickness_range:
    for i2 in ring_count_range:
        for i3 in enrichment_range:
            for i4 in hex_pitch_range:
                for i5 in pin_size_range:
                    make_hex_pin_reactor(reflector_thickness=i1, ring_count=i2, enrichment=i3, hex_pitch=i4, pin_size=i5, clad_thickness=i5*0.129)
 """