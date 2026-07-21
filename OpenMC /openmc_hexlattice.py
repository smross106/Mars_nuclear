import numpy as np
import openmc
import matplotlib.pyplot as plt
import gc

import os

from sipbuild.generator.python_slots import reflected_slot

os.environ['OPENMC_CROSS_SECTIONS'] = '/home/smross106/Documents/ProgramData/OpenMC/endfb-vii.1-hdf5/cross_sections.xml'


def make_hex_pin_reactor(fuel_type="UO2", coolant_type="H2O", reflector_type="BeO", reflector_thickness=1.5,
                         ring_count=5, enrichment=0.97, hex_pitch=2.5, pin_size=1.0, clad_thickness=0.129):

    if hex_pitch < (pin_size+clad_thickness)*2:
        print("")
        return()

    fuel = openmc.Material(name='fuel')
    if fuel_type=="UO2":
        fuel.add_nuclide('U235', enrichment)
        fuel.add_nuclide('U238', 1-enrichment)
        fuel.add_element('O', 2.0)
        fuel.set_density('g/cm3', 10.0)
        fuel.temperature = 1650

        clad = openmc.Material(name="Zircaloy-4")
        clad.set_density("g/cm3", 6.55)
        clad.add_element("Zr", 0.982)
        clad.add_element("Sn", 0.015)
        clad.add_element("Fe", 0.002)
        clad.add_element("Cr", 0.001)

    elif fuel_type=="UC":
        fuel.add_nuclide('U235', enrichment)
        fuel.add_nuclide('U238', 1 - enrichment)
        fuel.add_nuclide('C0', 2.0)
        fuel.set_density('g/cm3', 10.0)
        fuel.temperature = 1650

        clad = openmc.Material(name="Zircaloy-4")
        clad.set_density("g/cm3", 6.55)
        clad.add_element("Zr", 0.982)
        clad.add_element("Sn", 0.015)
        clad.add_element("Fe", 0.002)
        clad.add_element("Cr", 0.001)

    elif fuel_type=="UW":

        uo2 = openmc.Material(name="UO2")
        uo2.add_nuclide('U235', enrichment)
        uo2.add_nuclide('U238', 1 - enrichment)
        uo2.add_element('O', 2.0)
        uo2.set_density('g/cm3', 10.0)

        w = openmc.Material(name="W")
        w.add_element('W', 1.0)
        w.set_density('g/cm3', 19.3)

        fuel = openmc.Material.mix_materials([uo2, w], [0.6, 0.4], 'vo')
        # Uranium oxide/tungsten cermet
        # 60%vol UO2 with density 10.97g/cm3 = 46.1%wt
        # 40%vol W with density 19.3g/cm3 = 53.95%wt
        # Average density 14.3g/cm2
        # fuel.add_element('W',  53.95, 'wo')
        # uranium_average_molar_weight = (235*enrichment) + (238 * (1-enrichment))
        # weight_fraction_U = 0.461 * uranium_average_molar_weight / (uranium_average_molar_weight+32)
        # weight_fraction_O = 0.461 * 32 / (uranium_average_molar_weight + 32)
        # fuel.add_element('O', weight_fraction_O, 'wo')
        # fuel.add_nuclide('U235', weight_fraction_U*enrichment, 'wo')
        # fuel.add_nuclide('U235', weight_fraction_U * (1-enrichment), 'wo')
        #
        # fuel.set_density('g/cm3', 14.3)
        fuel.temperature = 2000

        clad = fuel


    moderator = openmc.Material(name='moderator')
    moderator.add_nuclide('C0', 1.0)
    moderator.set_density('g/cm3', 2.26)
    moderator.add_s_alpha_beta('c_Graphite')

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

    elif coolant_type == "sCO2":
        # Supercritical CO2 at 15MPa and a reference temperature of 650K
        # https://www.osti.gov/pages/servlets/purl/1646962
        coolant.add_nuclide('C0', 1.0)
        coolant.add_element('O', 2.0)

        coolant.set_density('g/cm3', 0.00761)
        coolant.temperature = 1000
        clad.temperature = 1100

    elif coolant_type == "NaK":
        coolant.add_element('Na', 0.327)
        coolant.add_element('K', 0.673)
        coolant.set_density('g/cm3', 0.73)
        coolant.temperature = 1000
        clad.temperature = 1000



    reflector = openmc.Material(name='reflector')
    if reflector_type=="BeO":
        reflector.set_density('g/cm3', 3.4)
        reflector.add_element("Be", 1.0)
        reflector.add_element("O", 1.0)
        reflector.add_s_alpha_beta('c_Be_in_BeO')
    elif reflector_type == "C":
        reflector.add_nuclide('C0', 1.0)
        reflector.set_density('g/cm3', 2.26)
        reflector.add_s_alpha_beta('c_Graphite')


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

        if clad_thickness != 0:
            clad_surf = openmc.ZCylinder(r=clad_thickness+pin_size)

            fuel_region = -fuel_surf & -top_zplane & +bottom_zplane
            clad_region = +fuel_surf & -clad_surf & -top_zplane & +bottom_zplane

            # Cells
            fuel_cell = openmc.Cell(fill=fuel, region=fuel_region)
            clad_cell = openmc.Cell(fill=clad, region=clad_region)
        else:
            fuel_region = -fuel_surf & -top_zplane & +bottom_zplane
            fuel_cell = openmc.Cell(fill=fuel, region=fuel_region)
            clad_surf = fuel_surf

        hexagon = openmc.model.HexagonalPrism(
            edge_length=hex_pitch,  # Length of one hexagon side (cm)
            orientation='y'
        )
        hexagon_cell = openmc.Cell(region=+clad_surf & -hexagon & -top_zplane & +bottom_zplane, fill=coolant)

        if clad_thickness != 0:
            hex_unit_universe = openmc.Universe(cells=[fuel_cell, clad_cell, hexagon_cell])
        else:
            hex_unit_universe = openmc.Universe(cells=[fuel_cell, hexagon_cell])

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

    statepoint_path = model.run(threads=12, output=False)

    sp = openmc.StatePoint(statepoint_path)
    keff = sp.keff
    #print(f"k-effective: {keff.nominal_value:.5f} ± {keff.std_dev:.5f}")
    print("[{:.2f}, {:.0f}, {:.2f}, {:.2f}, {:.2f}, {:.5f}, {:.5f}],".format(reflector_thickness, ring_count, enrichment, hex_pitch, pin_size, keff.nominal_value, keff.std_dev))


    del materials
    del geometry
    del model
    del universe
    del settings
    gc.collect()

def make_equivalent_spherical_reactor(fuel_type="UO2", coolant_type="H2O", reflector_type="BeO", reflector_thickness=1.5,
                                      ring_count=5, enrichment=0.97, hex_pitch=2.5, pin_size=1.0, clad_thickness=0.129,
                                      return_fuelmass=False):
    if hex_pitch < (pin_size+clad_thickness)*2:
        print("")
        return()

    fuel = openmc.Material(name='fuel')
    if fuel_type=="UO2":
        fuel.add_nuclide('U235', enrichment)
        fuel.add_nuclide('U238', 1-enrichment)
        fuel.add_element('O', 2.0)
        fuel.set_density('g/cm3', 10.0)
        fuel.temperature = 1650

        clad = openmc.Material(name="Zircaloy-4")
        clad.set_density("g/cm3", 6.55)
        clad.add_element("Zr", 0.982)
        clad.add_element("Sn", 0.015)
        clad.add_element("Fe", 0.002)
        clad.add_element("Cr", 0.001)

    elif fuel_type=="UC":
        fuel.add_nuclide('U235', enrichment)
        fuel.add_nuclide('U238', 1 - enrichment)
        fuel.add_nuclide('C0', 2.0)
        fuel.set_density('g/cm3', 10.0)
        fuel.temperature = 1650

        clad = openmc.Material(name="Zircaloy-4")
        clad.set_density("g/cm3", 6.55)
        clad.add_element("Zr", 0.982)
        clad.add_element("Sn", 0.015)
        clad.add_element("Fe", 0.002)
        clad.add_element("Cr", 0.001)

    elif fuel_type=="UW":

        uo2 = openmc.Material(name="UO2")
        uo2.add_nuclide('U235', enrichment)
        uo2.add_nuclide('U238', 1 - enrichment)
        uo2.add_element('O', 2.0)
        uo2.set_density('g/cm3', 10.0)

        w = openmc.Material(name="W")
        w.add_element('W', 1.0)
        w.set_density('g/cm3', 19.3)

        fuel = openmc.Material.mix_materials([uo2, w], [0.6, 0.4], 'vo')
        # Uranium oxide/tungsten cermet
        # 60%vol UO2 with density 10.97g/cm3 = 46.1%wt
        # 40%vol W with density 19.3g/cm3 = 53.95%wt
        # Average density 14.3g/cm2
        # fuel.add_element('W',  53.95, 'wo')
        # uranium_average_molar_weight = (235*enrichment) + (238 * (1-enrichment))
        # weight_fraction_U = 0.461 * uranium_average_molar_weight / (uranium_average_molar_weight+32)
        # weight_fraction_O = 0.461 * 32 / (uranium_average_molar_weight + 32)
        # fuel.add_element('O', weight_fraction_O, 'wo')
        # fuel.add_nuclide('U235', weight_fraction_U*enrichment, 'wo')
        # fuel.add_nuclide('U235', weight_fraction_U * (1-enrichment), 'wo')
        #
        # fuel.set_density('g/cm3', 14.3)
        fuel.temperature = 2000

        clad = fuel


    moderator = openmc.Material(name='moderator')
    moderator.add_nuclide('C0', 1.0)
    moderator.set_density('g/cm3', 2.26)
    moderator.add_s_alpha_beta('c_Graphite')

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

    elif coolant_type == "sCO2":
        # Supercritical CO2 at 15MPa and a reference temperature of 650K
        # https://www.osti.gov/pages/servlets/purl/1646962
        coolant.add_nuclide('C0', 1.0)
        coolant.add_element('O', 2.0)

        coolant.set_density('g/cm3', 0.00761)
        coolant.temperature = 1000
        clad.temperature = 1100

    elif coolant_type == "NaK":
        coolant.add_element('Na', 0.327)
        coolant.add_element('K', 0.673)
        coolant.set_density('g/cm3', 0.73)
        coolant.temperature = 1000
        clad.temperature = 1000



    reflector = openmc.Material(name='reflector')
    if reflector_type=="BeO":
        reflector.set_density('g/cm3', 3.4)
        reflector.add_element("Be", 1.0)
        reflector.add_element("O", 1.0)
        reflector.add_s_alpha_beta('c_Be_in_BeO')
    elif reflector_type == "C":
        reflector.add_nuclide('C0', 1.0)
        reflector.set_density('g/cm3', 2.26)
        reflector.add_s_alpha_beta('c_Graphite')

    reactor_radius = ring_count * hex_pitch
    reactor_height = reactor_radius*2

    coolant_outer_radius = hex_pitch*(ring_count+1)
    coolant_height = 1.1 * reactor_height

    total_volume = np.pi * np.power(coolant_outer_radius,2) * coolant_height

    one_pin_fuel_volume = np.pi * np.power(pin_size,2) * reactor_height
    one_pin_clad_volume = np.pi * (np.power(pin_size + clad_thickness, 2) - np.power(pin_size, 2)) * reactor_height

    n_pins = 3 * ring_count * (ring_count+1) + 1

    fuel_volume = one_pin_fuel_volume * n_pins
    clad_volume = one_pin_clad_volume * n_pins
    coolant_volume = total_volume - fuel_volume - clad_volume

    fuel_volume_frac = fuel_volume/total_volume
    clad_volume_frac = clad_volume/total_volume
    coolant_volume_frac = coolant_volume/total_volume

    homogenised_material = openmc.Material.mix_materials([fuel, clad, coolant], [fuel_volume_frac, clad_volume_frac, coolant_volume_frac], 'vo')

    if return_fuelmass:
        print(fuel_volume*fuel.density, ",")
        return


    materials = openmc.Materials([homogenised_material, reflector])

    sphere_radius = np.power(total_volume / (np.pi * 4/3), 1/3)

    core_sphere = openmc.Sphere(r=sphere_radius)  # Sphere at origin
    reflector_sphere = openmc.Sphere(r=sphere_radius * reflector_thickness, boundary_type='vacuum')

    core_region = -core_sphere
    reflector_region = +core_sphere & -reflector_sphere

    core_cell = openmc.Cell(fill=homogenised_material, region=core_region)
    reflector_cell = openmc.Cell(fill=reflector, region=reflector_region)

    universe = openmc.Universe(cells=[core_cell, reflector_cell])
    geometry = openmc.Geometry(universe)


    settings = openmc.Settings()
    settings.particles = 10000
    settings.batches = 100
    settings.generations_per_batch = 1
    settings.inactive = 10
    settings.source = openmc.IndependentSource(space=openmc.stats.Point())

    settings.run_mode = 'eigenvalue'
    settings.temperature = {"method": "interpolation"}

    model = openmc.Model(geometry, materials, settings)

    statepoint_path = model.run(threads=12, output=False)

    sp = openmc.StatePoint(statepoint_path)
    keff = sp.keff
    # print(f"k-effective: {keff.nominal_value:.5f} ± {keff.std_dev:.5f}")
    print(
        "[{:.2f}, {:.0f}, {:.2f}, {:.2f}, {:.2f}, {:.5f}, {:.5f}],".format(reflector_thickness, ring_count, enrichment,
                                                                           hex_pitch, pin_size, keff.nominal_value,
                                                                           keff.std_dev))

    del materials
    del geometry
    del model
    del universe
    del settings
    gc.collect()



#make_hex_pin_reactor(fuel_type="UO2", coolant_type="sCO2", ring_count=5, clad_thickness=0.129, reflector_type="C")

#make_equivalent_spherical_reactor(coolant_type='sCO2')
#make_hex_pin_reactor(coolant_type='sCO2')


reflector_thickness_range = [1.25, 1.5, 1.75]
ring_count_range = [4,5,6]
enrichment_range = [0.4, 0.6, 0.97]
hex_pitch_range= [1.75, 2, 3.25]
pin_size_range = [0.5, 0.75, 1.0]



for i1 in reflector_thickness_range:
    for i2 in ring_count_range:
        for i3 in enrichment_range:
            for i4 in hex_pitch_range:
                for i5 in pin_size_range:
                    #make_hex_pin_reactor(reflector_thickness=i1, ring_count=i2, enrichment=i3, hex_pitch=i4, pin_size=i5, clad_thickness=i5*0.129,
                    #                     coolant_type="NaK", fuel_type="UW", reflector_type="C")
                    make_equivalent_spherical_reactor(reflector_thickness=i1, ring_count=i2, enrichment=i3, hex_pitch=i4,
                                         pin_size=i5, clad_thickness=i5 * 0.129,
                                         coolant_type="Li", fuel_type="UW", reflector_type="C")
