import numpy as np

class Reactor:
    # Reactor calculation is based on RSMASS-D model
    #https://www.osti.gov/servlets/purl/560867-iItKBQ/webviewable/
    # Parameters for the Particle Bed Bimodal reactor are taken from the original RSMASS
    # https://www.osti.gov/servlets/purl/6200015
    def __init__(self, thermalPower_MW, operatingLife_yr, fuelEnrichment, coreAspectRatio, designBasis):
        self.thermalPower_MW = thermalPower_MW
        self.operatingLife_yr = operatingLife_yr
        self.fuelEnrichment = fuelEnrichment
        self.coreAspectRatio = coreAspectRatio

        if designBasis == "Particle Bed Bimodal ZrH1.7":
            self.neutronics = {
                "Peaking factor": 1.3,
                "Smear density": 0.9,
                "Reference critical mass": 5.5,
                "Maximum burnup fraction": 0.5,
                "Fraction of pins that are fuel": 0.93
            }
            self.cladding = {
                "Minimum cladding thickness": 5e-4,
                "Cladding outer radius": 1e-2,
                "Size ratio cladding thickness to radius": 0.129
            }
            self.materials = {
                "Average core density": 5431,
                "Fuel density": 13730,
                "Misc effects correction": 1
            }
            self.systemThermal = {
                "Specific power limit": 1.0
            }
            self.moderation = {
                "Moderator molecular weight": 93,
                "Molecular ratio moderator to fuel": 10,
                "Moderator density": 5610
            }
            self.structure = {
                "Structure density": 10600,
                "Volume ratio structure to mod/fuel": 0.35
            }
            self.reflector = {
                "Reflector fraction of radius": 0.5,
                "Minimum reflector thickness": 0.05,
                "Maximum reflector thickness": 0.2,
                "Reflector density": 1700
            }
            self.pressureVessel = {
                "Pressure vessel radius correction": 1.09,
                "Pressure vessel length correction": 1.4,
                "Pressure vessel locator": 0,
                "Nominal pressure": 0.15,
                "Pressure vessel strength": 280,
                "Pressure vessel density": 8570,
                "Minimum pressure vessel thickness": 2e-3
            }

        elif designBasis == "Liquid Metal Cooled":
            self.neutronics = {
                "Peaking factor": 1.52,
                "Smear density": 0.9,
                "Reference critical mass": 150,
                "Maximum burnup fraction": 0.06,
                "Fraction of pins that are fuel": 0.7
            }
            self.cladding = {
                "Minimum cladding thickness": 5e-4,
                "Cladding outer radius": 1e-2,
                "Size ratio cladding thickness to radius": 0.129
            }
            self.materials = {
                "Average core density": 5431,
                "Fuel density": 13730,
                "Misc effects correction": 1
            }
            self.systemThermal = {
                "Specific power limit": 0.5
            }
            self.moderation = {
                "Moderator molecular weight": 93,
                "Molecular ratio moderator to fuel": 0,
                "Moderator density": 5610
            }
            self.structure = {
                "Structure density": 10600,
                "Volume ratio structure to mod/fuel": 0.35
            }
            self.reflector = {
                "Reflector fraction of radius": 0.5,
                "Minimum reflector thickness": 0.05,
                "Maximum reflector thickness": 0.2,
                "Reflector density": 3000
            }
            self.pressureVessel = {
                "Pressure vessel radius correction": 1.09,
                "Pressure vessel length correction": 1.4,
                "Pressure vessel locator": 1,
                "Nominal pressure": 0.15,
                "Pressure vessel strength": 1360,
                "Pressure vessel density": 8570,
                "Minimum pressure vessel thickness": 2e-3
            }

        self.mass_kg = {
            "Fuel element": 0,
            "Moderator": 0,
            "Structure": 0,
            "Reflector": 0,
            "Pressure vessel": 0,
            "Coolant": 0
        }
    
    def calculateFuelMass_kg(self):
        # Fuel burnt during reactor operation
        fuelBurnt_kg = 0.38 * self.thermalPower_MW * self.operatingLife_yr / self.fuelEnrichment

        # Fuel mass limit for neutron damage to fuel
        fuelMassDamageLimit_kg = ((0.38 * self.thermalPower_MW * self.operatingLife_yr) 
                                  / self.neutronics["Maximum burnup fraction"])

        # Aspect ratio correction factor for neutronics
        correction_aspectRatio = (2.34 * np.power(self.coreAspectRatio, 2/3) + np.power(self.coreAspectRatio, -4/3))/3

        # Correction factor for cladding thickness
        claddingThickness_m = min(
            self.cladding["Size ratio cladding thickness to radius"] * self.cladding["Cladding outer radius"],
            self.cladding["Minimum cladding thickness"])
        claddingInnerRadius_m = self.cladding["Cladding outer radius"] - claddingThickness_m

        correction_fuelRadius = np.sqrt(self.neutronics["Smear density"] / 0.96)
        fuelPelletRadius_m = claddingInnerRadius_m * correction_fuelRadius

        fuelPelletArea_m2 = 3 * np.pi * np.power(fuelPelletRadius_m, 2)

        cellHexagonArea_m2 = 2.6 * np.power(2*self.cladding["Cladding outer radius"] + 5e-4, 2)

        fuelVolumeFractionInCore = (self.neutronics["Fraction of pins that are fuel"] * fuelPelletArea_m2 / 
                                    cellHexagonArea_m2)



