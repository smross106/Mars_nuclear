import numpy as np

class Reactor:
    # Reactor calculation is based on RSMASS-D model
    # https://www.osti.gov/servlets/purl/560867-iItKBQ/webviewable/
    # Parameters for the Particle Bed Bimodal reactor are taken from the original RSMASS
    # https://www.osti.gov/servlets/purl/6200015
    def __init__(self, thermalPower_MW, operatingLife_yr, fuelEnrichment, coreAspectRatio, designBasis):
        self.thermalPower_MW = thermalPower_MW
        self.operatingLife_yr = operatingLife_yr
        self.fuelEnrichment = fuelEnrichment
        self.coreAspectRatio = coreAspectRatio
        self.coreControllerDistance_m = 22.5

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
                "Size ratio cladding thickness to radius": 0.129,
            }
            self.materials = {
                "Average core density": 5431,
                "Fuel density": 13730,
                "Misc effects correction": 1,
                "Cladding thermal conductivity": 52,
                "Gap thermal conductivity": 0.46,
                "Fuel thermal conductivity": 26,
            }
            self.systemThermal = {
                "Specific power limit": 1.0,
                "Fuel geometry": "Cylindrical",
                "Characteristic dimension":  0.017,
                "Flow area per unit cross section": 10,
                "Coolant inlet temperature":   500,
                "Coolant outlet temperature": 1150,
                "Coolant mode": "1-phase",
                "Fuel maximum temperature": 1650,
            }
            self.coolant = {
                "Molecular mass": 40,
                "Specific heat": 5103,
                "Dynamic viscosity": 1e-6,
                "Density": "Ideal gas",
                "Pressure": 10e5,
                "Prandtl": 0.9,
                "Thermal conductivity": 1,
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
                "Pressure vessel radius locator": 0,
                "Nominal pressure": 0.5,
                "Pressure vessel strength": 280,
                "Pressure vessel density": 8570,
                "Minimum pressure vessel thickness": 2e-3
            }
            self.IandC = {
                "Fixed I&C mass": 126,
                "Area-dependent I&C mass": 707,
                "Distance-dependent I&C": 2.7
            }
            self.safety = {
                "Misc radius constant": 248,
                "Control rod radius constant": 389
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
                "Specific power limit": 0.025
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
                "Pressure vessel radius locator": 0,
                "Nominal pressure": 0.15,
                "Pressure vessel strength": 280,
                "Pressure vessel density": 8570,
                "Minimum pressure vessel thickness": 2e-3
            }
            self.IandC = {
                "Fixed I&C mass": 126,
                "Area-dependent I&C mass": 707,
                "Distance-dependent I&C": 2.7
            }
            self.safety = {
                "Misc radius constant": 248,
                "Control rod radius constant": 389
            }

        self.mass_kg = {
            "Fuel": 0,
            "Moderator": 0,
            "Structure": 0,
            "Reflector": 0,
            "Pressure vessel": 0,
            "Coolant": 0,
            "I&C": 0,
            "Safety": 0,
        }

    def thermalAnalysis(self):
        # Inputs
        # coolant type, phase, temperature
        # fuel max temp, conductivity, encapsulation - cladding max temp, conductivity, thickness
        # fuel assembly dimensions
        try:
            if self.systemThermal["Coolant mode"] == "1-phase":
                # First calculate the fluid flow through the bed
                coolantMDot_kg_s = self.thermalPower_MW * 1e6 / (
                        (self.systemThermal["Coolant outlet temperature"] - self.systemThermal[
                            "Coolant inlet temperature"])
                        * self.coolant["Specific heat"])

                if self.coolant["Density"] == "Ideal gas":
                    coolantAverageDensity_kg_m3 = self.coolant["Pressure"]/ (
                                (8314 / self.coolant["Molecular mass"]) * (
                                self.systemThermal["Coolant outlet temperature"] + self.systemThermal[
                            "Coolant inlet temperature"]))
                else:
                    coolantAverageDensity_kg_m3 = self.coolant["Density"]

                if self.systemThermal["Fuel geometry"] == "Spherical":
                    # Fuel geometry is spherical particles packed into a tight bed, with dept characteristic_length
                    # Use spherical packed-bed heat transfer coefficients, Wakao correlation
                    bulkCoolantFlowArea_m2 = np.power(self.coreDiameter_m, 2) * np.pi * self.systemThermal["Flow area per unit cross section"]
                    bulkCoolantFlowVelocity_m_s = coolantMDot_kg_s / (coolantAverageDensity_kg_m3 * bulkCoolantFlowArea_m2)

                elif self.systemThermal["Fuel geometry"] == "Cylindrical":
                    # Fuel geometry is cylinderical fuel rods packed hexagonally, with flow through axial passages
                    # Use straight flow correlation
                    cellHexagonArea_m2 = 2.6 * np.power(2*self.cladding["Cladding outer radius"] + 5e-4, 2)

                    bulkCoolantFlowArea_m2 = np.power(self.coreDiameter_m, 2) * np.pi * (
                            (cellHexagonArea_m2 - (np.pi * np.power(self.cladding["Cladding outer radius"], 2))) / cellHexagonArea_m2)
                    bulkCoolantFlowVelocity_m_s = coolantMDot_kg_s / (coolantAverageDensity_kg_m3 * bulkCoolantFlowArea_m2)

                    flowReynoldsNumber = bulkCoolantFlowVelocity_m_s * self.coreLength_m * coolantAverageDensity_kg_m3 / self.coolant["Dynamic viscosity"]

                    if self.coolant["Prandtl"] > 0.6:
                        flowNusseltNumber = 0.664 * np.power(flowReynoldsNumber, 0.5) * np.power(self.coolant["Prandtl"], 1/3)




            if self.systemThermal["Fuel geometry"] == "Spherical":
                fuelThermalResistance_K_W = np.power(self.fuelPelletRadius_m, 3) / (
                            4 * self.materials["Fuel thermal conductivity"])

                gapThermalConductivity_W_m_K = self.materials["Gap thermal conductivity"] / (
                        self.fuelPelletRadius_m * np.log(self.claddingInnerRadius_m / self.fuelPelletRadius_m)
                )
                gapThermalResistance_K_W = np.power(self.fuelPelletRadius_m, 3) / (2 * gapThermalConductivity_W_m_K)

                claddingThermalResistance_K_W = np.power(self.fuelPelletRadius_m, 3) * np.log(
                    self.cladding["Cladding outer radius"] / self.claddingInnerRadius_m) / (
                                                        2 * self.materials["Cladding thermal conductivity"])

                flowHeatTransferCoefficient_W_m2K = flowNusseltNumber * self.coolant[
                    "Thermal conductivity"] / self.cladding["Cladding outer radius"]

            elif self.systemThermal["Fuel geometry"] == "Cylindrical":
                fuelThermalResistance_K_W = np.power(self.fuelPelletRadius_m, 2) / (4 * self.materials["Fuel thermal conductivity"])

                gapThermalConductivity_W_m_K = self.materials["Gap thermal conductivity"] / (
                    self.fuelPelletRadius_m * np.log(self.claddingInnerRadius_m / self.fuelPelletRadius_m)
                )
                gapThermalResistance_K_W = np.power(self.fuelPelletRadius_m, 2) / (2 * gapThermalConductivity_W_m_K)

                claddingThermalResistance_K_W = np.power(self.fuelPelletRadius_m, 2) * np.log(self.cladding["Cladding outer radius"] / self.claddingInnerRadius_m) / (
                        2 * self.materials["Cladding thermal conductivity"])

                flowHeatTransferCoefficient_W_m2K = flowNusseltNumber * self.coolant["Thermal conductivity"] / self.coreLength_m

                coolantThermalResistance_K_W = np.power(self.fuelPelletRadius_m, 2) / (2 * self.cladding["Cladding outer radius"] * flowHeatTransferCoefficient_W_m2K)

            print(fuelThermalResistance_K_W, gapThermalResistance_K_W, claddingThermalResistance_K_W, coolantThermalResistance_K_W)

            overallThermalResistance_K_W = fuelThermalResistance_K_W + gapThermalResistance_K_W + claddingThermalResistance_K_W + coolantThermalResistance_K_W

            specificPowerLimit_MW_kg = (self.systemThermal["Fuel maximum temperature"] - self.systemThermal["Coolant outlet temperature"]) / (
                    overallThermalResistance_K_W * self.materials["Fuel density"] * 1e6)
            print("Specific power MW/kg ", specificPowerLimit_MW_kg)
            return(specificPowerLimit_MW_kg)

        except:
            return(self.systemThermal["Specific power limit"])



    def calculateFuelMass_kg(self):
        # Fuel burnt during reactor operation
        fuelBurnt_kg = 0.38 * self.thermalPower_MW * self.operatingLife_yr / self.fuelEnrichment

        # Fuel mass limit for neutron damage to fuel
        self.fuelMassDamageLimit_kg = ((0.38 * self.thermalPower_MW * self.operatingLife_yr)
                                  / self.neutronics["Maximum burnup fraction"])

        # Aspect ratio correction factor for neutronics
        correction_aspectRatio = (2.34 * np.power(self.coreAspectRatio, 2/3) + np.power(self.coreAspectRatio, -4/3))/3

        # Correction factor for cladding thickness
        claddingThickness_m = max(
            self.cladding["Size ratio cladding thickness to radius"] * self.cladding["Cladding outer radius"],
            self.cladding["Minimum cladding thickness"])
        self.claddingInnerRadius_m = self.cladding["Cladding outer radius"] - claddingThickness_m

        correction_fuelRadius = np.sqrt(self.neutronics["Smear density"] / 0.96)
        self.fuelPelletRadius_m = self.claddingInnerRadius_m * correction_fuelRadius

        fuelPelletArea_m2 = 3 * np.pi * np.power(self.fuelPelletRadius_m, 2)

        cellHexagonArea_m2 = 2.6 * np.power(2*self.cladding["Cladding outer radius"] + 5e-4, 2)

        self.fuelVolumeFractionInCore = (self.neutronics["Fraction of pins that are fuel"] * fuelPelletArea_m2 / 
                                    cellHexagonArea_m2)

        fuelVolumeCorrection = np.power((self.materials["Average core density"] / (
            self.materials["Fuel density"] * self.fuelVolumeFractionInCore)), 1.5)
        
        overallCorrectionFactor = self.materials["Misc effects correction"] * correction_aspectRatio

        initialCriticalMass_kg = ((self.neutronics["Reference critical mass"] * fuelVolumeCorrection * overallCorrectionFactor)/
                               np.power(self.fuelEnrichment, 2))
        finalCriticalMass_kg = 0.5 * (initialCriticalMass_kg + 
                                   np.sqrt(np.power(initialCriticalMass_kg, 2) + 
                                           (4 * initialCriticalMass_kg * fuelBurnt_kg * (1 - self.fuelEnrichment))))

        self.fuelMassRequirementNeutronics_kg = finalCriticalMass_kg + fuelBurnt_kg

        self.fuelMassRequirementPower_kg = (self.thermalPower_MW * self.neutronics["Peaking factor"] /
                                       self.systemThermal["Specific power limit"])
        
        self.mass_kg["Fuel"] = max(self.fuelMassDamageLimit_kg, self.fuelMassRequirementNeutronics_kg, self.fuelMassRequirementPower_kg)

    def calculateModeratorMass_kg(self):
        self.mass_kg["Moderator"] = (
            self.mass_kg["Fuel"] * self.moderation["Molecular ratio moderator to fuel"] * self.fuelEnrichment * (
                self.moderation["Moderator molecular weight"] / 235))
    
    def calculateStructureMass_kg(self):       
        fuelVolume_m3 = self.mass_kg["Fuel"] / (self.materials["Fuel density"] * self.fuelVolumeFractionInCore)
        moderatorVolume_m3 = self.mass_kg["Moderator"] / self.moderation["Moderator density"]

        self.coreVolume_m3 = fuelVolume_m3 + moderatorVolume_m3

        self.coreDiameter_m = np.power((4 * self.coreVolume_m3) / (np.pi * self.coreAspectRatio), 1/3)
        self.coreLength_m = self.coreDiameter_m * self.coreAspectRatio

        fuelMassDamageLimit_kg = ((0.38 * self.thermalPower_MW * self.operatingLife_yr) 
                                  / self.neutronics["Maximum burnup fraction"])

        self.plenumLength_m = max(0.06, self.coreLength_m * (fuelMassDamageLimit_kg/self.mass_kg["Fuel"]))

        self.mass_kg["Structure"] = self.coreVolume_m3 * (
            2336 + (2320 * ((self.coreLength_m + self.plenumLength_m)/(2*self.coreLength_m))))

    def calculateReflectorMass_kg(self):
        basicReflectorThickness_m = self.reflector["Reflector fraction of radius"] * self.coreDiameter_m/2
        self.reflectorThickness_m = min(max(basicReflectorThickness_m, self.reflector["Minimum reflector thickness"]),
                                   self.reflector["Maximum reflector thickness"])
        reflectorVolume_m3 = np.pi * ((np.power(self.reflectorThickness_m, 2) + self.reflectorThickness_m*self.coreDiameter_m) * 
                                      (self.coreLength_m + self.reflectorThickness_m))
        self.mass_kg["Reflector"] = reflectorVolume_m3 * self.reflector["Reflector density"]
    
    def calculatePressureVesselMass_kg(self):
        self.pressureVesselRadius_m = self.pressureVessel["Pressure vessel radius correction"] * ((self.coreDiameter_m/2 ) + 
                                (self.pressureVessel["Pressure vessel radius locator"] * self.reflectorThickness_m))
        self.pressureVesselDiameter_m = self.pressureVesselRadius_m * 2
        self.pressureVesselLength_m = self.pressureVessel["Pressure vessel length correction"] * (self.coreLength_m + self.plenumLength_m)

        self.pressureVesselThickness_m = max(4*self.pressureVessel["Nominal pressure"] * self.pressureVesselRadius_m / 
                                             self.pressureVessel["Pressure vessel strength"], self.pressureVessel["Minimum pressure vessel thickness"])

        pressureVesselVolume_m3 = (6 * np.pi * self.pressureVesselRadius_m * self.pressureVesselThickness_m * 
                                   (self.pressureVesselLength_m + self.pressureVesselThickness_m))

        self.mass_kg["Pressure vessel"] = 3 * pressureVesselVolume_m3 * self.pressureVessel["Pressure vessel density"]
    
    def calculateIandCMass_kg(self):
        equivalentCoreArea_m2 = np.power(2*self.coreVolume_m3 / np.pi, 2/3)

        IandCFixed_kg = self.IandC["Fixed I&C mass"]
        IandCArea_kg = self.IandC["Area-dependent I&C mass"] * equivalentCoreArea_m2
        IandCDistance_kg = self.IandC["Distance-dependent I&C"] * self.coreControllerDistance_m

        self.mass_kg["I&C"] = IandCFixed_kg + IandCArea_kg + IandCDistance_kg

    def calcualateSafetyMass_kg(self):
        equivalentCoreRadius_m = np.power(3*self.coreVolume_m3 / (4*np.pi), 1/3)

        safetyMisc_kg = self.safety["Misc radius constant"] * equivalentCoreRadius_m
        controlRod_kg = self.safety["Control rod radius constant"] * equivalentCoreRadius_m

        self.mass_kg["Safety"] = safetyMisc_kg + controlRod_kg

    def calculateReactorMass_kg(self):
        self.calculateFuelMass_kg()
        self.calculateModeratorMass_kg()
        self.calculateStructureMass_kg()
        self.calculateReflectorMass_kg()
        self.calculatePressureVesselMass_kg()
        self.calculateIandCMass_kg()
        self.calcualateSafetyMass_kg()

        self.mass_kg["Total"] = (self.mass_kg["Fuel"] + self.mass_kg["Moderator"] + self.mass_kg["Structure"] + 
                                 self.mass_kg["Reflector"] + self.mass_kg["Pressure vessel"] + self.mass_kg["I&C"] + self.mass_kg["Safety"])
        self.specificPower_kgkWt = self.mass_kg["Total"] / (self.thermalPower_MW*1000)

    def __repr__(self):
        return("""Fuel {:.1f}kg \nModerator {:.1f}kg \nStructure {:.1f}kg \nReflector {:.1f}kg 
Pressure vessel {:.1f}kg \nI&C {:.1f}kg \nSafety {:.1f}kg
\tTotal {:.1f}kg \n\tSpecific power {:.2f}kg/kWt""".format(
            self.mass_kg["Fuel"], self.mass_kg["Moderator"], self.mass_kg["Structure"], self.mass_kg["Reflector"], 
            self.mass_kg["Pressure vessel"], self.mass_kg["I&C"], self.mass_kg["Safety"], 
            self.mass_kg["Total"], self.specificPower_kgkWt
        ))
        #return(("Fuel: {:.1}kg ".format(self.mass_kg["Fuel"]) +
        #        "Moderator {:.1}kg ".format(self.mass_kg["Moderator"]) +
        #        "Structure {:.1}kg ".format(self.mass_kg["Structure"]) +
        #        "Reflector {:.1}kg ".format(self.mass_kg["Reflector"]) +
        #))

class Shielding:
    def __init__(self, thermalPower_MW, operatingLife_yr, reactorLength_m, reactorDiameter_m, coreDiameter_m, evaluationDistance_m, gammaDose_rem, neutronRate_nvt, payloadDiameter_m):
        self.thermalPower_MW = thermalPower_MW
        self.operatingLife_yr = operatingLife_yr
        self.reactorLength_m = reactorLength_m
        self.reactorDiameter_m = reactorDiameter_m
        self.coreDiameter_m = coreDiameter_m
        self.coreRadius_m = coreDiameter_m / 2
        self.evaluationDistance_m = evaluationDistance_m
        self.gammaDose_rem = gammaDose_rem
        self.neutronDose_nvt = neutronRate_nvt

        self.payloadDiameter_m = payloadDiameter_m
        # If payloadDiameter is 0, assume a hemispherical shield
        # If payloadDiameter is -1, assume a spherical shield

        self.thermalEnergy_MWyr = self.thermalPower_MW * self.operatingLife_yr

        self.neutronShield = {
            "Gamma attenuation cm-1":   0.029,
            "Neutron attenuation cm-1": 0.136,
            "Density":                  820
        }
        self.gammaShield = {
            "Gamma attenuation cm-1":   0.78,
            "Neutron attenuation cm-1": 0.20,
            "Density":                  19350,
            "Buildup factors":          [2.7, -0.086, 0.134]
        }
        self.coreShield = {
            "Gamma self-absorption cm-1":   1,
            "Neutron self-absorption cm-1": 0.136
        }

        self.shieldGeometry = {
            "Gamma shield split": 0.5,
            "Neutron shield split": 0.5,
        }
    
    def calculateShieldThickness(self):
        initialNeutronShieldThickness_m = -np.log(1.5e-17 * self.neutronDose_nvt * self.coreRadius_m * np.power(self.evaluationDistance_m,2) * 
                                                  self.coreShield["Neutron self-absorption cm-1"] / self.thermalEnergy_MWyr) / (100 * self.neutronShield["Neutron attenuation cm-1"])
        
        initialGammaShieldThickness_m = (-1 / self.gammaShield["Gamma attenuation cm-1"]) * (
            (np.log(1e-9 * self.gammaDose_rem * self.coreRadius_m * np.power(self.evaluationDistance_m,2) * 
                self.coreShield["Gamma self-absorption cm-1"] / self.thermalEnergy_MWyr) / 100) + 
            initialNeutronShieldThickness_m * self.neutronShield["Gamma attenuation cm-1"])

        neutronShieldThickness = initialNeutronShieldThickness_m
        gammaShieldThickness = initialGammaShieldThickness_m
        oldGammaShieldThickness = initialGammaShieldThickness_m

        for i in range(10):
            gammaOpticalThickness = 100 * (neutronShieldThickness * self.neutronShield["Gamma attenuation cm-1"] + 
                                           gammaShieldThickness * self.gammaShield["Gamma attenuation cm-1"])
            gammaBuildupFactor = (self.gammaShield["Buildup factors"][0] * np.exp(
                -self.gammaShield["Buildup factors"][1] * gammaOpticalThickness ) + 
                (1 - self.gammaShield["Buildup factors"][0]) * np.exp(
                -self.gammaShield["Buildup factors"][2] * gammaOpticalThickness))

            oldGammaShieldThickness = gammaShieldThickness

            gammaShieldThickness = (-1 / self.gammaShield["Gamma attenuation cm-1"]) * (
                (np.log(1e-9 * self.gammaDose_rem * self.coreRadius_m * np.power(self.evaluationDistance_m,2) * 
                        self.coreShield["Gamma self-absorption cm-1"] / (gammaBuildupFactor * self.thermalEnergy_MWyr)) / 100) + 
                    neutronShieldThickness * self.neutronShield["Gamma attenuation cm-1"])

            neutronShieldThickness = (-1 / self.neutronShield["Neutron attenuation cm-1"]) * (
                (np.log(1.5e-17 * self.neutronDose_nvt * self.coreRadius_m * np.power(self.evaluationDistance_m,2) * 
                    self.coreShield["Neutron self-absorption cm-1"] / self.thermalEnergy_MWyr) / 100) + 
                gammaShieldThickness * self.gammaShield["Neutron attenuation cm-1"])

            if abs((oldGammaShieldThickness - gammaShieldThickness) / gammaShieldThickness) < 0.01:
                break
        
        self.gammaShieldThickness_m = gammaShieldThickness
        self.neutronShieldThickness_m = neutronShieldThickness
    
    def calculateShieldMass(self):
        gammaShield1_thickness_m = self.gammaShieldThickness_m * self.shieldGeometry["Gamma shield split"]
        neutronShield1_thickness_m = self.neutronShieldThickness_m * self.shieldGeometry["Neutron shield split"]
        gammaShield2_thickness_m = self.gammaShieldThickness_m * (1 - self.shieldGeometry["Gamma shield split"])
        neutronShield2_thickness_m = self.neutronShieldThickness_m * self.shieldGeometry["Neutron shield split"]

        if self.payloadDiameter_m > 0:
            # Shadow shield - use frustrums for shield
            coneHalfAngle = np.arctan((self.payloadDiameter_m - self.reactorDiameter_m)/(2*self.evaluationDistance_m))

            gammaShield1_position_m = self.reactorLength_m * 1.17          
            neutronShield1_position_m = gammaShield1_position_m + gammaShield1_thickness_m                 
            gammaShield2_position_m = neutronShield1_position_m + neutronShield1_thickness_m            
            neutronShield2_position_m = gammaShield2_position_m + gammaShield2_thickness_m

                
            gammaShield1_radius_m = self.reactorDiameter_m/2 + np.tan(coneHalfAngle) * gammaShield1_position_m
            neutronShield1_radius_m = self.reactorDiameter_m/2 + np.tan(coneHalfAngle) * neutronShield1_position_m
            gammaShield2_radius_m = self.reactorDiameter_m/2 + np.tan(coneHalfAngle) * gammaShield2_position_m
            neutronShield2_radius_m = self.reactorDiameter_m/2 + np.tan(coneHalfAngle) * neutronShield2_position_m
            outer_radius_m = self.reactorDiameter_m/2 + np.tan(coneHalfAngle) * (neutronShield2_position_m + neutronShield2_thickness_m)


            gammaShield1_mass_kg = self.gammaShield["Density"] * np.pi / 3 * (
                gammaShield1_thickness_m * (
                    gammaShield1_radius_m * gammaShield1_radius_m + 
                    gammaShield1_radius_m * neutronShield1_radius_m + 
                    neutronShield1_radius_m * neutronShield1_radius_m
                ))
            
            neutronShield1_mass_kg = self.neutronShield["Density"] * np.pi / 3 * (
                neutronShield1_thickness_m * (
                    neutronShield1_radius_m * neutronShield1_radius_m + 
                    neutronShield1_radius_m * gammaShield2_radius_m + 
                    gammaShield2_radius_m * gammaShield2_radius_m
                ))
            
            gammaShield2_mass_kg = self.gammaShield["Density"] * np.pi / 3 * (
                gammaShield2_thickness_m * (
                    gammaShield2_radius_m * gammaShield2_radius_m + 
                    gammaShield2_radius_m * neutronShield2_radius_m + 
                    neutronShield2_radius_m * neutronShield2_radius_m
                ))

            neutronShield2_mass_kg = self.neutronShield["Density"] * np.pi / 3 * (
                neutronShield2_thickness_m * (
                    neutronShield2_radius_m * neutronShield2_radius_m + 
                    neutronShield2_radius_m * outer_radius_m + 
                    outer_radius_m * outer_radius_m
                ))
            

        elif self.payloadDiameter_m <= 0:
            # Hemispherical or spherical shield

            gammaShield1_radius_m = (self.reactorLength_m/2) * 1.17
            neutronShield1_radius_m = gammaShield1_radius_m + gammaShield1_thickness_m                 
            gammaShield2_radius_m = neutronShield1_radius_m + neutronShield1_thickness_m            
            neutronShield2_radius_m = gammaShield2_radius_m + gammaShield2_thickness_m
            outer_radius_m = neutronShield2_radius_m + neutronShield2_thickness_m


            if self.payloadDiameter_m == 0:
                # Hemispherical shells - 2*pi/3 * (R^3 - r^2)
                gammaShield1_mass_kg = 2 * self.gammaShield["Density"] * np.pi / 3 * (
                    np.power(neutronShield1_radius_m, 3) - np.power(gammaShield1_radius_m, 3)
                )

                neutronShield1_mass_kg = 2 * self.neutronShield["Density"] * np.pi / 3 * (
                    np.power(gammaShield2_radius_m, 3) - np.power(neutronShield1_radius_m, 3)
                )


                gammaShield2_mass_kg = 2 * self.gammaShield["Density"] * np.pi / 3 * (
                    np.power(neutronShield2_radius_m, 3) - np.power(gammaShield2_radius_m, 3)
                )

                neutronShield2_mass_kg = 2 * self.neutronShield["Density"] * np.pi / 3 * (
                    np.power(outer_radius_m, 3) - np.power(neutronShield2_radius_m, 3)
                )
            else:
                # Spherical shells - 4*pi/3 * (R^3 - r^2)
                gammaShield1_mass_kg = 4 * self.gammaShield["Density"] * np.pi / 3 * (
                    np.power(neutronShield1_radius_m, 3) - np.power(gammaShield1_radius_m, 3)
                )

                neutronShield1_mass_kg = 4 * self.neutronShield["Density"] * np.pi / 3 * (
                    np.power(gammaShield2_radius_m, 3) - np.power(neutronShield1_radius_m, 3)
                )


                gammaShield2_mass_kg = 4 * self.gammaShield["Density"] * np.pi / 3 * (
                    np.power(neutronShield2_radius_m, 3) - np.power(gammaShield2_radius_m, 3)
                )

                neutronShield2_mass_kg = 4 * self.neutronShield["Density"] * np.pi / 3 * (
                    np.power(outer_radius_m, 3) - np.power(neutronShield2_radius_m, 3)
                )
        
        print(gammaShield1_mass_kg + neutronShield1_mass_kg + gammaShield2_mass_kg + neutronShield2_mass_kg)


                

#pwr = np.logspace(-1, 3, 9)
# pwr = np.logspace(-2.5, 0.5, 4)
# enrich = [0.97]
# spwt = [[]]
# for e_i,e in enumerate(enrich):
#     for p in pwr:
#         r = Reactor(p, 7, e, 1.25, "Liquid Metal Cooled")
#         r.calculateReactorMass_kg()
#         spwt[e_i].append(r.mass_kg["Total"])
#
import matplotlib.pyplot as plt
# for i in spwt:
#     plt.plot(pwr, i)
# #plt.xscale("log")
# #plt.yscale("log")
# plt.show()

pwr = np.logspace(-1, 1, 9)
masses = [[],[],[]]

for p in pwr:

    r1 = Reactor(p, 7, 0.97, 1.25, "Particle Bed Bimodal ZrH1.7")
    r1.calculateReactorMass_kg()
    masses[0].append(r1.fuelMassDamageLimit_kg)
    masses[1].append(r1.fuelMassRequirementNeutronics_kg)
    masses[2].append(r1.fuelMassRequirementPower_kg)

plt.plot(pwr, masses[0], label="Fuel damage")
plt.plot(pwr, masses[1], label="Neutronics")
plt.plot(pwr, masses[2], label="Power limit (0.025MW/kg_fuel", c="k")
plt.legend()
plt.xscale("log")
plt.show()


#print(r1.fuelMassDamageLimit_kg, r1.fuelMassRequirementNeutronics_kg, r1.fuelMassRequirementPower_kg)


#r1.thermalAnalysis()

