# Reactor Model

MONS uses the reactor model from RSMASS-D, with some additional verifications carried out to determine the model's validity for reactor types outside the originally intended reactor configuration.

## Model Description

The reactor model works by calculating the fuel mass required for three mechanisms - burnup-induced fuel damage, criticality/neutronics, and thermal/fuel overtemperature. 
The largest of these three masses is then used as the final fuel value for the reactor.

### Burnup

The mass of fuel burnt up is based purely on reactor total energy output.

$$
M_{f,B} = \frac{0.38 P T}{\epsilon}
$$

### Fuel damage

Fuel damage limits the percentage of fuel which is allowed to burn up. 
It has a dependence on the smear density, which captures the effect of fuel swelling. Burnup fraction for SP-100 type liquid metal cooled fast reactors is assumed to be limited to 6-8%.

$$
M_{f,F} = \frac{0.38 P T P_F}{\beta}
$$

The factor 0.38 which links fuel damage accumulation to reactor power-years is based on SDI applications, so should be considered specific for uranium carbide fuels. 
When using with other fuels, the error bars for this factor increase.

### Neutronics

Neutronic considerations are the most complex to address properly, and the element of reactor modelling that both RSMASS-D and MONS sidestep entirely.
This naturally introduces a considerable error source into the calculation of fuel mass/volume, and thus all other reactor sizing calculations.

RSMASS-D provides a graphical method for determining the reference critical mass of a compacted homogenous core, for a range of moderation levels and a range of moderators.
The reference critical mass $M_C^C$ is then modified based on the fuel volume factor in the core, the enrichment of the fuel and the shape factor of the core. Additionally, a miscellaneous factor $C_m$ corrects for other effects.

The aspect ratio correction factor for cylinderical cores with an aspect ratio $a$ is given as:
$$
C_a = \frac{1}{3} \left(2.34a^{2/3} + a^{-4/3} \right)
$$

The correction factor for core fuel volume depends on the average core density (including cladding, structure etc).
RSMASS neglects the effects of these other components and uses the fuel density ($13,600kg/m^3$ for UC) as a generic case, while RSMASS-D uses a lower value of $5431kg/m^3$. 
For general fuel types in MONS ($UO_2$, uranium nitride/tungsten cermets) the higher value is used.

$$
C_{VF} = \left( \frac{\rho_{core, avg}}{VF \rho_{f}} \right)^{1.5}
$$

The initial critical mass is given with $M_{f,C}^0$, and the final critical mass as $M_{f,C}$, and thus the neutronic limit for fuel mass is $M_{f,N}$.

$$
M_{f,C}^0 = M_C^C C_a C_m C_{VF} \frac{1}{\epsilon^2}
$$
$$
M_{f,C} = \frac{M_{f,C}^0 + \sqrt{(M_{f,C}^0)^2+4M_{f,C}^0 (1-\epsilon}}{2}
$$
$$
M_{f,N} = M_{f,C} + M_{f,B}
$$

#### Alternative neutronics approach

An alternative neutronics approach is provided in the methodology of UW Madison for supercritical CO2 reactor analysis. 
It is not extensible to MONS due to the practical constraints of neutronics simulation in open-source codes, but is included regardless as a reference for a more robust method.

1. Using a neutron transport code such as MCNP (export-controlled software) carry out a design sweep through the following parameters for a reference design.
    1. Radius (and height, for an assumed aspect ratio)
    2. Percentage of core occupied by fuel
    3. Any other design parameters (eg reflector thickness)
2. For each value of core fuel percentage, interpolate to find the critical radius of the core.
3. Save these values in a lookup table

Then, at the point of reactor design:

1. At the point of reactor design, estimate a core fuel percentage for a guessed geometry. Calculate the maximum possible heat transfer for this geometry
2. Look up/interpolate the lookup table to find the critical radius for this core fuel percentage.
3. Calculate the number of channels which would fit into this core radius. Use this to find the overall reactor power.
4. Iterate steps 4-6 until the reactor power level is at the target level.

## Model Applicability

| Reactor type      | Particle bed                    | Liquid metal cooled                    | Supercritical CO2 cooled                  | Gas-cooled reactor             |
|-------------------|---------------------------------|----------------------------------------|-------------------------------------------|--------------------------------|
| Fuel type         | Uranium carbide, fuel particles | Uranium carbide, fuel pins             | Uranium dioxide, unspecified              |                                |
| Neutron spectrum  | Thermal, ZrH moderator          | Fast                                   | Fast                                      | Epithermal, graphite moderator |
| Coolant type      | Open-cycle gas                  | Closed-cycle liquid lithium            | Closed-cycle supercritical carbon dioxide | Closed cycle Xe-He             |
| Calibrated by     | RSMASS original data            | RSMASS-D original data, SP-100 reactor | UW Madison MCNP analysis                  | ENABLER (NERVA-derived)        |
| Temperature range | N/A                             | 1000-1650 K                            | 800-1200 K                                | 850-2100 K                     |
| Power density     | ~6000 MW/m3 (claimed, TBC)      | ~150 MW/m3                             | TBD                                       | ~70 MW/m3                      |
