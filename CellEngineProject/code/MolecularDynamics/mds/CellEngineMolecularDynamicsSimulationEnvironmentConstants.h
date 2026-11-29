
#ifndef CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_ENVIRONMENT_CONSTANTS_H
#define CELL_ENGINE_MOLECULAR_DYNAMICS_SIMULATION_ENVIRONMENT_CONSTANTS_H

// Physical conditions inside the cytoplasm of the three bacteria simulated by CellEngine.
//
// Water is NOT simulated as molecules. It is represented by "fields" (implicit solvent):
//   1) friction and random kicks (Langevin thermostat / Brownian dynamics) - computed from the viscosity,
//   2) screening of electric charges by water and by dissolved ions (Debye-Hueckel) - computed from the dielectric constant and the ionic strength.
// So the numbers below are everything the molecular dynamics needs to know about the solvent.
//
// MEASURED values are marked [M] with the source, values that are my ESTIMATES are marked [E] - calibrate them when you have data.

#include <string>

#include "CellEngineMolecularDynamicsSimulationTypes.h"

namespace CellEngineMDS
{
    // static relative dielectric constant of water (Malmberg and Maryott 1956, valid 0-100 Celsius): 78.3 at 25 C, 74.2 at 37 C
    inline MDSRealType ComputeRelativeDielectricConstantOfWater(const MDSRealType TemperatureInKelvins)
    {
        const MDSRealType T = TemperatureInKelvins - 273.15;
        return 87.740 - 0.40008 * T + 9.398e-4 * T * T - 1.410e-6 * T * T * T;
    }

    // viscosity of water in Pa*s (Vogel equation): 0.890 mPa*s at 25 C, 0.690 mPa*s at 37 C
    inline MDSRealType ComputeViscosityOfWaterInPascalSeconds(const MDSRealType TemperatureInKelvins)
    {
        return 2.414e-5 * std::pow(10.0, 247.8 / (TemperatureInKelvins - 140.0));
    }

    struct CellEnvironment
    {
        std::string Name;
        MDSRealType TemperatureInKelvins{ 310.15 };
        MDSRealType IonicStrengthInMolPerLiter{ 0.15 };
        MDSRealType pH{ 7.4 };
        MDSRealType RelativeDielectricConstantOfSolvent{ 74.2 };
        MDSRealType ViscosityOfWaterInPascalSeconds{ 6.9e-4 };
        // viscosity of the liquid BETWEEN the macromolecules that are simulated explicitly, relative to water (used by the rigid body Brownian dynamics, where crowding comes from explicit collisions)
        MDSRealType SolventViscosityRelativeToWaterWhenCrowdersAreExplicit{ 1.0 };
        // how many times slower a protein of the size of GFP diffuses in the cytoplasm than in water (use it as viscosity ratio when ONE particle is simulated alone and the crowd is not present explicitly)
        MDSRealType ProteinDiffusionSlowdownInCytoplasm{ 10.0 };
        // information about crowding (not used in equations, useful for checks of how full a simulated sector is)
        MDSRealType MacromoleculeConcentrationInGramsPerLiter{ 300.0 };
        MDSRealType MacromoleculeVolumeFraction{ 0.3 };
        MDSRealType FreeMagnesiumInMolPerLiter{ 0.0015 };
        MDSRealType CellDiameterInNanometers{ 400.0 };

        [[nodiscard]] MDSRealType GetThermalEnergyInKcalPerMol() const
        {
            return Units::BoltzmannConstantInKcalPerMolPerKelvin * TemperatureInKelvins;
        }

        // Debye screening length of a 1:1 electrolyte: 9.6 A at 0.1 M and 25 C; 7.9 A at 0.15 M and 37 C
        [[nodiscard]] MDSRealType GetDebyeLengthInAngstroms() const
        {
            if (IonicStrengthInMolPerLiter <= 0.0)
                return std::numeric_limits<MDSRealType>::infinity();
            const MDSRealType Numerator = RelativeDielectricConstantOfSolvent * Units::VacuumPermittivityInFaradsPerMeter * Units::BoltzmannConstantInJoulesPerKelvin * TemperatureInKelvins;
            const MDSRealType Denominator = 2.0 * Units::AvogadroConstant * Units::ElementaryChargeInCoulombs * Units::ElementaryChargeInCoulombs * IonicStrengthInMolPerLiter * 1000.0;
            return std::sqrt(Numerator / Denominator) * 1e10;
        }

        // translational diffusion coefficient of a sphere (Stokes-Einstein) in A^2/ps; 1 A^2/ps = 10^4 um^2/s
        [[nodiscard]] MDSRealType GetTranslationalDiffusionCoefficient(const MDSRealType HydrodynamicRadiusInAngstroms, const MDSRealType ViscosityRelativeToWater) const
        {
            const MDSRealType Viscosity = ViscosityOfWaterInPascalSeconds * ViscosityRelativeToWater;
            return Units::BoltzmannConstantInJoulesPerKelvin * TemperatureInKelvins / (6.0 * Units::Pi * Viscosity * HydrodynamicRadiusInAngstroms * 1e-10) * 1e8;
        }

        // rotational diffusion coefficient of a sphere (Stokes-Einstein-Debye) in rad^2/ps
        [[nodiscard]] MDSRealType GetRotationalDiffusionCoefficient(const MDSRealType HydrodynamicRadiusInAngstroms, const MDSRealType ViscosityRelativeToWater) const
        {
            const MDSRealType Viscosity = ViscosityOfWaterInPascalSeconds * ViscosityRelativeToWater;
            const MDSRealType RadiusInMeters = HydrodynamicRadiusInAngstroms * 1e-10;
            return Units::BoltzmannConstantInJoulesPerKelvin * TemperatureInKelvins / (8.0 * Units::Pi * Viscosity * RadiusInMeters * RadiusInMeters * RadiusInMeters) * 1e-12;
        }

        void SetTemperatureAndRecomputeWaterProperties(const MDSRealType NewTemperatureInKelvins)
        {
            TemperatureInKelvins = NewTemperatureInKelvins;
            RelativeDielectricConstantOfSolvent = ComputeRelativeDielectricConstantOfWater(NewTemperatureInKelvins);
            ViscosityOfWaterInPascalSeconds = ComputeViscosityOfWaterInPascalSeconds(NewTemperatureInKelvins);
        }
    };

    // JCVI-syn3A - the minimal cell of the J. Craig Venter Institute
    //   [M] grown at 37 C in SP4 medium, cell radius 200-250 nm, 500-820 ribosomes per cell (Gilbert et al., Front. Mol. Biosci. 8:644133, 2021)
    //   [E] ionic strength, pH, crowding and diffusion slowdown are not measured for this cell; values typical for mycoplasmas and other bacteria are assumed
    inline CellEnvironment CreateCellEnvironmentOfJCVISyn3A()
    {
        CellEnvironment Environment;
        Environment.Name = "JCVI-syn3A";
        Environment.SetTemperatureAndRecomputeWaterProperties(310.15);
        Environment.IonicStrengthInMolPerLiter = 0.15;
        Environment.pH = 7.4;
        Environment.SolventViscosityRelativeToWaterWhenCrowdersAreExplicit = 1.0;
        Environment.ProteinDiffusionSlowdownInCytoplasm = 10.0;
        Environment.MacromoleculeConcentrationInGramsPerLiter = 270.0;
        Environment.MacromoleculeVolumeFraction = 0.25;
        Environment.FreeMagnesiumInMolPerLiter = 0.0015;
        Environment.CellDiameterInNanometers = 400.0;
        return Environment;
    }

    // Mycoplasma genitalium G37 - the natural minimal bacterium (whole cell structural model of Maritan et al., J. Mol. Biol. 434:167351, 2022)
    //   [M] grown at 37 C; the cell is about 300 nm wide
    //   [E] all other values assumed the same as for JCVI-syn3A
    inline CellEnvironment CreateCellEnvironmentOfMycoplasmaGenitalium()
    {
        CellEnvironment Environment = CreateCellEnvironmentOfJCVISyn3A();
        Environment.Name = "Mycoplasma genitalium";
        Environment.CellDiameterInNanometers = 300.0;
        return Environment;
    }

    // Escherichia coli K-12 in exponential growth
    //   [M] 37 C; cytoplasmic K+ 0.1-0.6 mol/l depending on the osmolarity of the medium (Epstein and Schultz, J. Gen. Physiol. 49:221, 1965) - 0.15 mol/l is the
    //       effective ionic strength most often used in Brownian dynamics models of the E. coli cytoplasm (McGuffee and Elcock, PLoS Comput. Biol. 6:e1000694, 2010)
    //   [M] 300-400 g/l of macromolecules (Zimmerman and Trach, J. Mol. Biol. 222:599, 1991); pH 7.4-7.8
    //   [M] GFP diffuses 7.7 um^2/s in the cytoplasm (Elowitz et al., J. Bacteriol. 181:197, 1999) and 87 um^2/s in water, which is 11 times slower
    inline CellEnvironment CreateCellEnvironmentOfEscherichiaColi()
    {
        CellEnvironment Environment;
        Environment.Name = "Escherichia coli";
        Environment.SetTemperatureAndRecomputeWaterProperties(310.15);
        Environment.IonicStrengthInMolPerLiter = 0.15;
        Environment.pH = 7.6;
        Environment.SolventViscosityRelativeToWaterWhenCrowdersAreExplicit = 1.0;
        Environment.ProteinDiffusionSlowdownInCytoplasm = 11.0;
        Environment.MacromoleculeConcentrationInGramsPerLiter = 340.0;
        Environment.MacromoleculeVolumeFraction = 0.3;
        Environment.FreeMagnesiumInMolPerLiter = 0.0015;
        Environment.CellDiameterInNanometers = 1000.0;
        return Environment;
    }
}

#endif
