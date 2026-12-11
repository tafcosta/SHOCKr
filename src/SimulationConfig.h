/*
 * SimulationConfig.h
 *
 *  Created on: 25 Jan 2024
 *      Author: Tiago Costa
 */

#ifndef SRC_SIMULATIONCONFIG_H_
#define SRC_SIMULATIONCONFIG_H_

#include <fstream>
#include <sstream>
#include <string>

class SimulationConfig {
public:
    // Simulation parameters
    double maxTime;
    double outputTimeInterval;

    // Grid parameters
    double gridMin;
    double gridMax;
    int gridNcell;
    int gridNGhost;
    std::string gridSpacing = "uniform";   // "uniform" or "log"
    double meshMotion     = 0.0;
    double meshSplitWidth = 2.0;
    double meshMergeWidth = 0.2;

    // Background parameters
    double bgDensity, bgVel, bgPressure;
    double powerLawExponent = 0.0;
    double powerLawRadius   = -1.0;
    std::string gasProfile  = "nfw";
    double haloConcentration, haloMass, baryonFraction;
    double redshift = 0.0;
    double stopRadius = 0.0;               //
    double sisSigma    = 200.0;            // SIS velocity dispersion, km/s (code velocity)
    double gasFraction = 0.16;             // SIS gas fraction f_g

    // Gravity
    int    gravity       = 1;
    double blackHoleMass = 1.e7;          // code units

    // Compton cooling by the AGN radiation field
    int    comptonCooling     = 0;        // 0 = off, 1 = cooling and heating, 2 = cooling only
    double agnLuminosity      = 0.0;      // erg/s
    double comptonTemperature = 2.e7;     // K
    int    comptonRelativistic = 0;       // 1 = include relativistic correction for hot electrons

    // Outer boundary: "zerogradient" (default) or "fixed" (ghost cells stay at the initial profile)
    std::string outerBoundary = "zerogradient";

    // Inner boundary: "wind" (default, wind enters through the ghost cells) or
    // "injection" (reflecting wall at r_in, wind added as a source in the first
    // injectionCells cells, see WindInjection.h)
    std::string innerBoundary = "wind";
    // Ghost-cell treatment of a subsonic wind: gross (default), dirichlet or riemann (see BoundaryWind.h)
    std::string subsonicBoundary = "gross";
    // riemann only: time (code units) over which the mass flux at r_in is relaxed to the wind value (0 = off)
    double subsonicRelaxTime = 0.0;

    // Wind time profile (see WindProfile.h): constant, single, periodic or table
    std::string windProfile = "constant";
    double windOnTime   = 0.0;     // burst length (code units)
    double windPeriod   = 0.0;     // periodic: time between burst starts
    double windRampTime = 0.0;     // e-folding time of the rise and decay
    std::string windProfileFile = "";
    std::string windOffBoundary = "outflow";   // inner boundary while the wind is off: outflow or reflective
    int    comptonFollowsWind = 1; // 1 = AGN luminosity for Compton cooling scales with the wind profile
    int    injectionCells     = 4;

    // Artificial cooling test (see ArtificialCooling.h): 0 = off, 1 = wind,
    // 2 = wind and swept-up shell, 3 = shell only. haloPressurePerDensity <= 0 means sisSigma^2
    int    artificialCooling      = 0;
    double haloPressurePerDensity = 0.0;
    double shellTemperature       = 0.0;   // K; if > 0, the shell floor for modes 2 and 3 (overrides haloPressurePerDensity)
    double windCoolingRadius      = 0.0;   // code units; if > 0, wind cooling (modes 1, 2) only at r < windCoolingRadius
    double shellPressurePerDensity = 0.0;  // derived from shellTemperature

    // Wind parameters
    double windVel;
    double windMassRate    = -1.0;   // M_sun/yr
    double windTemperature = -1.0;   // K (mu = 0.6)
    double windMach        = -1.0;   // Mach number at gridMin, alternative to windTemperature

    // Wind state at gridMin in code units, set from the input above by setWindState()
    double windDensity  = -1.0;
    double windPressure = -1.0;

    // Units
    double unitLengthInCgs, unitMassInCgs, unitVelocityInCgs;

    // Output File
    std::string outputFile;

    SimulationConfig(const std::string& configFile);
    virtual ~SimulationConfig();

private:
    void readConfig(const std::string& configFile);
    void setWindState();
};

#endif /* SRC_SIMULATIONCONFIG_H_ */
