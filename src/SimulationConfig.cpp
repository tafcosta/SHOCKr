/*
 * SimulationConfig.cpp
 *
 *  Created on: 25 Jan 2024
 *      Author: Tiago Costa
 */

#include <cmath>
#include <stdexcept>
#include <fstream>
#include <sstream>
#include <string>
#include "SimulationConfig.h"

SimulationConfig::SimulationConfig(const std::string& configFile) {
	readConfig(configFile);
}

void SimulationConfig::readConfig(const std::string& configFile) {
    std::ifstream file(configFile);
    std::string line;

    while (std::getline(file, line)) {
        std::istringstream iss(line);
        std::string key, value;

        if (!(iss >> key >> value))
            continue;

        if (key == "maxTime") {
            maxTime = std::stod(value);
        } else if (key == "outputTimeInterval") {
            outputTimeInterval = std::stod(value);
        } else if (key == "gridMin") {
            gridMin = std::stod(value);
        } else if (key == "gridMax") {
        	gridMax = std::stod(value);
        } else if (key == "NumberCells") {
        	gridNcell = std::stoi(value);
        } else if (key == "NumberGhostCells") {
        	gridNGhost = std::stoi(value);
        } else if (key == "gridSpacing") {
        	gridSpacing = value;
        } else if (key == "meshMotion") {
        	meshMotion = std::stod(value);
        } else if (key == "meshSplitWidth") {
        	meshSplitWidth = std::stod(value);
        } else if (key == "meshMergeWidth") {
        	meshMergeWidth = std::stod(value);
        } else if (key == "bgDensity") {
        	bgDensity = std::stod(value);
        } else if (key == "bgVel") {
        	bgVel = std::stod(value);
        } else if (key == "bgPressure") {
        	bgPressure = std::stod(value);
        } else if (key == "powerLawExponent") {
        	powerLawExponent = std::stod(value);
        } else if (key == "powerLawRadius") {
        	powerLawRadius = std::stod(value);
        } else if (key == "gasProfile") {
        	gasProfile = value;
        } else if (key == "gravity") {
        	gravity = std::stoi(value);
        } else if (key == "blackHoleMass") {
        	blackHoleMass = std::stod(value);
        } else if (key == "haloMass") {
        	haloMass = std::stod(value);
        } else if (key == "haloConcentration") {
        	haloConcentration = std::stod(value);
        } else if (key == "baryonFraction") {
        	baryonFraction = std::stod(value);
        } else if (key == "sisSigma") {
        	sisSigma = std::stod(value);
        } else if (key == "gasFraction") {
        	gasFraction = std::stod(value);
        } else if (key == "outerBoundary") {
        	outerBoundary = value;
        } else if (key == "innerBoundary") {
        	innerBoundary = value;
        } else if (key == "subsonicBoundary") {
        	subsonicBoundary = value;
        } else if (key == "subsonicRelaxTime") {
        	subsonicRelaxTime = std::stod(value);
        } else if (key == "windProfile") {
        	windProfile = value;
        } else if (key == "windOnTime") {
        	windOnTime = std::stod(value);
        } else if (key == "windPeriod") {
        	windPeriod = std::stod(value);
        } else if (key == "windRampTime") {
        	windRampTime = std::stod(value);
        } else if (key == "windProfileFile") {
        	windProfileFile = value;
        } else if (key == "windOffBoundary") {
        	windOffBoundary = value;
        } else if (key == "comptonFollowsWind") {
        	comptonFollowsWind = std::stoi(value);
        } else if (key == "shellTemperature") {
        	shellTemperature = std::stod(value);
        } else if (key == "windCoolingRadius") {
        	windCoolingRadius = std::stod(value);
        } else if (key == "artificialCooling") {
        	artificialCooling = std::stoi(value);
        } else if (key == "haloPressurePerDensity") {
        	haloPressurePerDensity = std::stod(value);
        } else if (key == "injectionCells") {
        	injectionCells = std::stoi(value);
        } else if (key == "comptonCooling") {
        	comptonCooling = std::stoi(value);
        } else if (key == "agnLuminosity") {
        	agnLuminosity = std::stod(value);
        } else if (key == "comptonTemperature") {
        	comptonTemperature = std::stod(value);
        } else if (key == "comptonRelativistic") {
        	comptonRelativistic = std::stoi(value);
        } else if (key == "windVel") {
        	windVel = std::stod(value);
        } else if (key == "windMassRate") {
        	windMassRate = std::stod(value);
        } else if (key == "windTemperature") {
        	windTemperature = std::stod(value);
        } else if (key == "windMach") {
        	windMach = std::stod(value);
        } else if (key == "windDensity" || key == "windPressure") {
        	throw std::runtime_error(key + " is no longer used: give windMassRate (M_sun/yr) and windTemperature (K) or windMach");
        } else if (key == "unitMassInCgs") {
        	unitMassInCgs = std::stod(value);
        } else if (key == "unitVelocityInCgs") {
        	unitVelocityInCgs = std::stod(value);
        } else if (key == "unitLengthInCgs") {
        	unitLengthInCgs = std::stod(value);
        } else if (key == "outputFile") {
        	outputFile = std::string(value);
        } else if (key == "redshift") {
           	redshift = std::stod(value);
        } else if (key == "stopRadius") {
        	stopRadius = std::stod(value);
        }
    }

    setWindState();
}

void SimulationConfig::setWindState() {
	const double solarMass      = 1.989e33;        // g
	const double secondsPerYear = 3.15576e7;
	const double protonMass     = 1.67262192e-24;  // g
	const double boltzmann      = 1.380649e-16;    // erg/K
	const double mu             = 0.6;             // as in ComptonCooling
	const double gamma          = 5. / 3.;

	if (!(windMassRate > 0.0) || !(windVel > 0.0))
		throw std::runtime_error("The wind needs windMassRate > 0 and windVel > 0");
	if ((windTemperature > 0.0) == (windMach > 0.0))
		throw std::runtime_error("Give one of windTemperature or windMach");

	const double unitTime     = unitLengthInCgs / unitVelocityInCgs;
	const double unitMassRate = unitMassInCgs / unitTime;
	const double massRate     = windMassRate * solarMass / secondsPerYear / unitMassRate;

	windDensity = massRate / (4.0 * M_PI * gridMin * gridMin * windVel);

	if (windTemperature > 0.0)
		windPressure = windDensity * boltzmann * windTemperature / (mu * protonMass)
		               / (unitVelocityInCgs * unitVelocityInCgs);
	else
		windPressure = windDensity * windVel * windVel / (gamma * windMach * windMach);

	if (shellTemperature > 0.0)
		shellPressurePerDensity = boltzmann * shellTemperature / (mu * protonMass) / (unitVelocityInCgs * unitVelocityInCgs);
}

SimulationConfig::~SimulationConfig() {
	// TODO Auto-generated destructor stub
}



