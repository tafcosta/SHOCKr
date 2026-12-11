/*
 * WindProfile.h
 *
 *  Time dependence of the wind: a factor f(t) >= 0 that multiplies the wind mass flux (wind
 *  density and pressure are scaled, velocity and temperature kept) and, if asked, the AGN
 *  luminosity used for Compton cooling.
 *
 *  constant : f = 1
 *  single   : f = 1 for t < onTime, then exp(-(t - onTime)/rampTime)
 *  periodic : bursts of length onTime every period. The first burst starts at full power;
 *             later ones rise as 1 - exp(-phase/rampTime). After each burst f decays as
 *             exp(-(phase - onTime)/rampTime) from the value it had reached.
 *  table    : f(t) read from a file with two columns, t (code units) and f, interpolated
 *             linearly and held at the end values outside the table.
 *
 *  The wind counts as off when f < offThreshold. The inner boundary then switches to
 *  windOffBoundary (see BoundaryWind).
 */

#ifndef SRC_WINDPROFILE_H_
#define SRC_WINDPROFILE_H_

#include <string>
#include <vector>

class WindProfile {
public:
	WindProfile(const std::string& type, double onTime, double period, double rampTime,
	            const std::string& tableFile = "");
	double factor(double t) const;
	bool isOff(double t) const { return factor(t) < offThreshold; }

	double offThreshold = 1e-8;

private:
	std::string type;
	double onTime, period, rampTime;
	std::vector<double> tableTime, tableFactor;
	double burst(double phase, bool first) const;
};

#endif /* SRC_WINDPROFILE_H_ */
