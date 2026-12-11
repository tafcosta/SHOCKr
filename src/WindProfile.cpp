/*
 * WindProfile.cpp
 */

#include <algorithm>
#include <cmath>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include "WindProfile.h"

WindProfile::WindProfile(const std::string& type, double onTime, double period, double rampTime,
                         const std::string& tableFile)
: type(type), onTime(onTime), period(period), rampTime(rampTime)
{
	if (type == "constant")
		return;
	if (type == "single" || type == "periodic") {
		if (!(onTime > 0.) || !(rampTime > 0.))
			throw std::runtime_error("windProfile " + type + " needs windOnTime > 0 and windRampTime > 0");
		if (type == "periodic" && !(period > onTime))
			throw std::runtime_error("windProfile periodic needs windPeriod > windOnTime");
		return;
	}
	if (type == "table") {
		std::ifstream in(tableFile);
		if (!in)
			throw std::runtime_error("Cannot open windProfileFile: " + tableFile);
		std::string line;
		while (std::getline(in, line)) {
			if (line.empty() || line[0] == '#')
				continue;
			std::istringstream s(line);
			double t, f;
			if (s >> t >> f) {
				if (f < 0.)
					throw std::runtime_error("windProfileFile: negative factor at t = " + std::to_string(t));
				if (!tableTime.empty() && t <= tableTime.back())
					throw std::runtime_error("windProfileFile: times must increase");
				tableTime.push_back(t);
				tableFactor.push_back(f);
			}
		}
		if (tableTime.empty())
			throw std::runtime_error("windProfileFile has no data: " + tableFile);
		return;
	}
	throw std::runtime_error("Unknown windProfile: " + type);
}

// One burst, as a function of the time since it started.
double WindProfile::burst(double phase, bool first) const {
	const double rise = first ? 1.0 : 1.0 - std::exp(-std::min(phase, onTime) / rampTime);
	if (phase < onTime)
		return rise;
	return rise * std::exp(-(phase - onTime) / rampTime);
}

double WindProfile::factor(double t) const {
	if (type == "constant")
		return 1.0;
	if (type == "single")
		return burst(t, true);
	if (type == "periodic") {
		const double n = std::floor(t / period);
		return burst(t - n * period, n == 0.);
	}
	// table
	if (t <= tableTime.front())
		return tableFactor.front();
	if (t >= tableTime.back())
		return tableFactor.back();
	const auto it = std::upper_bound(tableTime.begin(), tableTime.end(), t);
	const size_t k = it - tableTime.begin();
	const double w = (t - tableTime[k - 1]) / (tableTime[k] - tableTime[k - 1]);
	return (1. - w) * tableFactor[k - 1] + w * tableFactor[k];
}
