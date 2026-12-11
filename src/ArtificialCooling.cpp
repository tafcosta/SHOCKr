/*
 * ArtificialCooling.cpp
 *
 *  See ArtificialCooling.h.
 */

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include "ArtificialCooling.h"
#include "EquationsEulerPassiveScalar.h"

ArtificialCooling::ArtificialCooling(Grid& grid, EquationsEuler& equations, int mode,
                                     double windPressurePerDensity, double haloPressurePerDensity,
                                     double windFractionThreshold, double windCoolingRadius)
: energyRemoved(0.0), grid(grid), equations(equations), mode(mode),
  windPressurePerDensity(windPressurePerDensity), haloPressurePerDensity(haloPressurePerDensity),
  windFractionThreshold(windFractionThreshold), windCoolingRadius(windCoolingRadius)
{
	if (mode < 0 || mode > 3)
		throw std::runtime_error("artificialCooling must be 0, 1, 2 or 3");
}

void ArtificialCooling::apply() {

	if (mode == 0)
		return;

	for (int i = grid.minXIndex; i <= grid.maxXIndex; i++) {

		std::vector<double>& q = grid.quantities[i];

		const double rho   = q[EquationsEuler::DENS];
		const double rhoV2 = q[EquationsEuler::XMOM] * q[EquationsEuler::XMOM] / rho;
		const double p     = equations.getPressure(q);
		const double windFraction = q[EquationsEulerPassiveScalar::PASS] / rho;

		const bool isWind = windFraction >= windFractionThreshold;
		const bool coolWind = (mode == 1 || mode == 2)
		                      && (windCoolingRadius <= 0. || grid.getX(i) < windCoolingRadius);

		double pNew = p;
		if (isWind && coolWind)
			pNew = std::min(p, rho * windPressurePerDensity);
		else if (!isWind && (mode == 2 || mode == 3))
			pNew = std::min(p, rho * haloPressurePerDensity);

		if (pNew < p) {
			const double eNew = equations.totalEnergy(pNew, rhoV2);
			const double dV = grid.volume(i);
			energyRemoved += (q[EquationsEuler::ENERGY] - eNew) * dV;
			q[EquationsEuler::ENERGY] = eNew;
		}
	}
}

ArtificialCooling::~ArtificialCooling() {}
