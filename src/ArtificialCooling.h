/*
 * ArtificialCooling.h
 *
 *  Test switch that imposes the radiative losses King's momentum-driven model
 *  assumes. Not a physical cooling function.
 *
 *  mode 0: off
 *  mode 1: wind cooled. Any cell whose wind fraction (passive scalar / density)
 *          is at least windFractionThreshold is set to the wind temperature
 *          (P/rho = windPressure/windDensity) every step, so the shocked wind
 *          keeps no thermal energy and pushes only with its momentum.
 *  mode 2: wind and shell cooled. As mode 1, and any other cell with
 *          P/rho > haloPressurePerDensity is set back to that value, so the
 *          forward shock is isothermal at the halo temperature and the
 *          swept-up halo gas collapses into a thin shell.
 *  mode 3: shell cooled only. The swept-up gas is cooled as in mode 2, the
 *          shocked wind is left alone (an adiabatic bubble inside a radiative
 *          shell, as in Weaver et al. 1977).
 *
 *  haloPressurePerDensity is the shell temperature floor: the halo P/rho by
 *  default, or shellTemperature if that is given.
 *  windCoolingRadius > 0 restricts the wind cooling (modes 1, 2) to r < windCoolingRadius,
 *  e.g. King's cooling radius, instead of the whole grid.
 *
 *  energyRemoved records the thermal energy taken out (code units).
 */

#ifndef SRC_ARTIFICIALCOOLING_H_
#define SRC_ARTIFICIALCOOLING_H_

#include "Grid.h"
#include "EquationsEuler.h"

class ArtificialCooling {
public:
	ArtificialCooling(Grid& grid, EquationsEuler& equations, int mode,
	                  double windPressurePerDensity, double haloPressurePerDensity,
	                  double windFractionThreshold = 0.5, double windCoolingRadius = 0.0);
	virtual ~ArtificialCooling();
	void apply();

	double energyRemoved;

private:
	Grid& grid;
	EquationsEuler& equations;
	int mode;
	double windPressurePerDensity, haloPressurePerDensity, windFractionThreshold, windCoolingRadius;
};

#endif /* SRC_ARTIFICIALCOOLING_H_ */
