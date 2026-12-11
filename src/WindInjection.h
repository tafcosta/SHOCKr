/*
 * WindInjection.h
 *
 *  Created on: 5 Nov 2026
 *      Author: Tiago Costa
 */

#ifndef SRC_WINDINJECTION_H_
#define SRC_WINDINJECTION_H_

#include "Grid.h"
#include "EquationsEuler.h"

class WindInjection {
public:
	WindInjection(Grid& grid, EquationsEuler& equations, double rhoWind, double velWind,
	              double pressureWind, int nCells);
	virtual ~WindInjection();
	// factor scales the mass, momentum and energy rates (wind time profile)
	void apply(double dt, double factor = 1.0);

	double massRate, momentumRate, energyRate;   // code units
	double energyInjected;                       // total so far, code units

private:
	Grid& grid;
	EquationsEuler& equations;
	int nCells;
	double volume;
};

#endif /* SRC_WINDINJECTION_H_ */
