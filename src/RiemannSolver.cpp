
/*
 * RiemannSolver.cpp
 *
 *  Created on: 23 Dec 2023
 *      Author: Tiago Costa
 */

#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

#include "Equations.h"
#include "EquationsEuler.h"
#include "Grid.h"
#include "RiemannSolver.h"

void RiemannSolver::setFluxes(void){
	maxSpeed = 0.;
	faceSpeed.assign(grid.fluxes.size(), 0.);

	for(int i = grid.minXIndex; i <= (grid.maxXIndex + 1); i++){
		lastSpeed = 0.;
		grid.fluxes[i] = numericalFlux(grid.quantities[i - 1], grid.quantities[i]);
		faceSpeed[i] = lastSpeed;
	}
}

double RiemannSolver::timestep(double CFL) const {
	double dt = std::numeric_limits<double>::infinity();

	for(int i = grid.minXIndex; i <= grid.maxXIndex; i++){
		const double speed = std::max(faceSpeed[i], faceSpeed[i + 1]);
		if (speed > 0.)
			dt = std::min(dt, CFL * grid.width(i) / speed);
	}

	if (!std::isfinite(dt))
		throw std::runtime_error("Error: Invalid maxSpeed.");

	return dt;
}

RiemannSolver::RiemannSolver(Grid& grid, Equations& equations) : grid(grid), equations(equations), maxSpeed(0.), lastSpeed(0.) {

}

RiemannSolver::~RiemannSolver() {
	// TODO Auto-generated destructor stub
}
