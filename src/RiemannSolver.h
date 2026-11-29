/*
 * RiemannSolver.h
 *
 *  Created on: 23 Dec 2023
 *      Author: ntc132
 */

#ifndef SRC_RIEMANNSOLVER_H_
#define SRC_RIEMANNSOLVER_H_

#include "Equations.h"
#include "Grid.h"

class RiemannSolver {
public:
	RiemannSolver(Grid& grid, Equations& equations);
	virtual ~RiemannSolver();

	Grid& grid;
	Equations& equations;

	double maxSpeed;
	std::vector<double> faceSpeed;
	double meshMotion = 0.;

	void setFluxes();
	double timestep(double CFL) const;

	virtual std::vector<double> numericalFlux(std::vector<double>& quantitiesLeft, std::vector<double>& quantitiesRight){return std::vector<double>(equations.nCons(), 0.0);};

protected:
	double lastSpeed;
	double lastFaceVelocity = 0.;
	bool   currentFaceFixed = true;

};

#endif /* SRC_RIEMANNSOLVER_H_ */
