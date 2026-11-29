/*
 * RiemannSolverHLLC.cpp
 *
 *  Created on: 20 Jan 2024
 *      Author: Tiago Costa
 */

#include "RiemannSolverHLLC.h"
#include "Equations.h"
#include "EquationsEuler.h"
#include "Grid.h"

#include <iostream>

std::vector<double> RiemannSolverHLLC::numericalFlux(std::vector<double>& quantitiesLeft, std::vector<double>& quantitiesRight){
	double csLeft, csRight, uLeft, uRight, sLeft, sRight, sStar;
	double* fluxLeft;
	double* fluxRight;
	std::vector<double> quantitiesLeftStar(equations.nCons());
	std::vector<double> quantitiesRightStar(equations.nCons());
	std::vector<double> flux_vector(equations.nCons());

	double rhoV2Left  = quantitiesLeft[EquationsEuler::XMOM] * quantitiesLeft[EquationsEuler::XMOM] / quantitiesLeft[EquationsEuler::DENS];
	double rhoV2Right = quantitiesRight[EquationsEuler::XMOM] * quantitiesRight[EquationsEuler::XMOM] / quantitiesRight[EquationsEuler::DENS];
	double pLeft  = (static_cast<EquationsEuler*>(&equations))->getPressure(quantitiesLeft[EquationsEuler::ENERGY],  rhoV2Left);
	double pRight = (static_cast<EquationsEuler*>(&equations))->getPressure(quantitiesRight[EquationsEuler::ENERGY], rhoV2Right);

	uLeft  = quantitiesLeft[EquationsEuler::XMOM]  / quantitiesLeft[EquationsEuler::DENS];
	uRight = quantitiesRight[EquationsEuler::XMOM] / quantitiesRight[EquationsEuler::DENS];
	csLeft = (static_cast<EquationsEuler*>(&equations))->getSoundSpeed(quantitiesLeft);
	csRight= (static_cast<EquationsEuler*>(&equations))->getSoundSpeed(quantitiesRight);

	sLeft  = std::min(uLeft - csLeft, uRight - csRight);
	sRight = std::max(uLeft + csLeft, uRight + csRight);
	sStar  =  (pRight - pLeft + quantitiesLeft[EquationsEuler::XMOM] * (sLeft - uLeft) - quantitiesRight[EquationsEuler::XMOM] * (sRight - uRight)) \
			/ (quantitiesLeft[EquationsEuler::DENS] * (sLeft - uLeft) - quantitiesRight[EquationsEuler::DENS] * (sRight - uRight));

	fluxLeft  = equations.getFlux(quantitiesLeft);
	fluxRight = equations.getFlux(quantitiesRight);

	const double w = (meshMotion > 0. && !currentFaceFixed) ? meshMotion * sStar : 0.;
	lastFaceVelocity = w;

	if(sLeft >= w){
		for(int k = 0; k < equations.nCons(); k++)
			flux_vector[k] = fluxLeft[k] - w * quantitiesLeft[k];
	}

	else if((sLeft <= w) && (sStar >= w)){

	    const double leftFactor = (sLeft - uLeft) / (sLeft - sStar);

	    quantitiesLeftStar[EquationsEuler::DENS]   = quantitiesLeft[EquationsEuler::DENS] * leftFactor;
	    quantitiesLeftStar[EquationsEuler::XMOM]   = quantitiesLeftStar[EquationsEuler::DENS] * sStar;
	    quantitiesLeftStar[EquationsEuler::ENERGY] =
	        quantitiesLeftStar[EquationsEuler::DENS] *
	        (quantitiesLeft[EquationsEuler::ENERGY] / quantitiesLeft[EquationsEuler::DENS]
	         + (sStar - uLeft) *
	         (sStar + pLeft / (quantitiesLeft[EquationsEuler::DENS] * (sLeft - uLeft))));

	    for (int k = EquationsEuler::ENERGY + 1; k < equations.nCons(); k++)
	        quantitiesLeftStar[k] = quantitiesLeft[k] * leftFactor;

	    for(int k = 0; k < equations.nCons(); k++)
	        flux_vector[k] = fluxLeft[k] + sLeft * (quantitiesLeftStar[k] - quantitiesLeft[k]) - w * quantitiesLeftStar[k];
	}

	else if((sStar <= w) && (sRight >= w)){

	    const double rightFactor = (sRight - uRight) / (sRight - sStar);

	    quantitiesRightStar[EquationsEuler::DENS]   = quantitiesRight[EquationsEuler::DENS] * rightFactor;
	    quantitiesRightStar[EquationsEuler::XMOM]   = quantitiesRightStar[EquationsEuler::DENS] * sStar;
	    quantitiesRightStar[EquationsEuler::ENERGY] =
	        quantitiesRightStar[EquationsEuler::DENS] *
	        (quantitiesRight[EquationsEuler::ENERGY] / quantitiesRight[EquationsEuler::DENS]
	         + (sStar - uRight) *
	         (sStar + pRight / (quantitiesRight[EquationsEuler::DENS] * (sRight - uRight))));

	    for (int k = EquationsEuler::ENERGY + 1; k < equations.nCons(); k++)
	        quantitiesRightStar[k] = quantitiesRight[k] * rightFactor;

	    for(int k = 0; k < equations.nCons(); k++)
	        flux_vector[k] = fluxRight[k] + sRight * (quantitiesRightStar[k] - quantitiesRight[k]) - w * quantitiesRightStar[k];
	}

	else if(sRight <= w)
		for(int k = 0; k < equations.nCons(); k++)
			flux_vector[k] = fluxRight[k] - w * quantitiesRight[k];

	setMaxSpeed(sLeft - w, sRight - w);

	delete[] fluxLeft;
	delete[] fluxRight;

	return flux_vector;
}

void RiemannSolverHLLC::setMaxSpeed(double sLeft, double sRight){
	lastSpeed = std::max(std::abs(sLeft), std::abs(sRight));
	if(maxSpeed  < lastSpeed)
		maxSpeed = lastSpeed;
}

RiemannSolverHLLC::~RiemannSolverHLLC() {
	// TODO Auto-generated destructor stub
}

