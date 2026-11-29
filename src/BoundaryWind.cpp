/*
 * BoundaryWind.cpp
 *
 *  Created on: 22 Dec 2023
 *      Author: Tiago Costa
 */

#include "BoundaryWind.h"
#include "Equations.h"
#include "EquationsEuler.h"
#include "Grid.h"

#include <iostream>
#include <cstdio>
#include <cmath>

void BoundaryWind::setBoundaries(double time){
	double machNumber = velWind/getSoundSpeed((static_cast<EquationsEuler*>(&equations))->gamma, rhoWind, pressureWind);

	if(time > 1.0){
		rhoWindDecay = rhoWind * std::exp(-time/1.e-3);
		pressureWindDecay = pressureWind * std::exp(-time/1.e-3);
	} else {
		rhoWindDecay = rhoWind;
		pressureWindDecay = pressureWind;
	}

	for(int i = 0; i < grid.nx + 2 * grid.nGhost; i++){
		if (i < grid.minXIndex){

			if (reflectiveInnerBoundary){
				grid.quantities[i] = grid.quantities[2 * grid.minXIndex - 1 - i];
				grid.quantities[i][EquationsEuler::XMOM] *= -1.0;
			}
			else if (machNumber > 1)
				doSupersonicWind(i);
			else
				doSubsonicWindGross(i);
		}
		else if(i > grid.maxXIndex && !fixedOuterBoundary)
			grid.quantities[i] = grid.quantities[grid.maxXIndex];
	}
}

void BoundaryWind::doSupersonicWind(int i){
	grid.quantities[i][EquationsEuler::DENS]   = rhoWindDecay;
	grid.quantities[i][EquationsEuler::XMOM]   = rhoWindDecay * velWind;
	grid.quantities[i][EquationsEuler::ENERGY] = (static_cast<EquationsEuler*>(&equations))->totalEnergy(pressureWindDecay, rhoWindDecay * std::pow(velWind, 2.));
}

void BoundaryWind::doSubsonicWindGross(int i){

	std::vector<double> primitiveDerivatives (3, 0.0), primitiveDerivativesWind (3, 0.0), primitiveDerivativesMixed (3, 0.0);

	double rho, rho_j, rho_k, vx, vel_j, vel_k, p, p_j, p_k, soundSpeed;
	double rhoGhost, velGhost, pGhost;
	double gamma = (static_cast<EquationsEuler*>(&equations))->gamma;

	rho   = grid.quantities[grid.minXIndex][EquationsEuler::DENS];
	rho_j = grid.quantities[grid.minXIndex + 1][EquationsEuler::DENS];
	rho_k = grid.quantities[grid.minXIndex + 2][EquationsEuler::DENS];

	vx    = grid.quantities[grid.minXIndex][EquationsEuler::XMOM]/grid.quantities[grid.minXIndex][EquationsEuler::DENS];
	vel_j = grid.quantities[grid.minXIndex + 1][EquationsEuler::XMOM]/grid.quantities[grid.minXIndex + 1][EquationsEuler::DENS];
	vel_k = grid.quantities[grid.minXIndex + 2][EquationsEuler::XMOM]/grid.quantities[grid.minXIndex + 2][EquationsEuler::DENS];

	p     = (static_cast<EquationsEuler*>(&equations))->getPressure(grid.quantities[grid.minXIndex]);
	p_j   = (static_cast<EquationsEuler*>(&equations))->getPressure(grid.quantities[grid.minXIndex + 1]);
	p_k   = (static_cast<EquationsEuler*>(&equations))->getPressure(grid.quantities[grid.minXIndex + 2]);

	soundSpeed = std::sqrt(gamma * p/rho);

	// Derivatives at the inner face, from a parabola through the first three cell
	// centres. On a uniform grid this is (-f_k + 3 f_j - 2 f) / dx.
	const double xf = grid.xLeft(grid.minXIndex);
	const double x0 = grid.getX(grid.minXIndex);
	const double x1 = grid.getX(grid.minXIndex + 1);
	const double x2 = grid.getX(grid.minXIndex + 2);
	const double c0 = (2 * xf - x1 - x2) / ((x0 - x1) * (x0 - x2));
	const double c1 = (2 * xf - x0 - x2) / ((x1 - x0) * (x1 - x2));
	const double c2 = (2 * xf - x0 - x1) / ((x2 - x0) * (x2 - x1));

	primitiveDerivatives[0]     = c0 * rho + c1 * rho_j + c2 * rho_k;
	primitiveDerivatives[1]     = c0 * vx  + c1 * vel_j + c2 * vel_k;
	primitiveDerivatives[2]     = c0 * p   + c1 * p_j   + c2 * p_k;

	double l1 = (vx - soundSpeed) * (primitiveDerivatives[2] - rho * soundSpeed * primitiveDerivatives[1]);

	//std::cout << "L1 = " << l1 << " " << rho << " " << vx << " " << p << std::endl;

	rhoGhost = rhoWind;
	velGhost = velWind;
	//pGhost   = p - grid.dx * (l1 * vx / (vx * vx - soundSpeed * soundSpeed));
	// Extrapolate from the first cell centre to the nearest ghost cell centre
	const double ghostDistance = x0 - grid.getX(grid.minXIndex - 1);
	pGhost   = p - ghostDistance * (l1 * velWind / (velWind * velWind - soundSpeed * soundSpeed));

	grid.quantities[i][EquationsEuler::DENS]   = rhoGhost;
	grid.quantities[i][EquationsEuler::XMOM]   = rhoGhost * velGhost;
	grid.quantities[i][EquationsEuler::ENERGY] = (static_cast<EquationsEuler*>(&equations))->totalEnergy(pGhost,rhoGhost * std::pow(velGhost, 2.));

}

double BoundaryWind::getSoundSpeed(double gamma, double density, double pressure){
	if (density == 0)
        throw std::invalid_argument("Wind density cannot be zero.");

	return std::sqrt(gamma * pressure / density);
}

std::vector<double> BoundaryWind::matrixMultiply(std::vector<std::vector<double> > matrix, std::vector<double> vector){
	std::vector<double> product (3, 0.0);

	for(int i = 0; i <= 2; i++)
		for(int j = 0; j <= 2; j++)
			product[i] += matrix[i][j] * vector[j];

	return product;
}



BoundaryWind::~BoundaryWind() {
	// TODO Auto-generated destructor stub
}

