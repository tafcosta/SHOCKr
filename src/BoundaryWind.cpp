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
#include <stdexcept>
#include <algorithm>

void BoundaryWind::setBoundaries(double time){
	double machNumber = velWind/getSoundSpeed((static_cast<EquationsEuler*>(&equations))->gamma, rhoWind, pressureWind);

	// Wind time profile: density and pressure scale with f (velocity and temperature kept)
	windFactor = profile ? profile->factor(time) : 1.0;
	windActive = profile ? !profile->isOff(time) : true;
	rhoWindDecay      = rhoWind * windFactor;
	pressureWindDecay = pressureWind * windFactor;

	if (windActive && !reflectiveInnerBoundary && machNumber <= 1 && subsonicMode == "riemann")
		relaxMassFlux(time);
	lastTime = time;

	for(int i = 0; i < grid.nx + 2 * grid.nGhost; i++){
		if (i < grid.minXIndex){

			if (reflectiveInnerBoundary || (!windActive && windOffBoundary == "reflective")){
				grid.quantities[i] = grid.quantities[2 * grid.minXIndex - 1 - i];
				grid.quantities[i][EquationsEuler::XMOM] *= -1.0;
			}
			else if (!windActive && windOffBoundary == "outflow")
				grid.quantities[i] = grid.quantities[grid.minXIndex];
			else if (!windActive)
				throw std::invalid_argument("Unknown windOffBoundary: " + windOffBoundary);
			else if (machNumber > 1 || subsonicMode == "dirichlet")
				doSupersonicWind(i);
			else if (subsonicMode == "riemann")
				doSubsonicWindRiemann(i);
			else if (subsonicMode == "gross")
				doSubsonicWindGross(i);
			else
				throw std::invalid_argument("Unknown subsonicBoundary: " + subsonicMode);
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

	rhoGhost = rhoWindDecay;
	velGhost = velWind;
	//pGhost   = p - grid.dx * (l1 * vx / (vx * vx - soundSpeed * soundSpeed));
	// Extrapolate from the first cell centre to the nearest ghost cell centre
	const double ghostDistance = x0 - grid.getX(grid.minXIndex - 1);
	pGhost   = p - ghostDistance * (l1 * velWind / (velWind * velWind - soundSpeed * soundSpeed));
	if (!(pGhost > 0.))
		throw std::runtime_error("subsonicBoundary gross: ghost pressure <= 0 (pressure gradient at r_in too steep "
		                         "for the extrapolation). Use subsonicBoundary riemann.");

	grid.quantities[i][EquationsEuler::DENS]   = rhoGhost;
	grid.quantities[i][EquationsEuler::XMOM]   = rhoGhost * velGhost;
	grid.quantities[i][EquationsEuler::ENERGY] = (static_cast<EquationsEuler*>(&equations))->totalEnergy(pGhost,rhoGhost * std::pow(velGhost, 2.));

}

// Characteristic inflow for a subsonic wind. Two waves enter the grid at r_in (entropy, speed v,
// and the forward sound wave, speed v + c) and one leaves (backward sound wave, speed v - c).
// Fix the two incoming quantities at their wind values: entropy K = p/rho^gamma and
// J+ = v + 2c/(gamma-1). Take the outgoing J- = v - 2c/(gamma-1) from the first interior cell.
// Then v = (J+ + J-)/2, c = (gamma-1)(J+ - J-)/4, rho = (c^2/(gamma K))^(1/(gamma-1)), p = K rho^gamma.
// A sound wave arriving from the grid changes J- only, so the ghost state follows it and the
// Riemann problem at r_in passes the wave out instead of reflecting it. The price: the mass flux
// at r_in is not fixed but adjusts to the pressure outside, as it must for a subsonic wind.
// If the outside pressure is too low the flow chokes: sonic at r_in, Mdot at its maximum.
void BoundaryWind::doSubsonicWindRiemann(int i){

	auto* euler = static_cast<EquationsEuler*>(&equations);
	const double gamma = euler->gamma;
	const double gm1   = gamma - 1.0;

	const double cWind      = getSoundSpeed(gamma, rhoWindDecay, pressureWindDecay);
	const double jPlus      = velWind + 2.0 * cWind / gm1 + jPlusShift;
	const double entropyK   = pressureWindDecay / std::pow(rhoWindDecay, gamma);

	std::vector<double>& q0 = grid.quantities[grid.minXIndex];
	const double rho0 = q0[EquationsEuler::DENS];
	const double v0   = q0[EquationsEuler::XMOM] / rho0;
	const double c0   = std::sqrt(gamma * euler->getPressure(q0) / rho0);
	const double jMinus = v0 - 2.0 * c0 / gm1;

	double vGhost = 0.5 * (jPlus + jMinus);
	double cGhost = 0.25 * gm1 * (jPlus - jMinus);

	// Choked inflow: if the gas outside is at too low a pressure for a subsonic state with this
	// entropy and J+, the flow at r_in becomes sonic (the outgoing wave can no longer reach r_in).
	// Then v = c = J+ (gamma-1)/(gamma+1), the most a reservoir with these J+ and K can deliver.
	if (vGhost > cGhost) {
		cGhost = jPlus * gm1 / (gamma + 1.0);
		vGhost = cGhost;
	}
	if (!(cGhost > 0.))
		throw std::runtime_error("Riemann inflow boundary: non-positive sound speed in the ghost cell");

	const double rhoGhost = std::pow(cGhost * cGhost / (gamma * entropyK), 1.0 / gm1);
	const double pGhost   = entropyK * std::pow(rhoGhost, gamma);

	grid.quantities[i][EquationsEuler::DENS]   = rhoGhost;
	grid.quantities[i][EquationsEuler::XMOM]   = rhoGhost * vGhost;
	grid.quantities[i][EquationsEuler::ENERGY] = euler->totalEnergy(pGhost, rhoGhost * vGhost * vGhost);
}

// Nudge J+ so the mass flux through r_in relaxes to its wind value over subsonicRelaxTime.
// The mass flux is measured in the first interior cell (4 pi r^2 rho v, constant in a steady wind).
// To first order dMdot/Mdot = dJ+/(2v), so dJ+ = 2 v (dt/tau) (Mdot_wind - Mdot)/Mdot_wind brings
// Mdot back on the time tau. J+ is kept within one wind sound speed of its wind value.
void BoundaryWind::relaxMassFlux(double time){
	if (!(subsonicRelaxTime > 0.) || lastTime < 0.)
		return;
	const double dt = time - lastTime;
	if (!(dt > 0.))
		return;
	const std::vector<double>& q0 = grid.quantities[grid.minXIndex];
	const double r0 = grid.getX(grid.minXIndex), rIn = grid.xLeft(grid.minXIndex);
	const double mdot       = r0 * r0 * q0[EquationsEuler::XMOM];
	const double mdotTarget = rIn * rIn * rhoWindDecay * velWind;
	if (!(mdotTarget > 0.))
		return;
	const double cWind = getSoundSpeed((static_cast<EquationsEuler*>(&equations))->gamma, rhoWind, pressureWind);
	jPlusShift += 2.0 * velWind * std::min(dt / subsonicRelaxTime, 1.0) * (mdotTarget - mdot) / mdotTarget;
	jPlusShift  = std::max(-cWind, std::min(cWind, jPlusShift));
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

