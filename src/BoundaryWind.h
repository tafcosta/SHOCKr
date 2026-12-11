/*
 * BoundaryWind.h
 *
 *  Created on: 22 Dec 2023
 *      Author: Tiago Costa
 */

#ifndef SRC_BOUNDARYWINDTMP_H_
#define SRC_BOUNDARYWINDTMP_H_

#include "Boundary.h"
#include "EquationsEuler.h"
#include "Grid.h"
#include "WindProfile.h"
#include <string>

class BoundaryWind: public Boundary {
public:
	BoundaryWind(double rhoWind, double velWind, double pressureWind, Grid& grid, EquationsEuler& equations) \
	: Boundary(grid, equations), rhoWind(rhoWind), velWind(velWind), pressureWind(pressureWind) {};

	virtual ~BoundaryWind();
	void setBoundaries(double time) override;

	// Outer boundary: false = zero gradient (copy the last cell), true = keep the
	// ghost cells at their initial values (holds a hydrostatic atmosphere in place)
	bool fixedOuterBoundary = false;

	// Inner boundary: false = wind enters through the ghost cells, true = reflecting
	// wall (no gas in or out at r_in), used with WindInjection
	bool reflectiveInnerBoundary = false;

	// Inner boundary for a subsonic wind (|v| < c_s at r_in):
	// "gross"     : rho and v fixed, p from the outgoing wave amplitude (Gross & Fasel ghost cells
	//               with the fixed-velocity inflow condition). Holds the mass flux but reflects
	//               sound coming from the grid (R ~ +1 at low Mach, > 1 above M ~ 0.3).
	// "dirichlet" : rho, v and p all fixed in the ghost cells, as for a supersonic wind
	// "riemann"   : entropy and incoming Riemann invariant J+ = v + 2c/(gamma-1) fixed at the
	//               wind values, outgoing invariant J- = v - 2c/(gamma-1) taken from the first
	//               interior cell. Lets sound waves leave through r_in. The mass flux then
	//               follows the outside pressure, unless subsonicRelaxTime > 0.
	std::string subsonicMode = "gross";

	// riemann only: if > 0, J+ is nudged so the mass flux at r_in relaxes to the wind value over
	// this time (code units). Sound waves faster than this still leave; the mean Mdot holds.
	double subsonicRelaxTime = 0.0;

	// Time dependence of the wind (null = constant). While it is off, the inner boundary is
	// "outflow" (copy of the first cell: gas can leave or fall back through r_in) or "reflective".
	const WindProfile* profile = nullptr;
	std::string windOffBoundary = "outflow";

	// Current wind factor and whether the wind is on, set by setBoundaries
	double windFactor = 1.0;
	bool windActive = true;

protected:
	double rhoWindDecay, pressureWindDecay, rhoWind, velWind, pressureWind;

	double jPlusShift = 0.0, lastTime = -1.0;

	void doSubsonicWindGross(int i);
	void relaxMassFlux(double time);
	void doSubsonicWindRiemann(int i);
	void doSupersonicWind(int i);

	double getSoundSpeed(double gamma, double density, double pressure);
	std::vector<double> matrixMultiply(std::vector<std::vector<double> > matrix, std::vector<double> vector);
};

#endif /* SRC_BOUNDARYWINDTMP_H_ */
