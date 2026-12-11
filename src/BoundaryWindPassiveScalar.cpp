/*
 * BoundaryWindPassiveScalar.cpp
 *
 *  Created on: 15 Jan 2024
 *      Author: ntc132
 */

#include "BoundaryWindPassiveScalar.h"
#include "EquationsEulerPassiveScalar.h"
#include "Grid.h"

void BoundaryWindPassiveScalar::setBoundaries(double time){

	BoundaryWind::setBoundaries(time);

	// Wind gas in the ghost cells is pure wind: passive scalar = ghost density. (Was rhoWind, which
	// is wrong whenever the ghost density differs from it: riemann/gross subsonic states, decay.)
	// While the wind is off the ghost cells carry whatever the boundary copied from the grid.
	if (!windActive || reflectiveInnerBoundary)
		return;
	for(int i = 0; i < grid.minXIndex; i++)
		grid.quantities[i][EquationsEulerPassiveScalar::PASS] = grid.quantities[i][EquationsEuler::DENS];
}

BoundaryWindPassiveScalar::~BoundaryWindPassiveScalar() {
	// TODO Auto-generated destructor stub
}

