/*
 * Grid1D.cpp
 *
 *  Created on: 19 Dec 2023
 *      Author: ntc132
 */

#include "Grid.h"
#include "Grid1D.h"

void Grid1D::update(double dt) {

	if (movingMesh) {
		for(int i = minXIndex; i <= maxXIndex; i++){
			const double w  = width(i);
			const double wn = w + (faceVelocity[i + 1] - faceVelocity[i]) * dt;
			for(int j = 0; j < equations.nCons(); j++)
				quantities[i][j] = (quantities[i][j] * w - dt * (fluxes[i + 1][j] - fluxes[i][j])) / wn;
			equations.postProcessor(quantities[i], dt);
		}
		moveEdges(dt);
		return;
	}

	for(int i = minXIndex; i <= maxXIndex; i++){
		for(int j = 0; j < equations.nCons(); j++)
			quantities[i][j]  = quantities[i][j] - dt/width(i) * (fluxes[i + 1][j] - fluxes[i][j]);

		equations.postProcessor(quantities[i], dt);

		}
	}

Grid1D::~Grid1D() {
}

