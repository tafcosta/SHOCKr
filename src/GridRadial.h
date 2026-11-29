/*
 * GridRadial.h
 *
 *  Created on: 20 Dec 2023
 *      Author: ntc132
 */

#ifndef SRC_GRIDRADIAL_H_
#define SRC_GRIDRADIAL_H_

#include "Grid.h"

class GridRadial: public Grid {
public:
	GridRadial(double xmin, double xmax, int nGhost, int nx, Equations& equations, const std::string& spacing = "uniform")
	: Grid(xmin, xmax, nGhost, nx, equations, spacing){};

	void update(double dt) override;
	void updateMoving(double dt);

	double volume(int cellIndex) const override;
	double volumeBetween(double a, double b) const override;

	double wellBalancedSource(double sLeft, double sMid, double sRight, int i);

	virtual ~GridRadial();
};

#endif /* SRC_GRIDRADIAL_H_ */
