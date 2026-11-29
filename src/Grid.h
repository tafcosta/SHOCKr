/*
 * Grid.h
 *
 *  Created on: 19 Dec 2023
 *      Author: Tiago Costa
 */

#include <string>
#include <vector>
#include "Equations.h"

#ifndef SRC_GRID_H_
#define SRC_GRID_H_

class Grid {
public:
	Grid(double xmin, double xmax, int nGhost, int nx, Equations& equations, const std::string& spacing = "uniform");
	virtual ~Grid();

	double xMidpoint;
	double xmin, xmax;
	int minXIndex, maxXIndex;
	int nGhost;
	int nx;
	std::vector<double> edges;
	std::vector<double> centres;

	bool movingMesh = false;
	std::vector<double> faceVelocity;
	int nSplit = 0, nMerge = 0;

	std::string spacing;

	std::vector<std::vector<double> > quantities;
	std::vector<std::vector<double> > fluxes;
	std::vector<std::vector<double> > sources;

	double getX(int cellIndex)   const { return centres[cellIndex]; }
	double xLeft(int cellIndex)  const { return edges[cellIndex]; }
	double xRight(int cellIndex) const { return edges[cellIndex + 1]; }
	double width(int cellIndex)  const { return edges[cellIndex + 1] - edges[cellIndex]; }

	virtual double volume(int cellIndex) const { return volumeBetween(edges[cellIndex], edges[cellIndex + 1]); }
	virtual double volumeBetween(double a, double b) const { return b - a; }
	double minWidth() const;
		double referenceWidth(double r) const;

	// Split cells wider than splitWidth * referenceWidth, merge cells thinner than mergeWidth * referenceWidth with a neighbour. Conserves mass, momentum, energy and passive scalar.
	void remesh(double splitWidth, double mergeWidth);

	virtual void update(double dt){};

	Equations& equations;

protected:
	void moveEdges(double dt);
	void setCentres();

private:
	void setEdges(const std::string& spacing);
	bool logSpacing = false;
	double initialDx = 0., initialDlog = 0., expDlog = 1.;
};

#endif /* SRC_GRID_H_ */
