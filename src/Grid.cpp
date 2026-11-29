/*
 * Grid.cpp
 *
 *  Created on: 19 Dec 2023
 *      Author: Tiago Costa
 */

#include <cmath>
#include <stdexcept>
#include <vector>

#include "Grid.h"
#include "Equations.h"

Grid::Grid(double xmin, double xmax, int nGhost, int nx, Equations& equations, const std::string& spacing)
: xmin(xmin), xmax(xmax), nGhost(nGhost), nx(nx), equations(equations), spacing(spacing){

	quantities = std::vector<std::vector<double> > (nx + 2*nGhost,     std::vector<double>(equations.nCons(), 0.0));
	fluxes     = std::vector<std::vector<double> > (nx + 2*nGhost + 1, std::vector<double>(equations.nCons(), 0.0));
	sources    = std::vector<std::vector<double> > (nx + 2*nGhost,     std::vector<double>(equations.nCons(), 0.0));


	xMidpoint = (xmax + xmin)/2;
	minXIndex = nGhost;
	maxXIndex = nGhost + nx - 1;

	setEdges(spacing);

}

Grid::~Grid() {
	// TODO Auto-generated destructor stub
}

void Grid::setEdges(const std::string& spacing){
	const int nEdges = nx + 2*nGhost + 1;
	edges   = std::vector<double>(nEdges, 0.0);
	centres = std::vector<double>(nEdges - 1, 0.0);

	if (spacing == "uniform") {
		const double dx = (xmax - xmin)/nx;
		initialDx = dx;
		for (int i = 0; i < nEdges; i++)
			edges[i] = xmin + (i - nGhost) * dx;
	}
	else if (spacing == "log") {
		if (xmin <= 0.0)
			throw std::runtime_error("gridSpacing log needs gridMin > 0!");
		const double dlog = std::log(xmax/xmin)/nx;
		initialDlog = dlog;
		expDlog     = std::exp(dlog);
		logSpacing  = true;
		for (int i = 0; i < nEdges; i++)
			edges[i] = xmin * std::exp((i - nGhost) * dlog);
	}
	else
		throw std::runtime_error("Unknown gridSpacing: " + spacing);

	edges[nGhost]      = xmin;
	edges[nGhost + nx] = xmax;

	setCentres();
	faceVelocity = std::vector<double>(nEdges, 0.0);
}

double Grid::minWidth() const {
	double w = width(minXIndex);
	for (int i = minXIndex + 1; i <= maxXIndex; i++)
		w = std::min(w, width(i));
	return w;
}

void Grid::setCentres(){
	centres.resize(edges.size() - 1);
	for (size_t i = 0; i < centres.size(); i++)
		centres[i] = 0.5 * (edges[i] + edges[i + 1]);
}

void Grid::moveEdges(double dt){
	for (int i = minXIndex + 1; i <= maxXIndex; i++)
		edges[i] += faceVelocity[i] * dt;
	setCentres();
}

double Grid::referenceWidth(double r) const {
	if (logSpacing)
		return 2.0 * r * (expDlog - 1.0) / (expDlog + 1.0);
	return initialDx;
}
