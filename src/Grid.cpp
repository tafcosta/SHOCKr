/*
 * Grid.cpp
 *
 *  Created on: 19 Dec 2023
 *      Author: Tiago Costa
 */



#include <cmath>
#include <stdexcept>
#include <vector>
#include <limits>

#include "Grid.h"
#include "Equations.h"
#include "EquationsEulerPassiveScalar.h"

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

void Grid::remesh(double splitWidth, double mergeWidth){

	bool needed = false;
	for (int i = minXIndex; i <= maxXIndex && !needed; i++){
		const double w = width(i);
		const double h = referenceWidth(centres[i]);
		needed = (w > splitWidth * h) || (w < mergeWidth * h);
	}
	if (!needed)
		return;

	const int nq = equations.nCons();
	const bool hasScalar = dynamic_cast<EquationsEulerPassiveScalar*>(&equations) != nullptr;

	std::vector<std::vector<double> > newQ;
	std::vector<double> newEdges;
	newQ.reserve(quantities.size() + 16);
	newEdges.reserve(edges.size() + 16);

	for (int i = 0; i < minXIndex; i++){
		newQ.push_back(quantities[i]);
		newEdges.push_back(edges[i]);
	}
	newEdges.push_back(edges[minXIndex]);

	int i = minXIndex;
	while (i <= maxXIndex){
		const double w = width(i);
		const double h = referenceWidth(centres[i]);

		if (w > splitWidth * h){
			// Two cells of equal width with the same densities
			newQ.push_back(quantities[i]);
			newEdges.push_back(0.5 * (edges[i] + edges[i + 1]));
			newQ.push_back(quantities[i]);
			newEdges.push_back(edges[i + 1]);
			nSplit++;
			i++;
			continue;
		}

		if (w < mergeWidth * h){
			// Merge with the left or right neighbour, whichever has the closer
			// wind fraction, so that wind and ambient gas are not mixed at a
			// sharp contact. The merged cell may not exceed the split width.
			const int P = EquationsEulerPassiveScalar::PASS;
			auto windFraction = [&](const std::vector<double>& q){ return hasScalar ? q[P] / q[0] : 0.0; };
			const double inf = std::numeric_limits<double>::infinity();

			const bool canRight = (i < maxXIndex) && (edges[i + 2] - edges[i] <= splitWidth * h);
			const bool canLeft  = ((int)newQ.size() > minXIndex) && (edges[i + 1] - newEdges[newEdges.size() - 2] <= splitWidth * h);
			const double dRight = canRight ? std::abs(windFraction(quantities[i]) - windFraction(quantities[i + 1])) : inf;
			const double dLeft  = canLeft  ? std::abs(windFraction(quantities[i]) - windFraction(newQ.back()))       : inf;

			if (canLeft && dLeft <= dRight){
				const double V1 = volumeBetween(newEdges[newEdges.size() - 2], newEdges.back());
				const double V2 = volume(i);
				for (int k = 0; k < nq; k++)
					newQ.back()[k] = (newQ.back()[k] * V1 + quantities[i][k] * V2) / (V1 + V2);
				newEdges.back() = edges[i + 1];
				nMerge++;
				i++;
				continue;
			}
			if (canRight){
				const double V1 = volume(i), V2 = volume(i + 1);
				std::vector<double> q(nq);
				for (int k = 0; k < nq; k++)
					q[k] = (quantities[i][k] * V1 + quantities[i + 1][k] * V2) / (V1 + V2);
				newQ.push_back(q);
				newEdges.push_back(edges[i + 2]);
				nMerge++;
				i += 2;
				continue;
			}
		}

		newQ.push_back(quantities[i]);
		newEdges.push_back(edges[i + 1]);
		i++;
	}
	// Outer ghost cells and edges
	for (int j = maxXIndex + 1; j < (int)quantities.size(); j++){
		newQ.push_back(quantities[j]);
		newEdges.push_back(edges[j + 1]);
	}

	if ((int)newQ.size() == (int)quantities.size() && newEdges == edges)
		return;

	quantities = newQ;
	edges      = newEdges;
	nx         = (int)quantities.size() - 2 * nGhost;
	maxXIndex  = nGhost + nx - 1;
	fluxes.assign(nx + 2 * nGhost + 1, std::vector<double>(nq, 0.0));
	sources.assign(nx + 2 * nGhost, std::vector<double>(nq, 0.0));
	faceVelocity.assign(edges.size(), 0.0);
	setCentres();
}
