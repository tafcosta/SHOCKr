/*
 * boundaryTest.cpp
 *
 * Reflection test for the inner wind boundary with a subsonic wind.
 * Background: steady isentropic subsonic wind (constant mass flux, Bernoulli constant and entropy)
 * with rho = 1, c_s = 10, v = 10 M at r = gridMin. On top of it, a small Gaussian sound pulse moving
 * inwards (towards r_in). The run records the pressure at a probe radius: first the incoming
 * pulse passes, then whatever the boundary sends back. Run once with amplitude eps and once with
 * eps = 0, and subtract, to remove any drift of the background.
 *
 * Usage: boundaryTest MODE MACH EPS NCELLS OUTFILE [TEND] [RELAXTIME]
 *   MODE = gross | dirichlet | riemann
 */
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "BoundaryWindPassiveScalar.h"
#include "EquationsEulerPassiveScalar.h"
#include "GridRadial.h"
#include "RiemannSolverHLLC.h"

int main(int argc, char** argv){
	if (argc < 6) { std::cerr << "usage: boundaryTest MODE MACH EPS NCELLS OUTFILE" << std::endl; return 1; }
	const std::string mode = argv[1];
	const double mach = std::stod(argv[2]), eps = std::stod(argv[3]);
	const int ncells = std::stoi(argv[4]);
	const std::string outfile = argv[5];

	const double gamma = 5.0 / 3.0, rIn = 1.0, rOut = 2.0;
	const double r0 = 1.6, width = 0.04;            // initial pulse centre and width
	const double rProbe = 1.3;
	const double tEnd = (argc > 6) ? std::stod(argv[6]) : 1.2;

	EquationsEulerPassiveScalar equations(gamma);
	GridRadial grid(rIn, rOut, 1, ncells, equations, "uniform");
	RiemannSolverHLLC riemann(grid, equations);

	// Wind state at r_in: rho = 1, c = 10, v = 10 mach. (c = 10 keeps the run before t = 1, after which
	// BoundaryWind switches the wind off.)
	const double cW = 10.0, rhoW = 1.0, pW = rhoW * cW * cW / gamma, vW = mach * cW;
	BoundaryWindPassiveScalar boundary(rhoW, vW, pW, grid, equations);
	boundary.subsonicMode = mode;
	if (argc > 7) boundary.subsonicRelaxTime = std::stod(argv[7]);
	boundary.fixedOuterBoundary = true;   // hold the outer pressure, so the subsonic background has a well-defined steady state

	// Steady isentropic wind: rho v r^2 = A, v^2/2 + c^2/(gamma-1) = H, p = K rho^gamma
	const double A = rhoW * vW * rIn * rIn, K = pW / std::pow(rhoW, gamma);
	const double H = 0.5 * vW * vW + gamma * pW / rhoW / (gamma - 1.0);
	auto steady = [&](double r, double& rho, double& v, double& p){
		if (mach == 0.) { rho = rhoW; v = 0.; p = pW; return; }
		auto f = [&](double d){ double u = A / (d * r * r); return 0.5 * u * u + gamma * K * std::pow(d, gamma - 1.) / (gamma - 1.) - H; };
		double lo = std::pow((A / (r * r)) * (A / (r * r)) / (gamma * K), 1.0 / (gamma + 1.0)), hi = 10.0;   // lo: sonic density
		for (int k = 0; k < 200; k++){ double mid = 0.5 * (lo + hi); (f(mid) > 0 ? hi : lo) = mid; }
		rho = 0.5 * (lo + hi); v = A / (rho * r * r); p = K * std::pow(rho, gamma);
	};

	int iProbe = grid.minXIndex;
	for (int i = 0; i < grid.nx + 2 * grid.nGhost; i++){
		const double r = grid.getX(i);
		double rho, v, p;
		steady(r, rho, v, p);
		const double c = std::sqrt(gamma * p / rho);
		const double dp = eps * p * std::exp(-std::pow((r - r0) / width, 2));   // inward sound pulse: J+ unchanged
		rho += dp / (c * c); v -= dp / (rho * c); p += dp;
		grid.quantities[i][EquationsEuler::DENS]   = rho;
		grid.quantities[i][EquationsEuler::XMOM]   = rho * v;
		grid.quantities[i][EquationsEuler::ENERGY] = equations.totalEnergy(p, rho * v * v);
		grid.quantities[i][EquationsEulerPassiveScalar::PASS] = 0.;
		if (i >= grid.minXIndex && i <= grid.maxXIndex && std::abs(r - rProbe) < std::abs(grid.getX(iProbe) - rProbe)) iProbe = i;
	}

	std::ofstream out(outfile);
	out << "# t p_probe rho_in v_in p_in mdot_in(4 pi r^2 rho v at first cell)\n";
	double t = 0.; int step = 0;
	while (t < tEnd){
		boundary.setBoundaries(t);
		riemann.setFluxes();
		for (auto& s : grid.sources) std::fill(s.begin(), s.end(), 0.);
		const double dt = riemann.timestep(0.3);
		grid.update(dt);
		t += dt; step++;
		if (step % 10 == 0){
			auto& q = grid.quantities[grid.minXIndex];
			const double r1 = grid.getX(grid.minXIndex);
			out << t << " " << equations.getPressure(grid.quantities[iProbe]) << " " << q[0] << " " << q[1] / q[0] << " "
			    << equations.getPressure(q) << " " << 4 * M_PI * r1 * r1 * q[1] << "\n";
		}
	}
	return 0;
}
