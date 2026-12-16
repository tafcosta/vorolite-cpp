/*
 * Photochemistry.h
 *
 *  Created on: 17 May 2025
 *      Author: Tiago Costa
 */

#ifndef PHOTOCHEMISTRY_H_
#define PHOTOCHEMISTRY_H_

#include "Mesh.h"

// 2x2 matrix, row-major: [[a11, a12], [a21, a22]]
struct Mat2 { double a11, a12, a21, a22; };

// Exact solution of du/dt = M u + b over a step dt (M constant), for 2-component u:
//   end of step:       u(dt) = exp(M dt) u0 + dt phi(M dt) b
//   average over step: <u>   = phi(M dt) u0 + dt psi(M dt) b
// with phi(x) = (e^x - 1)/x and psi(x) = (e^x - 1 - x)/x^2. Requires M to have real eigenvalues,
// which holds for ionisation networks (birth-death chains).
void solveLinear2x2(const Mat2& M, const double b[2], const double u0[2], double dt, double uEnd[2], double uAvg[2]);

class Photochemistry {
public:
	Photochemistry(Mesh& mesh);
	virtual ~Photochemistry() = default;

	Mesh& mesh;

	// Rate coefficients in cm^3 s^-1
	double getHIIrecombinationCoefficient(double temp);     // case B
	double getHeIIrecombinationCoefficient(double temp);    // case B radiative
	double getHeIIdielectronicCoefficient(double temp);
	double getHeIIIrecombinationCoefficient(double temp);   // case B
	double getHIcollisionalIonisationCoefficient(double temp);
	double getHeIcollisionalIonisationCoefficient(double temp);
	double getHeIIcollisionalIonisationCoefficient(double temp);

	void storeOldIonisation();
	void predictIonisation(double dtime);   // step-averaged state, from rates of the first RT pass
	void evolveIonisation(double dtime);    // end-of-step state, from rates of the second RT pass

	// Sets the initial H and He ionisation state (see TemperatureSettings::initialIonisation)
	void initialiseIonisation();

	// Thermal evolution (photoheating minus primordial cooling), used when thermalEvolution is on
	void initialiseThermal();               // internal energy from the initial temperature; background heating
	void evolveTemperature(double dtime);   // implicit energy update over the step, after evolveIonisation

	// Primordial cooling rate [erg cm^-3 s^-1] of a cell for a given ionisation state and temperature
	// (positive = cooling; Compton off the CMB can be negative)
	double getCoolingRate(int iCell, double x, double y, double z, double T);
	double getMeanMolecularWeight(double x, double y, double z) const;

	// Total recombination rates [1/s] over all cells, for the current state (diagnostics)
	struct RecombinationTotals { double HII, HeII, HeIII; };
	RecombinationTotals getRecombinationTotals();

private:
	struct State { double x, y, z; };   // HII/H, HeII/He, HeIII/He

	struct RateCoefficients {
		double T = -1.0;
		double alphaHII, collHI, alphaHeII, collHeI, collHeII, alphaHeIII;
	};
	std::vector<RateCoefficients> rateCache;
	const RateCoefficients& getRates(int iCell, double T);

	// Advances one cell from 'start' over dt, with electron density and photoionisation rates taken from
	// 'rates' (the state the RT pass used). Returns either the end-of-step or the step-averaged state.
	State advanceCell(int iCell, const State& start, const State& rates, double dt_cgs, bool average);
};

#endif /* PHOTOCHEMISTRY_H_ */
