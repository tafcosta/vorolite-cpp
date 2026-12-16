/*
 * Photochemistry.cpp
 *
 *  Created on: 17 May 2025
 *      Author: Tiago Costa
 */

#include "Photochemistry.h"


Photochemistry::Photochemistry(Mesh& mesh, double HIcross, double HeIcross, double HeIIcross)
	: mesh(mesh),
	  HIionisationCrossSection(HIcross),
	  HeIionisationCrossSection(HeIcross),
	  HeIIionisationCrossSection(HeIIcross)
{
}

Photochemistry::Equilibrium Photochemistry::getHydrogenEquilibrium(int iCell, double xHII) {
	const double yHe = mesh.getHeIIFraction(iCell);
	const double zHe = mesh.getHeIIIFraction(iCell);
	const double nH  = mesh.getHNumberDensity_in_cgs(iCell);
	const double nHe = mesh.getHeNumberDensity_in_cgs(iCell);
	const double temperature = mesh.getTemperature_in_K(iCell);

	const double electronDensity = xHII * nH + (yHe + 2.0 * zHe) * nHe;
	const double volume = mesh.getVolume_in_cgs(iCell);

	// Photoionisation rate per neutral H atom, from the photons absorbed in this cell during the RT pass.
	const double neutralFraction = std::max(1.0 - xHII, 1e-10);
	double Gamma = 0.0;
	if (nH > 0.0 && volume > 0.0)
		Gamma = std::max(mesh.getPhotonAbsorptionRateHI(iCell) / (neutralFraction * nH * volume), 0.0);

	const double ionisation   = Gamma + getHIcollisionalIonisationCoefficient(temperature) * electronDensity;
	const double recombination = getHIIrecombinationCoefficient(temperature) * electronDensity;

	return { ionisation / (ionisation + recombination), 1.0 / (ionisation + recombination) };
}

// Predictor: time-averaged HII fraction over the step, used for the second RT pass.
void Photochemistry::predictIonisation(double dtime) {
	const double dtime_in_cgs = dtime * mesh.unitLength / mesh.unitVelocity;
	#pragma omp parallel for schedule(static)
	for (int iCell = 0; iCell < mesh.numCells; ++iCell) {
		const double xH = mesh.xH_old[iCell];
		const Equilibrium eq = getHydrogenEquilibrium(iCell, xH);

		// <exp(-t/teq)> over the step = (1 - exp(-eps)) / eps, with a series for small eps
		const double eps = dtime_in_cgs / eq.time;
		const double avgFactor = (std::abs(eps) < 1e-8) ? (1.0 - 0.5*eps + eps*eps/6.0) : (-std::expm1(-eps) / eps);

		mesh.xH_pred[iCell] = eq.xHII + (xH - eq.xHII) * avgFactor;
	}
}

// Corrector: analytic relaxation towards equilibrium, using rates from the second RT pass.
// The result is not allowed to drop below the initial (e.g. UV background) HII fraction.
void Photochemistry::evolveIonisation(double dtime) {
	const double dtime_in_cgs = dtime * mesh.unitLength / mesh.unitVelocity;
	#pragma omp parallel for schedule(static)
	for (int iCell = 0; iCell < mesh.numCells; ++iCell) {
		const double oldxH = mesh.xH_old[iCell];
		const Equilibrium eq = getHydrogenEquilibrium(iCell, mesh.xH_pred[iCell]);

		const double xHnew = eq.xHII + (oldxH - eq.xHII) * std::exp(-dtime_in_cgs / eq.time);
		mesh.setHIIFraction(iCell, std::max(mesh.getHIIFraction_init(iCell), xHnew));
	}
}

double Photochemistry::getHIIrecombinationCoefficient(double temperature)
{
    // Hui & Gnedin (1997)
    // Returns alpha_B in cm^3 s^-1
    assert(temperature > 0.0);

    temperature = std::max(temperature, 1e-20);

    const double lambda = 315614.0 / temperature;

    return 2.753e-14
         * lambda * std::sqrt(lambda)
         * std::pow(1.0 + std::pow(lambda / 2.740, 0.407), -2.242);
}

double Photochemistry::getHeIIrecombinationCoefficient(double temperature)
{
    // Hui & Gnedin (1997)
    // Returns alpha_B in cm^3 s^-1

    assert(temperature > 0.0);
    temperature = std::max(temperature, 1e-20);

    const double lambda_HeI = 570670.0 / temperature;
    return 1.26e-14 * std::pow(lambda_HeI, 0.750);
}

double Photochemistry::getHeIIIrecombinationCoefficient(double temperature)
{
    // Hui & Gnedin (1997)
    // Returns alpha_B in cm^3 s^-1

    assert(temperature > 0.0);
    temperature = std::max(temperature, 1e-20);

    const double lambda_HeII = 1263030.0 / temperature;

    return (2.0 * 2.753e-14)
         * lambda_HeII * std::sqrt(lambda_HeII)
         * std::pow(1.0 + std::pow(lambda_HeII / 2.740, 0.407), -2.242);
}

double Photochemistry::getHIcollisionalIonisationCoefficient(double temperature)
{
    // Cen (1992)
    // Returns C_HI in cm^3 s^-1

    assert(temperature > 0.0);
    temperature = std::max(temperature, 1e-20);

    const double T5 = temperature * 1e-5;
    const double sqrtT = std::sqrt(temperature);

    return 5.85e-11 * sqrtT / (1.0 + std::sqrt(T5))
         * std::exp(-157809.1 / temperature);
}

double Photochemistry::getHeIcollisionalIonisationCoefficient(double T)
{
    // Cen (1992)
    // Returns C_HeI in cm^3 s^-1
    assert(T > 0.0);
    T = std::max(T, 1e-20);

    const double T5 = T * 1e-5;
    const double sqrtT = std::sqrt(T);

    return 2.38e-11 * sqrtT / (1.0 + std::sqrt(T5))
         * std::exp(-285335.4 / T);
}

double Photochemistry::getHeIIcollisionalIonisationCoefficient(double T)
{
    // Cen (1992)
    // Returns C_HeII in cm^3 s^-1
    assert(T > 0.0);
    T = std::max(T, 1e-20);

    const double T5 = T * 1e-5;
    const double sqrtT = std::sqrt(T);

    return 5.68e-12 * sqrtT / (1.0 + std::sqrt(T5))
         * std::exp(-631515.0 / T);
}

void Photochemistry::storeOldIonisation() {
	#pragma omp parallel for schedule(static)
	for (int iCell = 0; iCell < mesh.numCells; ++iCell)
		mesh.xH_old[iCell] = mesh.getHIIFraction(iCell);
}
