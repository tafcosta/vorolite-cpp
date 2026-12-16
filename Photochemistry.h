/*
 * Photochemistry.h
 *
 *  Created on: 17 May 2025
 *      Author: Tiago Costa
 */

#ifndef PHOTOCHEMISTRY_H_
#define PHOTOCHEMISTRY_H_

#include "Mesh.h"

class Photochemistry {
public:
	Photochemistry(Mesh& mesh, double HIcross, double HeIcross, double HeIIcross);
	virtual ~Photochemistry() = default;

	Mesh& mesh;

	double HIionisationCrossSection;
	double HeIionisationCrossSection;
	double HeIIionisationCrossSection;

	double getHIIrecombinationCoefficient(double temp);
	double getHeIIrecombinationCoefficient(double temp);
	double getHeIIIrecombinationCoefficient(double temp);
	double getHIcollisionalIonisationCoefficient(double temp);
	double getHeIcollisionalIonisationCoefficient(double temp);
	double getHeIIcollisionalIonisationCoefficient(double temp);

	void storeOldIonisation();
	void predictIonisation(double dtime);
	void evolveIonisation(double dtime);

private:
	struct Equilibrium {
		double xHII;   // equilibrium HII fraction
		double time;   // relaxation time in s
	};

	// Equilibrium HII fraction and relaxation time for a cell, given the HII fraction used in the RT pass.
	Equilibrium getHydrogenEquilibrium(int iCell, double xHII);
};

#endif /* PHOTOCHEMISTRY_H_ */
