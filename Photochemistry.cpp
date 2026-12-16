/*
 * Photochemistry.cpp
 *
 *  Created on: 17 May 2025
 *      Author: Tiago Costa
 */

#include "Photochemistry.h"

// ---------------------------------------------------------------------------------------------
// Exact linear 2x2 solve
// ---------------------------------------------------------------------------------------------
namespace {

// Scalar functions of x = lambda * dt and their derivatives d/dx. Series near 0 avoid cancellation.
double dExp(double x)  { return std::exp(x); }

double fPhi(double x)  { return (std::fabs(x) < 1e-5) ? 1.0 + x * (0.5 + x / 6.0) : std::expm1(x) / x; }

double dPhi(double x) {
	if (std::fabs(x) < 0.5) {   // sum_{k>=1} k x^(k-1) / (k+1)!
		double sum = 0.0, xp = 1.0, fact = 2.0;
		for (int k = 1; k <= 25; k++) {
			const double term = k * xp / fact;
			sum += term;
			if (std::fabs(term) < 1e-17 * std::fabs(sum)) break;
			xp *= x; fact *= (k + 2);
		}
		return sum;
	}
	return (x * std::exp(x) - std::expm1(x)) / (x * x);
}

double fPsi(double x) {
	if (std::fabs(x) < 0.5) {   // sum_{k>=0} x^k / (k+2)!
		double sum = 0.0, xp = 1.0, fact = 2.0;
		for (int k = 0; k <= 25; k++) {
			const double term = xp / fact;
			sum += term;
			if (std::fabs(term) < 1e-17 * std::fabs(sum)) break;
			xp *= x; fact *= (k + 3);
		}
		return sum;
	}
	return (std::expm1(x) - x) / (x * x);
}

double dPsi(double x) {
	if (std::fabs(x) < 0.5) {   // sum_{k>=1} k x^(k-1) / (k+2)!
		double sum = 0.0, xp = 1.0, fact = 6.0;
		for (int k = 1; k <= 25; k++) {
			const double term = k * xp / fact;
			sum += term;
			if (std::fabs(term) < 1e-17 * std::fabs(sum)) break;
			xp *= x; fact *= (k + 3);
		}
		return sum;
	}
	const double em1 = std::expm1(x);
	return (x * em1 - 2.0 * (em1 - x)) / (x * x * x);
}

// Values of exp, phi, psi at x, sharing one expm1 call.
struct ScalarFunctions { double e, phi, psi; };

ScalarFunctions scalarFunctions(double x) {
	if (std::fabs(x) < 1e-5)
		return { std::exp(x), fPhi(x), fPsi(x) };
	const double em1 = std::expm1(x);
	return { em1 + 1.0, em1 / x, (std::fabs(x) < 0.5) ? fPsi(x) : (em1 - x) / (x * x) };
}

// f(M dt) = f(l2 dt) I + D (M - l2 I),  D = [f(l1 dt) - f(l2 dt)] / (l1 - l2)  (-> dt f'(l dt) as l1 -> l2)
Mat2 newtonForm(const Mat2& M, double l2, double f2, double D) {
	return { f2 + D * (M.a11 - l2), D * M.a12, D * M.a21, f2 + D * (M.a22 - l2) };
}

} // namespace

void solveLinear2x2(const Mat2& M, const double b[2], const double u0[2], double dt, double uEnd[2], double uAvg[2]) {
	// Real eigenvalues l1 >= l2 (clamp round-off in the discriminant)
	const double halfTrace = 0.5 * (M.a11 + M.a22);
	const double det = M.a11 * M.a22 - M.a12 * M.a21;
	const double s = std::sqrt(std::max(halfTrace * halfTrace - det, 0.0));
	const double l1 = halfTrace + s, l2 = halfTrace - s;
	const double delta = l1 - l2;

	const ScalarFunctions f2 = scalarFunctions(l2 * dt);
	double DE, DPhi, DPsi;
	if (delta * dt < 1e-5) {   // (nearly) equal eigenvalues: divided differences -> derivatives
		const double xm = 0.5 * (l1 + l2) * dt;
		DE = dt * dExp(xm);  DPhi = dt * dPhi(xm);  DPsi = dt * dPsi(xm);
	} else {
		const ScalarFunctions f1 = scalarFunctions(l1 * dt);
		DE   = (f1.e   - f2.e)   / delta;
		DPhi = (f1.phi - f2.phi) / delta;
		DPsi = (f1.psi - f2.psi) / delta;
	}

	const Mat2 E   = newtonForm(M, l2, f2.e,   DE);
	const Mat2 Phi = newtonForm(M, l2, f2.phi, DPhi);
	const Mat2 Psi = newtonForm(M, l2, f2.psi, DPsi);

	uEnd[0] = E.a11 * u0[0] + E.a12 * u0[1] + dt * (Phi.a11 * b[0] + Phi.a12 * b[1]);
	uEnd[1] = E.a21 * u0[0] + E.a22 * u0[1] + dt * (Phi.a21 * b[0] + Phi.a22 * b[1]);
	uAvg[0] = Phi.a11 * u0[0] + Phi.a12 * u0[1] + dt * (Psi.a11 * b[0] + Psi.a12 * b[1]);
	uAvg[1] = Phi.a21 * u0[0] + Phi.a22 * u0[1] + dt * (Psi.a21 * b[0] + Psi.a22 * b[1]);
}

// ---------------------------------------------------------------------------------------------
// Network
// ---------------------------------------------------------------------------------------------
Photochemistry::Photochemistry(Mesh& mesh) : mesh(mesh), rateCache(mesh.numCells) {}

// Temperature-dependent rate coefficients, recomputed only when the cell's temperature changes
// (star-forming cells never; other cells once per step, as T only depends on the state at the step start).
const Photochemistry::RateCoefficients& Photochemistry::getRates(int iCell, double T) {
	RateCoefficients& r = rateCache[iCell];
	if (r.T != T) {
		r.T          = T;
		r.alphaHII   = getHIIrecombinationCoefficient(T);
		r.collHI     = getHIcollisionalIonisationCoefficient(T);
		r.alphaHeII  = getHeIIrecombinationCoefficient(T) + getHeIIdielectronicCoefficient(T);
		r.collHeI    = getHeIcollisionalIonisationCoefficient(T);
		r.collHeII   = getHeIIcollisionalIonisationCoefficient(T);
		r.alphaHeIII = getHeIIIrecombinationCoefficient(T);
	}
	return r;
}

// Hydrogen:  dx/dt = (Gamma_HI + C_HI ne)(1 - x) - alpha_HII ne x                    (exact, scalar)
// Helium:    dy/dt = (Gamma_HeI + C_HeI ne)(1 - y - z) - (alpha_HeII + alpha_d) ne y
//                    - (Gamma_HeII + C_HeII ne) y + alpha_HeIII ne z
//            dz/dt = (Gamma_HeII + C_HeII ne) y - alpha_HeIII ne z                    (exact, 2x2 linear)
// Electron density and photoionisation rates are held fixed over the step, from the state 'rates'.
Photochemistry::State Photochemistry::advanceCell(int iCell, const State& start, const State& rates, double dt, bool average) {
	const double nH  = mesh.getHNumberDensity_in_cgs(iCell);
	const double nHe = mesh.getHeNumberDensity_in_cgs(iCell);
	const double volume = mesh.getVolume_in_cgs(iCell);
	const RateCoefficients& k = getRates(iCell, mesh.getTemperature_in_K(iCell));

	const double ne = rates.x * nH + (rates.y + 2.0 * rates.z) * nHe;

	// Photoionisation rates per ion, from the photons absorbed in this cell during the RT pass
	double GammaHI = 0.0, GammaHeI = 0.0, GammaHeII = 0.0;
	if (volume > 0.0) {
		if (nH > 0.0)
			GammaHI = std::max(mesh.getPhotonAbsorptionRateHI(iCell) / (std::max(1.0 - rates.x, 1e-10) * nH * volume), 0.0);
		if (nHe > 0.0) {
			GammaHeI  = std::max(mesh.getPhotonAbsorptionRateHeI(iCell)  / (std::max(1.0 - rates.y - rates.z, 1e-10) * nHe * volume), 0.0);
			GammaHeII = std::max(mesh.getPhotonAbsorptionRateHeII(iCell) / (std::max(rates.y, 1e-10) * nHe * volume), 0.0);
		}
	}

	State out = start;

	// Hydrogen: relaxation towards equilibrium
	const double ionH = GammaHI + k.collHI * ne;
	const double recH = k.alphaHII * ne;
	if (ionH + recH > 0.0) {
		const double xEq = ionH / (ionH + recH);
		const double eps = dt * (ionH + recH);
		out.x = average ? xEq + (start.x - xEq) * fPhi(-eps)
		                : xEq + (start.x - xEq) * std::exp(-eps);
	}

	// Helium
	if (nHe > 0.0) {
		const double a  = GammaHeI  + k.collHeI * ne;    // HeI -> HeII
		const double r1 = k.alphaHeII * ne;              // HeII -> HeI (radiative + dielectronic)
		const double b2 = GammaHeII + k.collHeII * ne;   // HeII -> HeIII
		const double r2 = k.alphaHeIII * ne;             // HeIII -> HeII

		const Mat2 M = { -(a + r1 + b2), r2 - a, b2, -r2 };
		const double b[2]  = { a, 0.0 };
		const double u0[2] = { start.y, start.z };
		double uEnd[2], uAvg[2];
		solveLinear2x2(M, b, u0, dt, uEnd, uAvg);

		const double* u = average ? uAvg : uEnd;
		out.z = std::clamp(u[1], 0.0, 1.0);
		out.y = std::clamp(u[0], 0.0, 1.0 - out.z);
	}

	return out;
}

void Photochemistry::storeOldIonisation() {
	#pragma omp parallel for schedule(static)
	for (int iCell = 0; iCell < mesh.numCells; ++iCell) {
		mesh.xH_old[iCell]  = mesh.getHIIFraction(iCell);
		mesh.yHe_old[iCell] = mesh.getHeIIFraction(iCell);
		mesh.zHe_old[iCell] = mesh.getHeIIIFraction(iCell);
	}
}

// Predictor: time-averaged state over the step, used by the second RT pass.
void Photochemistry::predictIonisation(double dtime) {
	const double dt = dtime * mesh.unitLength / mesh.unitVelocity;
	#pragma omp parallel for schedule(static)
	for (int iCell = 0; iCell < mesh.numCells; ++iCell) {
		const State old = { mesh.xH_old[iCell], mesh.yHe_old[iCell], mesh.zHe_old[iCell] };
		const State avg = advanceCell(iCell, old, old, dt, true);
		mesh.xH_pred[iCell]  = avg.x;
		mesh.yHe_pred[iCell] = avg.y;
		mesh.zHe_pred[iCell] = avg.z;
	}
}

// Corrector: end-of-step state from the old state, with rates from the second RT pass.
// The HII fraction is not allowed to drop below its initial value (e.g. a UV background floor).
void Photochemistry::evolveIonisation(double dtime) {
	const double dt = dtime * mesh.unitLength / mesh.unitVelocity;
	#pragma omp parallel for schedule(static)
	for (int iCell = 0; iCell < mesh.numCells; ++iCell) {
		const State old  = { mesh.xH_old[iCell],  mesh.yHe_old[iCell],  mesh.zHe_old[iCell] };
		const State pred = { mesh.xH_pred[iCell], mesh.yHe_pred[iCell], mesh.zHe_pred[iCell] };
		const State next = advanceCell(iCell, old, pred, dt, false);
		mesh.setHIIFraction(iCell, std::max(mesh.getHIIFraction_init(iCell), next.x));
		mesh.setHeIIFraction(iCell, next.y);
		mesh.setHeIIIFraction(iCell, next.z);
	}
}

Photochemistry::RecombinationTotals Photochemistry::getRecombinationTotals() {
	double HII = 0.0, HeII = 0.0, HeIII = 0.0;
	#pragma omp parallel for reduction(+:HII, HeII, HeIII) schedule(static)
	for (int iCell = 0; iCell < mesh.numCells; ++iCell) {
		const double nH = mesh.getHNumberDensity_in_cgs(iCell), nHe = mesh.getHeNumberDensity_in_cgs(iCell);
		const double x = mesh.getHIIFraction(iCell), y = mesh.getHeIIFraction(iCell), z = mesh.getHeIIIFraction(iCell);
		const double T = mesh.getTemperature_in_K(iCell), V = mesh.getVolume_in_cgs(iCell);
		const double ne = x * nH + (y + 2.0 * z) * nHe;
		HII   += getHIIrecombinationCoefficient(T) * ne * x * nH * V;
		HeII  += (getHeIIrecombinationCoefficient(T) + getHeIIdielectronicCoefficient(T)) * ne * y * nHe * V;
		HeIII += getHeIIIrecombinationCoefficient(T) * ne * z * nHe * V;
	}
	return { HII, HeII, HeIII };
}

// ---------------------------------------------------------------------------------------------
// Thermal evolution
// ---------------------------------------------------------------------------------------------
namespace {

// Primordial cooling coefficients (Cen 1992; Katz, Weinberg & Hernquist 1996, Table 1), tabulated in log10 T.
// Each coefficient multiplies the density product given in getCoolingRate.
class CoolingTable {
public:
	static constexpr int nCoeff = 12;
	static constexpr double logTmin = 1.0, logTmax = 9.0;
	static constexpr int nT = 16001;   // 0.0005 dex: interpolation error < 1e-5 relative where cooling matters

	CoolingTable() : dlogT((logTmax - logTmin) / (nT - 1)), table(static_cast<size_t>(nT) * nCoeff) {
		for (int i = 0; i < nT; i++)
			coefficients(std::pow(10.0, logTmin + i * dlogT), &table[static_cast<size_t>(i) * nCoeff]);
	}

	void lookup(double T, double c[nCoeff]) const {
		const double u = (std::log10(std::max(T, 1.0)) - logTmin) / dlogT;
		const int i = std::clamp(static_cast<int>(u), 0, nT - 2);
		const double w = std::clamp(u - i, 0.0, 1.0);
		const double* a = &table[static_cast<size_t>(i) * nCoeff];
		const double* b = a + nCoeff;
		for (int k = 0; k < nCoeff; k++)
			c[k] = a[k] + w * (b[k] - a[k]);
	}

	static void coefficients(double T, double c[nCoeff]) {
		const double sqT = std::sqrt(T), f5 = 1.0 / (1.0 + std::sqrt(T * 1e-5));
		const double recFactor = std::pow(T * 1e-3, -0.2) / (1.0 + std::pow(T * 1e-6, 0.7));
		const double lt = std::log10(T);
		const double gff = 1.1 + 0.34 * std::exp(-(5.5 - lt) * (5.5 - lt) / 3.0);
		c[0]  = 1.27e-21 * sqT * f5 * std::exp(-157809.1 / T);                     // coll. ionisation HI      x ne nHI
		c[1]  = 9.38e-22 * sqT * f5 * std::exp(-285335.4 / T);                     // coll. ionisation HeI     x ne nHeI
		c[2]  = 4.95e-22 * sqT * f5 * std::exp(-631515.0 / T);                     // coll. ionisation HeII    x ne nHeII
		c[3]  = 5.01e-27 * std::pow(T, -0.1687) * f5 * std::exp(-55338.0 / T);     // coll. ionisation He 2S   x ne^2 nHeII
		c[4]  = 8.70e-27 * sqT * recFactor;                                         // recombination HII        x ne nHII
		c[5]  = 1.55e-26 * std::pow(T, 0.3647);                                     // recombination HeII       x ne nHeII
		c[6]  = 3.48e-26 * sqT * recFactor;                                         // recombination HeIII      x ne nHeIII
		c[7]  = 1.24e-13 * std::pow(T, -1.5) * std::exp(-470000.0 / T)
		      * (1.0 + 0.3 * std::exp(-94000.0 / T));                               // dielectronic HeII        x ne nHeII
		c[8]  = 7.50e-19 * f5 * std::exp(-118348.0 / T);                           // coll. excitation HI      x ne nHI
		c[9]  = 5.54e-17 * std::pow(T, -0.397) * f5 * std::exp(-473638.0 / T);     // coll. excitation HeII    x ne nHeII
		c[10] = 9.10e-27 * std::pow(T, -0.1687) * f5 * std::exp(-13179.0 / T);     // coll. excitation He 2^3S x ne^2 nHeII
		c[11] = 1.42e-27 * gff * sqT;                                               // bremsstrahlung           x ne (nHII + nHeII + 4 nHeIII)
	}

private:
	double dlogT;
	std::vector<double> table;
};

const CoolingTable& coolingTable() {
	static const CoolingTable table;
	return table;
}

} // namespace

double Photochemistry::getMeanMolecularWeight(double x, double y, double z) const {
	return 1.0 / (mesh.xHydrogen * (1.0 + x) + 0.25 * mesh.yHelium * (1.0 + y + 2.0 * z));
}

double Photochemistry::getCoolingRate(int iCell, double x, double y, double z, double T) {
	const double nH = mesh.getHNumberDensity_in_cgs(iCell), nHe = mesh.getHeNumberDensity_in_cgs(iCell);
	const double nHI = (1.0 - x) * nH, nHII = x * nH;
	const double nHeI = (1.0 - y - z) * nHe, nHeII = y * nHe, nHeIII = z * nHe;
	const double ne = nHII + nHeII + 2.0 * nHeIII;

	double c[CoolingTable::nCoeff];
	coolingTable().lookup(T, c);

	double rate = ne * ( (c[0] + c[8]) * nHI + c[1] * nHeI
	                   + (c[2] + c[5] + c[7] + c[9] + (c[3] + c[10]) * ne) * nHeII
	                   + c[4] * nHII + c[6] * nHeIII
	                   + c[11] * (nHII + nHeII + 4.0 * nHeIII) );

	// Compton scattering off the CMB (cosmological runs): 4 sigma_T a T_cmb^4 k (T - T_cmb) / (m_e c) n_e
	if (mesh.cosmo) {
		const double Tcmb = 2.7255 * (1.0 + mesh.getRedshift());
		rate += 1.0178e-37 * std::pow(Tcmb, 4) * (T - Tcmb) * ne;
	}
	return rate;
}

void Photochemistry::initialiseIonisation() {
	TemperatureSettings& ts = mesh.temperatureSettings;
	if (ts.initialIonisation.empty())
		ts.initialIonisation = ts.thermalEvolution ? "cie" : "neutral";
	if (ts.initialIonisation != "neutral" && ts.initialIonisation != "cie")
		throw std::runtime_error("Unknown initialIonisation '" + ts.initialIonisation + "' (use neutral or cie)");

	if (ts.initialIonisation == "neutral") {
		std::cout << "Initial ionisation: neutral (hydrogen from initHIIFile if given)" << std::endl;
		return;
	}

	// Collisional ionisation equilibrium: ionisation and recombination both scale with n_e, so the
	// fractions depend only on T:  HII/HI = C_HI/alpha_HII,  HeII/HeI = C_HeI/alpha_HeII,  HeIII/HeII = C_HeII/alpha_HeIII
	double meanX = 0.0;
	for (int iCell = 0; iCell < mesh.numCells; ++iCell) {
		const double T = mesh.getTemperature_in_K(iCell);
		const double cHI = getHIcollisionalIonisationCoefficient(T), aHII = getHIIrecombinationCoefficient(T);
		const double xCIE = cHI / (cHI + aHII);

		const double rI  = getHeIcollisionalIonisationCoefficient(T) / (getHeIIrecombinationCoefficient(T) + getHeIIdielectronicCoefficient(T));
		const double rII = getHeIIcollisionalIonisationCoefficient(T) / getHeIIIrecombinationCoefficient(T);
		const double norm = 1.0 + rI + rI * rII;   // HeI : HeII : HeIII = 1 : rI : rI rII

		mesh.setHIIFraction(iCell, std::max(mesh.getHIIFraction(iCell), xCIE));
		mesh.setHeIIFraction(iCell, rI / norm);
		mesh.setHeIIIFraction(iCell, rI * rII / norm);
		meanX += mesh.getHIIFraction(iCell);
	}
	std::cout << "Initial ionisation: collisional ionisation equilibrium at each cell's initial temperature "
	          << "(never below initHIIFile); mean HII fraction " << meanX / std::max(mesh.numCells, 1) << std::endl;
}

void Photochemistry::initialiseThermal() {
	const TemperatureSettings& ts = mesh.temperatureSettings;
	if (!ts.thermalEvolution)
		return;

	mesh.cellInternalEnergy_cgs.assign(mesh.numCells, 0.0);
	mesh.cellBackgroundHeating.assign(mesh.numCells, 0.0);

	for (int iCell = 0; iCell < mesh.numCells; ++iCell) {
		const double x = mesh.getHIIFraction(iCell), y = mesh.getHeIIFraction(iCell), z = mesh.getHeIIIFraction(iCell);
		const double T = mesh.getTemperature_in_K(iCell);
		const double mu = getMeanMolecularWeight(x, y, z);
		mesh.cellInternalEnergy_cgs[iCell] = mesh.boltzmannConstant * T / ((mesh.adiabaticIndex - 1.0) * mu * mesh.protonMass);
		if (ts.coolingBaseline)
			mesh.cellBackgroundHeating[iCell] = getCoolingRate(iCell, x, y, z, T);
	}

	std::cout << "Thermal evolution on: photoheating and primordial cooling"
	          << (mesh.cosmo ? " (with Compton cooling off the CMB)" : "")
	          << (ts.coolingBaseline ? "; each cell's initial cooling rate is added as constant background heating"
	                                 : "; no background heating")
	          << "; star-forming cells stay at " << ts.starFormingTemperature << " K" << std::endl;
}

// Backward-Euler update of the specific internal energy u over the step:
//   u_new = u_old + dt [H - Lambda(T(u_new))] / rho,
// with H the photoheating from the last RT pass plus background heating, and cooling evaluated with the
// step-averaged ionisation state. Unconditionally stable; long steps relax to thermal equilibrium (H = Lambda).
// The root is found by bracketing and the Illinois (modified regula falsi) method.
void Photochemistry::evolveTemperature(double dtime) {
	const TemperatureSettings& ts = mesh.temperatureSettings;
	if (!ts.thermalEvolution)
		return;

	const double dt = dtime * mesh.unitLength / mesh.unitVelocity;
	const double gm1 = mesh.adiabaticIndex - 1.0;

	#pragma omp parallel for schedule(dynamic, 256)
	for (int iCell = 0; iCell < mesh.numCells; ++iCell) {
		if (mesh.getStarFormationRate(iCell) > 0.0)
			continue;   // star-forming cells keep their assigned temperature

		const double x = mesh.xH_pred[iCell], y = mesh.yHe_pred[iCell], z = mesh.zHe_pred[iCell];
		const double muPred = getMeanMolecularWeight(x, y, z);
		const double uToT = gm1 * muPred * mesh.protonMass / mesh.boltzmannConstant;
		const double rho = mesh.getDensity_in_cgs(iCell);
		const double heating = mesh.cellPhotoheatingRate[iCell] / mesh.getVolume_in_cgs(iCell) + mesh.cellBackgroundHeating[iCell];
		const double u0 = mesh.cellInternalEnergy_cgs[iCell];
		const double uMin = ts.minimumTemperature / uToT;

		auto f = [&](double u) { return u - u0 - dt * (heating - getCoolingRate(iCell, x, y, z, u * uToT)) / rho; };

		double u = u0;
		const double f0 = f(u0);
		if (std::fabs(f0) < 1e-7 * u0) {
			u = u0 - f0;   // change below 1e-7: the explicit step is as accurate as the implicit one
		} else if (rho > 0.0) {
			// Bracket the root, starting from the size of an explicit step
			const double step = std::max(std::fabs(f0), 1e-6 * u0);
			double lo, hi, flo, fhi;
			if (f0 < 0.0) {   // net heating: root above u0
				lo = u0; flo = f0; hi = u0 + 2.0 * step; fhi = f(hi);
				for (int it = 0; fhi < 0.0 && it < 200; it++) { lo = hi; flo = fhi; hi = u0 + 2.0 * (hi - u0); fhi = f(hi); }
			} else {          // net cooling: root below u0
				hi = u0; fhi = f0; lo = std::max(u0 - 2.0 * step, uMin); flo = f(lo);
				for (int it = 0; flo > 0.0 && lo > uMin && it < 200; it++) {
					hi = lo; fhi = flo; lo = std::max(u0 - 2.0 * (u0 - lo), uMin); flo = f(lo);
				}
			}

			if (flo >= 0.0) {
				u = lo;       // cools to the floor
			} else if (fhi <= 0.0) {
				u = hi;       // could not bracket (should not happen); take the furthest point
			} else {
				int side = 0;
				for (int it = 0; it < 100; it++) {
					u = (lo * fhi - hi * flo) / (fhi - flo);
					const double fu = f(u);
					if (std::fabs(fu) < 1e-9 * u0 || (hi - lo) < 1e-8 * u)
						break;
					if (fu > 0.0) { hi = u; fhi = fu; if (side == 1) flo *= 0.5; side = 1; }
					else          { lo = u; flo = fu; if (side == -1) fhi *= 0.5; side = -1; }
				}
			}
		}

		u = std::max(u, uMin);
		mesh.cellInternalEnergy_cgs[iCell] = u;

		// Temperature from the new energy with the end-of-step ionisation state
		const double muNew = getMeanMolecularWeight(mesh.getHIIFraction(iCell), mesh.getHeIIFraction(iCell), mesh.getHeIIIFraction(iCell));
		mesh.setTemperature_in_K(iCell, std::max(u * gm1 * muNew * mesh.protonMass / mesh.boltzmannConstant, ts.minimumTemperature));
	}
}

// ---------------------------------------------------------------------------------------------
// Rate coefficients (cm^3 s^-1)
// ---------------------------------------------------------------------------------------------
double Photochemistry::getHIIrecombinationCoefficient(double temperature)
{
    // Hui & Gnedin (1997), case B
    assert(temperature > 0.0);
    temperature = std::max(temperature, 1e-20);
    const double lambda = 315614.0 / temperature;
    return 2.753e-14
         * lambda * std::sqrt(lambda)
         * std::pow(1.0 + std::pow(lambda / 2.740, 0.407), -2.242);
}

double Photochemistry::getHeIIrecombinationCoefficient(double temperature)
{
    // Hui & Gnedin (1997), case B radiative recombination HeII -> HeI
    assert(temperature > 0.0);
    temperature = std::max(temperature, 1e-20);
    const double lambda_HeI = 570670.0 / temperature;
    return 1.26e-14 * std::pow(lambda_HeI, 0.750);
}

double Photochemistry::getHeIIdielectronicCoefficient(double temperature)
{
    // Dielectronic recombination HeII -> HeI, Cen (1992); matters above ~5e4 K
    assert(temperature > 0.0);
    temperature = std::max(temperature, 1e-20);
    if (temperature < 3e3)
        return 0.0;   // exp(-4.7e5/T) underflows anyway
    return 1.9e-3 * std::pow(temperature, -1.5) * std::exp(-470000.0 / temperature)
         * (1.0 + 0.3 * std::exp(-94000.0 / temperature));
}

double Photochemistry::getHeIIIrecombinationCoefficient(double temperature)
{
    // Hui & Gnedin (1997), case B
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
    assert(temperature > 0.0);
    temperature = std::max(temperature, 1e-20);
    const double T5 = temperature * 1e-5;
    return 5.85e-11 * std::sqrt(temperature) / (1.0 + std::sqrt(T5))
         * std::exp(-157809.1 / temperature);
}

double Photochemistry::getHeIcollisionalIonisationCoefficient(double T)
{
    // Cen (1992)
    assert(T > 0.0);
    T = std::max(T, 1e-20);
    const double T5 = T * 1e-5;
    return 2.38e-11 * std::sqrt(T) / (1.0 + std::sqrt(T5))
         * std::exp(-285335.4 / T);
}

double Photochemistry::getHeIIcollisionalIonisationCoefficient(double T)
{
    // Cen (1992)
    assert(T > 0.0);
    T = std::max(T, 1e-20);
    const double T5 = T * 1e-5;
    return 5.68e-12 * std::sqrt(T) / (1.0 + std::sqrt(T5))
         * std::exp(-631515.0 / T);
}
