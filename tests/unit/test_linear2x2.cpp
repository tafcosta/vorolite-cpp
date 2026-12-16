// Checks solveLinear2x2 (exact helium step) against fine RK4 integration of the same ODE,
// for random ionisation networks spanning slow to very stiff regimes and near-degenerate eigenvalues.
// Build and run from the repository root:  make test
#include "Photochemistry.h"
#include <random>

static void rhs(double a, double r1, double b2, double r2, const double u[2], double du[2]) {
	du[0] = a * (1.0 - u[0] - u[1]) - r1 * u[0] - b2 * u[0] + r2 * u[1];
	du[1] = b2 * u[0] - r2 * u[1];
}

int main() {
	std::mt19937_64 rng(1);
	std::uniform_real_distribution<double> logRate(-4.0, 3.0), unit(0.0, 1.0);
	double worstEnd = 0.0, worstAvg = 0.0;
	int nTests = 0;

	for (int t = 0; t < 4000; t++) {
		// rates in units of 1/dt, from 1e-4 (barely changes) to 1e3 (equilibrium within the step)
		const double dt = 1.0;
		double a = std::pow(10.0, logRate(rng)), r1 = std::pow(10.0, logRate(rng));
		double b2 = std::pow(10.0, logRate(rng)), r2 = std::pow(10.0, logRate(rng));
		if (t % 10 == 0) { b2 = 0.0; }                 // no HeII ionisation
		if (t % 10 == 1) { r2 = a; }                   // B = r2 - a = 0
		if (t % 10 == 2) { r2 = a + r1 + b2; }         // tends towards equal diagonal elements
		if (t % 10 == 3) { a = r1 = b2 = r2 = 1e-9; }  // almost nothing happens

		double y0 = unit(rng), z0 = unit(rng) * (1.0 - y0);
		const Mat2 M = { -(a + r1 + b2), r2 - a, b2, -r2 };
		const double b[2] = { a, 0.0 }, u0[2] = { y0, z0 };
		double uEnd[2], uAvg[2];
		solveLinear2x2(M, b, u0, dt, uEnd, uAvg);

		// RK4 reference with steps much shorter than the fastest timescale
		const double fastest = 2.0 * (a + r1 + b2 + r2);
		const int n = std::max(20000, static_cast<int>(200.0 * fastest * dt));
		const double h = dt / n;
		// State (y, z, int y dt, int z dt): the time integral is integrated by RK4 alongside the ODE.
		double u[2] = { y0, z0 }, integral[2] = { 0.0, 0.0 };
		for (int i = 0; i < n; i++) {
			double k1[2], k2[2], k3[2], k4[2], tmp[2], s2[2], s3[2], s4[2];
			rhs(a, r1, b2, r2, u, k1);
			for (int j = 0; j < 2; j++) s2[j] = tmp[j] = u[j] + 0.5 * h * k1[j];
			rhs(a, r1, b2, r2, tmp, k2);
			for (int j = 0; j < 2; j++) s3[j] = tmp[j] = u[j] + 0.5 * h * k2[j];
			rhs(a, r1, b2, r2, tmp, k3);
			for (int j = 0; j < 2; j++) s4[j] = tmp[j] = u[j] + h * k3[j];
			rhs(a, r1, b2, r2, tmp, k4);
			for (int j = 0; j < 2; j++) {
				integral[j] += h / 6.0 * (u[j] + 2 * s2[j] + 2 * s3[j] + s4[j]);
				u[j] += h / 6.0 * (k1[j] + 2 * k2[j] + 2 * k3[j] + k4[j]);
			}
		}
		for (int j = 0; j < 2; j++) {
			worstEnd = std::max(worstEnd, std::fabs(uEnd[j] - u[j]));
			worstAvg = std::max(worstAvg, std::fabs(uAvg[j] - integral[j] / dt));
		}
		nTests++;
	}

	std::cout << nTests << " random networks: max |error| end of step = " << worstEnd
	          << ", step average = " << worstAvg << std::endl;
	const bool ok = worstEnd < 1e-10 && worstAvg < 1e-10;
	std::cout << (ok ? "PASS" : "FAIL") << std::endl;
	return ok ? 0 : 1;
}
