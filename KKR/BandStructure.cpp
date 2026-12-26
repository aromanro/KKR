#include "BandStructure.h"

#include <algorithm>
#include <cmath>
#include <future>

namespace KKR
{
	namespace
	{
		constexpr double minEnergy = -0.05;
		constexpr double energyStep = 0.001;
		constexpr int intervals = 850; // include the 0.8 Ha endpoint
		constexpr int lMax = 3; // s, p, d, f channels - 2 works quite well, but 3 is way more precise
		constexpr int radialIntervals = 2000;
		constexpr double deltaGrid = 0.005;
		constexpr double energyTolerance = 1E-9;
		using Ratios = std::vector<double>;

		double Energy(int i) { return minEnergy + i * energyStep; }

		// Share radial data at mesh points between all k-points. During refinement
		// solve again at the trial energy, since u'/u can have poles between samples.
		class RadialGrid
		{
		public:
			RadialGrid(double radius, const Pseudopotential& table) : R(radius)
			{
				const double Rp = R / std::expm1(radialIntervals * deltaGrid);
				potential.m_potentialValues.resize(radialIntervals + 1);
				// The Numerov sweep starts at node 1. Never evaluate -VeffCu(r)/r at zero.
				for (int i = 1; i <= radialIntervals; ++i)
				{
					const double r = Rp * std::expm1(i * deltaGrid);
					potential.m_potentialValues[i] = table.IsValid() ? table.Value(r) : -Pseudopotential::VeffCu(r) / r;
				}
			}

			Ratios Solve(double E) const
			{
				Numerov<NumerovFunctionNonUniformGrid> solver(potential, deltaGrid, R, radialIntervals + 1);
				Ratios values(lMax + 1);
				for (int l = 0; l <= lMax; ++l)
					values[l] = solver.SolveSchrodinger(radialIntervals, l, E, radialIntervals);
				return values;
			}

			void Prepare(const std::atomic_bool& terminate)
			{
				for (int i = 0; i <= intervals && !terminate; ++i)
				{
					samples.push_back(Solve(Energy(i)));
					if (i == 0) continue;
					for (int l = 0; l <= lMax; ++l)
					{
						// At a genuine phase-shift pole atan(kappa^(2l+1) cot(delta_l))
						// wraps by pi. A node of u alone does not produce a jump.
						const auto angle = [this, l](double E, const Ratios& v) {
							return std::atan(Lambda::ScatteringTerm(E, R, l, v[l]));
						};
						double lo = Energy(i - 1), hi = Energy(i);
						double a = angle(lo, samples[i - 1]), b = angle(hi, samples[i]);
						const double halfPi = std::acos(-1.) / 2.;
						if (std::abs(a - b) <= halfPi) continue;
						while (hi - lo > energyTolerance * 0.1)
						{
							const double mid = 0.5 * (lo + hi);
							const double c = angle(mid, Solve(mid));
							if (std::abs(c - a) > halfPi) { hi = mid; b = c; }
							else { lo = mid; a = c; }
						}
						if (std::abs(a - b) > halfPi) phasePoles.push_back(0.5 * (lo + hi));
					}
				}
			}

			std::vector<Ratios> samples;
			std::vector<double> phasePoles;

		private:
			double R;
			Potential potential;
		};

		// Each eigenvalue crossing from positive to negative increases the
		// negative count by one. Count only on continuous intervals. A jump
		// across a free Green function or scattering pole is not a band.
		void FindBands(Lambda& matrix, const Vector3D<double>& k, const std::vector<Vector3D<double>>& basis,
			const CG::Coefficients& coeffs, const RadialGrid& radial, std::vector<double>& bands,
			const std::atomic_bool& terminate)
		{
			const auto count = [&](double E, const Ratios& values) {
				matrix.Compute(E, k, values, coeffs);
				return matrix.NegativeEigenvalues();
			};

			std::vector<double> poles = radial.phasePoles;
			for (const auto& G : basis)
			{
				const auto q = k + G;
				const double pole = 0.5 * (q * q);
				if (pole <= Energy(intervals)) poles.push_back(pole);
			}
			std::sort(poles.begin(), poles.end());

			int i = 0;
			double start = minEnergy;
			auto search = [&](double end) {
				if (end <= start || terminate) return;
				double last = start;
				int previous = count(start, radial.Solve(start));
				auto advance = [&](double E, const Ratios& values) {
					const int current = count(E, values);
					// A bracket may contain several roots, including exact degeneracies.
					for (int target = previous + 1; target <= current && !terminate; ++target)
					{
						double lo = last, hi = E;
						while (hi - lo > energyTolerance && !terminate)
						{
							const double mid = 0.5 * (lo + hi);
							if (count(mid, radial.Solve(mid)) < target) lo = mid;
							else hi = mid;
						}
						if (!terminate) bands.push_back(0.5 * (lo + hi));
					}
					last = E;
					previous = current;
				};
				while (i <= intervals && Energy(i) <= start) ++i;
				while (i <= intervals && Energy(i) < end && !terminate)
				{
					advance(Energy(i), radial.samples[i]);
					++i;
				}
				if (!terminate) advance(end, radial.Solve(end));
			};

			for (double pole : poles)
			{
				search(pole - energyTolerance);
				start = pole + energyTolerance;
			}
			search(Energy(intervals));
		}
	}

	std::vector<std::vector<double>> BandStructure::Compute(const std::atomic_bool& terminate, const Options& options)
	{
		if (terminate || kpoints.empty()) return {};
		RadialGrid radial(m_Rmax, m_pseudopotential);
		radial.Prepare(terminate);
		if (terminate) return {};

		CG::Coefficients coeffs;
		coeffs.PrecalculateCoefficients(lMax);
		std::vector<std::vector<double>> resultsByK(kpoints.size());
		const size_t workers = std::min<size_t>(kpoints.size(), std::max(1, options.nrThreads));
		std::vector<std::future<void>> tasks;
		for (size_t t = 0; t < workers; ++t)
		{
			tasks.push_back(std::async(workers == 1 ? std::launch::deferred : std::launch::async, [&, t]() {
				Lambda lambda(basisVectors, realVectors, m_Rmax, m_a * m_a * m_a / 4., lMax);
				for (size_t k = t; k < kpoints.size() && !terminate; k += workers)
					FindBands(lambda, kpoints[k], basisVectors, coeffs, radial, resultsByK[k], terminate);
			}));
		}
		for (auto& task : tasks) task.get();
		return resultsByK;
	}
}
