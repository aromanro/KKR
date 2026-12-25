#pragma once

#include <array>
#include <vector>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace KKR {

	class Potential
	{
	public:
		inline double operator()(size_t posIndex) const { return m_potentialValues[posIndex]; };

		std::vector<double> m_potentialValues;
	};


	// Derivative with respect to the grid index at the last of five consecutive nodes.
	// Fourth order and one-sided, there are no values beyond the muffin-tin boundary.
	// Divide it by GetDerivativeStep to have the radial derivative.
	inline double LastNodeDerivative(const double* u)
	{
		return (3. * u[0] - 16. * u[1] + 36. * u[2] - 48. * u[3] + 25. * u[4]) / 12.;
	}


	class NumerovFunctionRegularGrid
	{
	public:
		NumerovFunctionRegularGrid(const Potential& pot, double /*delta*/, double /*Rmax*/, size_t /*numPoints*/) : m_pot(pot) {}

		inline double GetEffectivePotential(unsigned int l, double position, size_t posIndex) const
		{
			return m_pot(posIndex) + l * (l + 1.) / (position * position) * 0.5;
		}

		inline double operator()(unsigned int l, double E, double position, size_t posIndex) const
		{
			const double effectivePotential = GetEffectivePotential(l, position, posIndex);

			return  2. * (effectivePotential - E);
		}

		inline static double GetBoundaryValueFar(double position, double E)
		{
			return exp(-position * sqrt(2. * abs(E)));
		}

		inline static double GetBoundaryValueZero(double position, unsigned int l)
		{
			return pow(position, l + 1.);
		}

		inline static double GetMaxRadiusIndex(double E, size_t maxIndex, double stepSize)
		{
			return std::min(GetMaxRadius(E, maxIndex) / stepSize, static_cast<double>(maxIndex));
		}

		inline static double GetDerivativeStep(int /*posIndex*/, double h)
		{
			return h;
		}

		inline static double GetMaxRadius(double E, size_t /*maxIndex*/)
		{
			return 200. / sqrt(2. * abs(E));
		}

		inline static double GetWavefunctionValue(size_t /*posIndex*/, double value)
		{
			return value;
		}

		inline static bool IsUniform()
		{
			return true;
		}

	private:
		const Potential& m_pot;
	};


	class NumerovFunctionNonUniformGrid
	{
	public:
		NumerovFunctionNonUniformGrid(const Potential& pot, double delta, double Rmax, size_t numPoints)
			: m_pot(pot), m_delta(delta)
		{
			Rp = Rmax / std::expm1((numPoints - 1) * delta);
			const double Rp2 = Rp * Rp;

			twodelta = 2. * m_delta;
			const double delta2 = m_delta * m_delta;

			Rp2delta2 = Rp2 * delta2;
			delta2p4 = delta2 * 0.25;
		}

		inline double GetEffectivePotential(unsigned int l, double position, size_t posIndex) const
		{
			position = GetPosition(posIndex); // the passed value is ignored, use the real one

			return m_pot(posIndex) + l * (l + 1.) / (position * position) * 0.5;
		}

		inline double operator()(unsigned int l, double E, double position, size_t posIndex) const
		{
			const double effectivePotential = GetEffectivePotential(l, position, posIndex);

			return  2. * (effectivePotential - E) * Rp2delta2 * exp(posIndex * twodelta) + delta2p4;
		}

		inline double GetBoundaryValueFar(double position, double E) const
		{
			const double realPosition = GetPosition(static_cast<int>(position));

			return exp(-realPosition * sqrt(2. * abs(E)) - static_cast<int>(position) * m_delta * 0.5);
		}

		inline double GetBoundaryValueZero(double position, unsigned int l) const
		{
			const int posInd = static_cast<int>(position);
			const double realPosition = GetPosition(posInd);

			return pow(realPosition, l + 1.) * exp(-position * m_delta * 0.5);
		}


		inline double GetMaxRadiusIndex(double E, size_t maxIndex, double /*stepSize*/) const
		{
			double val = GetBoundaryValueFar(static_cast<double>(maxIndex), E);
			if (val > MaxRadiusLimit) static_cast<double>(maxIndex);

			size_t minIndex = 1;
			while (maxIndex - minIndex > 1)
			{
				const size_t midIndex = (maxIndex + minIndex) / 2;
				val = GetBoundaryValueFar(static_cast<double>(midIndex), E);
				if (val < MaxRadiusLimit)
					maxIndex = midIndex;
				else
					minIndex = midIndex;
			}

			return static_cast<double>(maxIndex);
		}

		inline double GetMaxRadius(double E, size_t maxIndex) const
		{
			double val = GetBoundaryValueFar(static_cast<double>(maxIndex), E);
			if (val > MaxRadiusLimit) return GetPosition(maxIndex);

			size_t minIndex = 1;
			while (maxIndex - minIndex > 1)
			{
				const size_t midIndex = (maxIndex + minIndex) / 2;
				val = GetBoundaryValueFar(static_cast<double>(midIndex), E);
				if (val < MaxRadiusLimit)
					maxIndex = midIndex;
				else
					minIndex = midIndex;
			}
			
			return GetPosition(maxIndex);
		}

		// dr/di at the node, r = Rp * (exp(i * delta) - 1)
		inline double GetDerivativeStep(int posIndex, double /*h*/) const
		{
			return Rp * m_delta * exp(posIndex * m_delta);
		}

		inline double GetWavefunctionValue(size_t posIndex, double value) const
		{
			return exp(posIndex * m_delta * 0.5) * value;
		}

		inline double GetRp() const { return Rp; }
		inline double GetDelta() const { return m_delta; }

		inline static bool IsUniform()
		{
			return false;
		}

	private:
		inline double GetPosition(size_t posIndex) const
		{
			return Rp * std::expm1(posIndex * m_delta);
		}

		const Potential& m_pot;

		const double m_delta;

		double Rp;
		double twodelta;
		double delta2p4;
		double Rp2delta2;

		static constexpr double MaxRadiusLimit = 1E-200;
	};


	template<class NumerovFunction> class Numerov
	{
	public:
		Numerov(const Potential& pot, double delta = 0, double Rmax = 0, size_t numPoints = 0) : function(pot, delta, Rmax, numPoints), h(1), h2(1), h2p12(1. / 12.) {}

		inline double SolveSchrodinger(double endPoint, unsigned int l, double E, long int steps)
		{
			steps = prepareGrid(endPoint, steps);
			if (steps < 4)
				throw std::invalid_argument("The logarithmic derivative needs at least four intervals.");

			double position = h;
			double solution = function.GetBoundaryValueZero(position, l);

			// The wavefunction at the last five nodes. It is zero at r = 0.
			const long int tailStart = steps - 4;
			std::array<double, 5> tail{};
			if (tailStart <= 1) tail[1 - tailStart] = function.GetWavefunctionValue(1, solution);

			double funcVal = function(l, E, position, 1);
			double w = (1 - h2p12 * funcVal) * solution;
			// Accumulate curvature in the first difference to retain precision on fine grids.
			double dw = w; // w(0) = 0

			for (long int i = 2; i <= steps; ++i)
			{
				dw += h2 * solution * funcVal;
				w += dw;
				position = h * i;
				funcVal = function(l, E, position, i);

				solution = getU(w, funcVal);

				if (!std::isfinite(solution))
					return std::numeric_limits<double>::infinity();

				if (i >= tailStart) tail[i - tailStart] = function.GetWavefunctionValue(i, solution);
			}

			return LastNodeDerivative(tail.data()) / (function.GetDerivativeStep(steps, h) * tail.back());
		}

		NumerovFunction function;

	private:
		// These outward sweeps match at the requested muffin-tin boundary.
		// A far-field decay cutoff would give values at a different radius.
		inline long int prepareGrid(double endPoint, long int steps)
		{
			const bool uniform = NumerovFunction::IsUniform();
			if (steps < 1 || !(endPoint > 0.) || (!uniform && endPoint < 1.))
				throw std::invalid_argument("Numerov integration needs at least one interval.");

			h = uniform ? endPoint / steps : 1.;
			h2 = h * h;
			h2p12 = h2 / 12.;

			// Only the exponential grid takes an index. On a uniform grid
			// converting the radius back to an index can lose the last interval.
			return uniform ? steps : static_cast<long int>(std::min(endPoint, static_cast<double>(steps)));
		}

		// 2.13
		inline double getU(double w, double funcVal) const
		{
			return w / (1. - h2p12 * funcVal);
		}

		double h;
		double h2;
		double h2p12;
	};

}


