#pragma once

#include <Eigen/eigen>
#include <vector>
#include <unordered_map>

#include "SpecialFunctions.h"
#include "Coefficients.h"

#include "Vector3D.h"

namespace KKR
{
	template <typename t1, typename t2> class PairHash {
	public:
		size_t operator()(const std::pair<t1, t2>& p) const 
		{
			const auto h1 = std::hash<t1>{}(p.first);
			const auto h2 = std::hash<t2>{}(p.second);

			/*
			// Cantor pairing
			const unsigned long long int xy = h1 + h2;
			const unsigned long long int prod = xy * (xy + 1);

			return static_cast<size_t>(0.5 * prod + h2);
			*/

			// Szudzik's pairing is supposed to be better
			if (h1 == std::max(h1, h2))
				return h1 * h1 + h1 + h2;

			return h2 * h2 + h1;
		}
	};


	class Lambda
	{
	public:
		Lambda(const std::vector<Vector3D<double>>& basisVectors, const std::vector<Vector3D<double>>& realVectors, double R, double cellVolume, unsigned int lmax = 4)
			: m_basisVectors(basisVectors), m_realVectors(realVectors), m_R(R), m_cellVolume(cellVolume), m_lMax(lmax)
		{
			unsigned int dim = m_lMax + 1;
			dim *= dim;

			Lmat.resize(dim, dim);
		}

		bool IsCloseToPole(double E, const Vector3D<double>& k, double limit, const std::vector<double>& ratios, double limit2 = 1E-10) const;
		// Unscaled D is defined away from kappa=0. Use the scaled map there.
		std::complex<double> D(double E, const Vector3D<double>& k, int L, int M, const CG::Coefficients& coeffs) const;
		using DMap = std::unordered_map<std::pair<int, int>, std::complex<double>, PairHash<int, int>>;
		DMap ComputeDmap(double E, const Vector3D<double>& k, const CG::Coefficients& coeffs, bool scaled = false) const;

		// The production matrix uses kappa^l on each side so the E=0 limit exists.
		static double ScatteringTerm(double E, double R, int l, double ratio);
		int NegativeEigenvalues() const;
		const Eigen::MatrixXcd& Matrix() const { return Lmat; }
		void Compute(double E, const Vector3D<double>& k, const std::vector<double>& ratios, const CG::Coefficients& coeffs);

		std::complex<double> Determinant() const
		{
			return Lmat.determinant();
			//return Lmat.fullPivLu().determinant();
		}

	private:
		std::complex<double> ScaledD(double E, const Vector3D<double>& k, int L, int M, const CG::Coefficients& coeffs) const;

		// technically the basis vectors are Ki + k, those here are only Ki
		const std::vector<Vector3D<double>>& m_basisVectors;

		// real space vectors, needed for Ewald summation
		const std::vector<Vector3D<double>>& m_realVectors;

		const double m_R;
		const double m_cellVolume;
		const int m_lMax;

		Eigen::MatrixXcd Lmat;
	};

}
