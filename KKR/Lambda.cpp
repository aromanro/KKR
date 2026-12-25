
#define _USE_MATH_DEFINES
#include <math.h>

#include <cassert>
#include <limits>
#include <stdexcept>

#include "Lambda.h"

namespace KKR
{
	namespace
	{
		// J_l = j_l(kappa R) / kappa^l. Its power series is real for either
		// sign of q = kappa^2 and avoids cancellation in upward recursion near zero.
		double RegularBessel(int l, double q, double R)
		{
			double term = 1.;
			for (int i = 1; i <= l; ++i) term *= R / (2 * i + 1);
			double sum = term;
			for (int s = 1; s <= 64; ++s)
			{
				term *= -q * R * R / (2. * s * (2 * l + 2 * s + 1));
				sum += term;
				if (std::abs(term) <= std::numeric_limits<double>::epsilon() * std::abs(sum)) break;
			}
			return sum;
		}

		// N_l = kappa^(l+1) n_l(kappa R). Return N_l and N_(l+1).
		std::pair<double, double> IrregularBessel(int l, double q, double R)
		{
			const double k = std::sqrt(std::abs(q));
			const double x = k * R;
			double n = -(q >= 0 ? std::cos(x) : std::cosh(x)) / R;
			double next = (n - k * (q >= 0 ? std::sin(x) : -std::sinh(x))) / R;
			for (int i = 1; i <= l; ++i)
			{
				const double prev = n;
				n = next;
				next = (2 * i + 1) * n / R - q * prev;
			}
			return { n, next };
		}

		double MatchingDenominator(int l, double q, double R, double ratio)
		{
			return ((l + 1.) / R - ratio) * RegularBessel(l, q, R) - q * RegularBessel(l + 1, q, R);
		}
	}

	double Lambda::ScatteringTerm(double E, double R, int l, double ratio)
	{
		const double q = 2. * E;
		const auto [n, next] = IrregularBessel(l, q, R);
		// At a node of the radial wavefunction the ratio diverges, but N/J does not.
		if (std::isinf(ratio)) return n / RegularBessel(l, q, R);
		return (((l + 1.) / R - ratio) * n - next) / MatchingDenominator(l, q, R, ratio);
	}

	bool Lambda::IsCloseToPole(double E, const Vector3D<double>& k, double limit, const std::vector<double>& ratios, double limit2) const
	{
		// singular points of the free Green function:
		for (const auto& Kn : m_basisVectors)
		{
			const Vector3D kn(Kn + k);
			const double kn2 = kn * kn;
			const double Eminuskn2 = 2. * E - kn2;

			if (abs(Eminuskn2) < limit)
				return true;
		}

		// Remove the kappa^l factor before testing for a phase-shift pole.
		for (int l = 0; l < static_cast<int>(ratios.size()); ++l)
			if (std::abs(MatchingDenominator(l, 2. * E, m_R, ratios[l])) < limit2)
				return true;
		return false;
	}

	std::complex<double> Lambda::D(double E, const Vector3D<double>& k, int L, int M, const CG::Coefficients& coeffs) const
	{
		if (E == 0. && L > 0) throw std::domain_error("Unscaled D is singular at zero energy");
		const auto value = ScaledD(E, k, L, M, coeffs);
		if (L == 0) return value;
		const std::complex<double> kappa = std::sqrt(std::complex<double>(2. * E, 0.));
		return value / std::pow(kappa, L);
	}

	std::complex<double> Lambda::ScaledD(double E, const Vector3D<double>& k, int L, int M, const CG::Coefficients& coeffs) const
	{
		//const double eta = 1.56;
		const double eta = 4. * M_PI / std::pow(m_cellVolume, 2. / 3.);
		const double inveta = 1. / eta;
		const double invCellVolume = 1. / m_cellVolume;

		const std::complex<double> I(0, 1);
		const std::complex<double> iL = std::pow(I, L);
		const double twoE = 2. * E;
		const double EpEta = twoE / eta;


		/*

		// this is an example of how it's done in Kohn and Rostoker paper
		// without the full Ewald summation
		// you don't need the real space vectors anymore
		// but more vectors are needed in reciprocal space
		// so comment out the GenerateBasisVectorsMaxSize(3, 1) line in BandStructureBasis
		// and uncomment one that generates more vectors, like GenerateBasisVectorsMaxSize(8, 3) or higher
		// the convergence is not very good especially for big energies
		// I didn't play enough with this, so eta is probably far from optimum


		std::complex<double> D(0, 0);
		for (const auto& Kn : m_basisVectors)
		{
			const Vector3D<double> kn = Kn + k;
			const double kn2 = kn * kn;
			const double kn_length = sqrt(kn2);
			const double Eminuskn2 = twoE - kn2;

			const double theta = kn.getTheta();
			const double phi = kn.getPhi();

			const std::complex<double> Y = SpecialFunctions::Legendre::Y(L, M, theta, phi);

			D += SpecialFunctions::Bessel::j(L, kn_length * m_R) / Eminuskn2 * Y * std::exp(Eminuskn2 / 5000.);
		}

		const std::complex<double> kappa = std::sqrt(std::complex<double>(2. * E, 0.));
		const std::complex<double> kappaR = kappa * m_R;

		D *= 4. * M_PI / (m_cellVolume * SpecialFunctions::Bessel::j(L, kappaR));

		if (0 == L)
		{
			assert(0 == M);

			D += kappa / (4. * M_PI * std::tan(kappaR));
		}

		return D * std::pow(kappa, L);

		*/

		// Evaluate kappa^L D directly. The powers removed from the first two
		// Ewald terms cancel in the matrix, including at the origin.

		// **************** first term ******************************************************************************************

		std::complex<double> D1(0, 0);
		for (const auto& Kn : m_basisVectors)
		{
			const Vector3D kn(Kn + k);
			const double kn2 = kn * kn;
			const double kn_length = sqrt(kn2);
			const double Eminuskn2 = twoE - kn2;

			const double theta = kn.getTheta();
			const double phi = kn.getPhi();

			const std::complex<double> Y = SpecialFunctions::Legendre::Y(L, M, theta, phi);

			D1 += std::pow(kn_length, L) * std::exp(-kn2 * inveta) / Eminuskn2 * Y;
		}

		D1 *= 4. * M_PI * invCellVolume * std::exp(EpEta);


		// **************** second term ******************************************************************************************

		std::complex<double> D2(0, 0);

		double integral = 0;
		double oldLength2 = 0;
		const double twoLPlus1 = 2. * L + 1.;

		for (const auto& Rn : m_realVectors)
		{
			const double rs2 = Rn * Rn;
			const double rs = sqrt(rs2);
			const double Ers2over2 = E * rs2 / 2.;
			const double rs2eta4 = rs2 * eta / 4.;
			

			// the vectors are sorted by length
			// calculate the integral only if the length changes
			if (rs2 > oldLength2 + std::numeric_limits<double>::epsilon())
			{
				integral = 0;
				for (int m = 0; m < 16; ++m)
				{
					const double term = std::pow(Ers2over2, m) / coeffs.Factorial(m) * SpecialFunctions::Gamma(0.5 + L - m, rs2eta4);
					integral += term;
					if (abs(term) < 1E-13) break;
				}
				integral *= 0.5 / std::pow(rs, twoLPlus1);
			}

			const double theta = Rn.getTheta();
			const double phi = Rn.getPhi();

			const std::complex<double> Y = SpecialFunctions::Legendre::Y(L, M, theta, phi);

			D2 += std::pow(rs, L) * std::exp(I * (k * Rn)) * Y * integral;

			oldLength2 = rs2;
		}

		D2 *= 1. / sqrt(M_PI) * std::pow(-2, L + 1) * iL;

		// **************** third term ******************************************************************************************

		double D3 = 0;
		if (0 == L)
		{
			assert(0 == M);

			for (int s = 0; s < 16; ++s)
			{
				const double term = std::pow(EpEta, s) / ((2. * s - 1.) * coeffs.Factorial(s));
				D3 += term;
				if (abs(term) < 1E-13) break;
			}

			D3 *= -0.5 * sqrt(eta) * M_1_PI;
		}

		return D1 + D2 + D3;
	}


	Lambda::DMap Lambda::ComputeDmap(double E, const Vector3D<double>& k, const CG::Coefficients& coeffs, bool scaled) const
	{
		DMap Dmap;
		for (int L = 0; L <= 2 * m_lMax; ++L)
		{
			// first compute for the non negative M
			for (int M = 0; M <= L; ++M)
			{
				const std::complex<double> Dval = scaled ? ScaledD(E, k, L, M, coeffs) : D(E, k, L, M, coeffs);
				if (Dval != std::complex<double>(0, 0))
					Dmap[std::make_pair(L, M)] = Dval;
			}

			// Conjugating kappa^(-L) adds (-1)^L for imaginary kappa.
			// The scaled coefficients have no such factor.
			const int parity = !scaled && E < 0 ? L : 0;

			for (int M = -L; M < 0; ++M)
			{
				auto ind = std::make_pair(L, -M);
				const auto it = Dmap.find(ind);
				if (it != Dmap.end())
					Dmap[std::make_pair(L, M)] = ((parity - M) % 2 ? -1. : 1.) * std::conj(it->second);
			}
		}

		return Dmap;
	}

	void Lambda::Compute(double E, const Vector3D<double>& k, const std::vector<double>& ratios, const CG::Coefficients& coeffs)
	{
		if (ratios.size() != static_cast<size_t>(m_lMax + 1))
			throw std::invalid_argument("KKR needs one radial derivative per angular momentum channel");
		// Multiply row l and column lp by kappa^l and kappa^lp. The
		// remaining power l + lp - L is always even and nonnegative.
		const DMap Dmap = ComputeDmap(E, k, coeffs, true);
		std::vector<double> powers(m_lMax + 1, 1.);
		for (int i = 1; i <= m_lMax; ++i) powers[i] = powers[i - 1] * (2. * E);
		const std::complex<double> I(0, 1);

		int i = 0;
		for (int l = 0; l <= m_lMax; ++l)
		{
			const double phase = ScatteringTerm(E, m_R, l, ratios[l]);

			for (int m = -l; m <= l; ++m)
			{
				int j = i; // the index for lp, mp

				for (int lp = l; lp <= m_lMax; ++lp)
				{
					const int lmlp = l - lp;
					const int lplp = l + lp;

					for (int mp = (lp == l ? m : -lp); mp <= lp; ++mp)
					{
						std::complex<double> A(0, 0);
						const int mmp = m - mp;

						for (int L = abs(lmlp); L <= lplp; L += 2)
						{
							//const int sumL = L + l + lp;
							//if (sumL % 2) continue; // must be an even integer, no need to check it, the for above ensures the sum is even

							const double C = coeffs.getCoefficient(l, lp, L, m, mp);
							if (C != 0.)
							{
								const auto it = Dmap.find(std::make_pair(L, mmp));
								if (it != Dmap.end())
									A += it->second * (C * powers[(lplp - L) / 2]);
							}
						}

						A *= 4. * M_PI * std::pow(I, lmlp);

						if (i == j)
							Lmat(i, i) = A.real() + phase;
						else
						{
							Lmat(i, j) = A;
							Lmat(j, i) = std::conj(A);
						}
						++j;
					}
				}
				++i;
			}
		}
	}

	int Lambda::NegativeEigenvalues() const
	{
		if (!Lmat.allFinite()) throw std::runtime_error("Non-finite KKR matrix");
		Eigen::SelfAdjointEigenSolver<Eigen::MatrixXcd> solver(Lmat, Eigen::EigenvaluesOnly);
		if (solver.info() != Eigen::Success) throw std::runtime_error("KKR diagonalization failed");
		return static_cast<int>((solver.eigenvalues().array() < 0.).count());
	}
}
