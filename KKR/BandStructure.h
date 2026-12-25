#pragma once

#include <vector>
#include <atomic>
#include <stdexcept>

#include "Lambda.h"

#include "Vector3D.h"

#include "Options.h"

#include "BandStructureBasis.h"
#include "Numerov.h"
#include "Pseudopotential.h"

namespace KKR
{

	class BandStructure : public BandStructureBasis
	{
	public:
		// pass rmax as you want it or negative to have it computed as for touching spheres
		// a for Cu: 6.8219117
		// a for Al: 4.046 / 0.529177210544 (conversion from Angstroms to Bohrs)
		// Use the three-argument constructor with the loaded al.lda.lps file for Al.
		// for Al the muffin should be smaller, not touching as in Cu case. A 0.39 multiplication seems ok.
		// a for Au: 4.065 / 0.529177210544
		BandStructure(double a = 6.8219117 /*4.046 / 0.529177210544*/, double rmax = -1. /*sqrt(2.) * 4.046 / 0.529177210544 / 4. * 0.39*/) // commented out, some 'experimental' values for Al
			: BandStructureBasis(a, rmax)
		{
		};

		BandStructure(double a, double rmax, const Pseudopotential& potential)
			: BandStructureBasis(a, rmax), m_pseudopotential(potential)
		{
			if (!potential.IsValid()) throw std::invalid_argument("Invalid tabulated pseudopotential");
		}

		unsigned int GetAtomicNumber() const { return m_pseudopotential.IsValid() ? m_pseudopotential.GetZ() : 29; }

		std::vector<std::vector<double>> results;

		void Initialize(std::vector<std::string> path, unsigned int nrPoints = 600) override
		{
			BandStructureBasis::Initialize(path, nrPoints);
			results.clear();
		};


		std::vector<std::vector<double>> Compute(const std::atomic_bool& terminate, const Options& options);

	private:
		Pseudopotential m_pseudopotential;
	};
}
