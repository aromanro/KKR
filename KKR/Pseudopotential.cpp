#include "Pseudopotential.h"

#include <algorithm>
#include <fstream>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <utility>

namespace KKR {

	bool Pseudopotential::Load(const std::string& name)
	{
		Clear();
		std::ifstream file(name);
		if (!file) return false;

		// Read the local BLPS format. Only publish a complete, validated table.
		Pseudopotential table;
		std::string line;
		size_t lineNumber = 0;
		size_t count = 0;
		while (std::getline(file, line))
		{
			if (line.find_first_not_of(" \t\r") == std::string::npos) continue;
			++lineNumber;
			std::istringstream row(line);
			row.imbue(std::locale::classic());
			if (lineNumber == 2)
			{
				double atom, ion;
				if (!(row >> atom >> ion) || !std::isfinite(atom) || !std::isfinite(ion) ||
					ion <= 0 || ion > atom || atom > (std::numeric_limits<unsigned int>::max)() ||
					std::trunc(atom) != atom || std::trunc(ion) != ion)
					return false;
				table.Z = static_cast<unsigned int>(atom);
				table.Zion = static_cast<unsigned int>(ion);
			}
			else if (lineNumber == 3)
			{
				int code, exchange, lmax, local, points;
				if (!(row >> code >> exchange >> lmax >> local >> points) || points < 2)
					return false;
				count = static_cast<size_t>(points);
			}
			else if (lineNumber >= 8)
			{
				size_t index;
				double radius, value;
				if (!(row >> index >> radius >> value) || index != table.position.size() + 1 || index > count ||
					!std::isfinite(radius) || !std::isfinite(value) ||
					(table.position.empty() ? radius != 0. : radius <= table.position.back()))
					return false;
				table.position.push_back(radius);
				table.pseudopotential.push_back(value);
			}
		}

		if (file.bad() || count == 0 || table.position.size() != count) return false;
		table.maxRadius = table.position.back();
		table.ComputeSpline();
		for (double derivative : table.z)
			if (!std::isfinite(derivative)) return false;

		table.valid = true;
		*this = std::move(table);
		return true;
	}

	void Pseudopotential::ComputeSpline()
	{
		// Natural cubic spline. The endpoint second derivatives are zero.
		const size_t n = position.size();
		h.resize(n - 1);
		z.assign(n, 0.);
		for (size_t i = 0; i + 1 < n; ++i)
			h[i] = position[i + 1] - position[i];

		// Eliminate the subdiagonal, storing the right hand side in z.
		std::vector<double> diagonal(n);
		for (size_t i = 1; i + 1 < n; ++i)
		{
			diagonal[i] = 2. * (h[i - 1] + h[i]);
			z[i] = 6. * ((pseudopotential[i + 1] - pseudopotential[i]) / h[i]
				- (pseudopotential[i] - pseudopotential[i - 1]) / h[i - 1]);
			if (i > 1)
			{
				const double factor = h[i - 1] / diagonal[i - 1];
				diagonal[i] -= factor * h[i - 1];
				z[i] -= factor * z[i - 1];
			}
		}

		for (size_t i = n - 2; i > 0; --i)
			z[i] = (z[i] - h[i] * z[i + 1]) / diagonal[i];
	}

	double Pseudopotential::Interpolate(size_t i, double x) const
	{
		const double a = (position[i + 1] - x) / h[i];
		const double b = (x - position[i]) / h[i];
		return a * pseudopotential[i] + b * pseudopotential[i + 1]
			+ h[i] * h[i] / 6. * ((a * a - 1.) * a * z[i] + (b * b - 1.) * b * z[i + 1]);
	}

	size_t Pseudopotential::GetIndex(double x) const
	{
		const auto end = std::upper_bound(position.begin(), position.end(), x);
		return std::distance(position.begin(), end) - 1;
	}

	double Pseudopotential::Value(double x) const
	{
		if (!valid) throw std::logic_error("No pseudopotential has been loaded");
		if (!(x >= 0.) || !std::isfinite(x)) throw std::invalid_argument("Invalid pseudopotential radius");
		if (x > maxRadius) return -static_cast<double>(Zion) / x;
		if (x == maxRadius) return pseudopotential.back();
		return Interpolate(GetIndex(x), x);
	}

	void Pseudopotential::Clear()
	{
		*this = Pseudopotential();
	}

}
