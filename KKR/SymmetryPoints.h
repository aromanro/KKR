#pragma once

#include "Vector3D.h"

#include <string>
#include <vector>

#include <unordered_map>

namespace KKR
{

	class SymmetryPoint
	{
	public:
		SymmetryPoint() = default;
		SymmetryPoint(const std::string& Name, const Vector3D<double> pos) : name(Name), position(pos) {}

		SymmetryPoint(const SymmetryPoint& sym)
			: name(sym.name), position(sym.position)
		{
		}

		SymmetryPoint& operator=(const SymmetryPoint& sym)
		{
			name = sym.name;
			position = sym.position;

			return *this;
		}

		std::string name;
		Vector3D<double> position;
	};


	class SymmetryPoints
	{
	public:
		SymmetryPoints();

		// Include both endpoints. Return one zero-based index per segment start.
		// The chart places the last label at nrPoints - 1. Invalid paths yield empty outputs.
		std::vector<Vector3D<double>> GeneratePoints(const std::vector<std::string>& path, unsigned int nrPoints, std::vector<unsigned int>& symmetryPointsPositions);

	private:
		std::unordered_map<std::string, SymmetryPoint> symmetryPoints;
	};

}