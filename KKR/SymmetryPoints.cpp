#include "SymmetryPoints.h"

#include <algorithm>
#include <cmath>

namespace KKR
{

	SymmetryPoints::SymmetryPoints()
	{
		symmetryPoints["L"] = SymmetryPoint("L", Vector3D<double>(0.5, 0.5, 0.5));
		symmetryPoints["G"] = SymmetryPoint("G", Vector3D<double>(0., 0., 0.));
		symmetryPoints["X"] = SymmetryPoint("X", Vector3D<double>(1., 0., 0.));
		symmetryPoints["W"] = SymmetryPoint("W", Vector3D<double>(1., 0.5, 0.));
		symmetryPoints["K"] = SymmetryPoint("K", Vector3D<double>(0.75, 0.75, 0.));
		symmetryPoints["U"] = SymmetryPoint("U", Vector3D<double>(1., 0.25, 0.25));
	}

	std::vector<Vector3D<double>> SymmetryPoints::GeneratePoints(const std::vector<std::string>& path, unsigned int nrPoints, std::vector<unsigned int>& symmetryPointsPositions)
	{
		symmetryPointsPositions.clear();
		if (path.size() < 2 || nrPoints < path.size()) return {};

		struct Vertex
		{
			Vector3D<double> position;
			double distance;
		};
		std::vector<Vertex> vertices;
		vertices.reserve(path.size());
		double length = 0.;
		for (const auto& label : path)
		{
			const auto point = symmetryPoints.find(label);
			if (point == symmetryPoints.end()) return {};

			const auto& position = point->second.position;
			if (!vertices.empty())
			{
				if (position == vertices.back().position) return {};
				length += (position - vertices.back().position).Length();
			}
			vertices.push_back({position, length});
		}

		std::vector<Vector3D<double>> result;
		result.reserve(nrPoints);
		symmetryPointsPositions.reserve(path.size() - 1);

		// Round cumulative distances so the whole path spans exactly nrPoints - 1
		// intervals. Keep at least one interval for each remaining segment.
		for (std::size_t i = 1; i < vertices.size(); ++i)
		{
			const auto first = static_cast<unsigned int>(result.size());
			symmetryPointsPositions.push_back(first);
			const auto target = static_cast<unsigned int>(std::round(vertices[i].distance / length * (nrPoints - 1)));
			const auto latest = nrPoints - static_cast<unsigned int>(vertices.size() - i);
			const auto intervals = std::clamp(target, first + 1, latest) - first;

			// Each segment includes its start. The next segment supplies the shared endpoint.
			const auto& start = vertices[i - 1].position;
			const auto step = (vertices[i].position - start) / intervals;
			for (unsigned int j = 0; j < intervals; ++j)
				result.push_back(start + step * j);
		}
		result.push_back(vertices.back().position);
		return result;
	}

}