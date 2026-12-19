#pragma once

#include "lbm/foam_case.hpp"
#include "triangle_surface.hpp"

namespace lbm::detail {

void report_surface(const TriangleSurface& surface);
void map_surface(FoamCase& c, const TriangleSurface& surface, const std::filesystem::path& cache,
                 bool regenerate, bool open);
void save_voxels(const FoamCase& c, const TriangleSurface& surface, const std::filesystem::path& file);
void report_mesh(const FoamCase& c);

} // namespace lbm::detail
