#pragma once

#include <array>
#include <cstdint>
#include <filesystem>
#include <optional>
#include <vector>

namespace lbm::detail {

using Point = std::array<double, 3>;

struct SurfaceInput {
    std::filesystem::path file;
    double scale = 1;
    Point rotate{}, translate{};
};

// 坐标为变换后的网格坐标。BVH 同时用于最近面、内外判别和格链求交。
class TriangleSurface {
public:
    explicit TriangleSurface(const SurfaceInput& input);
    const Point& minimum() const { return nodes_.front().lo; }
    const Point& maximum() const { return nodes_.front().hi; }
    std::size_t size() const { return faces_.size(); }
    std::uint64_t signature() const { return signature_; }
    double signed_distance(const Point& p) const;
    std::optional<double> first_hit(const Point& p, const Point& delta) const;

private:
    struct Node {
        Point lo{}, hi{};
        std::size_t first = 0, end = 0, left = 0, right = 0;
    };
    struct Hits {
        int count = 0;
        bool ambiguous = false;
        double closest;
    };
    std::vector<std::array<Point,3>> faces_;
    std::vector<Node> nodes_;
    double eps_ = 0;
    std::uint64_t signature_ = 14695981039346656037ULL;
    std::size_t build(std::size_t first, std::size_t end);
    void nearest(std::size_t index, const Point& p, double& best) const;
    void intersect(std::size_t index, const Point& p, const Point& delta,
                   bool parity, Hits& hits) const;
};

} // namespace lbm::detail
