#include "triangle_surface.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>

namespace lbm::detail {
namespace {

using Triangle = std::array<Point,3>;
using Faces = std::vector<Triangle>;

void require(bool ok, const std::string& why) {
    if (!ok) throw std::runtime_error(why);
}

Point sub(const Point& a, const Point& b) {
    return {a[0]-b[0], a[1]-b[1], a[2]-b[2]};
}
double dot(const Point& a, const Point& b) {
    return a[0]*b[0] + a[1]*b[1] + a[2]*b[2];
}
Point cross(const Point& a, const Point& b) {
    return {a[1]*b[2]-a[2]*b[1], a[2]*b[0]-a[0]*b[2], a[0]*b[1]-a[1]*b[0]};
}
double norm2(const Point& a) { return dot(a,a); }

Point read_point(std::istream& in) {
    Point p{};
    require(bool(in >> p[0] >> p[1] >> p[2]), "Expected three surface coordinates");
    return p;
}

void read_obj(std::istream& in, Faces& faces) {
    std::vector<Point> points;
    std::string line;
    while (std::getline(in,line)) {
        std::istringstream row(line.substr(0,line.find('#')));
        std::string tag;
        if (!(row >> tag)) continue;
        if (tag == "v") {
            points.push_back(read_point(row));
        } else if (tag == "f") {
            std::vector<Point> polygon;
            std::string item;
            while (row >> item) {
                const auto vertex = item.substr(0,item.find('/'));
                std::size_t used = 0;
                auto index = std::stoll(vertex,&used);
                require(used == vertex.size() && index != 0, "Invalid OBJ face index");
                if (index < 0) index += static_cast<long long>(points.size())+1;
                require(index > 0 && static_cast<std::size_t>(index) <= points.size(),
                        "OBJ vertex index out of range");
                polygon.push_back(points[static_cast<std::size_t>(index-1)]);
            }
            const auto n = polygon.size();
            require(n >= 3, "OBJ face has fewer than three vertices");
            if (n > 3) {
                // 仅对平面凸多边形作扇形剖分，避免凹面越界或折面被静默改变。
                const Point normal = cross(sub(polygon[1],polygon[0]),sub(polygon[2],polygon[0]));
                for (std::size_t i = 0; i < n; ++i) {
                    auto a = sub(polygon[(i+1)%n],polygon[i]);
                    auto b = sub(polygon[(i+2)%n],polygon[(i+1)%n]);
                    require(dot(normal,cross(a,b)) > 0 &&
                            std::abs(dot(normal,a)) <= 1.e-7*std::sqrt(norm2(a)*norm2(normal)),
                            "Triangulate non-convex or non-planar OBJ faces before import");
                }
            }
            for (std::size_t i=2; i<n; ++i)
                faces.push_back({polygon[0],polygon[i-1],polygon[i]});
        } else {
            require(tag=="vn" || tag=="vt" || tag=="s" || tag=="o" || tag=="g" ||
                    tag=="mtllib" || tag=="usemtl", "Unsupported OBJ entry: " + tag);
        }
    }
}

std::uint32_t little_word(std::istream& in) {
    unsigned char b[4];
    require(bool(in.read(reinterpret_cast<char*>(b),4)), "Truncated binary STL");
    return b[0] | (b[1]<<8) | (b[2]<<16) | (std::uint32_t(b[3])<<24);
}

void read_stl(std::istream& in, std::uintmax_t bytes, Faces& faces) {
    // 某些二进制文件的头也以 solid 开头，优先按面数与记录长度识别。
    if (bytes >= 84) {
        in.seekg(80);
        const auto count = little_word(in);
        if (bytes == 84 + 50ULL*count) {
            static_assert(sizeof(float)==4 && std::numeric_limits<float>::is_iec559);
            for (std::uint32_t i = 0; i < count; ++i) {
                in.ignore(12);
                Triangle t;
                for (auto& p : t) for (double& x : p) {
                    const auto bits = little_word(in);
                    float v;
                    std::memcpy(&v,&bits,sizeof(v));
                    x = v;
                }
                faces.push_back(t);
                in.ignore(2);
            }
            return;
        }
        in.seekg(0);
    }
    std::string token;
    auto expect = [&](const char* name) {
        require(bool(in >> token) && token==name, std::string("Invalid STL; expected ")+name);
    };
    expect("solid");
    std::getline(in,token);
    while (in >> token) {
        if (token=="endsolid") {
            std::getline(in,token);
            if (!(in >> token)) return;
            require(token=="solid","Unexpected data after STL endsolid");
            std::getline(in,token);
            continue;
        }
        require(token=="facet","Expected STL facet");
        expect("normal");
        read_point(in);
        expect("outer"); expect("loop");
        Triangle t;
        for (auto& p : t) { expect("vertex"); p=read_point(in); }
        expect("endloop"); expect("endfacet");
        faces.push_back(t);
    }
    throw std::runtime_error("Missing STL endsolid");
}

void transform_and_validate(Faces& faces, const SurfaceInput& input) {
    require(!faces.empty(), "No surface triangles");
    require(input.scale>0 && std::isfinite(input.scale), "Surface scale must be positive");
    Point cs{},sn{};
    for (int k=0; k<3; ++k) {
        const double angle = input.rotate[k]*(3.14159265358979323846/180);
        cs[k]=std::cos(angle);
        sn[k]=std::sin(angle);
    }
    // STL 没有共享顶点索引。仅焊接坐标完全一致的顶点，不自动填缝。
    std::map<Point,std::size_t> vertices;
    struct Edge { int count=0, balance=0; };
    std::map<std::pair<std::size_t,std::size_t>, Edge> edges;
    std::set<std::array<std::size_t,3>> seen;
    for (auto& face : faces) {
        std::array<std::size_t,3> ids{};
        for (int i=0; i<3; ++i) {
            auto& p=face[i];
            for (int k=0; k<3; ++k) {
                const int a=(k+1)%3, b=(k+2)%3;
                const double x=p[a], y=p[b];
                p[a]=cs[k]*x-sn[k]*y;
                p[b]=sn[k]*x+cs[k]*y;
            }
            for (int k=0; k<3; ++k) {
                p[k]=p[k]*input.scale+input.translate[k];
                require(std::isfinite(p[k]),"Non-finite surface vertex");
            }
            ids[i]=vertices.emplace(p,vertices.size()).first->second;
        }
        const auto a=sub(face[1],face[0]), b=sub(face[2],face[0]);
        require(norm2(cross(a,b)) > 1.e-24*norm2(a)*norm2(b), "Degenerate triangle");
        for (int i=0; i<3; ++i) {
            const auto u=ids[i], v=ids[(i+1)%3];
            auto& edge=edges[std::minmax(u,v)];
            ++edge.count;
            edge.balance+=u<v ? 1 : -1;
        }
        std::sort(ids.begin(),ids.end());
        require(seen.insert(ids).second,"Duplicate triangle");
    }
    std::size_t open=0, nonmanifold=0, flipped=0;
    for (const auto& entry : edges) {
        const auto& e=entry.second;
        open+=e.count==1;
        nonmanifold+=e.count>2;
        flipped+=e.count==2 && e.balance!=0;
    }
    require(!open && !nonmanifold && !flipped,
            "Invalid surface: openEdges="+std::to_string(open)+" nonManifoldEdges="+
            std::to_string(nonmanifold)+" inconsistentEdges="+std::to_string(flipped));
}

double triangle_distance2(const Triangle& t,const Point& p) {
    const Point n=cross(sub(t[1],t[0]),sub(t[2],t[0]));
    double best=std::numeric_limits<double>::infinity();
    bool inside=true;
    for (int i=0;i<3;++i) {
        const auto edge=sub(t[(i+1)%3],t[i]), v=sub(p,t[i]);
        if (dot(cross(edge,v),n)<0) inside=false;
        const double u=std::clamp(dot(v,edge)/norm2(edge),0.,1.);
        Point d{};
        for (int k=0;k<3;++k) d[k]=v[k]-u*edge[k];
        best=std::min(best,norm2(d));
    }
    const double projection=dot(n,sub(p,t[0]));
    return inside ? projection*projection/norm2(n) : best;
}

double box_distance2(const Point& p,const Point& lo,const Point& hi) {
    double d2=0;
    for (int k=0;k<3;++k) {
        const double d=p[k]-std::clamp(p[k],lo[k],hi[k]);
        d2+=d*d;
    }
    return d2;
}
} // namespace

TriangleSurface::TriangleSurface(const SurfaceInput& input) {
    std::ifstream in(input.file,std::ios::binary);
    require(bool(in),"Cannot open surface: "+input.file.string());
    std::string extension=input.file.extension().string();
    for (auto& ch : extension) ch=static_cast<char>(std::tolower(static_cast<unsigned char>(ch)));
    if (extension==".obj") read_obj(in,faces_);
    else if (extension==".stl") read_stl(in,std::filesystem::file_size(input.file),faces_);
    else throw std::runtime_error("Expected a .stl or .obj surface");
    transform_and_validate(faces_,input);
    // 预处理缓存必须绑定实际变换后的顶点，不能只看文件名或时间戳。
    for (const auto& face:faces_) for (const auto& p:face) for (const double& x:p) {
        const auto bytes=reinterpret_cast<const unsigned char*>(&x);
        for (std::size_t j=0;j<sizeof(x);++j)
            signature_=(signature_^bytes[j])*1099511628211ULL;
    }
    build(0,faces_.size());
    const Point span=sub(maximum(),minimum());
    eps_=1.e-11*std::sqrt(norm2(span));
    require(std::isfinite(eps_) && *std::min_element(span.begin(),span.end())>eps_,
            "Invalid or flat surface bounds");
}

std::size_t TriangleSurface::build(std::size_t first,std::size_t end) {
    Node node;
    node.lo=node.hi=faces_[first][0];
    node.first=first;
    node.end=end;
    for (auto i=first;i<end;++i) for (const auto& p:faces_[i]) {
        for (int k=0;k<3;++k) {
            node.lo[k]=std::min(node.lo[k],p[k]);
            node.hi[k]=std::max(node.hi[k],p[k]);
        }
    }
    const auto index=nodes_.size();
    nodes_.push_back(node);
    if (end-first>8) {
        const Point span=sub(node.hi,node.lo);
        const auto k=std::max_element(span.begin(),span.end())-span.begin();
        const auto mid=first+(end-first)/2;
        std::nth_element(faces_.begin()+first,faces_.begin()+mid,faces_.begin()+end,
            [k](const Triangle& a,const Triangle& b) {
                return a[0][k]+a[1][k]+a[2][k] < b[0][k]+b[1][k]+b[2][k];
            });
        // 子树递归可能让 nodes_ 重新分配，返回后再按下标赋值。
        const auto left=build(first,mid), right=build(mid,end);
        nodes_[index].left=left;
        nodes_[index].right=right;
    }
    return index;
}

void TriangleSurface::nearest(std::size_t index,const Point& p,double& best) const {
    const auto& node=nodes_[index];
    if (!node.left) {
        for (auto i=node.first;i<node.end;++i)
            best=std::min(best,triangle_distance2(faces_[i],p));
        return;
    }
    auto a=node.left,b=node.right;
    double da=box_distance2(p,nodes_[a].lo,nodes_[a].hi);
    double db=box_distance2(p,nodes_[b].lo,nodes_[b].hi);
    if (da>db) { std::swap(a,b); std::swap(da,db); }
    if (da<best) nearest(a,p,best);
    if (db<best) nearest(b,p,best);
}

void TriangleSurface::intersect(std::size_t index,const Point& p,const Point& delta,
                                bool parity,Hits& hits) const {
    const auto& node=nodes_[index];
    double near_t=0, far_t=hits.closest;
    for (int k=0;k<3;++k) {
        const double lo=node.lo[k]-eps_-p[k], hi=node.hi[k]+eps_-p[k];
        if (delta[k]==0) {
            if (lo>0 || hi<0) return;
        } else {
            double a=lo/delta[k],b=hi/delta[k];
            if (a>b) std::swap(a,b);
            near_t=std::max(near_t,a);
            far_t=std::min(far_t,b);
            if (near_t>far_t) return;
        }
    }
    if (node.left) {
        intersect(node.left,p,delta,parity,hits);
        intersect(node.right,p,delta,parity,hits);
        return;
    }
    // 双面射线求交。内外判别若命中共边或顶点，整条射线换方向重试，不能按面重复计数。
    constexpr double tol=1.e-11;
    for (auto i=node.first;i<node.end;++i) {
        const auto& t=faces_[i];
        const auto a=sub(t[1],t[0]), b=sub(t[2],t[0]), v=sub(p,t[0]);
        const auto h=cross(delta,b);
        const double det=dot(a,h);
        if (std::abs(det)<=1.e-14*std::sqrt(norm2(a)*norm2(h))) continue;
        const double u=dot(v,h)/det;
        if (u < -tol || u > 1+tol) continue;
        const auto g=cross(v,a);
        const double w=dot(delta,g)/det;
        if (w < -tol || u+w > 1+tol) continue;
        const double d=dot(b,g)/det;
        if (d<=0 || d>hits.closest) continue;
        if (parity) {
            if (std::min({u,w,1-u-w})<=tol) hits.ambiguous=true;
        } else hits.closest=d;
        ++hits.count;
    }
}

double TriangleSurface::signed_distance(const Point& p) const {
    double best=std::numeric_limits<double>::infinity();
    nearest(0,p,best);
    const double distance=std::sqrt(best);
    require(std::isfinite(distance),"Non-finite surface distance");
    if (distance<=eps_) return 0;
    if (box_distance2(p,minimum(),maximum())>0) return distance;
    for (const Point& ray : {Point{1,.328197,.732891}, Point{.439651,1,-.572891},
                             Point{-.287569,.752497,1}, Point{1,-.852439,.277237}}) {
        Hits hits{0,false,std::numeric_limits<double>::infinity()};
        intersect(0,p,ray,true,hits);
        if (!hits.ambiguous) return hits.count%2 ? -distance : distance;
    }
    throw std::runtime_error("Ambiguous surface parity; check mesh intersections");
}

std::optional<double> TriangleSurface::first_hit(const Point& p,const Point& delta) const {
    Hits hits{0,false,1+1.e-10};
    intersect(0,p,delta,false,hits);
    if (!hits.count) return std::nullopt;
    return std::min(hits.closest,1.);
}

} // namespace lbm::detail
