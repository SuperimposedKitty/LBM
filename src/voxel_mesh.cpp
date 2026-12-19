#include "voxel_mesh.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <stdexcept>

namespace lbm::detail {
namespace {
void require(bool ok, const char* why) {
    if (!ok) throw std::runtime_error(why);
}

Point centre(const FoamSnapshot& s, std::size_t id) {
    return {s.origin[0]+(id%s.nx)*s.spacing[0],
            s.origin[1]+(id/s.nx%s.ny)*s.spacing[1],
            s.origin[2]+(id/s.nx/s.ny)*s.spacing[2]};
}

struct Checksum {
    std::uint64_t hash;
    template<class T> void append(const T& value) {
        const auto bytes=reinterpret_cast<const unsigned char*>(&value);
        for (std::size_t i=0;i<sizeof(value);++i)
            hash=(hash^bytes[i])*1099511628211ULL;
    }
};

// 网格编号可能与 OpenFOAM 不同。缓存按格点序存储，仅在几何和映射完全匹配时复用。
std::uint64_t signature(const FoamSnapshot& s, const TriangleSurface& surface, int q) {
    Checksum key{surface.signature()};
    for (int n:{q,s.nx,s.ny,s.nz}) key.append(n);
    for (double x:s.origin) key.append(x);
    for (double x:s.spacing) key.append(x);
    for (const auto& cell:s.cells) key.append(cell.solid && !cell.obstacle);
    return key.hash;
}

std::uint64_t content_checksum(const FoamSnapshot& s,std::uint64_t key) {
    Checksum data{key};
    for (const auto& cell:s.cells) data.append(cell.wall_distance);
    for (const auto& link:s.wall_links) {
        data.append(link.cell);
        data.append(link.direction);
        data.append(link.fraction);
    }
    return data.hash;
}

void write_cache(const std::filesystem::path& file, const FoamSnapshot& s, std::uint64_t key) {
    std::ofstream out;
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out.open(file);
    out << "FoamFile\n{\n    version 2.0;\n    format ascii;\n    class dictionary;\n"
           "    object lbmVoxelMesh;\n}\n"
        << "revision 1;\nsignature " << key << ";\n"
        << "distance " << s.cells.size() << "\n(\n" << std::setprecision(17);
    for (const auto& cell:s.cells) out << cell.wall_distance << '\n';
    out << ");\nlinks " << s.wall_links.size() << "\n(\n";
    for (const auto& link:s.wall_links)
        out << '(' << link.cell << ' ' << link.direction << ' ' << link.fraction << ")\n";
    out << ");\nchecksum " << content_checksum(s,key) << ";\n";
    out.close();
}

void read_cache(const std::filesystem::path& file, FoamSnapshot& s, std::uint64_t key, int q) {
    std::ifstream in(file);
    constexpr auto error="Invalid lbmVoxelMesh; rerun lbm_voxelMesh";
    auto expect=[&](const char* expected) {
        std::string token;
        require(bool(in>>token) && token==expected,error);
    };
    for (auto token:{"FoamFile","{","version","2.0;","format","ascii;","class","dictionary;",
                     "object","lbmVoxelMesh;","}","revision","1;","signature"}) expect(token);
    std::uint64_t stored;
    require(bool(in>>stored) && stored==key,"Stale lbmVoxelMesh; rerun lbm_voxelMesh");
    expect(";"); expect("distance");
    std::size_t count;
    require(bool(in>>count) && count==s.cells.size(),error);
    expect("(");
    for (auto& cell:s.cells)
        require(bool(in>>cell.wall_distance) && std::isfinite(cell.wall_distance),error);
    expect(");"); expect("links");
    require(bool(in>>count) && count<=s.cells.size()*(q-1),error);
    expect("(");
    for (std::size_t i=0;i<count;++i) {
        char a,b;
        WallLink link{};
        require(bool(in>>a>>link.cell>>link.direction>>link.fraction>>b) &&
                a=='(' && b==')' && link.fraction>0 && link.fraction<=1,error);
        s.wall_links.push_back(link);
    }
    expect(");"); expect("checksum");
    require(bool(in>>stored) && stored==content_checksum(s,key),error);
    expect(";");
    in>>std::ws;
    require(in.eof(),error);
}

} // namespace

void report_surface(const TriangleSurface& surface) {
    const auto& a=surface.minimum();
    const auto& b=surface.maximum();
    std::cout << "Closed surface: triangles=" << surface.size()
              << " min=(" << a[0] << ' ' << a[1] << ' ' << a[2]
              << ") max=(" << b[0] << ' ' << b[1] << ' ' << b[2] << ")\n";
}

void map_surface(FoamCase& c, const TriangleSurface& surface, const std::filesystem::path& file,
                 bool regenerate, bool open) {
    auto& s=c.initial;
    require(!s.two_dimensional,"STL/OBJ import requires D3Q19 or D3Q27");
    const auto& l=lattice3d(c.single3d.lattice_model);
    const auto key=signature(s,surface,l.q);
    const bool cached=!regenerate && std::filesystem::exists(file);
    const auto end=centre(s,s.cells.size()-1);
    double resolution=1.e100;
    for (int d=0;d<3;++d) {
        const double pad=d==0 && open ? 0 : 1;
        require(surface.minimum()[d]>s.origin[d]+(pad-0.5)*s.spacing[d] &&
                surface.maximum()[d]<end[d]-(pad-0.5)*s.spacing[d],
                "Surface touches or leaves the mesh; adjust scale/translate or enlarge the domain");
        resolution=std::min(resolution,(surface.maximum()[d]-surface.minimum()[d])/s.spacing[d]);
    }
    if (resolution<6)
        std::cerr << "WARNING: surface spans only " << resolution << " cells on its shortest axis\n";
    if (cached) read_cache(file,s,key,l.q);
    std::size_t count=0;
    for (std::size_t id=0;id<s.cells.size();++id) {
        auto& cell=s.cells[id];
        if (!cached) cell.wall_distance=surface.signed_distance(centre(s,id));
        cell.wall_distance_known=true;
        if (cell.wall_distance<=0) {
            require(!cell.solid,"Imported obstacle overlaps another solid or a domain wall");
            cell.obstacle=cell.solid=true;
            cell.velocity={};
            ++count;
        }
    }
    require(count>0,"No voxel centres inside surface; refine the mesh or adjust the model scale");
    require(count<c.cell_order.size(),"No remaining fluid after voxelization");

    // 只为流体指向实体的方向求交；在薄层、尖角附近取从流体出发遇到的第一个交点。
    const auto stride=static_cast<std::ptrdiff_t>(s.nx)*s.ny;
    std::size_t used=0;
    for (std::size_t id=0;id<s.cells.size();++id) {
        // 外部 polyMesh 在 y/z 方向已补一层固壁；只有开放的 x 端可能越界。
        if (s.cells[id].solid || s.cells[id].wall_distance>(std::sqrt(3.)+1.e-7)*s.spacing[0]) continue;
        const auto p=centre(s,id);
        for (int q=1;q<l.q;++q) {
            const int x=static_cast<int>(id%s.nx)+l.cx[q];
            if (x<0 || x>=s.nx) continue;
            const auto offset=l.cx[q]+l.cy[q]*s.nx+l.cz[q]*stride;
            const auto& target=s.cells[static_cast<std::size_t>(static_cast<std::ptrdiff_t>(id)+offset)];
            if (!target.obstacle) continue;
            if (cached) {
                require(used<s.wall_links.size() && s.wall_links[used].cell==id &&
                        s.wall_links[used].direction==q,"Invalid cached wall link; rerun lbm_voxelMesh");
            } else {
                const Point delta{l.cx[q]*s.spacing[0],l.cy[q]*s.spacing[1],l.cz[q]*s.spacing[2]};
                const auto hit=surface.first_hit(p,delta);
                require(hit.has_value(),"Missing triangle intersection on fluid-solid link");
                s.wall_links.push_back({id,q,*hit});
            }
            ++used;
        }
    }
    require(used>0 && used==s.wall_links.size(),"Missing or extra surface links; rerun lbm_voxelMesh");
    std::cout << "Surface voxels=" << count << " links=" << used << " minSpanCells=" << resolution
              << (cached ? " cached\n" : " computed\n");
}

void save_voxels(const FoamCase& c, const TriangleSurface& surface, const std::filesystem::path& file) {
    const auto& s=c.initial;
    write_cache(file,s,signature(s,surface,lattice3d(c.single3d.lattice_model).q));
}

void report_mesh(const FoamCase& c) {
    const auto& s=c.initial;
    std::size_t fluid=0,inlets=0,outlets=0,obstacles=0;
    std::vector<bool> visited(s.cells.size());
    std::vector<std::size_t> queue;
    for (auto id:c.cell_order) {
        const auto& cell=s.cells[id];
        obstacles+=cell.solid;
        if (cell.solid) continue;
        ++fluid;
        inlets+=cell.boundary==1;
        outlets+=cell.boundary==2;
        if (cell.boundary==1) queue.push_back(id);
    }
    require(fluid>0,"No fluid cells");
    if (queue.empty()) {
        for (auto id:c.cell_order) if (!s.cells[id].solid) { queue.push_back(id); break; }
    }
    for (auto id:queue) visited[id]=true;
    auto visit=[&](std::size_t i) {
        if (!visited[i] && !s.cells[i].solid) {
            visited[i]=true;
            queue.push_back(i);
        }
    };
    const std::size_t plane=static_cast<std::size_t>(s.nx)*s.ny;
    std::size_t reached=0;
    for (std::size_t i=0;i<queue.size();++i) {
        const auto id=queue[i];
        reached+=s.cells[id].boundary==2;
        if (id%s.nx>0) visit(id-1);
        if (id%s.nx+1<static_cast<std::size_t>(s.nx)) visit(id+1);
        if ((id/s.nx)%s.ny>0) visit(id-s.nx);
        if ((id/s.nx)%s.ny+1<static_cast<std::size_t>(s.ny)) visit(id+s.nx);
        if (id>=plane) visit(id-plane);
        if (id+plane<s.cells.size()) visit(id+plane);
    }
    std::cout << "cells=" << c.cell_order.size() << " fluid=" << fluid << " solid=" << obstacles
              << " dx=" << s.spacing[0] << " inlet=" << inlets << " outlet=" << outlets
              << " reachable=" << queue.size() << '\n';
    require(reached==outlets,"Outlet cells disconnected from inlet (face connectivity)");
    if (queue.size()!=fluid) std::cerr << "WARNING: disconnected fluid components\n";
    if (!s.wall_links.empty()) {
        const auto& l=lattice3d(c.single3d.lattice_model);
        double lo=1,hi=0;
        std::size_t fallback=0;
        for (const auto& link:s.wall_links) {
            lo=std::min(lo,link.fraction);
            hi=std::max(hi,link.fraction);
            if (link.fraction>=0.5) continue;
            const auto id=link.cell;
            const int q=link.direction, x=static_cast<int>(id%s.nx)-l.cx[q];
            const auto offset=l.cx[q]+l.cy[q]*s.nx+l.cz[q]*s.nx*s.ny;
            const auto behind=static_cast<std::ptrdiff_t>(id)-offset;
            if (x<0 || x>=s.nx || s.cells[static_cast<std::size_t>(behind)].solid) ++fallback;
        }
        std::cout << "wallLinks=" << s.wall_links.size() << " fraction=[" << lo << ',' << hi
                  << "] predictedBflFallbacks=" << fallback << '\n';
    }
}

} // namespace lbm::detail
