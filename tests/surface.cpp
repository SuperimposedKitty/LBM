#include "lbm/foam_case.hpp"
#include "triangle_surface.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <iterator>
#include <stdexcept>

namespace {
namespace fs=std::filesystem;
using namespace lbm;
using detail::TriangleSurface;

void check(bool ok,const char* message) {
    if (!ok) throw std::runtime_error(message);
}
template<class F> void rejects(F f) {
    try { f(); } catch (const std::exception&) { return; }
    throw std::runtime_error("Invalid surface or voxel mesh was accepted");
}
void write(const fs::path& path,const std::string& data) {
    std::ofstream out(path,std::ios::binary);
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out << data;
}
std::string read(const fs::path& path) {
    std::ifstream in(path);
    check(bool(in),"Missing fixture");
    return {std::istreambuf_iterator<char>(in),{}};
}
std::string replace(std::string s,const std::string& from,const std::string& to) {
    const auto i=s.find(from);
    check(i!=std::string::npos,"Missing test token");
    s.replace(i,from.size(),to);
    return s;
}

const std::string cube=R"(v 0 0 0
v 1 0 0
v 1 1 0
v 0 1 0
v 0 0 1
v 1 0 1
v 1 1 1
v 0 1 1
f 1 4 3 2
f 5/1 6/1 7/1 8/1
f 1 2 6 5
f 2 3 7 6
f 3 4 8 7
f -5 -8 -4 -1
)";

void formats(const fs::path& root) {
    const auto obj=root/"box.obj";
    write(obj,cube);
    const TriangleSurface box({obj,2,{0,0,90},{3,1,1}});
    check(box.size()==12 && std::abs(box.signed_distance({2,2,2})+1)<1.e-12,"Bad rotation or parity");
    check(std::abs(box.signed_distance({4,4,4})-std::sqrt(3.))<1.e-12,"Nearest corner");
    check(box.signed_distance({1,2,2})==0,"Point on triangle");
    const auto hit=box.first_hit({0,2,2},{4,0,0});
    check(hit && std::abs(*hit-0.25)<1.e-12,"Missed first hit at shared edge");
    check(!box.first_hit({0,2,2},{0.5,0,0}),"Accepted hit outside link");
    for (auto bad:{cube+"f 1 2 3\n",cube+"f 1 2 2\n",cube+"f 1 4 3\n",
                   replace(cube,"f 1 4 3 2",""),replace(cube,"f 1 4 3 2","f 2 3 4 1"),
                   replace(cube,"-5","0"),replace(cube,"-5","-9")}) {
        write(obj,bad);
        rejects([&]{ check_surface_file(obj); });
    }

    // 同一四面体分别用文本和二进制表示，二进制头刻意以 solid 起始。
    const auto file=root/"tetra.stl";
    const int vertices[4][3]={{0,0,0},{1,0,0},{0,1,0},{0,0,1}};
    const int indices[4][3]={{0,2,1},{0,1,3},{0,3,2},{1,2,3}};
    std::string ascii="solid tetra\n",binary="solid binary";
    binary.resize(80,0);
    binary.append("\4\0\0\0",4);
    for (const auto& face:indices) {
        ascii+="facet normal 0 0 0\nouter loop\n";
        binary.append(12,0);
        for (int i:face) {
            ascii+="vertex";
            for (int x:vertices[i]) {
                ascii+=" "+std::to_string(x);
                binary.append(x?"\0\0\x80\x3f":"\0\0\0\0",4);
            }
            ascii+="\n";
        }
        ascii+="endloop\nendfacet\n";
        binary.append(2,0);
    }
    ascii+="endsolid tetra\n";
    for (const auto& data:{ascii,binary}) {
        write(file,data);
        TriangleSurface tetra({file});
        check(tetra.size()==4 && std::abs(tetra.signed_distance({.1,.1,.1})+.1)<1.e-12,
              "Tetrahedron interior");
        check(std::abs(tetra.signed_distance({1,1,1})-2/std::sqrt(3.))<1.e-12,"Tetrahedron exterior");
    }
    write(file,binary.substr(0,binary.size()-1));
    rejects([&]{ check_surface_file(file); });
}

void integration(const fs::path& root) {
    auto path=root/"body";
    const auto source=fs::path(LBM_CASES_DIR)/"hull3d";
    fs::create_directories(path/"constant"/"triSurface");
    for (auto folder:{"0","system"})
        fs::copy(source/folder,path/folder,fs::copy_options::recursive);
    const auto file=path/"constant"/"triSurface"/"box.obj";
    write(file,cube);
    const auto geometry=path/"constant"/"lbmGeometry";
    const auto surface=std::string("FoamFile { format ascii; }\nsolids ( surface { file box.obj; "
                                    "scale 4; translate (6.8 3.8 3.8); } );\n");
    write(geometry,surface);
    const auto mesh=path/"system"/"blockMeshDict";
    auto grid=read(mesh);
    // 保持网格单元为单位正方体，缩小测试域。
    while (grid.find("64 ")!=std::string::npos) grid=replace(grid,"64 ","18 ");
    while (grid.find("24")!=std::string::npos) grid=replace(grid,"24","12");
    write(mesh,grid);
    block_mesh_case(path);
    check_surface_case(path);
    const auto options=path/"system"/"lbmDict";
    const auto config=read(options);
    const auto original=read(path/"0"/"U");
    const auto cache=path/"constant"/"polyMesh"/"lbmVoxelMesh";
    for (const auto lattice:{Lattice3DModel::D3Q19,Lattice3DModel::D3Q27}) {
        if (lattice==Lattice3DModel::D3Q27) {
            write(options,replace(config,"D3Q19","D3Q27"));
            rejects([&]{read_foam_case(path);});
        } else {
            const auto direct=read_foam_case(path);
            check(!direct.initial.wall_links.empty() && !fs::exists(cache),"Unexpected automatic cache");
        }
        const auto before=read(path/"0"/"U");
        voxel_mesh_case(path);
        check(read(path/"0"/"U")==before,"voxelMesh modified U");
        if (lattice==Lattice3DModel::D3Q19) {
            check(before==original,"Unexpected template change");
            set_fields_case(path);
        }
        check_mesh_case(path);
        const auto c=read_foam_case(path);
        const auto& s=c.initial;
        check(std::count_if(s.cells.begin(),s.cells.end(),[](const auto& cell){return cell.obstacle;})==64,
              "Voxel count mismatch");
        check(c.single3d.lattice_model==lattice,"Wrong lattice");
        const auto& l=lattice3d(lattice);
        // 从 (6.5,3.5,5.5) 沿对角线进入棱边。真实交点在 0.3 而非 SDF 线性插值值。
        const std::size_t start=(6*s.ny+4)*s.nx+6;
        bool found=false;
        for (const auto& link:s.wall_links) {
            if (link.cell!=start || l.cx[link.direction]!=1 || l.cy[link.direction]!=1 ||
                l.cz[link.direction]!=0) continue;
            found=true;
            check(std::abs(link.fraction-.3)<1.e-12,"Wrong edge hit fraction");
            check(std::abs(s.cells[start].wall_distance-std::sqrt(.18))<1.e-12,"Wrong distance");
        }
        check(found,"No diagonal wall link");
        Solver3D solver(s.nx,s.ny,s.nz,c.single3d);
        solver.initialize_fields(s);
        for (int t=0;t<35;++t) solver.step_masked_flow(c.inlet_velocity);
        const auto d=solver.diagnostics();
        check(d.boundary.surface_links==s.wall_links.size() && d.boundary.interpolation_fallbacks==0 &&
              d.max_speed>0 && d.max_speed<.1 && std::abs(d.boundary.obstacle_force[0])>1.e-6,
              "Imported links did not drive the solver");
        auto halfway=c.single3d;
        halfway.flow.interpolated_walls=false;
        Solver3D compare(s.nx,s.ny,s.nz,halfway);
        compare.initialize_fields(s);
        for (int t=0;t<35;++t) compare.step_masked_flow(c.inlet_velocity);
        check(compare.boundary_diagnostics().surface_links==0 &&
              std::abs(compare.grid().ux[start]-solver.grid().ux[start])>1.e-7,"BFL ignored");
    }
    const auto cached=read(cache);
    write(geometry,replace(surface,"6.8","7.1"));
    rejects([&]{ read_foam_case(path); });
    write(geometry,replace(surface,"6.8","16.8"));
    rejects([&]{ voxel_mesh_case(path); });
    write(geometry,replace(surface,"scale 4","scale 0.05"));
    rejects([&]{ voxel_mesh_case(path); });
    check(cached==read(cache),"Bad surface overwrote cache");
    write(geometry,surface);
    const auto first_distance=cached.find("\n(\n")+3;
    auto corrupt=cached;
    corrupt[first_distance]=corrupt[first_distance]=='1'?'2':'1';
    write(cache,corrupt);
    rejects([&]{ read_foam_case(path); });
    write(cache,cached.substr(0,cached.size()/2));
    rejects([&]{ check_mesh_case(path); });
}
} // namespace

int main() {
    try {
        auto root=fs::current_path()/"surface_tests";
        int run=0;
        while (fs::exists(root/std::to_string(run))) ++run;
        root/=std::to_string(run);
        fs::create_directories(root);
        formats(root);
        integration(root);
        std::cout << "Surface import and voxel tests passed\n";
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
