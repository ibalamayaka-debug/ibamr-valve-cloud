// 3D Cardiac Valve Opening/Closing & Intracardiac Large-Deformation FSI
// Built on genuine IBAMR 3D (IBFEMethod + libMesh + INSStaggeredHierarchyIntegrator + SAMRAI AMR)

#include <SAMRAI_config.h>
#include <petscsys.h>

#include <BergerRigoutsos.h>
#include <CartesianGridGeometry.h>
#include <CartesianPatchGeometry.h>
#include <CellData.h>
#include <CellVariable.h>
#include <LoadBalancer.h>
#include <PatchHierarchy.h>
#include <SideData.h>
#include <SideIndex.h>
#include <SideVariable.h>
#include <StandardTagAndInitialize.h>

#include <libmesh/boundary_info.h>
#include <libmesh/elem.h>
#include <libmesh/equation_systems.h>
#include <libmesh/mesh.h>
#include <libmesh/node.h>
#include <libmesh/numeric_vector.h>
#include <libmesh/petsc_vector.h>
#include <libmesh/replicated_mesh.h>

#include <ibamr/IBExplicitHierarchyIntegrator.h>
#include <ibamr/IBFEMethod.h>
#include <ibamr/INSStaggeredHierarchyIntegrator.h>
#include <ibamr/SpongeLayerForceFunction.h>
#include <ibamr/StaggeredStokesOpenBoundaryStabilizer.h>

#include <ibtk/AppInitializer.h>
#include <ibtk/IBTKInit.h>
#include <ibtk/IBTK_MPI.h>
#include <ibtk/libmesh_utilities.h>
#include <ibtk/muParserCartGridFunction.h>
#include <ibtk/muParserRobinBcCoefs.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include <ibamr/app_namespaces.h>

namespace CardiacModel
{
enum AnatomyMode
{
    AORTIC_TRICUSPID = 0,
    MITRAL_BILEAFLET = 1,
    LV_CHAMBER = 2,
    BICUSPID_AORTIC = 3,
    TAVR_BIOPROSTHETIC = 4,
    MECHANICAL_BILEAFLET = 5,
    PULMONARY_TRICUSPID = 6,
    TRICUSPID_VALVE = 7,
    VENOUS_BILEAFLET = 8,
    QUADRICUSPID_AORTIC = 9,
    MARFAN_ROOT_ANEURYSM = 10,
    UNICUSPID_AORTIC = 11,
    MITRAL_ANNULOPLASTY_RING = 12,
    AORTIC_ROOT_DAVID = 13,
    EBSTEIN_TRICUSPID = 14,
    MITRACLIP_DOUBLE_ORIFICE = 15,
    OZAKI_NEOCUSPID = 16,
    ROSS_AUTOGRAFT = 17,
    TRANSCATHETER_TMVR = 18,
    VALVE_IN_VALVE_TAVR = 19,
    MELODY_TPVR = 20
};

struct SimConfig
{
    AnatomyMode mode = AORTIC_TRICUSPID;
    double D = 2.4;             // vessel / annulus diameter [cm]
    double H = 3.6;             // domain height/width Y,Z [cm]
    double L_x = 6.24;          // domain length X [cm]
    double x_valve = 2.1;       // axial annulus coordinate [cm]
    double leaflet_len = 1.45;  // leaflet free length [cm]
    double leaflet_thick = 0.14;// leaflet FE thickness [cm]
    double c1_leaf = 3.2e4;     // Neo-Hookean matrix parameter [dyne/cm^2]
    double k1_fiber = 1.8e4;    // Holzapfel collagen fiber stiffness [dyne/cm^2]
    double k2_fiber = 2.5;      // Exponential fiber stiffening [-]
    double beta_leaf = 8.0e4;   // Bulk penalty modulus [dyne/cm^2]
    double kappa_wall = 2.0e6;  // Wall tether penalty [dyne/cm^4]
    double kappa_hinge = 3.5e6; // Annulus hinge penalty [dyne/cm^4]
    double chord_kappa = 8.0e4; // Mitral chordae penalty
    double wall_c1 = 6.0e4;     // Compliant chamber wall modulus
    double active_amp = 0.22;   // LV chamber fractional radial contraction
    double t_cycle = 0.28;      // Cycle duration [s]
    double p_drv_peak = 8.0e4;  // Peak driving pressure [dyne/cm^2]
};

static SimConfig g_cfg;

// Surface representation extracted once for fast binary export per frame
struct SurfaceMap
{
    std::vector<uint32_t> node_ids; // local index -> libMesh node id()
    std::vector<int32_t> tris;      // triangulated surface connectivity (3 per tri)
    std::vector<uint8_t> part_tags; // per-node tag (0=wall/annulus, 1..3=leaflet idx)
};

inline void ensure_pos_hex8(const std::vector<libMesh::Point>& pts, std::array<unsigned int, 8>& conn)
{
    const libMesh::Point& p0 = pts[conn[0]];
    const libMesh::Point e1 = pts[conn[1]] - p0;
    const libMesh::Point e2 = pts[conn[3]] - p0;
    const libMesh::Point e3 = pts[conn[4]] - p0;
    const double vol = e1.cross(e2) * e3;
    if (vol < 0.0)
    {
        std::swap(conn[1], conn[3]);
        std::swap(conn[5], conn[7]);
    }
}

inline double chamber_radius_at(const double x, const double theta)
{
    const double R = 0.5 * g_cfg.D;
    if (g_cfg.mode == AORTIC_TRICUSPID)
    {
        // Sinus of Valsalva 3-lobed bulge centered just downstream of annulus
        const double x_sin = g_cfg.x_valve + 0.36 * g_cfg.D;
        const double w_sin = 0.42 * g_cfg.D;
        const double env = std::exp(-std::pow((x - x_sin) / w_sin, 2.0));
        const double s3 = std::sin(1.5 * theta);
        return R * (1.0 + 0.24 * s3 * s3 * env);
    }
    else if (g_cfg.mode == BICUSPID_AORTIC)
    {
        // BAV: 2-lobed asymmetric sinus + post-stenotic eccentric ascending aortic dilation (aortopathy!)
        const double x_sin = g_cfg.x_valve + 0.34 * g_cfg.D;
        const double w_sin = 0.40 * g_cfg.D;
        const double env_sin = std::exp(-std::pow((x - x_sin) / w_sin, 2.0));
        const double s2 = std::sin(theta);
        const double x_asc = g_cfg.x_valve + 1.02 * g_cfg.D;
        const double w_asc = 0.55 * g_cfg.D;
        const double env_asc = std::exp(-std::pow((x - x_asc) / w_asc, 2.0));
        const double ecc = 0.5 * (1.0 + std::cos(theta - 0.85)); // eccentric convex ascending bulge
        return R * (1.0 + 0.22 * s2 * s2 * env_sin + (0.14 + 0.18 * ecc) * env_asc);
    }
    else if (g_cfg.mode == TAVR_BIOPROSTHETIC)
    {
        // TAVR: deep native 3-lobed Valsalva neo-sinus pocket outside supra-annular bioprosthetic frame
        const double x_sin = g_cfg.x_valve + 0.44 * g_cfg.D;
        const double w_sin = 0.46 * g_cfg.D;
        const double env = std::exp(-std::pow((x - x_sin) / w_sin, 2.0));
        const double s3 = std::sin(1.5 * theta);
        return R * (1.0 + 0.34 * s3 * s3 * env);
    }
    else if (g_cfg.mode == MECHANICAL_BILEAFLET)
    {
        // St. Jude BMHV: rigid sewing-ring constriction at annulus + smooth 2-lobed aortic root
        const double ring = std::exp(-std::pow((x - g_cfg.x_valve) / (0.14 * g_cfg.D), 2.0));
        const double x_sin = g_cfg.x_valve + 0.42 * g_cfg.D;
        const double env = std::exp(-std::pow((x - x_sin) / (0.45 * g_cfg.D), 2.0));
        const double s2 = std::sin(theta);
        return R * (1.0 - 0.06 * ring + 0.24 * (0.4 + 0.6 * s2 * s2) * env);
    }
    else if (g_cfg.mode == PULMONARY_TRICUSPID)
    {
        // Dilated main pulmonary artery trunk (Post-TOF / pulmonary hypertension remodeling)
        const double s_rel = (x - g_cfg.x_valve) / (0.45 * g_cfg.D);
        const double expand = 0.5 * (1.0 + std::tanh(1.8 * s_rel));
        const double env = std::exp(-std::pow((x - (g_cfg.x_valve + 0.32 * g_cfg.D)) / (0.38 * g_cfg.D), 2.0));
        const double s3 = std::sin(1.5 * theta);
        return R * (1.0 + 0.22 * expand + 0.16 * s3 * s3 * env);
    }
    else if (g_cfg.mode == TRICUSPID_VALVE)
    {
        // Asymmetric D-shaped right-heart tricuspid annulus transitioning into dilated RV free wall
        const double s_rel = (x - (g_cfg.x_valve - 0.10 * g_cfg.D)) / (0.36 * g_cfg.D);
        const double expand = 0.5 * (1.0 + std::tanh(2.0 * s_rel));
        const double d_shape = 0.12 * std::cos(theta) - 0.06 * std::cos(2.0 * theta);
        return R * (1.0 + (0.32 + d_shape) * expand);
    }
    else if (g_cfg.mode == VENOUS_BILEAFLET)
    {
        // Deep femoral/saphenous venous valve: prominent 2-lobed venous sinus pockets (+38% bulge!)
        const double x_sin = g_cfg.x_valve + 0.48 * g_cfg.D;
        const double w_sin = 0.52 * g_cfg.D;
        const double env = std::exp(-std::pow((x - x_sin) / w_sin, 2.0));
        const double s2 = std::cos(theta);
        return R * (1.0 + 0.38 * (0.35 + 0.65 * s2 * s2) * env);
    }
    else if (g_cfg.mode == QUADRICUSPID_AORTIC)
    {
        // Rare congenital 4-lobed Quadricuspid Aortic Valve (QAV) sinus root
        const double x_sin = g_cfg.x_valve + 0.36 * g_cfg.D;
        const double w_sin = 0.42 * g_cfg.D;
        const double env = std::exp(-std::pow((x - x_sin) / w_sin, 2.0));
        const double s4 = std::sin(2.0 * theta);
        return R * (1.0 + 0.24 * s4 * s4 * env);
    }
    else if (g_cfg.mode == MARFAN_ROOT_ANEURYSM)
    {
        // Marfan Syndrome Pear-Shaped Annuloaortic Ectasia (+42% massive dilated Valsalva root & STJ effacement!)
        const double x_sin = g_cfg.x_valve + 0.52 * g_cfg.D;
        const double w_sin = 0.62 * g_cfg.D;
        const double env = std::exp(-std::pow((x - x_sin) / w_sin, 2.0));
        const double s3 = std::sin(1.5 * theta);
        return R * (1.0 + (0.32 + 0.14 * s3 * s3) * env);
    }
    else if (g_cfg.mode == UNICUSPID_AORTIC)
    {
        // Congenital Unicuspid Aortic Valve (UAV): single-commissure asymmetric root + post-stenotic ascending dilatation
        const double x_sin = g_cfg.x_valve + 0.42 * g_cfg.D;
        const double w_sin = 0.50 * g_cfg.D;
        const double env = std::exp(-std::pow((x - x_sin) / w_sin, 2.0));
        const double asym = 0.5 * (1.0 - std::cos(theta));
        return R * (1.0 + (0.14 + 0.22 * asym) * env);
    }
    else if (g_cfg.mode == MITRAL_ANNULOPLASTY_RING)
    {
        // Saddle-shaped D-ring mitral annuloplasty repair: narrowed elliptical annulus -> remodeled LV chamber
        const double s_rel = (x - (g_cfg.x_valve - 0.10 * g_cfg.D)) / (0.34 * g_cfg.D);
        const double expand = 0.5 * (1.0 + std::tanh(2.4 * s_rel));
        const double ring_env = std::exp(-std::pow((x - g_cfg.x_valve) / (0.28 * g_cfg.D), 2.0));
        const double saddle = -0.11 * std::cos(2.0 * theta) * ring_env;
        return R * (1.0 + saddle + 0.30 * expand);
    }
    else if (g_cfg.mode == AORTIC_ROOT_DAVID)
    {
        // David V Valve-Sparing Valsalva Dacron Graft: smooth symmetric neo-sinus bulge (+22%) tapering sharply at STJ collar!
        const double x_sin = g_cfg.x_valve + 0.34 * g_cfg.D;
        const double w_sin = 0.36 * g_cfg.D;
        const double env = std::exp(-std::pow((x - x_sin) / w_sin, 2.0));
        return R * (1.0 + 0.22 * env);
    }
    else if (g_cfg.mode == EBSTEIN_TRICUSPID)
    {
        // Congenital Ebstein's Anomaly: markedly dilated atrialized right heart cavity (+44% asymmetric bulge)
        const double s_rel = (x - (g_cfg.x_valve - 0.14 * g_cfg.D)) / (0.38 * g_cfg.D);
        const double expand = 0.5 * (1.0 + std::tanh(1.9 * s_rel));
        const double asym = 0.16 * std::cos(theta);
        return R * (1.0 + (0.40 + asym) * expand);
    }
    else if (g_cfg.mode == MITRACLIP_DOUBLE_ORIFICE)
    {
        // Transcatheter MitraClip Edge-to-Edge Repair: figure-of-eight pinched central waist -> remodeled LV chamber!
        const double s_rel = (x - (g_cfg.x_valve - 0.10 * g_cfg.D)) / (0.34 * g_cfg.D);
        const double expand = 0.5 * (1.0 + std::tanh(2.3 * s_rel));
        const double clip_env = std::exp(-std::pow((x - g_cfg.x_valve) / (0.26 * g_cfg.D), 2.0));
        const double pinch = -0.14 * std::cos(2.0 * theta) * clip_env;
        return R * (1.0 + pinch + 0.34 * expand);
    }
    else if (g_cfg.mode == OZAKI_NEOCUSPID)
    {
        // Ozaki AVNeo Autologous Pericardial Reconstruction: spacious tri-lobed native Valsalva sinuses (+26% bulge)
        const double x_sin = g_cfg.x_valve + 0.40 * g_cfg.D;
        const double w_sin = 0.44 * g_cfg.D;
        const double env = std::exp(-std::pow((x - x_sin) / w_sin, 2.0));
        const double s3 = std::sin(1.5 * theta);
        return R * (1.0 + 0.26 * s3 * s3 * env);
    }
    else if (g_cfg.mode == ROSS_AUTOGRAFT)
    {
        // Ross Procedure Pulmonary Autograft in Aortic Root: compliant dilated neo-aortic sinuses (+34% tri-lobed bulge!)
        const double x_sin = g_cfg.x_valve + 0.44 * g_cfg.D;
        const double w_sin = 0.48 * g_cfg.D;
        const double env = std::exp(-std::pow((x - x_sin) / w_sin, 2.0));
        const double s3 = std::sin(1.5 * theta);
        return R * (1.0 + (0.08 + 0.26 * s3 * s3) * env);
    }
    else if (g_cfg.mode == TRANSCATHETER_TMVR)
    {
        // Transcatheter Mitral Valve Replacement (TMVR): cylindrical stent-frame waist projecting into dilated LV chamber
        const double s_rel = (x - (g_cfg.x_valve + 0.14 * g_cfg.D)) / (0.32 * g_cfg.D);
        const double expand = 0.5 * (1.0 + std::tanh(2.4 * s_rel));
        const double stent_env = std::exp(-std::pow((x - g_cfg.x_valve) / (0.28 * g_cfg.D), 2.0));
        return R * (1.0 - 0.08 * stent_env + 0.36 * expand);
    }
    else if (g_cfg.mode == VALVE_IN_VALVE_TAVR)
    {
        // Valve-in-Valve TAVR inside degenerated surgical bioprosthesis: tight double-stent ring (-13% waist) + Valsalva neo-sinuses
        const double waist_env = std::exp(-std::pow((x - g_cfg.x_valve) / (0.24 * g_cfg.D), 2.0));
        const double x_sin = g_cfg.x_valve + 0.44 * g_cfg.D;
        const double sin_env = std::exp(-std::pow((x - x_sin) / (0.42 * g_cfg.D), 2.0));
        const double s3 = std::sin(1.5 * theta);
        return R * (1.0 - 0.13 * waist_env + 0.18 * s3 * s3 * sin_env);
    }
    else if (g_cfg.mode == MELODY_TPVR)
    {
        // Transcatheter Pulmonary Valve Replacement (Melody TPVR bovine jugular venous valve inside RV-PA conduit)
        const double x_c = g_cfg.x_valve + 0.36 * g_cfg.D;
        const double env = std::exp(-std::pow((x - x_c) / (0.50 * g_cfg.D), 2.0));
        return R * (1.0 + 0.12 * env);
    }
    else if (g_cfg.mode == MITRAL_BILEAFLET)
    {
        // Tight mitral annulus transitioning into dilated asymmetric LV chamber
        const double s_rel = (x - (g_cfg.x_valve - 0.12 * g_cfg.D)) / (0.35 * g_cfg.D);
        const double expand = 0.5 * (1.0 + std::tanh(2.2 * s_rel));
        return R * (1.0 + 0.38 * expand);
    }
    else
    {
        // LV_CHAMBER: ellipsoid left ventricle upstream contracting into aortic root downstream
        const double x_mid = 0.34 * g_cfg.L_x;
        const double w_lv = 0.22 * g_cfg.L_x;
        const double s_lv = std::exp(-std::pow((x - x_mid) / w_lv, 2.0));
        const double throat = std::exp(-std::pow((x - g_cfg.x_valve) / (0.16 * g_cfg.D), 2.0));
        return R * (1.0 + 0.52 * s_lv - 0.10 * throat);
    }
}

void build_chamber_mesh(libMesh::MeshBase& mesh, SurfaceMap& surf_out, std::vector<double>& ref_x_coords)
{
    const int nx = 28;
    const int nt = 32;
    const double x_start = 0.035 * g_cfg.L_x;
    const double x_end = 0.965 * g_cfg.L_x;
    const double wall_h = 0.09 * g_cfg.D;

    std::vector<libMesh::Point> pts;
    pts.reserve((nx + 1) * nt * 2);
    auto idx_fn = [&](int ix, int it, int ir) -> unsigned int {
        return static_cast<unsigned int>((ix * nt + (it % nt)) * 2 + ir);
    };

    for (int ix = 0; ix <= nx; ++ix)
    {
        const double x = x_start + (x_end - x_start) * static_cast<double>(ix) / static_cast<double>(nx);
        for (int it = 0; it < nt; ++it)
        {
            const double th = 2.0 * M_PI * static_cast<double>(it) / static_cast<double>(nt);
            const double r_in = chamber_radius_at(x, th);
            const double r_out = r_in + wall_h;
            const double c = std::cos(th);
            const double s = std::sin(th);
            pts.emplace_back(x, r_in * c, r_in * s);
            pts.emplace_back(x, r_out * c, r_out * s);
        }
    }

    ref_x_coords.clear();
    ref_x_coords.reserve(pts.size() * 3);
    for (unsigned int i = 0; i < pts.size(); ++i)
    {
        mesh.add_point(pts[i], i);
        ref_x_coords.push_back(pts[i](0));
        ref_x_coords.push_back(pts[i](1));
        ref_x_coords.push_back(pts[i](2));
    }

    for (int ix = 0; ix < nx; ++ix)
    {
        for (int it = 0; it < nt; ++it)
        {
            const int itn = (it + 1) % nt;
            std::array<unsigned int, 8> conn = {
                idx_fn(ix, it, 0),     idx_fn(ix + 1, it, 0),
                idx_fn(ix + 1, itn, 0), idx_fn(ix, itn, 0),
                idx_fn(ix, it, 1),     idx_fn(ix + 1, it, 1),
                idx_fn(ix + 1, itn, 1), idx_fn(ix, itn, 1)};
            ensure_pos_hex8(pts, conn);
            Elem* elem = Elem::build(HEX8).release();
            for (unsigned int k = 0; k < 8; ++k) elem->set_node(k) = mesh.node_ptr(conn[k]);
            elem->subdomain_id() = 0;
            mesh.add_elem(elem);
        }
    }
    mesh.prepare_for_use();

    // Extract inner lumen surface (ir == 0) for crisp semi-transparent 3D cutaway visualization
    surf_out.node_ids.clear();
    surf_out.tris.clear();
    surf_out.part_tags.clear();
    std::vector<int32_t> g2s(pts.size(), -1);
    for (int ix = 0; ix <= nx; ++ix)
    {
        for (int it = 0; it < nt; ++it)
        {
            unsigned int gid = idx_fn(ix, it, 0);
            g2s[gid] = static_cast<int32_t>(surf_out.node_ids.size());
            surf_out.node_ids.push_back(gid);
            surf_out.part_tags.push_back(0);
        }
    }
    for (int ix = 0; ix < nx; ++ix)
    {
        for (int it = 0; it < nt; ++it)
        {
            int itn = (it + 1) % nt;
            int32_t a = g2s[idx_fn(ix, it, 0)];
            int32_t b = g2s[idx_fn(ix + 1, it, 0)];
            int32_t c = g2s[idx_fn(ix + 1, itn, 0)];
            int32_t d = g2s[idx_fn(ix, itn, 0)];
            surf_out.tris.push_back(a);
            surf_out.tris.push_back(b);
            surf_out.tris.push_back(c);
            surf_out.tris.push_back(a);
            surf_out.tris.push_back(c);
            surf_out.tris.push_back(d);
        }
    }
}

struct LeafletMeta
{
    double hinge_weight = 0.0; // 1.0 on commissural root -> 0.0 on belly & free margin
    double free_weight = 0.0;  // 1.0 on mitral free edge for chordae tethering
    int leaflet_idx = 0;
    libMesh::Point fiber_dir;
    libMesh::Point ref_pos;
};

static std::vector<LeafletMeta> g_leaf_meta;

void build_leaflets_mesh(libMesh::MeshBase& mesh, SurfaceMap& surf_out)
{
    g_leaf_meta.clear();
    surf_out.node_ids.clear();
    surf_out.tris.clear();
    surf_out.part_tags.clear();

    struct SectorSpec
    {
        double th_center;
        double th_half;
        double len_scale;
        double r_close;
    };
    std::vector<SectorSpec> specs;
    const double R = 0.5 * g_cfg.D;

    if (g_cfg.mode == AORTIC_TRICUSPID)
    {
        for (int k = 0; k < 3; ++k)
        {
            specs.push_back({k * (2.0 * M_PI / 3.0), M_PI / 3.0 * 0.97, 1.0, 0.07 * R});
        }
    }
    else if (g_cfg.mode == BICUSPID_AORTIC)
    {
        // Sievers Type 1 Congenital BAV: large fused raphe cusp (~212 deg) + smaller non-fused cusp (~140 deg)
        specs.push_back({0.0, M_PI * 0.59, 1.12, 0.12 * R});
        specs.push_back({M_PI, M_PI * 0.38, 0.86, 0.05 * R});
    }
    else if (g_cfg.mode == TAVR_BIOPROSTHETIC)
    {
        // Supra-annular 3-cusp bovine pericardial TAVR bioprosthesis (taller, crisp coaptation posts)
        for (int k = 0; k < 3; ++k)
        {
            specs.push_back({k * (2.0 * M_PI / 3.0) + M_PI / 6.0, M_PI / 3.0 * 0.96, 1.15, 0.06 * R});
        }
    }
    else if (g_cfg.mode == MECHANICAL_BILEAFLET)
    {
        // St. Jude BMHV: two symmetric flat tilting pyrolytic-carbon leaflets creating central slit + 2 lateral jets
        specs.push_back({0.0, M_PI * 0.46, 0.90, 0.14 * R});
        specs.push_back({M_PI, M_PI * 0.46, 0.90, 0.14 * R});
    }
    else if (g_cfg.mode == PULMONARY_TRICUSPID)
    {
        // Thin compliant 3-cusp pulmonary valve
        for (int k = 0; k < 3; ++k)
        {
            specs.push_back({k * (2.0 * M_PI / 3.0), M_PI / 3.0 * 0.96, 0.92, 0.08 * R});
        }
    }
    else if (g_cfg.mode == TRICUSPID_VALVE)
    {
        // Asymmetric right-heart tricuspid valve: large anterior (150 deg), posterior (115 deg), tethered septal (90 deg)
        specs.push_back({0.0, M_PI * 0.42, 1.14, 0.14 * R});
        specs.push_back({2.25, M_PI * 0.32, 0.94, 0.14 * R});
        specs.push_back({-2.05, M_PI * 0.25, 0.80, 0.16 * R});
    }
    else if (g_cfg.mode == VENOUS_BILEAFLET)
    {
        // Deep semi-lunar bicuspid venous valve: tall flexible cusps projecting into deep venous sinus pockets
        specs.push_back({0.0, M_PI * 0.48, 1.24, 0.06 * R});
        specs.push_back({M_PI, M_PI * 0.48, 1.24, 0.06 * R});
    }
    else if (g_cfg.mode == QUADRICUSPID_AORTIC)
    {
        // Hurwitz-Roberts Type B Quadricuspid Aortic Valve: 3 equal major cusps + 1 smaller accessory cusp (central AR jet!)
        specs.push_back({0.0, M_PI * 0.27, 1.00, 0.12 * R});
        specs.push_back({0.56 * M_PI, M_PI * 0.27, 1.00, 0.12 * R});
        specs.push_back({1.12 * M_PI, M_PI * 0.27, 1.00, 0.12 * R});
        specs.push_back({1.64 * M_PI, M_PI * 0.17, 0.78, 0.18 * R});
    }
    else if (g_cfg.mode == MARFAN_ROOT_ANEURYSM)
    {
        // Marfan stretched commissures pulling 3 thin cusps radially outward -> incomplete central coaptation!
        for (int k = 0; k < 3; ++k)
        {
            specs.push_back({k * (2.0 * M_PI / 3.0), M_PI / 3.0 * 0.94, 0.96, 0.22 * R});
        }
    }
    else if (g_cfg.mode == UNICUSPID_AORTIC)
    {
        // Congenital Unicuspid Aortic Valve (UAV): fused horseshoe major dome + tiny hypoplastic commissural flap -> eccentric keyhole jet!
        specs.push_back({0.0, M_PI * 0.68, 1.12, 0.04 * R});
        specs.push_back({M_PI, M_PI * 0.22, 0.72, 0.24 * R});
    }
    else if (g_cfg.mode == MITRAL_ANNULOPLASTY_RING)
    {
        // Repaired Mitral Valve inside rigid saddle annuloplasty ring: tight anterior/posterior deep coaptation
        specs.push_back({0.0, M_PI * 0.54, 1.08, -0.06 * R});
        specs.push_back({M_PI, M_PI * 0.44, 0.88, 0.08 * R});
    }
    else if (g_cfg.mode == AORTIC_ROOT_DAVID)
    {
        // David V Valve-Sparing Reimplantation: 3 restored symmetric pliable native aortic cusps with deep central coaptation!
        for (int k = 0; k < 3; ++k)
        {
            specs.push_back({k * (2.0 * M_PI / 3.0), M_PI / 3.0 * 0.96, 1.08, 0.02 * R});
        }
    }
    else if (g_cfg.mode == EBSTEIN_TRICUSPID)
    {
        // Ebstein's Anomaly: huge redundant sail-like anterior leaflet + tethered short septal & posterior leaflets -> severe TR gap!
        specs.push_back({0.0, M_PI * 0.52, 1.32, -0.04 * R});
        specs.push_back({0.78 * M_PI, M_PI * 0.24, 0.68, 0.28 * R});
        specs.push_back({1.35 * M_PI, M_PI * 0.24, 0.64, 0.30 * R});
    }
    else if (g_cfg.mode == MITRACLIP_DOUBLE_ORIFICE)
    {
        // MitraClip Edge-to-Edge Double-Orifice: central clipped bridge flanked by dual medial & lateral mitral orifices!
        specs.push_back({0.0, M_PI * 0.26, 1.06, -0.10 * R});
        specs.push_back({M_PI, M_PI * 0.26, 1.06, -0.10 * R});
        specs.push_back({0.5 * M_PI, M_PI * 0.18, 0.86, 0.16 * R});
        specs.push_back({1.5 * M_PI, M_PI * 0.18, 0.86, 0.16 * R});
    }
    else if (g_cfg.mode == OZAKI_NEOCUSPID)
    {
        // Ozaki AVNeo: 3 tall generous autologous pericardial cusps (deep coaptation height + wide systolic opening!)
        for (int k = 0; k < 3; ++k)
        {
            specs.push_back({k * (2.0 * M_PI / 3.0), M_PI / 3.0 * 0.98, 1.18, 0.01 * R});
        }
    }
    else if (g_cfg.mode == ROSS_AUTOGRAFT)
    {
        // Ross Pulmonary Autograft: 3 thin, ultra-pliable living pulmonary cusps inside dilated neo-aortic sinuses
        for (int k = 0; k < 3; ++k)
        {
            specs.push_back({k * (2.0 * M_PI / 3.0), M_PI / 3.0 * 0.96, 1.08, 0.02 * R});
        }
    }
    else if (g_cfg.mode == TRANSCATHETER_TMVR)
    {
        // TMVR Bioprosthetic Trileaflet Valve inside cylindrical mitral stent frame (protruding slightly into LVOT)
        for (int k = 0; k < 3; ++k)
        {
            specs.push_back({k * (2.0 * M_PI / 3.0), M_PI / 3.0 * 0.94, 0.96, 0.04 * R});
        }
    }
    else if (g_cfg.mode == VALVE_IN_VALVE_TAVR)
    {
        // ViV-TAVR: 3 radially constrained intra-annular bioprosthetic leaflets (elevated transvalvular gradient!)
        for (int k = 0; k < 3; ++k)
        {
            specs.push_back({k * (2.0 * M_PI / 3.0), M_PI / 3.0 * 0.92, 0.94, 0.02 * R});
        }
    }
    else if (g_cfg.mode == MELODY_TPVR)
    {
        // Melody TPVR: 3 ultra-thin compliant bovine jugular venous leaflets inside pulmonary conduit
        for (int k = 0; k < 3; ++k)
        {
            specs.push_back({k * (2.0 * M_PI / 3.0), M_PI / 3.0 * 0.96, 1.06, 0.01 * R});
        }
    }
    else if (g_cfg.mode == MITRAL_BILEAFLET)
    {
        // Anterior mitral leaflet (larger curtain) + Posterior mitral leaflet
        specs.push_back({0.0, M_PI * 0.56, 1.16, -0.18 * R});
        specs.push_back({M_PI, M_PI * 0.41, 0.80, 0.24 * R});
    }
    else
    {
        // Bicuspid LV outflow valve inside intracardiac pump
        specs.push_back({0.5 * M_PI, M_PI * 0.47, 0.98, 0.05 * R});
        specs.push_back({1.5 * M_PI, M_PI * 0.47, 0.98, 0.05 * R});
    }

    const int nu = 10;
    const int nv = 7;
    const int nw = 1;
    const double h_t = g_cfg.leaflet_thick;

    std::vector<libMesh::Point> all_pts;
    unsigned int next_nid = 0;

    for (size_t k = 0; k < specs.size(); ++k)
    {
        const auto& sp = specs[k];
        const unsigned int base_nid = next_nid;
        const int n_per_leaf = (nu + 1) * (nv + 1) * (nw + 1);
        std::vector<libMesh::Point> lpts(n_per_leaf);
        std::vector<LeafletMeta> lmeta(n_per_leaf);

        auto lid = [&](int iu, int iv, int iw) -> unsigned int {
            return static_cast<unsigned int>((iu * (nv + 1) + iv) * (nw + 1) + iw);
        };

        const double L_leaf = g_cfg.leaflet_len * sp.len_scale;
        for (int iu = 0; iu <= nu; ++iu)
        {
            const double u = -1.0 + 2.0 * static_cast<double>(iu) / static_cast<double>(nu); // [-1, 1]
            const double th = sp.th_center + u * sp.th_half;
            const double c_t = std::cos(th);
            const double s_t = std::sin(th);
            // Semicircular U-shaped commissural hinge line seated flush against sinus wall
            const double arch = std::cos(0.47 * M_PI * u);
            const double x_hinge = (g_cfg.mode == MECHANICAL_BILEAFLET)
                                       ? (g_cfg.x_valve)
                                       : (g_cfg.x_valve + 0.14 * g_cfg.D * (1.0 - arch));
            const double r_wall = chamber_radius_at(x_hinge, th) * 0.99;
            // Smooth semi-closed reference state (r_cent ~ 0.42*R) with radial fibers prevents windsock stretch & drawstring lock
            const double r_target = (g_cfg.mode == MITRAL_BILEAFLET)
                                        ? (0.45 * R)
                                        : std::max(0.40 * R, sp.r_close + 0.34 * R + 0.06 * R * std::abs(u));

            for (int iv = 0; iv <= nv; ++iv)
            {
                const double v = static_cast<double>(iv) / static_cast<double>(nv); // 0=hinge, 1=free edge
                libMesh::Point p_mid;
                libMesh::Point n_dir;
                libMesh::Point f_dir;

                if (g_cfg.mode == MECHANICAL_BILEAFLET)
                {
                    // Flat semicircular pyrolytic-carbon occluder plate hinged at y = +/-0.26*R, leaving central slit!
                    const double sgn = (k == 0) ? +1.0 : -1.0;
                    const double z_max = 0.86 * R * std::sqrt(std::max(0.18, 1.0 - 0.55 * v * v));
                    const double z_pt = u * z_max;
                    const double y_hinge = sgn * 0.26 * R;
                    const double y_tip = sgn * 0.78 * R;
                    const double y_pt = y_hinge + v * (y_tip - y_hinge) * 0.85;
                    const double x_pt = g_cfg.x_valve + v * L_leaf * 0.78;
                    p_mid = libMesh::Point(x_pt, y_pt, z_pt);
                    libMesh::Point t_u(0.0, 0.0, 1.0);
                    libMesh::Point t_v(L_leaf * 0.78, (y_tip - y_hinge) * 0.85, 0.0);
                    n_dir = t_u.cross(t_v).unit();
                    if (n_dir(1) * sgn < 0.0) n_dir = -n_dir;
                    f_dir = t_v.unit();
                }
                else
                {
                    const double x_mid = x_hinge + v * L_leaf * (0.45 + 0.48 * arch);
                    const double r_mid = r_wall * (1.0 - std::pow(v, 0.85)) + r_target * std::pow(v, 0.85);
                    p_mid = libMesh::Point(x_mid, r_mid * c_t, r_mid * s_t);

                    // Approximate unit leaflet normal tilting along radial-axial flow
                    libMesh::Point t_u(-0.12 * std::sin(0.47 * M_PI * u), -s_t, c_t);
                    libMesh::Point t_v(L_leaf * 0.55, -(r_wall - r_target) * c_t, -(r_wall - r_target) * s_t);
                    n_dir = t_u.cross(t_v);
                    if (n_dir.norm() < 1e-12) n_dir = libMesh::Point(0.3, c_t, s_t);
                    n_dir = n_dir.unit();
                    if ((n_dir(1) * c_t + n_dir(2) * s_t) < 0.0) n_dir = -n_dir;

                    // Radial hinge-to-tip fiber orientation resists axial windsock stretch while allowing hinged opening
                    f_dir = (t_v.norm() > 1e-12) ? t_v.unit() : libMesh::Point(1.0, 0.0, 0.0);
                }

                for (int iw = 0; iw <= nw; ++iw)
                {
                    const double w_off = (static_cast<double>(iw) - 0.5) * h_t;
                    const unsigned int idx = lid(iu, iv, iw);
                    lpts[idx] = p_mid + w_off * n_dir;

                    LeafletMeta m;
                    m.leaflet_idx = static_cast<int>(k);
                    m.fiber_dir = f_dir;
                    m.ref_pos = lpts[idx];
                    // Tether basal annulus ring (iv == 0) only so cusps swing freely without pinching
                    m.hinge_weight = (iv == 0) ? 1.0 : 0.0;
                    m.free_weight = (v > 0.84) ? 1.0 : 0.0;
                    lmeta[idx] = m;
                }
            }
        }

        for (int i = 0; i < n_per_leaf; ++i)
        {
            mesh.add_point(lpts[i], next_nid);
            all_pts.push_back(lpts[i]);
            g_leaf_meta.push_back(lmeta[i]);
            ++next_nid;
        }

        for (int iu = 0; iu < nu; ++iu)
        {
            for (int iv = 0; iv < nv; ++iv)
            {
                std::array<unsigned int, 8> conn = {
                    base_nid + lid(iu, iv, 0),     base_nid + lid(iu + 1, iv, 0),
                    base_nid + lid(iu + 1, iv + 1, 0), base_nid + lid(iu, iv + 1, 0),
                    base_nid + lid(iu, iv, 1),     base_nid + lid(iu + 1, iv, 1),
                    base_nid + lid(iu + 1, iv + 1, 1), base_nid + lid(iu, iv + 1, 1)};
                ensure_pos_hex8(all_pts, conn);
                Elem* elem = Elem::build(HEX8).release();
                for (unsigned int m = 0; m < 8; ++m) elem->set_node(m) = mesh.node_ptr(conn[m]);
                elem->subdomain_id() = static_cast<libMesh::subdomain_id_type>(k + 1);
                mesh.add_elem(elem);
            }
        }

        // Extract top + bottom + rim surface triangles of leaflet k for crisp VTK rendering
        auto add_surf_quad = [&](unsigned int n0, unsigned int n1, unsigned int n2, unsigned int n3,
                                 const std::vector<int32_t>& loc_map) {
            int32_t a = loc_map[n0], b = loc_map[n1], c = loc_map[n2], d = loc_map[n3];
            surf_out.tris.push_back(a);
            surf_out.tris.push_back(b);
            surf_out.tris.push_back(c);
            surf_out.tris.push_back(a);
            surf_out.tris.push_back(c);
            surf_out.tris.push_back(d);
        };
        std::vector<int32_t> loc_map(n_per_leaf, -1);
        for (int i = 0; i < n_per_leaf; ++i)
        {
            loc_map[i] = static_cast<int32_t>(surf_out.node_ids.size());
            surf_out.node_ids.push_back(base_nid + static_cast<unsigned int>(i));
            surf_out.part_tags.push_back(static_cast<uint8_t>(k + 1));
        }
        for (int iu = 0; iu < nu; ++iu)
        {
            for (int iv = 0; iv < nv; ++iv)
            {
                add_surf_quad(lid(iu, iv, 0), lid(iu + 1, iv, 0), lid(iu + 1, iv + 1, 0), lid(iu, iv + 1, 0), loc_map);
                add_surf_quad(lid(iu, iv, 1), lid(iu, iv + 1, 1), lid(iu + 1, iv + 1, 1), lid(iu + 1, iv, 1), loc_map);
            }
        }
        for (int iu = 0; iu < nu; ++iu)
        {
            add_surf_quad(lid(iu, nv, 0), lid(iu + 1, nv, 0), lid(iu + 1, nv, 1), lid(iu, nv, 1), loc_map);
        }
    }
    mesh.prepare_for_use();
}

// ---------- Chamber Wall Tether & Active Contraction ----------
void chamber_tether_force(VectorValue<double>& F,
                          const TensorValue<double>& /*FF*/,
                          const libMesh::Point& x,
                          const libMesh::Point& X,
                          Elem* const /*elem*/,
                          const std::vector<const std::vector<double>*>& /*var_data*/,
                          const std::vector<const std::vector<VectorValue<double>>*>& /*grad_var_data*/,
                          double time,
                          void* /*ctx*/)
{
    if (g_cfg.mode == LV_CHAMBER)
    {
        const double x_mid = 0.34 * g_cfg.L_x;
        const double w_lv = 0.21 * g_cfg.L_x;
        const double env_x = std::exp(-std::pow((X(0) - x_mid) / w_lv, 2.0));
        // Smooth active myocardial squeeze peaking around t = 0.30 * t_cycle
        const double phase = std::min(std::max(time / g_cfg.t_cycle, 0.0), 1.0);
        double sq = 0.0;
        if (phase < 0.55)
        {
            const double s = std::sin(M_PI * phase / 0.55);
            sq = g_cfg.active_amp * std::pow(s, 1.35);
        }
        const double scale_yz = 1.0 - sq * env_x;
        const libMesh::Point X_target(X(0), X(1) * scale_yz, X(2) * scale_yz);
        F = g_cfg.kappa_wall * (X_target - x);
    }
    else
    {
        F = g_cfg.kappa_wall * (X - x);
    }
}

void chamber_PK1_stress(TensorValue<double>& PP,
                        const TensorValue<double>& FF,
                        const libMesh::Point& /*x*/,
                        const libMesh::Point& /*X*/,
                        Elem* const /*elem*/,
                        const std::vector<const std::vector<double>*>& /*var_data*/,
                        const std::vector<const std::vector<VectorValue<double>>*>& /*grad_var_data*/,
                        double /*time*/,
                        void* /*ctx*/)
{
    const TensorValue<double> FF_inv_t = tensor_inverse_transpose(FF, NDIM);
    const double J = std::max(FF.det(), 0.2);
    PP = g_cfg.wall_c1 * (FF - FF_inv_t) - 2.0 * g_cfg.wall_c1 * std::log(J) * FF_inv_t;
}

// ---------- Hyperelastic Leaflets Constitutive Law + Hinge + Chordae ----------
void leaflet_tether_force(VectorValue<double>& F,
                          const TensorValue<double>& /*FF*/,
                          const libMesh::Point& x,
                          const libMesh::Point& X,
                          Elem* const elem,
                          const std::vector<const std::vector<double>*>& /*var_data*/,
                          const std::vector<const std::vector<VectorValue<double>>*>& /*grad_var_data*/,
                          double /*time*/,
                          void* /*ctx*/)
{
    F.zero();
    // Average vertex hinge weight and free-edge chordae mask across element nodes
    double w_hinge = 0.0;
    double w_free = 0.0;
    const unsigned int n_n = elem->n_nodes();
    for (unsigned int i = 0; i < n_n; ++i)
    {
        const unsigned int gid = elem->node_id(i);
        if (gid < g_leaf_meta.size())
        {
            w_hinge += g_leaf_meta[gid].hinge_weight;
            w_free += g_leaf_meta[gid].free_weight;
        }
    }
    w_hinge /= static_cast<double>(n_n);
    w_free /= static_cast<double>(n_n);

    if (w_hinge > 1.0e-3)
    {
        F += (g_cfg.kappa_hinge * w_hinge) * (X - x);
    }

    // Nonlinear chordae tendineae tethering to papillary muscles in mitral mode (prevents prolapse)
    if (g_cfg.mode == MITRAL_BILEAFLET && w_free > 0.25)
    {
        const double R = 0.5 * g_cfg.D;
        const double x_pap = g_cfg.x_valve + 1.15 * g_cfg.D;
        const double z_pap = (x(2) >= 0.0) ? (0.48 * R) : (-0.48 * R);
        const libMesh::Point pap(x_pap, -0.08 * R, z_pap);
        const libMesh::Point d_ref = pap - X;
        const libMesh::Point d_cur = pap - x;
        const double L0 = 1.06 * d_ref.norm();
        const double L = d_cur.norm();
        if (L > L0 && L > 1.0e-8)
        {
            const double strain = (L - L0) / std::max(L0, 0.1);
            F += (g_cfg.chord_kappa * w_free * strain) * (d_cur / L);
        }
    }

    // Gentle wall stop ring on mobile belly/free-margin only (never fight hinge ring at r = 0.99*R)
    if (w_hinge < 0.05)
    {
        const double th = std::atan2(x(2), x(1));
        const double r_cur = std::sqrt(x(1) * x(1) + x(2) * x(2));
        const double r_max = 0.96 * chamber_radius_at(x(0), th);
        if (r_cur > r_max && r_cur > 1.0e-6)
        {
            const double over = r_cur - r_max;
            const libMesh::Point radial(0.0, x(1) / r_cur, x(2) / r_cur);
            F -= (0.25 * g_cfg.kappa_wall * over) * radial;
        }
    }
}

void leaflet_PK1_dev_stress(TensorValue<double>& PP,
                            const TensorValue<double>& FF,
                            const libMesh::Point& /*x*/,
                            const libMesh::Point& /*X*/,
                            Elem* const elem,
                            const std::vector<const std::vector<double>*>& /*var_data*/,
                            const std::vector<const std::vector<VectorValue<double>>*>& /*grad_var_data*/,
                            double /*time*/,
                            void* /*ctx*/)
{
    const TensorValue<double> FF_inv_t = tensor_inverse_transpose(FF, NDIM);
    PP = g_cfg.c1_leaf * (FF - FF_inv_t);

    // Anisotropic circumferential collagen fiber reinforcement along leaflet commissure arc
    libMesh::Point f0(0.0, 0.0, 0.0);
    const unsigned int n_n = elem->n_nodes();
    for (unsigned int i = 0; i < n_n; ++i)
    {
        const unsigned int gid = elem->node_id(i);
        if (gid < g_leaf_meta.size()) f0 += g_leaf_meta[gid].fiber_dir;
    }
    if (f0.norm() > 1.0e-8 && g_cfg.k1_fiber > 0.0)
    {
        f0 = f0.unit();
        const VectorValue<double> Ff = FF * f0;
        const double I4 = Ff * Ff;
        if (I4 > 1.0)
        {
            const double E4 = std::min(I4 - 1.0, 0.85);
            const double coeff = 2.0 * g_cfg.k1_fiber * E4 * std::exp(std::min(g_cfg.k2_fiber * E4 * E4, 6.0));
            for (unsigned int a = 0; a < 3; ++a)
                for (unsigned int b = 0; b < 3; ++b)
                    PP(a, b) += coeff * Ff(a) * f0(b);
        }
    }
}

void leaflet_PK1_dil_stress(TensorValue<double>& PP,
                            const TensorValue<double>& FF,
                            const libMesh::Point& /*x*/,
                            const libMesh::Point& /*X*/,
                            Elem* const /*elem*/,
                            const std::vector<const std::vector<double>*>& /*var_data*/,
                            const std::vector<const std::vector<VectorValue<double>>*>& /*grad_var_data*/,
                            double /*time*/,
                            void* /*ctx*/)
{
    const double J = std::max(FF.det(), 0.25);
    const TensorValue<double> FF_inv_t = tensor_inverse_transpose(FF, NDIM);
    PP = (-g_cfg.beta_leaf * std::log(J)) * FF_inv_t;
}

double compute_leaflet_von_mises_kpa(const Elem* elem,
                                     const NumericVector<double>& X_serial,
                                     const unsigned int sys_num)
{
    // Compute 1st-order centroid deformation gradient F = dx * dX^{-1}
    libMesh::Point Xc[4], xc[4];
    // Tetrahedral corner triad (node 0, 1, 3, 4 on HEX8) for Jacobian mapping
    const unsigned int corner_ids[4] = {0, 1, 3, 4};
    for (int m = 0; m < 4; ++m)
    {
        const Node* n = elem->node_ptr(corner_ids[m]);
        Xc[m] = *n;
        for (unsigned int d = 0; d < 3; ++d) xc[m](d) = X_serial(n->dof_number(sys_num, d, 0));
    }
    TensorValue<double> dX, dx;
    for (int d = 0; d < 3; ++d)
    {
        for (int col = 0; col < 3; ++col)
        {
            dX(d, col) = Xc[col + 1](d) - Xc[0](d);
            dx(d, col) = xc[col + 1](d) - xc[0](d);
        }
    }
    const double detX = dX.det();
    if (std::abs(detX) < 1e-14) return 0.0;
    const TensorValue<double> FF = dx * dX.inverse();
    const double J = std::max(FF.det(), 0.25);
    const TensorValue<double> BB = FF * FF.transpose();
    static const TensorValue<double> II(1.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0);
    // Neo-Hookean + Holzapfel circumferential collagen fiber Cauchy stress [dyne/cm^2]
    TensorValue<double> sig = (g_cfg.c1_leaf / J) * (BB - II);
    libMesh::Point f0(0.0, 0.0, 0.0);
    for (unsigned int i = 0; i < 4; ++i)
    {
        unsigned int gid = elem->node_id(corner_ids[i]);
        if (gid < g_leaf_meta.size()) f0 += g_leaf_meta[gid].fiber_dir;
    }
    if (f0.norm() > 1e-8 && g_cfg.k1_fiber > 0.0)
    {
        f0 = f0.unit();
        const VectorValue<double> Ff = FF * f0;
        const double I4 = Ff * Ff;
        if (I4 > 1.0)
        {
            const double E4 = std::min(I4 - 1.0, 0.85);
            const double coeff = (2.0 * g_cfg.k1_fiber * E4 * std::exp(std::min(g_cfg.k2_fiber * E4 * E4, 6.0))) / J;
            for (unsigned int a = 0; a < 3; ++a)
                for (unsigned int b = 0; b < 3; ++b)
                    sig(a, b) += coeff * Ff(a) * Ff(b);
        }
    }
    const double s11 = sig(0, 0), s22 = sig(1, 1), s33 = sig(2, 2);
    const double s12 = sig(0, 1), s13 = sig(0, 2), s23 = sig(1, 2);
    const double vm_dyne = std::sqrt(
        0.5 * ((s11 - s22) * (s11 - s22) + (s22 - s33) * (s22 - s33) + (s33 - s11) * (s33 - s11)) +
        3.0 * (s12 * s12 + s13 * s13 + s23 * s23));
    return vm_dyne * 1.0e-4; // dyne/cm^2 -> kPa
}

void write_frame_binary(const std::string& out_dir,
                        int frame_idx,
                        double loop_time,
                        Pointer<PatchHierarchy<NDIM>> patch_hierarchy,
                        Pointer<INSHierarchyIntegrator> navier_stokes_integrator,
                        const IBFEMethod* ib_method_ops,
                        const MeshBase& chamber_mesh,
                        EquationSystems* chamber_es,
                        const SurfaceMap& chamber_surf,
                        const MeshBase& leaflets_mesh,
                        EquationSystems* leaflets_es,
                        const SurfaceMap& leaflets_surf,
                        int nx_out,
                        int ny_out,
                        int nz_out,
                        double& out_u_max_cms,
                        double& out_dp_mmhg,
                        double& out_flow_mls,
                        double& out_open_pct,
                        double& out_stress_max_kpa)
{
    const int n_grid = nx_out * ny_out * nz_out;
    std::vector<double> u_L0(n_grid * 3, 0.0), p_L0(n_grid, 0.0), c_L0(n_grid, 0.0);
    std::vector<double> u_L1(n_grid * 3, 0.0), p_L1(n_grid, 0.0), c_L1(n_grid, 0.0);

    VariableDatabase<NDIM>* var_db = VariableDatabase<NDIM>::getDatabase();
    Pointer<VariableContext> ctx = navier_stokes_integrator->getCurrentContext();
    const int U_idx = var_db->mapVariableAndContextToIndex(navier_stokes_integrator->getVelocityVariable(), ctx);
    const int P_idx = var_db->mapVariableAndContextToIndex(navier_stokes_integrator->getPressureVariable(), ctx);

    const int finest_ln = patch_hierarchy->getFinestLevelNumber();
    for (int ln = 0; ln <= std::min(finest_ln, 1); ++ln)
    {
        Pointer<PatchLevel<NDIM>> level = patch_hierarchy->getPatchLevel(ln);
        const IntVector<NDIM> ratio = (ln == 0 && finest_ln >= 1) ? patch_hierarchy->getPatchLevel(1)->getRatio()
                                                                 : IntVector<NDIM>(1);
        const int rx = (ln == 0 && finest_ln >= 1) ? ratio(0) : 1;
        const int ry = (ln == 0 && finest_ln >= 1) ? ratio(1) : 1;
        const int rz = (ln == 0 && finest_ln >= 1) ? ratio(2) : 1;

        for (PatchLevel<NDIM>::Iterator p(level); p; p++)
        {
            Pointer<Patch<NDIM>> patch = level->getPatch(p());
            Pointer<SideData<NDIM, double>> U_data = patch->getPatchData(U_idx);
            Pointer<CellData<NDIM, double>> P_data = patch->getPatchData(P_idx);
            const Box<NDIM>& pbox = patch->getBox();
            for (Box<NDIM>::Iterator b(pbox); b; b++)
            {
                const hier::Index<NDIM>& ic = b();
                const SideIndex<NDIM> s0l(ic, 0, SideIndex<NDIM>::Lower), s0u(ic, 0, SideIndex<NDIM>::Upper);
                const SideIndex<NDIM> s1l(ic, 1, SideIndex<NDIM>::Lower), s1u(ic, 1, SideIndex<NDIM>::Upper);
                const SideIndex<NDIM> s2l(ic, 2, SideIndex<NDIM>::Lower), s2u(ic, 2, SideIndex<NDIM>::Upper);
                const double ux = 0.5 * ((*U_data)(s0l) + (*U_data)(s0u));
                const double uy = 0.5 * ((*U_data)(s1l) + (*U_data)(s1u));
                const double uz = 0.5 * ((*U_data)(s2l) + (*U_data)(s2u));
                const double pr = (*P_data)(ic);

                const int ix0 = ic(0) * rx;
                const int iy0 = ic(1) * ry;
                const int iz0 = ic(2) * rz;
                for (int dx_i = 0; dx_i < rx; ++dx_i)
                {
                    int gx = ix0 + dx_i;
                    if (gx < 0 || gx >= nx_out) continue;
                    for (int dy_i = 0; dy_i < ry; ++dy_i)
                    {
                        int gy = iy0 + dy_i;
                        if (gy < 0 || gy >= ny_out) continue;
                        for (int dz_i = 0; dz_i < rz; ++dz_i)
                        {
                            int gz = iz0 + dz_i;
                            if (gz < 0 || gz >= nz_out) continue;
                            const int flat = (gx * ny_out + gy) * nz_out + gz;
                            if (ln == 0)
                            {
                                u_L0[flat * 3 + 0] += ux;
                                u_L0[flat * 3 + 1] += uy;
                                u_L0[flat * 3 + 2] += uz;
                                p_L0[flat] += pr;
                                c_L0[flat] += 1.0;
                            }
                            else
                            {
                                u_L1[flat * 3 + 0] += ux;
                                u_L1[flat * 3 + 1] += uy;
                                u_L1[flat * 3 + 2] += uz;
                                p_L1[flat] += pr;
                                c_L1[flat] += 1.0;
                            }
                        }
                    }
                }
            }
        }
    }

    IBTK_MPI::sumReduction(u_L0.data(), static_cast<int>(u_L0.size()));
    IBTK_MPI::sumReduction(p_L0.data(), static_cast<int>(p_L0.size()));
    IBTK_MPI::sumReduction(c_L0.data(), static_cast<int>(c_L0.size()));
    IBTK_MPI::sumReduction(u_L1.data(), static_cast<int>(u_L1.size()));
    IBTK_MPI::sumReduction(p_L1.data(), static_cast<int>(p_L1.size()));
    IBTK_MPI::sumReduction(c_L1.data(), static_cast<int>(c_L1.size()));

    // Localize deformed Lagrangian coordinates for Chamber (part 0) & Leaflets (part 1)
    auto localize_coords = [&](EquationSystems* es) -> std::pair<std::unique_ptr<NumericVector<Number>>, unsigned int> {
        System& X_sys = es->get_system<System>(ib_method_ops->getCurrentCoordinatesSystemName());
        NumericVector<double>* X_vec = X_sys.solution.get();
        auto serial_vec = NumericVector<Number>::build(X_vec->comm());
        serial_vec->init(X_vec->size(), true, SERIAL);
        X_vec->localize(*serial_vec);
        return {std::move(serial_vec), X_sys.number()};
    };

    auto [ch_serial, ch_sys_num] = localize_coords(chamber_es);
    auto [lf_serial, lf_sys_num] = localize_coords(leaflets_es);

    // Compute element-to-node averaged Von Mises stress on leaflets
    std::vector<double> lf_node_stress(leaflets_mesh.n_nodes(), 0.0);
    std::vector<int> lf_node_cnt(leaflets_mesh.n_nodes(), 0);
    for (const auto* elem : leaflets_mesh.element_ptr_range())
    {
        const double vm_kpa = compute_leaflet_von_mises_kpa(elem, *lf_serial, lf_sys_num);
        for (unsigned int k = 0; k < elem->n_nodes(); ++k)
        {
            unsigned int gid = elem->node_id(k);
            lf_node_stress[gid] += vm_kpa;
            lf_node_cnt[gid] += 1;
        }
    }
    for (size_t i = 0; i < lf_node_stress.size(); ++i)
    {
        if (lf_node_cnt[i] > 0) lf_node_stress[i] /= static_cast<double>(lf_node_cnt[i]);
    }

    // Compute Eulerian metrics on rank 0
    std::vector<float> eul_uvwp(n_grid * 4, 0.0f);
    double u_max = 0.0;
    const double dx_f = g_cfg.L_x / nx_out;
    const double dy_f = g_cfg.H / ny_out;
    const double dz_f = g_cfg.H / nz_out;
    const double R = 0.5 * g_cfg.D;
    const int ix_up = std::min(std::max(static_cast<int>(0.22 * nx_out), 2), nx_out - 3);
    const int ix_dn = std::min(std::max(static_cast<int>(0.68 * nx_out), 2), nx_out - 3);
    const int ix_val = std::min(std::max(static_cast<int>((g_cfg.x_valve + 0.5 * g_cfg.leaflet_len) / dx_f), 2), nx_out - 3);

    double p_up_sum = 0.0, p_dn_sum = 0.0;
    int p_up_cnt = 0, p_dn_cnt = 0;
    double q_flux = 0.0;
    double umax_x = 0.0, umax_r = 0.0, u_moat_max = 0.0;

    for (int ix = 0; ix < nx_out; ++ix)
    {
        for (int iy = 0; iy < ny_out; ++iy)
        {
            const double yc = -0.5 * g_cfg.H + (iy + 0.5) * dy_f;
            for (int iz = 0; iz < nz_out; ++iz)
            {
                const double zc = -0.5 * g_cfg.H + (iz + 0.5) * dz_f;
                const int flat = (ix * ny_out + iy) * nz_out + iz;
                double ux = 0.0, uy = 0.0, uz = 0.0, pr = 0.0;
                if (c_L1[flat] > 0.5)
                {
                    ux = u_L1[flat * 3 + 0] / c_L1[flat];
                    uy = u_L1[flat * 3 + 1] / c_L1[flat];
                    uz = u_L1[flat * 3 + 2] / c_L1[flat];
                    pr = p_L1[flat] / c_L1[flat];
                }
                else if (c_L0[flat] > 0.5)
                {
                    ux = u_L0[flat * 3 + 0] / c_L0[flat];
                    uy = u_L0[flat * 3 + 1] / c_L0[flat];
                    uz = u_L0[flat * 3 + 2] / c_L0[flat];
                    pr = p_L0[flat] / c_L0[flat];
                }
                eul_uvwp[flat * 4 + 0] = static_cast<float>(ux);
                eul_uvwp[flat * 4 + 1] = static_cast<float>(uy);
                eul_uvwp[flat * 4 + 2] = static_cast<float>(uz);
                eul_uvwp[flat * 4 + 3] = static_cast<float>(pr);

                const double rr = std::sqrt(yc * yc + zc * zc);
                const double umag = std::sqrt(ux * ux + uy * uy + uz * uz);
                if (rr <= 1.25 * R && umag > u_max)
                {
                    u_max = umag;
                    umax_x = (ix + 0.5) * dx_f;
                    umax_r = rr;
                }
                if (rr > 1.35 * R && umag > u_moat_max) u_moat_max = umag;
                if (ix == ix_up && rr <= 0.7 * R)
                {
                    p_up_sum += pr;
                    ++p_up_cnt;
                }
                if (ix == ix_dn && rr <= 0.7 * R)
                {
                    p_dn_sum += pr;
                    ++p_dn_cnt;
                }
                if (ix == ix_val && rr <= 1.05 * R)
                {
                    q_flux += ux * dy_f * dz_f;
                }
            }
        }
    }

    const double p_up_mean = (p_up_cnt > 0) ? (p_up_sum / p_up_cnt) : 0.0;
    const double p_dn_mean = (p_dn_cnt > 0) ? (p_dn_sum / p_dn_cnt) : 0.0;
    out_dp_mmhg = (p_up_mean - p_dn_mean) / 1333.22;
    out_u_max_cms = u_max;
    out_flow_mls = q_flux;

    if (IBTK_MPI::getRank() == 0)
    {
        // Build leaflet surface arrays + orifice opening % + peak stress
        const int n_lf_pts = static_cast<int>(leaflets_surf.node_ids.size());
        std::vector<float> lf_pos(n_lf_pts * 3);
        std::vector<float> lf_disp(n_lf_pts);
        std::vector<float> lf_vm(n_lf_pts);

        double max_disp_free = 0.0;
        double max_vm = 0.0;
        std::vector<double> r_free_vals;

        double max_dx_mm = 0.0, max_dr_mm = 0.0;
        for (int i = 0; i < n_lf_pts; ++i)
        {
            const unsigned int gid = leaflets_surf.node_ids[i];
            const Node& n = leaflets_mesh.node_ref(gid);
            const double xc = (*lf_serial)(n.dof_number(lf_sys_num, 0, 0));
            const double yc = (*lf_serial)(n.dof_number(lf_sys_num, 1, 0));
            const double zc = (*lf_serial)(n.dof_number(lf_sys_num, 2, 0));
            lf_pos[i * 3 + 0] = static_cast<float>(xc);
            lf_pos[i * 3 + 1] = static_cast<float>(yc);
            lf_pos[i * 3 + 2] = static_cast<float>(zc);
            const double d = std::sqrt((xc - n(0)) * (xc - n(0)) + (yc - n(1)) * (yc - n(1)) + (zc - n(2)) * (zc - n(2)));
            const double dr_mm = (std::sqrt(yc * yc + zc * zc) - std::sqrt(n(1) * n(1) + n(2) * n(2))) * 10.0;
            const double dx_mm = (xc - n(0)) * 10.0;
            if (std::abs(dx_mm) > max_dx_mm) max_dx_mm = std::abs(dx_mm);
            if (dr_mm > max_dr_mm) max_dr_mm = dr_mm;
            lf_disp[i] = static_cast<float>(d * 10.0); // cm -> mm
            lf_vm[i] = static_cast<float>(lf_node_stress[gid]);
            if (d > max_disp_free) max_disp_free = d;
            if (lf_node_stress[gid] > max_vm) max_vm = lf_node_stress[gid];
            if (gid < g_leaf_meta.size() && g_leaf_meta[gid].free_weight > 0.5)
            {
                r_free_vals.push_back(std::sqrt(yc * yc + zc * zc));
            }
        }
        pout << "  DIAG f=" << frame_idx << " Umax@x=" << umax_x << " r=" << umax_r
             << " Umoat=" << u_moat_max << " dx_lf=" << max_dx_mm << "mm dr_lf=" << max_dr_mm << "mm\n" << std::flush;
        double r_free_mean = 0.0;
        for (double rv : r_free_vals) r_free_mean += rv;
        if (!r_free_vals.empty()) r_free_mean /= static_cast<double>(r_free_vals.size());
        out_open_pct = std::min(99.0, std::max(2.0, std::pow(r_free_mean / std::max(0.85 * R, 1e-5), 2.0) * 100.0));
        out_stress_max_kpa = max_vm;

        // Chamber surface arrays
        const int n_ch_pts = static_cast<int>(chamber_surf.node_ids.size());
        std::vector<float> ch_pos(n_ch_pts * 3);
        std::vector<float> ch_disp(n_ch_pts);
        for (int i = 0; i < n_ch_pts; ++i)
        {
            const unsigned int gid = chamber_surf.node_ids[i];
            const Node& n = chamber_mesh.node_ref(gid);
            const double xc = (*ch_serial)(n.dof_number(ch_sys_num, 0, 0));
            const double yc = (*ch_serial)(n.dof_number(ch_sys_num, 1, 0));
            const double zc = (*ch_serial)(n.dof_number(ch_sys_num, 2, 0));
            ch_pos[i * 3 + 0] = static_cast<float>(xc);
            ch_pos[i * 3 + 1] = static_cast<float>(yc);
            ch_pos[i * 3 + 2] = static_cast<float>(zc);
            const double d = std::sqrt((xc - n(0)) * (xc - n(0)) + (yc - n(1)) * (yc - n(1)) + (zc - n(2)) * (zc - n(2)));
            ch_disp[i] = static_cast<float>(d * 10.0);
        }

        // Write clean binary frame file: frame_XX.bin
        std::ostringstream oss;
        oss << out_dir << "/frame_" << std::setw(2) << std::setfill('0') << frame_idx << ".bin";
        std::ofstream bf(oss.str(), std::ios::binary);
        const int32_t hdr[10] = {
            nx_out,
            ny_out,
            nz_out,
            n_lf_pts,
            static_cast<int32_t>(leaflets_surf.tris.size() / 3),
            n_ch_pts,
            static_cast<int32_t>(chamber_surf.tris.size() / 3),
            frame_idx,
            0,
            0};
        const double meta_d[8] = {
            loop_time, out_u_max_cms, out_dp_mmhg, out_flow_mls, out_open_pct, out_stress_max_kpa, max_disp_free * 10.0, 0.0};
        bf.write(reinterpret_cast<const char*>(hdr), sizeof(hdr));
        bf.write(reinterpret_cast<const char*>(meta_d), sizeof(meta_d));
        bf.write(reinterpret_cast<const char*>(eul_uvwp.data()), eul_uvwp.size() * sizeof(float));
        bf.write(reinterpret_cast<const char*>(lf_pos.data()), lf_pos.size() * sizeof(float));
        bf.write(reinterpret_cast<const char*>(lf_disp.data()), lf_disp.size() * sizeof(float));
        bf.write(reinterpret_cast<const char*>(lf_vm.data()), lf_vm.size() * sizeof(float));
        bf.write(reinterpret_cast<const char*>(leaflets_surf.part_tags.data()), leaflets_surf.part_tags.size());
        bf.write(reinterpret_cast<const char*>(leaflets_surf.tris.data()), leaflets_surf.tris.size() * sizeof(int32_t));
        bf.write(reinterpret_cast<const char*>(ch_pos.data()), ch_pos.size() * sizeof(float));
        bf.write(reinterpret_cast<const char*>(ch_disp.data()), ch_disp.size() * sizeof(float));
        bf.write(reinterpret_cast<const char*>(chamber_surf.tris.data()), chamber_surf.tris.size() * sizeof(int32_t));
        bf.close();
    }
    IBTK_MPI::barrier();
}
} // namespace CardiacModel

using namespace CardiacModel;

int main(int argc, char* argv[])
{
    IBTKInit ibtk_init(argc, argv, MPI_COMM_WORLD);
    const LibMeshInit& init = ibtk_init.getLibMeshInit();

    {
        Pointer<AppInitializer> app_initializer = new AppInitializer(argc, argv, "cardiac_ibfe.log");
        Pointer<Database> input_db = app_initializer->getInputDatabase();

        const std::string anatomy_str = input_db->getStringWithDefault("ANATOMY", "aortic_tricuspid");
        if (anatomy_str == "mitral_bileaflet")
            g_cfg.mode = MITRAL_BILEAFLET;
        else if (anatomy_str == "lv_chamber")
            g_cfg.mode = LV_CHAMBER;
        else if (anatomy_str == "bicuspid_aortic")
            g_cfg.mode = BICUSPID_AORTIC;
        else if (anatomy_str == "tavr_bioprosthetic")
            g_cfg.mode = TAVR_BIOPROSTHETIC;
        else if (anatomy_str == "mechanical_bileaflet")
            g_cfg.mode = MECHANICAL_BILEAFLET;
        else if (anatomy_str == "pulmonary_tricuspid")
            g_cfg.mode = PULMONARY_TRICUSPID;
        else if (anatomy_str == "tricuspid_valve")
            g_cfg.mode = TRICUSPID_VALVE;
        else if (anatomy_str == "venous_bileaflet")
            g_cfg.mode = VENOUS_BILEAFLET;
        else if (anatomy_str == "quadricuspid_aortic")
            g_cfg.mode = QUADRICUSPID_AORTIC;
        else if (anatomy_str == "marfan_root_aneurysm")
            g_cfg.mode = MARFAN_ROOT_ANEURYSM;
        else if (anatomy_str == "unicuspid_aortic")
            g_cfg.mode = UNICUSPID_AORTIC;
        else if (anatomy_str == "mitral_annuloplasty_ring")
            g_cfg.mode = MITRAL_ANNULOPLASTY_RING;
        else if (anatomy_str == "aortic_root_david")
            g_cfg.mode = AORTIC_ROOT_DAVID;
        else if (anatomy_str == "ebstein_tricuspid")
            g_cfg.mode = EBSTEIN_TRICUSPID;
        else if (anatomy_str == "mitraclip_double_orifice")
            g_cfg.mode = MITRACLIP_DOUBLE_ORIFICE;
        else if (anatomy_str == "ozaki_neocuspidization")
            g_cfg.mode = OZAKI_NEOCUSPID;
        else if (anatomy_str == "ross_pulmonary_autograft")
            g_cfg.mode = ROSS_AUTOGRAFT;
        else if (anatomy_str == "transcatheter_tmvr_valve")
            g_cfg.mode = TRANSCATHETER_TMVR;
        else if (anatomy_str == "valve_in_valve_tavr")
            g_cfg.mode = VALVE_IN_VALVE_TAVR;
        else if (anatomy_str == "melody_tpvr_conduit")
            g_cfg.mode = MELODY_TPVR;
        else
            g_cfg.mode = AORTIC_TRICUSPID;

        g_cfg.D = input_db->getDoubleWithDefault("D_VESSEL", 2.4);
        g_cfg.H = input_db->getDoubleWithDefault("H_DOM", 1.5 * g_cfg.D);
        g_cfg.L_x = input_db->getDoubleWithDefault("L_X", 2.6 * g_cfg.D);
        g_cfg.x_valve = input_db->getDoubleWithDefault("X_VALVE", 0.34 * g_cfg.L_x);
        g_cfg.leaflet_len = input_db->getDoubleWithDefault("LEAFLET_LEN", 0.62 * g_cfg.D);
        g_cfg.leaflet_thick = input_db->getDoubleWithDefault("LEAFLET_THICK", 0.06 * g_cfg.D);
        g_cfg.c1_leaf = input_db->getDoubleWithDefault("C1_LEAF", 3.2e4);
        g_cfg.k1_fiber = input_db->getDoubleWithDefault("K1_FIBER", 1.8e4);
        g_cfg.k2_fiber = input_db->getDoubleWithDefault("K2_FIBER", 2.5);
        g_cfg.beta_leaf = input_db->getDoubleWithDefault("BETA_LEAF", 8.0e4);
        g_cfg.kappa_wall = input_db->getDoubleWithDefault("KAPPA_WALL", 2.0e6);
        g_cfg.kappa_hinge = input_db->getDoubleWithDefault("KAPPA_HINGE", 3.5e6);
        g_cfg.chord_kappa = input_db->getDoubleWithDefault("CHORD_KAPPA", 8.0e4);
        g_cfg.wall_c1 = input_db->getDoubleWithDefault("WALL_C1", 6.0e4);
        g_cfg.active_amp = input_db->getDoubleWithDefault("ACTIVE_AMP", 0.22);
        g_cfg.t_cycle = input_db->getDoubleWithDefault("END_TIME", 0.28);
        g_cfg.p_drv_peak = input_db->getDoubleWithDefault("P_DRV_PEAK", 8.0e4);

        const std::string out_dir = input_db->getStringWithDefault("FRAME_DIR", "frames_out");
        const int num_frames = input_db->getIntegerWithDefault("NUM_FRAMES", 16);
        const int nx_out = input_db->getIntegerWithDefault("NX_OUT", 56);
        const int ny_out = input_db->getIntegerWithDefault("NY_OUT", 32);
        const int nz_out = input_db->getIntegerWithDefault("NZ_OUT", 32);
        if (IBTK_MPI::getRank() == 0) Utilities::recursiveMkdir(out_dir);
        IBTK_MPI::barrier();

        // Build 3D libMesh meshes for Chamber/Sinus (Part 0) and Valve Leaflets (Part 1)
        ReplicatedMesh chamber_mesh(init.comm(), NDIM);
        chamber_mesh.allow_renumbering(false);
        SurfaceMap chamber_surf;
        std::vector<double> ch_ref_coords;
        build_chamber_mesh(chamber_mesh, chamber_surf, ch_ref_coords);

        ReplicatedMesh leaflets_mesh(init.comm(), NDIM);
        leaflets_mesh.allow_renumbering(false);
        SurfaceMap leaflets_surf;
        build_leaflets_mesh(leaflets_mesh, leaflets_surf);

        std::vector<MeshBase*> meshes(2);
        meshes[0] = &chamber_mesh;
        meshes[1] = &leaflets_mesh;

        Pointer<INSHierarchyIntegrator> navier_stokes_integrator = new INSStaggeredHierarchyIntegrator(
            "INSStaggeredHierarchyIntegrator",
            app_initializer->getComponentDatabase("INSStaggeredHierarchyIntegrator"));
        Pointer<IBFEMethod> ib_method_ops = new IBFEMethod(
            "IBFEMethod",
            app_initializer->getComponentDatabase("IBFEMethod"),
            meshes,
            app_initializer->getComponentDatabase("GriddingAlgorithm")->getInteger("max_levels"),
            /*register_for_restart*/ false);
        Pointer<IBHierarchyIntegrator> time_integrator = new IBExplicitHierarchyIntegrator(
            "IBHierarchyIntegrator",
            app_initializer->getComponentDatabase("IBHierarchyIntegrator"),
            ib_method_ops,
            navier_stokes_integrator);
        Pointer<CartesianGridGeometry<NDIM>> grid_geometry = new CartesianGridGeometry<NDIM>(
            "CartesianGeometry", app_initializer->getComponentDatabase("CartesianGeometry"));
        Pointer<PatchHierarchy<NDIM>> patch_hierarchy = new PatchHierarchy<NDIM>("PatchHierarchy", grid_geometry);
        Pointer<StandardTagAndInitialize<NDIM>> error_detector = new StandardTagAndInitialize<NDIM>(
            "StandardTagAndInitialize",
            time_integrator,
            app_initializer->getComponentDatabase("StandardTagAndInitialize"));
        Pointer<BergerRigoutsos<NDIM>> box_generator = new BergerRigoutsos<NDIM>();
        Pointer<LoadBalancer<NDIM>> load_balancer =
            new LoadBalancer<NDIM>("LoadBalancer", app_initializer->getComponentDatabase("LoadBalancer"));
        Pointer<GriddingAlgorithm<NDIM>> gridding_algorithm = new GriddingAlgorithm<NDIM>(
            "GriddingAlgorithm",
            app_initializer->getComponentDatabase("GriddingAlgorithm"),
            error_detector,
            box_generator,
            load_balancer);

        // Register FE forces & hyperelastic constitutive laws
        IBFEMethod::LagBodyForceFcnData ch_force_data(chamber_tether_force);
        IBFEMethod::PK1StressFcnData ch_stress_data(chamber_PK1_stress);
        ch_stress_data.quad_order = libMesh::FIRST;
        ib_method_ops->registerLagBodyForceFunction(ch_force_data, 0);
        ib_method_ops->registerPK1StressFunction(ch_stress_data, 0);

        IBFEMethod::LagBodyForceFcnData lf_force_data(leaflet_tether_force);
        IBFEMethod::PK1StressFcnData lf_dev_data(leaflet_PK1_dev_stress);
        IBFEMethod::PK1StressFcnData lf_dil_data(leaflet_PK1_dil_stress);
        lf_dev_data.quad_order = libMesh::SECOND;
        lf_dil_data.quad_order = libMesh::FIRST;
        ib_method_ops->registerLagBodyForceFunction(lf_force_data, 1);
        ib_method_ops->registerPK1StressFunction(lf_dev_data, 1);
        ib_method_ops->registerPK1StressFunction(lf_dil_data, 1);

        ib_method_ops->initializeFEEquationSystems();
        EquationSystems* chamber_es = ib_method_ops->getFEDataManager(0)->getEquationSystems();
        EquationSystems* leaflets_es = ib_method_ops->getFEDataManager(1)->getEquationSystems();

        if (input_db->keyExists("VelocityInitialConditions"))
        {
            Pointer<CartGridFunction> u_init = new muParserCartGridFunction(
                "u_init", app_initializer->getComponentDatabase("VelocityInitialConditions"), grid_geometry);
            navier_stokes_integrator->registerVelocityInitialConditions(u_init);
        }
        if (input_db->keyExists("PressureInitialConditions"))
        {
            Pointer<CartGridFunction> p_init = new muParserCartGridFunction(
                "p_init", app_initializer->getComponentDatabase("PressureInitialConditions"), grid_geometry);
            navier_stokes_integrator->registerPressureInitialConditions(p_init);
        }

        std::vector<RobinBcCoefStrategy<NDIM>*> u_bc_coefs(NDIM, nullptr);
        for (unsigned int d = 0; d < NDIM; ++d)
        {
            u_bc_coefs[d] = new muParserRobinBcCoefs(
                "u_bc_coefs_" + std::to_string(d),
                app_initializer->getComponentDatabase("VelocityBcCoefs_" + std::to_string(d)),
                grid_geometry);
        }
        navier_stokes_integrator->registerPhysicalBoundaryConditions(u_bc_coefs);

        if (input_db->keyExists("BoundaryStabilization"))
        {
            time_integrator->registerBodyForceFunction(new StaggeredStokesOpenBoundaryStabilizer(
                "BoundaryStabilization",
                app_initializer->getComponentDatabase("BoundaryStabilization"),
                navier_stokes_integrator,
                grid_geometry));
        }
        if (input_db->keyExists("SpongeLayerForceFunction"))
        {
            time_integrator->registerBodyForceFunction(new SpongeLayerForceFunction(
                "SpongeLayerForceFunction",
                app_initializer->getComponentDatabase("SpongeLayerForceFunction"),
                navier_stokes_integrator,
                grid_geometry));
        }

        ib_method_ops->initializeFEData();
        time_integrator->initializePatchHierarchy(patch_hierarchy, gridding_algorithm);
        app_initializer.setNull();

        double loop_time = time_integrator->getIntegratorTime();
        const double loop_time_end = time_integrator->getEndTime();
        double dt = time_integrator->getMaximumTimeStepSize();

        double u_m = 0.0, dp_m = 0.0, q_m = 0.0, op_m = 0.0, vm_m = 0.0;
        int next_frame_idx = 0;
        const double frame_interval = loop_time_end / static_cast<double>(std::max(num_frames - 1, 1));

        // Write initial frame 0
        write_frame_binary(out_dir,
                           next_frame_idx++,
                           loop_time,
                           patch_hierarchy,
                           navier_stokes_integrator,
                           ib_method_ops.getPointer(),
                           chamber_mesh,
                           chamber_es,
                           chamber_surf,
                           leaflets_mesh,
                           leaflets_es,
                           leaflets_surf,
                           nx_out,
                           ny_out,
                           nz_out,
                           u_m,
                           dp_m,
                           q_m,
                           op_m,
                           vm_m);

        std::ostringstream ts_log;
        ts_log << std::fixed << std::setprecision(4) << loop_time << "," << u_m << "," << dp_m << "," << q_m << ","
               << op_m << "," << vm_m << "\n";

        while (!IBTK::rel_equal_eps(loop_time, loop_time_end) && time_integrator->stepsRemaining())
        {
            dt = std::min(time_integrator->getMaximumTimeStepSize(), loop_time_end - loop_time);
            if (dt <= 1.0e-12) break;
            time_integrator->advanceHierarchy(dt);
            loop_time += dt;

            if (next_frame_idx < num_frames &&
                (loop_time + 0.5 * dt >= next_frame_idx * frame_interval || IBTK::rel_equal_eps(loop_time, loop_time_end)))
            {
                write_frame_binary(out_dir,
                                   next_frame_idx++,
                                   loop_time,
                                   patch_hierarchy,
                                   navier_stokes_integrator,
                                   ib_method_ops.getPointer(),
                                   chamber_mesh,
                                   chamber_es,
                                   chamber_surf,
                                   leaflets_mesh,
                                   leaflets_es,
                                   leaflets_surf,
                                   nx_out,
                                   ny_out,
                                   nz_out,
                                   u_m,
                                   dp_m,
                                   q_m,
                                   op_m,
                                   vm_m);
                ts_log << std::fixed << std::setprecision(4) << loop_time << "," << u_m << "," << dp_m << "," << q_m
                       << "," << op_m << "," << vm_m << "\n";
                pout << "FRAME " << (next_frame_idx - 1) << " t=" << loop_time << " Umax=" << u_m
                     << " dP=" << dp_m << " Open=" << op_m << "% VM=" << vm_m << "kPa\n" << std::flush;
            }
        }

        if (IBTK_MPI::getRank() == 0)
        {
            std::ofstream lf(out_dir + "/timeseries.csv");
            lf << "t_s,u_max_cms,dp_mmhg,flow_mls,open_pct,stress_max_kpa\n";
            lf << ts_log.str();
            lf.close();
        }

        for (unsigned int d = 0; d < NDIM; ++d) delete u_bc_coefs[d];
    }
    return 0;
}
