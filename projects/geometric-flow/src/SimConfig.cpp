#include "SimConfig.h"

#include <sys/stat.h>

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <cerrno>
#include <cstring>

#include "geometrycentral/surface/meshio.h"

using json = nlohmann::json;

namespace
{

    template <class T, class... Args>
    std::unique_ptr<T> make_unique_ptr(Args &&...args)
    {
        return std::unique_ptr<T>(new T(std::forward<Args>(args)...));
    }

    const json &require(const json &j, const std::string &key, const std::string &where)
    {
        if (!j.contains(key) || j.at(key).is_null())
            throw std::runtime_error("Input file: missing required key \"" + key + "\" in " + where);
        return j.at(key);
    }

    Vector3 to_vector3(const json &j, const std::string &key, const std::string &where)
    {
        const json &v = require(j, key, where);
        if (!v.is_array() || v.size() < 3)
            throw std::runtime_error("Input file: \"" + key + "\" in " + where + " must be an array of 3 numbers");
        return Vector3({v[0].get<double>(), v[1].get<double>(), v[2].get<double>()});
    }

    BeadSpec parse_bead(const json &b, size_t index)
    {
        const std::string where = "Beads[" + std::to_string(index) + "]";
        BeadSpec spec;
        spec.gradient_order = b.value("gradient_order", std::string("Bead"));
        if (b.contains("Constraint"))
        {
            spec.constraint = b["Constraint"].get<std::string>();
            if (spec.constraint == "Normal")
            {
                // The axis is optional: without it the mean normal of the interior vertices is used
                if (b.contains("Constraint_constants") && !b["Constraint_constants"].is_null())
                    spec.constraint_constants = b["Constraint_constants"].get<std::vector<double>>();
                const std::vector<double> &c = spec.constraint_constants;
                if (!c.empty() && (c.size() != 3 || !(c[0] * c[0] + c[1] * c[1] + c[2] * c[2] > 0.0)))
                    throw std::runtime_error("Input file: \"Constraint_constants\" in " + where + " is the axis of the \"Normal\" "
                                             "constraint: [nx, ny, nz], not all zero, or [] for the mean normal of the membrane");
            }
            else
                spec.constraint_constants = require(b, "Constraint_constants", where).get<std::vector<double>>();
        }

        spec.pos = to_vector3(b, "Pos", where);
        spec.radius = require(b, "radius", where).get<double>();
        spec.state = require(b, "state", where).get<std::string>();
        spec.inter_str = require(b, "inter_str", where).get<double>();
        spec.mem_inter = require(b, "mem_inter", where).get<std::string>();
        const auto &known = known_interactions();
        if (std::find(known.begin(), known.end(), spec.mem_inter) == known.end())
        {
            std::string list;
            for (const std::string &name : known)
                list += (list.empty() ? "" : ", ") + name;
            throw std::runtime_error("Input file: unknown mem_inter \"" + spec.mem_inter + "\" in " + where +
                                     ". Known: " + list);
        }

        if (b.contains("rc"))
        {
            spec.has_rc = true;
            spec.rc = b["rc"].get<double>();
        }
        spec.outside = b.value("outside", 1.0);
        bool potential_profile = false;
        if (b.contains("shell_profile"))
        {
            spec.shell_profile = b["shell_profile"].get<std::string>();
            if (spec.mem_inter != "Adhesion" && spec.mem_inter != "Plane_adhesion")
                throw std::runtime_error("Input file: \"shell_profile\" in " + where + " is only used by the Adhesion and Plane_adhesion interactions");
            try
            {
                potential_profile = bead_geometry::shellKindFromName(spec.shell_profile) != bead_geometry::ShellKind::Cosine;
            }
            catch (const std::invalid_argument &e)
            {
                throw std::runtime_error("Input file: \"shell_profile\" in " + where + ": " + e.what());
            }
        }
        if (b.contains("shell_alpha"))
        {
            spec.shell_alpha = b["shell_alpha"].get<double>();
            if (bead_geometry::shellKindFromName(spec.shell_profile) != bead_geometry::ShellKind::Morse)
                throw std::runtime_error("Input file: \"shell_alpha\" in " + where + " is only used by \"shell_profile\": \"morse\"");
            if (!(std::isfinite(spec.shell_alpha) && spec.shell_alpha > 0.0))
                throw std::runtime_error("Input file: \"shell_alpha\" in " + where + " must be a finite number > 0");
        }
        if (b.contains("shell_width"))
        {
            spec.shell_width = b["shell_width"].get<double>();
            if (spec.mem_inter != "Adhesion" && !(spec.mem_inter == "Plane_adhesion" && potential_profile))
                std::cout << "Warning: \"shell_width\" in " << where << " is only used by the Adhesion interaction (and by Plane_adhesion with a shell_profile)\n";
            // the cosine shell is a fraction of the radius below 1, the potentials are cut at radius (1 + shell_width)
            const double max_width = potential_profile ? bead_geometry::MAX_PROFILE_WIDTH : 1.0;
            if (!(spec.shell_width > 0.0 && (potential_profile ? spec.shell_width <= max_width : spec.shell_width < max_width)))
                throw std::runtime_error("Input file: \"shell_width\" in " + where + (potential_profile ? " must be in (0, 4]" : " must be in (0, 1)"));
        }
        if (b.contains("shell_power"))
        {
            // shell_width keeps its default (0.25) when it is not given: the Adhesion constants always carry both
            spec.shell_power = b["shell_power"].get<double>();
            if (potential_profile)
                throw std::runtime_error("Input file: \"shell_power\" in " + where + " belongs to the cosine shell, not to \"shell_profile\": \"" + spec.shell_profile + "\"");
            if (spec.mem_inter != "Adhesion")
                std::cout << "Warning: \"shell_power\" in " << where << " is only used by the Adhesion interaction\n";
            if (!(std::isfinite(spec.shell_power) && spec.shell_power >= 1.0))
                throw std::runtime_error("Input file: \"shell_power\" in " + where +
                                         " must be a finite number >= 1 (1 = plain cosine shell, 2 and 4 = cos^4 and cos^8 of pi x / 2)");
        }
        if (b.contains("back_repulsion"))
        {
            // Repulsion of the faces that look away from the plane
            spec.back_repulsion = b["back_repulsion"].get<double>();
            if (spec.mem_inter != "Plane_adhesion")
                throw std::runtime_error("Input file: \"back_repulsion\" in " + where + " is only used by the Plane_adhesion interaction");
            if (!(std::isfinite(spec.back_repulsion) && spec.back_repulsion >= 0.0))
                throw std::runtime_error("Input file: \"back_repulsion\" in " + where + " must be a finite number >= 0 (0 = none)");
        }
        if (b.contains("patch_angle"))
        {
            // The adhesive patch: faces within patch_angle (degrees) of patch_axis adhere, the contact line is pinned at its edge
            if (spec.mem_inter != "Adhesion")
                throw std::runtime_error("Input file: \"patch_angle\" in " + where + " is only used by the Adhesion interaction");
            spec.has_patch = true;
            spec.patch_angle = b["patch_angle"].get<double>();
            spec.patch_width = b.value("patch_width", 5.0);
            spec.patch_axis = to_vector3(b, "patch_axis", where);
            if (!(spec.patch_angle > 0.0 && spec.patch_angle <= 180.0))
                throw std::runtime_error("Input file: \"patch_angle\" in " + where + " must be in (0, 180] degrees");
            if (!(spec.patch_width > 0.0 && spec.patch_width < spec.patch_angle))
                throw std::runtime_error("Input file: \"patch_width\" in " + where + " must be in (0, patch_angle) degrees");
            if (!(spec.patch_axis.norm() > 0.0))
                throw std::runtime_error("Input file: \"patch_axis\" in " + where + " is zero");
            spec.patch_axis = spec.patch_axis.normalize();
            spec.patch_free = b.value("patch_free", false);
        }
        else if (b.contains("patch_width") || b.contains("patch_axis") || b.contains("patch_free"))
            throw std::runtime_error("Input file: \"patch_width\" / \"patch_axis\" / \"patch_free\" in " + where + " need \"patch_angle\"");
        if (b.contains("shift"))
        {
            spec.has_shift = true;
            spec.shift = b["shift"].get<double>();
        }
        if (spec.mem_inter == "Gravity" || spec.mem_inter == "Pinch" || spec.mem_inter == "Plane_adhesion")
        {
            spec.z_axis = require(b, "Z_Axis", where).get<std::vector<double>>();
            if (spec.z_axis.size() < 3)
                throw std::runtime_error("Input file: \"Z_Axis\" in " + where + " must have 3 entries");
        }
        if (spec.mem_inter == "Plane_adhesion")
        {
            // rc is the width of the contact layer, Z_Axis the plane normal. With a Frenkel, LJ or Morse
            // profile the layer is the well at height radius above the plane, cut at radius (1 + shell_width)
            if (potential_profile)
            {
                if (spec.has_rc)
                    throw std::runtime_error("Input file: \"rc\" in " + where + " is not used with a \"shell_profile\" on Plane_adhesion; "
                                             "the cutoff is radius (1 + shell_width)");
                if (!(spec.radius > 0.0))
                    throw std::runtime_error("Input file: Plane_adhesion in " + where + " with a \"shell_profile\" needs \"radius\" > 0 "
                                             "(the height of the minimum above the plane)");
            }
            else if (!spec.has_rc || !(spec.rc > 0.0))
                throw std::runtime_error("Input file: Plane_adhesion in " + where +
                                         " needs \"rc\" > 0 (the contact width)");
            if (spec.z_axis[0] == 0.0 && spec.z_axis[1] == 0.0 && spec.z_axis[2] == 0.0)
                throw std::runtime_error("Input file: \"Z_Axis\" in " + where + " (the plane normal) is zero");
        }

        spec.bonds = require(b, "bonds", where).get<std::vector<std::string>>();
        spec.bonds_constants = require(b, "bonds_constants", where).get<std::vector<std::vector<double>>>();
        spec.partners = require(b, "Beads", where).get<std::vector<int>>();
        if (spec.partners.size() != spec.bonds.size() || spec.bonds.size() != spec.bonds_constants.size())
            throw std::runtime_error("Input file: " + where + " needs one \"bonds\" type and one \"bonds_constants\" "
                                     "entry per bead listed in \"Beads\"");

        bool rigid_bond = false;
        for (size_t k = 0; k < spec.bonds.size(); k++)
        {
            if (spec.bonds[k] != "Rigid")
                continue;
            rigid_bond = true;
            if (spec.bonds_constants[k].size() != 1 || !(spec.bonds_constants[k][0] > 0.0))
                throw std::runtime_error("Input file: a \"Rigid\" bond in " + where +
                                         " needs bonds_constants [L], with the bond length L > 0");
        }
        for (size_t k = 0; k < spec.bonds.size(); k++)
            if (spec.bonds[k] == "Shifted_LJ" &&
                (spec.bonds_constants[k].size() < 2 || spec.bonds_constants[k].size() > 3 || !(spec.bonds_constants[k][0] > 0.0) ||
                 !(spec.bonds_constants[k][1] > 0.0)))
                throw std::runtime_error("Input file: a \"Shifted_LJ\" bond in " + where +
                                         " needs bonds_constants [epsilon, sigma] (both > 0, cutoff 2^(1/6) sigma, repulsive) or "
                                         "[epsilon, sigma, rc/sigma] (cutoff rc/sigma * sigma, with the attractive tail)");
        for (size_t k = 0; k < spec.bonds.size(); k++)
            if (spec.bonds[k] == "Frenkel" &&
                (spec.bonds_constants[k].size() != 3 || !(spec.bonds_constants[k][0] > 0.0) || !(spec.bonds_constants[k][1] > 0.0) ||
                 !(spec.bonds_constants[k][2] > spec.bonds_constants[k][1])))
                throw std::runtime_error("Input file: a \"Frenkel\" bond in " + where +
                                         " needs bonds_constants [epsilon, sigma, rc] with epsilon > 0 (depth of the well), sigma > 0 (where the "
                                         "potential crosses zero) and rc > sigma (the cutoff)");
        for (size_t k = 0; k < spec.bonds.size(); k++)
            if (spec.bonds[k] == "Shifted_LJ" && spec.bonds_constants[k].size() == 3 &&
                !(spec.bonds_constants[k][2] >= std::pow(2.0, 1.0 / 6.0)))
                throw std::runtime_error("Input file: the cutoff rc/sigma of a \"Shifted_LJ\" bond in " + where +
                                         " must be at least 2^(1/6) = 1.1225, the minimum of the potential");
        if (rigid_bond != (spec.state == "rigid"))
            throw std::runtime_error("Input file: " + where + (rigid_bond ? " has a \"Rigid\" bond but its state is not \"rigid\""
                                                                         : " is \"rigid\" but has no \"Rigid\" bond"));
        if (spec.state == "rigid" && spec.constraint != "None")
            throw std::runtime_error("Input file: " + where + " is \"rigid\"; it cannot also have a Constraint");
        if (spec.state == "manual" && spec.constraint == "Normal")
            throw std::runtime_error("Input file: " + where + " is \"manual\" (driven along its Velocity); it cannot also have the \"Normal\" Constraint");
        spec.release_in_normal = b.value("release_in_normal", false);
        if (spec.release_in_normal && !(spec.state == "froze" && spec.constraint == "Normal"))
            throw std::runtime_error("Input file: " + where + " has \"release_in_normal\", which needs \"state\": \"froze\" and \"Constraint\": \"Normal\" "
                                     "(the bead stays frozen except along its axis inside BFGS-Normal)");

        if (spec.state == "manual")
        {
            spec.has_velocity = true;
            spec.velocity = to_vector3(b, "Velocity", where);
            if (b.contains("FinalPos"))
            {
                spec.has_final_pos = true;
                spec.final_pos = to_vector3(b, "FinalPos", where);
            }
        }
        return spec;
    }

    json read_json(const std::string &path)
    {
        std::ifstream file(path);
        if (!file.is_open())
            throw std::runtime_error("Could not open input file " + path);
        return json::parse(file);
    }

    bool is_directory(const std::string &path)
    {
        struct stat info;
        return stat(path.c_str(), &info) == 0 && S_ISDIR(info.st_mode);
    }

    // A key like "Subfolder:" or " Subfolder" is silently ignored by the
    // lookups, so point it out. With resolve_subfolder a mistyped "Subfolder"
    // is an error: otherwise main_visualize starts a new numbered run instead.
    void check_key_typos(const json &data, bool resolve_subfolder)
    {
        for (const auto &item : data.items())
        {
            const std::string &key = item.key();
            std::string cleaned;
            for (char c : key)
                if (c != ':' && c != ' ' && c != '\t')
                    cleaned += c;
            if (cleaned == key)
                continue;
            std::string msg = "the key \"" + key + "\" has stray characters, did you mean \"" + cleaned + "\"?";
            if (resolve_subfolder && cleaned == "Subfolder")
                throw std::runtime_error("Input file: " + msg);
            std::cout << "Warning: " << msg << " It will be ignored\n";
        }
    }

    // The energy terms read a fixed number of constants. Old configs often give
    // only KB for the bending terms, and the read past the end of the vector
    // usually happened to give H0 = 0; the optional trailing constants now get
    // that default explicitly, and a missing required one is an error.
    void complete_constants(EnergySpec &e, const std::string &where)
    {
        size_t required = 1;
        std::vector<double> defaults; // the optional constants after the required ones
        if (e.name == "Bending" || e.name == "H1_Bending" || e.name == "H2_Bending" || e.name == "Bending_tan" ||
            e.name == "Laplace")
            defaults = {0.0}; // H0
        else if (e.name == "Area_constraint")
        {
            required = 2;           // KA, A_bar
            defaults = {-1.0, 0.0}; // nu (<= 0: no reduced volume target), dA
        }
        else if (e.name == "Volume_constraint" || e.name == "Membrane_tension" || e.name == "Excess_tension" ||
                 e.name == "Bilayer")
            required = 2; // Bilayer: K, da0
        if (e.constants.size() < required)
            throw std::runtime_error("Input file: " + where + " (\"" + e.name + "\") needs at least " +
                                     std::to_string(required) + " constants");
        if (e.name == "Edge_reg" && e.constants.size() == 1)
            e.constants.push_back(e.constants[0]); // the constant after a "No_remesh" switch
        for (size_t k = e.constants.size(); k < required + defaults.size(); k++)
            e.constants.push_back(defaults[k - required]);
    }

} // namespace

const std::vector<std::string> &known_interactions()
{
    static const std::vector<std::string> names = {
        "Gravity", "Pinch", "Frenkel", "Frenkel_Normal_nopush", "Linear", "Linear_Normal",
        "LJ", "Shifted-LJ", "One_over_r_x", "One_over_r", "None", "Adhesion", "Plane_adhesion"};
    return names;
}

const std::vector<std::string> &known_switches()
{
    static const std::vector<std::string> names = {
        "Newton", "Newton-Normal", "BFGS", "BFGS-Normal", "IpOpt", "IpOpt-Normal",
        "Freeze_beads", "Free_beads", "No_remesh", "Remesh_always", "Restore_remeshing",
        "Volume_constraint", "Save_all", "Finer_mesh", "Adapt_remesh", "Break_bonds"};
    return names;
}

SimConfig load_config(const std::string &path, bool resolve_subfolder)
{
    SimConfig cfg;
    cfg.source_path = path;
    json data = read_json(path);
    check_key_typos(data, resolve_subfolder);

    if (resolve_subfolder && data.contains("Subfolder"))
    {
        std::string first_dir = require(data, "first_dir", "the top level").get<std::string>();
        cfg.subfolder_dir = first_dir + data["Subfolder"].get<std::string>();
        if (cfg.subfolder_dir.back() != '/')
            cfg.subfolder_dir += '/';
        cfg.loaded_from_subfolder = true;
        if (is_directory(cfg.subfolder_dir))
        {
            cfg.source_path = cfg.subfolder_dir + "Input_file.json";
            std::cout << "Loading the run in " << cfg.subfolder_dir << "\n";
            cfg.launch_raw = data;
            data = read_json(cfg.source_path);
        }
        else
        {
            // The caller decides whether to create it; this file is its config
            cfg.subfolder_missing = true;
            std::cout << "The run folder " << cfg.subfolder_dir << " does not exist\n";
        }
    }
    const std::string top = "the top level";

    cfg.init_file = require(data, "init_file", top).get<std::string>();
    cfg.first_dir = require(data, "first_dir", top).get<std::string>();
    cfg.timesteps = require(data, "timesteps", top).get<size_t>();
    cfg.save_interval = require(data, "save_interval", top).get<int>();
    cfg.recentering = require(data, "recentering", top).get<bool>();
    cfg.boundary = require(data, "boundary", top).get<bool>();

    if (data.contains("finish_sim"))
        cfg.finish_sim = data["finish_sim"].get<bool>();
    else
        std::cout << "The simulation will finish when the timestep decreases\n";
    cfg.saving_states = data.value("saving_states", false);
    // "dump_forces": with every saved mesh (save_interval) also write the force of each energy term on each
    // vertex, Forces/<term>_<step>.txt (Save_forces). Costs one extra evaluation of the forces per saved step.
    cfg.dump_forces = data.value("dump_forces", false);

    if (data.contains("remeshing"))
        cfg.remeshing = data["remeshing"].get<bool>();
    else
        std::cout << "Warning: \"remeshing\" not given, remeshing is on\n";
    cfg.remesh_every = data.value("remesh_every", 1);
    if (data.contains("adapt_remesh") && data["adapt_remesh"].is_string())
    {
        if (data["adapt_remesh"].get<std::string>() != "quality")
            throw std::runtime_error("Input file: \"adapt_remesh\" must be true, false or \"quality\"");
        cfg.adapt_remesh = true;
        cfg.quality_remesh = true;
    }
    else
        cfg.adapt_remesh = data.value("adapt_remesh", true);
    if (data.contains("remesh_quality"))
    {
        const json &q = data["remesh_quality"];
        cfg.remesh_quality.f_tol = q.value("f_tol", cfg.remesh_quality.f_tol);
        cfg.remesh_quality.min_every = q.value("min_every", cfg.remesh_quality.min_every);
        cfg.remesh_quality.max_every = q.value("max_every", cfg.remesh_quality.max_every);
        if (!(cfg.remesh_quality.f_tol > 0.0))
            throw std::runtime_error("Input file: remesh_quality.f_tol must be positive");
        if (cfg.remesh_quality.min_every < 1 || cfg.remesh_quality.max_every < cfg.remesh_quality.min_every)
            throw std::runtime_error("Input file: remesh_quality needs 1 <= min_every <= max_every");
        if (!cfg.quality_remesh)
            std::cout << "Warning: \"remesh_quality\" is only used with \"adapt_remesh\": \"quality\"\n";
    }
    cfg.count_remesh = data.value("Count_remesh", false);
    cfg.remesh_log = data.value("Remesh_log", false);
    cfg.refresh_before_remesh = data.value("refresh_before_remesh", true);
    // "energy_memo": reuse the last energy evaluation when the state is the same
    // (E_Handler::energy_memo_mode); "verify" recomputes and checks every reuse
    if (data.contains("energy_memo"))
    {
        const std::string mode = data["energy_memo"].get<std::string>();
        if (mode != "off" && mode != "on" && mode != "verify")
            throw std::runtime_error("Input file: energy_memo must be \"off\", \"on\" or \"verify\"");
        cfg.energy_memo_mode = mode == "off" ? 0 : (mode == "on" ? 1 : 2);
    }
    // "line_search_warm_start": c > 0 starts each gradient descent line search at
    // min(1, c * the last accepted step), default 4; 0 starts every search at 1. With
    // c a power of 2 the trial steps stay the powers of 2 the search would try from 1.
    cfg.warm_start_factor = data.value("line_search_warm_start", 4.0);
    if (cfg.warm_start_factor < 0.0)
        throw std::runtime_error("Input file: line_search_warm_start must not be negative");
    // "line_search_skip_bead_rejected": true (default) skips the energy of
    // line-search trials the bead displacement test rejects anyway
    // (MembraneSolver::skip_bead_rejected); false computes it as before
    cfg.skip_bead_rejected = data.value("line_search_skip_bead_rejected", true);
    // "line_search_bead_test": "displacement" (default) or "force", the original
    // test (MembraneSolver::bead_test_displacement)
    {
        const std::string t = data.value("line_search_bead_test", std::string("displacement"));
        if (t != "force" && t != "displacement")
            throw std::runtime_error("Input file: line_search_bead_test must be \"force\" or \"displacement\"");
        cfg.bead_test_displacement = t == "displacement";
    }
    // "line_search_bead_step": a line-search trial may move each bead by less than
    // this many bead radii (default 0.1). The bead moves at most this far per step.
    cfg.bead_step = data.value("line_search_bead_step", 0.1);
    if (!(cfg.bead_step > 0.0))
        throw std::runtime_error("Input file: line_search_bead_step must be positive");
    // "debug_dump": {"every": N}, for exact comparisons (Scripts/regression_compare.py)
    if (data.contains("debug_dump"))
    {
        cfg.debug_dump_every = data["debug_dump"].value("every", 0);
        if (cfg.debug_dump_every < 0)
            throw std::runtime_error("Input file: debug_dump.every must not be negative");
    }
    if (data.contains("remesher"))
    {
        const json &r = data["remesher"];
        cfg.remesher.present = true;
        cfg.remesher.size_max = require(r, "size_max", "remesher").get<double>();
        cfg.remesher.size_min = require(r, "size_min", "remesher").get<double>();
        const std::string mode = r.value("mode", std::string("curvature"));
        if (mode != "curvature" && mode != "isotropic")
            throw std::runtime_error("Input file: remesher.mode must be \"curvature\" or \"isotropic\", got \"" + mode +
                                     "\"");
        cfg.remesher.isotropic = mode == "isotropic";
        if (cfg.remesher.isotropic)
        {
            // refine_angle (the curvature sizing) is not used
            cfg.remesher.aspect_min = r.value("aspect_min", cfg.remesher.aspect_min);
            cfg.remesher.max_iterations = r.value("max_iterations", cfg.remesher.max_iterations);
            if (!(cfg.remesher.size_min > 0.0) || cfg.remesher.size_max < 2.0 * cfg.remesher.size_min)
                throw std::runtime_error("Input file: the isotropic remesher needs 0 < size_min and size_max >= 2 * size_min "
                                         "(the halves of a split edge must not be collapsible)");
            if (cfg.remesher.max_iterations < 1)
                throw std::runtime_error("Input file: remesher.max_iterations must be at least 1");
        }
        else
        {
            cfg.remesher.refine_angle = require(r, "refine_angle", "remesher").get<double>();
            cfg.remesher.aspect_min = require(r, "aspect_min", "remesher").get<double>();
        }
    }

    if (data.contains("Integration"))
        cfg.integration = data["Integration"].get<std::string>();
    else
        std::cout << "The integration method is not defined, using Gradient descent\n";
    cfg.bfgs_saved_states = data.value("BFGS_saved_states", 10);
    // "lbfgs": {"y": "force" | "gradient", "consistent_window": bool,
    //           "armijo": "norm" | "gradient", "scaling": bool}. Defaults gradient /
    // true / gradient / true; "force" / false / "norm" / false is the original
    // behaviour (LbfgsOptions in MembraneSolver.h)
    if (data.contains("lbfgs"))
    {
        const json &l = data["lbfgs"];
        const std::string y = l.value("y", std::string(cfg.lbfgs.gradient_y ? "gradient" : "force"));
        if (y != "force" && y != "gradient")
            throw std::runtime_error("Input file: lbfgs.y must be \"force\" or \"gradient\"");
        cfg.lbfgs.gradient_y = y == "gradient";
        cfg.lbfgs.consistent_window = l.value("consistent_window", cfg.lbfgs.consistent_window);
        const std::string armijo = l.value("armijo", std::string(cfg.lbfgs.gradient_armijo ? "gradient" : "norm"));
        if (armijo != "norm" && armijo != "gradient")
            throw std::runtime_error("Input file: lbfgs.armijo must be \"norm\" or \"gradient\"");
        cfg.lbfgs.gradient_armijo = armijo == "gradient";
        cfg.lbfgs.scaling = l.value("scaling", cfg.lbfgs.scaling);
        std::cout << "L-BFGS: y from " << (cfg.lbfgs.gradient_y ? "gradient" : "force") << " differences, consistent window "
                  << (cfg.lbfgs.consistent_window ? "on" : "off") << ", Armijo slope "
                  << (cfg.lbfgs.gradient_armijo ? "F.d" : "|d|^2") << ", H0 "
                  << (cfg.lbfgs.scaling ? "s.y/y.y I" : "I") << "\n";
        // Cylinder -> sphere without remeshing: gradient pairs with the old window
        // took huge tangential steps that broke the mesh
        if (cfg.lbfgs.gradient_y && !cfg.lbfgs.consistent_window)
            std::cout << "Warning: lbfgs.y = \"gradient\" without consistent_window was unstable in tests\n";
    }
    if (data.contains("stopping"))
    {
        const json &s = data["stopping"];
        StoppingParams &p = cfg.stopping;
        p.bfgs_switch = s.value("bfgs_switch", p.bfgs_switch);
        p.normal_stop = s.value("normal_stop", p.normal_stop);
        p.window = s.value("window", p.window);
        p.patience = s.value("patience", p.patience);
        p.E_floor = s.value("E_floor", p.E_floor);
        p.bfgs_tol_E = s.value("bfgs_tol_E", p.bfgs_tol_E);
        p.normal_tol_E = s.value("normal_tol_E", p.normal_tol_E);
        p.normal_tol_g = s.value("normal_tol_g", p.normal_tol_g);
        p.stall_steps = s.value("stall_steps", p.stall_steps);
        if (p.window < 1 || p.patience < 1 || p.stall_steps < 0)
            throw std::runtime_error("Input file: stopping.window and patience must be at least 1, stall_steps not negative");
        if (!(p.E_floor > 0.0) || p.bfgs_tol_E < 0.0 || p.normal_tol_E < 0.0 || p.normal_tol_g < 0.0)
            throw std::runtime_error("Input file: stopping.E_floor must be positive and the tolerances not negative");
    }
    if (data.contains("remesh_rollback"))
    {
        const json &s = data["remesh_rollback"];
        RemeshRollbackParams &p = cfg.remesh_rollback;
        p.max_rise = s.value("max_rise", p.max_rise);
        p.wait = s.value("wait", p.wait);
        if (p.max_rise < 0.0 || p.wait < 0)
            throw std::runtime_error("Input file: remesh_rollback.max_rise and wait must not be negative");
    }
    if (data.contains("polish"))
    {
        const json &s = data["polish"];
        PolishParams &p = cfg.polish;
        p.gd_steps = s.value("gd_steps", p.gd_steps);
        p.then = s.value("then", p.then);
        p.max_cycles = s.value("max_cycles", p.max_cycles);
        if (p.gd_steps < 0 || p.max_cycles < -1)
            throw std::runtime_error("Input file: polish.gd_steps must not be negative and max_cycles at least -1");
        if (p.then != "BFGS-Normal" && p.then != "BFGS")
            throw std::runtime_error("Input file: polish.then must be \"BFGS-Normal\" or \"BFGS\"");
    }

    if (data.contains("Switches"))
    {
        cfg.switches = data["Switches"].get<std::vector<std::string>>();
        cfg.switch_times = require(data, "Switch_times", top).get<std::vector<int>>();
        if (cfg.switch_times.size() != cfg.switches.size())
            throw std::runtime_error("Input file: \"Switches\" and \"Switch_times\" have different lengths");
        for (const std::string &sw : cfg.switches)
        {
            const auto &known = known_switches();
            if (std::find(known.begin(), known.end(), sw) == known.end())
                std::cout << "Warning: unknown switch \"" << sw << "\" will be ignored\n";
        }
    }

    if (data.contains("Displacement"))
        cfg.displacement = to_vector3(data, "Displacement", top);
    cfg.rescale = data.value("rescale", 1.0);
    if (data.contains("Initial_noise"))
    {
        cfg.has_initial_noise = true;
        cfg.initial_noise = data["Initial_noise"].get<double>();
    }
    cfg.harmonic = data.contains("Harmonic");

    if (data.contains("Field"))
    {
        cfg.has_field = true;
        cfg.field = data["Field"].get<std::string>();
        cfg.field_vals = require(data, "Field_vals", top).get<std::vector<double>>();
    }
    // Timestep is only read together with backtrack (as before)
    if (data.contains("backtrack"))
    {
        cfg.has_backtrack = true;
        cfg.backtrack = data["backtrack"].get<bool>();
        cfg.timestep = data.value("Timestep", 1e-4);
    }
    if (data.contains("momentum"))
    {
        cfg.has_momentum = true;
        cfg.momentum = data["momentum"].get<bool>();
    }

    if (data.contains("Energies"))
    {
        size_t i = 0;
        for (const json &e : data["Energies"])
        {
            const std::string where = "Energies[" + std::to_string(i++) + "]";
            cfg.energies.push_back({require(e, "Name", where).get<std::string>(),
                                    require(e, "constants", where).get<std::vector<double>>()});
            complete_constants(cfg.energies.back(), where);
        }
    }
    if (data.contains("Beads"))
    {
        size_t i = 0;
        for (const json &b : data["Beads"])
            cfg.beads.push_back(parse_bead(b, i++));
        for (size_t k = 0; k < cfg.beads.size(); k++)
            for (int partner : cfg.beads[k].partners)
                if (partner < 0 || size_t(partner) >= cfg.beads.size() || size_t(partner) == k)
                    throw std::runtime_error("Input file: Beads[" + std::to_string(k) + "] is bonded to bead " +
                                             std::to_string(partner) + ", which does not exist");
        // A rigid bond is listed by both beads, with the same length
        for (size_t k = 0; k < cfg.beads.size(); k++)
        {
            const BeadSpec &b = cfg.beads[k];
            for (size_t j = 0; j < b.bonds.size(); j++)
            {
                if (b.bonds[j] != "Rigid")
                    continue;
                const BeadSpec &other = cfg.beads[b.partners[j]];
                bool reciprocal = false;
                for (size_t m = 0; m < other.bonds.size(); m++)
                    if (other.bonds[m] == "Rigid" && size_t(other.partners[m]) == k &&
                        other.bonds_constants[m][0] == b.bonds_constants[j][0])
                        reciprocal = true;
                if (!reciprocal)
                    throw std::runtime_error("Input file: the \"Rigid\" bond of Beads[" + std::to_string(k) + "] to bead " +
                                             std::to_string(b.partners[j]) + " must also be listed by that bead, with the same length");
            }
        }
    }

    // A Shifted_LJ or Frenkel bond is listed by both beads, with the same constants
    for (size_t k = 0; k < cfg.beads.size(); k++)
    {
        const BeadSpec &b = cfg.beads[k];
        for (size_t j = 0; j < b.bonds.size(); j++)
        {
            if (b.bonds[j] != "Shifted_LJ" && b.bonds[j] != "Frenkel")
                continue;
            const BeadSpec &other = cfg.beads[b.partners[j]];
            bool reciprocal = false;
            for (size_t m = 0; m < other.bonds.size(); m++)
                if (other.bonds[m] == b.bonds[j] && size_t(other.partners[m]) == k &&
                    other.bonds_constants[m] == b.bonds_constants[j])
                    reciprocal = true;
            if (!reciprocal)
                throw std::runtime_error("Input file: the \"" + b.bonds[j] + "\" bond of Beads[" + std::to_string(k) + "] to bead " +
                                         std::to_string(b.partners[j]) + " must also be listed by that bead, with the same constants");
        }
    }

    cfg.raw = data;
    return cfg;
}

bool wants_continue(const std::string &path)
{
    json data = read_json(path);
    if (!(data.contains("continue_sim") && data["continue_sim"].is_boolean() && data["continue_sim"].get<bool>()))
        return false;
    if (!data.contains("Subfolder") || !data.contains("first_dir"))
        throw std::runtime_error("Input file: \"continue_sim\" is true, so \"first_dir\" and \"Subfolder\" are needed to find the run");
    std::string dir = data["first_dir"].get<std::string>() + data["Subfolder"].get<std::string>();
    if (!is_directory(dir))
        throw std::runtime_error("Input file: \"continue_sim\" is true but the run folder " + dir + " does not exist");
    return true;
}

Simulation::~Simulation()
{
    reset();
}

void Simulation::reset()
{
    // Everything holding MeshData must go before the mesh itself
    solver = MembraneSolver();
    Sim_handler = E_Handler();
    Options = RemeshOptions();
    Beads.clear();
    Interaction_container.clear();
    delete geometry;
    delete mesh;
    geometry = nullptr;
    mesh = nullptr;

    cfg = SimConfig();
    Energies.clear();
    Energy_constants.clear();
    V_bar = 0.0;
    A_bar = 0.0;
    dA = 0.0;
}

namespace
{
    // Data not on the current mesh (never built, or left on an older mesh) is
    // not carried over: the code that uses it rebuilds it
    template <typename D>
    D carry(const D &data, const ManifoldSurfaceMesh *from, ManifoldSurfaceMesh &to)
    {
        return data.getMesh() == from ? data.reinterpretTo(to) : D();
    }
}

MeshSnapshot take_snapshot(const Simulation &sim)
{
    MeshSnapshot s;
    s.mesh = sim.mesh->copy();
    s.geometry = sim.geometry->reinterpretTo(*s.mesh);
    ManifoldSurfaceMesh &m = *s.mesh;
    s.previous_grad = carry(sim.Sim_handler.Previous_grad, sim.mesh, m);
    s.current_grad = carry(sim.Sim_handler.Current_grad, sim.mesh, m);
    s.face_reference = carry(sim.Sim_handler.Face_reference, sim.mesh, m);
    s.H_vector_0 = carry(sim.solver.H_Vector_0, sim.mesh, m);
    s.dH_vector = carry(sim.solver.dH_Vector, sim.mesh, m);
    s.integrator_no_remesh_v = carry(sim.solver.No_remesh_list_v, sim.mesh, m);
    s.options_no_remesh_v = carry(sim.Options.No_remesh_list_v, sim.mesh, m);
    s.options_no_remesh = carry(sim.Options.No_remesh_list, sim.mesh, m);
    for (const Bead &bead : sim.Beads)
        s.bead_positions.push_back(bead.Pos);
    return s;
}

void restore_snapshot(Simulation &sim, MeshSnapshot &snap)
{
    ManifoldSurfaceMesh *old_mesh = sim.mesh;
    VertexPositionGeometry *old_geometry = sim.geometry;
    sim.mesh = snap.mesh.release();
    sim.geometry = snap.geometry.release();

    sim.solver.mesh = sim.mesh;
    sim.solver.geometry = sim.geometry;
    sim.Sim_handler.mesh = sim.mesh;
    sim.Sim_handler.geometry = sim.geometry;
    for (size_t i = 0; i < sim.Beads.size(); i++)
    {
        Bead &bead = sim.Beads[i];
        bead.mesh = sim.mesh;
        bead.geometry = sim.geometry;
        bead.Bead_I->mesh = sim.mesh;
        bead.Bead_I->geometry = sim.geometry;
        bead.Pos = snap.bead_positions[i];
    }

    // Moving the data detaches it from the old mesh before that is deleted
    sim.Sim_handler.Previous_grad = std::move(snap.previous_grad);
    sim.Sim_handler.Current_grad = std::move(snap.current_grad);
    sim.Sim_handler.Face_reference = std::move(snap.face_reference);
    sim.Sim_handler.Vertex_normals = VertexData<Vector3>(*sim.mesh);
    sim.solver.H_Vector_0 = std::move(snap.H_vector_0);
    sim.solver.dH_Vector = std::move(snap.dH_vector);
    sim.solver.No_remesh_list_v = std::move(snap.integrator_no_remesh_v);
    sim.Options.No_remesh_list_v = std::move(snap.options_no_remesh_v);
    sim.Options.No_remesh_list = std::move(snap.options_no_remesh);

    delete old_geometry;
    delete old_mesh;
    sim.geometry->refreshQuantities();
}

std::vector<double> energy_terms(Simulation &sim, double &E)
{
    std::vector<double> saved = sim.Sim_handler.Energy_values;
    E = 0.0;
    sim.Sim_handler.Calculate_energies(&E);
    std::vector<double> terms = sim.Sim_handler.Energy_values;
    sim.Sim_handler.Energy_values = saved;
    return terms;
}

int exploded_term(const std::vector<double> &before, const std::vector<double> &after, double max_rise)
{
    for (size_t i = 0; i < after.size() && i < before.size(); i++)
        if (!std::isfinite(after[i]) || after[i] - before[i] > max_rise * std::max(fabs(before[i]), 1.0))
            return int(i);
    return -1;
}

std::unique_ptr<Interaction> make_interaction(const BeadSpec &spec, ManifoldSurfaceMesh *mesh,
                                              VertexPositionGeometry *geometry,
                                              std::vector<double> &params)
{
    const std::string &type = spec.mem_inter;
    if (type == "Gravity" || type == "Pinch")
    {
        params.push_back(spec.pos.z);
        params.push_back(-1);
        params.push_back(spec.z_axis[0]);
        params.push_back(spec.z_axis[1]);
        params.push_back(spec.z_axis[2]);
        if (type == "Gravity")
            return make_unique_ptr<Gravity_Plane>(mesh, geometry, params);
        return make_unique_ptr<Pinch_Interaction>(mesh, geometry, params);
    }
    if (type == "Frenkel" || type == "Frenkel_Normal_nopush" || type == "Linear" ||
        type == "Linear_Normal" || type == "One_over_r_x")
    {
        params.push_back(spec.outside);
        if (type == "Frenkel")
            return make_unique_ptr<Frenkel>(mesh, geometry, params);
        if (type == "Frenkel_Normal_nopush")
            return make_unique_ptr<Frenkel_Normal>(mesh, geometry, params);
        if (type == "Linear")
            return make_unique_ptr<Linear>(mesh, geometry, params);
        if (type == "Linear_Normal")
            return make_unique_ptr<Linear_Normal>(mesh, geometry, params);
        return make_unique_ptr<One_over_r_Normal>(mesh, geometry, params);
    }
    if (type == "LJ")
    {
        params.push_back(spec.shift);
        return make_unique_ptr<LJ>(mesh, geometry, params);
    }
    if (type == "Shifted-LJ")
    {
        // LJ cut at rc and shifted so the energy is zero at the cutoff (WCA
        // when rc = 2^(1/6) sigma, the default). An explicit "shift" wins.
        double epsilon = params[0], sigma = params[1], rc = params[2];
        if (rc <= 0)
            throw std::runtime_error("Input file: Shifted-LJ needs a positive cutoff rc");
        double sr6 = pow(sigma / rc, 6);
        params.push_back(spec.has_shift ? spec.shift : -4 * epsilon * (sr6 * sr6 - sr6));
        return make_unique_ptr<LJ>(mesh, geometry, params);
    }
    if (type == "One_over_r")
        return make_unique_ptr<One_over_r>(mesh, geometry, params);
    if (type == "Adhesion") // E = -inter_str * covered area of the radius sphere (rc unused)
    {
        params.push_back(spec.shell_width);
        params.push_back(spec.shell_power);
        if (spec.has_patch)
        {
            // cosEdge, dCos = cos(theta_Wr - width) - cos(theta_Wr), the unit axis (see bead_geometry::patchWeight)
            const double theta = spec.patch_angle * PI / 180.0, width = spec.patch_width * PI / 180.0;
            params.push_back(std::cos(theta));
            params.push_back(std::cos(theta - width) - std::cos(theta));
            params.push_back(spec.patch_axis.x);
            params.push_back(spec.patch_axis.y);
            params.push_back(spec.patch_axis.z);
            params.push_back(spec.patch_free ? 1.0 : 0.0);
        }
        auto adhesion = make_unique_ptr<Adhesion>(mesh, geometry, params);
        // "outside": -1 is a bead inside the closed membrane (the faces that count face away from it), anything else the usual outside
        adhesion->side = spec.outside < 0.0 ? -1.0 : 1.0;
        adhesion->shellKind = bead_geometry::shellKindFromName(spec.shell_profile);
        adhesion->shellAlpha = spec.shell_alpha;
        return adhesion;
    }
    if (type == "Plane_adhesion")
    {
        // E = -inter_str * membrane area within rc of the plane through Pos
        // with normal Z_Axis; params = {W, sigma, delta, nx, ny, nz, back_repulsion}
        const auto kind = bead_geometry::shellKindFromName(spec.shell_profile);
        if (kind != bead_geometry::ShellKind::Cosine)
            params[2] = spec.radius * (1.0 + spec.shell_width); // cutoff of the profile in place of the layer width rc
        params.push_back(spec.z_axis[0]);
        params.push_back(spec.z_axis[1]);
        params.push_back(spec.z_axis[2]);
        params.push_back(spec.back_repulsion);
        auto plane = make_unique_ptr<Plane_Adhesion>(mesh, geometry, params);
        plane->shellKind = kind;
        plane->shellAlpha = spec.shell_alpha;
        return plane;
    }
    if (type == "None")
        return make_unique_ptr<No_mem_Inter>();

    throw std::runtime_error("Input file: unknown bead interaction mem_inter = \"" + type + "\"");
}

namespace
{

    // Default cutoff when "rc" is not given
    double default_rc(const BeadSpec &spec)
    {
        if (spec.mem_inter == "LJ" || spec.mem_inter == "Shifted-LJ")
            return spec.radius * pow(2, 1.0 / 6.0);
        if (spec.mem_inter == "Frenkel" || spec.mem_inter == "Frenkel_Normal_nopush")
            return spec.radius * 2.0;
        return -1;
    }

    // Post-process the constants that depend on the initial mesh
    void setup_energies(Simulation &sim)
    {
        VertexPositionGeometry *geometry = sim.geometry;
        sim.V_bar = geometry->totalVolume();
        sim.A_bar = geometry->totalArea();

        for (const EnergySpec &energy : sim.cfg.energies)
        {
            std::vector<double> constants = energy.constants;
            std::cout << "The constants for " << energy.name << " are ";
            for (double c : constants)
                std::cout << c << " ";
            std::cout << " \n";

            if (energy.name == "Volume_constraint")
            {
                // KV V_bar, a negative V_bar means the current volume
                if (constants[1] < 0)
                    constants[1] = geometry->totalVolume();
                sim.V_bar = constants[1];
            }
            if (energy.name == "Area_constraint")
            {
                // KA A_bar nu dA. With nu > 0 the target comes from the reduced volume
                // and is approached in steps of dA
                if (constants[2] > 0)
                {
                    double nu = constants[2];
                    sim.A_bar = pow(36 * PI * sim.V_bar * sim.V_bar / (nu * nu), 1.0 / 3.0);
                    double area = geometry->totalArea();
                    sim.dA = constants[3];
                    if ((sim.A_bar - area) * sim.dA < 0)
                        sim.dA = -sim.dA;
                    constants[1] = area + (sim.dA / (fabs(sim.dA))) * std::min(fabs(sim.dA), fabs(sim.A_bar - area));
                    std::cout << "The target Area is " << sim.A_bar << " from nu " << nu << " (current " << area << ")\n";
                }
                else if (constants[1] > 0)
                {
                    sim.A_bar = constants[1];
                    sim.dA = 0;
                }
                else
                {
                    sim.dA = 0;
                    sim.A_bar = geometry->totalArea();
                    constants[1] = sim.A_bar;
                }
                std::cout << "The target area is " << sim.A_bar << "\n";
            }
            if (energy.name == "Membrane_tension" || energy.name == "Excess_tension")
            {
                double A0 = geometry->totalArea();
                constants[1] = A0 * constants[1];
            }
            sim.Energies.push_back(energy.name);
            sim.Energy_constants.push_back(constants);
        }
    }

    // The unit axis of a "Normal" constrained bead: Constraint_constants, or (empty)
    // the mean normal of the interior vertices of the mesh as it is loaded
    Vector3 normal_constraint_axis(const BeadSpec &spec, size_t index, Simulation &sim)
    {
        Vector3 axis{0.0, 0.0, 0.0};
        const std::vector<double> &c = spec.constraint_constants;
        if (!c.empty())
            axis = Vector3({c[0], c[1], c[2]});
        else
        {
            // Area weighted: the sum of the (vector) areas of the faces around each interior vertex
            const VertexData<Vector3> &pos = sim.geometry->inputVertexPositions;
            for (Vertex v : sim.mesh->vertices())
            {
                if (v.isBoundary())
                    continue;
                for (Face f : v.adjacentFaces())
                {
                    Halfedge he = f.halfedge();
                    const Vector3 p0 = pos[he.vertex()];
                    const Vector3 p1 = pos[he.next().vertex()];
                    const Vector3 p2 = pos[he.next().next().vertex()];
                    axis += 0.5 * cross(p1 - p0, p2 - p0);
                }
            }
            if (!(axis.norm() > 0.0))
                throw std::runtime_error("Input file: Beads[" + std::to_string(index) + "] has the \"Normal\" Constraint without an axis, "
                                         "and the normals of the interior vertices of the mesh cancel; give \"Constraint_constants\": [nx, ny, nz]");
        }
        axis = axis.unit();
        std::cout << "Bead " << index << " moves only along its normal axis (" << axis.x << ", " << axis.y << ", " << axis.z << ")"
                  << (c.empty() ? ", the mean normal of the interior vertices" : "") << " in BFGS-Normal\n";
        return axis;
    }

    void setup_beads(Simulation &sim)
    {
        const std::vector<BeadSpec> &specs = sim.cfg.beads;
        // Reserve so the pointers handed out below stay valid
        sim.Beads.reserve(specs.size());
        sim.Interaction_container.reserve(specs.size());

        for (size_t i = 0; i < specs.size(); i++)
        {
            const BeadSpec &spec = specs[i];
            sim.Energies.push_back(spec.gradient_order);
            sim.Energy_constants.push_back({});

            std::vector<double> params = {spec.inter_str, spec.radius, spec.has_rc ? spec.rc : default_rc(spec)};
            sim.Interaction_container.push_back(make_interaction(spec, sim.mesh, sim.geometry, params));

            sim.Beads.push_back(Bead());
            Bead &bead = sim.Beads.back();
            bead.mesh = sim.mesh;
            bead.geometry = sim.geometry;
            bead.Pos = spec.pos;
            bead.strength = params[0];
            bead.sigma = params[1];
            bead.side = spec.outside < 0.0 ? -1.0 : 1.0;
            bead.Release_in_normal = spec.release_in_normal;
            bead.rc = params[2];
            bead.interaction = spec.mem_inter;
            bead.Bead_I = sim.Interaction_container.back().get();
            bead.Bead_I->Bead_1 = &bead;
            bead.Bead_id = i;

            bead.Bond_type = spec.bonds;
            bead.Interaction_constants_vector = spec.bonds_constants;
            bead.state = spec.state;
            bead.Constraint = spec.constraint;
            bead.Constraint_constants = spec.constraint_constants;
            if (spec.constraint == "Normal")
                bead.Constraint_axis = normal_constraint_axis(spec, i, sim);
            if (spec.has_velocity)
                bead.Velocity = spec.velocity;
            if (spec.has_final_pos)
                bead.FinalPos = spec.final_pos;
            bead.CoverageForce = Vector3({0.0, 0.0, 0.0});

            std::cout << "Bead " << i << ": " << spec.mem_inter << " radius " << bead.sigma << " cutoff " << bead.rc
                      << " state " << bead.state << "\n";
            // (Create_subjob_two_vesicle.py looks for this text in the binary to know that it handles beads inside)
            if (bead.side < 0.0)
                std::cout << "Bead " << i << " is inside the membrane: the Adhesion and Coverage energies count the faces whose normal points away from it\n";
        }

        // Bonds: bead i is connected to every bead listed in its "Beads" entry
        for (size_t i = 0; i < specs.size(); i++)
        {
            for (int partner : specs[i].partners)
                sim.Beads[i].Beads.push_back(&sim.Beads[partner]);
        }

        for (size_t i = 0; i < sim.Beads.size(); i++)
        {
            sim.Beads[i].Total_beads = sim.Beads.size();
            sim.Beads[i].Bead_id = i;
        }

        // Rigid bonds start at their length: both beads move along the bond
        std::vector<Bead *> bead_ptrs;
        for (Bead &bead : sim.Beads)
            bead_ptrs.push_back(&bead);
        Enforce_rigid_bonds(bead_ptrs);
        for (size_t i = 0; i < specs.size(); i++)
            if ((sim.Beads[i].Pos - specs[i].pos).norm() > 1e-10)
                std::cout << "Bead " << i << " moved from " << specs[i].pos << " to " << sim.Beads[i].Pos
                          << " to start its rigid bonds at their length\n";
    }

} // namespace

void build_simulation(const SimConfig &cfg, Simulation &sim, const std::string &resume_mesh)
{
    sim.cfg = cfg;

    std::unique_ptr<ManifoldSurfaceMesh> mesh_uptr;
    std::unique_ptr<VertexPositionGeometry> geometry_uptr;
    std::tie(mesh_uptr, geometry_uptr) = readManifoldSurfaceMesh(cfg.init_file);
    sim.mesh = mesh_uptr.release();
    sim.geometry = geometry_uptr.release();

    if (cfg.displacement.norm() > 0)
    {
        std::cout << "Displacing the membrane by " << cfg.displacement << " \n";
        sim.geometry->normalize(cfg.displacement);
    }
    sim.geometry->rescale(cfg.rescale);
    sim.geometry->refreshQuantities();

    setup_energies(sim);

    if (!resume_mesh.empty())
    {
        // Targets above come from init_file; nothing holds the mesh yet
        delete sim.geometry;
        delete sim.mesh;
        std::tie(mesh_uptr, geometry_uptr) = readManifoldSurfaceMesh(resume_mesh);
        sim.mesh = mesh_uptr.release();
        sim.geometry = geometry_uptr.release();
        sim.geometry->refreshQuantities();
    }

    setup_beads(sim);

    MembraneSolver &solver = sim.solver;
    E_Handler &Sim_handler = sim.Sim_handler;
    solver = MembraneSolver(sim.mesh, sim.geometry);
    Sim_handler = E_Handler(sim.mesh, sim.geometry, sim.Energies, sim.Energy_constants);
    Sim_handler.Trgt_vol = sim.V_bar;
    Sim_handler.Trgt_area = sim.A_bar;
    solver.recentering = cfg.recentering;
    solver.boundary = cfg.boundary;
    Sim_handler.boundary = cfg.boundary;
    Sim_handler.energy_memo_mode = cfg.energy_memo_mode;
    for (Bead &bead : sim.Beads)
    {
        solver.Add_bead(&bead);
        Sim_handler.Add_Bead(&bead);
    }
    solver.Sim_handler = &Sim_handler;

    solver.Field = cfg.has_field ? cfg.field : "None";
    solver.Field_vals = cfg.field_vals;
    solver.backtrack = cfg.backtrack;
    if (cfg.has_backtrack)
        solver.timestep = cfg.timestep;
    if (cfg.has_momentum)
        solver.momentum = cfg.momentum;
    solver.m = cfg.bfgs_saved_states;
    solver.lbfgs = cfg.lbfgs;
    solver.warm_start_factor = cfg.warm_start_factor;
    solver.skip_bead_rejected = cfg.skip_bead_rejected;
    solver.bead_test_displacement = cfg.bead_test_displacement;
    solver.bead_step = cfg.bead_step;

    if (cfg.remesher.present)
    {
        sim.Options.max_absolute_length = cfg.remesher.size_max;
        sim.Options.min_absolute_length = cfg.remesher.size_min;
        sim.Options.isotropic = cfg.remesher.isotropic;
        if (cfg.remesher.isotropic)
        {
            // refine_angle keeps the RemeshOptions default (not used)
            if (cfg.remesher.aspect_min > 0.0)
                sim.Options.aspect_min = cfg.remesher.aspect_min;
            sim.Options.maxIterations = cfg.remesher.max_iterations;
        }
        else
        {
            sim.Options.refine_angle = cfg.remesher.refine_angle;
            sim.Options.aspect_min = cfg.remesher.aspect_min;
            sim.Options.maxIterations = 1;
        }
    }

    std::cout << "The energy elements are ";
    for (const std::string &name : sim.Energies)
        std::cout << name << " ";
    std::cout << "\n";
}

bool parse_command_line(int argc, char **argv, std::string &config_path, bool &check_only)
{
    config_path.clear();
    check_only = false;
    for (int i = 1; i < argc; i++)
    {
        std::string arg = argv[i];
        if (arg == "--check")
            check_only = true;
        else if (config_path.empty())
            config_path = arg;
        else if (!arg.empty() && arg.find_first_not_of("0123456789") == std::string::npos)
            std::cout << "Note: the extra argument " << arg << " (old Nsim) is ignored\n";
        else
            config_path.clear(), i = argc; // unknown argument: print the usage
    }
    if (config_path.empty())
    {
        std::cerr << "Usage: " << argv[0] << " <input.json or runs directory> [--check]\n";
        return false;
    }
    return true;
}

std::string build_descriptive_name(const Simulation &sim)
{
    std::string Directory = "";
    std::stringstream stream;
    auto fixed4 = [&stream](double x)
    {
        stream.str(std::string());
        stream << std::fixed << std::setprecision(4) << x;
        return stream.str();
    };

    size_t bead_counter = 0;
    for (size_t z = 0; z < sim.Energies.size(); z++)
    {
        const std::string &name = sim.Energies[z];
        Directory += name + "_";
        if ((name == "Bead" || name == "H1_Bead" || name == "H2_Bead") && bead_counter < sim.Beads.size())
        {
            const Bead &bead = sim.Beads[bead_counter];
            Directory += "radius_" + fixed4(bead.sigma) + "_";
            Directory += bead.interaction + "_";
            Directory += "str_" + fixed4(bead.strength) + "_";
            if (bead.Constraint == "Radial")
                Directory += "theta_const_" + fixed4(bead.Constraint_constants[0]) + "_";
            bead_counter += 1;
        }
        for (double c : sim.Energy_constants[z])
            Directory += fixed4(c) + "_";
    }

    if (sim.cfg.has_field)
    {
        Directory += sim.solver.Field + "_";
        for (double v : sim.solver.Field_vals)
            Directory += fixed4(v) + "_";
    }

    bool bonds_exist = false;
    for (const Bead &bead : sim.Beads)
    {
        if (bead.Bond_type.size() > 0 && !bonds_exist)
        {
            Directory += "Bonds_";
            bonds_exist = true;
        }
        for (size_t j = 0; j < bead.Bond_type.size(); j++)
            Directory += bead.Bond_type[j] + "_" + fixed4(bead.Interaction_constants_vector[j][0]) + "_";
    }

    for (const std::string &sw : sim.cfg.switches)
        Directory += "Switch_" + sw + "_";

    if (!Directory.empty() && Directory.back() == '_')
        Directory.pop_back();
    return Directory;
}

void make_dirs(const std::string &path)
{
    // mkdir -p: create every missing component
    for (size_t pos = 1; pos <= path.size(); pos++)
    {
        if (pos != path.size() && path[pos] != '/')
            continue;
        std::string prefix = path.substr(0, pos);
        if (mkdir(prefix.c_str(), S_IRWXU | S_IRWXG | S_IROTH | S_IXOTH) != 0 && errno != EEXIST)
            throw std::runtime_error("Could not create the directory " + prefix + ": " + std::strerror(errno));
    }
}

std::string make_numbered_dir(const std::string &first_dir)
{
    make_dirs(first_dir);
    for (int dir_counter = 1;; dir_counter++)
    {
        std::string candidate = first_dir + std::to_string(dir_counter) + "/";
        if (mkdir(candidate.c_str(), S_IRWXU | S_IRWXG | S_IROTH | S_IXOTH) == 0)
            return candidate;
        if (errno != EEXIST) // taken numbers (also by a job started at the same time) are skipped
            throw std::runtime_error("Could not create the output directory " + candidate + ": " + std::strerror(errno));
    }
}

void record_run(const std::string &first_dir, const std::string &run_dir, const std::string &descriptive_name,
                const std::string &config_path)
{
    // One line per run: folder, descriptive name, input file. A single short
    // append, so concurrent jobs writing to the same index do not interleave.
    std::string folder = run_dir.substr(first_dir.size());
    std::ostringstream line;
    line << folder << "\t" << descriptive_name << "\t" << config_path << "\n";
    std::ofstream index(first_dir + "runs_index.txt", std::ios_base::app);
    index << line.str() << std::flush;
}

std::vector<std::string> open_output_files(const Simulation &sim, const std::string &basic_name, bool append)
{
    std::ios_base::openmode mode = append ? std::ios_base::app : std::ios_base::out;

    std::ofstream Sim_data(basic_name + "Output_data.txt", mode);
    if (!append)
    {
        Sim_data << "time step Volume Area ";
        for (const std::string &name : sim.Energies)
            Sim_data << name << " ";
        Sim_data << " Total_E grad_norm backtrackstep";
        if (std::find(sim.Energies.begin(), sim.Energies.end(), "Bilayer") != sim.Energies.end())
            Sim_data << " Delta_a"; // the last column of every row
        Sim_data << "\n";
    }
    Sim_data.close();

    std::vector<std::string> Bead_filenames;
    for (size_t i = 0; i < sim.Beads.size(); i++)
    {
        Bead_filenames.push_back(basic_name + "Bead_" + std::to_string(i) + "_data.txt");
        std::ofstream Bead_data(Bead_filenames[i], mode);
        if (!append)
            Bead_data << "####### This data is taken every " << sim.cfg.save_interval
                      << " steps just like the mesh radius is " << sim.Beads.back().sigma << " \n";
    }

    if (sim.cfg.count_remesh)
    {
        std::ofstream Remeshing_count(basic_name + "Remeshing_count.txt", std::ios_base::app);
        Remeshing_count << "#### timestep remeshing_operations nVertices nEdges nFaces \n";
    }
    if (sim.cfg.remesh_log)
    {
        // Fractions are of all edges; "bad" edges are long, short or flip
        // (RemeshMonitor.h), before and after the remesh at that step
        std::ofstream Remesh_log(basic_name + "Remesh_log.txt", mode);
        if (!append)
            Remesh_log << "# timestep steps_since_last operations nVertices bad_before long_before short_before "
                          "flip_before bad_after long_after short_after flip_after E_before E_after\n";
    }
    return Bead_filenames;
}

void Save_mesh(ManifoldSurfaceMesh *mesh, VertexPositionGeometry *geometry, const std::string &basic_name,
               size_t current_t)
{
    std::ofstream o(basic_name + "membrane_" + std::to_string(current_t) + ".obj");
    o << "#This is a meshfile from a saved state\n";
    for (Vertex v : mesh->vertices())
    {
        Vector3 Pos = geometry->inputVertexPositions[v];
        o << "v " << Pos.x << " " << Pos.y << " " << Pos.z << "\n";
    }
    for (Face f : mesh->faces())
    {
        o << "f";
        for (Vertex v : f.adjacentVertices())
            o << " " << v.getIndex() + 1;
        o << "\n";
    }
}

void Save_forces(Simulation &sim, const std::string &basic_name, size_t current_t)
{
    std::vector<VertexData<Vector3>> forces;
    sim.Sim_handler.Calculate_term_forces(forces);

    const std::string dir = basic_name + "Forces/";
    make_dirs(dir);
    const std::vector<std::string> &names = sim.Energies;
    const std::string step = std::to_string(current_t);
    for (size_t i = 0; i < names.size(); i++)
    {
        size_t same = 0, before = 0; // terms with this name, and how many come first
        for (size_t j = 0; j < names.size(); j++)
        {
            if (names[j] == names[i])
            {
                same++;
                if (j < i)
                    before++;
            }
        }
        std::string label = names[i];
        if (same > 1 || label == "Bead")
            label += "_" + std::to_string(before);

        std::ofstream o(dir + label + "_" + step + ".txt");
        o << "# " << label << " force (minus the energy gradient) at step " << step << " on each of the "
          << sim.mesh->nVertices() << " vertices, x y z, in the vertex order of membrane_" << step << ".obj\n";
        o << std::setprecision(10);
        for (Vertex v : sim.mesh->vertices())
        {
            const Vector3 &f = forces[i][v];
            o << f.x << " " << f.y << " " << f.z << "\n";
        }
    }
}
