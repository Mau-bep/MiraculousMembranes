// GEOMETRIC FLOW

// #include <stdlib.h>
#include <unistd.h>

#include <omp.h>

#include <sys/stat.h>
#include <iostream>
#include <fstream>
#include <string>
#include <sstream>
#include <algorithm>
#include <map>
#include <limits>

#include <dirent.h>

#include "geometrycentral/surface/manifold_surface_mesh.h"
#include "geometrycentral/surface/meshio.h"
#include "geometrycentral/surface/vertex_position_geometry.h"

#include "geometrycentral/surface/remeshing.h"

#include "geometrycentral/surface/simple_polygon_mesh.h"
#include "geometrycentral/surface/surface_mesh_factories.h"

#include <chrono>

#include "polyscope/polyscope.h"
#include "polyscope/surface_mesh.h"

#include "args/args.hxx"
#include "imgui.h"

#include "MembraneSolver.h"
#include "Beads.h"
#include "Interaction.h"
#include "BeadGeometry.h"

#include <nlohmann/json.hpp>
using json = nlohmann::json;

using namespace geometrycentral;
using namespace geometrycentral::surface;
using namespace std;

// == Geometry-central data
std::unique_ptr<ManifoldSurfaceMesh> mesh_uptr;
std::unique_ptr<VertexPositionGeometry> geometry_uptr;
// so we can more easily pass these to different classes
ManifoldSurfaceMesh *mesh;
VertexPositionGeometry *geometry;

// Polyscope visualization handle, to quickly add data to the surface
// polyscope::SurfaceMesh* psMesh;

// Some global variables
float TIMESTEP = -4;
float kappa = 1.0;

float H0 = 1.0;
float V_bar = (4 / 3) * PI * 10;

float nu;

float c0;

float P0 = 10000.0;
float KA = 1.0000;
float KB = 0.000001;
float Kd = 0.0;
double TS = 0.001;

double Curv_adap = 0.0;
double Min_rel_length = 0.1;
double trgt_len;
double avg_remeshing;
bool edge_length_adj;
VertexData<Vector3> ORIG_VPOS; // original vertex positions
Vector3 CoM;                   // original center of mass

MembraneSolver solver;
Bead Bead_1;

std::array<double, 3> BLUE = {0.11, 0.388, 0.89};
// glm::vec<3, float> ORANGE_VEC = {1, 0.65, 0};
std::array<double, 3> ORANGE = {1, 0.65, 0};

void showSelected()
{
    // pass
}

int Last_step(std::string base_dir)
{

    DIR *dh;
    struct dirent *contents;
    dh = opendir(base_dir.c_str());
    std::cout << base_dir << "\n";
    int index_underscore;
    int index_dot;
    string max_name;
    size_t max_index = 0;
    size_t current_index = 0;

    if (!dh)
    {
        std::cout << "The given directory is not found";
        return -1;
    }
    while ((contents = readdir(dh)) != NULL)
    {
        std::string name = contents->d_name;
        // std::cout<<"filename is "<<name<<" \n";
        // std::cout<<"Find t is"<<name.find('t')<<endl;

        if (name.size() > 7 && name.find('t') > 100)
        {
            index_underscore = name.find('_');
            index_dot = name.find('.');
            string str_index = name.substr(index_underscore + 1, index_dot - index_underscore - 1);
            // std::cout << str_index << endl;

            // I need to avoid the final state
            // std::cout<<"str_index is" << str_index <<"\n";
            if (str_index[0] == 'f')
            {
                continue;
            }
            current_index = stoi(str_index);
            // std::cout<<current_index<<endl;
            if (current_index > max_index)
            {
                max_index = current_index;
                max_name = name;
            }

            // std::cout << name.substr(2) << endl;
        }
    }
    std::cout << "The biggest index is " << max_index << endl;
    closedir(dh);

    return max_index;
}

void Save_mesh(std::string basic_name, size_t current_t)
{
    // Build member variables: mesh, geometry
    Vector3 Pos;
    std::ofstream o(basic_name + "Mem_" + std::to_string(current_t) + ".obj");
    o << "#This is a meshfile from a saved state\n";

    for (Vertex v : mesh->vertices())
    {
        Pos = geometry->inputVertexPositions[v];
        o << "v " << Pos.x << " " << Pos.y << " " << Pos.z << "\n";
    }

    // I need to save the faces now

    for (Face f : mesh->faces())
    {
        o << "f";

        for (Vertex v : f.adjacentVertices())
        {
            o << " " << v.getIndex() + 1;
        }
        o << "\n";
    }

    return;
}

void Save_mesh(std::string basic_name, bool arcsim_remeshing, size_t current_t)
{
    // Build member variables: mesh, geometry
    Vector3 Pos;
    std::ofstream o;
    if (arcsim_remeshing)
    {
        o.open(basic_name + "Mem_arc_" + std::to_string(current_t) + ".obj");
    }
    else
    {
        o.open(basic_name + "Mem_common_" + std::to_string(current_t) + ".obj");
    }
    o << "#This is a meshfile from a saved state\n";

    for (Vertex v : mesh->vertices())
    {
        Pos = geometry->inputVertexPositions[v];
        o << "v " << Pos.x << " " << Pos.y << " " << Pos.z << "\n";
    }

    // I need to save the faces now

    for (Face f : mesh->faces())
    {
        o << "f";

        for (Vertex v : f.adjacentVertices())
        {
            o << " " << v.getIndex() + 1;
        }
        o << "\n";
    }

    return;
}

std::vector<std::string> split(std::string s, std::string delimiter)
{
    size_t pos_start = 0, pos_end, delim_len = delimiter.length();
    std::string token;
    std::vector<std::string> res;

    while ((pos_end = s.find(delimiter, pos_start)) != std::string::npos)
    {
        token = s.substr(pos_start, pos_end - pos_start);
        pos_start = pos_end + delim_len;
        res.push_back(token);
    }

    res.push_back(s.substr(pos_start));
    return res;
}

double Interaction_E_from_Output(std::string filename)
{

    std::ifstream Output_data(filename);
    if (!Output_data.is_open())
    {
        cerr << "Error opening the file!" << endl;
        return 1;
    }

    string line;
    int counter = 0;
    double E_I = 0.0;

    while (std::getline(Output_data, line))
    {
        std::vector<std::string> splitted = split(line, " ");
        if (line[0] == '#' || line[0] == 'V')
        {
            std::cout << "First line\n";
            continue;
        }
        if (splitted.size() > 10)
        {
            // std::cout<<splitted[6] <<" \n";
            E_I = std::stod(splitted[6]);
        }

        // I want the first three
    }
    Output_data.close();

    return E_I;
}

//
double CalculateCoverage(std::string Simdir, int Step, Vector3 BeadPos, double radius, double rc)
{
    std::tie(mesh_uptr, geometry_uptr) = readManifoldSurfaceMesh(Simdir + "membrane_" + std::to_string(Step) + ".obj");
    mesh = mesh_uptr.release();
    geometry = geometry_uptr.release();

    // Now we need to calculate the coverage
    double A_covered = 0.0;
    double FaceArea;
    Vector3 Normal;
    Vector3 rij;
    Vector3 Vert_pos;
    double r_dist;
    size_t v;

    for (Face f : mesh->faces())
    {
        FaceArea = geometry->faceArea(f);
        Normal = geometry->faceNormal(f);

        for (Vertex vi : f.adjacentVertices())
        {
            v = vi.getIndex();
            Vert_pos = geometry->inputVertexPositions[v];
            rij = (BeadPos - Vert_pos);
            r_dist = rij.norm();
            rij = rij.unit();

            if ((dot(rij, Normal) > 0.0 && r_dist < std::min(rc, radius * 1.3)))
            {
                A_covered += FaceArea / 3.0;
                // std::cout<<"Dot"<< dot(rij,Normal)<<"\t";
            }
        }
    }
    return A_covered / (4 * PI * radius * radius);
}

// squared distance from point P to triangle (A,B,C) using Christer Ericson's algorithm
static double pointTriangleDist2(const Vector3 &P, const Vector3 &A, const Vector3 &B, const Vector3 &C)
{
    Vector3 AB = B - A;
    Vector3 AC = C - A;
    Vector3 AP = P - A;

    double d1 = dot(AB, AP);
    double d2 = dot(AC, AP);
    if (d1 <= 0.0 && d2 <= 0.0)
        return (P - A).norm2();

    Vector3 BP = P - B;
    double d3 = dot(AB, BP);
    double d4 = dot(AC, BP);
    if (d3 >= 0.0 && d4 <= d3)
        return (P - B).norm2();

    double vc = d1 * d4 - d3 * d2;
    if (vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0)
    {
        double v = d1 / (d1 - d3);
        Vector3 proj = A + AB * v;
        return (P - proj).norm2();
    }

    Vector3 CP = P - C;
    double d5 = dot(AB, CP);
    double d6 = dot(AC, CP);
    if (d6 >= 0.0 && d5 <= d6)
        return (P - C).norm2();

    double vb = d5 * d2 - d1 * d6;
    if (vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0)
    {
        double w = d2 / (d2 - d6);
        Vector3 proj = A + AC * w;
        return (P - proj).norm2();
    }

    double va = d3 * d6 - d5 * d4;
    if (va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0)
    {
        double w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
        Vector3 proj = B + (C - B) * w;
        return (P - proj).norm2();
    }

    // inside face region
    double denom = 1.0 / (va + vb + vc);
    double v = vb * denom;
    double w = vc * denom;
    Vector3 proj = A + AB * v + AC * w;
    return (P - proj).norm2();
}

// Calculate coverage by summing solid angles of triangles near the bead
// Uses formula (van Oosterom & Strackee):
// Omega = 2 * atan2( a . (b x c), 1 + a.b + b.c + c.a ) for unit vectors a,b,c
double CalculateCoverageSolidAngle(std::string Simdir, int Step, Vector3 BeadPos, double radius, double rc)
{
    std::tie(mesh_uptr, geometry_uptr) = readManifoldSurfaceMesh(Simdir + "membrane_" + std::to_string(Step) + ".obj");
    mesh = mesh_uptr.release();
    geometry = geometry_uptr.release();

    double totalOmega = 0.0;
    Vector3 FaceNormal;
    double thresh2 = (radius + rc) * (radius + rc) / 4;
    // I can also do an orientation check
    for (Face f : mesh->faces())
    {
        FaceNormal = geometry->faceNormal(f);

        // get triangle vertices
        std::array<Vector3, 3> P;
        int i = 0;
        for (Vertex v : f.adjacentVertices())
        {
            P[i++] = geometry->inputVertexPositions[v];
            if (i >= 3)
                break;
        }

        // coarse selection: squared distance from bead center to triangle
        double d2 = pointTriangleDist2(BeadPos, P[0], P[1], P[2]);
        if (d2 > thresh2)
            continue;

        // vectors from bead center to triangle vertices
        Vector3 r0 = P[0] - BeadPos;
        Vector3 r1 = P[1] - BeadPos;
        Vector3 r2 = P[2] - BeadPos;

        FaceNormal = FaceNormal.unit();
        Vector3 beadToFace = (P[0] + P[1] + P[2]) / 3.0 - BeadPos;
        if (dot(FaceNormal, beadToFace) > 0.0)
        {
            continue; // triangle facing away from bead, it does not contribute
        }

        double n0 = r0.norm();
        double n1 = r1.norm();
        double n2 = r2.norm();
        if (n0 <= 0.0 || n1 <= 0.0 || n2 <= 0.0)
            continue;

        Vector3 a = r0 / n0;
        Vector3 b = r1 / n1;
        Vector3 c = r2 / n2;

        double numer = dot(a, cross(b, c));
        double denom = 1.0 + dot(a, b) + dot(b, c) + dot(c, a);
        double omega = 2.0 * std::atan2(numer, denom);
        // omega can be negative depending on orientation; take abs
        totalOmega += std::abs(omega);
    }

    double coveredFraction = totalOmega / (4.0 * PI);
    return coveredFraction;
}

// Same coverage the Coverage energy uses: sum over faces of the cosine shell
// weight times |omega| / 4pi, with the face selection of bead_geometry
double CalculateCoverageBeadGeometry(std::string Simdir, int Step, Vector3 BeadPos, double radius, double shellWidth = 0.25, double shellPower = 1.0)
{
    std::tie(mesh_uptr, geometry_uptr) = readManifoldSurfaceMesh(Simdir + "membrane_" + std::to_string(Step) + ".obj");
    mesh = mesh_uptr.release();
    geometry = geometry_uptr.release();

    double coveredFraction = 0.0;
    for (Face f : mesh->faces())
    {
        const bead_geometry::FaceCoverageData faceData =
            bead_geometry::evaluateFaceCoverage(*geometry, f, BeadPos, radius, shellWidth, shellPower);

        if (!faceData.selected)
            continue;

        coveredFraction += faceData.weight * faceData.omegaUnsigned / (4.0 * bead_geometry::PI_VALUE);
    }
    return coveredFraction;
}

// Coverage as the fraction of directions from the bead centre that are hidden
// by at least one face selected by bead_geometry (unweighted). Directions are
// a Fibonacci lattice on the unit sphere, each worth 4pi / nDirections.
// Returns {fraction hit at least once, fraction hit two or more times}; the
// second one flags membrane folded over itself in the contact shell.
std::pair<double, double> CalculateCoverageRays(std::string Simdir, int Step, Vector3 BeadPos, double radius, int nDirections = 20000, double shellWidth = 0.25, double shellPower = 1.0)
{
    std::tie(mesh_uptr, geometry_uptr) = readManifoldSurfaceMesh(Simdir + "membrane_" + std::to_string(Step) + ".obj");
    mesh = mesh_uptr.release();
    geometry = geometry_uptr.release();

    std::vector<Vector3> directions(nDirections);
    const double goldenAngle = PI * (3.0 - std::sqrt(5.0));
    for (int i = 0; i < nDirections; i++)
    {
        double z = 1.0 - 2.0 * (i + 0.5) / nDirections;
        double rxy = std::sqrt(1.0 - z * z);
        double phi = goldenAngle * i;
        directions[i] = Vector3{rxy * std::cos(phi), rxy * std::sin(phi), z};
    }

    std::vector<int> hits(nDirections, 0);
    for (Face f : mesh->faces())
    {
        const bead_geometry::FaceCoverageData faceData =
            bead_geometry::evaluateFaceCoverage(*geometry, f, BeadPos, radius, shellWidth, shellPower);

        if (!faceData.selected)
            continue;

        Halfedge he = f.halfedge();
        Vector3 a = (geometry->inputVertexPositions[he.vertex()] - BeadPos).unit();
        Vector3 b = (geometry->inputVertexPositions[he.next().vertex()] - BeadPos).unit();
        Vector3 c = (geometry->inputVertexPositions[he.next().next().vertex()] - BeadPos).unit();

        double triple = dot(a, cross(b, c));
        if (std::abs(triple) < bead_geometry::EPS)
            continue;
        double s = (triple > 0.0) ? 1.0 : -1.0;

        // d lies in the spherical triangle abc iff it is on the inner side
        // of the three great circles through its edges
        Vector3 nab = s * cross(a, b);
        Vector3 nbc = s * cross(b, c);
        Vector3 nca = s * cross(c, a);

        // Bounding cap around the mean direction, to skip far directions
        Vector3 m = (a + b + c).unit();
        double cosCap = std::min({dot(m, a), dot(m, b), dot(m, c)}) - 1e-9;

        for (int i = 0; i < nDirections; i++)
        {
            const Vector3 &d = directions[i];
            if (cosCap > 0.0 && dot(d, m) < cosCap)
                continue;
            if (dot(d, nab) >= 0.0 && dot(d, nbc) >= 0.0 && dot(d, nca) >= 0.0)
                hits[i]++;
        }
    }

    int covered = 0;
    int multilayer = 0;
    for (int h : hits)
    {
        if (h >= 1)
            covered++;
        if (h >= 2)
            multilayer++;
    }
    return {double(covered) / nDirections, double(multilayer) / nDirections};
}

// A planar membrane is a run with "boundary": true (open sheet): there is no volume
// constraint, so the columns of Output_data.txt are not the ones of a closed vesicle
bool IsPlanar(std::string Subdir)
{
    std::ifstream JsonFile(Subdir + "Input_file.json");
    if (!JsonFile.is_open())
        return false;
    json Data = json::parse(JsonFile);
    return Data.value("boundary", false);
}

// Area, every energy term and Total_E of the last row of Output_data.txt, by the names in
// its header (time step Volume Area <energy terms> Total_E ...). A repeated name, like the
// two Bead columns, gets _0, _1, ... The terms depend on the energies of the run, so the
// columns are found by name and not by position.
std::vector<std::pair<std::string, double>> ReadFinalEnergies(std::string Subdir)
{
    std::vector<std::pair<std::string, double>> Result;
    std::ifstream Output_data(Subdir + "Output_data.txt");
    if (!Output_data.is_open())
    {
        std::cout << "ERROR OPENING " << Subdir << "Output_data.txt\n";
        return Result;
    }

    std::string line, last, header_line;
    std::getline(Output_data, header_line);
    while (std::getline(Output_data, line))
        if (!line.empty() && line[0] != '#')
            last = line;

    std::vector<std::string> header, values;
    std::string token;
    std::istringstream hs(header_line), vs(last);
    while (hs >> token)
        header.push_back(token);
    while (vs >> token)
        values.push_back(token);

    auto area = std::find(header.begin(), header.end(), "Area");
    auto total = std::find(header.begin(), header.end(), "Total_E");
    if (area == header.end() || total == header.end() || values.size() < header.size())
    {
        std::cout << "Output_data.txt in " << Subdir << " has no Area / Total_E columns\n";
        return Result;
    }

    std::map<std::string, int> count;
    for (auto it = header.begin(); it != header.end(); it++)
        count[*it]++;
    std::map<std::string, int> seen;
    for (auto it = area; it <= total; it++)
    {
        std::string name = *it;
        if (count[name] > 1)
            name += "_" + std::to_string(seen[name]++);
        Result.push_back({name, std::stod(values[it - header.begin()])});
    }
    return Result;
}

std::vector<double> ReadCoverage(std::string Subdir, bool planar = false)
{
    std::vector<double> Coverage_data(0);
    // We first need to read the params
    std::fstream JsonFile;
    JsonFile.open(Subdir + "Input_file.json", std::ios::in);
    //
    if (!JsonFile.is_open())
    {
        std::cout << "ERROR OPENING THE FILE D:\n";
        return Coverage_data;
    }
    json Data = json::parse(JsonFile);
    // Ok so we parsed the data, which numbers do you need
    // Ineed KA, KB, Bead radius and interaction strenght
    double KA = 0;
    double KB = 0;
    for (auto Energy : Data["Energies"])
    {
        if (Energy["Name"] == "Bending" || Energy["Name"] == "Bending_tan")
        {
            KB = Energy["constants"][0];
        }
        if (Energy["Name"] == "Surface_tension" || Energy["Name"] == "Membrane_tension" || Energy["Name"] == "Excess_tension")
        {
            KA = Energy["constants"][0];
        }
    }
    // I now need the bead radius
    double r = 0;
    double rc = 0;
    double KI = 0;
    double shellWidth = 0.25; // Adhesion shell, as in the run

    double shellPower = 1.0;

    for (auto Bead_data : Data["Beads"])
    {
        // We technically only have 1 bead
        r = Bead_data["radius"];
        if (Bead_data.contains("rc"))
        {
            rc = Bead_data["rc"];
        }
        KI = Bead_data["inter_str"];
        shellWidth = Bead_data.value("shell_width", 0.25);
        shellPower = Bead_data.value("shell_power", 1.0);
        if (Bead_data.value("shell_profile", std::string("cosine")) != "cosine")
        {
            // A Frenkel, LJ or Morse adhesion has no cosine shell: the coverage is measured with the plain default one
            // (half width 0.25 of the radius), the same for every profile
            shellWidth = 0.25;
            shellPower = 1.0;
        }
    }

    int FinalStep = Last_step(Subdir);
    // I need the bead position so i need to read the bead file
    std::ifstream Bead_data(Subdir + "Bead_0_data.txt");
    std::string line;
    int StepCurrent = 0;
    Vector3 BeadPos;
    while (std::getline(Bead_data, line))
    {
        std::vector<std::string> splitted = split(line, " ");
        if (line[0] == '#')
            continue;
        // std::cout << splitted[0] << " \n";
        StepCurrent = std::stoi(splitted[0]);
        BeadPos.x = std::stod(splitted[1]);
        BeadPos.y = std::stod(splitted[2]);
        BeadPos.z = std::stod(splitted[3]);
    }

    std::cout << "My old method said the last step is " << FinalStep << " and the new one says " << StepCurrent << " \n";

    // double A_covered = CalculateCoverage(Subdir, FinalStep, BeadPos, r, rc);
    // double A_covered = CalculateCoverageSolidAngle(Subdir, FinalStep, BeadPos, r, rc);
    double A_covered = CalculateCoverageBeadGeometry(Subdir, FinalStep, BeadPos, r, shellWidth, shellPower);

    // Ok then we have everything no?
    Coverage_data.push_back(KA);
    Coverage_data.push_back(KB);
    Coverage_data.push_back(KI);
    Coverage_data.push_back(r);
    Coverage_data.push_back(rc);
    Coverage_data.push_back(A_covered);

    std::pair<double, double> RayCoverage = CalculateCoverageRays(Subdir, FinalStep, BeadPos, r, 20000, shellWidth, shellPower);
    Coverage_data.push_back(RayCoverage.first);
    Coverage_data.push_back(RayCoverage.second);
    if (planar)
        Coverage_data.push_back(BeadPos.x); // the sheet starts in the plane x = 0
    return Coverage_data;
}

int main(int argc, char **argv)
{

    //
    std::fstream JsonFile;
    JsonFile.open(argv[1], std::ios::in);
    json Data = json::parse(JsonFile);
    //
    std::cout << "Here\n";

    std::string SimsDir = Data["first_dir"];

    DIR *FD;
    struct dirent *in_file;
    const char *target_dir = SimsDir.c_str();

    FD = opendir(target_dir);
    if (FD == NULL)
    {
        fprintf(stderr, "Error : Failed to open target directory - %s\n", strerror(errno));
        return 1;
    }

    std::vector<std::string> Subdirs;
    while ((in_file = readdir(FD)))
    {
        // Ok so here in_file->d_name is the name of the file. I only want to check the ones that can be converted into numbers
        if (isdigit(in_file->d_name[0]))
        {
            // I would assume if the string is of lenght less than 3 then its a number
            std::cout << "The directory is " << in_file->d_name << "\n";
            std::string basic_name = SimsDir + in_file->d_name + "/";
            // Ok now i am at the directory where i want to be
            Subdirs.push_back(basic_name);
        }
    }

    // SO until here we just the subdirectories we can start iterating over them

    // I think it would be better if we create a function that given a subirectory, return the desired quantities;
    std::ofstream CoverageData(SimsDir + "Coverage_data.txt", std::ios_base::app);

    // Planar membranes (boundary: true) also write the area and the final energies, with
    // the columns of Output_data.txt found by name since they have no volume constraint
    const bool planar = !Subdirs.empty() && IsPlanar(Subdirs[0]);
    std::vector<std::string> EnergyNames;
    if (planar)
    {
        for (auto &e : ReadFinalEnergies(Subdirs[0]))
            EnergyNames.push_back(e.first);
        CoverageData << "#### DIR KA KB KI BeadRadius rc CoveredArea CoverageUnion MultilayerFrac BeadX";
        for (auto &n : EnergyNames)
            CoverageData << " " << n;
        CoverageData << "\n";
    }
    else
        CoverageData << "#### DIR KA KB KI BeadRadius rc CoveredArea CoverageUnion MultilayerFrac\n";

    for (size_t i = 0; i < Subdirs.size(); i++)
    {
        std::cout << "Doing the subdir " << Subdirs[i] << " \n";
        std::vector<double> CovData = ReadCoverage(Subdirs[i], planar);
        if (planar && CovData.empty())
            continue; // unfinished run: no Input_file.json
        CoverageData << Subdirs[i];
        for (size_t j = 0; j < CovData.size(); j++)
        {
            CoverageData << " " << CovData[j];
        }
        if (planar)
        {
            std::map<std::string, double> Energies;
            for (auto &e : ReadFinalEnergies(Subdirs[i]))
                Energies[e.first] = e.second;
            for (auto &n : EnergyNames)
                CoverageData << " " << (Energies.count(n) ? Energies[n] : std::numeric_limits<double>::quiet_NaN());
        }
        CoverageData << "\n";
    }
    // ReadCoverage(Subdirs[0]);

    return 1;

    // double arr[] = { 1.0, 2.0, 3.0 };
    double arr[] = {0.3};
    int n = sizeof(arr) / sizeof(arr[0]);

    vector<double> radius(arr, arr + n);
    // radius.push_back(1.0);
    // radius.push_back(3.0);

    // double arr_2[] = {100.0};

    double arr_2[] = {0, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55};
    n = sizeof(arr_2) / sizeof(arr_2[0]);
    vector<double> KAs(arr_2, arr_2 + n);

    double arr_3[] = {77.0, 88.0, 99.0, 110.0, 121.0, 132.0, 143.0, 154.0, 165.0};
    // double arr_3[] = {20.0, 25.0, 30.0, 35.0, 40.0, 45.0, 50.0, 55.0, 60.0, 65.0, 70.0, 75.0, 80.0,90.0, 95.0, 100.0, 105.0, 110.0, 115.0, 120.0, 125.0, 130.0, 135.0, 140.0};

    n = sizeof(arr_3) / sizeof(arr_3[0]);

    vector<double> strengths(arr_3, arr_3 + n);

    KB = 1.0;

    double arr_4[] = {10.0};
    n = sizeof(arr_4) / sizeof(arr_4[0]);

    vector<double> KBs(arr_4, arr_4 + n);

    nu = 1.0;
    c0 = 0.0;

    double trgt_vol = 4 * 3.1415 / 3.0;
    double trgt_area = 4 * 3.1415;

    int Init_cond = 2;
    int Nsim = 2;

    auto start = chrono::steady_clock::now();
    auto end = chrono::steady_clock::now();

    bool Save_data = false;
    double time;
    double dt_sim;
    double rad;
    double Interaction_str;
    int Last_ts;
    int num_steps;
    int delta_steps = 1000;
    Vector3 Bead_pos;
    std::cout << "Current path is " << argv[0] << "\n";
    bool check_coverage = true;
    bool check_forces = false;

    for (size_t KB_it = 0; KB_it < KBs.size(); KB_it++)
    {
        KB = KBs[KB_it];

        std::stringstream KAstream;
        std::stringstream KBstream;

        std::stringstream radiusstream;
        std::stringstream Interactionstrstream;

        std::string basic_name;
        std::string first_dir;
        std::string filename;

        KBstream << std::fixed << std::setprecision(4) << KB;

        first_dir = "../Results/Particle_wrapping_on_plane_phase_space_Conf_big/";

        filename = first_dir + "Coverage_final.txt";
        std::ofstream Coverage_final(filename, std::ios_base::app);
        if (KB_it == 0)
            Coverage_final << "# # # Coverage data \n";
        Coverage_final.close();
        int counter = 0;

        double avg_rmin = 0.0;
        int avg_rmin_counter = 0;
        for (int r_it = 0; r_it < radius.size(); r_it++)
        {
            std::cout << "Hre\n";
            rad = radius[r_it];
            radiusstream.str(std::string());
            radiusstream.clear();

            radiusstream << std::fixed << std::setprecision(4) << rad;

            for (size_t KA_it = 0; KA_it < KAs.size(); KA_it++)
            {
                KA = KAs[KA_it];
                KAstream.str(std::string());
                KAstream.clear();

                KAstream << std::fixed << std::setprecision(4) << KA;

                for (int str_it = 0; str_it < strengths.size(); str_it++)
                {
                    // std::cout<<"How many?\n";
                    Interaction_str = strengths[str_it];
                    Interactionstrstream.str(std::string());
                    Interactionstrstream.clear();
                    Interactionstrstream << std::fixed << std::setprecision(4) << Interaction_str;
                    // Those are all the manual parameters

                    // We now load the directory
                    basic_name = first_dir + "Surface_tension_" + KAstream.str() + "_Bending_" + KBstream.str() + "_Edge_reg_1.0000_" + "Bead_radius_" + radiusstream.str() + "_Frenkel_Normal_nopush_str_" + Interactionstrstream.str() + "_Switch_Newton_Nsim_" + std::to_string(Nsim) + "/";

                    //
                    // This is the last step to consider

                    Last_ts = Last_step(basic_name);

                    num_steps = Last_ts / delta_steps + 1;
                    Vector<Vector3> Bead_pos(num_steps);
                    filename = basic_name + "Bead_0_data.txt";
                    // I now need to read the bead data
                    std::ifstream Bead_data(filename);
                    if (!Bead_data.is_open())
                    {
                        cerr << "Error opening the file!" << endl;
                        return 1;
                    }
                    string line;
                    counter = 0;
                    while (std::getline(Bead_data, line))
                    {
                        if (counter >= num_steps)
                            break;
                        std::vector<std::string> splitted = split(line, " ");
                        // i NEED TO MAKE SURE THERE ARE NUMBERS HERE
                        if (line[0] == '#')
                        {
                            std::cout << "First line\n";
                            continue;
                        }
                        if (splitted.size() > 5)
                        {

                            Bead_pos[counter].x = std::stod(splitted[0]);
                            Bead_pos[counter].y = std::stod(splitted[1]);
                            Bead_pos[counter].z = std::stod(splitted[2]);
                            counter += 1;
                        }

                        // I want the first three
                    }
                    Bead_data.close();

                    // I have the bead positions and the directories of the objs, Lesgo

                    std::cout << "Bead data read\n";
                    std::cout << "Counter is" << counter << "\n";
                    if (counter == 1)
                        continue;
                    // filename = basic_name + "Coverage_evol.txt";
                    // std::ofstream Coverage(filename);
                    double covered_area = 0;
                    double relative_coverage = 0;
                    double rmin = 12;
                    double x_max_mem = 0.0;
                    bool first = true;

                    double E_I = Interaction_E_from_Output(basic_name + "Output_data.txt");

                    for (int step = counter - 1; step < counter; step++)
                    {

                        // Mesh related data
                        std::string filepath;
                        filepath = basic_name + "membrane_" + std::to_string(step * delta_steps) + ".obj";

                        // std::cout<<"Reading mesh\n";
                        std::tie(mesh_uptr, geometry_uptr) = readManifoldSurfaceMesh(filepath);

                        mesh = mesh_uptr.release();
                        geometry = geometry_uptr.release();
                        trgt_len = geometry->meanEdgeLength();
                        V_bar = geometry->totalVolume();
                        ORIG_VPOS = geometry->inputVertexPositions;
                        CoM = geometry->centerOfMass();

                        // The mesh and the bead position are loaded, time to measure

                        Vector3 Vert_pos;
                        Vector3 Bead_current;
                        Vector3 Normal;
                        Vector3 rij;
                        double r_dist;

                        double mag_Vol;
                        double mag_Area;
                        double mag_Bend;
                        double mag_Bead;
                        // I want to check

                        // I can check the rdist
                        Bead_current = Bead_pos[step];
                        std::cout << Bead_current << "This is the bead position\n";
                        // std::cout<<"The bead position is"<< Bead_current<<"\n";
                        int touching_count = 0;
                        filename = first_dir + "Radius_distribution_strength_" + to_string(Interaction_str) + ".txt";
                        std::ofstream R_dist(filename);

                        filename = first_dir + "Touching_strength_" + to_string(Interaction_str) + ".txt";
                        std::ofstream Touching_data(filename);

                        covered_area = 0.0;
                        // std::cout<<"Iterating over vertices\n";

                        for (int v = 0; v < mesh->nVertices(); v++)
                        {
                            Vert_pos = geometry->inputVertexPositions[v];
                            // if(Vert_pos.x>x_max_mem) x_max_mem = Vert_pos.x;
                            rij = (Bead_current - Vert_pos);
                            r_dist = rij.norm();
                            if (r_dist < rmin)
                                rmin = r_dist;
                        }
                        // x_max_mem+=1.0;
                        // Vector3 Second_bead({x_max_mem,0.0,0.0});
                        // double second_dist=0.0;

                        // i THINK IT WILL BE BETTER TO DO THE ITERATION ON THE FACES
                        int v;
                        double facearea;
                        for (Face f : mesh->faces())
                        {
                            Normal = geometry->faceNormal(f);
                            facearea = geometry->faceArea(f);

                            for (Vertex vi : f.adjacentVertices())
                            {
                                v = vi.getIndex();
                                Vert_pos = geometry->inputVertexPositions[v];
                                rij = (Bead_current - Vert_pos);
                                r_dist = rij.norm();

                                Vector3 x_dir;

                                if (first)
                                {
                                    R_dist << r_dist;
                                    first = false;
                                }
                                else
                                    R_dist << " " << r_dist;
                                rij = rij.unit();

                                if (check_coverage)
                                {
                                    // Now i need to do my part

                                    if ((dot(rij, Normal) > 0.0 && r_dist < rad * 1.3))
                                    {

                                        Touching_data << Vert_pos.x << " " << Vert_pos.y << " " << Vert_pos.z << "\n";
                                        touching_count += 1;
                                        covered_area += facearea / 3.0;
                                        // std::cout<<"Dot"<< dot(rij,Normal)<<"\t";
                                    }
                                }
                            }
                        }

                        std::cout << "\n";
                        R_dist.close();
                        Touching_data.close();
                        // std::cout<<"The amount touching is"<< touching_count<<" \n";

                        relative_coverage = covered_area / (4 * PI * (rad * 1.1) * (rad * 1.1));
                        avg_rmin += rmin;
                        avg_rmin_counter += 1;
                        // Coverage<<relative_coverage<<"\n";
                        // R_dist.close();
                    }
                    // Coverage.close();
                    filename = first_dir + "Coverage_final.txt";
                    Coverage_final = std::ofstream(filename, std::ios_base::app);

                    Coverage_final << rad << " " << KB << " " << E_I << " " << relative_coverage << " " << Interaction_str << " " << KA << "\n";
                    Coverage_final.close();

                    // R_dist.close()
                }
            }
        }
        std::cout << "The average rmin overall is " << avg_rmin / avg_rmin_counter << "\n";
    }
    // Coverage_final.close();

    delete mesh;
    delete geometry;

    return EXIT_SUCCESS;
}
