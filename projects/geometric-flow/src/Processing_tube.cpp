// GEOMETRIC FLOW

// #include <stdlib.h>
#include <unistd.h>


#include <omp.h>


#include <sys/stat.h>
#include <iostream>
#include <fstream>
#include <string>

# include <dirent.h>

#include "geometrycentral/surface/manifold_surface_mesh.h"
#include "geometrycentral/surface/meshio.h"
#include "geometrycentral/surface/vertex_position_geometry.h"

#include "geometrycentral/surface/remeshing.h"




#include "geometrycentral/surface/simple_polygon_mesh.h"
#include "geometrycentral/surface/surface_mesh_factories.h"

#include <chrono>
#include <cmath>
#include <iomanip>
#include <vector>


#include "polyscope/polyscope.h"
#include "polyscope/surface_mesh.h"

#include "args/args.hxx"
#include "imgui.h"


#include "MembraneSolver.h"
#include "Beads.h"




using namespace geometrycentral;
using namespace geometrycentral::surface;
using namespace std;

// == Geometry-central data
std::unique_ptr<ManifoldSurfaceMesh> mesh_uptr;
std::unique_ptr<VertexPositionGeometry> geometry_uptr;
// so we can more easily pass these to different classes
ManifoldSurfaceMesh* mesh;
VertexPositionGeometry* geometry;



// Polyscope visualization handle, to quickly add data to the surface
// polyscope::SurfaceMesh* psMesh;

// Some global variables
float TIMESTEP = -4;
float kappa = 1.0;


float H0 = 1.0;
float V_bar= (4/3)*PI*10; 



float nu;

float c0;

 
float P0=10000.0;
float KA=1.0000;
float KB=0.000001;
float Kd=0.0;
double TS=0.001;

double Curv_adap=0.0;
double Min_rel_length=0.1;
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



void showSelected() {
    // pass
}

int Last_step(std::string base_dir){

    DIR *dh;
    struct dirent * contents;
    dh = opendir(base_dir.c_str());
    std::cout<<base_dir<<"\n";
    int index_underscore;
    int index_dot;
    string max_name;
    size_t max_index=0;
    size_t current_index=0;
    
    if ( !dh )
    {
        std::cout << "The given directory is not found\n";
        return -1;
    }
    while ( ( contents = readdir ( dh ) ) != NULL )
    {
        std::string name = contents->d_name;
        // std::cout<<"filename is "<<name<<" \n";
        // std::cout<<"Find t is"<<name.find('t')<<endl;
        
        if(name.size()>7 && name.find('t')>100){
        index_underscore=name.find('_');
        index_dot=name.find('.');
        string str_index = name.substr(index_underscore+1,index_dot-index_underscore-1 );
        // std::cout << str_index << endl;
        
        // I need to avoid the final state
        // std::cout<<"str_index is" << str_index <<"\n";
        if(str_index[0]=='f'){
            continue;
        }
        current_index=stoi(str_index);
        // std::cout<<current_index<<endl;
        if(current_index>max_index){
            max_index=current_index;
            max_name= name;
        }

        // std::cout << name.substr(2) << endl;
        }
    }
    std::cout<< "The biggest index is "<< max_index << endl;
    closedir ( dh );
    



    return max_index;
}

void Save_mesh(std::string basic_name, size_t current_t) {
   // Build member variables: mesh, geometry
    Vector3 Pos;
    std::ofstream o(basic_name+"Mem_"+std::to_string(current_t)+".obj");
    o << "#This is a meshfile from a saved state\n" ;

    for(Vertex v : mesh->vertices()) {
    Pos=geometry->inputVertexPositions[v];
    o << "v " << Pos.x <<" "<< Pos.y << " "<< Pos.z <<"\n";

    }


    // I need to save the faces now

    for(Face f : mesh->faces()) {
    o<<"f";
    
    for(Vertex v: f.adjacentVertices()){
        o << " " <<v.getIndex()+1;
    }
    o<<"\n";
    
    }

    return ;
}




void Save_mesh(std::string basic_name,bool arcsim_remeshing, size_t current_t) {
   // Build member variables: mesh, geometry
    Vector3 Pos;
     std::ofstream o;
    if(arcsim_remeshing){
    o.open(basic_name+"Mem_arc_"+std::to_string(current_t)+".obj");
    }
    else{
    o.open(basic_name+"Mem_common_"+std::to_string(current_t)+".obj");
    }
    o << "#This is a meshfile from a saved state\n" ;

    for(Vertex v : mesh->vertices()) {
    Pos=geometry->inputVertexPositions[v];
    o << "v " << Pos.x <<" "<< Pos.y << " "<< Pos.z <<"\n";

    }


    // I need to save the faces now

    for(Face f : mesh->faces()) {
    o<<"f";
    
    for(Vertex v: f.adjacentVertices()){
        o << " " <<v.getIndex()+1;
    }
    o<<"\n";
    
    }

    return ;
}

std::vector<std::string> split(std::string s, std::string delimiter) {
    size_t pos_start = 0, pos_end, delim_len = delimiter.length();
    std::string token;
    std::vector<std::string> res;

    while ((pos_end = s.find(delimiter, pos_start)) != std::string::npos) {
        token = s.substr (pos_start, pos_end - pos_start);
        pos_start = pos_end + delim_len;
        res.push_back (token);
    }

    res.push_back (s.substr (pos_start));
    return res;
}


double Interaction_E_from_Output(std::string  filename){

    
    std::ifstream Output_data(filename);
    if(!Output_data.is_open()){
        cerr<<"Error opening the file!"<< endl;
        return 1;
    }

    string line;
    int counter=0;
    double E_I = 0.0;

    while (std::getline(Output_data,line)){
        std::vector<std::string> splitted = split(line," ");
        if(line[0]=='#') {
            std::cout<<"First line\n";
            continue;
        }
        if(splitted.size()>10){
        E_I  = std::stod(splitted[8]);    

        }
        
        // I want the first three
    }
    Output_data.close();





    return  E_I;
}


// x of the first row of a bead file (Bead_<i>_data.txt: a comment line, then "step x y z Fx Fy Fz"). The beads of the barbell are frozen.
// Returns NaN when the file cannot be read.
double Bead_x_from_file(std::string filename){

    std::ifstream Bead_data(filename);
    if(!Bead_data.is_open()) return std::nan("");

    string line;
    while (std::getline(Bead_data,line)){
        if(line.empty() || line[0]=='#') continue;
        std::vector<std::string> splitted = split(line," ");
        if(splitted.size()>6) return std::stod(splitted[1]);
    }
    return std::nan("");
}


int main(int argc, char** argv) { 

    // Barbell with beads (Create_subjob_barbell_beads.py, Mem_barbell_beads_up.sh): two frozen beads of radius 1 joined by a tube, one run per folder
    //     ../Results/Barbell_beads/Bending_KB_<KB>_KA_<KA>/<Nsim>/    (KB fixed per series, KA scanned)
    //     ../Results/Barbell_beads/Tension_KB_<KB>_KA_<KA>/<Nsim>/    (KA fixed per series, KB scanned)
    // The tube radius is measured on the last mesh of every run, over the middle third between the beads (the slab of Analyze_barbell_beads.py):
    //     Tube_r   = A / (2 * int H dA), int H dA from the dihedral angles and edge lengths (scalarMeanCurvature)
    //     Tube_r_2 = A / (2 pi length), only the area
    // and compared with the radius of a free tube sqrt(KB / (4 KA)). Runs that are not in the Results folder (still on the cluster) are skipped.
    // Writes <first_dir>/Tube_radius.txt. Usage: Processing_tube [results folder]

    // Results folder: the first argument if given (e.g. ../Results/Barbell_beads/), else the v2 batch
    std::string first_dir = "../Results/Barbell_beads_v2/";
    if(argc > 1) first_dir = argv[1];
    if(first_dir.back() != '/') first_dir += "/";
    int Nsim = 1;

    // KA and KB as they are written in the folder names (the shell values of Mem_barbell_beads_up.sh)
    struct Barbell_run { std::string tag, KA, KB; };
    std::vector<Barbell_run> runs;

    std::vector<std::string> Bending_KBs = {"1", "2", "4"};
    std::vector<std::string> Bending_KAs = {"2", "2.3", "2.7", "3.3", "4", "5", "6.3", "8.3", "11.5", "17", "27", "50"};
    for(size_t i = 0; i < Bending_KBs.size(); i++){
        for(size_t j = 0; j < Bending_KAs.size(); j++){
            runs.push_back({"Bending_KB_" + Bending_KBs[i] + "_KA_" + Bending_KAs[j], Bending_KAs[j], Bending_KBs[i]});
        }
    }

    std::vector<std::string> Tension_KAs = {"1", "2", "5"};
    std::vector<std::string> Tension_KBs = {"0.25", "0.4", "0.6", "0.83", "1.1", "1.4", "1.7", "2.1", "2.5", "3", "3.5", "4"};
    for(size_t i = 0; i < Tension_KAs.size(); i++){
        for(size_t j = 0; j < Tension_KBs.size(); j++){
            runs.push_back({"Tension_KB_" + Tension_KBs[j] + "_KA_" + Tension_KAs[i], Tension_KAs[i], Tension_KBs[j]});
        }
    }

    std::cout<< "Current path is " << argv[0]<<"\n";

    std::string filename = first_dir + "Tube_radius.txt";
    std::ofstream Tube_data(filename);
    Tube_data<<"# tag KA KB mesh Tube_r Tube_r_2 Tot_H/(pi*length) R_theory Tube_r/R_theory\n";

    for ( size_t run_it = 0; run_it < runs.size(); run_it++){

        std::string basic_name = first_dir + runs[run_it].tag + "/" + std::to_string(Nsim) + "/";
        double KA = std::stod(runs[run_it].KA);
        double KB = std::stod(runs[run_it].KB);

        // The last mesh of the run: Final_state.obj when it finished, else the last saved membrane_<step>.obj
        // (the step is in the file name whatever the saving interval is)
        std::string mesh_name = "Final_state";
        std::string filepath = basic_name + "Final_state.obj";
        if(!std::ifstream(filepath).good()){
            int Last_ts = Last_step(basic_name);
            mesh_name = "membrane_" + std::to_string(Last_ts);
            filepath = basic_name + mesh_name + ".obj";
        }
        if(!std::ifstream(filepath).good()){
            std::cout<<"No mesh in "<<basic_name<<", skipping "<<runs[run_it].tag<<"\n";
            continue;
        }

        // The beads: the tube is the middle third between them
        double x_bead_0 = Bead_x_from_file(basic_name + "Bead_0_data.txt");
        double x_bead_1 = Bead_x_from_file(basic_name + "Bead_1_data.txt");
        if(std::isnan(x_bead_0) || std::isnan(x_bead_1)){
            std::cout<<"Cannot read the bead files in "<<basic_name<<", skipping "<<runs[run_it].tag<<"\n";
            continue;
        }
        double centre = 0.5*(x_bead_0 + x_bead_1);
        double dist = fabs(x_bead_0 - x_bead_1);
        double leftmost = centre - dist/6.0;
        double rightmost = centre + dist/6.0;

        std::tie(mesh_uptr, geometry_uptr) = readManifoldSurfaceMesh(filepath);
        mesh = mesh_uptr.get();
        geometry = geometry_uptr.get();

        // Now lets measure things
        double Tot_H = 0.0;
        double Tot_A = 0.0;
        for( Vertex v : mesh->vertices()){

            if(geometry->inputVertexPositions[v].x > leftmost && geometry->inputVertexPositions[v].x < rightmost){
            double H = geometry->scalarMeanCurvature(v);
            double A = geometry->vertexDualArea(v);
            Tot_H+=H;
            Tot_A+=A;
            }
        }

        double Tube_r = Tot_A/(2*Tot_H);
        double Tube_r_2 = Tot_A/(2*3.14159265*(rightmost-leftmost));
        double R_theory = sqrt(KB/(4*KA));

        std::cout<<runs[run_it].tag<<" ("<<mesh_name<<"): the integrated H of the tube is " << Tot_H <<" the radius should be " << Tube_r <<" inferring from the area this is " << Tube_r_2 <<" the free tube would have " << R_theory << " \n";

        // Tot_H is the integrated mean curvature: a straight uniform tube has Tot_H = pi * length whatever its radius
        // (1.000 +- 0.003 on the thin tubes). Further from 1 the slab is not a cylinder and Tube_r is only an average radius.
        double cylinder_check = Tot_H/(3.14159265*(rightmost-leftmost));
        std::cout<<"Tot_H / (pi * length) = "<< cylinder_check <<"\n";
        if(fabs(cylinder_check-1.0)>0.01) std::cout<<"WARNING: the slab is not a uniform cylinder, Tube_r is an average radius\n";

        Tube_data<< std::setprecision(6) << runs[run_it].tag <<" "<< KA <<" "<< KB <<" "<< mesh_name <<" "<< Tube_r <<" "<< Tube_r_2 <<" "<< cylinder_check <<" "<< R_theory <<" "<< Tube_r/R_theory <<"\n";
        Tube_data.flush();

                // Vector3 Vert_pos;
                // Vector3 Bead_current;
                // Vector3 Normal;
                // Vector3 rij;
                // double r_dist;

                // double mag_Vol;
                // double mag_Area;
                // double mag_Bend;
                // double mag_Bead;
                // // I want to check
                
                
                // // I can check the rdist
                // Bead_current=Bead_pos[step];
                // // std::cout<<Bead_current<<"This is the bead position\n";
                // // std::cout<<"The bead position is"<< Bead_current<<"\n";
                // int touching_count=0;
                // filename = first_dir + "Radius_distribution_strength_"+to_string(Interaction_str)+".txt";
                // std::ofstream R_dist(filename);
                
                // filename = first_dir + "Touching_strength_"+to_string(Interaction_str)+".txt";
                // std::ofstream Touching_data(filename);

                // covered_area=0.0;
                // // std::cout<<"Iterating over vertices\n";

                // for(int v = 0 ; v < mesh->nVertices() ; v++){
                //     Vert_pos=geometry->inputVertexPositions[v];
                //     // if(Vert_pos.x>x_max_mem) x_max_mem = Vert_pos.x;
                //     rij = (Bead_current-Vert_pos);
                //     r_dist = rij.norm();
                //     if(r_dist<rmin) rmin = r_dist;

                // }
                // // x_max_mem+=1.0;
                // // Vector3 Second_bead({x_max_mem,0.0,0.0});
                // // double second_dist=0.0;
                // for(int v =0; v<mesh->nVertices(); v++){
                //     // So i have the radius and the 
                //     Vert_pos=geometry->inputVertexPositions[v];
                //     rij = (Bead_current-Vert_pos);
                //     r_dist = rij.norm();
                //     // second_dist = (Vert_pos-Second_bead).norm();

                //     Normal = geometry->vertexNormalAreaWeighted(mesh->vertex(v));
                //     Normal = Normal.unit();
                //     Vector3 x_dir;
                    
                //     if(first) {
                //         R_dist<<r_dist;
                //         first = false;
                //         }
                //     else R_dist<<" "<<r_dist;
                //     rij = rij.unit();
                //     // I want the distribution saved so 
                    
                
                //     if(check_coverage){
                //     // Now i need to do my part

                //     if( (dot(rij,Normal)>0.0 && r_dist<rad*1.25 ) ){
                        

                        
                //         // if(r_dist<rmin) rmin = r_dist;
                //         Touching_data<<Vert_pos.x <<" "<< Vert_pos.y <<" "<<Vert_pos.z<<"\n";
                //         touching_count+=1;
                //         covered_area+=geometry->barycentricDualArea(mesh->vertex(v));
                //         // std::cout<<"Dot"<< dot(rij,Normal)<<"\t";

                //     }
                    

                    


                //     }
                //     // if(check_forces){
                //     //     if(r_dist<rad*1.1 && dot(rij,Normal)>0){
                //     //         // This are the vertices interacting with the bead
                            

                //     //     }
                //     // // There are multiple ways to go about this
                //     // // I will check 




                //     // }
                
                //     // 
                
                
                // }
                // std::cout<<"\n";
                // R_dist.close();
                // Touching_data.close();
                // // std::cout<<"The amount touching is"<< touching_count<<" \n";
                
                // relative_coverage=covered_area/(4*PI*(rad*1.1)*(rad*1.25));
                // avg_rmin += rmin;
                // avg_rmin_counter+=1;
                // // Coverage<<relative_coverage<<"\n";
                // // R_dist.close();
                


    }
    Tube_data.close();

    return EXIT_SUCCESS;
}
