//============================================================================
// Name        : PERFORM.cpp

// Author      : 
// Version     :
// Copyright   : Your copyright notice
// Description : C++ code for solute transport in heterogeneous fractured porous media
//============================================================================

#include "Input_Output/Parameters.h"
#include "Domain_Definition/Domain.h"
#include "Domain_Definition/NetworkMeshes.h"
#include "Transport/Transport.h"
#include "Input_Output/Results.h"
#include "Utilitaries/Structures.h"
#include "Visualisation/DFNVisu.h"
#include "Visualisation/DisplayResults.h"
#include "Flow/FlowComputation.h"
#include <iostream>

using namespace std;

int main(int argc, char **argv) {

	clock_t t_begin_total=clock(),t_begin_simu;

	int option=1; // 0/1: fracture network generation/transport simulation
	int option_injection=0; // 0/1: extended/localized injection
	bool backbone=true;

	// 1. Read parameters and define domain
	// 1.1. Standard definition
	Parameters param;
	Domain domain(param.Lx,param.Ly);

	// 1.2. Parameters related to the fracture network
	cout << "0. Parameters" << endl;
	cout << "fract_aperture generation = " << param.generation_option_DFN << endl;
	cout << "nb part = " << param.nb_part << endl;	
	cout << "p_lim = " << param.proba_transfer << endl;
	cout << "option matrix = " << param.simu_option << endl;

	t_begin_simu=clock();
	// 2. Fracture network generation and backbone definition
	cout << "1. Fracture network generation" << endl;
	NetworkMeshes init_net_mesh(param.code_path,param.file_name_DFN,domain),net_mesh=init_net_mesh;
	if (backbone){
	        cout << "Fluid flow computation in the fracture network" << endl;
		double velocity_threshold=EPSILON;
		net_mesh=net_mesh.return_backbone(param,velocity_threshold);
		if (net_mesh.meshes.size()>0){
			FractureMeshNumbering(net_mesh);
			UpdateCptFract(net_mesh); // update the map of fractures on the backbone
		}
	}

	// 3. Transport modeling
	if (option==1&&net_mesh.meshes.size()>0){
		cout << "2. Transport process computation - Particle displacement" << endl;
		RngStream_a rng_tracker;
		Transport transport(rng_tracker,net_mesh,domain,param);
		map<int,double> arrival_times;
		if (transport.Particles_Transport(arrival_times,option_injection)){
		        cout << "3. Result post-processing and writting" << endl;
			// 5. Results post-processing
			Results results(arrival_times,param);
			results.post_processing();
			results.writing(param.code_path);
		}
	}
	
        // 4. Display fracture network
	if (net_mesh.meshes.size()==0){cout << "; WARNING in PERFORM.cpp: not connected backbone";}
	else{
		net_mesh.print_DFN_in_file(param);
		init_net_mesh.print_DFN_in_file_initial(param);
		DisplayResults(argc,argv,net_mesh);
	}
	cout << "CPU Time = " << (clock()-t_begin_total)/CLOCKS_PER_SEC << endl;

	return 0;
}


