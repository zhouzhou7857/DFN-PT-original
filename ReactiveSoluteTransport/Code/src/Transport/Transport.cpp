/*
 * Transport.cpp
 *
 *  Created on: Jun 27, 2012
 *      Author: delphine
 */

#include "Transport.h"
#include <math.h>

using namespace std;


Transport::Transport(RngStream_a rng_tracker_,NetworkMeshes net_mesh_,Domain domain_,Parameters param){
	rng_tracker = rng_tracker_;
	net_mesh = net_mesh_;
	domain = domain_;
	phys_param = PhysicsParam(param.Dm,param.porosity);
	num_param = NumericalParam(param.nb_part,param.proba_transfer,param.simu_option,param.t_max);
};

// injection of particle on the left border of the domain
vector<Particle> Transport::Particles_Injection(int option_injection){

	// 0. Local variables
	pointcpp<double> pt1, pt2;
	vector<Particle> part_vect(this->num_param.nb_part);

	// 1. Define positions where particles are injected (on the left border)
	map<int,pointcpp<double> > init_pos;	//<mesh index,position>

	// 2. Search initial positions
	// 2.1. Search segments (fracture meshes) intersecting the left border
	for (int i=0;i<net_mesh.meshes.size();i++){
		FractureMesh fract_mesh=net_mesh.meshes[i];
		pt1 = pointcpp<double>(fract_mesh.p_ori.p);
		pt2 = pointcpp<double>(fract_mesh.p_tar.p);
		if (domain.on_input_limit(pt1)){
			init_pos[fract_mesh.mesh_index] = pt1;
		}
		else if (domain.on_input_limit(pt2)){
			init_pos[fract_mesh.mesh_index] = pt2;
		}
	}
	// 2.2. If centralized position: search the (unique) initial position
	if (option_injection==1){
		double min_dist=1e9; pointcpp<double> middle_left_border=domain.return_middle_input_limit();
		int init_mesh_index=-1;pointcpp<double> init_pt_single;
		for (map<int,pointcpp<double> >::iterator it=init_pos.begin();it!=init_pos.end();it++){
			if (middle_left_border.Point_Distance(it->second)<min_dist){
				init_mesh_index=it->first;init_pt_single=it->second;
				min_dist=middle_left_border.Point_Distance(it->second);
			}
		}
		if (init_mesh_index==-1){cout << "PROBLEM in Particles_Injection (Transport.cpp): unique initial position not defined" << endl;}
		else{init_pos.clear();init_pos[init_mesh_index]=init_pt_single;}
	}

	// 3. Initial positions affectation
	int nb_part_tot = part_vect.size();
	int nb_pos = init_pos.size();
	int nb_part_pos = (int)(nb_part_tot/(double)nb_pos);	// number of particles per position
	int part_count = 0;	// particle counter
	map<int,pointcpp<double> >::iterator it_pos = init_pos.begin();	// iterator on positions

	for (int i=0;i<nb_part_tot;i++){
		//cout << nb_part_tot << endl;
		// update particle counter
		if (part_count<=nb_part_pos){
			part_count++; //cout << "Test1" << endl;
		}
		// update position counter
		else if (part_count>nb_part_pos){
			it_pos++; 
			if (it_pos!=init_pos.end()){
				part_count = 1;	// part_count initialization
			}
			else{	// last particles on the last position
				it_pos--;
			}
		}
		part_vect[i].M = it_pos->second;
		part_vect[i].mesh_index = it_pos->first;
		part_vect[i].t = 0;
		part_vect[i].no = i;
		// VRG Modified June 16 2017:
		part_vect[i].L_in_fract = 0;
		//part_vect[i].L_in_fract = EPSILON;
		part_vect[i].t_in_fract=0;
	}

	return part_vect;
}

// particle displacement considering the surrounding fractures
bool Transport::finite_matrix_displacement(Particle & pa){
	// 0. Variables
	// 0.1. Inputs
	FractureMesh current_mesh = net_mesh.return_mesh(pa.mesh_index);
	pointcpp<double> M_init = pa.M, M_init_proj, M_out=pointcpp<double>(NOT_DEFINED,NOT_DEFINED), M_proj,M_init_in;pair<pointcpp<double>,pointcpp<double> > seg_current;
	double porosity = phys_param.porosity, Dm = phys_param.Dm, transfer_time,particle_time,current_abs_velocity;
	double t_max_advec,t_advec,t_diff;
	int transfer_mesh=-1;

	Projection_Map projections;
	int nb_iter=0,nb_max_iter=1e4;

	// 1. Particle displacement until an intersection
	while (!M_init.identic(M_out, EPSILON)&&domain.IsInDomain(M_init.CgalPoint())&&pa.t<num_param.t_max&&nb_iter<nb_max_iter){	// MODIF DR 2020-11-03
		nb_iter++;
		// 1.1. Determination of the characteristic times (depending on fracture discretization)
		// 1.1.1. Determination of the fracture extremity (in the sense of the flow)
		current_mesh.distance_from_M_to_extremity(M_init, M_out);
		t_max_advec = current_mesh.Mesh_Time_Advection(M_init,M_out);
		// 1.1.2. Determination of the neighboring fractures
		M_init_proj = current_mesh.Mesh_Scale_Advection(M_init,0.5*t_max_advec);	//small displacement to get the "good" meshes of projection
		
		//Projection_Map projections = Orthogonal_Projection_M(M_init_proj.CgalPoint(), M_out.CgalPoint());
		if (!exist_in_map(M_init_proj.CgalPoint(),M_out.CgalPoint(),projections)){
			/*cout << "Projection 1" << endl;
                        cout << "M_init = ";print(M_init.CgalPoint());
			cout << "M_init_proj = ";print(M_init_proj.CgalPoint());
                        cout << "M_out = ";print(M_out.CgalPoint());*/
			//projections=Orthogonal_Projection_M(M_init_proj.CgalPoint(), M_out.CgalPoint());
			Projection_Map projections_new;
			if (!Orthogonal_Projection_M(M_init_proj.CgalPoint(),M_out.CgalPoint(),projections_new)){return false;}
			projections=projections_new;
			proj_map_global[make_pair(M_init_proj.CgalPoint(), M_out.CgalPoint())]=projections;
		}
		// 1.1.3. Determination of the corresponding advection and diffusion times (depending on projected distance and transfer_proba_max)
		t_advec = current_mesh.Advection_Time_Computation(M_init,projections,porosity,Dm,num_param.proba_transfer,t_max_advec);
		if (!current_mesh.Get_Total_Time_From_Advec_Time1D(t_diff,t_advec,Dm,porosity,rng_tracker,pa.t_in_fract)){return false;};
		t_diff=t_diff-t_advec;

		//t_diff = current_mesh.Get_Total_Time_From_Advec_Time(t_advec,Dm,porosity,rng_tracker,previous_time,Initial_Position_Particles[pa.no],M_out)-t_advec;
		// 1.2. Corresponding displacements
		// 1.2.1. Displacement by advection (and update of the orthogonal projections)
		M_init_in=M_init;
		M_init = current_mesh.Mesh_Scale_Advection(M_init, t_advec);
		seg_current=make_pair(M_init_in,M_init);current_abs_velocity=abs(current_mesh.velocity);
		if (M_init.identic(M_out, EPSILON)){M_init_proj = current_mesh.Mesh_Scale_Advection(M_init, t_advec/10, true);}
		else{M_init_proj = M_init;}
		//projections = Orthogonal_Projection_M(M_init_proj.CgalPoint(), M_out.CgalPoint());
		if (!exist_in_map(M_init_proj.CgalPoint(),M_out.CgalPoint(),projections)){
			//projections=Orthogonal_Projection_M(M_init_proj.CgalPoint(),M_out.CgalPoint());
			Projection_Map projections_new;
			if (!Orthogonal_Projection_M(M_init_proj.CgalPoint(),M_out.CgalPoint(),projections_new)){return false;}
			projections=projections_new;
			proj_map_global[make_pair(M_init_proj.CgalPoint(), M_out.CgalPoint())]=projections;
		}

		// 1.2.2. Displacement by diffusion
		// if the particle transfers to a neighbor fracture by diffusion
		if (projections.size()>0 && Transfer_Probability_and_Transfer_Time(projections,t_diff,transfer_mesh,transfer_time,M_proj)){
			particle_time = t_advec+transfer_time;	// particle time updating
			// standard case: the particle transfers to a new fracture
			if (transfer_mesh!=-1){
				current_mesh = net_mesh.return_mesh(transfer_mesh);	// mesh current updating
				pa.mesh_index = transfer_mesh;
				M_init=M_proj;// particle position updating
				// distance from the new current position of the particle to the origin of the fracture in which the particle just entered by diffusion
				pa.L_in_fract=M_init.Point_Distance(net_mesh.fractures[current_mesh.fracture_index].first.p);
			}
			// boundary case: the particle reflects on a domain border
			else{cout << "WARNING in finite_matrix_displacement (Transport.cpp): transfer mesh not defined" << endl;}
		}
		// if the particle does not transfer (go back to the initial fracture after diffusion in the matrix)
		else{// update particle time and covered distance in the current fracture
			particle_time = t_advec+t_diff;
			pa.t_in_fract+=particle_time;
			pa.L_in_fract+=fabs(current_mesh.velocity)*t_advec;
		}
		// 1.2.3. Updating of particle and positions characteristics
		pa.t += particle_time;pa.M = M_init;
		current_mesh.distance_from_M_to_extremity(M_init, M_out);
		Segment_Particle_Time[seg_current].insert(pa.t); // when the particle reaches another position
		Segment_Velocities[seg_current]=current_abs_velocity;
	}

	if (nb_iter==nb_max_iter||pa.t>=num_param.t_max){cout << "Particle stopped because of nb_max_iter or t_max, simulation stopped"; pa.t=-1; return false;}

	return true;
}

bool Transport::exist_in_map(pointcpp<double> pt1,pointcpp<double> pt2, Projection_Map & projections){
	Projection_Map_Global::iterator it=proj_map_global.find(make_pair(pt1,pt2));
	if (it!=proj_map_global.end()){
		projections=it->second;
		return true;
	}
	return false;
}

// particle displacement considering an infinite surrounding matrix
bool Transport::infinite_matrix_displacement(Particle & pa){
	// 0. Variables
	FractureMesh current_mesh = net_mesh.return_mesh(pa.mesh_index);

	if (current_mesh.velocity<0&&pa.M.identic(pointcpp<double>(current_mesh.p_ori.p),EPSILON)){
		cout << "WARNING in infinite_matrix_displacement: flow velocity negative from origin to target" << endl;exit(0);
	}

	pointcpp<double> M_init = pa.M, M_out;
	// 1. Displacement from the first to the second extremity of the mesh
	// definition of M_out (extremity opposite to M_init)
	current_mesh.distance_from_M_to_extremity(M_init, M_out);
	double advection_time = current_mesh.Mesh_Time_Advection(M_init, M_out);
	double particle_time;
	if (pa.t==-1){pa.M = M_out;}
	else{
		//if (!current_mesh.Get_Total_Time_From_Advec_Time(particle_time,advection_time,phys_param.Dm,phys_param.porosity,rng_tracker,pa.t_in_fract,pa.L_in_fract,num_param.Nt_arr,Delta_CDF_Map,pa.no)){return false;}
		if (!current_mesh.Get_Total_Time_From_Advec_Time1D(particle_time,advection_time,phys_param.Dm,phys_param.porosity,rng_tracker,pa.t_in_fract)){return false;}

		// 2. Updating of particle characteristics
		pa.M = M_out;
		if (particle_time==-1){pa.t=-1;}
		else{
			pa.t += particle_time;
			pa.t_in_fract+=particle_time;
			pa.L_in_fract+=fabs(current_mesh.velocity)*advection_time;
		}
		pair<pointcpp<double>,pointcpp<double> > seg_current=make_pair(M_init, M_out);
		Segment_Particle_Time[seg_current].insert(pa.t); // when the particle reaches another position
	 }
	return true;
}

// ADDITION OF NEIGHBOURS EVEN IF THEIR FLUX IS LOWER THAN EPS_POINT_OUT_LIMIT_NO_FLOW TO OBSERVE DIFFUSION IN FRACTURED MEDIA (DR)
// affect the probabilities depending on the possible path with respect to the streamline routine method
bool Transport::select_neighbour_slr(vector<int>& possible_neighbours,vector<double>& possible_probabilities,FractureMesh Mesh_current,CgalPoint2D orip){
	size_t nb_pos = 0;				// Number of possible pathways from "ori" (only segments in which flux leaves "ori")
	double total_flow = 0.;			// Total flow leaving "ori"
	// the possible probabilities are filled with flow values, so compute the total flow and count the number of effectively possible neighbours (flow > 0)
	for(size_t i=0 ; i<possible_probabilities.size() ; i++){
		if(possible_probabilities[i]>0){		//#JRTRACKER+ROMAIN:PRECISION en train de retirer les bras morts (correction pr�alable des flux pour avoir un flux nul sur les ar�tes "bras morts")
			nb_pos++;
			total_flow += possible_probabilities[i];
		}
	}
	// SLR as a function of the number of possible paths
	switch(nb_pos){
		case(0) : { // limit point, the particle must go outside the system
			if(!this->domain.on_output_limit(orip)){
				cout << "WARNINIG in select_neighbour_slr (Transport.cpp): a point with no fluxes leaving the segment edge ori" << endl;
				return false;
			}
			for(size_t i=0 ; i<possible_probabilities.size() ; i++){
				possible_probabilities[i] = 1;
			}
			return true;
				  } // case 0
		case(1) : { // only one possible path, its probability is set to one
			for(size_t i=0 ; i<possible_probabilities.size() ; i++){
				if(possible_probabilities[i]>0)
					possible_probabilities[i] = 1;
				else
					possible_probabilities[i] = 0;
			}
				return true;
				  } // case 1
		case(2) : { // two possibilities : continue in the same fracture or turn (case 1) or turn left or right (case 2)
			// check if we are in case 1 or 2
			int q1 = -1; int q4 = -1;
			for(size_t i=0 ; i<possible_probabilities.size() ; i++){
				CgalVector2D vect1(Mesh_current.p_ori.p, Mesh_current.p_tar.p);
				int index_neigh = possible_neighbours[i];
				FractureMesh mesh_neigh = net_mesh[index_neigh];
				CgalVector2D vect2(orip,mesh_neigh.p_tar.p);
				if((fabs((double)(vect1.x()/vect2.x()-vect1.y()/vect2.y()))<1e-10) && (possible_probabilities[i]>0))
					q1 = i; // index of the continuation in the same fracture
				else if(possible_probabilities[i]>0)
					q4 = i; // index of the bifurcation
			}
			if(q1!=-1 && q4 != -1){ // we find a continuation and a bifurcation, so apply SLR
				if(possible_probabilities[q1]<possible_probabilities[q4]){	// bifurcation dominates, so goes into it
					for(size_t i=0 ; i<possible_probabilities.size() ; i++)
						possible_probabilities[i] = 0.;
					possible_probabilities[q4] = 1;
				}else{														// straight line dominate, mixing probabilities
					double pq4 = possible_probabilities[q4]/possible_probabilities[q1];
					double pq1 = 1.-pq4;
					for(size_t i=0 ; i<possible_probabilities.size() ; i++)
						possible_probabilities[i] = 0.;
					possible_probabilities[q1] = pq1;
					possible_probabilities[q4] = pq4;
				}
			}else{ // we did not find a straight line, so there is two bifurcations, flow-equal probabilities
				for(size_t i=0 ; i<possible_probabilities.size() ; i++){
					if(possible_probabilities[i]>0)
						possible_probabilities[i] /= total_flow;
					else
						possible_probabilities[i] = 0;
				}
			}
				return true;
				  } // case 2
		case(3) : { // all path are possible excepting going back: probabilities = prorata of fluxes
			for(size_t i=0 ; i<possible_probabilities.size() ; i++){
				if(possible_probabilities[i]>0)
					possible_probabilities[i] /= total_flow;
				else
					possible_probabilities[i] = 0;
			}
				return true;
				  } // case 3
		default : { // more than 3 possibilities, wrong case
			//cout << "WARNINIG in select_neighbour_slr (Transport.cpp): find more than 3 possible paths, error in the flow computation";// << endl;
			cout << "; WARNINIG in select_neighbour_slr (Transport.cpp): find more than 3 possible paths, error in the flow computation";
			return false;
				  }
	}
	return false;
}

// return the index of the next mesh from the current position and the current mesh of the particle
// modified to return false if the neighbor has been found
//int Transport::Mesh_Neighbour_Choice_And_Test(pointcpp<double> particle_pos, FractureMesh Mesh_current, RngStream_a& rng){
bool Transport::Mesh_Neighbour_Choice_And_Test(pointcpp<double> particle_pos,FractureMesh Mesh_current,RngStream_a& rng,int& neigh_index){

	// 1. Variables
	CgalPoint2D current_pos(particle_pos.i,particle_pos.j);
	// 2. Determination of the corresponding mesh extremity
	FluxPoint2D ori;
	if(CGAL::squared_distance(Mesh_current.p_ori.p,current_pos)<CGAL::squared_distance(Mesh_current.p_tar.p,current_pos)){ori = Mesh_current.p_ori;}
	else{ori = Mesh_current.p_tar;}	// Transforms Flux_point_2D_neighbour in Flux_point_2D
	// 3. Determination of neighboring meshes and the associated probabilities
	vector<int> possible_neighbours;
	vector<double> possible_probabilities;
	vector<int> neighbours = Mesh_current.neigh_meshes;
	// Sorts among the neighbors of "Mesh_current->p_tar" and "Mesh_current->p_ori" the neighbors of "ori"
	size_t neighbours_size=neighbours.size() ;
	for(size_t i=0 ; i<neighbours_size ; i++){
		FractureMesh mesh_neigh = net_mesh[neighbours[i]];
		FluxPoint2D origin = mesh_neigh.p_ori;
		FluxPoint2D target = mesh_neigh.p_tar;
		if (origin.index == ori.index){
			possible_neighbours.push_back(neighbours[i]);
			double flux = net_mesh[neighbours[i]].velocity;		// Gets the flow of the mesh that will be used do determine probabilities
			possible_probabilities.push_back(flux);
		}
		else if (target.index == ori.index){
			possible_neighbours.push_back(neighbours[i]);
			double flux = -net_mesh[neighbours[i]].velocity;		// Gets the flow of the mesh that will be used do determine probabilities
			possible_probabilities.push_back(flux);
		}
	}
	// If no neighbors for the point
	if (possible_neighbours.empty()){
		std::cout << "WARNINIG in Mesh_Neighbour_Choice_And_Test (Transport.cpp): a point is connected to nothing" << endl;return false;
	}

	// 4. Computation of probabilities for the different possible outlet from the inlet point "ori"
	if (!select_neighbour_slr(possible_neighbours,possible_probabilities,Mesh_current,ori.p)){return false;}

	// 5. Choice of the outlet mesh from the probability distribution
	// Faire une fonction dans RNGstream_a.h
	// cumulative for possible probabilities
	int index = rng.drawPdf(possible_probabilities);
	neigh_index=possible_neighbours[index];
	return true;
	//return possible_neighbours[index];
	
}


// displacement until the right border of the domain
bool Transport::particle_displacement(Particle & pa){

	// 0. Variables
	int simu_option = this->num_param.simu_option;
	int new_mesh_index = -1; bool cont_disp=true;
	int nb_iter=0,nb_max_iter=1e4;

	// 1. Particle displacement until the right boundary of the domain
	while (!domain.on_output_limit(pa.M)&&cont_disp&&domain.IsInDomain(pa.M.CgalPoint())&&nb_iter<nb_max_iter){	// MODIF DR - 2020/11/03
		nb_iter++;
		// 1.1. Local displacement until a segment extremity
		// 1.1.1. Infinite matrix case
		if (simu_option==INFINITE_MATRIX){cont_disp=infinite_matrix_displacement(pa);}
		// 1.1.2. Finite matrix case
		else if (simu_option==FINITE_MATRIX){
			cont_disp=finite_matrix_displacement(pa);
		}
		else{cout << "WARNING in particle_displacement (Transport.cpp): simulation option not defined" << endl;}
		// 1.2. Choice of the next fracture
		// particle did not reach the end of the domain -> determination of the next mesh
		if (!domain.on_output_limit(pa.M)&&cont_disp&&domain.IsInDomain(pa.M.CgalPoint())){	// MODIF DR - 2020/11/03
			// determination of the next fracture from proportional flow
			FractureMesh mesh_current = net_mesh[pa.mesh_index];
			//new_mesh_index = Mesh_Neighbour_Choice_And_Test(pa.M,mesh_current,rng_tracker);
			if (!Mesh_Neighbour_Choice_And_Test(pa.M,mesh_current,rng_tracker,new_mesh_index)){return false;}
			// particle updating
			pa.mesh_index = new_mesh_index;

			//cout << "Flow velocity of the new mesh1: " << net_mesh[pa.mesh_index].velocity << endl;

			// when a particle enters into a new fracture, L_in_fract is set to the distance between the current position of the particle and the origin of the fracture
			if (mesh_current.fracture_index!=net_mesh[new_mesh_index].fracture_index){
				pa.L_in_fract=pa.M.Point_Distance(net_mesh.fractures[net_mesh[new_mesh_index].fracture_index].first.p);
				//pa.t_in_fract=0;
			}
		}
	}

        if (nb_iter==nb_max_iter){cout << "Particle stopped because of nb_max_iter, simulation stopped"; pa.t=-1; return false;}

	return cont_disp;
}

bool Transport::Particles_Transport(map<int,double> & arrival_times,int option_injection){

	// 0. Variables
	int nb_part=num_param.nb_part;
	bool part_disp;
	// 1. Particles initialization and injection on the left border
	vector<Particle> part_vect = Particles_Injection(option_injection);
	//cout << "\n Particles_Injection" << endl;
	// Initial position of the particles stored in transport.Initial_Position_Particles
	for (vector<Particle>::iterator it=part_vect.begin();it!=part_vect.end();it++){// loop on the injected particles
		Particle current_particle=*it;
		Initial_Position_Particles[current_particle.no]=current_particle.M;
	}
	// 2. Particle displacement
	//double nb_cpt=0.1*nb_part;
	for (int i=0;i<nb_part;i++){
		//cout << i << endl;
		/*double a = (i+1)/nb_cpt;
		int b = (i+1)/nb_cpt;
		if (a==(double)b){cout << i+1 << "/" << nb_part << endl;}*/
		Particle pa = part_vect[i];
		part_disp=particle_displacement(pa);
		if (pa.t!=-1&&part_disp){
			arrival_times[pa.no] = pa.t;
		}
		else{return false;}
	}
	return true;
}
