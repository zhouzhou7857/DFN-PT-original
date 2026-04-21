/*
 * Particle.h
 *
 *  Created on: Jun 27, 2012
 *      Author: delphine
 */

#ifndef PARTICLE_H_
#define PARTICLE_H_

#include "../Utilitaries/Pointcpp.h"


class Particle {
public:
	pointcpp<double> M;	// current position of the particle
	int mesh_index;	// mesh index of the current location of the particle
	double t;	// current time
	int no;	// identifier of current particle
	double L_in_fract; // advective distance already covered by the particle in the current fracture
	double t_in_fract; // total time (advection+diffusion) that the particle already spent in the current fracture (since its last entrance in the fracture)
public:
	Particle();
	virtual ~Particle();
};

#endif /* PARTICLE_H_ */
