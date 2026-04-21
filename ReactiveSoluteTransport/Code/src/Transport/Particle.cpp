/*
 * Particle.cpp
 *
 *  Created on: Jun 27, 2012
 *      Author: delphine
 */

#include "Particle.h"

Particle::Particle(){
	M=pointcpp<double>(-1,-1,-1);
	mesh_index=-1;
	t=-1;
	no=-1;
	L_in_fract=0;
	t_in_fract=-1;
}
Particle::~Particle(){}

