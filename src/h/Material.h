/******************************
 * Author: gymcontento herry996341591@gmail.com
 * Date: 2026-05-18 11:48:00
 * LastEditors: gymcontento herry996341591@gmail.com
 * LastEditTime: 2026-06-18 00:26:19
 * FilePath: \STAPpp\src\h\Material.h
 * Description: 
 * 
 * Copyright (c) 2026 by ${git_name_email}, All Rights Reserved. 
 ******************************/
/*****************************************************************************/
/*  STAP++ : A C++ FEM code sharing the same input data file with STAP90     */
/*     Computational Dynamics Laboratory                                     */
/*     School of Aerospace Engineering, Tsinghua University                  */
/*                                                                           */
/*     Release 1.11, November 22, 2017                                       */
/*                                                                           */
/*     http://www.comdyn.cn/                                                 */
/*****************************************************************************/

#pragma once

#include "Outputter.h"

using namespace std;

// Forward declaration to avoid circular include: MaterialState is defined in Element.h
struct MaterialState;

//!	Material base class which only define one data member
/*!	All type of material classes should be derived from this base class */
class CMaterial
{
public:

	unsigned int nset;	//!< Number of set
	
	double E;  //!< Young's modulus

public:

//! Virtual deconstructor
    virtual ~CMaterial() {};

//!	Read material data from stream Input
	virtual bool Read(ifstream& Input) = 0;

//!	Write material data to Stream
    virtual void Write(COutputter& output) = 0;

//! Return mapping for plasticity (for nonlinear analysis, default to elastic predictor)
	virtual void ReturnMapping(const double* strain, const MaterialState& state_hist, 
							double* sigma_trial, MaterialState& state_trial) = 0;

//! Virtual function to get the tangent stiffness matrix Dep at current state (for nonlinear analysis, default to elastic stiffness)							
	virtual void GetTangentStiffness(const MaterialState& state, double* Dep) = 0;
};

//!	Material class for bar element
class CBarMaterial : public CMaterial
{
public:

	double Area;	//!< Sectional area of a bar element

public:
	
//!	Read material data from stream Input
	virtual bool Read(ifstream& Input);

//!	Write material data to Stream
	virtual void Write(COutputter& output);

//! Return mapping for plasticity (for nonlinear analysis, default to elastic predictor)
	virtual void ReturnMapping(const double* strain, const MaterialState& state_hist, 
							double* sigma_trial, MaterialState& state_trial);

//! Virtual function to get the tangent stiffness matrix Dep at current state (for nonlinear analysis, default to elastic stiffness)							
	virtual void GetTangentStiffness(const MaterialState& state, double* Dep);							
};

//!	Material class for 3T element
class CT3Material : public CMaterial
{
public:

	double poisson;	//!< Poisson's ratio of the material

public:

//!	Read material data from stream Input
	virtual bool Read(ifstream& Input);

//!	Write material data to Stream
	virtual void Write(COutputter& output);

//! Return mapping for plasticity (for nonlinear analysis, default to elastic predictor)
	virtual void ReturnMapping(const double* strain, const MaterialState& state_hist, 
							double* sigma_trial, MaterialState& state_trial);

//! Virtual function to get the tangent stiffness matrix Dep at current state (for nonlinear analysis, default to elastic stiffness)							
	virtual void GetTangentStiffness(const MaterialState& state, double* Dep);							
};	

//! Material class for Euler-Bernoulli beam element
class CBeamMaterial : public CMaterial
{
public:

	double nu;	//!< Poisson's ratio of the beam
	double Area;	//!< Cross-sectional area of the beam
	double Ip;	//!< Polar moment of inertia of the beam section
	double Iz;	//!< Second moment of area of the beam section about the local z-axis
	double Iy;	//!< Second moment of area of the beam section about the local y-axis
	double n1;	//!< x component of y' axis
	double n2;	//!< y component of y' axis
	double n3;	//!< z component of y' axis

public:

//!	Read material data from stream Input
	virtual bool Read(ifstream& Input);

//!	Write material data to Stream
	virtual void Write(COutputter& output);

//! Return mapping for plasticity (for nonlinear analysis, default to elastic predictor)
	virtual void ReturnMapping(const double* strain, const MaterialState& state_hist, 
							double* sigma_trial, MaterialState& state_trial);

//! Virtual function to get the tangent stiffness matrix Dep at current state (for nonlinear analysis, default to elastic stiffness)							
	virtual void GetTangentStiffness(const MaterialState& state, double* Dep);							
};

//!	Material class for H8 element
class CH8Material : public CMaterial
{
public:

	double nu;	//!< Sectional area of a H8 element
	double sig_y0; //!< Initial yield stress for von Mises plasticity
	double H_hard; //!< Isotropic hardening modulus for von Mises plasticity

public:
	
//!	Read material data from stream Input
	virtual bool Read(ifstream& Input);

//!	Write material data to Stream
	virtual void Write(COutputter& output);

//! Return mapping for plasticity (for nonlinear analysis, default to elastic predictor)
	virtual void ReturnMapping(const double* strain, const MaterialState& state_hist, 
							   double* sigma_trial, MaterialState& state_trial);

//! Virtual function to get the tangent stiffness matrix Dep at current state (for nonlinear analysis, default to elastic stiffness)							
	virtual void GetTangentStiffness(const MaterialState& state, double* Dep);							   
};

//!	Material class for Shell element
class CShellMaterial : public CMaterial
{
public:

	double nu;	//!< possion's ratio of the shell
	double h;	//!< Thickness of the shell element

public:
	
//!	Read material data from stream Input
	virtual bool Read(ifstream& Input);

//!	Write material data to Stream
	virtual void Write(COutputter& output);

//! Return mapping for plasticity (for nonlinear analysis, default to elastic predictor)
	virtual void ReturnMapping(const double* strain, const MaterialState& state_hist, 
							double* sigma_trial, MaterialState& state_trial);

//! Virtual function to get the tangent stiffness matrix Dep at current state (for nonlinear analysis, default to elastic stiffness)							
	virtual void GetTangentStiffness(const MaterialState& state, double* Dep);						
};

//!	Material class for Plate element
class CPlateMaterial : public CMaterial
{
public:

	double nu;	//!< possion's ratio of the plate
	double h;	//!< Thickness of the plate element

public:
	
//!	Read material data from stream Input
	virtual bool Read(ifstream& Input);

//!	Write material data to Stream
	virtual void Write(COutputter& output);

//! Return mapping for plasticity (for nonlinear analysis, default to elastic predictor)
	virtual void ReturnMapping(const double* strain, const MaterialState& state_hist, 
							double* sigma_trial, MaterialState& state_trial);

//! Virtual function to get the tangent stiffness matrix Dep at current state (for nonlinear analysis, default to elastic stiffness)							
	virtual void GetTangentStiffness(const MaterialState& state, double* Dep);							
};