/******************************
 * Author: gymcontento herry996341591@gmail.com
 * Date: 2026-05-29 14:08:32
 * LastEditors: gymcontento herry996341591@gmail.com
 * LastEditTime: 2026-05-31 00:42:38
 * FilePath: \STAPpp\src\h\Shell.h
 * Description: 
 * 
 * Copyright (c) 2026 by ${git_name_email}, All Rights Reserved. 
 ******************************/
#pragma once

#include "Element.h"

using namespace std;

//! Shell element class
class CShell : public CElement
{
public:

	//!	Constructor
	CShell();

	//!	Desconstructor
	~CShell();

	//!	Read element data from stream Input
	virtual bool Read(ifstream& Input, CMaterial* MaterialSets, CNode* NodeList);

	//!	Write element data to stream
	virtual void Write(COutputter& output);

	//!  Generate location matrix: the global equation number that corresponding to each DOF of the element
	//	Caution:  Equation number is numbered from 1 !
	virtual void GenerateLocationMatrix();

	//!	Calculate element stiffness matrix
	virtual void ElementStiffness(double* Matrix);

	//!	Calculate element stress
	// Override matching base class signature
	virtual void ElementStress(double* stress, double* Displacement) override;

	virtual void ElementStress(double* stress, double* Displacement,double* position);

	// Extended overload supporting Gauss point outputs (kept for internal use)
	// Note: do not provide default arguments here to avoid overload ambiguity
	virtual void ElementStress(double* stress, double* Displacement,
	                           double* GaussPosition,
	                           double* GaussDisplacements, double* weights);

	//!	Calculate the values required in the POSTPROCESS 
	virtual void ElementPostInfo(double* stress, double* Displacement, double* PrePositions, double* PostPositions);							   
};