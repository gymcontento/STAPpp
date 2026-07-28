/******************************
 * Author: gymcontento herry996341591@gmail.com
 * Date: 2026-06-02 14:35:31
 * LastEditors: gymcontento herry996341591@gmail.com
 * LastEditTime: 2026-06-08 11:07:11
 * FilePath: \STAPpp\src\h\Plate.h
 * Description: 
 * 
 * Copyright (c) 2026 by ${git_name_email}, All Rights Reserved. 
 ******************************/
#pragma once

#include "Element.h"

using namespace std;

//! Plate element class
class CPlate : public CElement
{
private:
	MaterialState m_States[20];  // 每个高斯积分点对应一个状态（对于板元素，状态通常定义在单一的轴向积分点上）
public:

	//!	Constructor
	CPlate();

	//!	Desconstructor
	~CPlate();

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

	//! Calculate the tangent stiffness matrix (for nonlinear analysis, default to elastic stiffness)
    virtual void ElementTangentStiffness(double* Matrix);				
	
	//! Calculate the internal force vector of the element based on the current total nodal displacements (for nonlinear analysis, default to elastic internal force)
    virtual void ElementInternalForce(double* InternalForce, double* Displacement);

	//!	Calculate the values required in the POSTPROCESS 
	virtual void ElementPostInfo(double* stress, double* Displacement, double* PrePositions, double* PostPositions);	
	
	//! Commit the current step's solution as the converged solution for the next step
    virtual void ElementCommitState();
};