/******************************
 * Author: gymcontento herry996341591@gmail.com
 * Date: 2026-05-27 12:47:59
 * LastEditors: gymcontento herry996341591@gmail.com
 * LastEditTime: 2026-06-08 11:06:53
 * FilePath: \STAPpp\src\h\H8.h
 * Description: 
 * 
 * Copyright (c) 2026 by ${git_name_email}, All Rights Reserved. 
 ******************************/
#pragma once

#include "Element.h"

using namespace std;

//! H8 element class
class CH8 : public CElement
{
private:
	MaterialState m_States[8];  // 每个高斯积分点对应一个状态（对于体积元素，状态通常定义在高斯积分点上）

    // 预计算的几何量（小变形下不随迭代变化）
    double m_kernel_be[8][24];  // 形函数全局导数 dN/d(x,y,z)，每个 Gauss 点 24 个
    double m_detJ[8];           // 每个 Gauss 点的雅可比行列式

    //! 一次性预计算所有 Gauss 点的几何量（kernel_be, detJ）
    void PrecomputeGeometry();

public:

	//!	Constructor
	CH8();

	//!	Desconstructor
	~CH8();

	//!	Read element data from stream Input
	virtual bool Read(ifstream& Input, CMaterial* MaterialSets, CNode* NodeList);

	//!	Write element data to stream
	virtual void Write(COutputter& output);

	//!  Generate location matrix: the global equation number that corresponding to each DOF of the element
	//	Caution:  Equation number is numbered from 1 !
	virtual void GenerateLocationMatrix();

	//!	Calculate element stiffness matrix
	virtual void ElementStiffness(double* Matrix);

	//! Calculate element tangent stiffness matrix
	virtual void ElementTangentStiffness(double* Matrix);

	//!	Calculate element stress
	// Override matching base class signature
	virtual void ElementStress(double* stress, double* Displacement) override;

	// Extended overload supporting Gauss point outputs (kept for internal use)
	// Note: do not provide default arguments here to avoid overload ambiguity
	virtual void ElementStress(double* stress, double* Displacement,
	                           double* GaussPosition,
	                           double* GaussDisplacements, double* weights);
						
	//! Calculate the internal force vector of the element based on the current total nodal displacements (for nonlinear analysis, default to elastic internal force)
    virtual void ElementInternalForce(double* InternalForce, double* Displacement);	

	//!	Calculate the values required in the POSTPROCESS 
	virtual void ElementPostInfo(double* stress, double* Displacement, double* PrePositions, double* PostPositions);	
	
	//! Commit the current step's solution as the converged solution for the next step
    virtual void ElementCommitState();

    //! Get element-averaged converged stress from Gauss points (for VTK output)
    void GetAveragedConvergedStress(double* stress_avg);

    //! Get element-averaged equivalent plastic strain (for VTK output)
    double GetAveragedEquivalentPlasticStrain();
};