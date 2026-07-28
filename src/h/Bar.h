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

#include "Element.h"

using namespace std;

//! Bar element class
class CBar : public CElement
{
private:
	MaterialState m_State;  
public:

//!	Constructor
	CBar();

//!	Desconstructor
	~CBar();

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
	virtual void ElementStress(double* stress, double* Displacement);

//! Calculate the tangent stiffness matrix (for nonlinear analysis, default to elastic stiffness)
    virtual void ElementTangentStiffness(double* Matrix);

//! Calculate the internal force vector of the element based on the current total nodal displacements (for nonlinear analysis, default to elastic internal force)
    virtual void ElementInternalForce(double* InternalForce, double* Displacement);

//! Commit the current step's solution as the converged solution for the next step
    virtual void ElementCommitState();
};
