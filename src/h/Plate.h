#pragma once

#include "Element.h"

using namespace std;

//! Plate element class
class CPlate : public CElement
{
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

	//!	Calculate the values required in the POSTPROCESS 
	virtual void ElementPostInfo(double* stress, double* Displacement, double* PrePositions, double* PostPositions);							   
};